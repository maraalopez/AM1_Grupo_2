"""
gbs_mara_base.py - GBS de Mara, VERSIÓN BASE (Aitken-Neville, punto medio de Gragg)
=================================================================================

Se guarda tal cual para comparar: es la base de la que parten las mejoras
M1-M4 de la guía. La versión del grupo es gbs.py (base de Noa + mejoras).


Contrato (el MCP llamará a integrate() con esta forma; no cambiarlo):

    T, Y, stats = integrate(f, t0, y0, tf, rtol, atol)
    T, Y, stats = integrate(f, t0, y0, tf, rtol, atol, parada=g)   # opcional

    parada     -> función g(t, y) opcional. Si g pasa de > 0 a <= 0, la
                  integración se detiene ahí (p. ej. g = |r| - R_Luna: choque).
    dparada    -> derivada dg/dt opcional. Sirve para no saltarse un cruce que
                  entra y sale dentro de un mismo paso (una órbita que roza).
    tol_parada -> precisión del instante de parada, en segundos (1 s por defecto).

    f(t, y)    -> derivada dy/dt (array de la misma longitud que y)
    t0, tf     -> instante inicial y final (en la órbita: segundos desde la época)
    y0         -> estado inicial (en la órbita: [x, y, z, vx, vy, vz], km y km/s)
    rtol, atol -> tolerancias relativa y absoluta por paso

    T          -> instantes de los pasos aceptados (incluye t0 y tf)
    Y          -> estados en esos instantes, array (len(T), len(y0))
    stats      -> nfev, n_aceptados, n_rechazados, k_medio,
                  parada (True si se detuvo por g) y t_parada

Cómo funciona un paso de tamaño H:
  1. Se recorre el paso con el punto medio modificado de Gragg usando
     n = 2, 4, 6, 8... subpasos. Cada n da una aproximación de y(t + H).
  2. Cada nueva aproximación se añade a la tabla de Richardson, que
     extrapola a h = 0 suponiendo que el error es una serie en h^2.
  3. La diferencia entre las dos mejores extrapolaciones estima el error.
     En cuanto cumple la tolerancia, el paso se acepta. Si se acaban los n
     sin cumplirla, el paso se rechaza y se repite con un H menor.
  4. Con el error estimado se elige el H del paso siguiente.

Esta es la versión BASE, sin optimizaciones. Mejoras posibles (cada una
medible con test_dos_cuerpos.py, contando evaluaciones de f):
  - M1. Reutilizar f(t, y): el primer subpaso evalúa lo mismo para todos los n.
  - M2. Control del orden: elegir en cada paso cuántas columnas usar,
        según el coste por unidad de paso de cada orden (Deuflhard / Hairer).
  - M3. Probar otras secuencias de n (Romberg 2,4,8,16...; Bulirsch 2,4,6,8,12,16...).
  - M4. Rendimiento del propio código: evitar copias, vectorizar, Numba.
"""

import math

import numpy as np

VERSION = "Mara base"

# Secuencia de subpasos: armónica par de Deuflhard (2, 4, 6, 8, ...).
SECUENCIA_N = (2, 4, 6, 8, 10, 12, 14, 16)

# Control del paso (valores habituales en la literatura).
FACTOR_SEGURIDAD = 0.94   # algo menos de lo que pide la fórmula, para no rozar la tolerancia
FACTOR_MIN = 0.02         # como mucho, el paso se divide entre 50 de una vez
FACTOR_MAX = 4.0          # como mucho, el paso se multiplica por 4 de una vez


# ---------------------------------------------------------------------------
# Pieza 1: punto medio modificado de Gragg
# ---------------------------------------------------------------------------
def punto_medio_modificado(f, t, y, H, n):
    """
    Avanza y desde t hasta t + H con n subpasos de tamaño h = H / n.

        z0 = y
        z1 = z0 + h f(t, z0)                         (un paso de Euler para arrancar)
        z_{m+1} = z_{m-1} + 2 h f(t + m h, z_m)       (punto medio: salta sobre z_m)
        y(t+H) ≈ ( z_n + z_{n-1} + h f(t + H, z_n) ) / 2   (suavizado de Gragg)

    Por qué así: con n par, el error de este esquema es una serie solo en
    potencias PARES de h (h^2, h^4, ...). Eso hace que la extrapolación de
    Richardson gane dos órdenes por columna.

    Coste: n + 1 evaluaciones de f.
    """
    h = H / n
    z_ant = y                              # z_{m-1}
    z_act = y + h * f(t, y)                # z_m (empieza en z1)
    for m in range(1, n):
        z_ant, z_act = z_act, z_ant + 2.0 * h * f(t + m * h, z_act)
    # Al salir del bucle: z_act = z_n, z_ant = z_{n-1}
    return 0.5 * (z_ant + z_act + h * f(t + H, z_act))


# ---------------------------------------------------------------------------
# Pieza 2: extrapolación de Richardson
# ---------------------------------------------------------------------------
def extrapolar(tabla, ns):
    """
    Completa la última fila de la tabla de Richardson.

    tabla[i][j] = aproximación con n = ns[i], extrapolada j veces.
    Al llamar, la última fila solo tiene el valor sin extrapolar.

    Recurrencia (Aitken-Neville en h^2), con k = índice de la última fila:
        T[k][j] = T[k][j-1] + (T[k][j-1] - T[k-1][j-1]) / ((n_k / n_{k-j})^2 - 1)

    Cada columna elimina el siguiente término del error (h^2, h^4, ...).
    Devuelve la mejor aproximación, tabla[-1][-1].
    """
    k = len(tabla) - 1
    fila = tabla[k]
    for j in range(1, k + 1):
        cociente = (ns[k] / ns[k - j]) ** 2
        fila.append(fila[j - 1] + (fila[j - 1] - tabla[k - 1][j - 1]) / (cociente - 1.0))
    return fila[-1]


# ---------------------------------------------------------------------------
# Pieza 3: medida del error
# ---------------------------------------------------------------------------
def norma_error(y_mejor, y_anterior, y_inicio, rtol, atol):
    """
    Error estimado del paso, escalado por la tolerancia (<= 1: el paso vale).

    El error se estima como la diferencia entre las dos mejores
    extrapolaciones. Cada componente se divide por su tolerancia
    (atol + rtol * |valor|), así posiciones en km y velocidades en km/s
    se miden en la misma escala. Se usa la media cuadrática.
    """
    escala = atol + rtol * np.maximum(np.abs(y_inicio), np.abs(y_mejor))
    return float(np.sqrt(np.mean(((y_mejor - y_anterior) / escala) ** 2)))


# ---------------------------------------------------------------------------
# Pieza 4: elegir el paso siguiente
# ---------------------------------------------------------------------------
def nuevo_paso(H, error, k):
    """
    Nuevo tamaño de paso a partir del error obtenido con la columna k.

    El error de esa estimación crece como H^(2k+1). Para que el error
    siguiente sea ~1 (justo la tolerancia):
        H_nuevo = H * (1 / error)^(1 / (2k + 1))
    multiplicado por un factor de seguridad y acotado para evitar saltos bruscos.
    """
    if error == 0.0 or not math.isfinite(error):
        factor = FACTOR_MAX if error == 0.0 else FACTOR_MIN
    else:
        factor = FACTOR_SEGURIDAD * (1.0 / error) ** (1.0 / (2 * k + 1))
    return H * min(FACTOR_MAX, max(FACTOR_MIN, factor))


# ---------------------------------------------------------------------------
# Pieza 5: un paso GBS completo
# ---------------------------------------------------------------------------
def paso_gbs(f, t, y, H, rtol, atol):
    """
    Intenta avanzar de t a t + H: n = 2, 4, 6... hasta cumplir la tolerancia.

    Devuelve (aceptado, y_nuevo, error, k_usado). Si no se cumple la
    tolerancia con toda la secuencia, aceptado = False y hay que repetir
    el paso con un H menor.
    """
    tabla, ns = [], []
    error, k_usado = math.inf, 1
    y_mejor = y
    for k, n in enumerate(SECUENCIA_N):
        ns.append(n)
        tabla.append([punto_medio_modificado(f, t, y, H, n)])
        y_mejor = extrapolar(tabla, ns)
        if k >= 1:
            error = norma_error(y_mejor, tabla[-1][-2], y, rtol, atol)
            k_usado = k
            if error <= 1.0:
                return True, y_mejor, error, k_usado
    return False, y_mejor, error, k_usado


# ---------------------------------------------------------------------------
# Pieza 6: localizar un instante dentro de un paso (bisección)
# ---------------------------------------------------------------------------
def localizar(f, condicion, t, y, H, rtol, atol, tol_t):
    """
    Dentro del paso [t, t + H], busca el primer instante en que condicion(t, y)
    pasa de False a True, sabiendo que es False en t y True en t + H.

    Bisección: se integra desde (t, y) hasta el punto medio y se mira la
    condición allí. Cada prueba cuesta una integración corta (casi siempre un
    solo paso GBS), y sus evaluaciones de f se suman a las de la principal.
    Devuelve (t_encontrado, y_encontrado), a menos de tol_t del instante real.
    """
    a, b = 0.0, H
    y_b = None
    while b - a > tol_t:
        m = 0.5 * (a + b)
        _, Ym, _ = integrate(f, t, y, t + m, rtol, atol, H0=m)
        if condicion(t + m, Ym[-1]):
            b, y_b = m, Ym[-1]
        else:
            a = m
    if y_b is None:                          # el paso ya era más corto que tol_t
        _, Yb, _ = integrate(f, t, y, t + b, rtol, atol, H0=b)
        y_b = Yb[-1]
    return t + b, np.asarray(y_b, dtype=float)


# ---------------------------------------------------------------------------
# Pieza 7: ¿se ha cumplido la condición de parada dentro de este paso?
# ---------------------------------------------------------------------------
def buscar_parada(f, parada, dparada, t, y, t1, y1, rtol, atol, tol_t):
    """
    Comprueba si parada(t, y) llega a ser <= 0 en algún momento del paso [t, t1].

    Caso 1: parada(t1, y1) <= 0. Ha cruzado: se localiza el cruce.
    Caso 2: parada sigue > 0 al final, pero puede haber bajado de 0 y vuelto a
    subir dentro del paso. Es lo que pasa en una órbita que roza la superficie:
    el periapsis cae bajo el suelo solo unos segundos y un paso grande lo salta.
    Si se da dparada (la derivada de parada), un cambio de signo de - a + indica
    un mínimo dentro del paso: se localiza ese mínimo y, si allí parada <= 0,
    se localiza el cruce entre t y el mínimo.

    Devuelve (t_cruce, y_cruce) o None si no hay parada en este paso.
    """
    limite = None
    if parada(t1, y1) <= 0.0:
        limite = t1 - t
    elif dparada is not None and dparada(t, y) < 0.0 < dparada(t1, y1):
        # Hay un mínimo dentro del paso. Localizarlo cuesta evaluaciones de f, así
        # que antes se estima su valor con un polinomio cúbico de Hermite (usa g y
        # dg/dt en los dos extremos, que ya conocemos) y solo se localiza si el
        # mínimo estimado se acerca a 0. En una órbita estable no se gasta nada.
        H = t1 - t
        g0, g1 = parada(t, y), parada(t1, y1)
        d0, d1 = H * dparada(t, y), H * dparada(t1, y1)
        s = np.linspace(0.0, 1.0, 101)
        hermite = ((2*s**3 - 3*s**2 + 1) * g0 + (s**3 - 2*s**2 + s) * d0
                   + (-2*s**3 + 3*s**2) * g1 + (s**3 - s**2) * d1)
        if hermite.min() <= 0.25 * min(g0, g1):
            t_min, y_min = localizar(f, lambda tt, yy: dparada(tt, yy) >= 0.0,
                                     t, y, H, rtol, atol, tol_t)
            if parada(t_min, y_min) <= 0.0:
                limite = t_min - t
    if limite is None:
        return None
    return localizar(f, lambda tt, yy: parada(tt, yy) <= 0.0,
                     t, y, limite, rtol, atol, tol_t)


# ---------------------------------------------------------------------------
# Bucle principal
# ---------------------------------------------------------------------------
def integrate(f, t0, y0, tf, rtol=1e-10, atol=1e-10, H0=None, max_pasos=1_000_000,
              parada=None, dparada=None, tol_parada=1.0):
    y = np.asarray(y0, dtype=float).copy()
    t = float(t0)
    stats = {"version": VERSION, "nfev": 0, "n_aceptados": 0, "n_rechazados": 0,
             "parada": False, "t_parada": None}
    suma_k = 0

    def f_contada(tt, yy):
        stats["nfev"] += 1
        return np.asarray(f(tt, yy), dtype=float)

    if parada is not None and parada(t, y) <= 0.0:
        raise ValueError("La condición de parada ya se cumple en el instante inicial")

    # Paso inicial: si no se da, una fracción del intervalo (el control lo corrige enseguida).
    H = H0 if H0 is not None else (tf - t0) / 100.0
    T, Y = [t], [y.copy()]

    while t < tf:
        if stats["n_aceptados"] + stats["n_rechazados"] >= max_pasos:
            raise RuntimeError(f"Demasiados pasos ({max_pasos}) sin llegar a tf")
        if H < 1e-14 * max(1.0, abs(t)):
            raise RuntimeError(f"Paso demasiado pequeño en t = {t}: el problema puede ser rígido o singular")

        ultimo = t + H >= tf
        if ultimo:
            H = tf - t                       # el último paso acaba justo en tf

        # --- un paso de tamaño H
        aceptado, y_mejor, error, k_usado = paso_gbs(f_contada, t, y, H, rtol, atol)

        if aceptado:
            t_nuevo = tf if ultimo else t + H
            # --- ¿se ha cruzado la condición de parada dentro de este paso?
            if parada is not None:
                cruce = buscar_parada(f_contada, parada, dparada, t, y, t_nuevo, y_mejor,
                                      rtol, atol, tol_parada)
                if cruce is not None:
                    t_nuevo, y_mejor = cruce
                    stats["parada"], stats["t_parada"] = True, t_nuevo
            t = t_nuevo
            y = y_mejor
            T.append(t)
            Y.append(y.copy())
            stats["n_aceptados"] += 1
            suma_k += k_usado
            if stats["parada"]:
                break
        else:
            stats["n_rechazados"] += 1

        # --- tamaño del paso siguiente (también tras un rechazo, para reducirlo)
        H = nuevo_paso(H, error, k_usado)

    stats["k_medio"] = suma_k / max(1, stats["n_aceptados"])
    return np.array(T), np.array(Y), stats
