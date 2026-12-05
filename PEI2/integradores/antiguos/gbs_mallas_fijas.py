"""
Integrador Gragg-Bulirsch-Stoer (GBS) con número de mallas fijo
===============================================================

Versión de referencia (la primera): usa siempre L mallas en cada paso.
Se conserva para compararla con gbs.py (control de orden) en los
diagramas de trabajo-precisión.

Sigue los apuntes paso a paso:
  1. Mallas: el paso grande H se divide en 2N subpasos, para N = 1, 2, ..., L
  2. Leap-frog en cada malla
  3. Suavizado de Gragg: U* = 1/4 (U_{2N-1} + 2 U_{2N} + U_{2N+1})
  4. Extrapolación a h -> 0 con un polinomio de Lagrange en x = h^2

Los estados son arrays, por ejemplo array([x, y, z, vx, vy, vz])
(km y km/s al usarlo con GMAT). f(t, U) tiene que devolver un array con
las derivadas, del mismo tamaño.
"""
from numpy import array, zeros, sqrt, mean, maximum, inf


# ---------------------------------------------------------------------------
# Pasos 2 y 3: leap-frog + suavizado de Gragg en UNA malla
# ---------------------------------------------------------------------------
def leapfrog_gragg(f, t, u, H, N):
    """Integra de t a t+H con 2N subpasos de leap-frog y devuelve U*."""
    h = H / (2 * N)

    # U[j] es el estado en t + j*h, para j = 0 ... 2N+1
    U = zeros((2 * N + 2, len(u)))

    U[0] = u                                  # U_0 = u^n
    U[1] = U[0] + h * f(t, U[0])              # U_1 = U_0 + h F(U_0)

    for j in range(1, 2 * N + 1):             # j = 1 ... 2N
        U[j + 1] = U[j - 1] + 2 * h * f(t + j * h, U[j])   # leap-frog

    # Suavizado de Gragg
    return 0.25 * (U[2 * N - 1] + 2 * U[2 * N] + U[2 * N + 1])


# ---------------------------------------------------------------------------
# Paso 4: extrapolación de Lagrange a x = h^2 = 0
# ---------------------------------------------------------------------------
def extrapolar_a_cero(hs, Us):
    """U(0) = sum_j U*_j l_j(0),  con  l_j(0) = prod_{k != j} x_k / (x_k - x_j).

    hs: array con los h de cada malla
    Us: array con el U* de cada malla (una fila por malla)
    """
    q = len(hs)                      # número de mallas
    x = hs ** 2

    resultado = zeros(len(Us[0]))
    for j in range(q):
        lj = 1.0                     # l_j(0)
        for k in range(q):
            if k != j:
                lj = lj * x[k] / (x[k] - x[j])
        resultado = resultado + lj * Us[j]
    return resultado


# ---------------------------------------------------------------------------
# Un paso grande completo (pasos 1 a 4)
# ---------------------------------------------------------------------------
def gbs_paso(f, t, u, H, L=8):
    """Avanza de t a t+H. Devuelve (solución, error estimado).

    Con N = 1..L se obtienen L valores U*. Extrapolando con todos y con
    todos menos el último, la diferencia entre ambos estima el error.
    """
    hs = zeros(L)                    # un h por malla
    Us = zeros((L, len(u)))          # un U* por malla (una fila cada uno)
    for k in range(L):
        N = k + 1                    # paso 1: mallas de 2, 4, 6, ..., 2L subpasos
        hs[k] = H / (2 * N)
        Us[k] = leapfrog_gragg(f, t, u, H, N)

    u_L = extrapolar_a_cero(hs, Us)                   # con todas las mallas
    if L == 1:                                        # sin extrapolar no hay error
        return u_L, None
    u_Lm1 = extrapolar_a_cero(hs[:L - 1], Us[:L - 1])  # con una malla menos
    return u_L, u_L - u_Lm1


# ---------------------------------------------------------------------------
# Integrador completo con paso adaptativo
# ---------------------------------------------------------------------------
def gbs_integrate(f, t0, u0, tf, rtol=1e-10, atol=1e-10,
                  h0=None, h_max=None, n_max_seq=8, t_out=None):
    """Integra du/dt = f(t, u) de t0 a tf con GBS de paso adaptativo.

    Entradas
      f          función f(t, u) -> array con du/dt
      t0, tf     tiempo inicial y final [s]
      u0         estado inicial (array)
      rtol, atol tolerancias relativa y absoluta
      h0         paso inicial [s] (None = (tf - t0)/100)
      h_max      paso máximo [s] (None = sin límite)
      n_max_seq  número de mallas L (2, 4, ..., 2L subpasos); mínimo 2
      t_out      instantes en los que se quiere la salida
                 (None = guardar todos los pasos)

    Salidas
      ts     array de tiempos
      Us     array de estados (una fila por cada tiempo)
      stats  diccionario: pasos, rechazos, evaluaciones de f, paso mín/máx
    """
    L = n_max_seq
    orden = 2 * L - 1                # orden del estimador de error

    # Contador de evaluaciones de f (es la medida del coste)
    stats = {"n_steps": 0, "n_rejected": 0, "n_feval": 0,
             "h_min": inf, "h_max": 0.0}
    def f_contada(t, u):
        stats["n_feval"] += 1
        return array(f(t, u), dtype=float)

    t = t0
    u = array(u0, dtype=float)
    H = h0 if h0 is not None else (tf - t0) / 100
    if h_max is not None:
        H = min(H, h_max)

    # Resultados: como con paso adaptativo no sabemos cuántos pasos habrá,
    # los vamos añadiendo y al final se convierten en arrays
    ts = [t]
    Us = [u]
    if t_out is None:
        pendientes = []                       # sin instantes forzados
    else:
        pendientes = sorted(tt for tt in t_out if t0 < tt <= tf)

    while tf - t > 1e-12 * max(1.0, abs(tf)):
        # Siguiente instante al que hay que llegar exactamente
        objetivo = pendientes[0] if pendientes else tf
        H_paso = min(H, objetivo - t)

        u_nuevo, error = gbs_paso(f_contada, t, u, H_paso, L)

        # Error normalizado (media cuadrática): <= 1 cumple la tolerancia
        escala = atol + rtol * maximum(abs(u), abs(u_nuevo))
        e = sqrt(mean((error / escala) ** 2))

        # Cuánto cambiar el paso (con margen de seguridad y límites)
        factor = 0.9 * (1.0 / max(e, 1e-16)) ** (1.0 / orden)
        factor = min(4.0, max(0.2, factor))

        if e <= 1.0:
            # ---- paso aceptado ----
            t = t + H_paso
            u = u_nuevo
            stats["n_steps"] += 1
            stats["h_min"] = min(stats["h_min"], H_paso)
            stats["h_max"] = max(stats["h_max"], H_paso)

            if t_out is None:
                ts.append(t)
                Us.append(u)
            elif pendientes and abs(t - pendientes[0]) < 1e-9 * max(1.0, abs(t)):
                ts.append(t)
                Us.append(u)
                pendientes.pop(0)

            # Si el paso se recortó para caer en un instante de salida,
            # mantenemos H; si no, lo ajustamos
            if H_paso >= H:
                H = H_paso * factor
        else:
            # ---- paso rechazado: se repite con un paso más pequeño ----
            stats["n_rejected"] += 1
            H = H_paso * factor

        if h_max is not None:
            H = min(H, h_max)

    return array(ts), array(Us), stats


# Contrato común del grupo: T, Y, stats = integrate(f, t0, y0, tf, rtol, atol)
integrate = gbs_integrate
