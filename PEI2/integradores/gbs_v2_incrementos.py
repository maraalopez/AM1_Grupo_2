"""
GBS v2 — base + M1 + R (incrementos, menos redondeo)
====================================================

Cambio respecto a v1:
  R.  El leap-frog y la extrapolación trabajan con los INCREMENTOS
      Z[j] = U[j] - u en vez de con los estados U[j]. Matemáticamente es lo
      mismo, pero el estado mide miles de km y lo que avanza el satélite en un
      subpaso es mucho menor: sumar y restar números tan distintos pierde
      cifras. Con incrementos el redondeo es relativo a lo que avanza el
      paso, no al tamaño de la órbita.

Ya incluía (v1):
  M1. f(t, u) una vez por paso.

Algoritmo (apuntes de Noa):
  1. Mallas: el paso grande H se divide en 2N subpasos, N = 1, 2, ..., L
  2. Leap-frog en cada malla
  3. Suavizado de Gragg: U* = 1/4 (U[2N-1] + 2 U[2N] + U[2N+1])
  4. Extrapolación de Lagrange en x = h^2 hasta x = 0
  5. Se añaden mallas hasta que dos extrapolaciones seguidas coinciden
     dentro de la tolerancia; el paso H se adapta con el error.

Contrato común del grupo (lo usa propagate_custom del MCP):
    T, Y, stats = integrate(f, t0, y0, tf, rtol, atol)
Opcionales: t_out (instantes de salida), n_max_seq (mallas máximas L),
H0 (paso inicial), h_max (paso máximo), max_pasos, y la parada por choque
de Mara: parada=g(t, y), dparada=dg/dt, tol_parada (s) -> ver eventos.py.
stats: version, nfev, n_aceptados, n_rechazados, k_medio (mallas usadas de
media), h_min, h_max, parada (True si chocó) y t_parada.
Unidades con GMAT: km, km/s y s.
"""
from numpy import array, zeros, sqrt, mean, maximum, inf, concatenate, sort

from eventos import buscar_parada

VERSION = "v2 base + M1 + R"


def leapfrog_gragg(f, t, u, F0, H, N):
    """De t a t+H con 2N subpasos; devuelve el incremento suavizado Z* = U* - u."""
    h = H / (2 * N)
    Z = zeros((2 * N + 2, len(u)))            # R: Z[j] = U[j] - u  (Z[0] = 0)
    Z[1] = h * F0                             # M1: F0 ya calculada
    for j in range(1, 2 * N + 1):
        Z[j + 1] = Z[j - 1] + 2 * h * f(t + j * h, u + Z[j])
    return 0.25 * (Z[2 * N - 1] + 2 * Z[2 * N] + Z[2 * N + 1])


def extrapolar_a_cero(hs, Us):
    """U(0) = sum_j U*_j l_j(0),  l_j(0) = prod_{k != j} x_k / (x_k - x_j),  x = h^2."""
    q = len(hs)
    x = hs ** 2
    resultado = zeros(len(Us[0]))
    for j in range(q):
        lj = 1.0
        for k in range(q):
            if k != j:
                lj = lj * x[k] / (x[k] - x[j])
        resultado = resultado + lj * Us[j]
    return resultado


def norma_error(error, u_antes, u_despues, rtol, atol):
    """Error normalizado (media cuadrática): <= 1 cumple la tolerancia."""
    escala = atol + rtol * maximum(abs(u_antes), abs(u_despues))
    return sqrt(mean((error / escala) ** 2))


def gbs_paso(f, t, u, H, L, rtol, atol):
    """Un paso H añadiendo mallas hasta que converge: (u_nuevo, error, N)."""
    F0 = f(t, u)                              # M1: una sola vez por paso
    hs = zeros(L)
    Zs = zeros((L, len(u)))
    z_anterior = zeros(len(u))
    e = inf
    for k in range(L):
        N = k + 1                             # mallas de 2, 4, 6, ..., 2L subpasos
        hs[k] = H / (2 * N)
        Zs[k] = leapfrog_gragg(f, t, u, F0, H, N)
        z_k = extrapolar_a_cero(hs[:k + 1], Zs[:k + 1])   # R: incremento extrapolado
        if k > 0:
            # La diferencia entre dos extrapolaciones seguidas estima el error
            e = norma_error(z_k - z_anterior, u, u + z_k, rtol, atol)
            if e <= 1.0:
                return u + z_k, e, N
        z_anterior = z_k
    return u + z_k, e, L


def integrate(f, t0, y0, tf, rtol=1e-12, atol=1e-12, t_out=None, n_max_seq=8,
              H0=None, h_max=None, parada=None, dparada=None, tol_parada=1.0,
              max_pasos=1_000_000, h0=None):
    """Integra dy/dt = f(t, y) de t0 a tf. Devuelve (T, Y, stats). h0 = H0 (nombre antiguo)."""
    L = max(2, int(n_max_seq))
    stats = {"version": VERSION, "nfev": 0, "n_aceptados": 0, "n_rechazados": 0,
             "k_medio": 0.0, "h_min": inf, "h_max": 0.0, "parada": False, "t_parada": None}

    def f_contada(t, y):
        stats["nfev"] += 1
        return array(f(t, y), dtype=float)

    t = float(t0)
    u = array(y0, dtype=float)
    if parada is not None and parada(t, u) <= 0.0:
        raise ValueError("La condición de parada ya se cumple en el instante inicial")
    H0 = H0 if H0 is not None else h0
    H = H0 if H0 is not None else (tf - t0) / 100
    if h_max is not None:
        H = min(H, h_max)

    # Instantes de salida (array ordenado) y almacén de resultados
    if t_out is None:
        t_salida = zeros(0)
    else:
        t_salida = sort(array([tt for tt in t_out if t0 < tt <= tf], dtype=float))
    i_salida = 0
    T = zeros(len(t_salida) + 2 if t_out is not None else 1000)
    Y = zeros((len(T), len(u)))
    T[0] = t
    Y[0] = u
    n_guardados = 1
    suma_mallas = 0

    while tf - t > 1e-12 * max(1.0, abs(tf)):
        if stats["n_aceptados"] + stats["n_rechazados"] >= max_pasos:
            raise RuntimeError(f"Demasiados pasos ({max_pasos}) sin llegar a tf")
        if H < 1e-14 * max(1.0, abs(t)):
            raise RuntimeError(f"Paso demasiado pequeño en t = {t}: problema rígido o singular")
        objetivo = t_salida[i_salida] if i_salida < len(t_salida) else tf
        H_paso = min(H, objetivo - t)

        u_nuevo, e, N = gbs_paso(f_contada, t, u, H_paso, L, rtol, atol)

        # Nuevo paso: el estimador de error es de orden 2N-1
        factor = 0.9 * (1.0 / max(e, 1e-16)) ** (1.0 / (2 * N - 1))
        factor = min(4.0, max(0.2, factor))

        if e <= 1.0:
            # ---- paso aceptado ----
            t_nuevo = objetivo if H_paso >= objetivo - t else t + H_paso
            if parada is not None:            # ¿choque dentro de este paso? (eventos.py)
                cruce = buscar_parada(integrate, f_contada, parada, dparada, t, u, t_nuevo,
                                      u_nuevo, rtol, atol, tol_parada, {"n_max_seq": L})
                if cruce is not None:
                    t_nuevo, u_nuevo = cruce
                    stats["parada"], stats["t_parada"] = True, t_nuevo
            t = t_nuevo
            u = u_nuevo
            stats["n_aceptados"] += 1
            stats["h_min"] = min(stats["h_min"], H_paso)
            stats["h_max"] = max(stats["h_max"], H_paso)
            suma_mallas += N

            guardar = t_out is None or stats["parada"]
            if i_salida < len(t_salida) and t >= t_salida[i_salida]:
                guardar = True
                i_salida += 1
            if guardar:
                if n_guardados == len(T):                 # almacén lleno: se duplica
                    T = concatenate((T, zeros(len(T))))
                    Y = concatenate((Y, zeros(Y.shape)))
                T[n_guardados] = t
                Y[n_guardados] = u
                n_guardados += 1
            if stats["parada"]:
                break

            # Si el paso se recortó para caer en un instante de salida, se mantiene H
            if H_paso >= H:
                H = H_paso * factor
        else:
            # ---- paso rechazado: se repite con un paso más pequeño ----
            stats["n_rechazados"] += 1
            H = H_paso * factor

        if h_max is not None:
            H = min(H, h_max)

    stats["k_medio"] = suma_mallas / max(stats["n_aceptados"], 1)
    return T[:n_guardados], Y[:n_guardados], stats


# Nombre antiguo, por compatibilidad con los scripts anteriores
gbs_integrate = integrate
