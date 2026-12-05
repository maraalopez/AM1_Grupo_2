"""
GBS — versión recomendada del grupo (= gbs_v4_secuencias.py)
=========================================================

Cambio respecto a v3:
  M3. Se elige la secuencia de subpasos de las mallas con secuencia=:
          "armonica"  2, 4, 6, 8, 10, ...       (la de siempre, por defecto)
          "romberg"   2, 4, 8, 16, 32, ...
          "bulirsch"  2, 4, 6, 8, 12, 16, 24, ...
      Reparten el trabajo de otra forma; cuál es mejor depende del problema
      y hay que medirlo (diagramas de trabajo-precisión).

Ya incluía:
  M1. f(t, u) una vez por paso.
  R.  Leap-frog y extrapolación con incrementos Z = U - u (menos redondeo).
  M2. Control del orden por coste (Hairer y Wanner). Antes se añadían mallas
      hasta que el error era aceptable. Ahora, tras cada paso aceptado, se
      calcula para cada número de columnas k:
          H_k  = paso que permitiría ese orden (según su error estimado)
          A_k  = evaluaciones de f que cuesta llegar a esa columna
          W_k  = A_k / H_k   -> coste por segundo de avance
      y el paso siguiente usa el k con menor W_k (subiendo o bajando una
      columna). Paso y orden se ajustan a la vez. Si un paso se rechaza,
      F0 = f(t, u) no se recalcula (el punto de partida es el mismo).
      Referencia: Hairer, Nørsett y Wanner, "Solving ODEs I", II.9 (ODEX).

Contrato común del grupo (lo usa propagate_custom del MCP):
    T, Y, stats = integrate(f, t0, y0, tf, rtol, atol)
Opcionales: t_out (instantes de salida), n_max_seq (mallas máximas L),
H0 (paso inicial), h_max (paso máximo), max_pasos, y la parada por choque
de Mara: parada=g(t, y), dparada=dg/dt, tol_parada (s) -> ver eventos.py.
stats: version, nfev, n_aceptados, n_rechazados, k_medio (mallas usadas de
media), h_min, h_max, parada (True si chocó) y t_parada.
Unidades con GMAT: km, km/s y s.
"""
from numpy import (array, zeros, full, sqrt, mean, maximum, inf, concatenate,
                   sort, log10)

from eventos import buscar_parada

VERSION = "gbs (= v4: base + M1 + R + M2 + M3)"


def secuencia_mallas(L, secuencia="armonica"):
    """N de cada malla (la malla tiene 2N subpasos)."""
    Ns = zeros(L, dtype=int)
    for k in range(L):
        if secuencia == "armonica":            # 2, 4, 6, 8, ...
            Ns[k] = k + 1
        elif secuencia == "romberg":           # 2, 4, 8, 16, ...
            Ns[k] = 2 ** k
        elif secuencia == "bulirsch":          # 2, 4, 6, 8, 12, 16, 24, ...
            Ns[k] = k + 1 if k < 3 else 2 * Ns[k - 2]
        else:
            raise ValueError("secuencia debe ser armonica, romberg o bulirsch")
    return Ns


def leapfrog_gragg(f, t, u, F0, H, N):
    """De t a t+H con 2N subpasos; devuelve el incremento suavizado Z* = U* - u."""
    h = H / (2 * N)
    Z = zeros((2 * N + 2, len(u)))            # R: Z[j] = U[j] - u  (Z[0] = 0)
    Z[1] = h * F0                             # M1: F0 ya calculada
    for j in range(1, 2 * N + 1):
        Z[j + 1] = Z[j - 1] + 2 * h * f(t + j * h, u + Z[j])
    return 0.25 * (Z[2 * N - 1] + 2 * Z[2 * N] + Z[2 * N + 1])


def extrapolar_a_cero(hs, Zs):
    """Z(0) = sum_j Z*_j l_j(0),  l_j(0) = prod_{k != j} x_k / (x_k - x_j),  x = h^2."""
    q = len(hs)
    x = hs ** 2
    resultado = zeros(len(Zs[0]))
    for j in range(q):
        lj = 1.0
        for k in range(q):
            if k != j:
                lj = lj * x[k] / (x[k] - x[j])
        resultado = resultado + lj * Zs[j]
    return resultado


def norma_error(error, u_antes, u_despues, rtol, atol):
    """Error normalizado (media cuadrática): <= 1 cumple la tolerancia."""
    escala = atol + rtol * maximum(abs(u_antes), abs(u_despues))
    return sqrt(mean((error / escala) ** 2))


def factor_paso(e, k):
    """Cuánto puede cambiar el paso con k columnas y error e (estimador de orden 2k-1)."""
    factor = 0.94 * (0.65 / max(e, 1e-16)) ** (1.0 / (2 * k - 1))
    return min(4.0, max(0.1, factor))


def gbs_paso(f, t, u, F0, H, k_obj, Ns, rtol, atol):
    """Intenta un paso H con k_obj columnas (ventana k_obj-1 ... k_obj+1).

    Devuelve (u_nuevo, k_aceptada, errores) con k_aceptada = 0 si se rechaza.
    errores[k] es el error con k columnas (k = 2, 3, ...).
    """
    L = len(Ns)
    k_max = min(k_obj + 1, L)
    hs = zeros(L)
    Zs = zeros((L, len(u)))
    errores = full(L + 1, inf)
    z_anterior = zeros(len(u))
    for k in range(1, k_max + 1):              # k = número de columnas
        N = Ns[k - 1]
        hs[k - 1] = H / (2 * N)
        Zs[k - 1] = leapfrog_gragg(f, t, u, F0, H, N)
        z_k = extrapolar_a_cero(hs[:k], Zs[:k])
        if k > 1:
            errores[k] = norma_error(z_k - z_anterior, u, u + z_k, rtol, atol)
            # Se acepta en la primera columna de la ventana que cumple
            if k >= k_obj - 1 and errores[k] <= 1.0:
                return u + z_k, k, errores
        z_anterior = z_k
    return u + z_k, 0, errores


def integrate(f, t0, y0, tf, rtol=1e-12, atol=1e-12, t_out=None, n_max_seq=8,
              H0=None, h_max=None, parada=None, dparada=None, tol_parada=1.0,
              max_pasos=1_000_000, h0=None, secuencia="armonica"):
    """Integra dy/dt = f(t, y) de t0 a tf. Devuelve (T, Y, stats). h0 = H0 (nombre antiguo)."""
    L = max(3, int(n_max_seq))
    Ns = secuencia_mallas(L, secuencia)
    # Coste acumulado A[k]: F0 + 2N evaluaciones por malla hasta la columna k
    A = zeros(L + 1)
    A[0] = 1
    for k in range(1, L + 1):
        A[k] = A[k - 1] + 2 * Ns[k - 1]

    stats = {"version": VERSION, "secuencia": secuencia, "nfev": 0, "n_aceptados": 0, "n_rechazados": 0,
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
    # Orden inicial según la tolerancia (como ODEX)
    k_obj = int(max(2, min(L - 1, -log10(rtol + 1e-40) * 0.6 + 1.5)))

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

    F0 = f_contada(t, u)
    while tf - t > 1e-12 * max(1.0, abs(tf)):
        if stats["n_aceptados"] + stats["n_rechazados"] >= max_pasos:
            raise RuntimeError(f"Demasiados pasos ({max_pasos}) sin llegar a tf")
        if H < 1e-14 * max(1.0, abs(t)):
            raise RuntimeError(f"Paso demasiado pequeño en t = {t}: problema rígido o singular")
        objetivo = t_salida[i_salida] if i_salida < len(t_salida) else tf
        H_paso = min(H, objetivo - t)

        u_nuevo, k, errores = gbs_paso(f_contada, t, u, F0, H_paso, k_obj, Ns, rtol, atol)

        if k > 0:
            # ---- paso aceptado ----
            t_nuevo = objetivo if H_paso >= objetivo - t else t + H_paso
            if parada is not None:            # ¿choque dentro de este paso? (eventos.py)
                cruce = buscar_parada(integrate, f_contada, parada, dparada, t, u, t_nuevo,
                                      u_nuevo, rtol, atol, tol_parada,
                                      {"n_max_seq": L, "secuencia": secuencia})
                if cruce is not None:
                    t_nuevo, u_nuevo = cruce
                    stats["parada"], stats["t_parada"] = True, t_nuevo
            t = t_nuevo
            u = u_nuevo
            stats["n_aceptados"] += 1
            stats["h_min"] = min(stats["h_min"], H_paso)
            stats["h_max"] = max(stats["h_max"], H_paso)
            suma_mallas += k

            guardar = t_out is None or stats["parada"]
            if i_salida < len(t_salida) and t >= t_salida[i_salida]:
                guardar = True
                i_salida += 1
            if guardar:
                if n_guardados == len(T):
                    T = concatenate((T, zeros(len(T))))
                    Y = concatenate((Y, zeros(Y.shape)))
                T[n_guardados] = t
                Y[n_guardados] = u
                n_guardados += 1
            if stats["parada"]:
                break
            F0 = f_contada(t, u)               # f al inicio del paso siguiente

            # ---- M2: elegir columnas y paso por coste W = A / H ----
            H_k = zeros(L + 1)
            W = full(L + 1, inf)
            for j in range(2, k + 1):
                H_k[j] = H_paso * factor_paso(errores[j], j)
                W[j] = A[j] / H_k[j]
            k_nuevo = k
            if k > 2 and W[k - 1] < 0.8 * W[k]:
                k_nuevo = k - 1                # bajar una columna sale más barato
            elif k < L and W[k] < 0.9 * W[k - 1]:
                k_nuevo = k + 1                # subir una columna
            if k_nuevo <= k:
                H_nuevo = H_k[k_nuevo]
            else:
                H_nuevo = H_k[k] * A[k + 1] / A[k]
            k_obj = min(max(k_nuevo, 2), L - 1)

            # Si el paso se recortó para caer en un instante de salida, no se encoge H
            if H_paso >= H or H_nuevo > H:
                H = H_nuevo
        else:
            # ---- paso rechazado: mismo t y u, F0 sirve ----
            stats["n_rechazados"] += 1
            k_ult = min(k_obj + 1, L)
            H = H_paso * min(factor_paso(errores[k_ult], k_ult), 0.7)

        if h_max is not None:
            H = min(H, h_max)

    stats["k_medio"] = suma_mallas / max(stats["n_aceptados"], 1)
    return T[:n_guardados], Y[:n_guardados], stats


# Nombre antiguo, por compatibilidad con los scripts anteriores
gbs_integrate = integrate
