"""
Integrador Gragg-Bulirsch-Stoer (GBS) con control de paso y de orden
====================================================================

Sigue los apuntes paso a paso:
  1. Mallas: el paso grande H se divide en 2N subpasos, para N = 1, 2, ..., L
  2. Leap-frog en cada malla
  3. Suavizado de Gragg: U* = 1/4 (U_{2N-1} + 2 U_{2N} + U_{2N+1})
  4. Extrapolación a h -> 0 con un polinomio de Lagrange en x = h^2

Mejoras respecto a la versión de mallas fijas (gbs_mallas_fijas.py):
  M1. f(t, u) al principio del paso se calcula una vez y se reutiliza en todas
      las mallas (todas empiezan con U_1 = U_0 + h F(U_0)).
  M2. Control de orden: las mallas se añaden de una en una y el paso se acepta
      en cuanto dos extrapolaciones seguidas coinciden dentro de la tolerancia.
      Con pasos cortos se usan pocas mallas, lo que además evita que la
      extrapolación de orden alto amplifique el error de redondeo.

Contrato común del grupo (lo usa la herramienta propagate_custom del MCP):
    T, Y, stats = integrate(f, t0, y0, tf, rtol, atol)
Argumentos opcionales: t_out (instantes de salida), n_max_seq (mallas máximas L),
h0 (paso inicial) y h_max (paso máximo).

Unidades al usarlo con GMAT: km, km/s y segundos.
"""
from numpy import array, zeros, sqrt, mean, maximum, inf


# ---------------------------------------------------------------------------
# Pasos 2 y 3: leap-frog + suavizado de Gragg en UNA malla
# ---------------------------------------------------------------------------
def leapfrog_gragg(f, t, u, F0, H, N):
    """Integra de t a t+H con 2N subpasos de leap-frog y devuelve U*.

    F0 = f(t, u) ya calculada (es la misma para todas las mallas).
    """
    h = H / (2 * N)

    # U[j] es el estado en t + j*h, para j = 0 ... 2N+1
    U = zeros((2 * N + 2, len(u)))

    U[0] = u                                  # U_0 = u^n
    U[1] = U[0] + h * F0                      # U_1 = U_0 + h F(U_0)

    for j in range(1, 2 * N + 1):             # j = 1 ... 2N
        U[j + 1] = U[j - 1] + 2 * h * f(t + j * h, U[j])   # leap-frog

    # Suavizado de Gragg
    return 0.25 * (U[2 * N - 1] + 2 * U[2 * N] + U[2 * N + 1])


# ---------------------------------------------------------------------------
# Paso 4: extrapolación de Lagrange a x = h^2 = 0
# ---------------------------------------------------------------------------
def extrapolar_a_cero(hs, Us):
    """U(0) = sum_j U*_j l_j(0),  con  l_j(0) = prod_{k != j} x_k / (x_k - x_j)."""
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
    """Error normalizado (media cuadrática): <= 1 significa que cumple la tolerancia."""
    escala = atol + rtol * maximum(abs(u_antes), abs(u_despues))
    return sqrt(mean((error / escala) ** 2))


# ---------------------------------------------------------------------------
# Un paso grande con control de orden (pasos 1 a 4)
# ---------------------------------------------------------------------------
def gbs_paso(f, t, u, H, L, rtol, atol):
    """Avanza de t a t+H añadiendo mallas hasta que el error converge.

    Devuelve (solución, error normalizado, mallas usadas).
    """
    F0 = f(t, u)                              # M1: una sola vez por paso
    hs = zeros(L)
    Us = zeros((L, len(u)))
    u_anterior = None
    e = inf
    for k in range(L):
        N = k + 1                             # mallas de 2, 4, 6, ..., 2L subpasos
        hs[k] = H / (2 * N)
        Us[k] = leapfrog_gragg(f, t, u, F0, H, N)
        u_k = extrapolar_a_cero(hs[:k + 1], Us[:k + 1])
        if u_anterior is not None:
            # M2: la diferencia entre dos extrapolaciones seguidas estima el error
            e = norma_error(u_k - u_anterior, u, u_k, rtol, atol)
            if e <= 1.0:
                return u_k, e, N
        u_anterior = u_k
    return u_k, e, L


# ---------------------------------------------------------------------------
# Integrador completo con paso y orden adaptativos
# ---------------------------------------------------------------------------
def integrate(f, t0, y0, tf, rtol=1e-12, atol=1e-12, t_out=None, n_max_seq=8,
              h0=None, h_max=None):
    """Integra dy/dt = f(t, y) de t0 a tf con GBS.

    Entradas
      f          función f(t, y) -> array con dy/dt
      t0, tf     tiempo inicial y final [s]
      y0         estado inicial (array)
      rtol, atol tolerancias relativa y absoluta
      t_out      instantes en los que se quiere la salida (None = cada paso)
      n_max_seq  número máximo de mallas L (2, 4, ..., 2L subpasos); mínimo 2
      h0, h_max  paso inicial y paso máximo [s] (opcionales)

    Salidas
      T      array de tiempos
      Y      array de estados (una fila por tiempo)
      stats  diccionario: pasos aceptados y rechazados, evaluaciones de f,
             pasos mínimo y máximo, mallas usadas de media
    """
    L = max(2, int(n_max_seq))
    stats = {"n_steps": 0, "n_rejected": 0, "n_feval": 0,
             "h_min": inf, "h_max": 0.0, "mallas_media": 0.0}

    def f_contada(t, y):
        stats["n_feval"] += 1
        return array(f(t, y), dtype=float)

    t = float(t0)
    u = array(y0, dtype=float)
    H = h0 if h0 is not None else (tf - t0) / 100
    if h_max is not None:
        H = min(H, h_max)

    ts = [t]
    Us = [u]
    pendientes = [] if t_out is None else sorted(float(tt) for tt in t_out if t0 < tt <= tf)
    suma_mallas = 0

    while tf - t > 1e-12 * max(1.0, abs(tf)):
        objetivo = pendientes[0] if pendientes else tf
        H_paso = min(H, objetivo - t)

        u_nuevo, e, N = gbs_paso(f_contada, t, u, H_paso, L, rtol, atol)

        # Nuevo paso: el estimador de error es de orden 2N-1
        factor = 0.9 * (1.0 / max(e, 1e-16)) ** (1.0 / (2 * N - 1))
        factor = min(4.0, max(0.2, factor))

        if e <= 1.0:
            # ---- paso aceptado ----
            t = t + H_paso
            u = u_nuevo
            stats["n_steps"] += 1
            stats["h_min"] = min(stats["h_min"], H_paso)
            stats["h_max"] = max(stats["h_max"], H_paso)
            suma_mallas += N

            if t_out is None:
                ts.append(t)
                Us.append(u)
            elif pendientes and abs(t - pendientes[0]) < 1e-9 * max(1.0, abs(t)):
                ts.append(t)
                Us.append(u)
                pendientes.pop(0)

            # Si el paso se recortó para caer en un instante de salida, se mantiene H.
            # Si convergió con pocas mallas, el paso puede crecer: así el integrador
            # tiende a trabajar con el número de mallas más eficiente.
            if H_paso >= H:
                H = H_paso * factor
        else:
            # ---- paso rechazado: se repite con un paso más pequeño ----
            stats["n_rejected"] += 1
            H = H_paso * factor

        if h_max is not None:
            H = min(H, h_max)

    stats["mallas_media"] = suma_mallas / max(stats["n_steps"], 1)
    return array(ts), array(Us), stats


# Nombre antiguo, por compatibilidad con los scripts anteriores
gbs_integrate = integrate
