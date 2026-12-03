"""
gbs.py  -  Integrador Gragg-Bulirsch-Stoer (GBS) con paso adaptativo
=====================================================================
Contrato que pide la guía (lo usará la herramienta MCP propagate_custom):

    T, Y, stats = integrate(f, t0, y0, tf, rtol, atol)

      f(t, y) -> dy/dt      (la física; puede venir de GMAT o de Python)
      T      : instantes aceptados             (N,)
      Y      : estados en esos instantes       (N, n)
      stats  : nfev, pasos aceptados/rechazados, nivel medio de extrapolación

Método en cada paso H:
  1) Punto medio modificado (Gragg) con n = 2, 4, 6, ... subpasos.
     Su error solo tiene potencias pares de h -> c1 h^2 + c2 h^4 + ...
  2) Extrapolación de Richardson en h^2 hacia h = 0 (tabla de Aitken-Neville).
  3) Error = diferencia entre las dos últimas columnas de la tabla.
     Si error <= 1 (normalizado con rtol/atol) se acepta; si no, se reduce H.
"""
import numpy as np

K_MAX = 8                                   # filas máximas de la tabla
SECUENCIA = [2 * (j + 1) for j in range(K_MAX)]   # 2, 4, 6, ..., 16


def punto_medio_modificado(f, t, y, H, n, stats):
    h = H / n
    z_ant = y
    z = y + h * f(t, y)
    for m in range(1, n):
        z_ant, z = z, z_ant + 2 * h * f(t + m * h, z)
    stats["nfev"] += n + 1
    return 0.5 * (z + z_ant + h * f(t + H, z))


def paso_gbs(f, t, y, H, rtol, atol, stats):
    """Un paso de tamaño H. Devuelve (y_nuevo, error_normalizado, k_usado)."""
    escala = atol + rtol * np.abs(y)
    T = []
    err = np.inf
    for k in range(K_MAX):
        fila = [punto_medio_modificado(f, t, y, H, SECUENCIA[k], stats)]
        for j in range(1, k + 1):
            r = (SECUENCIA[k] / SECUENCIA[k - j])**2
            fila.append(fila[j - 1] + (fila[j - 1] - T[k - 1][j - 1]) / (r - 1))
        T.append(fila)
        if k >= 1:
            err = np.sqrt(np.mean(((fila[k] - fila[k - 1]) / escala)**2))
            if err <= 1.0:
                return fila[k], err, k
    return T[-1][-1], err, K_MAX - 1


def integrate(f, t0, y0, tf, rtol=1e-10, atol=1e-10, h0=None, h_max=None):
    y = np.array(y0, dtype=float)
    t = float(t0)
    H = h0 if h0 is not None else (tf - t0) / 100
    h_max = h_max if h_max is not None else abs(tf - t0)
    stats = {"nfev": 0, "aceptados": 0, "rechazados": 0, "suma_k": 0}
    T, Y = [t], [y.copy()]

    while t < tf:
        H = min(H, tf - t, h_max)
        y_nuevo, err, k = paso_gbs(f, t, y, H, rtol, atol, stats)
        orden = 2 * k + 1
        if err <= 1.0:                                   # paso aceptado
            t, y = t + H, y_nuevo
            T.append(t); Y.append(y.copy())
            stats["aceptados"] += 1
            stats["suma_k"] += k + 1
            factor = 0.9 * max(err, 1e-10)**(-1.0 / orden)
            H *= min(4.0, max(0.5, factor))
        else:                                            # paso rechazado
            stats["rechazados"] += 1
            H *= 0.5
            if H < 1e-12 * max(1.0, abs(t)):
                raise RuntimeError("GBS: paso demasiado pequeño")

    stats["nivel_medio"] = stats.pop("suma_k") / max(stats["aceptados"], 1)
    return np.array(T), np.array(Y), stats


# --------------------------------------------------------------------------
# Autoprueba: dos cuerpos en Python contra la solución analítica
# --------------------------------------------------------------------------
if __name__ == "__main__":
    MU = 398600.4415

    def f_dos_cuerpos(t, y):
        r = y[:3]
        return np.concatenate([y[3:], -MU * r / np.linalg.norm(r)**3])

    # Órbita circular a 7000 km: la solución exacta es una circunferencia
    r0 = 7000.0
    v0 = np.sqrt(MU / r0)
    y0 = [r0, 0, 0, 0, v0, 0]
    periodo = 2 * np.pi * np.sqrt(r0**3 / MU)

    for tol in [1e-6, 1e-9, 1e-12]:
        T, Y, st = integrate(f_dos_cuerpos, 0.0, y0, periodo, rtol=tol, atol=tol)
        err = np.linalg.norm(Y[-1, :3] - np.array([r0, 0, 0])) * 1e3
        print(f"tol={tol:.0e}  error tras 1 órbita = {err:10.3e} m   "
              f"nfev={st['nfev']:6d}  pasos={st['aceptados']:4d}  "
              f"rechazos={st['rechazados']}  nivel medio={st['nivel_medio']:.1f}")
