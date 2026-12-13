"""Gráficas de los resultados de propagate_custom (nuestro GBS con la física de GMAT).

Se ejecuta en el servidor (que tiene matplotlib), no en el worker de GMAT.
Lee la carpeta de resultados de una llamada: result.json, la efeméride CSV y,
si existe, history.csv.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from .errors import GmatError

# Constantes que usa GMAT por defecto
CUERPOS = {
    "Earth": {"mu": 398600.4415, "radio": 6378.1363, "nombre": "Tierra",
              "textura": "ModifiedBlueMarble.jpg"},
    "Luna": {"mu": 4902.8005821478, "radio": 1738.2, "nombre": "Luna",
             "textura": "Moon_HermesCelestiaMotherlode.jpg"},
}


def buscar_resultado(carpeta_custom: Path, output_dir: str | None) -> dict:
    """result.json de una llamada a propagate_custom (por defecto, la más reciente)."""
    if output_dir:
        carpeta = Path(output_dir)
        if carpeta.parent.resolve() != carpeta_custom.resolve():
            carpeta = carpeta_custom / carpeta.name
    else:
        carpetas = sorted((p for p in carpeta_custom.glob("*") if (p / "result.json").is_file()),
                          key=lambda p: (p / "result.json").stat().st_mtime)
        if not carpetas:
            raise GmatError("RESULTS_UNAVAILABLE", "Esta sesión no tiene resultados de propagate_custom")
        carpeta = carpetas[-1]
    archivo = carpeta / "result.json"
    if not archivo.is_file():
        raise GmatError("INVALID_ARGUMENT", f"No hay result.json en {carpeta}")
    resultado = json.loads(archivo.read_text(encoding="utf-8"))
    resultado["_carpeta"] = str(carpeta)
    return resultado


def leer_efemeride(resultado: dict):
    """(t [s], A1ModJulian, estados [km, km/s]) de la efeméride CSV."""
    from numpy import loadtxt

    csv = (resultado.get("ephemeris") or {}).get("csv")
    if not csv or not Path(csv).is_file():
        raise GmatError("RESULTS_UNAVAILABLE",
                        "Ese resultado no tiene efeméride CSV: repetir con ephemeris_step_s > 0")
    datos = loadtxt(csv, delimiter=",", skiprows=1, ndmin=2)
    return datos[:, 0], datos[:, 1], datos[:, 2:8], Path(csv)


def leer_historia(resultado: dict):
    """(t [s], estados) de history.csv; si no hay, de la efeméride."""
    from numpy import loadtxt

    ruta = (resultado.get("history") or {}).get("path")
    if ruta and Path(ruta).is_file():
        datos = loadtxt(ruta, delimiter=",", skiprows=1, ndmin=2)
        return datos[:, 0], datos[:, 1:7], Path(ruta)
    t, _, X, ruta = leer_efemeride(resultado)
    return t, X, ruta


def dias_j2000(a1_mjd):
    """Días desde J2000 (TDB ~ A1, A1 = TAI + 0.0343817 s, TAI - UTC = 37 s)."""
    return a1_mjd + 2430000.0 - (37.0 + 0.0343817) / 86400.0 - 2451545.0


def _argumentos_luna(d):
    """Ángulos E1..E13 del modelo IAU (WGCCRE 2009) de orientación de la Luna, en rad."""
    from numpy import radians

    tabla = {1: (125.045, -0.0529921), 2: (250.089, -0.1059842), 3: (260.008, 13.0120009),
             4: (176.625, 13.3407154), 5: (357.529, 0.9856003), 6: (311.589, 26.4057084),
             7: (134.963, 13.0649930), 8: (276.617, 0.3287146), 9: (34.226, 1.7484877),
             10: (15.134, -0.1589763), 11: (119.743, 0.0036096), 12: (239.961, 0.1643573),
             13: (25.053, 12.9590088)}
    return {k: radians(a + b * d) for k, (a, b) in tabla.items()}


def polo_luna(d):
    """(alfa0, delta0) del polo norte lunar en grados, con los términos periódicos IAU.

    Sin ellos la inclinación sobre el ecuador lunar sale hasta 0,9 grados distinta de la de
    GMAT (ejes Equator de Luna); con ellos coincide a unas centésimas de grado.
    """
    from numpy import cos, sin

    E = _argumentos_luna(d)
    T = d / 36525.0
    alfa = (269.9949 + 0.0031 * T - 3.8787 * sin(E[1]) - 0.1204 * sin(E[2]) + 0.0700 * sin(E[3])
            - 0.0172 * sin(E[4]) + 0.0072 * sin(E[6]) - 0.0052 * sin(E[10]) + 0.0043 * sin(E[13]))
    delta = (66.5392 + 0.0130 * T + 1.5419 * cos(E[1]) + 0.0239 * cos(E[2]) - 0.0278 * cos(E[3])
             + 0.0068 * cos(E[4]) - 0.0029 * cos(E[6]) + 0.0009 * cos(E[7]) + 0.0008 * cos(E[10])
             - 0.0009 * cos(E[13]))
    return alfa, delta


def angulo_rotacion_grados(cuerpo: str, a1_mjd):
    """Ángulo de rotación del cuerpo respecto a los ejes MJ2000Eq (aproximado).

    Tierra: tiempo sidéreo medio de Greenwich (IAU 1982).
    Luna: modelo IAU (WGCCRE 2009) de W, con sus términos periódicos.
    """
    from numpy import sin

    d = dias_j2000(a1_mjd)
    if cuerpo == "Luna":
        E = _argumentos_luna(d)
        W = (38.3213 + 13.17635815 * d - 1.4e-12 * d**2 + 3.5610 * sin(E[1]) + 0.1208 * sin(E[2])
             - 0.0642 * sin(E[3]) + 0.0158 * sin(E[4]) + 0.0252 * sin(E[5]) - 0.0066 * sin(E[6])
             - 0.0047 * sin(E[7]) - 0.0046 * sin(E[8]) + 0.0028 * sin(E[9]) + 0.0052 * sin(E[10])
             + 0.0040 * sin(E[11]) + 0.0019 * sin(E[12]) - 0.0044 * sin(E[13]))
        return W % 360.0
    T = d / 36525.0
    return (280.46061837 + 360.98564736629 * d + 0.000387933 * T**2 - T**3 / 38710000.0) % 360.0


def ejes_ecuador(cuerpo: str, a1_mjd):
    """Ejes (x, y, z) del ecuador del cuerpo en MJ2000Eq, uno por instante (n x 3 cada uno).

    z = polo norte del cuerpo; x = nodo ascendente de su ecuador sobre el ecuador de J2000
    (como los ejes Equator de GMAT). Para la Tierra son los propios ejes MJ2000Eq.
    """
    from numpy import atleast_1d, cos, ones_like, radians, sin, stack, zeros_like

    a1 = atleast_1d(a1_mjd).astype(float)
    if cuerpo != "Luna":
        uno, cero = ones_like(a1), zeros_like(a1)
        return (stack([uno, cero, cero], axis=1), stack([cero, uno, cero], axis=1),
                stack([cero, cero, uno], axis=1))
    alfa, delta = polo_luna(dias_j2000(a1))
    a0, d0 = radians(alfa), radians(delta)
    x = stack([-sin(a0), cos(a0), zeros_like(a0)], axis=1)
    z = stack([cos(d0) * cos(a0), cos(d0) * sin(a0), sin(d0)], axis=1)
    y = stack([z[:, 1] * x[:, 2] - z[:, 2] * x[:, 1], z[:, 2] * x[:, 0] - z[:, 0] * x[:, 2],
               z[:, 0] * x[:, 1] - z[:, 1] * x[:, 0]], axis=1)
    return x, y, z


def a_ejes_del_cuerpo(cuerpo: str, X, a1):
    """Posiciones en ejes fijos al cuerpo (para la traza): lon, lat en grados."""
    from numpy import arcsin, arctan2, degrees, stack, sum as suma
    from numpy.linalg import norm

    r = X[:, :3]
    if cuerpo == "Luna":
        # Ejes del ecuador lunar de cada instante (polo IAU con términos periódicos);
        # desde su eje x mide la IAU el ángulo W
        x1, y1, z1 = ejes_ecuador(cuerpo, a1)
        r = stack([suma(r * x1, axis=1), suma(r * y1, axis=1), suma(r * z1, axis=1)], axis=1)
    lon = (degrees(arctan2(r[:, 1], r[:, 0])) - angulo_rotacion_grados(cuerpo, a1) + 180) % 360 - 180
    lat = degrees(arcsin(r[:, 2] / norm(r, axis=1)))
    return lon, lat


def elementos(X, mu):
    """Excentricidad y radio del periapsis de cada estado (órbita osculadora)."""
    from numpy import cross, sqrt, sum as suma
    from numpy.linalg import norm

    r, v = X[:, :3], X[:, 3:6]
    rn = norm(r, axis=1)
    h = cross(r, v)
    e_vec = cross(v, h) / mu - r / rn[:, None]
    e = norm(e_vec, axis=1)
    a = 1.0 / (2.0 / rn - suma(v * v, axis=1) / mu)
    return e, a * (1.0 - e)


def elementos_keplerianos(X, mu, ejes):
    """a, e, i, RAAN, AOP (grados) respecto al ecuador dado por ejes = (x, y, z) por instante."""
    from numpy import arccos, arctan2, clip, cross, degrees, stack, sum as suma
    from numpy.linalg import norm

    x1, y1, z1 = ejes
    r = stack([suma(X[:, :3] * x1, axis=1), suma(X[:, :3] * y1, axis=1),
               suma(X[:, :3] * z1, axis=1)], axis=1)
    v = stack([suma(X[:, 3:6] * x1, axis=1), suma(X[:, 3:6] * y1, axis=1),
               suma(X[:, 3:6] * z1, axis=1)], axis=1)
    rn = norm(r, axis=1)
    h = cross(r, v)
    hn = norm(h, axis=1)
    e_vec = cross(v, h) / mu - r / rn[:, None]
    e = norm(e_vec, axis=1)
    a = 1.0 / (2.0 / rn - suma(v * v, axis=1) / mu)
    inc = degrees(arccos(clip(h[:, 2] / hn, -1.0, 1.0)))
    nodo = stack([-h[:, 1], h[:, 0], 0.0 * h[:, 0]], axis=1)       # z x h
    raan = degrees(arctan2(nodo[:, 1], nodo[:, 0])) % 360.0
    nn = norm(nodo, axis=1)
    cos_w = suma(nodo * e_vec, axis=1) / (nn * e)
    aop = degrees(arccos(clip(cos_w, -1.0, 1.0)))
    aop = aop * (e_vec[:, 2] >= 0) + (360.0 - aop) * (e_vec[:, 2] < 0)
    return a, e, inc, raan, aop


def leer_informe_gmat(ruta: Path):
    """Informe de GMAT (ReportFile): {"dias": ..., "X".."VZ": ...} si tiene esas columnas.

    Acepta la cabecera repetida y las fechas Gregorian (4 palabras). Tiempo: columna
    «dias», *.ElapsedDays o *.ElapsedSecs. Estado: las primeras columnas *.X ... *.VZ.
    """
    from numpy import array

    lineas = Path(ruta).read_text(encoding="utf-8", errors="ignore").splitlines()
    if not lineas:
        raise GmatError("INVALID_ARGUMENT", f"Informe vacío: {ruta}")
    cabecera = lineas[0].split()
    posicion, desplazamiento = {}, 0
    for k, nombre in enumerate(cabecera):
        posicion[nombre] = k + desplazamiento
        if nombre.endswith("Gregorian"):
            desplazamiento += 3
    def columna(sufijo):
        nombres = [n for n in cabecera if n == sufijo or n.endswith("." + sufijo)]
        return posicion[nombres[0]] if nombres else None
    t_dias = columna("dias")
    escala = 1.0
    if t_dias is None:
        t_dias = columna("ElapsedDays")
    if t_dias is None:
        t_dias, escala = columna("ElapsedSecs"), 1.0 / 86400.0
    estado = [columna(c) for c in ("X", "Y", "Z", "VX", "VY", "VZ")]
    if t_dias is None or None in estado:
        raise GmatError("INVALID_ARGUMENT",
                        "El informe de GMAT necesita una columna de tiempo (dias, ElapsedDays o "
                        "ElapsedSecs) y el estado cartesiano X..VZ en el sistema del cuerpo central")
    filas = [l.split() for l in lineas if l[:1].isdigit() or l[:1] == "-"]
    necesarias = [t_dias] + estado
    datos = array([[float(p[i]) for i in necesarias] for p in filas if len(p) > max(necesarias)])
    if not len(datos):
        raise GmatError("INVALID_ARGUMENT", f"El informe no tiene filas numéricas: {ruta}")
    return datos[:, 0] * escala, datos[:, 1:7]


def hermite(t, X, t_nuevo):
    """Interpola estados (posición con su velocidad) con polinomios cúbicos de Hermite."""
    from numpy import clip, searchsorted

    k = clip(searchsorted(t, t_nuevo) - 1, 0, len(t) - 2)
    h = (t[k + 1] - t[k])[:, None]
    s = ((t_nuevo - t[k])[:, None]) / h
    p0, p1, v0, v1 = X[k, :3], X[k + 1, :3], X[k, 3:6], X[k + 1, 3:6]
    h00, h10, h01, h11 = 2 * s**3 - 3 * s**2 + 1, s**3 - 2 * s**2 + s, -2 * s**3 + 3 * s**2, s**3 - s**2
    pos = h00 * p0 + h10 * h * v0 + h01 * p1 + h11 * h * v1
    d00, d10, d01, d11 = 6 * s**2 - 6 * s, 3 * s**2 - 4 * s + 1, -6 * s**2 + 6 * s, 3 * s**2 - 2 * s
    vel = (d00 * p0 + d01 * p1) / h + d10 * v0 + d11 * v1
    return pos, vel


def kepler(x0, t, mu):
    """Solución exacta de dos cuerpos (órbita elíptica) con las funciones f y g."""
    from numpy import arctan2, array, cos, dot, sin, sqrt, zeros
    from numpy.linalg import norm

    r0, v0 = array(x0[:3]), array(x0[3:])
    r = norm(r0)
    a = 1.0 / (2.0 / r - dot(v0, v0) / mu)
    if a <= 0:
        raise GmatError("INVALID_ARGUMENT", "La comparación analítica solo admite órbitas elípticas")
    n = sqrt(mu / a**3)
    e_cosE0 = 1 - r / a
    e_sinE0 = dot(r0, v0) / sqrt(mu * a)
    E0 = arctan2(e_sinE0, e_cosE0)
    e = sqrt(e_cosE0**2 + e_sinE0**2)
    M0 = E0 - e_sinE0
    salida = zeros((len(t), 3))
    for k, tk in enumerate(t):
        M = M0 + n * tk
        E = M
        for _ in range(50):  # Newton
            dE = (E - e * sin(E) - M) / (1 - e * cos(E))
            E -= dE
            if abs(dE) < 1e-15:
                break
        dE = E - E0
        f = 1 - a / r * (1 - cos(dE))
        g = tk - (dE - sin(dE)) / n
        salida[k] = f * r0 + g * v0
    return salida


def dibujar(resultado: dict, kind: str, texturas: Path, estacion, mu: float | None,
            informe_gmat: str | None = None) -> dict:
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import patheffects
    from matplotlib import pyplot as plt
    from numpy import abs as np_abs, arange, diff, flatnonzero, maximum, median, ptp, split
    from numpy.linalg import norm

    cuerpo = resultado.get("central_body", "Earth")
    datos = CUERPOS.get(cuerpo, {"mu": None, "radio": None, "nombre": cuerpo, "textura": None})
    mu = mu or datos["mu"]
    integrador = resultado.get("integrator", "?")
    carpeta = Path(resultado["_carpeta"])
    fig = plt.figure(figsize=(10, 7.5) if kind == "keplerian" else (9, 6), layout="constrained")
    extra = {}
    try:
        if kind == "orbit_3d":
            t, _, X, origen = leer_efemeride(resultado)
            ax = fig.add_subplot(projection="3d")
            ax.plot(X[:, 0], X[:, 1], X[:, 2], color="tab:red", linewidth=0.8, label=integrador)
            ax.scatter([0], [0], [0], s=30, label=datos["nombre"])
            rangos = ptp(X[:, :3], axis=0)
            ax.set_box_aspect(maximum(rangos, rangos.max() * 0.05))
            ax.set_xlabel("X [km]"); ax.set_ylabel("Y [km]"); ax.set_zlabel("Z [km]")
            ax.set_title(f"Órbita propagada con {integrador} — {cuerpo} MJ2000Eq")
            ax.legend(fontsize=8)
        elif kind == "ground_track":
            t, a1, X, origen = leer_efemeride(resultado)
            ax = fig.add_subplot()
            textura = texturas / datos["textura"] if datos["textura"] else None
            if textura is not None and textura.is_file():
                ax.imshow(plt.imread(textura), extent=(-180, 180, -90, 90),
                          origin="upper", aspect="auto", alpha=0.7)
            lon, lat = a_ejes_del_cuerpo(cuerpo, X, a1)
            cortes = flatnonzero(np_abs(diff(lon)) > 180) + 1
            muchas = len(lon) > 3000          # muchas vueltas: línea fina y sin borde
            for trozo in split(arange(len(lon)), cortes):
                ax.plot(lon[trozo], lat[trozo], color="#ff6b4c",
                        linewidth=0.5 if muchas else 1.2,
                        path_effects=None if muchas else
                        [patheffects.Stroke(linewidth=2.5, foreground="#132c44"),
                         patheffects.Normal()])
            if estacion is not None:
                lat_e, lon_e, nombre = estacion
                lon_e = (lon_e + 180) % 360 - 180
                ax.plot([lon_e], [lat_e], marker="^", markersize=10, color="white",
                        markeredgecolor="black", linestyle="none", label=nombre)
                ax.legend(loc="lower left", fontsize=8)
            ax.set(xlabel="Longitud [deg E]", ylabel="Latitud [deg]",
                   xlim=(-180, 180), ylim=(-90, 90), title=f"Traza sobre {datos['nombre']} ({integrador})")
        elif kind == "elements":
            if mu is None:
                raise GmatError("INVALID_ARGUMENT", f"Falta mu para {cuerpo}")
            t, X, origen = leer_historia(resultado)
            e, rp = elementos(X, mu)
            dias = t / 86400.0
            ax = fig.add_subplot(2, 1, 1)
            ax.plot(dias, e, color="tab:blue")
            ax.set(ylabel="Excentricidad", title=f"Evolución de la órbita ({integrador})")
            ax.grid(alpha=0.3)
            ax = fig.add_subplot(2, 1, 2, sharex=ax)
            if datos["radio"] is not None:
                ax.plot(dias, rp - datos["radio"], color="tab:red")
                ax.axhline(0.0, color="black", linewidth=0.8)
                ax.set(ylabel="Altitud del periapsis [km]")
            else:
                ax.plot(dias, rp, color="tab:red")
                ax.set(ylabel="Radio del periapsis [km]")
            ax.set(xlabel="Tiempo [días]")
            parada = resultado.get("stop") or {}
            if parada.get("stopped"):
                ax.axvline(parada["lifetime_days"], color="tab:red", linestyle="--")
                ax.text(parada["lifetime_days"], ax.get_ylim()[1], " choque",
                        color="tab:red", va="top", fontsize=9)
            extra = {"e_initial": float(e[0]), "e_max": float(e.max()),
                     "lifetime_days": parada.get("lifetime_days")}
        elif kind == "error_kepler":
            if mu is None:
                raise GmatError("INVALID_ARGUMENT", f"Falta mu para {cuerpo}")
            t, _, X, origen = leer_efemeride(resultado)
            ax = fig.add_subplot()
            exacta = kepler(X[0], t, mu)
            err_mm = norm(X[:, :3] - exacta, axis=1) * 1e6
            ax.semilogy(t / 3600.0, maximum(err_mm, 1e-6), color="tab:red")
            ax.set(xlabel="Tiempo [h]", ylabel="|r_GBS − r_exacta| [mm]",
                   title=f"Error frente a la solución analítica (μ = {mu} km³/s²)")
            ax.text(0.01, 0.97, f"Error final: {err_mm[-1]:.3g} mm · máximo: {err_mm.max():.3g} mm",
                    transform=ax.transAxes, va="top", fontsize=9)
            extra = {"final_error_mm": float(err_mm[-1]), "max_error_mm": float(err_mm.max())}
        elif kind == "keplerian":
            if mu is None:
                raise GmatError("INVALID_ARGUMENT", f"Falta mu para {cuerpo}")
            t, X, origen = leer_historia(resultado)
            if resultado.get("epoch_a1mjd") is None and cuerpo == "Luna":
                raise GmatError("RESULTS_UNAVAILABLE", "El resultado no tiene epoch_a1mjd")
            a1 = float(resultado.get("epoch_a1mjd") or 0.0) + t / 86400.0
            a, e, inc, raan, aop = elementos_keplerianos(X, mu, ejes_ecuador(cuerpo, a1))
            dias = t / 86400.0
            ecuador = "ecuador lunar" if cuerpo == "Luna" else "MJ2000Eq"
            radio = datos["radio"] or 0.0
            paneles = [(a, "Semieje mayor [km]", "-"), (e, "Excentricidad", "-"),
                       (inc, f"Inclinación [deg] ({ecuador})", "-"),
                       (raan, f"RAAN [deg] ({ecuador})", "."),
                       (aop, "Argumento del periapsis [deg]", ".")]
            ejes = fig.subplots(3, 2, sharex=True).ravel()
            for ax, (valores, nombre, estilo) in zip(ejes, paneles):
                if estilo == ".":            # ángulos: puntos, sin rayas verticales al dar la vuelta
                    ax.plot(dias, valores, ".", markersize=1.5, color="tab:blue")
                    ax.set(ylim=(0, 360), yticks=(0, 90, 180, 270, 360))
                else:
                    ax.plot(dias, valores, linewidth=0.8, color="tab:blue")
                ax.set(ylabel=nombre)
            ejes[5].plot(dias, a * (1 + e) - radio, linewidth=0.9, color="tab:orange", label="apoapsis")
            ejes[5].plot(dias, a * (1 - e) - radio, linewidth=0.9, color="tab:red", label="periapsis")
            if datos["radio"]:
                ejes[5].axhline(0.0, color="black", linewidth=0.8)
            ejes[5].set(ylabel="Altitud [km]" if datos["radio"] else "Radio [km]")
            ejes[5].legend(fontsize=8)
            for ax in ejes[-2:]:
                ax.set(xlabel="Tiempo [días]")
            fig.suptitle(f"Elementos osculadores ({integrador}, {cuerpo})")
            extra = {"sma_km": [float(a[0]), float(a[-1])], "ecc": [float(e[0]), float(e[-1])],
                     "inc_deg": [float(inc[0]), float(inc[-1])],
                     "raan_deg": [float(raan[0]), float(raan[-1])],
                     "aop_deg": [float(aop[0]), float(aop[-1])], "frame_inc": ecuador}
        elif kind == "vs_gmat":
            if not informe_gmat:
                raise GmatError("INVALID_ARGUMENT",
                                "kind=vs_gmat necesita gmat_report: un informe de GMAT de la misma "
                                "órbita con tiempo y X..VZ en el sistema del cuerpo central")
            t, _, X, origen = leer_efemeride(resultado)
            dias_g, Xg = leer_informe_gmat(Path(informe_gmat))
            dentro = (dias_g * 86400.0 >= t[0]) & (dias_g * 86400.0 <= t[-1])
            dias_g, Xg = dias_g[dentro], Xg[dentro]
            if len(dias_g) < 2:
                raise GmatError("INVALID_ARGUMENT",
                                "El informe de GMAT no se solapa en el tiempo con la efeméride del GBS")
            pos, vel = hermite(t, X, dias_g * 86400.0)
            dr = norm(pos - Xg[:, :3], axis=1) * 1e3
            dv = norm(vel - Xg[:, 3:6], axis=1) * 1e6
            ax = fig.add_subplot(2, 1, 1)
            ax.semilogy(dias_g, maximum(dr, 1e-6), color="tab:red", linewidth=0.9)
            ax.set(ylabel="|r GBS − r GMAT| [m]", title=f"{integrador} frente a GMAT ({Path(informe_gmat).name})")
            ax2 = fig.add_subplot(2, 1, 2, sharex=ax)
            if mu is not None:
                _, rp_g = elementos(Xg, mu)
                _, rp_b = elementos(X, mu)
                radio = datos["radio"] or 0.0
                ax2.plot(t / 86400.0, rp_b - radio, color="tab:blue", linewidth=1.6, label=integrador)
                ax2.plot(dias_g, rp_g - radio, "--", color="black", linewidth=0.9, label="GMAT")
                ax2.set(ylabel="Altitud del periapsis [km]" if datos["radio"] else "Radio del periapsis [km]")
                ax2.legend(fontsize=8)
            ax2.set(xlabel="Tiempo [días]")
            paso = float(median(diff(t)))
            if paso > 120.0:
                ax.text(0.01, 0.03, f"Aviso: efeméride cada {paso:g} s; la interpolación añade error. "
                        "Usa ephemeris_step_s <= 60", transform=ax.transAxes, fontsize=8, color="tab:red")
            extra = {"gmat_report": str(informe_gmat), "compared_points": int(len(dias_g)),
                     "ephemeris_step_s": paso,
                     "dr_max_m": float(dr.max()), "dr_final_m": float(dr[-1]),
                     "dv_max_mm_s": float(dv.max()), "dias_final": float(dias_g[-1])}
        else:
            raise GmatError("INVALID_ARGUMENT", "kind debe ser orbit_3d, ground_track, elements, "
                            "keplerian, vs_gmat o error_kepler")
        for eje in fig.axes:
            eje.grid(alpha=0.3)
        fig.supxlabel(f"{origen.name} · {len(t)} puntos", fontsize=8)
        salida = carpeta / "plots"
        salida.mkdir(parents=True, exist_ok=True)
        base = salida / f"{integrador}_{kind}"
        png, svg, preview = (base.with_suffix(".png"), base.with_suffix(".svg"),
                             base.with_name(base.name + "_preview.png"))
        fig.savefig(png, dpi=130)
        fig.savefig(svg)
        fig.savefig(preview, dpi=85)
        return {"output_dir": str(carpeta), "png": str(png), "svg": str(svg),
                "preview": str(preview), "points": int(len(t)), **extra}
    finally:
        plt.close(fig)
