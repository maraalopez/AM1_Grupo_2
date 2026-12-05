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


def angulo_rotacion_grados(cuerpo: str, a1_mjd):
    """Ángulo de rotación del cuerpo respecto a los ejes MJ2000Eq (aproximado).

    Tierra: tiempo sidéreo medio de Greenwich (IAU 1982).
    Luna: modelo IAU de rotación, W = 38.3213 + 13.17635815 d (sin términos periódicos).
    A1 -> UTC: A1 = TAI + 0.0343817 s y TAI - UTC = 37 s (desde 2017).
    """
    jd = a1_mjd + 2430000.0 - (37.0 + 0.0343817) / 86400.0
    d = jd - 2451545.0
    if cuerpo == "Luna":
        return (38.3213 + 13.17635815 * d) % 360.0
    T = d / 36525.0
    return (280.46061837 + 360.98564736629 * d + 0.000387933 * T**2 - T**3 / 38710000.0) % 360.0


def a_ejes_del_cuerpo(cuerpo: str, X, a1):
    """Posiciones en ejes fijos al cuerpo (para la traza): lon, lat en grados."""
    from numpy import arcsin, arctan2, cos, degrees, radians, sin, stack
    from numpy.linalg import norm

    r = X[:, :3]
    if cuerpo == "Luna":
        # Polo norte de la Luna (IAU): alfa0 = 269.9949 deg, delta0 = 66.5392 deg
        a0, d0 = radians(269.9949), radians(66.5392)
        # Ejes intermedios: z = polo, x = nodo del ecuador lunar sobre el ecuador de J2000
        # (desde ahí mide la IAU el ángulo W)
        x1 = stack([-sin(a0), cos(a0), 0.0])
        z1 = stack([cos(d0) * cos(a0), cos(d0) * sin(a0), sin(d0)])
        y1 = stack([z1[1] * x1[2] - z1[2] * x1[1], z1[2] * x1[0] - z1[0] * x1[2],
                    z1[0] * x1[1] - z1[1] * x1[0]])
        r = stack([r @ x1, r @ y1, r @ z1], axis=1)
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


def dibujar(resultado: dict, kind: str, texturas: Path, estacion, mu: float | None) -> dict:
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import patheffects
    from matplotlib import pyplot as plt
    from numpy import abs as np_abs, arange, diff, flatnonzero, maximum, ptp, split
    from numpy.linalg import norm

    cuerpo = resultado.get("central_body", "Earth")
    datos = CUERPOS.get(cuerpo, {"mu": None, "radio": None, "nombre": cuerpo, "textura": None})
    mu = mu or datos["mu"]
    integrador = resultado.get("integrator", "?")
    carpeta = Path(resultado["_carpeta"])
    fig = plt.figure(figsize=(9, 6), layout="constrained")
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
        else:
            raise GmatError("INVALID_ARGUMENT",
                            "kind debe ser orbit_3d, ground_track, elements o error_kepler")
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
