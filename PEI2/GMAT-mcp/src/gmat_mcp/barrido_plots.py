"""Gráficas de los barridos lunares (resultados de barridos/barrido.py y coste_gmat.py).

Se ejecuta en el servidor (que tiene matplotlib), no en el worker de GMAT. Lee lo que
escriben los scripts de barridos/ en resultados/<barrido>/<etiqueta>/:

    resumen.csv              una fila por órbita (vida útil, nfev, tiempos...)
    escalado.csv             (barrido.py --escalado) tiempo total con 1, 2, 4... sesiones
    sesiones_<N>/resumen.csv (barrido.py --escalado) resultados con N sesiones
    <caso>_history.csv       (barrido.py --historia) estados de los pasos aceptados

y también los informes de GMAT con columnas «dias» y «hp» (los de lunar_mcp.script_caso).

Tipos (kind):
    vida               vida útil frente a la inclinación; con varias altitudes, el mapa
                       (inclinación x altitud) en colores
    periapsis          altitud del periapsis frente al tiempo de cada órbita
    coste              evaluaciones de f frente a días simulados, y coste por evaluación
    tiempos            tiempo de cada órbita (mediana y rango entre repeticiones), separando
                       el tiempo dentro de GMAT del de nuestro integrador
    speedup            speedup medido frente al ideal, al límite del reparto y a la
                       ralentización por competir las sesiones
    gantt              qué órbita hizo cada sesión y cuándo (barrido.py guarda sesion,
                       t_inicio_s y t_fin_s)
    trabajo_precision  error frente a una solución de referencia contra evaluaciones de f,
                       una curva por integrador (cada punto, una tolerancia)
    grado              tiempo por evaluación de f según el grado de la gravedad
    error_vs_grado     error medio de cada integrador con el mismo número de evaluaciones de f,
                       según el grado de la gravedad; la carpeta tiene una subcarpeta g<grado>/
                       por física, y cada una su solución de referencia en g<grado>/referencia/.
                       Se sombrea en vertical qué integrador es mejor en cada física
"""

from __future__ import annotations

import csv
from pathlib import Path

from .errors import GmatError
from .gbs_plots import CUERPOS, elementos

TIPOS = ("vida", "periapsis", "coste", "tiempos", "speedup", "gantt", "trabajo_precision", "grado",
         "error_vs_grado")


def resolver_carpeta(carpeta: str, base_resultados: Path | None) -> Path:
    """Ruta absoluta, o relativa a la carpeta resultados/ del repositorio."""
    ruta = Path(carpeta)
    if not ruta.is_absolute():
        if base_resultados is None:
            raise GmatError("INVALID_ARGUMENT",
                            "Ruta relativa sin integrators_dir configurado: usa una ruta absoluta")
        ruta = base_resultados / ruta
    if not ruta.is_dir():
        raise GmatError("INVALID_ARGUMENT", f"No existe la carpeta {ruta}")
    return ruta.resolve()


def leer_resumen(ruta: Path) -> list[dict]:
    with open(ruta, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _num(texto, defecto=None):
    try:
        return float(texto)
    except (TypeError, ValueError):
        return defecto


# ----------------------------------------------------------------------- coste
def _coste(fig, carpeta: Path) -> dict:
    from numpy import array, median

    resumenes = sorted(carpeta.rglob("resumen.csv"))
    if not resumenes:
        raise GmatError("RESULTS_UNAVAILABLE", f"No hay ningún resumen.csv en {carpeta}")
    ax1 = fig.add_subplot(1, 2, 1)
    ax2 = fig.add_subplot(1, 2, 2)
    series = []
    for ruta in resumenes:
        filas = [f for f in leer_resumen(ruta) if _num(f.get("nfev")) and _num(f.get("vida_dias"))]
        if not filas:
            continue
        etiqueta = ruta.parent.relative_to(carpeta).as_posix() if ruta.parent != carpeta else carpeta.name
        series += [(etiqueta, filas)]
    if not series:
        raise GmatError("RESULTS_UNAVAILABLE", "Los resumen.csv no tienen nfev ni vida_dias")

    # Todas las filas juntas para el ajuste (las repeticiones dan el mismo nfev)
    vida = array([_num(f["vida_dias"]) for _, filas in series for f in filas])
    nfev = array([_num(f["nfev"]) for _, filas in series for f in filas])
    pendiente = float((vida @ nfev) / (vida @ vida))          # recta por el origen
    x = array([0.0, vida.max() * 1.05])
    ax1.plot(x, pendiente * x / 1e6, "k--", linewidth=0.9,
             label=f"{pendiente:,.0f} evaluaciones/día".replace(",", " "))

    # Una marca por órbita (de la primera serie: las demás repiten nfev)
    _, primeras = series[0]
    vidas = [round(_num(f["vida_dias"]), 3) for f in primeras]
    for k, f in enumerate(primeras):
        v, n = _num(f["vida_dias"]), _num(f["nfev"])
        repetida = vidas[:k].count(vidas[k])          # órbitas con la misma vida: etiquetas apiladas
        ax1.plot(v, n / 1e6, "o", markersize=7)
        ax1.annotate(f"{_num(f.get('inc'), 0):g}°", (v, n / 1e6), textcoords="offset points",
                     xytext=(-28 if repetida else 6, 4 - 12 * repetida), fontsize=9)
    ax1.set(xlabel="Días simulados (hasta el choque o el horizonte)",
            ylabel="Evaluaciones de f [millones]", title="Coste frente a días simulados")
    ax1.legend(fontsize=8, frameon=False)

    # Coste por evaluación (tiempo / nfev): una columna por órbita, un punto por serie
    incs = sorted({_num(f.get("inc"), 0) for _, filas in series for f in filas})
    por_caso = {i: [1e6 * _num(f["t_total_s"]) / _num(f["nfev"])
                    for _, filas in series for f in filas
                    if _num(f.get("inc"), 0) == i and _num(f.get("t_total_s"))]
                for i in incs}
    desplazar = 0.5 / max(len(series), 1)
    for j, (etiqueta, filas) in enumerate(series):      # un color por serie
        puntos = [(incs.index(_num(f.get("inc"), 0)) - 0.25 + j * desplazar,
                   1e6 * _num(f["t_total_s"]) / _num(f["nfev"]))
                  for f in filas if _num(f.get("t_total_s"))]
        ax2.plot([p[0] for p in puntos], [p[1] for p in puntos], "o", alpha=0.8, label=etiqueta)
    ax2.set_xticks(range(len(incs)), [f"{i:g}°" for i in incs])
    ax2.set(xlabel="Inclinación", ylabel="Tiempo por evaluación [µs]",
            title="Coste de una evaluación (un color por serie)")
    ax2.legend(fontsize=7, frameon=False)
    medianas = {f"{i:g}": float(median(array(por_caso[i]))) for i in incs if por_caso[i]}
    por_dia = {f"{_num(f.get('inc'), 0):g}": _num(f["nfev"]) / _num(f["vida_dias"]) for f in primeras}
    return {"series": [e for e, _ in series], "nfev_por_dia_ajuste": pendiente,
            "nfev_por_dia": por_dia, "us_por_evaluacion_mediana": medianas,
            "puntos": int(len(vida))}


# --------------------------------------------------------------------- speedup
def _cola(tiempos, n):
    """Tiempo total de una cola dinámica (cada sesión coge la siguiente órbita libre)."""
    from numpy import zeros

    libres = zeros(n)
    for t in tiempos:
        libres[libres.argmin()] += t
    return float(libres.max())


def _speedup(fig, carpeta: Path) -> dict:
    from numpy import array, median

    escalado = carpeta / "escalado.csv"
    if not escalado.is_file():
        raise GmatError("RESULTS_UNAVAILABLE",
                        f"No hay escalado.csv en {carpeta} (se crea con barrido.py --escalado 1 2 4)")
    filas = leer_resumen(escalado)
    n = array([int(f["sesiones"]) for f in filas])
    total = array([_num(f["t_total_s"]) for f in filas])
    medido = total[0] / total
    ax = fig.add_subplot()
    ax.plot(n, n / n[0], "k--", linewidth=0.9, label="Ideal")
    extra = {"sesiones": n.tolist(), "t_total_s": total.tolist(), "speedup": medido.tolist(),
             "eficiencia": (medido / (n / n[0])).tolist()}

    # Tiempos de cada órbita con cada número de sesiones (si están las subcarpetas)
    casos = {int(k): leer_resumen(carpeta / f"sesiones_{k}" / "resumen.csv")
             for k in n if (carpeta / f"sesiones_{k}" / "resumen.csv").is_file()}
    if int(n[0]) in casos:
        t1 = array([_num(f["t_pared_s"]) for f in casos[int(n[0])]])
        limite = array([t1.sum() / _cola(t1, int(k)) for k in n])
        ralent = array([float(median(array([_num(f["t_pared_s"]) for f in casos[int(k)]]) / t1))
                        if int(k) in casos else float("nan") for k in n])
        ax.plot(n, limite, "o-", color="#c07a2a", label=f"Límite por el reparto ({len(t1)} órbitas)")
        ax.plot(n, limite / ralent, "s:", color="#7f7f7f", label="Reparto ÷ ralentización por caso")
        extra.update({"limite_reparto": limite.tolist(), "ralentizacion_por_caso": ralent.tolist(),
                      "prediccion": (limite / ralent).tolist()})
    ax.plot(n, medido, "o-", color="#2d6db5", linewidth=2, label="Medido")
    ax.set_xticks(n)
    ax.set(xlabel="Sesiones de GMAT", ylabel="Speedup", title=f"Escalado: {carpeta.name}")
    ax.legend(fontsize=8, frameon=False)
    return extra


# ------------------------------------------------------------------- periapsis
def _leer_informe_gmat(ruta: Path):
    """(días, hp) de un informe de GMAT con columnas «dias» y «hp» (cabecera repetida)."""
    from numpy import array

    lineas = ruta.read_text(encoding="utf-8", errors="ignore").splitlines()
    cabecera = lineas[0].split()
    if "dias" not in cabecera or "hp" not in cabecera:
        return None
    # La fecha UTCGregorian ocupa 4 palabras: el resto de columnas se desplaza 3 posiciones
    desplazamiento = 3 if any(c.endswith("UTCGregorian") for c in cabecera) else 0
    i_hp = cabecera.index("hp") + desplazamiento
    filas = [l.split() for l in lineas if l[:1].isdigit() or l[:1] == "-"]
    datos = array([[float(p[0]), float(p[i_hp])] for p in filas if len(p) > i_hp])
    return (datos[:, 0], datos[:, 1]) if len(datos) else None


def _periapsis(fig, carpeta: Path) -> dict:
    from numpy import loadtxt

    luna = CUERPOS["Luna"]
    ax = fig.add_subplot()
    curvas = {}
    for ruta in sorted(carpeta.glob("*_history.csv")):
        datos = loadtxt(ruta, delimiter=",", skiprows=1, ndmin=2)
        _, rp = elementos(datos[:, 1:7], luna["mu"])
        curvas[ruta.name.replace("_history.csv", "") + " (GBS)"] = (datos[:, 0] / 86400.0,
                                                                    rp - luna["radio"])
    for ruta in sorted(carpeta.glob("*.txt")):
        leido = _leer_informe_gmat(ruta)
        if leido is not None:
            curvas[ruta.stem + " (GMAT)"] = leido
    if not curvas:
        raise GmatError("RESULTS_UNAVAILABLE",
                        f"No hay <caso>_history.csv ni informes de GMAT con hp en {carpeta} "
                        "(barrido.py --historia 600 guarda la historia sin coste extra)")
    resumen = {}
    for nombre, (dias, hp) in curvas.items():
        ax.plot(dias, hp, linewidth=0.9, label=nombre)
        k = int(hp.argmin())
        resumen[nombre] = {"dias": float(dias[-1]), "hp_min_km": float(hp[k]),
                           "dia_hp_min": float(dias[k]), "hp_final_km": float(hp[-1])}
    ax.axhline(0.0, color="black", linewidth=0.8)
    ax.set(xlabel="Tiempo [días]", ylabel="Altitud del periapsis [km]",
           title=f"Altitud del periapsis: {carpeta.name}")
    ax.legend(fontsize=8, frameon=False, ncol=2)
    return {"curvas": resumen}


# ------------------------------------------------------------------ registros
def registros(carpeta: Path, recursivo: bool = True) -> list[tuple[str, dict]]:
    """(subcarpeta, JSON) de cada órbita guardada por barrido.py o coste_gmat.py."""
    import json

    rutas = sorted(carpeta.rglob("*.json") if recursivo else carpeta.glob("*.json"))
    salida = [(r.parent.relative_to(carpeta).as_posix() or ".", json.loads(r.read_text(encoding="utf-8")))
              for r in rutas if r.parent.name != "plots"]
    return [(c, d) for c, d in salida if isinstance(d, dict) and "caso_id" in d and "caso" in d]


def _etiqueta_integrador(d: dict) -> str:
    config = d.get("config") or {}
    opciones = config.get("opciones") or {}
    extra = " ".join(f"{k}={v}" for k, v in sorted(opciones.items()))
    return (str(config.get("integrador", "?")) + (" " + extra if extra else "")).strip()


# ------------------------------------------------------------------------ vida
def _vida(fig, carpeta: Path) -> dict:
    from numpy import array, full, nan

    regs = registros(carpeta, recursivo=False) or registros(carpeta)
    if not regs:
        raise GmatError("RESULTS_UNAVAILABLE", f"No hay JSON de órbitas en {carpeta}")
    primera = regs[0][0]                       # una sola serie (las repeticiones dan lo mismo)
    regs = [d for c, d in regs if c == primera]
    inc = array([float(d["caso"]["inc"]) for d in regs])
    alt = array([float(d["caso"].get("alt", 0.0)) for d in regs])
    vida = array([float(d["resultado"]["vida_dias"]) for d in regs])
    choca = array([bool(d["resultado"]["choco"]) for d in regs])
    horizonte = max(float((d.get("config") or {}).get("horizonte_dias") or 0.0) for d in regs) or vida.max()
    alturas, incs = sorted(set(alt.tolist())), sorted(set(inc.tolist()))
    ax = fig.add_subplot()
    if len(alturas) > 1 and len(incs) > 1:
        malla = full((len(alturas), len(incs)), nan)
        for i, a, v in zip(inc, alt, vida):
            malla[alturas.index(a), incs.index(i)] = v
        imagen = ax.pcolormesh(array(incs), array(alturas), malla, shading="nearest",
                               cmap="viridis", vmin=0, vmax=horizonte)
        fig.colorbar(imagen, ax=ax, label="Vida útil [días] (amarillo: no choca)")
        ax.set(xlabel="Inclinación [deg] (ecuador lunar)", ylabel="Altitud inicial [km]",
               title=f"Mapa de vida útil ({len(regs)} órbitas, horizonte {horizonte:g} d)")
    else:
        ax.plot(inc[choca], vida[choca], "o", color="tab:red", markersize=8, label="Choca")
        ax.plot(inc[~choca], vida[~choca], "^", color="tab:green", markersize=9,
                label=f"No choca en {horizonte:g} d")
        for i, v in zip(inc, vida):
            ax.annotate(f"{v:.1f} d", (i, v), textcoords="offset points", xytext=(0, 9),
                        ha="center", fontsize=8)
        ax.set(xlabel="Inclinación [deg] (ecuador lunar)", ylabel="Vida útil [días]",
               ylim=(0, horizonte * 1.12),
               title=f"Vida útil según la inclinación (altitud {alturas[0]:g} km)")
        ax.legend(fontsize=8, frameon=False)
    return {"serie": primera, "orbitas": [
        {"caso_id": d["caso_id"], "inc": float(i), "alt": float(a), "vida_dias": float(v), "choca": bool(c)}
        for d, i, a, v, c in zip(regs, inc, alt, vida, choca)]}


# --------------------------------------------------------------------- tiempos
def _tiempos(fig, carpeta: Path) -> dict:
    from numpy import array, median

    filas = [f for ruta in sorted(carpeta.rglob("resumen.csv")) for f in leer_resumen(ruta)
             if _num(f.get("t_total_s"))]
    if not filas:
        raise GmatError("RESULTS_UNAVAILABLE", f"No hay resumen.csv con tiempos en {carpeta}")
    # Con varias sesiones a la vez cada órbita va más lenta: si hay medidas con 1 sesión, solo esas
    una_sesion = [f for f in filas if _num(f.get("sesiones")) == 1]
    filas = una_sesion or filas
    casos = sorted({f["caso_id"] for f in filas}, key=lambda c: min(_num(f.get("inc"), 0)
                                                                     for f in filas if f["caso_id"] == c))
    total = [array([_num(f["t_total_s"]) for f in filas if f["caso_id"] == c]) for c in casos]
    gmat = [array([_num(f.get("t_gmat_s"), 0.0) for f in filas if f["caso_id"] == c]) for c in casos]
    med_t = array([median(t) for t in total])
    med_g = array([median(g) for g in gmat])
    ax = fig.add_subplot()
    x = array(range(len(casos)))
    ax.bar(x, med_g, color="#2d6db5", label="Dentro de GMAT (física)")
    ax.bar(x, med_t - med_g, bottom=med_g, color="#c07a2a", label="Nuestro integrador")
    ax.errorbar(x, med_t, yerr=[med_t - array([t.min() for t in total]),
                                array([t.max() for t in total]) - med_t],
                fmt="none", ecolor="black", capsize=4, label="Rango entre repeticiones")
    ax.set_xticks(x, casos, rotation=0)
    ax.set(ylabel="Tiempo [s] (mediana)",
           title=f"Tiempo de cada órbita ({len(filas)} medidas" + (", 1 sesión)" if una_sesion else ")"))
    ax.legend(fontsize=8, frameon=False)
    return {"casos": casos, "mediana_s": med_t.tolist(), "gmat_s": med_g.tolist(),
            "fraccion_gmat": (med_g / med_t).tolist(),
            "repeticiones": [int(len(t)) for t in total],
            "min_s": [float(t.min()) for t in total], "max_s": [float(t.max()) for t in total]}


# ----------------------------------------------------------------------- gantt
def _gantt(fig, carpeta: Path) -> dict:
    subcarpetas = sorted((p for p in carpeta.glob("sesiones_*") if (p / "resumen.csv").is_file()),
                         key=lambda p: int(p.name.split("_")[-1]))
    fuentes = subcarpetas or ([carpeta] if (carpeta / "resumen.csv").is_file() else [])
    datos = [(p, [f for f in leer_resumen(p / "resumen.csv") if _num(f.get("t_inicio_s")) is not None])
             for p in fuentes]
    datos = [(p, filas) for p, filas in datos if filas]
    if not datos:
        raise GmatError("RESULTS_UNAVAILABLE",
                        "Los resumen.csv no tienen sesion, t_inicio_s y t_fin_s: vuelve a lanzar el "
                        "barrido con la versión actual de barridos/barrido.py")
    ejes = fig.subplots(len(datos), 1, sharex=True, squeeze=False)[:, 0]
    resumen = {}
    for ax, (p, filas) in zip(ejes, datos):
        n = max(int(_num(f["sesion"])) for f in filas) + 1
        for f in filas:
            s, t0, t1 = int(_num(f["sesion"])), _num(f["t_inicio_s"]), _num(f["t_fin_s"])
            ax.barh(s, t1 - t0, left=t0, height=0.6, color="tab:green" if f["choco"] == "False" else "tab:red",
                    edgecolor="black", linewidth=0.5)
            ax.text(t0 + (t1 - t0) / 2, s, f"{_num(f.get('inc'), 0):g}°", ha="center", va="center", fontsize=8)
        fin = max(_num(f["t_fin_s"]) for f in filas)
        ocupado = sum(_num(f["t_fin_s"]) - _num(f["t_inicio_s"]) for f in filas)
        ax.set_yticks(range(n), [f"sesión {k + 1}" for k in range(n)])
        ax.set(title=f"{p.name}: {fin:.0f} s, ocupación {100 * ocupado / (n * fin):.0f} %")
        resumen[p.name] = {"sesiones": n, "t_total_s": fin, "ocupacion": ocupado / (n * fin)}
    ejes[-1].set(xlabel="Tiempo desde el inicio del barrido [s] (verde: no choca, rojo: choca)")
    return {"gantt": resumen}


# ------------------------------------------------------------ trabajo-precision
def _trabajo_precision(fig, carpeta: Path, referencia: Path | None) -> dict:
    """Error frente a coste. Panel izquierdo: evaluaciones de f (solo los integradores que las
    cuentan: los nuestros y los de GMAT con pasos contados). Panel derecho: tiempo de cálculo
    (todos, también los integradores internos de GMAT, que no dan las evaluaciones)."""
    from numpy import array
    from numpy.linalg import norm

    if referencia is None:
        raise GmatError("INVALID_ARGUMENT",
                        "kind=trabajo_precision necesita referencia: la carpeta con la solución de "
                        "referencia (mismas órbitas y mismo horizonte, tolerancia muy estricta)")
    ref = {d["caso_id"]: d["mcp"] for _, d in registros(referencia, recursivo=False)
           if (d.get("mcp") or {}).get("final_state")}
    if not ref:
        raise GmatError("RESULTS_UNAVAILABLE", f"La referencia {referencia} no tiene estados finales")
    puntos = {}
    for sub, d in registros(carpeta):
        m = d.get("mcp") or {}
        r = ref.get(d["caso_id"])
        timing = m.get("timing") or {}
        if r is None or not m.get("final_state") or not (timing.get("nfev") or timing.get("total_s")):
            continue
        if (carpeta / sub).resolve() == referencia.resolve():
            continue
        if abs(float(m["final_time_s"]) - float(r["final_time_s"])) > 1e-3:
            continue                                 # instante distinto (p. ej. un choque): no comparable
        error = norm(array(m["final_state"][:3]) - array(r["final_state"][:3])) * 1e3
        clave = (_etiqueta_integrador(d), sub)
        nfev, seg, err, tol = puntos.get(clave, (0.0, 0.0, 0.0, (d.get("config") or {}).get("rtol")))
        nfev = None if nfev is None or not timing.get("nfev") else nfev + float(timing["nfev"])
        seg = None if seg is None or not timing.get("total_s") else seg + float(timing["total_s"])
        puntos[clave] = (nfev, seg, max(err, error), tol)
    if not puntos:
        raise GmatError("RESULTS_UNAVAILABLE",
                        "Ninguna órbita termina en el mismo instante que la referencia. Lanza los "
                        "barridos con el mismo --dias y sin choques en ese tramo")
    curvas = {}
    for (integrador, sub), (nfev, seg, err, tol) in puntos.items():
        curvas[integrador] = curvas.get(integrador, []) + [(nfev, seg, err, tol, sub)]
    hay_nfev = any(p[0] for lista in curvas.values() for p in lista)
    hay_tiempo = any(p[1] for lista in curvas.values() for p in lista)
    paneles = [(0, "Evaluaciones de f (suma de las órbitas)")] if hay_nfev else []
    paneles += [(1, "Tiempo de cálculo [s] (suma de las órbitas)")] if hay_tiempo else []
    colores = {k: f"C{i}" for i, k in enumerate(sorted(curvas))}
    for n, (i, etiqueta) in enumerate(paneles):
        ax = fig.add_subplot(1, len(paneles), n + 1)
        for integrador, lista in sorted(curvas.items()):
            lista = sorted([p for p in lista if p[i]], key=lambda p: -(p[3] or 0))   # por tolerancia
            if not lista:
                continue
            ax.loglog([p[i] for p in lista], [max(p[2], 1e-6) for p in lista], "o-",
                      color=colores[integrador], label=integrador)
            for p in lista:
                ax.annotate(f"{p[3]:g}" if p[3] else "", (p[i], max(p[2], 1e-6)),
                            textcoords="offset points", xytext=(4, 4), fontsize=7)
        ax.set(xlabel=etiqueta, ylabel="Error de posición al final [m]")
        ax.legend(fontsize=8, frameon=False)
    fig.suptitle(f"Trabajo-precisión frente a {referencia.name} (abajo a la izquierda es mejor)")
    return {"referencia": str(referencia),
            "curvas": {k: [{"nfev": p[0], "tiempo_s": p[1], "error_m": p[2], "tol": p[3],
                            "carpeta": p[4]} for p in sorted(v, key=lambda p: -(p[3] or 0))]
                       for k, v in curvas.items()}}


# ----------------------------------------------------------------------- grado
def _grado(fig, carpeta: Path) -> dict:
    from numpy import array, median

    regs = [d for _, d in registros(carpeta)
            if (d.get("mcp") or {}).get("timing", {}).get("nfev") and d["caso"].get("grado")]
    if not regs:
        raise GmatError("RESULTS_UNAVAILABLE", f"No hay órbitas con grado y nfev en {carpeta}")
    ax = fig.add_subplot()
    salida = {}
    for integrador in sorted({_etiqueta_integrador(d) for d in regs}):
        grados = sorted({int(d["caso"]["grado"]) for d in regs if _etiqueta_integrador(d) == integrador})
        us = [float(median(array([1e6 * float(d["mcp"]["timing"]["total_s"]) / float(d["mcp"]["timing"]["nfev"])
                                  for d in regs if _etiqueta_integrador(d) == integrador
                                  and int(d["caso"]["grado"]) == g]))) for g in grados]
        ax.plot(grados, us, "o-", label=integrador)
        salida[integrador] = dict(zip([str(g) for g in grados], us))
    ax.set(xlabel="Grado y orden de la gravedad lunar (LP165P)", ylabel="Tiempo por evaluación [µs]",
           title="Coste de una evaluación de f según el grado")
    ax.legend(fontsize=8, frameon=False)
    return {"us_por_evaluacion": salida}



# -------------------------------------------------------------- error_vs_grado
def _nombre_corto(d: dict) -> str:
    config = d.get("config") or {}
    integrador = str(config.get("integrador", "?"))
    secuencia = (config.get("opciones") or {}).get("secuencia", "armonica")
    if "PrinceDormand78" in integrador:
        return "PD78 (GMAT)"
    if integrador == "gbs":
        return {"armonica": "GBS armónica (AC)", "bulirsch": "GBS Bulirsch (BU)"}.get(
            secuencia, f"GBS {secuencia}")
    return _etiqueta_integrador(d)


def _error_vs_grado(fig, carpeta: Path) -> dict:
    """Para cada física (subcarpeta g<grado>) y cada órbita: curva error-evaluaciones de cada
    integrador (un punto por tolerancia), tramo de evaluaciones común a todos, y media del
    log10 del error en ese tramo. Luego media entre órbitas (media geométrica)."""
    from numpy import array, interp, linspace, log10, mean
    from numpy.linalg import norm

    fisicas = sorted((p for p in carpeta.glob("g*") if p.is_dir() and p.name[1:].isdigit()),
                     key=lambda p: int(p.name[1:]))
    if not fisicas:
        raise GmatError("RESULTS_UNAVAILABLE", f"No hay subcarpetas g<grado> en {carpeta}")
    salida, grados = {}, []
    for g in fisicas:
        grado = int(g.name[1:])
        ref = {d["caso_id"]: d["mcp"] for _, d in registros(g / "referencia", recursivo=False)
               if (d.get("mcp") or {}).get("final_state")}
        if not ref:
            continue
        curvas = {}                                   # (orbita, integrador) -> [(nfev, error)]
        for sub, d in registros(g):
            if sub.split("/")[0] in ("referencia", "plots"):
                continue
            m, r = d.get("mcp") or {}, ref.get(d["caso_id"])
            nfev = (m.get("timing") or {}).get("nfev")
            if r is None or not m.get("final_state") or not nfev:
                continue
            if abs(float(m["final_time_s"]) - float(r["final_time_s"])) > 1e-3:
                continue
            error = max(norm(array(m["final_state"][:3]) - array(r["final_state"][:3])) * 1e3, 1e-6)
            curvas.setdefault((d["caso_id"], _nombre_corto(d)), []).append((float(nfev), error))
        orbitas = sorted({o for o, _ in curvas})
        integradores = sorted({i for _, i in curvas})
        medias = {i: [] for i in integradores}
        tramos = {}
        for o in orbitas:
            c = {i: sorted(curvas[(o, i)]) for i in integradores
                 if len(curvas.get((o, i), [])) >= 2}
            if len(c) < 2:
                continue
            lo = max(min(n for n, _ in v) for v in c.values())
            hi = min(max(n for n, _ in v) for v in c.values())
            if lo >= hi:
                continue
            n = linspace(log10(lo), log10(hi), 60)
            for i, v in c.items():
                x = log10(array([p[0] for p in v])); y = log10(array([p[1] for p in v]))
                medias[i].append(float(mean(interp(n, x, y))))
            tramos[o] = (lo, hi)
        res = {i: 10 ** mean(v) for i, v in medias.items() if v}
        if res:
            salida[grado] = {"error_medio_m": res, "tramo_nfev": tramos}
            grados.append(grado)
    if not grados:
        raise GmatError("RESULTS_UNAVAILABLE",
                        "Ninguna física tiene curvas que compartan un tramo de evaluaciones")
    colores = {"GBS armónica (AC)": "#ff7f0e", "GBS Bulirsch (BU)": "#d62728", "PD78 (GMAT)": "black"}
    marcas = {"GBS armónica (AC)": "o", "GBS Bulirsch (BU)": "s", "PD78 (GMAT)": "^"}
    ax = fig.add_subplot()
    nombres = sorted({i for g in grados for i in salida[g]["error_medio_m"]})
    # sombreado vertical: el integrador con menos error en cada física
    bordes = [grados[0] - 0.5 * (grados[1] - grados[0]) if len(grados) > 1 else grados[0] - 1]
    bordes += [0.5 * (a + b) for a, b in zip(grados, grados[1:])]
    bordes += [grados[-1] + 0.5 * (grados[-1] - grados[-2]) if len(grados) > 1 else grados[-1] + 1]
    mejor = {}
    for k, g in enumerate(grados):
        e = salida[g]["error_medio_m"]
        mejor[g] = min(e, key=e.get)
        ax.axvspan(bordes[k], bordes[k + 1], color=colores.get(mejor[g], "grey"), alpha=0.12, lw=0)
    for i in nombres:
        gs = [g for g in grados if i in salida[g]["error_medio_m"]]
        ax.semilogy(gs, [salida[g]["error_medio_m"][i] for g in gs], marker=marcas.get(i, "o"),
                    color=colores.get(i), label=i, lw=1.8, ms=6)
    ax.set_xticks(grados)
    ax.set_xlim(bordes[0], bordes[-1])
    ax.set(xlabel="Grado y orden de la gravedad lunar (LP165P)",
           ylabel="Error medio de posición al final [m]\n(mismo tramo de evaluaciones de f)",
           title="Error con las mismas evaluaciones de f según la física "
                 "(sombreado: el integrador con menos error)")
    ax.legend(fontsize=9, frameon=False)
    return {"por_grado": {str(g): {"mejor": mejor[g],
                                    "error_medio_m": salida[g]["error_medio_m"],
                                    "tramo_nfev": {o: list(t) for o, t in salida[g]["tramo_nfev"].items()}}
                          for g in grados}}

# ---------------------------------------------------------------------- común
def dibujar_barrido(carpeta: Path, kind: str, referencia: Path | None = None,
                    salida: Path | None = None) -> dict:
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    if kind not in TIPOS:
        raise GmatError("INVALID_ARGUMENT", "kind debe ser " + ", ".join(TIPOS))
    tamaños = {"coste": (11, 4.6), "trabajo_precision": (12, 5), "gantt": (10, 6.5), "vida": (9, 5.2)}
    fig = plt.figure(figsize=tamaños.get(kind, (9, 5.5)), layout="constrained")
    try:
        funciones = {"vida": _vida, "periapsis": _periapsis, "coste": _coste, "tiempos": _tiempos,
                     "speedup": _speedup, "gantt": _gantt, "grado": _grado,
                     "error_vs_grado": _error_vs_grado,
                     "trabajo_precision": lambda f, c: _trabajo_precision(f, c, referencia)}
        extra = funciones[kind](fig, carpeta)
        for eje in fig.axes:
            eje.grid(alpha=0.3)
        fig.supxlabel(str(carpeta), fontsize=7)
        # Por defecto en <carpeta>/plots; con salida, en otra carpeta (p. ej. la propia de
        # cada uno, para no escribir en los resultados de otra persona)
        destino = salida if salida is not None else carpeta / "plots"
        destino.mkdir(parents=True, exist_ok=True)
        base = destino / (f"{carpeta.name}_{kind}" if salida is not None else f"barrido_{kind}")
        png, svg, preview = (base.with_suffix(".png"), base.with_suffix(".svg"),
                             base.with_name(base.name + "_preview.png"))
        fig.savefig(png, dpi=130)
        fig.savefig(svg)
        fig.savefig(preview, dpi=85)
        return {"carpeta": str(carpeta), "kind": kind, "png": str(png), "svg": str(svg),
                "preview": str(preview), **extra}
    finally:
        plt.close(fig)
