r"""
fisica_necesaria_v2.py - Que grado del campo lunar hace falta? (version 2 del estudio de vida util)

Pregunta: con que grado y orden de LP165P la vida util (y la orbita) ya no cambia.
No compara integradores: usa siempre el mismo (GBS Bulirsch 1e-10, la tolerancia validada en
tolerancia_produccion) y cambia la FISICA. La referencia es el grado mas alto (100 por defecto),
no el 50, para poder saber si 50 es suficiente.

Orbitas: 16 heterogeneas (alt 100 km, e 0.001, AOP 0, TA 0, epoca del minigrid), elegidas con
los resultados de reparto56 (version 1, grado 50):
  10 que chocan antes de 40 d: i7 (RAAN 0, 90, 270), i14 (0, 90, 270), i35 (0, 90, 270), i42 (0)
   6 que completan 40 d     : i0 R0, i7 R180, i27 R0, i42 R90, i56 R0, i84 R0
Grados: 10, 20, 30, 50, 70, 100 (Luna) + Tierra y Sol como masas puntuales, siempre.

Para cada orbita y grado, dos propagaciones con propagate_custom (gbs, secuencia bulirsch):
  A) vida util: hasta el choque (radio 1738.2 km, eventos.py) o 40 dias.
  B) posicion: 10 dias con efemeride diaria (para comparar la posicion a 1, 5 y 10 dias con la
     del grado de referencia). Si choca antes, los dias posteriores quedan vacios.
Las tareas (orbita, grado) se reparten con una cola dinamica entre 8 sesiones, grados altos
primero (son los mas largos).

Salida (por defecto la carpeta de este script):
  orbitas\g<grado>\*.script     scripts por orbita y grado (+ orbitas.json)
  tareas.csv                    una fila por orbita y grado
  vida_util.csv                 vida util por orbita (columnas = grados) y diferencia con la referencia
  posicion.csv                  diferencia de posicion con la referencia a 1, 5 y 10 dias
  grado_minimo.csv              grado minimo por orbita para |dvida| < 0.1 d, < 1 min y dpos10 < 1 km
  vida_util_vs_grado.png, posicion_vs_grado.png, coste_vs_grado.png
No modifica nada del repositorio fuera de su carpeta. Solo IMPORTA barridos\lunar_mcp.py y
barridos\preparar_orbitas.py (sin crear __pycache__).

Uso (desde PEI2\, PowerShell):
    $py = "GMAT-mcp\.venv\Scripts\python"
    $env:GMAT_MCP_CONFIG = "GMAT-mcp\profiles.local.toml"
    & $py resultados\coste\tolerancia_produccion\v2_fisica_necesaria\fisica_necesaria_v2.py
Opciones: --sesiones 8  --grados 10 20 30 50 70 100  --dias 40  --solo-preparar
"""
import argparse
import asyncio
import csv
import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True          # no crear __pycache__ en barridos\

ORBITAS = [(7, 0), (7, 90), (7, 270), (14, 0), (14, 90), (14, 270),
           (35, 0), (35, 90), (35, 270), (42, 0),                    # chocan (grado 50)
           (0, 0), (7, 180), (27, 0), (42, 90), (56, 0), (84, 0)]    # completan 40 d
ALT = 100.0
ECC = 0.001
TOL = 1e-10
R_CHOQUE = 1738.2
DIAS_POS = 10
DIAS_CMP = [1, 5, 10]


def parametros():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pei2", default=".", help="carpeta PEI2 (por defecto la actual)")
    p.add_argument("--salida", help="por defecto la carpeta de este script")
    p.add_argument("--sesiones", type=int, default=8)
    p.add_argument("--grados", type=int, nargs="+", default=[10, 20, 30, 50, 70, 100])
    p.add_argument("--dias", type=float, default=40.0, help="horizonte de la vida util [dias]")
    p.add_argument("--config", help="profiles.local.toml (por defecto GMAT_MCP_CONFIG)")
    p.add_argument("--solo-preparar", action="store_true", help="solo genera los scripts")
    return p.parse_args()


# ------------------------------------------------------------------ orbitas
def preparar(L, P, carpeta, grados, dias, config):
    hecho = carpeta / "orbitas.json"
    if hecho.is_file():
        datos = json.loads(hecho.read_text(encoding="utf-8"))
        if len(datos["casos"]) == len(ORBITAS) and all(
                (carpeta / ("g%d" % g)).is_dir() for g in grados):
            print("Orbitas ya preparadas en", carpeta)
            return datos["casos"]
    carpeta.mkdir(parents=True, exist_ok=True)
    sma = L.R_LUNA + ALT
    orbitas = [dict(sma=sma, ecc=ECC, inc=float(i), raan=float(r), aop=0.0, ta=0.0)
               for i, r in ORBITAS]
    print("Convirtiendo %d orbitas con GMAT (una ejecucion)..." % len(orbitas), flush=True)
    filas = asyncio.run(P.convertir(orbitas, carpeta, L.EPOCA, 50, config))
    casos = []
    for o, f in zip(orbitas, filas):
        if abs(f[6] - o["inc"]) > 1e-6:
            raise RuntimeError(f"inclinacion de vuelta {f[6]} != {o['inc']}")
        cid = "Luna_i%g_R%g" % (o["inc"], o["raan"])
        desc = ("a = %.1f km (altitud %g km), e = %g, i = %g deg, RAAN = %g, AOP = 0, TA = 0"
                % (sma, ALT, ECC, o["inc"], o["raan"]))
        estado = f[:6]
        for g in grados:
            sub = carpeta / ("g%d" % g)
            sub.mkdir(exist_ok=True)
            (sub / (cid + ".script")).write_text(
                L.script_caso(estado, L.EPOCA, desc, "Orbita lunar baja %s grado %d" % (cid, g), g,
                              dias=int(dias), informe=cid + "_info.txt"),
                encoding="ascii", newline="\n")
        casos.append(dict(caso_id=cid, script=cid + ".script", inc=o["inc"], raan=o["raan"],
                          alt=ALT, ecc=ECC, estado_LunaMJ2000Eq=estado))
    L.guardar_json(dict(nombre="fisica_necesaria_v2", grados=grados, casos=casos), hecho)
    print("Scripts escritos en", carpeta)
    return casos


# ------------------------------------------------------------------ ejecucion
def leer_efemeride(ruta):
    """{dia entero: (x, y, z)} de la efemeride diaria que escribe propagate_custom."""
    pos = {}
    with open(ruta, newline="") as fh:
        for fila in csv.DictReader(fh):
            t = float(fila["t_s"])
            d = round(t / 86400.0)
            if abs(t - d * 86400.0) < 1.0:
                pos[d] = (float(fila["X_km"]), float(fila["Y_km"]), float(fila["Z_km"]))
    return pos


async def una_tarea(mcp, sesion, caso, grado, carpeta_orb, dias):
    await mcp.cargar(sesion, carpeta_orb / ("g%d" % grado) / caso["script"])
    opciones = {"secuencia": "bulirsch"}
    # A) vida util
    a = await mcp.llamar(
        "propagate_custom", gmat_session=sesion, duration_s=dias * 86400.0, integrator="gbs",
        rtol=TOL, atol=TOL, ephemeris_step_s=0.0, stop_radius_km=R_CHOQUE,
        history_step_s=0.0, options=opciones)
    parada = a.get("stop") or {}
    tim = a.get("timing") or {}
    # B) posicion a 1..10 dias (efemeride diaria, integracion aparte)
    b = await mcp.llamar(
        "propagate_custom", gmat_session=sesion, duration_s=DIAS_POS * 86400.0, integrator="gbs",
        rtol=TOL, atol=TOL, ephemeris_step_s=86400.0, stop_radius_km=R_CHOQUE,
        history_step_s=0.0, options=opciones)
    pos = {}
    ruta = ((b.get("ephemeris") or {}).get("csv"))
    if ruta and Path(ruta).is_file():
        pos = leer_efemeride(ruta)
    r = dict(choco=bool(parada.get("stopped")),
             vida_dias=parada.get("lifetime_days") if parada.get("stopped") else None,
             nfev=tim.get("nfev"), t_gbs_s=tim.get("total_s"), t_gmat_s=tim.get("inside_gmat_s"))
    for d in DIAS_CMP:
        xyz = pos.get(d)
        r["x%d" % d], r["y%d" % d], r["z%d" % d] = xyz if xyz else (None, None, None)
    return r


async def ejecutar(L, tareas_pend, n_ses, carpeta_orb, dias, config):
    hechas = []
    async with L.conectar(config) as mcp:
        sesiones = [await mcp.crear_sesion() for _ in range(n_ses)]
        cola = asyncio.Queue()
        for t in tareas_pend:
            cola.put_nowait(t)
        t0 = time.perf_counter()
        total = len(tareas_pend)

        async def trabajador(k, sesion):
            while True:
                try:
                    caso, g = cola.get_nowait()
                except asyncio.QueueEmpty:
                    return
                ini = time.perf_counter() - t0
                try:
                    r = await una_tarea(mcp, sesion, caso, g, carpeta_orb, dias)
                    err = None
                except Exception as e:
                    r, err = {}, str(e)
                fin = time.perf_counter() - t0
                hechas.append(dict(caso=caso["caso_id"], inc=caso["inc"], raan=caso["raan"],
                                   grado=g, sesion=k, inicio_s=ini, fin_s=fin,
                                   duracion_s=fin - ini, error=err, **r))
                v = r.get("vida_dias")
                print("  [%2d/%d] S%d %-16s g%-3d %7.1f s  %s%s"
                      % (len(hechas), total, k, caso["caso_id"], g, fin - ini,
                         ("choca a %.4f d" % v) if v is not None else "no choca",
                         "  FALLO: " + err if err else ""), flush=True)

        try:
            await asyncio.gather(*(trabajador(k, s) for k, s in enumerate(sesiones)))
        finally:
            for s in sesiones:
                await mcp.cerrar_sesion(s)
    return hechas


# ------------------------------------------------------------------ analisis
def dist(a, b):
    if None in a or None in b:
        return None
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b)))


def analizar(filas, casos, grados, dias, salida):
    gref = max(grados)
    idx = {(f["caso"], f["grado"]): f for f in filas}
    vida_rows, pos_rows, gmin_rows, res = [], [], [], {}
    for c in casos:
        cid = c["caso_id"]
        ref = idx.get((cid, gref))
        if ref is None or ref.get("error"):
            continue
        r = res[cid] = {}
        for g in grados:
            f = idx.get((cid, g))
            if f is None or f.get("error"):
                continue
            vr, vg = ref.get("vida_dias"), f.get("vida_dias")
            if vr is None and vg is None:
                dv, cambia = 0.0, False                      # ninguno choca en el horizonte
            elif vr is None or vg is None:
                dv, cambia = None, True                      # uno choca y el otro no
            else:
                dv, cambia = vg - vr, False
            dpos = {d: dist((f["x%d" % d], f["y%d" % d], f["z%d" % d]),
                            (ref["x%d" % d], ref["y%d" % d], ref["z%d" % d])) for d in DIAS_CMP}
            r[g] = dict(vida=vg, dv=dv, cambia=cambia, dpos=dpos, t=f.get("t_gbs_s"),
                        nfev=f.get("nfev"))
        vida_rows.append([cid, c["inc"], c["raan"]]
                         + [("%.4f" % r[g]["vida"]) if g in r and r[g]["vida"] is not None
                            else ("no choca" if g in r else "") for g in grados]
                         + [("%+.4f" % r[g]["dv"]) if g in r and r[g]["dv"] is not None
                            else ("cambia" if g in r and r[g]["cambia"] else "") for g in grados])
        for g in grados:
            if g in r:
                pos_rows.append([cid, c["inc"], c["raan"], g]
                                + [("%.6g" % r[g]["dpos"][d]) if r[g]["dpos"][d] is not None else ""
                                   for d in DIAS_CMP])

        def minimo(cond):
            ok = [g for g in grados if g in r and cond(r[g])]
            # grado minimo a partir del cual TODOS los grados superiores cumplen
            for g in sorted(grados):
                if all((h in ok) for h in grados if h >= g and h in r):
                    return g
            return None
        gmin_rows.append([cid, c["inc"], c["raan"],
                          "no choca" if ref.get("vida_dias") is None else "%.4f" % ref["vida_dias"],
                          minimo(lambda x: x["dv"] is not None and abs(x["dv"]) < 0.1),
                          minimo(lambda x: x["dv"] is not None and abs(x["dv"]) * 1440 < 1.0),
                          minimo(lambda x: x["dpos"][10] is not None and x["dpos"][10] < 1.0)])

    with open(salida / "vida_util.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["orbita", "inc", "raan"] + ["vida_g%d_dias" % g for g in grados]
                   + ["dvida_g%d_vs_g%d_dias" % (g, gref) for g in grados])
        w.writerows(vida_rows)
    with open(salida / "posicion.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["orbita", "inc", "raan", "grado"]
                   + ["dpos_%dd_vs_g%d_km" % (d, gref) for d in DIAS_CMP])
        w.writerows(pos_rows)
    with open(salida / "grado_minimo.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["orbita", "inc", "raan", "vida_ref_g%d_dias" % gref,
                    "grado_min_dvida_<0.1d", "grado_min_dvida_<1min", "grado_min_dpos10d_<1km"])
        w.writerows(gmin_rows)
    print("\nGrado minimo por orbita (referencia grado %d; vacio = ninguno lo cumple):" % gref)
    print("  %-16s %10s   %8s %8s %10s" % ("orbita", "vida ref", "<0.1 d", "<1 min", "dpos<1km"))
    for row in gmin_rows:
        print("  %-16s %10s   %8s %8s %10s" % (row[0], row[3], row[4], row[5], row[6]))
    graficas(res, casos, grados, gref, dias, salida)


def graficas(res, casos, grados, gref, dias, salida):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("(matplotlib no disponible: sin graficas)")
        return
    gs = [g for g in grados if g != gref]
    cmap = plt.get_cmap("tab20")
    # 1. |dvida| vs grado
    fig, ax = plt.subplots(figsize=(10, 6))
    for k, c in enumerate(casos):
        r = res.get(c["caso_id"])
        if not r:
            continue
        x = [g for g in gs if g in r and r[g]["dv"] is not None]
        y = [max(abs(r[g]["dv"]) * 1440.0, 1e-3) for g in x]
        choca = r.get(gref, {}).get("vida") is not None
        ax.semilogy(x, y, "o-" if choca else "s--", color=cmap(k % 20), label=c["caso_id"], ms=5)
        for g in gs:
            if g in r and r[g]["cambia"]:
                ax.plot([g], [3e4], "x", color=cmap(k % 20), ms=10, mew=2)
    ax.axhline(144, color="red", ls="--", lw=1)
    ax.text(gs[0], 160, "0,1 dias", color="red", fontsize=8)
    ax.axhline(1, color="grey", ls=":", lw=1)
    ax.set_xticks(gs)
    ax.set_xlabel("grado y orden de la Luna")
    ax.set_ylabel("|vida util - vida util grado %d| (min)" % gref)
    ax.set_title("Vida util frente al grado (x arriba: cambia entre choca y no choca; "
                 "< 1e-3 min se dibuja en 1e-3)", fontsize=10)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7, ncol=2, loc="lower left")
    fig.tight_layout()
    fig.savefig(salida / "vida_util_vs_grado.png", dpi=150)
    # 2. dpos a 10 dias vs grado
    fig, axs = plt.subplots(1, len(DIAS_CMP), figsize=(15, 5), sharey=True)
    for a, d in zip(axs, DIAS_CMP):
        for k, c in enumerate(casos):
            r = res.get(c["caso_id"])
            if not r:
                continue
            x = [g for g in gs if g in r and r[g]["dpos"][d] is not None]
            a.semilogy(x, [max(r[g]["dpos"][d], 1e-6) for g in x], "o-", color=cmap(k % 20),
                       label=c["caso_id"], ms=4)
        a.axhline(1.0, color="red", ls="--", lw=1)
        a.set_title("Diferencia de posicion a %d dias" % d)
        a.set_xticks(gs)
        a.set_xlabel("grado")
        a.grid(alpha=0.3, which="both")
    axs[0].set_ylabel("|r(grado) - r(grado %d)| (km)" % gref)
    axs[-1].legend(fontsize=6, ncol=2)
    fig.tight_layout()
    fig.savefig(salida / "posicion_vs_grado.png", dpi=150)
    # 3. coste vs grado
    fig, ax = plt.subplots(figsize=(8, 5))
    for k, c in enumerate(casos):
        r = res.get(c["caso_id"])
        if not r:
            continue
        x = [g for g in grados if g in r and r[g]["t"] and r[g]["nfev"]]
        ax.plot(x, [r[g]["t"] / r[g]["nfev"] * 1e6 for g in x], "o-", color=cmap(k % 20), ms=4)
    ax.set_xticks(grados)
    ax.set_xlabel("grado")
    ax.set_ylabel("us por evaluacion (GBS, total, 8 sesiones en paralelo)")
    ax.set_title("Coste de la fisica frente al grado")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(salida / "coste_vs_grado.png", dpi=150)
    print("Graficas en", salida)


# ------------------------------------------------------------------ principal
def main():
    a = parametros()
    pei2 = Path(a.pei2).resolve()
    if not (pei2 / "barridos" / "lunar_mcp.py").is_file():
        sys.exit(f"No encuentro barridos\\lunar_mcp.py en {pei2}: ejecuta desde PEI2 o usa --pei2")
    sys.path.insert(0, str(pei2 / "barridos"))
    import lunar_mcp as L
    import preparar_orbitas as P

    salida = Path(a.salida).resolve() if a.salida else Path(__file__).resolve().parent
    grados = sorted(set(a.grados))
    carpeta_orb = salida / "orbitas"
    casos = preparar(L, P, carpeta_orb, grados, a.dias, a.config)
    if a.solo_preparar:
        return

    pend = [(c, g) for g in sorted(grados, reverse=True) for c in casos]   # grados altos primero
    print("== %d tareas (%d orbitas x %d grados) en %d sesiones"
          % (len(pend), len(casos), len(grados), a.sesiones))
    t0 = time.perf_counter()
    filas = asyncio.run(ejecutar(L, pend, a.sesiones, carpeta_orb, a.dias, a.config))
    print("Tiempo total: %.1f s" % (time.perf_counter() - t0))

    campos = ["caso", "inc", "raan", "grado", "sesion", "inicio_s", "fin_s", "duracion_s",
              "choco", "vida_dias", "nfev", "t_gbs_s", "t_gmat_s"] \
        + ["%s%d" % (e, d) for d in DIAS_CMP for e in "xyz"] + ["error"]
    filas.sort(key=lambda f: (f["inc"], f["raan"], f["grado"]))
    with open(salida / "tareas.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, extrasaction="ignore")
        w.writeheader()
        w.writerows(filas)
    fallos = [f for f in filas if f.get("error")]
    if fallos:
        print("ATENCION: %d tareas fallaron (ver columna error de tareas.csv)" % len(fallos))
    analizar(filas, sorted(casos, key=lambda c: (c["inc"], c["raan"])), grados, a.dias, salida)
    print("Resultados en", salida)


if __name__ == "__main__":
    main()
