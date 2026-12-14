r"""
escalado_heterogeneo.py - Curva de aceleracion S(p) con orbitas HOMOGENEAS y HETEROGENEAS
en el mismo ordenador, en la misma sesion de medida y con la misma cola dinamica.

  hom : 16 orbitas (inc 0, 6, ..., 90) cortadas a 5 d, SIN parada por choque.
        Todas cuestan casi lo mismo (variacion ~2 %), asi que solo se mide el escalado.
  het : las mismas 16 orbitas a 40 d CON parada por choque (1738.2 km).
        Unas chocan antes (i6, i12 a ~13 d; i36, i42 a ~34 d) y cuestan menos: carga desigual.

Ambos con GBS (propagate_custom, rtol = atol = 1e-10), cola compartida en orden de inclinacion
(cada sesion coge la siguiente orbita libre) y p = 1, 2, 4, 6, 8, 12 sesiones.
Con --largas se mide tambien en het la cola "largas primero" (orden por vida util de la
pasada p = 1 de het; si se usa --largas, esa pasada se hace siempre).

Para que el calentamiento del portatil no sesgue la comparacion, el orden de las pasadas se
baraja en cada repeticion (semilla fija) y se espera --pausa segundos entre pasadas.

No escribe nada fuera de --salida y solo IMPORTA barridos\lunar_mcp.py.

Uso (PowerShell, tras cd a la carpeta PEI2):
    $py = "C:\src\GMAT-mcp\.venv\Scripts\python.exe"
    $env:GMAT_MCP_CONFIG = "resultados\escalado\heterogeneas\profiles.local.toml"   # max_sessions = 12
    & $py resultados\escalado\heterogeneas\escalado_heterogeneo.py --rep 1
Opciones: --sesiones 1 2 4 6 8 12   --rep 3   --modos hom het   --largas   --pausa 20
          --salida C:\...   --orbitas C:\...\orbitas
Duracion aproximada con --rep 1: unos 20 min (hom ~3 min, het ~17 min); con --largas, unos 17 min mas.
"""
import argparse
import asyncio
import csv
import json
import os
import platform
import random
import statistics
import sys
import time
from datetime import datetime
from pathlib import Path

sys.dont_write_bytecode = True

TOL = 1e-10
R_CHOQUE = 1738.2
MODOS = {"hom": dict(dias=5.0, parada=None), "het": dict(dias=40.0, parada=R_CHOQUE)}
AQUI = Path(__file__).resolve().parent


def parametros():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pei2", default=".", help="carpeta PEI2 (por defecto la actual)")
    p.add_argument("--orbitas", default=str(AQUI / "orbitas"), help="carpeta con orbitas.json y los .script")
    p.add_argument("--salida", default=str(AQUI / "resultados"))
    p.add_argument("--sesiones", type=int, nargs="+", default=[1, 2, 4, 6, 8, 12])
    p.add_argument("--rep", type=int, default=1, help="repeticiones de cada configuracion")
    p.add_argument("--modos", nargs="+", choices=list(MODOS), default=["hom", "het"])
    p.add_argument("--largas", action="store_true", help="medir tambien 'largas primero' en het")
    p.add_argument("--pausa", type=float, default=20.0, help="segundos de espera entre pasadas")
    p.add_argument("--config", help="profiles.local.toml (por defecto GMAT_MCP_CONFIG)")
    return p.parse_args()


async def un_caso(mcp, sesion, caso, carpeta, modo):
    m = MODOS[modo]
    await mcp.cargar(sesion, carpeta / caso["script"])
    res = await mcp.llamar(
        "propagate_custom", gmat_session=sesion, duration_s=m["dias"] * 86400.0,
        integrator="gbs", rtol=TOL, atol=TOL, ephemeris_step_s=0.0,
        stop_radius_km=m["parada"], history_step_s=0.0, options={})
    parada = res.get("stop") or {}
    tim = res.get("timing") or {}
    return dict(vida_dias=parada.get("lifetime_days"), choco=bool(parada.get("stopped")),
                nfev=tim.get("nfev"), t_gbs_s=tim.get("total_s"), t_gmat_s=tim.get("inside_gmat_s"))


async def pasada(L, modo, estrategia, p, cola_casos, carpeta, config):
    """Una pasada: p sesiones comparten una cola (cada una coge la siguiente orbita libre)."""
    tareas = []
    async with L.conectar(config) as mcp:
        sesiones = [await mcp.crear_sesion() for _ in range(p)]
        cola = asyncio.Queue()
        for c in cola_casos:
            cola.put_nowait(c)
        t0 = time.perf_counter()

        async def trabajador(k, sesion):
            while True:
                try:
                    c = cola.get_nowait()
                except asyncio.QueueEmpty:
                    return
                ini = time.perf_counter() - t0
                try:
                    r = await un_caso(mcp, sesion, c, carpeta, modo)
                    err = None
                except Exception as e:
                    r, err = {}, str(e)
                fin = time.perf_counter() - t0
                tareas.append(dict(modo=modo, estrategia=estrategia, p=p, sesion=k, caso=c["caso_id"],
                                   inc=c["inc"], inicio_s=ini, fin_s=fin, duracion_s=fin - ini,
                                   error=err, **r))

        try:
            await asyncio.gather(*(trabajador(k, s) for k, s in enumerate(sesiones)))
        finally:
            total = time.perf_counter() - t0
            for s in sesiones:
                await mcp.cerrar_sesion(s)
    return total, tareas


def amdahl_f(ps, S):
    x = [1 - 1 / p for p in ps if p > 1]
    y = [1 / s - 1 / p for p, s in zip(ps, S) if p > 1]
    return sum(a * b for a, b in zip(x, y)) / sum(a * a for a in x) if x else float("nan")


def resumen(crudo, salida):
    """Mediana de T(p) por (modo, estrategia) -> S, E, Amdahl. Devuelve dict para la grafica."""
    grupos = {}
    for r in crudo:
        grupos.setdefault((r["modo"], r["estrategia"]), []).append(r)
    out = {}
    for (modo, est), filas in sorted(grupos.items()):
        ps = sorted({f["p"] for f in filas})
        T = {p: statistics.median(f["T_s"] for f in filas if f["p"] == p) for p in ps}
        if 1 not in T:
            print("(%s/%s: falta p = 1; no se calcula S)" % (modo, est))
            continue
        S = [T[1] / T[p] for p in ps]
        f = amdahl_f(ps, S)
        out[(modo, est)] = dict(p=ps, T=[T[p] for p in ps], S=S, E=[s / p for s, p in zip(S, ps)], f=f)
        with open(salida / ("tabla_%s_%s.csv" % (modo, est)), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["sesiones", "t_total_s", "speedup", "eficiencia"])
            for i, p in enumerate(ps):
                w.writerow([p, "%.3f" % T[p], "%.3f" % S[i], "%.3f" % (S[i] / p)])
        print("\n%s / %s   (mediana de %d repeticion(es); Amdahl f = %.3f)"
              % (modo.upper(), est, max(sum(1 for x in filas if x["p"] == p) for p in ps), f))
        print("  p   T [s]      S      E")
        for i, p in enumerate(ps):
            print("%3d  %7.2f  %5.2f  %5.2f" % (p, T[p], S[i], S[i] / p))
    return out


def grafica(out, ruta):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("(matplotlib no esta en este Python: sin grafica; los CSV si)")
        return
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    pmax = max(max(v["p"]) for v in out.values())
    ax[0].plot([1, pmax], [1, pmax], "k--", lw=1, label="ideal")
    estilo = {("hom", "dinamico"): ("#1B2438", "o-", "homogeneas (5 d)"),
              ("het", "dinamico"): ("#B08A3E", "s-", "heterogeneas, cola (40 d)"),
              ("het", "largas"): ("#8C97AD", "^--", "heterogeneas, largas primero")}
    for k, v in out.items():
        c, m, lab = estilo.get(k, ("gray", "o-", "%s %s" % k))
        ax[0].plot(v["p"], v["S"], m, color=c, label=lab)
        ax[1].plot(v["p"], v["E"], m, color=c, label=lab)
    for a, yl in zip(ax, ["Aceleracion S = T(1)/T(p)", "Eficiencia E = S/p"]):
        a.set_xlabel("Sesiones p")
        a.set_ylabel(yl)
        a.grid(alpha=0.3)
        a.legend()
    fig.suptitle("Escalado GBS 1e-10, 16 orbitas, mismo ordenador")
    fig.savefig(ruta, dpi=150, bbox_inches="tight")
    print("Grafica:", ruta)


def main():
    a = parametros()
    pei2 = Path(a.pei2).resolve()
    if not (pei2 / "barridos" / "lunar_mcp.py").is_file():
        sys.exit("No encuentro barridos\\lunar_mcp.py en %s: ejecuta desde PEI2 o usa --pei2" % pei2)
    sys.path.insert(0, str(pei2 / "barridos"))
    import lunar_mcp as L

    carpeta = Path(a.orbitas).resolve()
    casos = sorted(json.loads((carpeta / "orbitas.json").read_text(encoding="utf-8"))["casos"],
                   key=lambda c: c["inc"])
    if len(casos) != 16:
        sys.exit("Esperaba 16 orbitas en %s, hay %d" % (carpeta, len(casos)))
    salida = Path(a.salida)
    salida.mkdir(parents=True, exist_ok=True)
    (salida / "ficha.json").write_text(json.dumps(dict(
        fecha=datetime.now().isoformat(timespec="seconds"), equipo=platform.node(),
        sistema=platform.platform(), procesador=platform.processor(), cpu_logicas=os.cpu_count(),
        python=platform.python_version(), tol=TOL, sesiones=a.sesiones, rep=a.rep, modos=a.modos,
        largas=a.largas, hom=MODOS["hom"], het=MODOS["het"]), indent=1), encoding="utf-8")

    crudo, tareas, vidas = [], [], {}
    plan = []
    for rep in range(a.rep):
        pas = [(m, "dinamico", p, rep) for m in a.modos for p in a.sesiones]
        random.Random(rep).shuffle(pas)
        plan += pas
    # largas necesita las vidas de het con p = 1: se mide primero (rep 0)
    if a.largas and "het" in a.modos:
        pri = [x for x in plan if x[0] == "het" and x[2] == 1 and x[3] == 0]
        if not pri:
            sys.exit("--largas necesita p = 1 en --sesiones")
        plan = pri + [x for x in plan if x not in pri]

    def ejecutar(modo, est, p, rep, orden):
        print("== rep %d  %s  %s  p = %d" % (rep + 1, modo, est, p), flush=True)
        total, tt = asyncio.run(pasada(L, modo, est, p, orden, carpeta, a.config))
        fallos = [t for t in tt if t["error"]]
        for t in tt:
            t["rep"] = rep
        tareas.extend(tt)
        crudo.append(dict(modo=modo, estrategia=est, p=p, rep=rep, T_s=total, fallos=len(fallos)))
        print("   T = %.1f s%s" % (total, "   FALLOS: %d" % len(fallos) if fallos else ""), flush=True)
        guardar(salida, crudo, tareas)
        time.sleep(a.pausa)
        return tt

    for (modo, est, p, rep) in plan:
        tt = ejecutar(modo, est, p, rep, casos)
        if modo == "het" and p == 1 and not vidas:
            vidas = {t["caso"]: (t.get("vida_dias") if t.get("vida_dias") is not None else 40.0,
                                 t["duracion_s"]) for t in tt}
    if a.largas and vidas:
        largas = sorted(casos, key=lambda c: (-vidas[c["caso_id"]][0], -vidas[c["caso_id"]][1]))
        print("Orden largas primero:", ", ".join("%g" % c["inc"] for c in largas))
        pas = [("het", "largas", p, rep) for rep in range(a.rep) for p in a.sesiones]
        random.Random(99).shuffle(pas)
        for (modo, est, p, rep) in pas:
            ejecutar(modo, est, p, rep, largas)
    out = resumen(crudo, salida)
    if out:
        grafica(out, salida / "escalado_hom_vs_het.png")
    print("Resultados en", salida)


def guardar(salida, crudo, tareas):
    with open(salida / "crudo.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["modo", "estrategia", "p", "rep", "T_s", "fallos"])
        w.writeheader()
        w.writerows(crudo)
    campos = ["modo", "estrategia", "p", "rep", "sesion", "caso", "inc", "inicio_s", "fin_s",
              "duracion_s", "vida_dias", "choco", "nfev", "t_gbs_s", "t_gmat_s", "error"]
    with open(salida / "tareas.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, extrasaction="ignore")
        w.writeheader()
        w.writerows(tareas)


if __name__ == "__main__":
    main()
