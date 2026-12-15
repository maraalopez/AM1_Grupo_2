r"""
reparto56_v2.py - VERSION 2 del reparto de 56 orbitas en 8 sesiones del MCP de GMAT (GBS).

Cambios respecto a la version 1 (reparto56.py):
  * inclinaciones elegidas para que choquen mas orbitas (unas 15-18 de 56, frente a 10):
    se refina la malla en las bandas que chocaron en la version 1 y en escalado
    (i ~ 5-14 deg y i ~ 35-42 deg); las que no chocan llegan a los 40 dias completos.
  * orden de ejecucion: fijo -> dinamico -> largas.
  * resultados en reparto56\v2\ (no sobrescribe los de la version 1).

Orbitas (heterogeneas: unas chocan con la Luna antes de 40 dias y otras no):
  14 inclinaciones x 4 RAAN = 56 orbitas
     inc  = 0, 5, 7, 10, 14, 18, 30, 35, 38, 42, 56, 70, 84, 90 deg (respecto al ecuador lunar)
     RAAN = 0, 90, 180, 270 deg      (la vida util depende mucho de RAAN, no solo de inc)
  altitud 100 km, e = 0.001, AOP = 0, TA = 0, epoca del minigrid, LP165P 50x50 + Tierra + Sol.
Propagacion: GBS armonica (propagate_custom, rtol = atol = 1e-10) con parada por choque
(radio 1738.2 km, eventos.py) y horizonte de 40 dias.

Tres estrategias de reparto con 8 sesiones abiertas a la vez:
  fijo      : cada sesion recibe 7 orbitas consecutivas al principio (orden inc, RAAN)
  dinamico  : cola compartida, cada sesion coge la siguiente libre (orden inc, RAAN)
  largas    : cola compartida ordenada por duracion medida en 'dinamico', de mayor a menor
Orden de ejecucion: fijo -> dinamico -> largas (largas necesita las duraciones de dinamico).

No escribe NADA en el repositorio salvo la carpeta de salida (nueva):
  --salida (por defecto PEI2\resultados\escalado\reparto56\v2):
    orbitas\             scripts de las 56 orbitas + orbitas.json
    <estrategia>.json    inicio/fin de cada orbita en cada sesion, tiempo total, ocioso
    tareas.csv           una fila por orbita y estrategia
    tabla_reparto.csv    comparativa de las tres estrategias
    gantt_reparto.png    un diagrama de Gantt por estrategia
Solo IMPORTA barridos\lunar_mcp.py y barridos\preparar_orbitas.py (sin crear __pycache__).

Uso (desde PEI2\, PowerShell):
    $py = "GMAT-mcp\.venv\Scripts\python"
    $env:GMAT_MCP_CONFIG = "GMAT-mcp\profiles.local.toml"
    & $py resultados\escalado\reparto56\reparto56_v2.py
Opciones: --sesiones 8  --dias 40  --salida C:\...  --solo-preparar
"""
import argparse
import asyncio
import csv
import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True          # no crear __pycache__ en barridos\

INCS = [0, 5, 7, 10, 14, 18, 30, 35, 38, 42, 56, 70, 84, 90]
RAANS = [0, 90, 180, 270]
ALT = 100.0
ECC = 0.001
TOL = 1e-10
R_CHOQUE = 1738.2


def parametros():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pei2", default=".", help="carpeta PEI2 (por defecto la actual)")
    p.add_argument("--salida", help="por defecto PEI2\\resultados\\escalado\\reparto56\\v2")
    p.add_argument("--sesiones", type=int, default=8)
    p.add_argument("--dias", type=float, default=40.0, help="horizonte [dias]")
    p.add_argument("--config", help="profiles.local.toml (por defecto GMAT_MCP_CONFIG)")
    p.add_argument("--solo-preparar", action="store_true",
                   help="solo genera las 56 orbitas y sale")
    return p.parse_args()


# ------------------------------------------------------------------ orbitas
def preparar(L, P, carpeta, dias, config):
    """56 orbitas -> un script por orbita (para propagate_custom) y orbitas.json."""
    hecho = carpeta / "orbitas.json"
    if hecho.is_file():
        casos = json.loads(hecho.read_text(encoding="utf-8"))["casos"]
        if len(casos) == len(INCS) * len(RAANS):
            print("Orbitas ya preparadas en", carpeta)
            return casos
    carpeta.mkdir(parents=True, exist_ok=True)
    sma = L.R_LUNA + ALT
    orbitas = [dict(sma=sma, ecc=ECC, inc=float(i), raan=float(r), aop=0.0, ta=0.0)
               for i in INCS for r in RAANS]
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
        (carpeta / (cid + ".script")).write_text(
            L.script_caso(estado, L.EPOCA, desc, "Orbita lunar baja " + cid, 50,
                          dias=int(dias), informe=cid + "_info.txt"),
            encoding="ascii", newline="\n")
        casos.append(dict(caso_id=cid, script=cid + ".script", inc=o["inc"], raan=o["raan"],
                          alt=ALT, ecc=ECC, estado_LunaMJ2000Eq=estado))
    L.guardar_json(dict(nombre="reparto56_v2", casos=casos), hecho)
    print("Orbitas escritas en", carpeta)
    return casos


# ------------------------------------------------------------------ ejecucion
async def un_caso(mcp, sesion, caso, carpeta_orb, dias):
    await mcp.cargar(sesion, carpeta_orb / caso["script"])
    res = await mcp.llamar(
        "propagate_custom", gmat_session=sesion, duration_s=dias * 86400.0,
        integrator="gbs", rtol=TOL, atol=TOL, ephemeris_step_s=0.0,
        stop_radius_km=R_CHOQUE, history_step_s=0.0, options={})
    parada = res.get("stop") or {}
    tim = res.get("timing") or {}
    return dict(vida_dias=parada.get("lifetime_days") if parada.get("stopped") else None,
                choco=bool(parada.get("stopped")), nfev=tim.get("nfev"),
                t_gbs_s=tim.get("total_s"), t_gmat_s=tim.get("inside_gmat_s"))


async def estrategia(L, nombre, n_ses, listas, cola_compartida, carpeta_orb, dias, config):
    """listas: n_ses listas fijas (reparto fijo) o None; cola_compartida: lista ordenada o None."""
    tareas = []
    async with L.conectar(config) as mcp:
        sesiones = [await mcp.crear_sesion() for _ in range(n_ses)]
        cola = asyncio.Queue()
        for c in (cola_compartida or []):
            cola.put_nowait(c)
        t0 = time.perf_counter()

        async def trabajador(k, sesion):
            propias = list(listas[k]) if listas else None
            while True:
                if propias is not None:
                    if not propias:
                        return
                    c = propias.pop(0)
                else:
                    try:
                        c = cola.get_nowait()
                    except asyncio.QueueEmpty:
                        return
                ini = time.perf_counter() - t0
                try:
                    r = await un_caso(mcp, sesion, c, carpeta_orb, dias)
                    err = None
                except Exception as e:
                    r, err = {}, str(e)
                fin = time.perf_counter() - t0
                tareas.append(dict(estrategia=nombre, sesion=k, caso=c["caso_id"], inc=c["inc"],
                                   raan=c["raan"], inicio_s=ini, fin_s=fin, duracion_s=fin - ini,
                                   error=err, **r))
                vida = r.get("vida_dias")
                print("  [%s] S%d %-16s %7.1f -> %7.1f s  %s%s"
                      % (nombre, k, c["caso_id"], ini, fin,
                         ("choca a %.3f d" % vida) if vida is not None else "no choca",
                         "  FALLO: " + err if err else ""), flush=True)

        try:
            await asyncio.gather(*(trabajador(k, s) for k, s in enumerate(sesiones)))
        finally:
            total = time.perf_counter() - t0
            for s in sesiones:
                await mcp.cerrar_sesion(s)
    ses = []
    for k in range(n_ses):
        mias = [t for t in tareas if t["sesion"] == k]
        ocupado = sum(t["duracion_s"] for t in mias)
        ses.append(dict(sesion=k, n_orbitas=len(mias),
                        orbitas=[t["caso"] for t in sorted(mias, key=lambda t: t["inicio_s"])],
                        ocupado_s=ocupado, fin_ultima_s=max((t["fin_s"] for t in mias), default=0.0),
                        ocioso_s=total - ocupado))
    return dict(estrategia=nombre, sesiones_n=n_ses, t_total_s=total, sesiones=ses,
                tareas=sorted(tareas, key=lambda t: (t["sesion"], t["inicio_s"])))


# ------------------------------------------------------------------ grafica
def gantt(resultados, n_ses, dias, ruta):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
    except ImportError:
        print("(matplotlib no disponible: no se dibuja el Gantt)")
        return
    tmax = max(r["t_total_s"] for r in resultados)
    fig, axs = plt.subplots(len(resultados), 1, figsize=(15, 3.2 * len(resultados) + 0.8),
                            sharex=True)
    titulos = dict(fijo="1. Reparto fijo (7 consecutivas por sesion)",
                   dinamico="2. Cola dinamica (orden inc, RAAN)",
                   largas="3. Largas primero (cola por duracion decreciente)")
    for ax, r in zip(axs, resultados):
        for t in r["tareas"]:
            c = "#E07B00" if t.get("choco") else "#1F5FD6"
            if t.get("error"):
                c = "#B00020"
            ax.barh(t["sesion"], t["duracion_s"], left=t["inicio_s"], height=0.72,
                    color=c, edgecolor="black", lw=0.5)
            if t["duracion_s"] > 0.035 * tmax:
                ax.text(t["inicio_s"] + t["duracion_s"] / 2, t["sesion"],
                        "%g/%g" % (t["inc"], t["raan"]), ha="center", va="center",
                        fontsize=7, color="white")
        ax.axvline(r["t_total_s"], color="red", lw=1.2, ls="--")
        ocioso = sum(s["ocioso_s"] for s in r["sesiones"])
        ef = sum(s["ocupado_s"] for s in r["sesiones"]) / (n_ses * r["t_total_s"])
        ax.set_title("%s   T = %.1f s, ocioso total = %.1f s, eficiencia = %.2f"
                     % (titulos.get(r["estrategia"], r["estrategia"]), r["t_total_s"], ocioso, ef),
                     fontsize=10, loc="left")
        ax.set_yticks(range(n_ses))
        ax.set_yticklabels(["Sesion %d" % k for k in range(n_ses)])
        ax.invert_yaxis()
        ax.grid(axis="x", alpha=0.3)
    axs[-1].set_xlabel("Tiempo desde el inicio del barrido [s]   (etiqueta: inc/RAAN en grados)")
    axs[-1].set_xlim(0, tmax * 1.02)
    axs[0].legend(handles=[Patch(color="#E07B00", label="choca antes de %g d" % dias),
                           Patch(color="#1F5FD6", label="no choca (%g d completos)" % dias)],
                  loc="upper right", fontsize=8)
    fig.suptitle("Version 2: reparto de 56 orbitas heterogeneas en %d sesiones (GBS 1e-10, parada por choque)"
                 % n_ses)
    fig.savefig(ruta, dpi=150, bbox_inches="tight")
    print("Gantt:", ruta)


# ------------------------------------------------------------------ principal
def main():
    a = parametros()
    pei2 = Path(a.pei2).resolve()
    if not (pei2 / "barridos" / "lunar_mcp.py").is_file():
        sys.exit(f"No encuentro barridos\\lunar_mcp.py en {pei2}: ejecuta desde PEI2 o usa --pei2")
    sys.path.insert(0, str(pei2 / "barridos"))
    import lunar_mcp as L
    import preparar_orbitas as P

    n_ses = a.sesiones
    salida = Path(a.salida) if a.salida else pei2 / "resultados" / "escalado" / "reparto56" / "v2"
    carpeta_orb = salida / "orbitas"
    casos = preparar(L, P, carpeta_orb, a.dias, a.config)
    casos = sorted(casos, key=lambda c: (c["inc"], c["raan"]))
    if a.solo_preparar:
        return
    if len(casos) % n_ses:
        print(f"Aviso: {len(casos)} orbitas no se reparten igual entre {n_ses} sesiones")

    resultados = {}
    print("== 1. Reparto fijo (%d orbitas consecutivas por sesion)" % (len(casos) // n_ses))
    por = len(casos) // n_ses
    listas = [casos[por * k: por * (k + 1)] for k in range(n_ses)]
    for k, resto in enumerate(casos[por * n_ses:]):
        listas[k].append(resto)
    resultados["fijo"] = asyncio.run(
        estrategia(L, "fijo", n_ses, listas, None, carpeta_orb, a.dias, a.config))

    print("== 2. Cola dinamica (orden inc, RAAN)")
    resultados["dinamico"] = asyncio.run(
        estrategia(L, "dinamico", n_ses, None, casos, carpeta_orb, a.dias, a.config))

    dur = {t["caso"]: t["duracion_s"] for t in resultados["dinamico"]["tareas"]}
    largas = sorted(casos, key=lambda c: -dur.get(c["caso_id"], 0.0))
    print("== 3. Largas primero (por duracion medida en 'dinamico')")
    resultados["largas"] = asyncio.run(
        estrategia(L, "largas", n_ses, None, largas, carpeta_orb, a.dias, a.config))

    orden = ["fijo", "dinamico", "largas"]
    for n in orden:
        L.guardar_json(resultados[n], salida / (n + ".json"))
    campos = ["estrategia", "sesion", "caso", "inc", "raan", "inicio_s", "fin_s", "duracion_s",
              "vida_dias", "choco", "nfev", "t_gbs_s", "t_gmat_s", "error"]
    with open(salida / "tareas.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, extrasaction="ignore")
        w.writeheader()
        for n in orden:
            w.writerows(resultados[n]["tareas"])

    print("\nEstrategia   T total [s]   ocioso total [s]   eficiencia   max/min ocupado por sesion")
    with open(salida / "tabla_reparto.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["estrategia", "t_total_s", "ocioso_total_s"]
                   + ["ocioso_s%d" % k for k in range(n_ses)]
                   + ["eficiencia", "carga_total_s", "cota_inferior_s"])
        for n in orden:
            r = resultados[n]
            oc = [s["ocioso_s"] for s in r["sesiones"]]
            ocu = [s["ocupado_s"] for s in r["sesiones"]]
            carga = sum(ocu)
            ef = carga / (n_ses * r["t_total_s"])
            mas_larga = max(t["duracion_s"] for t in r["tareas"])
            cota = max(carga / n_ses, mas_larga)
            w.writerow([n, "%.2f" % r["t_total_s"], "%.2f" % sum(oc)] + ["%.2f" % x for x in oc]
                       + ["%.3f" % ef, "%.2f" % carga, "%.2f" % cota])
            print("%-10s %10.1f %16.1f %12.2f      %.1f / %.1f"
                  % (n, r["t_total_s"], sum(oc), ef, max(ocu), min(ocu)))
    chocan = sum(1 for t in resultados["dinamico"]["tareas"] if t.get("choco"))
    print("Orbitas que chocan antes de %g d: %d de %d" % (a.dias, chocan, len(casos)))
    gantt([resultados[n] for n in orden], n_ses, a.dias, salida / "gantt_reparto.png")
    print("Resultados en", salida)


if __name__ == "__main__":
    main()
