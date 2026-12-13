r"""
barrido.py - Lanza un barrido de orbitas por el MCP con varias sesiones (guia, seccion 9).

Por cada orbita de misiones/<nombre>/orbitas.json: carga su script en una sesion de GMAT
y llama a propagate_custom con nuestro integrador y parada por choque (radio de la Luna).
Con --sesiones N hay N sesiones (N procesos de GMAT) trabajando a la vez.

Salida en resultados/<nombre>/<etiqueta>/ :
    <caso>.json    resultado completo del MCP + caso + configuracion
    <caso>_history.csv   (si --historia) pasos aceptados
    resumen.csv    una fila por caso:  vida util, nfev, tiempos...
    escalado.csv   (con --escalado) tiempo total para 1, 2, 4... sesiones

Uso (desde PEI2/):
    GMAT-mcp\.venv\Scripts\python barridos\barrido.py minigrid --sesiones 2
    ... --integrador gbs --rtol 1e-10 --atol 1e-10 --opciones "{\"secuencia\": \"bulirsch\"}"
    ... --escalado 1 2 4       (mide el tiempo con 1, 2 y 4 sesiones, para el speedup)
Regla de medida: tiempos con --efemerides 0 (por defecto) y repetir 3-5 veces.
"""
import argparse
import asyncio
import csv
import json
import platform
import shutil
import time
from pathlib import Path

import lunar_mcp as L


def parametros():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("nombre", help="carpeta misiones/<nombre> con orbitas.json")
    p.add_argument("--etiqueta", help="subcarpeta de resultados (por defecto integrador_tol)")
    p.add_argument("--integrador", default="gbs", help="modulo de integradores/ (list_integrators)")
    p.add_argument("--rtol", type=float, default=1e-10)
    p.add_argument("--atol", type=float, default=1e-10)
    p.add_argument("--opciones", default="{}", help='JSON, p. ej. {"secuencia": "bulirsch"}')
    p.add_argument("--dias", type=float, help="horizonte [dias] (por defecto el de orbitas.json)")
    p.add_argument("--sesiones", type=int, default=1)
    p.add_argument("--escalado", type=int, nargs="+", help="lista de numeros de sesiones")
    p.add_argument("--efemerides", type=float, default=0.0, help="paso [s]; 0 al medir tiempos")
    p.add_argument("--historia", type=float, default=0.0, help="paso [s] de history.csv")
    p.add_argument("--radio-choque", type=float, default=L.R_LUNA)
    p.add_argument("--config", help="profiles.local.toml")
    return p.parse_args()


async def un_caso(mcp, sesion, caso, carpeta_mision, a, opciones, salida, t_ref=None,
                  n_sesion=0):
    t0 = time.perf_counter()
    t_ref = t0 if t_ref is None else t_ref
    await mcp.cargar(sesion, carpeta_mision / caso["script"])
    dias = a.dias or caso["horizonte_dias"]
    res = await mcp.llamar(
        "propagate_custom", gmat_session=sesion, duration_s=dias * 86400.0,
        integrator=a.integrador, rtol=a.rtol, atol=a.atol,
        ephemeris_step_s=a.efemerides, stop_radius_km=a.radio_choque,
        history_step_s=a.historia, options=opciones)
    t1 = time.perf_counter()
    t_pared = t1 - t0
    parada = res.get("stop") or {}
    vida = parada.get("lifetime_days")        # si no choca: el horizonte
    choco = bool(parada.get("stopped"))
    reg = dict(caso_id=caso["caso_id"], caso=caso,
               config=dict(integrador=a.integrador, rtol=a.rtol, atol=a.atol,
                           opciones=opciones, horizonte_dias=dias,
                           radio_choque=a.radio_choque, efemerides_s=a.efemerides),
               resultado=dict(vida_dias=vida, choco=choco),
               t_pared_s=t_pared, mcp=res,
               # para el diagrama de Gantt (plot_barrido kind=gantt)
               sesion=n_sesion, t_inicio_s=t0 - t_ref, t_fin_s=t1 - t_ref)
    L.guardar_json(reg, salida / (caso["caso_id"] + ".json"))
    if a.historia > 0:
        h = Path((res.get("history") or {}).get("path", ""))
        if h.is_file():
            shutil.copy(h, salida / (caso["caso_id"] + "_history.csv"))
    return reg


async def barrer(a, n_sesiones, salida, casos, carpeta_mision, opciones):
    """Reparte los casos entre n_sesiones sesiones; devuelve (registros, tiempo_total)."""
    salida.mkdir(parents=True, exist_ok=True)
    cola = asyncio.Queue()
    for c in casos:
        cola.put_nowait(c)
    registros, fallos = [], []
    async with L.conectar(a.config) as mcp:
        sesiones = [await mcp.crear_sesion() for _ in range(n_sesiones)]

        async def trabajador(n_sesion, sesion):
            while True:
                try:
                    caso = cola.get_nowait()
                except asyncio.QueueEmpty:
                    return
                try:
                    reg = await un_caso(mcp, sesion, caso, carpeta_mision, a, opciones, salida,
                                        t_ref=t0, n_sesion=n_sesion)
                    registros.append(reg)
                    nfev = (reg["mcp"].get("timing") or {}).get("nfev")
                    print("  %-12s vida = %s d (%s)  nfev = %s   t = %.1f s"
                          % (caso["caso_id"], reg["resultado"]["vida_dias"],
                             "choca" if reg["resultado"]["choco"] else "no choca", nfev,
                             reg["t_pared_s"]), flush=True)
                except Exception as e:                     # un caso malo no tumba el barrido
                    fallos.append((caso["caso_id"], str(e)))
                    print("  %-12s FALLO: %s" % (caso["caso_id"], e), flush=True)

        t0 = time.perf_counter()
        try:
            await asyncio.gather(*(trabajador(k, s) for k, s in enumerate(sesiones)))
        finally:
            total = time.perf_counter() - t0
            for s in sesiones:
                await mcp.cerrar_sesion(s)
    if fallos:
        L.guardar_json(fallos, salida / "fallos.json")
    return sorted(registros, key=lambda r: r["caso"]["inc"]), total


def escribir_resumen(registros, total, n_sesiones, salida):
    with open(salida / "resumen.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["caso_id", "inc", "raan", "aop", "vida_dias", "choco", "nfev",
                    "nfev_origen", "n_aceptados", "n_rechazados", "t_total_s", "t_gmat_s", "t_integrador_s",
                    "t_pared_s", "sesiones", "t_barrido_s", "sesion", "t_inicio_s", "t_fin_s"])
        for r in registros:
            m = r["mcp"]
            ti = m.get("timing") or {}
            st = m.get("stats") or {}
            c = r["caso"]
            w.writerow([r["caso_id"], c["inc"], c["raan"], c["aop"],
                        r["resultado"]["vida_dias"], r["resultado"]["choco"], ti.get("nfev"), "contado_mcp",
                        st.get("n_aceptados"), st.get("n_rechazados"), ti.get("total_s"),
                        ti.get("inside_gmat_s"), ti.get("integrator_s"), "%.3f" % r["t_pared_s"],
                        n_sesiones, "%.3f" % total, r.get("sesion", ""),
                        "%.3f" % r.get("t_inicio_s", 0.0), "%.3f" % r.get("t_fin_s", 0.0)])


def main():
    a = parametros()
    opciones = json.loads(a.opciones)
    carpeta_mision = L.PEI2 / "misiones" / a.nombre
    datos = json.loads((carpeta_mision / "orbitas.json").read_text(encoding="utf-8"))
    casos = datos["casos"]
    etiqueta = a.etiqueta or "%s_%g" % (a.integrador, a.rtol)
    base = L.PEI2 / "resultados" / a.nombre / etiqueta
    print("Barrido %s: %d orbitas, integrador %s, rtol=%g atol=%g, %s"
          % (a.nombre, len(casos), a.integrador, a.rtol, a.atol, platform.platform()))
    escalado = []
    for n in (a.escalado or [a.sesiones]):
        print("== %d sesion(es) ==" % n)
        salida = base if not a.escalado else base / ("sesiones_%d" % n)
        regs, total = asyncio.run(barrer(a, n, salida, casos, carpeta_mision, opciones))
        escribir_resumen(regs, total, n, salida)
        print("   barrido completo en %.1f s" % total)
        escalado.append((n, total, len(regs)))
    if a.escalado:
        t1 = escalado[0][1]
        with open(base / "escalado.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["sesiones", "t_total_s", "casos_ok", "speedup_vs_primera"])
            for n, t, k in escalado:
                w.writerow([n, "%.3f" % t, k, "%.3f" % (t1 / t)])
    print("Resultados en", base)


if __name__ == "__main__":
    main()
