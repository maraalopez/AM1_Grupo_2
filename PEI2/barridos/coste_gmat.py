r"""
coste_gmat.py - Coste de los integradores PROPIOS DE GMAT sobre las mismas orbitas del barrido.

Para comparar con nuestro GBS (barrido.py) hace falta el mismo tipo de numero:
  * t_pared_s : tiempo de la ejecucion en GMAT (run_mission, sin escribir ficheros de pasos)
  * nfev      : evaluaciones de f. GMAT no las da: se ESTIMAN como pasos x etapas del metodo
                (tabla ETAPAS de lunar_mcp.py). Es una cota inferior (no cuenta pasos
                rechazados) y se anota nfev_origen = "estimado".
Los pasos se cuentan en una segunda corrida con EphemerisFile StepSize = IntegratorSteps
(escribir el fichero cuesta tiempo y falsearia la medida, por eso van separadas).

Mismo instante final que el GBS: en los casos que chocan se propaga hasta la vida util que dio
el GBS (--referencia, por defecto la repeticion 1 del GBS); en los que no, hasta el horizonte.
Asi se compara el coste de recorrer EXACTAMENTE el mismo tramo, sin depender de que el stop de GMAT
detecte o no un contacto rasante (en i = 11 deg se salta el primero).

Salida igual que barrido.py:  resultados/<nombre>/<abrev>_tol<tol>_1sesion[_repN]/   (despues se pueden mover a una carpeta por persona, p. ej. DANI/){<caso>.json, resumen.csv}
  (abrev: pd78, rk89, pd853, abm)

Uso (desde PEI2/):
    GMAT-mcp\.venv\Scripts\python barridos\coste_gmat.py minigrid --integrador PrinceDormand78 --tol 1e-10
    integradores de GMAT: PrinceDormand78, RungeKutta89, PrinceDormand853, AdamsBashforthMoulton
Regla de medida: repetir 3-5 veces y quedarse con la mediana.
"""
import argparse
import asyncio
import csv
import json
from datetime import datetime
from pathlib import Path

import lunar_mcp as L


def parametros():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("nombre")
    p.add_argument("--integrador", default="PrinceDormand78", choices=sorted(L.ETAPAS))
    p.add_argument("--tol", type=float, default=1e-10, help="Accuracy de GMAT")
    p.add_argument("--dias", type=float, help="horizonte [dias]")
    p.add_argument("--sin-pasos", action="store_true", help="solo tiempo, no cuenta pasos")
    p.add_argument("--referencia", help="resumen.csv del GBS con las vidas utiles (por defecto "
                   "resultados/<nombre>/DANI/gbs_medianarep1/resumen.csv)")
    p.add_argument("--rep", type=int, help="numero de repeticion: se anade _rep<N> al nombre de la carpeta")
    p.add_argument("--config", help="profiles.local.toml")
    return p.parse_args()


ABREV = {"PrinceDormand78": "pd78", "RungeKutta89": "rk89", "PrinceDormand853": "pd853",
         "AdamsBashforthMoulton": "abm"}


def leer_referencia(ruta):
    """{caso_id: (vida_dias, choco)} del resumen.csv del GBS."""
    with open(ruta, newline="", encoding="utf-8") as fh:
        return {f["caso_id"]: (float(f["vida_dias"]), f["choco"] == "True")
                for f in csv.DictReader(fh)}


def leer_informe(ruta):
    """Informe de script_caso: dias, fecha (4 palabras), X..VZ, ECC, INC, Altitude, hp.
    Salta cabeceras (GMAT las repite) y devuelve filas [dia, ecc, altitud, hp, X, Y, Z, VX, VY, VZ]."""
    filas = []
    for linea in Path(ruta).read_text(encoding="utf-8").splitlines():
        p = linea.split()
        try:
            v = [float(p[0])] + [float(x) for x in p[5:]]
        except (ValueError, IndexError):
            continue
        filas.append([v[0], v[7], v[9], v[10]] + v[1:7])  # dia, ecc, altitud, hp, estado
    return filas


def contar_pasos(ruta):
    """Pasos del integrador = puntos del .e (StepSize = IntegratorSteps) menos el inicial."""
    n, dentro = 0, False
    for linea in Path(ruta).read_text(encoding="utf-8").splitlines():
        if linea.startswith("EphemerisTimePosVel"):
            dentro = True
        elif dentro and linea.strip() and linea[0] in "0123456789-":
            n += 1
    return max(0, n - 1)


def segundos(run):
    t0 = datetime.fromisoformat(run["started_at"])
    t1 = datetime.fromisoformat(run["finished_at"])
    return (t1 - t0).total_seconds()


async def main_async(a):
    carpeta = L.PEI2 / "misiones" / a.nombre
    casos = json.loads((carpeta / "orbitas.json").read_text(encoding="utf-8"))["casos"]
    etiqueta = "%s_tol%g_1sesion" % (ABREV.get(a.integrador, a.integrador), a.tol)
    if a.rep:
        etiqueta += "_rep%d" % a.rep
    ruta_ref = Path(a.referencia) if a.referencia else (
        L.PEI2 / "resultados" / a.nombre / "DANI" / "gbs_medianarep1" / "resumen.csv")
    referencia = leer_referencia(ruta_ref)
    salida = L.PEI2 / "resultados" / a.nombre / etiqueta
    trabajo = salida / "_trabajo"
    trabajo.mkdir(parents=True, exist_ok=True)
    filas = []
    async with L.conectar(a.config) as mcp:
        sesion = await mcp.crear_sesion()
        try:
            for c in casos:
                dias = a.dias or c["horizonte_dias"]
                cid = c["caso_id"]
                vida_ref, choco = referencia[cid]
                hasta = vida_ref if choco else dias          # mismo instante final que el GBS
                informe = (trabajo / (cid + "_informe.txt")).resolve()
                efem = (trabajo / (cid + "_pasos.e")).resolve()
                kw = dict(estado=c["estado_LunaMJ2000Eq"], epoca=c["epoca"],
                          orbita="i = %g deg, RAAN = %g, AOP = %g" % (c["inc"], c["raan"], c["aop"]),
                          titulo="Coste GMAT " + cid, grado=c["grado"], integrador=a.integrador,
                          tol=a.tol, dias=dias, hasta_dias=hasta)
                # 1) corrida de TIEMPO (sin fichero de pasos)
                informe.unlink(missing_ok=True)
                (trabajo / (cid + ".script")).write_text(
                    L.script_caso(informe=informe.as_posix(), **kw), encoding="ascii",
                    newline="\n")
                await mcp.cargar(sesion, trabajo / (cid + ".script"))
                run = await mcp.ejecutar(sesion)
                t_pared = segundos(run)
                diario = leer_informe(informe)
                dia, ecc, alt, _ = diario[-1][:4]              # estado en `hasta` (alt ~ 0 si choca)
                estado_final = diario[-1][4:10]
                # 2) corrida de PASOS
                pasos = None
                if not a.sin_pasos:
                    efem.unlink(missing_ok=True)
                    (trabajo / (cid + "_pasos.script")).write_text(
                        L.script_caso(informe=(trabajo / (cid + "_i2.txt")).resolve().as_posix(),
                                      pasos=efem.as_posix(), **kw),
                        encoding="ascii", newline="\n")
                    await mcp.cargar(sesion, trabajo / (cid + "_pasos.script"))
                    await mcp.ejecutar(sesion)
                    pasos = contar_pasos(efem)
                    if pasos == 0:                    # no seguir: saldria nfev = 0 en todos los casos
                        raise RuntimeError("0 pasos en %s: GMAT no escribio el fichero de pasos. "
                                           "Avisa antes de repetir toda la serie." % efem)
                etapas = L.ETAPAS[a.integrador]
                nfev = None if pasos is None else pasos * etapas
                reg = dict(caso_id=cid, caso=c,
                           config=dict(integrador="gmat:" + a.integrador, rtol=a.tol, atol=a.tol,
                                       opciones={}, horizonte_dias=dias, etapas_asumidas=etapas,
                                       hasta_dias=hasta, referencia=str(ruta_ref)),
                           resultado=dict(vida_dias=dia, choco=choco, e_final=ecc,
                                          altitud_final=alt),
                           t_pared_s=t_pared,
                           mcp=dict(timing=dict(nfev=nfev, total_s=t_pared),
                                    stats=dict(n_aceptados=pasos, n_rechazados=None),
                                    nfev_origen="estimado",
                                    # para plot_barrido kind=trabajo_precision
                                    final_state=estado_final, final_time_s=dia * 86400.0))
                L.guardar_json(reg, salida / (cid + ".json"))
                filas.append((c, reg, pasos))
                print("  %-12s vida = %.4f d (%s)  pasos = %s  nfev~ %s  t = %.1f s"
                      % (cid, dia, "choca" if choco else "no choca", pasos, nfev, t_pared),
                      flush=True)
        finally:
            await mcp.cerrar_sesion(sesion)
    with open(salida / "resumen.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["caso_id", "inc", "raan", "aop", "vida_dias", "choco", "nfev", "nfev_origen",
                    "n_aceptados", "n_rechazados", "t_total_s", "t_gmat_s", "t_integrador_s",
                    "t_pared_s", "sesiones", "t_barrido_s"])
        for c, r, pasos in sorted(filas, key=lambda f: f[0]["inc"]):
            w.writerow([r["caso_id"], c["inc"], c["raan"], c["aop"], r["resultado"]["vida_dias"],
                        r["resultado"]["choco"], r["mcp"]["timing"]["nfev"], "estimado", pasos,
                        "", "%.3f" % r["t_pared_s"], "", "", "%.3f" % r["t_pared_s"], 1, ""])
    print("Resultados en", salida)


if __name__ == "__main__":
    asyncio.run(main_async(parametros()))
