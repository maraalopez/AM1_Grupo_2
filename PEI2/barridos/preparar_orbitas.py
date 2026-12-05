r"""
preparar_orbitas.py - Prepara las orbitas de un barrido (guia, seccion 9).

Para cada inclinacion define la orbita respecto al ECUADOR LUNAR de la fecha
(LunaEcuador), la convierte con GMAT a cartesianas en LunaMJ2000Eq (que es lo que
necesita propagate_custom) y escribe:

    misiones/<nombre>/Luna_i<inc>.script   un script de GMAT por orbita (solo ASCII)
    misiones/<nombre>/orbitas.json         lista de casos (la lee barrido.py)

Se fijan RAAN y AOP (la vida util depende mucho de ellos, no solo de la inclinacion:
con RAAN=AOP=0 el PFS-2 cae a los 12,1 d y con RAAN=AOP=180 a los 44,8 d).

Uso (desde PEI2/, con el Python del venv de GMAT-mcp):
    GMAT-mcp\.venv\Scripts\python barridos\preparar_orbitas.py minigrid --inc 11 27 40 50 76
    ... --alt 100 --ecc 0.001 --raan 0 --aop 0 --ta 0 --dias 120 --grado 50
"""
import argparse
import asyncio
from pathlib import Path

import lunar_mcp as L


def parametros():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("nombre", help="nombre del barrido (carpeta misiones/<nombre>)")
    p.add_argument("--inc", type=float, nargs="+", required=True,
                   help="inclinaciones [deg] respecto al ecuador lunar")
    p.add_argument("--alt", type=float, default=100.0, help="altitud inicial [km]")
    p.add_argument("--ecc", type=float, default=0.001)
    p.add_argument("--raan", type=float, default=0.0, help="[deg] respecto al ecuador lunar")
    p.add_argument("--aop", type=float, default=0.0, help="[deg]")
    p.add_argument("--ta", type=float, default=0.0, help="[deg]")
    p.add_argument("--epoca", default=L.EPOCA)
    p.add_argument("--dias", type=int, default=120, help="horizonte [dias]")
    p.add_argument("--grado", type=int, default=50, help="grado y orden de LP165P")
    p.add_argument("--config", help="profiles.local.toml (por defecto GMAT-mcp/profiles.local.toml)")
    return p.parse_args()


async def convertir(orbitas, carpeta, epoca, grado, config):
    """Una sola sesion y una sola ejecucion de GMAT para todas las orbitas."""
    informe = (carpeta / "_conversion.txt").resolve()
    informe.unlink(missing_ok=True)
    texto = L.script_conversion(orbitas, informe.as_posix(), epoca, grado)
    (carpeta / "_conversion.script").write_text(texto, encoding="ascii", newline="\n")
    async with L.conectar(config) as mcp:
        sesion = await mcp.crear_sesion()
        try:
            await mcp.cargar(sesion, carpeta / "_conversion.script")
            run = await mcp.ejecutar(sesion)
        finally:
            await mcp.cerrar_sesion(sesion)
    if not informe.exists():                  # GMAT lo dejo en la carpeta del run
        hallados = list(Path(run["directory"]).rglob("_conversion.txt"))
        if not hallados:
            raise FileNotFoundError(f"GMAT no escribio {informe}")
        informe = hallados[0]
    filas = L.leer_numeros(informe)
    if len(filas) != len(orbitas):
        raise RuntimeError(f"{len(filas)} lineas en el informe, esperaba {len(orbitas)}")
    return filas


def main():
    a = parametros()
    carpeta = L.PEI2 / "misiones" / a.nombre
    carpeta.mkdir(parents=True, exist_ok=True)
    sma = L.R_LUNA + a.alt
    orbitas = [dict(sma=sma, ecc=a.ecc, inc=i, raan=a.raan, aop=a.aop, ta=a.ta)
               for i in a.inc]
    filas = asyncio.run(convertir(orbitas, carpeta, a.epoca, a.grado, a.config))
    casos = []
    for o, f in zip(orbitas, filas):
        estado = f[:6]
        # comprobacion: GMAT debe devolver la inclinacion pedida respecto al ecuador lunar
        if abs(f[6] - o["inc"]) > 1e-6:
            raise RuntimeError(f"inclinacion de vuelta {f[6]} != {o['inc']}")
        cid = "Luna_i%g" % o["inc"]
        orbita = ("a = %.1f km (altitud %g km), e = %g, i = %g deg, RAAN = %g, AOP = %g, TA = %g"
                  % (sma, a.alt, a.ecc, o["inc"], a.raan, a.aop, a.ta))
        script = carpeta / (cid + ".script")
        script.write_text(
            L.script_caso(estado, a.epoca, orbita, "Orbita lunar baja " + cid, a.grado,
                          dias=a.dias, informe=cid + "_PD78.txt"),
            encoding="ascii", newline="\n")
        casos.append(dict(caso_id=cid, script=script.name, inc=o["inc"], alt=a.alt,
                          ecc=a.ecc, raan=a.raan, aop=a.aop, ta=a.ta, epoca=a.epoca,
                          grado=a.grado, horizonte_dias=a.dias, estado_LunaMJ2000Eq=estado))
        print("  %-12s estado = %s" % (cid, ", ".join("%.6f" % v for v in estado)))
    L.guardar_json(dict(nombre=a.nombre, casos=casos), carpeta / "orbitas.json")
    print("Escrito:", carpeta)


if __name__ == "__main__":
    main()
