r"""
preparar_mapa.py - Prepara las orbitas del MAPA de vida util (inclinacion x altitud).

Es preparar_orbitas.py para muchas altitudes a la vez. Cambia dos cosas:
  * el caso_id lleva la altitud (Luna_a100_i40), para que todas las orbitas quepan
    en una sola carpeta de resultados (plot_barrido kind=vida dibuja el mapa con ellas);
  * las orbitas se ordenan de la altitud MAS ALTA a la mas baja. barrido.py las lanza en
    ese orden, asi la fila de arriba (la que no deberia chocar) sale la primera.

Con --pendientes <carpeta de resultados> deja fuera las orbitas que ya tienen su JSON
(para seguir un barrido que se corto sin repetir lo hecho).

Uso (desde PEI2/, con el Python del venv de GMAT-mcp):
    & $py barridos\preparar_mapa.py mapa50 --alt 20 40 60 80 100 120 140 160 180 200 ^
          --inc-de 0 --inc-a 90 --inc-paso 1 --grado 50 --dias 120
    & $py barridos\barrido.py mapa50 --integrador gbs --rtol 1e-10 --atol 1e-10 --sesiones 5
Si se corta:
    & $py barridos\preparar_mapa.py mapa50 ... --pendientes resultados\mapa50\gbs_1e-10
    y se vuelve a lanzar barrido.py con otra --etiqueta; luego se juntan los JSON en una carpeta.
"""
import argparse
import asyncio
from pathlib import Path

import lunar_mcp as L
from preparar_orbitas import convertir


def parametros():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("nombre", help="nombre del barrido (carpeta misiones/<nombre>)")
    p.add_argument("--alt", type=float, nargs="+", required=True, help="altitudes iniciales [km]")
    p.add_argument("--inc-de", type=float, default=0.0)
    p.add_argument("--inc-a", type=float, default=90.0)
    p.add_argument("--inc-paso", type=float, default=1.0)
    p.add_argument("--ecc", type=float, default=0.001)
    p.add_argument("--raan", type=float, default=0.0, help="[deg] respecto al ecuador lunar")
    p.add_argument("--aop", type=float, default=0.0, help="[deg]")
    p.add_argument("--ta", type=float, default=0.0, help="[deg]")
    p.add_argument("--epoca", default=L.EPOCA)
    p.add_argument("--dias", type=int, default=120, help="horizonte [dias]")
    p.add_argument("--grado", type=int, default=50, help="grado y orden de LP165P")
    p.add_argument("--pendientes", help="carpeta de resultados: omite las orbitas que ya tienen JSON")
    p.add_argument("--config", help="profiles.local.toml (por defecto GMAT-mcp/profiles.local.toml)")
    return p.parse_args()


def main():
    a = parametros()
    carpeta = L.PEI2 / "misiones" / a.nombre
    carpeta.mkdir(parents=True, exist_ok=True)
    n_inc = int(round((a.inc_a - a.inc_de) / a.inc_paso)) + 1
    incs = [round(a.inc_de + k * a.inc_paso, 6) for k in range(n_inc)]
    hechos = set()
    if a.pendientes:
        hechos = {r.stem for r in Path(a.pendientes).glob("Luna_a*_i*.json")}
    casos = []
    for alt in sorted(a.alt, reverse=True):            # de arriba abajo
        sma = L.R_LUNA + alt
        orbitas = [dict(sma=sma, ecc=a.ecc, inc=i, raan=a.raan, aop=a.aop, ta=a.ta) for i in incs
                   if "Luna_a%g_i%g" % (alt, i) not in hechos]
        if not orbitas:
            continue
        sub = carpeta / ("_conv_a%g" % alt)
        sub.mkdir(exist_ok=True)
        filas = asyncio.run(convertir(orbitas, sub, a.epoca, a.grado, a.config))
        for o, f in zip(orbitas, filas):
            estado = f[:6]
            if abs(f[6] - o["inc"]) > 1e-6:
                raise RuntimeError(f"inclinacion de vuelta {f[6]} != {o['inc']}")
            cid = "Luna_a%g_i%g" % (alt, o["inc"])
            orbita = ("a = %.1f km (altitud %g km), e = %g, i = %g deg, RAAN = %g, AOP = %g, TA = %g"
                      % (sma, alt, a.ecc, o["inc"], a.raan, a.aop, a.ta))
            script = carpeta / (cid + ".script")
            script.write_text(
                L.script_caso(estado, a.epoca, orbita, "Mapa de vida util " + cid, a.grado,
                              dias=a.dias, informe=cid + "_PD78.txt"),
                encoding="ascii", newline="\n")
            casos.append(dict(caso_id=cid, script=script.name, inc=o["inc"], alt=alt,
                              ecc=a.ecc, raan=a.raan, aop=a.aop, ta=a.ta, epoca=a.epoca,
                              grado=a.grado, horizonte_dias=a.dias, estado_LunaMJ2000Eq=estado))
        print("  altitud %g km: %d orbitas" % (alt, len(orbitas)), flush=True)
    L.guardar_json(dict(nombre=a.nombre, casos=casos), carpeta / "orbitas.json")
    print("Escrito:", carpeta, "-", len(casos), "orbitas")


if __name__ == "__main__":
    main()
