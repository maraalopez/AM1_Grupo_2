r"""
fisica_grados.py - Error de cada integrador con las mismas evaluaciones de f, según la física.

Para cada grado de la gravedad lunar prepara las órbitas i27 e i40 (10 días) y lanza, siempre
a través del MCP (barrido.py y coste_gmat.py):
    referencia     GBS Bulirsch 1e-13
    ac_<tol>       GBS armónica con control de orden (AC)
    bu_<tol>       GBS Bulirsch (BU)
    pd78_tol<tol>  PrinceDormand78 de GMAT
Todo queda en resultados/fisica_NOA/g<grado>/ y se dibuja con
    plot_barrido(carpeta="fisica_NOA", kind="error_vs_grado")

Uso (desde PEI2/, con el Python del venv de GMAT-mcp):
    GMAT-mcp\.venv\Scripts\python barridos\fisica_grados.py
    GMAT-mcp\.venv\Scripts\python barridos\fisica_grados.py --grados 15 30      (solo esos)
Si se corta, se puede relanzar: salta lo que ya tiene sus JSON.
"""
import argparse
import subprocess
import sys
from pathlib import Path

PEI2 = Path(__file__).resolve().parents[1]
PY = sys.executable
TOLS = ["1e-07", "1e-08", "1e-09", "1e-10", "1e-11", "1e-12"]
BULIRSCH = '{"secuencia": "bulirsch"}'


def hecho(carpeta: Path, n_orbitas: int) -> bool:
    return carpeta.is_dir() and len(list(carpeta.glob("*.json"))) >= n_orbitas


def lanzar(*args):
    print(">>", " ".join(str(a) for a in args), flush=True)
    subprocess.run([PY, *map(str, args)], cwd=PEI2, check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grados", type=int, nargs="+", default=[4, 10, 15, 20, 30, 40, 50])
    p.add_argument("--inc", type=float, nargs="+", default=[27, 40])
    p.add_argument("--sesiones", type=int, default=2)
    a = p.parse_args()
    for g in a.grados:
        nombre = f"fisica_NOA/g{g}"
        res = PEI2 / "resultados" / nombre
        if not (PEI2 / "misiones" / nombre / "orbitas.json").exists():
            lanzar("barridos/preparar_orbitas.py", nombre, "--inc", *a.inc, "--dias", 10, "--grado", g)
        n = len(a.inc)
        ses = ["--sesiones", a.sesiones]
        if not hecho(res / "referencia", n):
            lanzar("barridos/barrido.py", nombre, "--integrador", "gbs", "--rtol", "1e-13", "--atol",
                   "1e-13", "--opciones", BULIRSCH, "--etiqueta", "referencia", *ses)
        for t in TOLS:
            if not hecho(res / f"ac_{t}", n):
                lanzar("barridos/barrido.py", nombre, "--integrador", "gbs", "--rtol", t, "--atol", t,
                       "--etiqueta", f"ac_{t}", *ses)
            if not hecho(res / f"bu_{t}", n):
                lanzar("barridos/barrido.py", nombre, "--integrador", "gbs", "--rtol", t, "--atol", t,
                       "--opciones", BULIRSCH, "--etiqueta", f"bu_{t}", *ses)
            if not hecho(res / ("pd78_tol%g_1sesion" % float(t)), n):
                lanzar("barridos/coste_gmat.py", nombre, "--integrador", "PrinceDormand78", "--tol", t,
                       "--referencia", res / "referencia" / "resumen.csv")
        print(f"== grado {g} terminado", flush=True)
    print("Listo. Dibujar con plot_barrido(carpeta='fisica_NOA', kind='error_vs_grado')")


if __name__ == "__main__":
    main()
