r"""
comparar.py - Junta los resumen.csv de un barrido en una sola tabla.

Uso (desde PEI2/):  python barridos\comparar.py minigrid
Una linea por (carpeta de resultados, caso): vida util, nfev, de donde sale nfev y tiempo.
"""
import csv
import sys
from pathlib import Path

import lunar_mcp as L


def main():
    base = L.PEI2 / "resultados" / sys.argv[1]
    filas = []
    for ruta in sorted(base.rglob("resumen.csv")):
        for r in csv.DictReader(open(ruta, encoding="utf-8")):
            filas.append((ruta.parent.relative_to(base).as_posix(), r))
    filas.sort(key=lambda f: (float(f[1]["inc"]), f[0]))
    print("%-34s %-10s %9s %-6s %10s %-10s %8s" % ("carpeta", "caso", "vida (d)", "choca",
                                                    "nfev", "origen", "t (s)"))
    for carpeta, r in filas:
        print("%-34s %-10s %9.4f %-6s %10s %-10s %8s" % (
            carpeta[:34], r["caso_id"], float(r["vida_dias"]), r["choco"], r["nfev"] or "-",
            r.get("nfev_origen") or "-", r["t_pared_s"]))


if __name__ == "__main__":
    main()
