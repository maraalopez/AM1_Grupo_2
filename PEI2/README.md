# PEI 2 — Nuestro integrador GBS con la física de GMAT (vía MCP)

Ampliación de Matemáticas I · Grupo 2

Integrador Gragg-Bulirsch-Stoer (GBS) propio en Python que usa a GMAT como «calculadora de la
física» a través de un servidor MCP. Misión final: barrido de órbitas lunares bajas según la
inclinación, para ver en cuáles la gravedad lunar hace que la órbita se degrade y la nave choque
(como el subsatélite PFS-2 del Apolo 16).

**Guía completa (uso, funcionamiento, GBS y organización): [`docs/Guia_uso_MCP_y_GBS.pdf`](docs/Guia_uso_MCP_y_GBS.pdf)**

## Carpetas

| Carpeta | Qué hay |
| --- | --- |
| `GMAT-mcp/` | El servidor MCP unificado (Noa + Mara) sobre `dcajacob/GMAT-mcp` (commit `e29ff14`). Ver `LEEME_unificado.md` |
| `integradores/` | Nuestro GBS: `gbs.py` (recomendado) y una versión por mejora (v0–v4), el GBS base de Mara, la parada por choque (`eventos.py`) y su test |
| `barridos/` | Scripts del barrido lunar: preparar órbitas, lanzar el barrido en 1..N sesiones, coste de los integradores de GMAT y tabla final. Ver `barridos/LEEME.md` |
| `misiones/` | Scripts de GMAT (solo ASCII). `minigrid/` tiene las 5 órbitas de la mini-malla (11°, 27°, 40°, 50° y 76°) ya convertidas |
| `resultados/` | Resultados de cada prueba. En cada barrido hay una carpeta por persona (p. ej. `minigrid/DANI/`) |
| `docs/` | Guías en PDF |

## Puesta en marcha rápida (Windows)

```powershell
cd GMAT-mcp
py -3.14 -m venv .venv
.venv\Scripts\python -m pip install -e .
copy profiles.example.toml profiles.local.toml   # y poner las rutas de tu GMAT y tu Python
.venv\Scripts\gmat-mcp.exe --config profiles.local.toml doctor
```

Después, en `%APPDATA%\Claude\claude_desktop_config.json`, el servidor `gmat` debe apuntar a esta
carpeta (detalles en la guía, sección 3).

## Barrido de la mini-malla (resultados de Dani)

Cinco órbitas circulares a 100 km de altitud, inclinación respecto al ecuador lunar de 11°, 27°, 40°, 50° y 76°
(RAAN = 0, AOP = 0, época 24-abr-1972), con LP165P 50×50 más Tierra y Sol, 120 días como máximo y parada al chocar.
GBS con rtol = atol = 1e-10, sin escribir efemérides (para medir tiempos). Se lanza desde `PEI2/` así
(los detalles y las reglas de medida están en `barridos/LEEME.md`):

```powershell
$py = "C:\src\GMAT-mcp\.venv\Scripts\python"        # el Python del venv de GMAT-mcp
$env:GMAT_MCP_CONFIG = "GMAT-mcp\profiles.local.toml"
& $py barridos\barrido.py minigrid --integrador gbs --rtol 1e-10 --atol 1e-10 --sesiones 1
& $py barridos\barrido.py minigrid --escalado 1 2 4 --etiqueta gbs_paralelizacion
```

| Inclinación | Vida útil | Evaluaciones de f | Tiempo (mediana de 4) |
| --- | --- | --- | --- |
| 11° | 12,106 d (choca) | 261.044 | 19 s |
| 27° | no choca en 120 d | 2.549.823 | 144 s |
| 40° | 34,646 d (choca) | 739.293 | 44 s |
| 50° | no choca en 120 d | 2.530.887 | 147 s |
| 76° | no choca en 120 d | 2.574.648 | 159 s |

- **Evaluaciones de f:** idénticas en las 4 repeticiones; es la métrica principal. El tiempo varía hasta un 40 % entre
  repeticiones con el mismo trabajo (por eso se da la mediana).
- **Paralelización** (5 órbitas, 1/2/4 sesiones): 451 s, 308 s y 219 s, es decir, speedup 1,47 y 2,06. Con tan pocas
  órbitas, y tres mucho más largas que las otras, el reparto es desigual: sirve para comprobar el procedimiento, no
  para el informe final.
- **Comprobado con GMAT (PrinceDormand78):** 11° y 40° dan la misma vida útil que el GBS.
  27°, 50° y 76° no chocan en 120 días y no se han comparado con GMAT.
- **Pendiente:** coste del PD78 y de los demás integradores de GMAT (`barridos/coste_gmat.py` no consigue contar los
  pasos al lanzarlo desde el script), ficha del ordenador, y el barrido completo.

Detalle de resultados: `resultados/minigrid/DANI/gbs_medianarep1/LEEME.md`.
