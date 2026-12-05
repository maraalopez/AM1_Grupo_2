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
| `misiones/` | Scripts de GMAT (solo ASCII) |
| `resultados/` | Resultados de cada prueba (informes de GMAT, gráficas y resumen) |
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
