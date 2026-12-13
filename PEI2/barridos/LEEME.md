# barridos/ — scripts del barrido lunar (PEI 2)

Cuatro programas pequeños sobre el MCP unificado y los integradores de `integradores/`.
No hace falta instalar nada: usan el Python del venv de GMAT-mcp (ya trae `mcp`).

| Fichero | Para qué |
| --- | --- |
| `lunar_mcp.py` | Piezas comunes: generador de scripts de GMAT (solo ASCII) y cliente del MCP |
| `preparar_orbitas.py` | Define cada órbita respecto al **ecuador lunar** (`LunaEcuador`), la convierte con GMAT a `LunaMJ2000Eq` y escribe `misiones/<nombre>/Luna_i<inc>.script` + `orbitas.json` |
| `barrido.py` | Lanza `propagate_custom` (con parada por choque) para todas las órbitas, en 1..N sesiones a la vez. Con `--escalado 1 2 4` mide el speedup |
| `coste_gmat.py` | Lo mismo con un integrador **de GMAT** (PD78, RK89, PD853, ABM): tiempo y evaluaciones estimadas (pasos × etapas) |
| `comparar.py` | Tabla con todos los `resumen.csv` de un barrido |

## Uso (desde la carpeta `PEI2/`)

```powershell
$py = "C:\src\GMAT-mcp\.venv\Scripts\python"      # o GMAT-mcp\.venv\Scripts\python si usas el venv de la guia
$env:GMAT_MCP_CONFIG = "GMAT-mcp\profiles.local.toml"

# 1) mini-malla de la guia (seccion 9): 5 inclinaciones, RAAN y AOP fijos
& $py barridos\preparar_orbitas.py minigrid --inc 11 27 40 50 76 --alt 100 --ecc 0.001 --raan 0 --aop 0 --dias 120

# 2) nuestro GBS (se mide el tiempo con ephemeris_step_s = 0, por defecto)
& $py barridos\barrido.py minigrid --integrador gbs --rtol 1e-10 --atol 1e-10 --sesiones 2

# 3) los integradores de GMAT sobre las mismas orbitas, hasta el mismo instante que el GBS
#    (lee las vidas utiles de resultados\minigrid\DANI\gbs_medianarep1\resumen.csv; --rep N repite)
& $py barridos\coste_gmat.py minigrid --integrador PrinceDormand78 --tol 1e-10 --rep 1

# 4) speedup con 1, 2 y 4 sesiones, y tabla final
& $py barridos\barrido.py minigrid --escalado 1 2 4
& $py barridos\comparar.py minigrid
```

`profiles.local.toml` de `GMAT-mcp/` debe tener `integrators_dir = '../integradores'`
(copia el de `C:\src\GMAT-mcp` y cambia esa línea) y `max_sessions` ≥ el nº de sesiones.

## Qué se guarda

`resultados/<nombre>/<etiqueta>/<caso>.json` con el caso, la configuración y el resultado completo del MCP
(`timing.nfev`, `stop.lifetime_days`, `stats`...), `resumen.csv` y, con `--historia <s>`, `<caso>_history.csv`.
Desde el 7-dic, `barrido.py` guarda tambien `sesion`, `t_inicio_s` y `t_fin_s` de cada orbita (para el
diagrama de Gantt) y `coste_gmat.py` guarda el estado final (`mcp.final_state`, para el diagrama de
trabajo-precision).
La columna `nfev_origen` dice de dónde sale `nfev`: `contado_mcp` (lo cuenta el MCP, igual para todas las
versiones del GBS) o `estimado` (GMAT no lo da: pasos × etapas del método, **cota inferior**).

## Graficas (todas salen del MCP: herramienta `plot_barrido`)

`carpeta` es relativa a `resultados/` (o absoluta). Se guardan en `<carpeta>/plots/` (PNG y SVG).

| kind | Que dibuja | Necesita |
| --- | --- | --- |
| `vida` | Vida util frente a la inclinacion; con varias altitudes, el mapa en colores | `<caso>.json` |
| `periapsis` | Altitud del periapsis frente al tiempo | `--historia 600`, o informes de GMAT con `hp` |
| `coste` | Evaluaciones de f frente a dias simulados, y tiempo por evaluacion | `resumen.csv` |
| `tiempos` | Tiempo de cada orbita (mediana y rango), GMAT frente a nuestro integrador | `resumen.csv` |
| `speedup` | Speedup medido, ideal, limite del reparto y ralentizacion por caso | `--escalado 1 2 4` |
| `gantt` | Que orbita hizo cada sesion y cuando | `barrido.py` del 7-dic |
| `trabajo_precision` | Error frente a `referencia` contra evaluaciones, una curva por integrador | mismo `--dias` sin choques; referencia a 1e-13 |
| `grado` | Tiempo por evaluacion segun el grado de la gravedad | barridos con distinto `--grado` |

Para una orbita sola: `plot_gbs` (`elements`, `keplerian`, `ground_track`, `orbit_3d`, `vs_gmat` con un informe de GMAT).

## Reglas de medida (las mismas de siempre)

1. Mismo ordenador, enchufado y en alto rendimiento, sin programas pesados abiertos.
2. Repetir 3–5 veces y quedarse con la **mediana** (el ruido es de decenas de %).
3. Tiempos con `ephemeris_step_s = 0` (por defecto en `barrido.py`). En GMAT, tiempo = `finished_at − started_at` de
   `run_mission`; los pasos se cuentan en una **segunda corrida** (escribir el `.e` falsearía el tiempo).
4. Métrica principal: **evaluaciones de f**, que no depende del lenguaje.
5. Error siempre frente a una solución de referencia en un instante anterior al choque; nunca comparar tolerancias.
6. Anotar la ficha del ordenador (procesador, núcleos físicos/lógicos, RAM) junto a los resultados.

## Lo que ya sabemos (órbita PFS-2, 11°, LP165P 50×50, época 24-abr-1972)

La vida útil depende de la **orientación** (RAAN, AOP, época), no solo de la inclinación. Con GMAT PD78 (acc 1e-12):

| RAAN | AOP | Vida útil |
| --- | --- | --- |
| 0° | 0° | 12,1 d (script de la guía) |
| 180° | 180° | 44,8 d |

Por eso el barrido **fija** RAAN y AOP y lo dice en el informe.

## Ficha del ordenador (rellenar y copiar junto a los resultados)

| Dato | Valor |
| --- | --- |
| Procesador | _pendiente_ |
| Nucleos fisicos / logicos | _pendiente_ / 8 (lo ve el worker) |
| RAM | _pendiente_ |
| Sistema | Windows 11 (build 10.0.26300) |
| Python del worker | 3.12.5 |
| GMAT | R2026a |
