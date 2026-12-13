# MCP de GMAT del grupo — versión unificada (Noa + Mara)

Base: repositorio `dcajacob/GMAT-mcp`, commit `e29ff14`. Todo el MCP está en
`gmat_mcp_unificado.patch` (comprobado: se aplica limpio sobre `e29ff14`). Sustituye a
`gmat_mcp_grupo_completo.patch`: lo contiene entero y le añade lo de Noa.

## De dónde sale cada cosa

| Pieza | Origen | Por qué |
| --- | --- | --- |
| `session_id` → `gmat_session` en todas las herramientas, tests actualizados | Mara (las dos lo teníamos) | El puente de Claude quitaba `session_id` |
| `integrators_dir` en `[server]` | Las dos | Carpeta de los integradores propios |
| Ruta relativa de `integrators_dir` resuelta respecto al TOML | Noa | Se puede poner una ruta relativa |
| `propagate_custom`: estado respecto al cuerpo central (Luna) | **Mara** | Imprescindible para la Luna |
| `propagate_custom`: parada por choque (`stop_radius_km`), `history.csv`, `result.json`, carpeta propia por llamada, `run_timeout` | **Mara** | Mapa de vida útil y web |
| `propagate_custom`: `options` (argumentos extra del integrador, p. ej. `secuencia`) | **Noa** | Elegir versión/opciones del GBS sin tocar código |
| `propagate_custom`: elección automática de cómo llamar a `GetDerivatives` (Rvector6 / lista) con comprobación | **Noa** | En el portátil de Noa funciona una forma y en el de Mara otra |
| `propagate_custom`: coste medido por el MCP (`timing.nfev`), independiente del integrador | Noa | Así el coste se cuenta igual para todas las versiones |
| Efemérides en UNA integración con `t_out` (si el integrador lo admite) | Noa | Más barato que reiniciar en cada tramo (lo de Mara queda de reserva) |
| Efemérides también en CSV (además del STK `.e`) | Noa | Las lee `plot_gbs` |
| `list_integrators` (con versión y argumentos opcionales de cada uno) | Noa, ampliada | Ver qué integradores hay y qué aceptan |
| `plot_gbs`: `orbit_3d`, `ground_track` (Tierra y Luna), `error_kepler` | Noa, ampliada a la Luna | Gráficas sin pasar por la IA |
| `plot_gbs`: `elements` (excentricidad y altitud del periapsis frente al tiempo, con el choque marcado) | Nuevo | Es la gráfica de la misión lunar |
| `plot_barrido`: `vida` (vida útil frente a inclinación, o mapa inclinación × altitud), `periapsis`, `coste`, `tiempos`, `speedup`, `gantt`, `trabajo_precision` (con `referencia`), `grado`. Lee lo que escriben `barridos/barrido.py` y `coste_gmat.py`; módulo `barrido_plots.py` | Nuevo (7-dic) | Todas las gráficas del barrido salen del MCP. No necesita sesión |
| `plot_gbs`: `keplerian` (SMA, ECC, INC, RAAN, AOP y altitud de periapsis/apoapsis; ángulos sobre el ecuador lunar como `LunaEcuador` de GMAT) y `vs_gmat` (diferencia con un informe de GMAT de la misma órbita, `gmat_report`) | Nuevo (7-dic) | Equivalen al XYPlot de GMAT y a la validación GBS frente a GMAT |
| Polo y rotación de la Luna con el modelo IAU completo (términos periódicos) en `gbs_plots.py` | Corregido (7-dic) | Sin ellos la inclinación salía hasta 0,9° distinta de la de GMAT y la traza lunar desplazada; ahora coincide a 0,02° |
| `plot_results` (resultados de `run_mission`): textura de la Luna en `ground_track` y eje de tiempo en días en misiones largas | Ampliado (7-dic) | Gráficas de GMAT de órbitas lunares sin la GUI |

## Parámetros de `propagate_custom`

| Parámetro | Por defecto | Qué hace |
| --- | --- | --- |
| `gmat_session` | — | Sesión con la misión cargada (`load_script`) |
| `duration_s` | — | Horizonte [s] |
| `spacecraft`, `force_model` | `Sat`, `FM` | Objetos del script |
| `integrator` | `gbs` | Módulo de `integrators_dir` (ver `list_integrators`) |
| `rtol`, `atol` | 1e-10 | Tolerancias |
| `ephemeris_step_s` | 60 | Efemérides STK `.e` + CSV cada ese paso (hasta el choque). **0 al medir tiempos** |
| `stop_radius_km` | — | Choque cuando \|r\| baja a ese radio. Luna: 1738.2 |
| `history_step_s` | 0 | `history.csv` con los pasos aceptados (como mucho uno por intervalo), sin coste extra |
| `options` | — | Argumentos extra de `integrate`, p. ej. `{"secuencia": "bulirsch", "n_max_seq": 10}` |

Resultado: `final_state`, `stats` (los del integrador), `timing` (evaluaciones contadas por el
MCP, tiempo total, dentro de GMAT y del integrador), `stop.lifetime_days`, `history`,
`ephemeris` y `output_dir`. Todo queda también en `output_dir/result.json`.

**Cambio de nombre para el cliente/app de Noa:** `output_step_s` ahora es `ephemeris_step_s`;
las estadísticas `n_feval / n_steps / n_rejected / mallas_media` ahora son
`nfev / n_aceptados / n_rechazados / k_medio`.

## Integradores (`integrators_dir`)

Base de Noa (leap-frog, suavizado de Gragg 1/4(U[2N-1] + 2U[2N] + U[2N+1]), extrapolación de
Lagrange en h²) con las mejoras de la guía de Mara, una versión por mejora para medirlas:

| Fichero | Qué es |
| --- | --- |
| `gbs.py` | **Versión recomendada** (= v4) |
| `gbs_v0_base.py` | Base sin M1 (referencia) |
| `gbs_v1_m1.py` | + M1: f(t, u) una vez por paso (es el gbs.py anterior de Noa) |
| `gbs_v2_incrementos.py` | + R: leap-frog con incrementos Z = U − u (menos redondeo) |
| `gbs_v3_orden.py` | + M2: control de orden por coste (Hairer–Wanner) |
| `gbs_v4_secuencias.py` | + M3: `secuencia` = `armonica` / `romberg` / `bulirsch` |
| `gbs_mara_base.py` | GBS base de Mara (Aitken–Neville), tal cual, para comparar |
| `eventos.py` | Parada por choque de Mara (`buscar_parada`, `localizar`), común a todas las versiones |
| `test_parada.py` | Test de Mara frente a Kepler: `py test_parada.py [modulo]` |

Todas cumplen el mismo contrato y aceptan `parada`, `dparada`, `tol_parada`, `t_out`, `H0`,
`h_max`, `n_max_seq` y `max_pasos`. `test_parada.py` pasa con todas.

## Cómo usarlo con la Luna

- El satélite del script, en un sistema `Origin = Luna`, `Axes = MJ2000Eq` (si no, error claro).
- El ForceModel con `CentralBody = Luna` y gravedad `LP165P.cof`.
- Inclinaciones del mapa respecto al ecuador lunar de la fecha: se definen ahí y se convierten
  a LunaMJ2000Eq (`preparar_orbitas.py` de Mara).
- Scripts solo con caracteres ASCII, también en los comentarios.
- Ejemplos: `../misiones/Luna_PFS2_i11.script` y `../misiones/Luna_prueba_GBS.script`.

## Tests

`uv run pytest --deselect tests/test_macos.py::test_nasa_app_aliases_and_selected_dyld_directories`
(el de macOS falla en Windows por los enlaces simbólicos; los `-m native` necesitan GMAT-Qt).
