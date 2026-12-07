# Aportaciones de Noa a la minimalla lunar (7-dic-2026)

Todo lo de esta carpeta sale del MCP (propagaciones con `load_script` + `run_mission`, graficas con
`plot_barrido` y `plot_gbs`). Los datos del GBS son los de Dani (`../DANI/`), que no se tocan.

| Carpeta / fichero | Que es |
| --- | --- |
| `verificacion_gmat_pd78/` | 27, 50 y 76 deg propagadas con GMAT PrinceDormand78 (Accuracy 1e-12) hasta 120 dias: informes (`Luna_i*_PD78_1e-12.txt`, uno cada 600 s) y los scripts usados (`v_i*.script`) |
| `prueba_pasos_coste_gmat/` | Prueba de `coste_gmat.py`: el script que genera `lunar_mcp.script_caso` (11 deg, PD78 1e-10, con fichero de pasos) y su informe. GMAT escribe bien el `.e`: 15 208 pasos |
| `graficas_mcp/` | Graficas hechas con `plot_barrido` (datos de Dani y de esta carpeta), PNG y SVG |
| `Novedades_minimalla_y_analisis.pdf` | Resumen de lo nuevo y del analisis |

## Verificacion con GMAT (GBS de Dani, rtol = atol = 1e-10, frente a PD78 1e-12)

| Inclinacion | dr GBS-GMAT a 120 d | dv | Periapsis minimo (GMAT) | e maxima |
| --- | --- | --- | --- | --- |
| 27 deg | 38 m | 35 mm/s | 55,2 km (dia 119,6) | 0,024 |
| 50 deg | 0,3 m | 0,3 mm/s | 74,9 km (dia 6,9) | 0,013 |
| 76 deg | 22 m | 20 mm/s | 49,9 km (dia 15,4) | 0,027 |

Las tres "no chocan en 120 d" tambien con GMAT. Ojo: 27 y 76 deg bajan hasta ~50 km de periapsis.

Los ficheros de pasos `.e` no se suben (`.gitignore`): uno pesa 50 MB.
