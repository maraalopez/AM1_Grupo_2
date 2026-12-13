# Barrido de grado: GBS vs PrinceDormand78 (GMAT) - Luna i40 e i27, 10 dias (13-dic-2026)

Gravedad lunar LP165P a grado y orden 10, 20 y 30 (+ Tierra y Sol como masas puntuales). Mismas condiciones
iniciales que minigrid. El grado 50 NO se ha repetido: se reutiliza de grado50_variantes (GBS) y grado50_vs_PD78 (PD78).

Para cada orbita y grado:
- Referencia: GBS Bulirsch rtol=atol=1e-13. Limite de medida = diferencia con PD78 1e-13 (referencias_limite_medida.csv).
- GBS armonica y GBS Bulirsch a 1e-8, 1e-10, 1e-12 con propagate_custom (n_fev exacto, pasos aceptados, tiempo total y dentro de GMAT).
- PD78 a 1e-6, 1e-8, 1e-10, 1e-12 (y 1e-13) con run_mission. n_fev = pasos aceptados x 13 (pasos = tamano de pasos_*.txt / 25 - 1;
  cota inferior, no cuenta rechazos). Tiempo = finished_at - started_at del run.
  "us por evaluacion dentro de GMAT" de PD78 = pendiente del ajuste lineal tiempo = a + b*n_fev de sus 5 ejecuciones.
- Error = |r - r_ref| a 10 dias, con la referencia de su mismo grado.

Archivos:
- tabla_barrido_grado.csv              tabla completa (orbita, grado, integrador, tolerancia, pasos, n_fev, tiempos, us/eval, error)
- referencias_limite_medida.csv        referencia GBS Bulirsch 1e-13 vs PD78 1e-13 por orbita y grado
- cruces_1cm.csv                       n_fev y tiempo para 1 cm (interpolacion log-log) y cocientes GBS/PD78
- comparacion_grado10_con_E5.csv       i40 grado 10 frente a E5
- trabajo_precision_barrido_grado.png  error vs n_fev, 2 filas (i40, i27) x 4 columnas (grado 10, 20, 30, 50)
- cociente_1cm_vs_grado.png            cociente n_fev GBS/PD78 a 1 cm frente al grado
- us_por_evaluacion_vs_grado.png       us por evaluacion dentro de GMAT frente al grado
- datos_brutos_*.jsonl, analiza.py, scripts/ (30 scripts PD78)
Nota: los datos de grado 50 se midieron en otra sesion (13-dic, 14:45-14:55); los tiempos son comparables pero no del mismo lote.
