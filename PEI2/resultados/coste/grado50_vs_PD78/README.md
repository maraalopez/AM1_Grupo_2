# GBS vs PrinceDormand78 (GMAT) - grado 50 + Tierra + Sol, 10 dias (13-dic-2026)

Orbitas: Luna i40, i27, i76 (minigrid). Referencia: GBS Bulirsch rtol=atol=1e-13 (misma que grado50_variantes).
- GBS armonica y GBS Bulirsch: datos de grado50_variantes (propagate_custom), no repetidos.
- PD78: scripts en scripts/ (Accuracy 1e-6, 1e-8, 1e-10, 1e-12, 1e-13), ejecutados con run_mission.
  n_fev = pasos aceptados x 13 (pasos = tamano de pasos_*.txt / 25 - 1). Es una cota inferior (no cuenta rechazos).
  Tiempo = finished_at - started_at del run (incluye arranque/carga de GMAT; ajuste lineal t = 0.60 s + 26 us * n_fev).

Archivos:
- tabla_GBS_vs_PD78_grado50.csv   tabla completa (orbita, integrador, tolerancia, n_fev, tiempo, us/evaluacion, error)
- cruces_1cm_1mm.csv              n_fev y segundos para 1 cm y 1 mm (interpolacion log-log; '*' = extrapolado) y cocientes GBS/PD78
- comparacion_con_E3_E7.csv       PD78 i40 vs E3 y PD78 i27 vs E7
- trabajo_precision_nfev.png      error vs n_fev (un panel por orbita)
- error_vs_tiempo.png             error vs tiempo de calculo
- datos_brutos_PD78.jsonl / datos_brutos_GBS.jsonl, analiza.py, scripts/
