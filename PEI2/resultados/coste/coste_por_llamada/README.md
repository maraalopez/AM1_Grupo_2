# Coste fijo por llamada - Luna i40, 1 dia (13-dic-2026)

Casos de fisica (mismas condiciones iniciales de i40):
  a) solo Luna puntual (FM.PointMasses = {Luna}; sin armonicos, sin Tierra ni Sol)  -> "grado 0" en la figura
  b) Luna LP165P 2x2, sin Tierra ni Sol
  c) Luna LP165P 2x2 + Tierra + Sol

- GBS armonica rtol = atol = 1e-10 con propagate_custom, 3 repeticiones por caso (se usa la mediana:
  en c la repeticion 2 salio el doble de lenta, perturbacion del portatil). n_fev exacto; tiempo total,
  dentro de GMAT (inside_gmat_s) y en Python (integrator_s).
- PD78 a 1e-8, 1e-10, 1e-12 con run_mission (scripts/). n_fev = pasos x 13. Tiempo del run completo.
  us por evaluacion = pendiente b del ajuste t = a + b*n_fev; a = coste fijo del run (arranque/inicializacion de GMAT).
  Ojo: los runs de 1 dia duran 0.07-0.22 s; con solo 3 puntos la pendiente tiene una incertidumbre de ~1 us.
- Cruce Python-C++ = (us GBS dentro de GMAT) - (us PD78 pendiente).
- Figura: grados 0 y 2 de hoy; grados 10-50 de barrido_grado (i40, 10 dias, con Tierra y Sol, otra sesion).

Archivos:
- tabla_coste_por_llamada.csv           todas las ejecuciones (GBS por repeticion, PD78 por tolerancia y ajuste)
- resumen_coste_por_llamada.csv         un renglon por caso: us/eval GBS (total, GMAT, Python), PD78 (b, a), cruce
- us_por_evaluacion_vs_grado_0_50.png   us por evaluacion dentro de GMAT frente al grado (0, 2, 10, 20, 30, 50)
- datos_brutos_*.jsonl, analiza.py, scripts/ (9 scripts PD78)
