# Tolerancia de produccion: vida util hasta el choque - Luna i11 e i40 (13-dic-2026)

Grado 50 (LP165P) + Tierra + Sol, condiciones iniciales del minigrid, propagacion hasta el choque o 120 dias.
Choque = radio 1738.2 km (altitud 0), igual que el minigrid.

- GBS armonica y GBS Bulirsch a 1e-8 ... 1e-12 (rtol = atol): propagate_custom con stop_radius_km = 1738.2
  (parada de eventos.py con parada y dparada: detecta tambien los roces dentro de un paso). n_fev exacto.
- PD78 a 1e-7 ... 1e-12: scripts/ (run_mission). n_fev = pasos aceptados x 13 (cota inferior; sin rechazos).
  Tiempo = run completo de GMAT. Referencia de vida util: PD78 1e-12.

Condicion de parada en GMAT (IMPORTANTE):
  Solo con "Sat.Luna.Altitude = 0" (como el minigrid) PD78 1e-12 da 12.1867 d en i11: se salta un roce en el
  que el periapsis baja de la superficie solo unos segundos (un paso de PD78 lo cruza entero) y choca en la
  pasada siguiente, ~116 min despues (ver datos_PD78_1e12_i11_sin_deteccion_de_roces.jsonl).
  Para que sea equivalente a eventos.py, los scripts se paran tambien en cada periapsis
  (Propagate ... {Sat.Luna.Periapsis, Sat.Luna.Altitude = 0, Sat.ElapsedDays = 120} dentro de un While) y, si en el
  periapsis la altitud ya es < -1 mm, vuelven hacia atras (BackProp) hasta altitud = 0.
  Coste extra de las paradas en periapsis: ~0.3 % de pasos.
  Nota: los PD78 de i11 se ejecutaron con el umbral "< 0" en vez de "< -1 mm"; en i11 no cambia nada (ningun
  caso quedo entre -1 mm y 0 tras una parada en altitud = 0). En i40 el umbral "< 0" provocaba una
  propagacion hacia atras sin fin y se corrigio antes de medir.

Archivos:
- tabla_tolerancia_produccion.csv   orbita, integrador, tolerancia, vida util (d), diferencia con PD78 1e-12 (d y min),
                                    pasos, n_fev, tiempos y us/eval
- tolerancia_mas_laxa.csv           tolerancia mas laxa con |dif| < 0.1 d (y tambien < 1 min), n_fev, tiempo y cocientes GBS/PD78
- vida_util_vs_nfev.png             |dif de vida util| (min) frente a n_fev, paneles i11 e i40, linea en 0.1 d
- datos_brutos_*.jsonl, analiza.py, scripts/ (12 scripts PD78)
