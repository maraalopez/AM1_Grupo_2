# Minigrid lunar con el GBS del repo (`integradores/gbs.py`, v4)

Barridos reales con `barridos/barrido.py`, lanzados desde PowerShell el 5-dic-2026, **con el portatil enchufado**.
Estos resultados sustituyen a los del barrido hecho a mano desde el chat.

Orbitas: a = 1838.2 km (altitud 100 km), e = 0.001, RAAN = 0, AOP = 0, TA = 0, inclinacion respecto al ecuador
lunar, epoca 24-abr-1972 22:00 UTC. Fisica: LP165P 50x50 + Tierra y Sol, sin SRP. Horizonte 120 dias,
parada al llegar a 1738.2 km del centro de la Luna. GBS con rtol = atol = 1e-10, sin efemerides.

## Resultados (1 sesion, 4 repeticiones: carpetas `gbs_tol1e-10_1sesion_rep1` a `rep4`)

| Inclinacion | Vida util | Evaluaciones de f | Tiempo (mediana) | Tiempo (min-max) |
| --- | --- | --- | --- | --- |
| 11 deg | 12,106 d (choca) | 261.044 | 19 s | 16-24 s |
| 27 deg | no choca en 120 d | 2.549.823 | 144 s | 129-178 s |
| 40 deg | 34,646 d (choca) | 739.293 | 44 s | 39-49 s |
| 50 deg | no choca en 120 d | 2.530.887 | 147 s | 126-165 s |
| 76 deg | no choca en 120 d | 2.574.648 | 159 s | 131-188 s |

Las vidas utiles y las evaluaciones de f son **identicas en las 4 repeticiones** (el calculo es determinista).
Solo cambia el tiempo. Suma de los 5 casos en cada repeticion: 509, 569, 553, 442 s (mediana 531 s).

Altitud final de los casos que no chocan (al dia 120, no la minima): 27 deg 60,7 km; 50 deg 103,6 km; 76 deg 60,7 km.

## Speedup (carpeta `gbs_tol1e-10_escalado_1-2-4_sesiones`, 5 casos)

| Sesiones | Tiempo total | Speedup | Eficiencia |
| --- | --- | --- | --- |
| 1 | 451 s | 1,00 | 1,00 |
| 2 | 308 s | 1,47 | 0,73 |
| 4 | 219 s | 2,06 | 0,52 |

Limites: con solo 5 casos y tres de ellos mucho mas largos que los otros dos, el reparto es desigual (con 4 sesiones
el tiempo total ya esta cerca del caso mas largo, ~204 s). Ademas cada caso va mas lento cuantas mas sesiones hay
(27 deg: 131 s con 1 sesion, 165 s con 2, 204 s con 4): las sesiones compiten por CPU y memoria. La guia pide una
carga de ~40 orbitas; esto solo comprueba que el procedimiento funciona.

## Comprobaciones con GMAT (PrinceDormand78, Accuracy 1e-12, mismo script, paso de informe 600 s)

- 11 deg: GMAT 12,10596 d (informe del repo) frente a GBS 12,10596 d.
- 40 deg: primer contacto en GMAT: dia 34,646239; GBS 34,646241 (0,2 s de diferencia).
- 27, 50 y 76 deg: no verificados con GMAT.

## Ruido de los tiempos

Aun enchufado, el tiempo de un mismo caso varia hasta un 40 % entre repeticiones (p. ej. 76 deg: 131 a 188 s) con
exactamente las mismas evaluaciones. Por eso se da la mediana y el rango, y la metrica principal son las evaluaciones.

## Pendiente

- `pd78_tol1e-10_DESCARTADO_rep1..rep3`: **no usar**. `coste_gmat.py` no ha contado los pasos (nfev = 0, el
  fichero .e sale vacio) y su vida util del caso de 11 deg (12,187 d) no coincide con la de GMAT (12,106 d).
- Ficha del ordenador (procesador, nucleos fisicos, RAM).
