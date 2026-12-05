# Prueba lunar: órbita tipo PFS-2 — nuestro GBS (MCP) frente a GMAT

> **Qué valida esta prueba:** el integrador (GBS frente a PrinceDormand78 con la misma física).
> **Qué no:** la vida real del PFS-2. El satélite real duró 35 días y la prueba de Mara 32,8;
> esta órbita choca a los 12,1 días por sus condiciones iniciales (nodo, AOP, época). Para el
> barrido hay que partir del script de Mara.

## Caso

| | |
|---|---|
| Órbita inicial (ecuador lunar de la fecha) | a = 1838,2 km (100 km de altitud), e = 0,001, i = 11°, RAAN = AOP = TA = 0 |
| Época | 24 Apr 1972 22:00:00 UTC (como el PFS-2 del Apolo 16) |
| Estado inicial en LunaMJ2000Eq (convertido con GMAT) | r = (1832,786784; 114,530636; 0) km · v = (−0,0848228; 1,3573844; 0,9071057) km/s. En estos ejes i = 33,70° |
| Física | Gravedad lunar LP165P 50×50 + Tierra y Sol como masas puntuales |
| Parada | Choque: \|r\| = 1738,2 km (GBS) · `Sat.Luna.Altitude = 0` (GMAT) · horizonte 60 días |
| GBS (MCP) | `propagate_custom`, `gbs.py` (v4), rtol = atol = 1e-11 |
| GMAT | Script `Luna_PFS2_i11.script`, PrinceDormand78, Accuracy 1e-12, informe cada 600 s |

## Resultado físico

La gravedad lunar hace crecer la excentricidad sin parar y el periapsis baja hasta tocar el suelo:

| Día | e | Altitud del periapsis [km] | i sobre el ecuador lunar [°] |
|---|---|---|---|
| 0 | 0,00101 | 98,2 | 11,00 |
| 2 | 0,00707 | 87,0 | 11,28 |
| 4 | 0,01539 | 71,4 | 11,77 |
| 6 | 0,02544 | 52,8 | 12,18 |
| 8 | 0,03949 | 27,6 | 12,06 |
| 10 | 0,04808 | 11,6 | 11,77 |
| 12 | 0,05366 | 1,0 | 11,90 |

**Choque a los 12,106 días (7 May 1972 00:32 UTC)** con e = 0,0547, justo el valor teórico
de choque 100 / 1838 ≈ 0,054. La nave llega rozando: velocidad radial ≈ 0,13 m/s.

Nota: el PFS-2 real duró 35 días y Mara obtuvo 32,8 días (guía de órbitas bajas) con otras condiciones iniciales (nodo,
argumento del periapsis, época exacta). La vida útil depende mucho de RAAN y AOP, no solo de
la inclinación; para el barrido habrá que fijarlos (o barrerlos también).

## Comparación GBS (MCP) frente a GMAT

| Instante | \|Δr\| | \|Δv\| |
|---|---|---|
| 1 día | 7 mm | 0,006 mm/s |
| 5 días | 20 mm | 0,018 mm/s |
| 10 días | 14 mm | 0,012 mm/s |
| Choque | 3,0 s de diferencia (12,105957 d GBS frente a 12,105992 d GMAT) | |

Los dos integradores dan la misma órbita a unos centímetros tras 10 días. Los 3 s en el
instante del choque no son un error de la órbita: la nave llega casi tangente al suelo
(0,13 m/s de velocidad radial), así que 3 s equivalen a unos 0,4 m de altura. Además el GBS
localiza el choque con `tol_parada` = 1 s.

## Coste del GBS (MCP)

| Tramo | Evaluaciones de f | Pasos (rechazados) | Tiempo | Dentro de GMAT |
|---|---|---|---|---|
| Hasta el choque (12,1 días) | 317 321 | 4773 (61) | 13,1 s | 75 % |
| 1 día | 24 769 | 414 (3) | 1,0 s | 75 % |

GMAT con PrinceDormand78 (C++, con informe cada 600 s): unos 11 s para el mismo caso.

## Archivos

- `Luna_PFS2_i11.script`: el script para abrir en GMAT (dibuja la órbita, la traza y las gráficas de e y del periapsis).
- `Luna_PFS2_i11_PD78.txt`: el informe de GMAT (cada 600 s).
- `Comparacion_GBS_vs_GMAT.png`: e y altitud del periapsis de GMAT con los puntos del GBS.
- `GBS_MCP_elementos.png`, `GBS_MCP_traza_1dia.png`: gráficas de `plot_gbs`.
