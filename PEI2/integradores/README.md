# Integradores

Todos cumplen el mismo contrato (lo usa `propagate_custom` del MCP):

    T, Y, stats = integrate(f, t0, y0, tf, rtol, atol, ...)

| Fichero | Qué es |
| --- | --- |
| `gbs.py` | Versión recomendada (= `gbs_v4_secuencias.py`) |
| `gbs_v0_base.py` | Base (apuntes de Noa) sin M1 |
| `gbs_v1_m1.py` | + M1: f(t, u) una vez por paso |
| `gbs_v2_incrementos.py` | + R: leap-frog con incrementos Z = U − u (menos redondeo) |
| `gbs_v3_orden.py` | + M2: control de orden por coste (Hairer–Wanner) |
| `gbs_v4_secuencias.py` | + M3: `secuencia` = `armonica` / `romberg` / `bulirsch` |
| `gbs_mara_base.py` | GBS base de Mara (Aitken–Neville), para comparar |
| `eventos.py` | Parada por choque (`parada`, `dparada`), común a todas las versiones |
| `test_parada.py` | Test frente a Kepler: `py test_parada.py [modulo]` |
| `antiguos/` | Versiones anteriores (no las ve el MCP) |

La explicación del algoritmo y de cada mejora está en `docs/Guia_uso_MCP_y_GBS.pdf`, sección 6.
