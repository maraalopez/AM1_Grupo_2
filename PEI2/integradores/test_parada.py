"""
test_parada.py - Comprueba la condición de parada (choque) de gbs.py
====================================================================

No necesita GMAT ni el MCP: usa gravedad de dos cuerpos (solo la Luna como
masa puntual), que tiene solución exacta (Kepler). Así se puede comprobar el
instante del choque contra un valor calculado a mano.

Uso (en la carpeta de los integradores):
    py test_parada.py                    -> prueba gbs.py
    py test_parada.py gbs_v3_orden       -> prueba otra versión

Cada prueba imprime OK o FALLO. Si todo está bien, la última línea es
"TODAS LAS PRUEBAS CORRECTAS".
"""
import importlib
import math
import sys

gbs = importlib.import_module(sys.argv[1] if len(sys.argv) > 1 else "gbs")
print("Integrador:", gbs.__name__, "-", getattr(gbs, "VERSION", ""))

MU = 4902.8005821478     # km^3/s^2, el valor que usa GMAT para la Luna
R = 1738.2               # km, radio de la Luna en GMAT


def f(t, y):
    """Dos cuerpos: aceleración -mu r / |r|^3."""
    r = math.sqrt(y[0]**2 + y[1]**2 + y[2]**2)
    a = -MU / r**3
    return [y[3], y[4], y[5], a * y[0], a * y[1], a * y[2]]


def altura(t, y):
    """g(t, y): distancia al centro menos el radio. Choque cuando g <= 0."""
    return math.sqrt(y[0]**2 + y[1]**2 + y[2]**2) - R


def velocidad_radial(t, y):
    """dg/dt = r·v / |r|."""
    r = math.sqrt(y[0]**2 + y[1]**2 + y[2]**2)
    return (y[0] * y[3] + y[1] * y[4] + y[2] * y[5]) / r


def orbita_desde_apoapsis(r_periapsis, r_apoapsis):
    """Estado inicial en el apoapsis y datos de la órbita."""
    a = (r_periapsis + r_apoapsis) / 2
    e = (r_apoapsis - r_periapsis) / (r_apoapsis + r_periapsis)
    v_apo = math.sqrt(MU / a * (1 - e) / (1 + e))
    return [r_apoapsis, 0, 0, 0, v_apo, 0], a, e


def tiempo_choque_kepler(a, e):
    """Tiempo desde el apoapsis hasta |r| = R, con la ecuación de Kepler."""
    E = math.acos((1 - R / a) / e)          # anomalía excéntrica en r = R
    n = math.sqrt(MU / a**3)                # movimiento medio
    periodo = 2 * math.pi / n
    return periodo / 2 - (E - e * math.sin(E)) / n


fallos = 0


def comprobar(nombre, condicion, detalle):
    global fallos
    print(f"{'OK   ' if condicion else 'FALLO'}  {nombre}: {detalle}")
    if not condicion:
        fallos += 1


# 1. Sin parada, el resultado no cambia: misma llamada de siempre
y0, a, e = orbita_desde_apoapsis(R + 100, R + 100.5)
T1, Y1, s1 = gbs.integrate(f, 0, y0, 86400, 1e-10, 1e-10)
T2, Y2, s2 = gbs.integrate(f, 0, y0, 86400, 1e-10, 1e-10, parada=altura, dparada=velocidad_radial)
comprobar("órbita sin choque", not s2["parada"] and T2[-1] == 86400,
          f"llega al final (t = {T2[-1]:.0f} s), parada = {s2['parada']}")
comprobar("sin coste extra en órbita estable", s1["nfev"] == s2["nfev"],
          f"evaluaciones sin/con parada: {s1['nfev']} / {s2['nfev']}")

# 2. Choques claros y roces cada vez más leves, frente a Kepler
for profundidad in (50.0, 10.0, 1.0, 0.1, 0.01):
    y0, a, e = orbita_desde_apoapsis(R - profundidad, R + 200)
    T, Y, s = gbs.integrate(f, 0, y0, 3 * 86400, 1e-10, 1e-10,
                            parada=altura, dparada=velocidad_radial)
    t_exacto = tiempo_choque_kepler(a, e)
    r_final = math.sqrt(sum(v * v for v in Y[-1][:3]))
    error = s["t_parada"] - t_exacto if s["parada"] else float("inf")
    comprobar(f"periapsis {profundidad:g} km bajo el suelo",
              s["parada"] and abs(error) < 1.0,
              f"t_gbs = {s['t_parada']:.2f} s, t_kepler = {t_exacto:.2f} s, "
              f"diferencia = {error:+.3f} s, |r| final = {r_final:.4f} km")

# 3. Sin dparada (solo se miran los extremos de cada paso), un roce leve se escapa
y0, a, e = orbita_desde_apoapsis(R - 0.1, R + 200)
T, Y, s = gbs.integrate(f, 0, y0, 3 * 86400, 1e-10, 1e-10, parada=altura)
t_exacto = tiempo_choque_kepler(a, e)
comprobar("sin dparada el roce se detecta tarde o nunca (es lo esperado)",
          (not s["parada"]) or s["t_parada"] - t_exacto > 60,
          f"parada = {s['parada']}, t = {s['t_parada']}, Kepler = {t_exacto:.1f} s")

# 4. Periapsis justo por encima del suelo: no debe chocar
y0, a, e = orbita_desde_apoapsis(R + 0.5, R + 200)
T, Y, s = gbs.integrate(f, 0, y0, 3 * 86400, 1e-10, 1e-10,
                        parada=altura, dparada=velocidad_radial)
comprobar("periapsis 0.5 km sobre el suelo", not s["parada"],
          f"parada = {s['parada']}, llega a t = {T[-1]:.0f} s")

print()
print("TODAS LAS PRUEBAS CORRECTAS" if fallos == 0 else f"{fallos} PRUEBA(S) FALLIDA(S)")
