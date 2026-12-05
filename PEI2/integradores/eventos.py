"""
eventos.py - Parada por choque para nuestros integradores (lo aportó Mara)
=========================================================================

Lo usan todas las versiones del GBS cuando se les pasa parada=g(t, y):
la integración se detiene en el primer instante en que g pasa de > 0 a <= 0
(en la Luna, g = |r| - R_Luna: el choque).

  buscar_parada() mira si g llega a <= 0 dentro de un paso ya aceptado [t, t1].
  localizar()     encuentra ese instante por bisección, con precisión tol_t.

No es un integrador (no define integrate), así que list_integrators no lo muestra.
"""
from numpy import array, linspace


def localizar(integrate, f, condicion, t, y, H, rtol, atol, tol_t, opciones):
    """
    Dentro del paso [t, t + H], busca el primer instante en que condicion(t, y)
    pasa de False a True, sabiendo que es False en t y True en t + H.

    Bisección: se integra desde (t, y) hasta el punto medio y se mira la
    condición allí. Cada prueba cuesta una integración corta (casi siempre un
    solo paso GBS), y sus evaluaciones de f se suman a las de la principal.
    Devuelve (t_encontrado, y_encontrado), a menos de tol_t del instante real.
    """
    a, b = 0.0, H
    y_b = None
    while b - a > tol_t:
        m = 0.5 * (a + b)
        _, Ym, _ = integrate(f, t, y, t + m, rtol, atol, H0=m, **opciones)
        if condicion(t + m, Ym[-1]):
            b, y_b = m, Ym[-1]
        else:
            a = m
    if y_b is None:                          # el paso ya era más corto que tol_t
        _, Yb, _ = integrate(f, t, y, t + b, rtol, atol, H0=b, **opciones)
        y_b = Yb[-1]
    return t + b, array(y_b, dtype=float)


def buscar_parada(integrate, f, parada, dparada, t, y, t1, y1, rtol, atol, tol_t, opciones):
    """
    Comprueba si parada(t, y) llega a ser <= 0 en algún momento del paso [t, t1].

    Caso 1: parada(t1, y1) <= 0. Ha cruzado: se localiza el cruce.
    Caso 2: parada sigue > 0 al final, pero puede haber bajado de 0 y vuelto a
    subir dentro del paso. Es lo que pasa en una órbita que roza la superficie:
    el periapsis cae bajo el suelo solo unos segundos y un paso grande lo salta.
    Si se da dparada (la derivada de parada), un cambio de signo de - a + indica
    un mínimo dentro del paso: se localiza ese mínimo y, si allí parada <= 0,
    se localiza el cruce entre t y el mínimo.

    Devuelve (t_cruce, y_cruce) o None si no hay parada en este paso.
    """
    limite = None
    if parada(t1, y1) <= 0.0:
        limite = t1 - t
    elif dparada is not None and dparada(t, y) < 0.0 < dparada(t1, y1):
        # Hay un mínimo dentro del paso. Localizarlo cuesta evaluaciones de f, así
        # que antes se estima su valor con un polinomio cúbico de Hermite (usa g y
        # dg/dt en los dos extremos, que ya conocemos) y solo se localiza si el
        # mínimo estimado se acerca a 0. En una órbita estable no se gasta nada.
        H = t1 - t
        g0, g1 = parada(t, y), parada(t1, y1)
        d0, d1 = H * dparada(t, y), H * dparada(t1, y1)
        s = linspace(0.0, 1.0, 101)
        hermite = ((2 * s**3 - 3 * s**2 + 1) * g0 + (s**3 - 2 * s**2 + s) * d0
                   + (-2 * s**3 + 3 * s**2) * g1 + (s**3 - s**2) * d1)
        if hermite.min() <= 0.25 * min(g0, g1):
            t_min, y_min = localizar(integrate, f, lambda tt, yy: dparada(tt, yy) >= 0.0,
                                     t, y, H, rtol, atol, tol_t, opciones)
            if parada(t_min, y_min) <= 0.0:
                limite = t_min - t
    if limite is None:
        return None
    return localizar(integrate, f, lambda tt, yy: parada(tt, yy) <= 0.0,
                     t, y, limite, rtol, atol, tol_t, opciones)
