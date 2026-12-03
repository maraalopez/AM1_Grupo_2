"""
prueba_derivadas_gmat.py  -  Paso 1 de la guía (sin MCP)
=========================================================
1) Carga GMAT por su API de Python (gmatpy).
2) Construye un ForceModel (Tierra masa puntual) y le pide f(t, y)
   con GetDerivatives / GetDerivativeArray.
3) Compara con la fórmula de dos cuerpos  a = -mu r / |r|^3.
4) Propaga 1 órbita con NUESTRO GBS usando la f de GMAT.

Ejecutar con el Python que tiene bindings de GMAT:
    py -3.14 prueba_derivadas_gmat.py
"""
import os
import sys
import time
import numpy as np

GMAT_ROOT = os.environ.get("GMAT_ROOT", r"C:\Users\usuario\gmat-win-R2026a")
BIN = os.path.join(GMAT_ROOT, "bin")
MU = 398600.4415                     # km^3/s^2, el valor de la Tierra en GMAT


# --------------------------------------------------------------------------
# 1) Cargar GMAT
# --------------------------------------------------------------------------
sys.path.insert(0, BIN)
os.chdir(BIN)                        # los ficheros de arranque usan rutas relativas
import gmatpy as gmat

startup = "api_startup_file.txt" if os.path.exists("api_startup_file.txt") \
          else "gmat_startup_file.txt"
gmat.Setup(startup)
print(f"GMAT cargado ({startup})")


# --------------------------------------------------------------------------
# 2) Satélite + ForceModel (solo Tierra puntual)
# --------------------------------------------------------------------------
sat = gmat.Construct("Spacecraft", "Sat")
sat.SetField("DateFormat", "UTCGregorian")
sat.SetField("Epoch", "01 Jan 2026 00:00:00.000")
sat.SetField("CoordinateSystem", "EarthMJ2000Eq")
sat.SetField("DisplayStateType", "Cartesian")
r0 = 7000.0
v0 = np.sqrt(MU / r0)
for campo, valor in zip(["X", "Y", "Z", "VX", "VY", "VZ"], [r0, 0, 0, 0, v0, 0]):
    sat.SetField(campo, valor)

fm = gmat.Construct("ForceModel", "FM")
fm.SetField("CentralBody", "Earth")
tierra = gmat.Construct("PointMassForce", "TierraPuntual")
tierra.SetField("BodyName", "Earth")
fm.AddForce(tierra)

# Orden de inicialización (el de los ejemplos de la carpeta api/ de GMAT)
psm = gmat.PropagationStateManager()
psm.SetObject(sat)
psm.BuildState()
fm.SetPropStateManager(psm)
fm.SetState(psm.GetState())
gmat.Initialize()
fm.BuildModelFromMap()
fm.UpdateInitialData()
print("ForceModel inicializado")


# --------------------------------------------------------------------------
# 3) f(t, y) de GMAT
# --------------------------------------------------------------------------
def f_gmat(t, y):
    """t: segundos desde la época del satélite; y: [x,y,z,vx,vy,vz] (km, km/s)."""
    fm.GetDerivatives(list(map(float, y)), float(t))
    return np.array(fm.GetDerivativeArray()[:6], dtype=float)


def f_python(t, y):
    r = y[:3]
    return np.concatenate([y[3:], -MU * r / np.linalg.norm(r)**3])


print("\nComparación de derivadas GMAT frente a dos cuerpos:")
puntos = [np.array([r0, 0, 0, 0, v0, 0]),
          np.array([0, 8000, 1000, -6.5, 0.3, 1.0]),
          np.array([-5000, 4000, -3000, 1.0, -5.0, 4.0])]
for y in puntos:
    dg, dp = f_gmat(0.0, y), f_python(0.0, y)
    rel = np.linalg.norm(dg[3:] - dp[3:]) / np.linalg.norm(dp[3:])
    print(f"  y = {y[:3]} km  ->  a_GMAT = {dg[3:]}  error relativo = {rel:.2e}")


# --------------------------------------------------------------------------
# 4) Propagar 1 órbita con NUESTRO GBS usando la física de GMAT
# --------------------------------------------------------------------------
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gbs import integrate

periodo = 2 * np.pi * np.sqrt(r0**3 / MU)
stats_f = {"t_gmat": 0.0, "llamadas": 0}

def f_contada(t, y):
    t1 = time.perf_counter()
    d = f_gmat(t, y)
    stats_f["t_gmat"] += time.perf_counter() - t1
    stats_f["llamadas"] += 1
    return d

t_ini = time.perf_counter()
T, Y, st = integrate(f_contada, 0.0, puntos[0], periodo, rtol=1e-12, atol=1e-12)
t_total = time.perf_counter() - t_ini

err = np.linalg.norm(Y[-1, :3] - np.array([r0, 0, 0])) * 1e3
print(f"\nGBS + física de GMAT, 1 órbita ({periodo:.1f} s):")
print(f"  error final de posición   = {err:.3e} m (la órbita circular cierra)")
print(f"  evaluaciones de f         = {st['nfev']}")
print(f"  pasos aceptados/rechazados = {st['aceptados']}/{st['rechazados']}")
print(f"  tiempo total              = {t_total:.3f} s, dentro de GMAT = {stats_f['t_gmat']:.3f} s "
      f"({100 * stats_f['t_gmat'] / t_total:.0f} %)")
