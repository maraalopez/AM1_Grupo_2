"""
paso2_fuerzas_reales.py  -  GBS con la física COMPLETA de GMAT
===============================================================
Misma física que la prueba 2 (SSO 600 km): gravedad JGM-2 4x4 + Sol y Luna.

1) Propaga 1 día con NUESTRO GBS pidiendo f(t, y) al ForceModel de GMAT,
   para varias tolerancias (coste frente a precisión).
2) Propaga lo mismo con los integradores de GMAT (RungeKutta89 y
   PrinceDormand78) ejecutando un .script en un proceso aparte.
3) Compara los estados finales y mide dónde se va el tiempo.

Ejecutar:
    py -3.14 paso2_fuerzas_reales.py
"""
import os
import sys
import time
import subprocess
import tempfile
from string import Template
import numpy as np

GMAT_ROOT = os.environ.get("GMAT_ROOT", r"C:\Users\usuario\gmat-win-R2026a")
BIN = os.path.join(GMAT_ROOT, "bin")
AQUI = os.path.dirname(os.path.abspath(__file__))
STARTUP = "api_startup_file.txt" if os.path.exists(os.path.join(BIN, "api_startup_file.txt")) \
          else "gmat_startup_file.txt"
MU = 398600.4415
DURACION = 86400.0                                   # 1 día [s]
EPOCA = "01 Jan 2026 00:00:00.000"

# Estado inicial: SSO 600 km (a = 6978.137 km, e = 0.001, i = 97.79 deg),
# RAAN = AOP = TA = 0 -> el satélite está en el periapsis sobre el eje X
a, e, inc = 6978.137, 0.001, np.radians(97.79)
rp = a * (1 - e)
vp = np.sqrt(MU * (1 + e) / rp)
Y0 = np.array([rp, 0.0, 0.0, 0.0, vp * np.cos(inc), vp * np.sin(inc)])


# ==========================================================================
# 2) Referencia: integradores de GMAT (proceso aparte, con un .script)
# ==========================================================================
SCRIPT = Template(r"""
Create Spacecraft Sat;
Sat.DateFormat = UTCGregorian;
Sat.Epoch = '$epoca';
Sat.CoordinateSystem = EarthMJ2000Eq;
Sat.DisplayStateType = Cartesian;
Sat.X = $x;
Sat.Y = $y;
Sat.Z = $z;
Sat.VX = $vx;
Sat.VY = $vy;
Sat.VZ = $vz;

Create ForceModel FM;
FM.CentralBody = Earth;
FM.PrimaryBodies = {Earth};
FM.GravityField.Earth.Degree = 4;
FM.GravityField.Earth.Order = 4;
FM.GravityField.Earth.PotentialFile = 'JGM2.cof';
FM.PointMasses = {Sun, Luna};
FM.Drag = None;
FM.SRP = Off;

Create Propagator Prop;
Prop.FM = FM;
Prop.Type = $tipo;
Prop.InitialStepSize = 60;
Prop.Accuracy = $acc;
Prop.MinStep = 0;
Prop.MaxStep = 2700;

Create ReportFile RF;
RF.Filename = '$salida';
RF.Precision = 16;
RF.WriteHeaders = false;

BeginMissionSequence;
Propagate Prop(Sat) {Sat.ElapsedSecs = $dur};
Report RF Sat.EarthMJ2000Eq.X Sat.EarthMJ2000Eq.Y Sat.EarthMJ2000Eq.Z Sat.EarthMJ2000Eq.VX Sat.EarthMJ2000Eq.VY Sat.EarthMJ2000Eq.VZ;
""")

EJECUTOR = r"""
import sys, os
sys.path.insert(0, r"{bin}"); os.chdir(r"{bin}")
import gmatpy as gmat
gmat.Setup("{startup}")
if not gmat.LoadScript(r"{script}"):
    sys.exit("GMAT: parsing failed")
gmat.RunScript()
"""


def referencia_gmat(tipo, acc):
    tmp = tempfile.mkdtemp(prefix="gmat_ref_")
    salida = os.path.join(tmp, "final.txt").replace("\\", "/")
    script = os.path.join(tmp, f"ref_{tipo}.script")
    x, y, z, vx, vy, vz = (f"{v:.15f}" for v in Y0)
    with open(script, "w", encoding="ascii") as fh:
        fh.write(SCRIPT.substitute(epoca=EPOCA, x=x, y=y, z=z, vx=vx, vy=vy, vz=vz,
                                   tipo=tipo, acc=acc, salida=salida, dur=DURACION))
    t1 = time.perf_counter()
    r = subprocess.run([sys.executable, "-c",
                        EJECUTOR.format(bin=BIN, startup=STARTUP, script=script)])
    if r.returncode != 0:
        sys.exit(f"GMAT no pudo ejecutar el script de referencia. Revisalo en:\n  {script}")
    t_run = time.perf_counter() - t1
    return np.array(open(salida).read().split()[:6], dtype=float), t_run


# ==========================================================================
# 1) Nuestro GBS con el ForceModel de GMAT
# ==========================================================================
sys.path.insert(0, BIN)
os.chdir(BIN)
import gmatpy as gmat
gmat.Setup(STARTUP)

sat = gmat.Construct("Spacecraft", "Sat")
sat.SetField("DateFormat", "UTCGregorian")
sat.SetField("Epoch", EPOCA)
sat.SetField("CoordinateSystem", "EarthMJ2000Eq")
sat.SetField("DisplayStateType", "Cartesian")
for campo, valor in zip(["X", "Y", "Z", "VX", "VY", "VZ"], Y0):
    sat.SetField(campo, float(valor))

fm = gmat.Construct("ForceModel", "FM")
fm.SetField("CentralBody", "Earth")

grav = gmat.Construct("GravityField", "GravTierra")
grav.SetField("BodyName", "Earth")
grav.SetField("PotentialFile", os.path.join(GMAT_ROOT, "data", "gravity", "earth", "JGM2.cof"))
grav.SetField("Degree", 4)
grav.SetField("Order", 4)
fm.AddForce(grav)

# Ojo: los nombres de objeto no pueden coincidir con cuerpos de GMAT (Sun, Luna...)
for nombre, cuerpo in [("PM_Sol", "Sun"), ("PM_Luna", "Luna")]:
    pm = gmat.Construct("PointMassForce", nombre)
    pm.SetField("BodyName", cuerpo)
    fm.AddForce(pm)

psm = gmat.PropagationStateManager()
psm.SetObject(sat)
psm.BuildState()
fm.SetPropStateManager(psm)
fm.SetState(psm.GetState())
gmat.Initialize()
fm.BuildModelFromMap()
fm.UpdateInitialData()

t_gmat = [0.0]


def f_gmat(t, y):
    t1 = time.perf_counter()
    fm.GetDerivatives(list(map(float, y)), float(t))
    d = np.array(fm.GetDerivativeArray()[:6], dtype=float)
    t_gmat[0] += time.perf_counter() - t1
    return d


# Comprobación rápida: la perturbación (J2...) debe ser ~1e-3 de la gravedad central
d = f_gmat(0.0, Y0)
a_kep = -MU * Y0[:3] / np.linalg.norm(Y0[:3])**3
print(f"|a_GMAT - a_Kepler| / |a_Kepler| = "
      f"{np.linalg.norm(d[3:] - a_kep) / np.linalg.norm(a_kep):.2e}  (J2 ~ 1e-3)\n")

sys.path.insert(0, AQUI)
from gbs import integrate

resultados = []
for tol in [1e-8, 1e-10, 1e-12]:
    t_gmat[0] = 0.0
    t1 = time.perf_counter()
    T, Y, st = integrate(f_gmat, 0.0, Y0, DURACION, rtol=tol, atol=tol, h0=60.0)
    t_tot = time.perf_counter() - t1
    resultados.append((tol, Y[-1], st, t_tot, t_gmat[0]))
    print(f"GBS tol={tol:.0e}: nfev={st['nfev']:6d}  pasos={st['aceptados']:4d}/"
          f"{st['rechazados']} rech.  t={t_tot:6.2f} s  (dentro de GMAT {100*t_gmat[0]/t_tot:.0f} %)")


# ==========================================================================
# 3) Comparación
# ==========================================================================
print("\nReferencias de GMAT (proceso aparte):")
ref_rk89, t_rk89 = referencia_gmat("RungeKutta89", "1e-13")
ref_pd78, t_pd78 = referencia_gmat("PrinceDormand78", "1e-12")
print(f"  RK89 vs PD78: |dr| = {np.linalg.norm(ref_rk89[:3]-ref_pd78[:3])*1e3:.3e} m")

print("\nEstado final tras 1 dia, diferencia de posicion con GMAT RK89 (1e-13):")
print(f"  {'integrador':22s} {'|dr| [m]':>12s} {'|dv| [mm/s]':>12s} {'nfev':>7s}")
for tol, yf, st, t_tot, tg in resultados:
    dr = np.linalg.norm(yf[:3] - ref_rk89[:3]) * 1e3
    dv = np.linalg.norm(yf[3:] - ref_rk89[3:]) * 1e6
    print(f"  {'GBS tol=%.0e' % tol:22s} {dr:12.3e} {dv:12.3e} {st['nfev']:7d}")
dr = np.linalg.norm(ref_pd78[:3] - ref_rk89[:3]) * 1e3
dv = np.linalg.norm(ref_pd78[3:] - ref_rk89[3:]) * 1e6
print(f"  {'GMAT PD78 (1e-12)':22s} {dr:12.3e} {dv:12.3e} {'-':>7s}")
print(f"\nEstado final RK89 [km, km/s]: {ref_rk89}")
