"""
lunar_mcp.py - Piezas comunes de los scripts de barrido lunar (PEI 2).

  * generadores de scripts de GMAT (solo ASCII, satelite en LunaMJ2000Eq,
    inclinacion definida respecto al ecuador lunar en LunaEcuador),
  * un cliente del MCP de GMAT (libreria `mcp`, la misma del venv de GMAT-mcp).

Se usa desde preparar_orbitas.py, barrido.py y coste_gmat.py.
No hace falta instalar nada: el venv de GMAT-mcp ya trae `mcp`.
"""
from __future__ import annotations

import asyncio
import json
import os
import sys
from contextlib import asynccontextmanager
from pathlib import Path

from mcp import Client, StdioServerParameters

PEI2 = Path(__file__).resolve().parents[1]
R_LUNA = 1738.2                  # km, radio de la Luna en GMAT
MU_LUNA = 4902.800066            # km^3/s^2
EPOCA = "24 Apr 1972 22:00:00.000"   # epoca de la guia (PFS-2, Apolo 16)
PERFIL = "nasa-r2026a"

# etapas (evaluaciones de f) por paso aceptado en los integradores de GMAT.
# Son valores de la teoria de cada metodo. El numero resultante es una COTA INFERIOR
# (los pasos rechazados no se cuentan) y se anota como nfev_origen = "estimado".
ETAPAS = {"PrinceDormand78": 13, "RungeKutta89": 16, "PrinceDormand853": 12,
          "AdamsBashforthMoulton": 2}


def solo_ascii(texto: str, que: str = "script") -> str:
    """GMAT no acepta tildes ni en los comentarios: error claro antes de lanzarlo."""
    malos = sorted({c for c in texto if ord(c) > 127})
    if malos:
        raise ValueError(f"El {que} tiene caracteres no ASCII: {''.join(malos)}")
    return texto


# ----------------------------------------------------------------- scripts GMAT
CABECERA = """%----------------------------------------------------------------------------
% $TITULO
% Orbita inicial respecto al ECUADOR LUNAR de la fecha (LunaEcuador):
%   $ORBITA
% convertida con GMAT a LunaMJ2000Eq (estado cartesiano de abajo).
% Fisica: LP165P $GRADOx$GRADO + Tierra y Sol como masas puntuales, sin SRP.
% Solo caracteres ASCII (GMAT no acepta tildes, ni en los comentarios).
%----------------------------------------------------------------------------
"""

SISTEMAS = """Create CoordinateSystem LunaMJ2000Eq;
GMAT LunaMJ2000Eq.Origin = Luna;
GMAT LunaMJ2000Eq.Axes = MJ2000Eq;

Create CoordinateSystem LunaEcuador;
GMAT LunaEcuador.Origin = Luna;
GMAT LunaEcuador.Axes = Equator;

Create CoordinateSystem LunaFija;
GMAT LunaFija.Origin = Luna;
GMAT LunaFija.Axes = BodyFixed;
"""

FUERZAS = """Create ForceModel FM;
GMAT FM.CentralBody = Luna;
GMAT FM.PrimaryBodies = {Luna};
GMAT FM.PointMasses = {Earth, Sun};
GMAT FM.SRP = Off;
GMAT FM.ErrorControl = RSSStep;
GMAT FM.GravityField.Luna.Degree = $GRADO;
GMAT FM.GravityField.Luna.Order = $GRADO;
GMAT FM.GravityField.Luna.PotentialFile = 'LP165P.cof';
"""


def script_conversion(orbitas, informe, epoca=EPOCA, grado=50):
    """Script que convierte cada orbita (Kepler en LunaEcuador) a cartesianas en
    LunaMJ2000Eq y las escribe en `informe`, una linea por orbita:
       X Y Z VX VY VZ  INC(ecuador lunar)  RAAN  AOP   (en el orden de `orbitas`).
    orbitas: lista de dicts con sma, ecc, inc, raan, aop, ta.
    """
    t = ["% Conversion de orbitas: ecuador lunar -> LunaMJ2000Eq (la hace GMAT)\n",
         SISTEMAS]
    for k, o in enumerate(orbitas):
        t.append(f"""Create Spacecraft S{k};
GMAT S{k}.DateFormat = UTCGregorian;
GMAT S{k}.Epoch = '{epoca}';
GMAT S{k}.CoordinateSystem = LunaEcuador;
GMAT S{k}.DisplayStateType = Keplerian;
GMAT S{k}.SMA = {o['sma']!r};
GMAT S{k}.ECC = {o['ecc']!r};
GMAT S{k}.INC = {o['inc']!r};
GMAT S{k}.RAAN = {o['raan']!r};
GMAT S{k}.AOP = {o['aop']!r};
GMAT S{k}.TA = {o['ta']!r};
""")
    t.append(f"""
Create ReportFile Conv;
GMAT Conv.Filename = '{informe}';
GMAT Conv.Precision = 16;
GMAT Conv.WriteHeaders = false;
GMAT Conv.LeftJustify = On;
GMAT Conv.FixedWidth = false;
GMAT Conv.Delimiter = ',';
GMAT Conv.WriteReport = true;

BeginMissionSequence;
""")
    for k in range(len(orbitas)):
        t.append(f"Report Conv S{k}.LunaMJ2000Eq.X S{k}.LunaMJ2000Eq.Y S{k}.LunaMJ2000Eq.Z "
                 f"S{k}.LunaMJ2000Eq.VX S{k}.LunaMJ2000Eq.VY S{k}.LunaMJ2000Eq.VZ "
                 f"S{k}.LunaEcuador.INC S{k}.LunaEcuador.RAAN S{k}.LunaEcuador.AOP;\n")
    return solo_ascii("".join(t), "script de conversion")


def script_caso(estado, epoca=EPOCA, orbita="", titulo="Orbita lunar baja", grado=50,
                integrador="PrinceDormand78", tol=1e-12, dias=120,
                informe="Luna_PD78.txt", paso_informe_s=600.0, pasos=None, hasta_dias=None):
    """Script de GMAT de UN caso, con el estado cartesiano ya convertido.

    Sirve para el MCP (propagate_custom lee Sat y FM) y tambien para que GMAT lo
    propague con su integrador (Prop) y dibuje. Termina al chocar (altitud 0) o a los `dias`.
    El bucle usa Altitude > 0.001 (no > 0): el stop de GMAT puede dejar la altitud en un valor
    positivo minusculo y con > 0 el bucle seguiria una orbita mas (visto en i = 40 deg).
    pasos: ruta .e. Si se da, GMAT escribe un punto por paso del integrador (para CONTAR
           pasos en coste_gmat.py; cuesta tiempo, no se usa al medir tiempos).
    hasta_dias: si se da, UNA sola orden Propagate hasta ElapsedDays = hasta_dias, sin stop por altitud
           y con un unico informe final. Es lo que usa coste_gmat.py: con pasos naturales del
           integrador (sin cortar en tramos) y hasta el mismo instante que el GBS.
           (El stop Altitude = 0 de GMAT se salta los contactos rasantes: en i = 11 deg se para
           en 12,187 d, una orbita despues del choque real de 12,106 d.)
    """
    x, y, z, vx, vy, vz = (repr(float(v)) for v in estado)
    cab = (CABECERA.replace("$TITULO", titulo).replace("$ORBITA", orbita)
           .replace("$GRADO", str(int(grado))))
    t = [cab, SISTEMAS, f"""
Create Spacecraft Sat;
GMAT Sat.DateFormat = UTCGregorian;
GMAT Sat.Epoch = '{epoca}';
GMAT Sat.CoordinateSystem = LunaMJ2000Eq;
GMAT Sat.DisplayStateType = Cartesian;
GMAT Sat.X = {x};
GMAT Sat.Y = {y};
GMAT Sat.Z = {z};
GMAT Sat.VX = {vx};
GMAT Sat.VY = {vy};
GMAT Sat.VZ = {vz};

""", FUERZAS.replace("$GRADO", str(int(grado))), f"""
Create Propagator Prop;
GMAT Prop.FM = FM;
GMAT Prop.Type = {integrador};
GMAT Prop.InitialStepSize = 60;
GMAT Prop.Accuracy = {float(tol)!r};
GMAT Prop.MinStep = 0.001;
GMAT Prop.MaxStep = 600;
GMAT Prop.MaxStepAttempts = 50;

Create Variable dias hp;

Create ReportFile Informe;
GMAT Informe.Filename = '{informe}';
GMAT Informe.Precision = 16;
GMAT Informe.WriteHeaders = true;
GMAT Informe.WriteReport = true;
"""]
    if pasos:
        t.append(f"""
Create EphemerisFile Pasos;
GMAT Pasos.Spacecraft = Sat;
GMAT Pasos.Filename = '{pasos}';
GMAT Pasos.FileFormat = STK-TimePosVel;
GMAT Pasos.StepSize = IntegratorSteps;
GMAT Pasos.CoordinateSystem = LunaMJ2000Eq;
GMAT Pasos.WriteEphemeris = true;
""")
    col = ("dias Sat.UTCGregorian Sat.LunaMJ2000Eq.X Sat.LunaMJ2000Eq.Y Sat.LunaMJ2000Eq.Z "
           "Sat.LunaMJ2000Eq.VX Sat.LunaMJ2000Eq.VY Sat.LunaMJ2000Eq.VZ Sat.Luna.ECC "
           "Sat.LunaEcuador.INC Sat.Luna.Altitude hp")
    if hasta_dias is not None:
        t.append(f"""
BeginMissionSequence;
GMAT dias = 0;
GMAT hp = Sat.Luna.RadPer - {R_LUNA};
Report Informe {col};
Propagate Prop(Sat) {{Sat.ElapsedDays = {float(hasta_dias)!r}}};
GMAT dias = Sat.ElapsedDays;
GMAT hp = Sat.Luna.RadPer - {R_LUNA};
Report Informe {col};
""")
        return solo_ascii("".join(t), "script del caso")
    t.append(f"""
BeginMissionSequence;
GMAT dias = 0;
GMAT hp = Sat.Luna.RadPer - {R_LUNA};
Report Informe {col};
While Sat.ElapsedDays < {int(dias)} & Sat.Luna.Altitude > 0.001
   Propagate Prop(Sat) {{Sat.ElapsedSecs = {float(paso_informe_s)!r}, Sat.Luna.Altitude = 0}};
   GMAT dias = Sat.ElapsedDays;
   GMAT hp = Sat.Luna.RadPer - {R_LUNA};
   Report Informe {col};
EndWhile;
""")
    return solo_ascii("".join(t), "script del caso")


# --------------------------------------------------------------------- cliente
def servidor(config=None, python=None):
    """Parametros para arrancar `gmat-mcp serve` con el mismo Python (el del venv)."""
    config = Path(config or os.environ.get("GMAT_MCP_CONFIG")
                  or PEI2 / "GMAT-mcp" / "profiles.local.toml")
    if not config.exists():
        raise FileNotFoundError(
            f"No existe {config}. Copia profiles.example.toml a profiles.local.toml "
            "(GMAT-mcp/) y pon las rutas de tu GMAT (ver la guia, seccion 3).")
    # PYTHONPATH: que `python -m gmat_mcp` cargue el codigo de ESTE repositorio
    # (PEI2/GMAT-mcp/src) aunque el venv tenga instalada otra copia (p. ej. C:\src\GMAT-mcp).
    fuente = PEI2 / "GMAT-mcp" / "src"
    env = {"PYTHONPATH": str(fuente)} if fuente.is_dir() else None
    return StdioServerParameters(command=str(python or sys.executable),
                                 args=["-m", "gmat_mcp", "--config", str(config), "serve"],
                                 env=env)


@asynccontextmanager
async def conectar(config=None, python=None):
    """async with conectar() as mcp:  -> objeto Cliente con .llamar(herramienta, **args)"""
    async with Client(servidor(config, python), cache=None,
                      read_timeout_seconds=None) as client:
        yield Cliente(client)


class Cliente:
    def __init__(self, client):
        self.client = client

    async def llamar(self, herramienta, **args):
        r = await self.client.call_tool(herramienta, args)
        if r.is_error:
            raise RuntimeError(f"{herramienta}: {r.content}")
        if r.structured_content is not None:
            return r.structured_content
        for bloque in r.content:                     # respaldo: JSON en el texto
            if getattr(bloque, "type", "") == "text":
                try:
                    return json.loads(bloque.text)
                except ValueError:
                    pass
        raise RuntimeError(f"{herramienta}: sin resultado utilizable: {r.content}")

    async def crear_sesion(self, perfil=PERFIL):
        return (await self.llamar("create_session", profile_id=perfil))["session_id"]

    async def cerrar_sesion(self, sesion):
        try:
            await self.llamar("close_session", gmat_session=sesion)
        except Exception as e:                       # al cerrar no pasa nada si ya no esta
            print(f"  (aviso al cerrar {sesion[:8]}: {e})")

    async def cargar(self, sesion, ruta):
        return await self.llamar("load_script", gmat_session=sesion,
                                 path=str(Path(ruta).resolve()))

    async def ejecutar(self, sesion, limite_s=3600):
        """run_mission y espera a que termine (GMAT corre en su propio proceso)."""
        run = await self.llamar("run_mission", gmat_session=sesion)
        t0 = asyncio.get_running_loop().time()
        while run["status"] in ("queued", "running"):
            if asyncio.get_running_loop().time() - t0 > limite_s:
                raise TimeoutError(f"run {run['run_id']} sigue activo tras {limite_s} s")
            await asyncio.sleep(0.25)
            run = await self.llamar("get_run", run_id=run["run_id"])
        if run["status"] != "succeeded":
            raise RuntimeError(f"run {run['run_id']}: {run['status']} {run.get('error')}")
        return run


def leer_numeros(ruta):
    """Lineas numericas de un informe de GMAT (separado por comas o espacios)."""
    filas = []
    for linea in Path(ruta).read_text(encoding="utf-8").splitlines():
        partes = linea.replace(",", " ").split()
        try:
            filas.append([float(p) for p in partes])
        except ValueError:
            continue                                   # cabecera u otra cosa
    return filas


def guardar_json(obj, ruta):
    Path(ruta).parent.mkdir(parents=True, exist_ok=True)
    Path(ruta).write_text(json.dumps(obj, indent=1, ensure_ascii=True), encoding="utf-8")
