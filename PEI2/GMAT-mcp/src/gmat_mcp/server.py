from __future__ import annotations

import base64
import inspect
import json
import re
import secrets
import uuid
from contextlib import asynccontextmanager
from functools import wraps
from pathlib import Path
from typing import Any, Literal
from urllib.parse import urlparse

import anyio
from mcp.server import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp.types import CallToolResult, ImageContent, TextContent, ToolAnnotations

from . import __version__
from .core import Manager
from .errors import GmatError
from .models import EditChange, ObjectInfo, ResultsSpec, RunInfo, SessionInfo, StudySpec


class LocalAuth:
    """Single-user loopback endpoint; authentication is independent of MCP sessions."""

    def __init__(self, app, token: str, port: int):
        self.app, self.token, self.port = app, token, port

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            return await self.app(scope, receive, send)
        headers = {key.decode().lower(): value.decode() for key, value in scope["headers"]}
        allowed_hosts = {f"127.0.0.1:{self.port}", f"localhost:{self.port}", f"[::1]:{self.port}"}
        origin = headers.get("origin")
        parsed = urlparse(origin) if origin else None
        valid_origin = not origin or (
            parsed.scheme in ("http", "https")
            and parsed.netloc in allowed_hosts
            and parsed.path in ("", "/")
            and not parsed.query
            and not parsed.fragment
        )
        if headers.get("host") not in allowed_hosts or not valid_origin:
            status, body = 403, b"Invalid local Host or Origin"
        elif not secrets.compare_digest(headers.get("authorization", ""), f"Bearer {self.token}"):
            status, body = 401, b"Bearer token required"
        else:
            return await self.app(scope, receive, send)
        await send(
            {
                "type": "http.response.start",
                "status": status,
                "headers": [(b"content-type", b"text/plain")],
            }
        )
        await send({"type": "http.response.body", "body": body})


def create_server(manager: Manager) -> MCPServer:
    @asynccontextmanager
    async def lifespan(server):
        try:
            yield {}
        finally:
            with anyio.CancelScope(shield=True):
                await manager.shutdown()

    server = MCPServer("GMAT", version=__version__, lifespan=lifespan)

    def tool(function):
        @wraps(function)
        async def wrapped(*args, **kwargs):
            try:
                result = function(*args, **kwargs)
                return await result if inspect.isawaitable(result) else result
            except GmatError as exc:
                raise ToolError(json.dumps(exc.as_dict())) from exc
            except (ValueError, KeyError, TypeError) as exc:
                raise ToolError(
                    json.dumps({"code": "INVALID_ARGUMENT", "message": str(exc)})
                ) from exc

        read_only = function.__name__ in {
            "list_profiles",
            "get_session",
            "list_classes",
            "get_help",
            "list_objects",
            "get_object",
            "list_commands",
            "get_run",
            "get_logs",
            "list_artifacts",
            "read_artifact",
            "list_datasets",
            "query_results",
            "get_solver_results",
            "list_projects",
            "list_runs",
            "get_study",
            "list_study_cases",
            "list_desktops",
        }
        return server.tool(
            structured_output=True,
            annotations=ToolAnnotations(
                read_only_hint=read_only,
            ),
        )(wrapped)

    @tool
    def list_profiles() -> dict[str, Any]:
        """List configured NASA/Qt installations and their available Python bindings."""
        return manager.list_profiles()

    @tool
    async def create_session(profile_id: str) -> SessionInfo:
        """Open an isolated GMAT engine. Select an explicit installation profile."""
        return SessionInfo.model_validate(await manager.create_session(profile_id))

    @tool
    async def get_session(gmat_session: str) -> SessionInfo:
        """Inspect engine identity, model revision and active run; works while running."""
        return SessionInfo.model_validate(await manager.inspect_session(gmat_session))

    @tool
    async def reset_session(gmat_session: str) -> SessionInfo:
        """Replace a session's worker with a clean engine, discarding unsaved edits."""
        return SessionInfo.model_validate(await manager.reset_session(gmat_session))

    @tool
    async def close_session(gmat_session: str) -> dict[str, Any]:
        """Terminate a session and any active run; retain saved run artifacts."""
        return await manager.close_session(gmat_session)

    @tool
    async def list_classes(gmat_session: str, type: str = "UnknownObject") -> dict[str, Any]:
        """Discover GMAT classes actually available from this engine and its plugins."""
        return await manager.call(gmat_session, "list_classes", type=type)

    @tool
    async def get_help(gmat_session: str, topic: str = "") -> dict[str, Any]:
        """Read the installed engine's help for a class, object or API topic."""
        return await manager.call(gmat_session, "get_help", topic=topic)

    @tool
    async def list_objects(gmat_session: str, type: str = "") -> dict[str, Any]:
        """List configured mission objects, optionally filtered by GMAT base type."""
        return await manager.call(gmat_session, "list_objects", type=type)

    @tool
    async def create_object(
        gmat_session: str, type: str, name: str, constructor_args: list[str] | None = None
    ) -> ObjectInfo:
        """Construct a named GMAT object. Up to four extra native constructor arguments."""
        return ObjectInfo.model_validate(
            await manager.call(
                gmat_session,
                "create_object",
                mutates=True,
                type=type,
                name=name,
                constructor_args=constructor_args,
            )
        )

    @tool
    async def get_object(
        gmat_session: str,
        name: str,
        fields: list[str] | None = None,
        view: Literal["configured", "runtime"] = "configured",
    ) -> ObjectInfo:
        """Read object fields, types, units and frame/epoch context. Runtime reads require a run."""
        return ObjectInfo.model_validate(
            await manager.call(gmat_session, "get_object", name=name, fields=fields, view=view)
        )

    @tool
    async def set_field(
        gmat_session: str,
        name: str,
        field: str,
        value: str | bool | int | float | list[str] | list[float],
    ) -> dict[str, Any]:
        """Set one configured object field. Edits invalidate runtime state; values use GMAT units."""
        return await manager.call(
            gmat_session, "set_field", mutates=True, name=name, field=field, value=value
        )

    @tool
    async def list_commands(gmat_session: str) -> dict[str, Any]:
        """Inspect the nested mission command sequence. IDs are scoped to the worker generation."""
        return await manager.call(gmat_session, "list_commands")

    @tool
    async def append_command(gmat_session: str, type: str, description: str = "") -> dict[str, Any]:
        """Append a GMAT command, e.g. Propagate with description 'Prop(Sat) {Sat.ElapsedSecs = 60}'.

        Branch commands must be closed with their matching End command. Use script import
        for deleting, reordering or replacing arbitrary command sequences.
        """
        return await manager.call(
            gmat_session, "append_command", mutates=True, type=type, description=description
        )

    @tool
    async def load_script(
        gmat_session: str,
        text: str | None = None,
        path: str | None = None,
        project_dir: str | None = None,
        expected_version: str | None = None,
    ) -> dict[str, Any]:
        """Parse text or a script file in a replacement engine. Failed imports preserve the old model.

        File inputs default to their script directory; text defaults to the session directory.
        Explicit project_dir controls relative input lookup. This does not execute the mission.
        """
        return await manager.load_script(
            gmat_session,
            text=text,
            path=path,
            project_dir=project_dir,
            expected_version=expected_version,
        )

    @tool
    async def export_script(
        gmat_session: str, path: str | None = None, overwrite: bool = False
    ) -> dict[str, Any]:
        """Export the current configured model as GMAT script, optionally saving to an explicit path."""
        return await manager.export_script(gmat_session, path, overwrite)

    @tool
    async def validate_mission(gmat_session: str) -> dict[str, Any]:
        """Initialize configured objects without running. Does not certify execution or convergence."""
        return await manager.call(gmat_session, "validate")

    @tool
    async def run_mission(gmat_session: str, timeout: float | None = None) -> RunInfo:
        """Start an asynchronous run and return its run_id. Poll get_run for results.

        A run owns the session until it finishes. Cancellation/timeout require reset or reload.
        Native success does not imply solver convergence; inspect summaries and reports.
        """
        return RunInfo.model_validate(await manager.run_mission(gmat_session, timeout))

    def _carpeta_integradores() -> Path:
        carpeta = manager.config.server.integrators_dir
        if carpeta is None:
            raise GmatError(
                "NOT_CONFIGURED",
                "Set integrators_dir under [server] in the TOML configuration",
            )
        if not carpeta.is_dir():
            raise GmatError("CONFIG_ERROR", f"integrators_dir does not exist: {carpeta}")
        return carpeta

    @tool
    def list_integrators() -> dict[str, Any]:
        """List the group's own integrators (Python modules in integrators_dir).

        Each module defines integrate(f, t0, y0, tf, rtol, atol, ...) -> T, Y, stats.
        Pass a module name (without .py) as propagate_custom's integrator. For each one
        the reply says which optional arguments integrate() accepts (parada for
        stop_radius_km, t_out, secuencia...).
        """
        carpeta = _carpeta_integradores()
        integradores = []
        for p in sorted(carpeta.glob("*.py")):
            if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", p.stem):
                continue
            texto = p.read_text(encoding="utf-8", errors="ignore")
            firma = re.search(r"^def integrate\(([^)]*)\)", texto, re.M)
            if firma is None and not re.search(r"^integrate\s*=", texto, re.M):
                continue
            version = re.search(r'^VERSION\s*=\s*"([^"]*)"', texto, re.M)
            argumentos = []
            if firma:
                for trozo in firma.group(1).replace("\n", " ").split(","):
                    nombre = trozo.split("=")[0].strip()
                    if nombre and nombre not in ("f", "t0", "y0", "tf", "rtol", "atol"):
                        argumentos.append(nombre)
            integradores.append({
                "name": p.stem,
                "version": version.group(1) if version else None,
                "optional_arguments": argumentos,
            })
        return {"integrators_dir": str(carpeta), "integrators": integradores}

    @tool
    async def propagate_custom(
        gmat_session: str,
        duration_s: float,
        spacecraft: str = "Sat",
        force_model: str = "FM",
        integrator: str = "gbs",
        rtol: float = 1e-10,
        atol: float = 1e-10,
        ephemeris_step_s: float = 60.0,
        stop_radius_km: float | None = None,
        history_step_s: float = 0.0,
        options: dict[str, float | int | bool | str] | None = None,
    ) -> dict[str, Any]:
        """Propagate a spacecraft with a USER integrator, using GMAT only as the physics f(t, y).

        The integrator is the Python module `integrator` (default 'gbs') in the folder set as
        [server].integrators_dir (see list_integrators); it must define
        integrate(f, t0, y0, tf, rtol, atol) -> (T, Y, stats) and is reloaded on every call.
        options are extra keyword arguments for it, e.g. {"n_max_seq": 8, "secuencia":
        "bulirsch"}. The force model is `force_model` (a ForceModel of the loaded mission)
        applied to `spacecraft`; t is seconds from the spacecraft epoch. If the force-model
        CentralBody is not Earth, the spacecraft's CoordinateSystem must have Origin =
        CentralBody and Axes = MJ2000Eq (e.g. LunaMJ2000Eq). The whole integration loop runs
        inside the engine worker; only a summary crosses MCP: final state, f evaluations,
        steps, and time inside GMAT versus inside the integrator.
        If ephemeris_step_s > 0 an STK .e ephemeris and a CSV (that step) are also written,
        up to the crash if there is one; use 0 when measuring times. A GMAT script reads the
        .e with `P.Type = STK;` and `Sat.EphemerisName = '<path>'`; plot_gbs reads the CSV.
        If stop_radius_km is given, the integration stops when the distance to the central body
        falls to that radius (a crash: use the body radius, e.g. 1738.2 km for Luna); the
        integrator must accept parada= and dparada=. The result then has stop.lifetime_days.
        If history_step_s > 0, history.csv keeps the accepted states, at most one per that
        step, at no extra integration cost. Calls may run up to [server].run_timeout seconds.
        Load the mission with load_script first; reload it before run_mission afterwards.
        """
        folder = _carpeta_integradores()
        if not (duration_s > 0 and rtol > 0 and atol > 0 and ephemeris_step_s >= 0
                and history_step_s >= 0 and (stop_radius_km is None or stop_radius_km > 0)):
            raise ValueError("duration_s, rtol, atol and stop_radius_km must be > 0; "
                             "ephemeris_step_s and history_step_s >= 0")
        output = manager.session(gmat_session).directory / "custom" / uuid.uuid4().hex
        output.mkdir(parents=True)
        return await manager.call(
            gmat_session,
            "propagate_custom",
            integrators_dir=str(folder),
            integrator=integrator,
            spacecraft=spacecraft,
            force_model=force_model,
            duration=duration_s,
            rtol=rtol,
            atol=atol,
            ephemeris_step=ephemeris_step_s,
            output_dir=str(output),
            stop_radius=stop_radius_km,
            history_step=history_step_s,
            options=options or {},
            # Una propagación larga no es una operación corta: límite de run_timeout,
            # no el operation_timeout (60 s por defecto), que marcaría la sesión como perdida.
            timeout=manager.config.server.run_timeout,
        )

    @tool
    async def plot_gbs(
        gmat_session: str,
        kind: Literal["orbit_3d", "ground_track", "elements", "keplerian", "vs_gmat",
                      "error_kepler"] = "orbit_3d",
        output_dir: str | None = None,
        station_lat: float | None = None,
        station_lon: float | None = None,
        station_name: str = "Station",
        mu: float | None = None,
        gmat_report: str | None = None,
    ) -> CallToolResult:
        """Plot a propagate_custom result (PNG/SVG files and an inline image).

        By default uses the session's most recent propagate_custom result; output_dir selects
        another one (its output_dir). Needs the ephemeris CSV (ephemeris_step_s > 0), or
        history.csv for kind=elements/keplerian. kind: orbit_3d (MJ2000Eq around the central
        body; like GMAT OrbitView), ground_track (body-fixed track: GMST for Earth, full IAU
        rotation model for Luna; station_lat/station_lon in degrees mark a ground station;
        like GMAT GroundTrackPlot), elements (eccentricity and periapsis altitude against
        time: how a lunar orbit decays), keplerian (SMA, ECC, INC, RAAN, AOP and periapsis/
        apoapsis altitude against time, angles on the central body's equator - for Luna like
        GMAT's LunaEcuador (Axes = Equator); like a GMAT XYPlot of the Keplerian elements),
        vs_gmat (difference against a GMAT ReportFile of the same orbit, gmat_report = its
        path, with a time column - dias, ElapsedDays or ElapsedSecs - and X..VZ in the
        central body MJ2000Eq frame; use ephemeris_step_s <= 60) or error_kepler (position
        error against the exact two-body solution; only for point-mass dynamics).
        mu defaults to the central body's value.
        """
        from .gbs_plots import buscar_resultado, dibujar

        session = manager.session(gmat_session)
        carpeta_custom = session.directory / "custom"
        resultado = buscar_resultado(carpeta_custom, output_dir)
        texturas = session.profile.data_dir / "graphics" / "texture"
        estacion = (
            (station_lat, station_lon, station_name)
            if station_lat is not None and station_lon is not None
            else None
        )
        data = await anyio.to_thread.run_sync(
            dibujar, resultado, kind, texturas, estacion, mu, gmat_report
        )
        preview = Path(data.pop("preview")).read_bytes()
        return CallToolResult(
            content=[
                TextContent(type="text", text=json.dumps(data)),
                ImageContent(
                    type="image", mime_type="image/png", data=base64.b64encode(preview).decode()
                ),
            ],
            structured_content=data,
        )

    @tool
    async def plot_barrido(
        carpeta: str,
        kind: Literal["vida", "periapsis", "coste", "tiempos", "speedup", "gantt",
                      "trabajo_precision", "grado", "error_vs_grado"] = "vida",
        referencia: str | None = None,
        output_dir: str | None = None,
    ) -> CallToolResult:
        """Plot the results of a lunar sweep (barridos/barrido.py, coste_gmat.py) as PNG/SVG.

        carpeta: a results folder, absolute or relative to the repository's resultados/
        folder (the one next to integrators_dir), e.g. 'minigrid/DANI/gbs_paralelizacion'.
        kind:
          vida - lifetime against inclination; with several altitudes, the lifetime map
                 (inclination x altitude) as colours. Reads the <caso>.json files.
          periapsis - periapsis altitude against time from <caso>_history.csv (barrido.py
                 --historia) and from GMAT reports with 'dias' and 'hp' columns.
          coste - f evaluations against simulated days (every resumen.csv below carpeta)
                 and time per evaluation.
          tiempos - time of each orbit (median and range over repetitions, 1-session runs if
                 any), split into time inside GMAT and in our integrator.
          speedup - needs escalado.csv and sesiones_<N>/ (barrido.py --escalado): measured
                 speedup against ideal, the limit set by sharing out the orbits, and the
                 slowdown of each orbit when sessions compete.
          gantt - which orbit each session ran and when (needs the sesion, t_inicio_s and
                 t_fin_s columns that barrido.py writes).
          trabajo_precision - position error against `referencia` (a results folder with the
                 same orbits and horizon at a very strict tolerance) against f evaluations
                 and against computing time (GMAT's own integrators, which do not report
                 evaluations, appear only in the time panel), one curve per integrator, one
                 point per tolerance/subfolder. Only orbits that end at the same instant as
                 the reference are compared.
          grado - time per f evaluation against the gravity degree (caso.grado).
          error_vs_grado - carpeta holds one subfolder g<degree>/ per gravity model, each with
                 its reference solution in g<degree>/referencia/. For each degree and orbit, the
                 mean log10 position error of every integrator over the f-evaluation range that
                 all of them share; then the geometric mean over orbits. One line per integrator
                 against the degree; each degree is shaded with the colour of the integrator with
                 the smallest error.
        Files go to <carpeta>/plots/, or to output_dir (absolute or relative to resultados/,
        created if needed) named <carpeta>_<kind>.png/.svg. Does not need a GMAT session.
        """
        from .barrido_plots import dibujar_barrido, resolver_carpeta

        carpeta_integradores = manager.config.server.integrators_dir
        base = carpeta_integradores.parent / "resultados" if carpeta_integradores else None
        ruta = resolver_carpeta(carpeta, base)
        ruta_ref = resolver_carpeta(referencia, base) if referencia else None
        salida = None
        if output_dir:
            salida = Path(output_dir)
            if not salida.is_absolute():
                if base is None:
                    raise ValueError("Relative output_dir needs integrators_dir configured")
                salida = base / salida
        data = await anyio.to_thread.run_sync(dibujar_barrido, ruta, kind, ruta_ref, salida)
        preview = Path(data.pop("preview")).read_bytes()
        return CallToolResult(
            content=[
                TextContent(type="text", text=json.dumps(data)),
                ImageContent(
                    type="image", mime_type="image/png", data=base64.b64encode(preview).decode()
                ),
            ],
            structured_content=data,
        )

    @tool
    def get_run(run_id: str) -> RunInfo:
        """Read run status, native status code, diagnostics and summary."""
        return RunInfo.model_validate(manager.get_run(run_id))

    @tool
    async def cancel_run(run_id: str) -> RunInfo:
        """Cancel a run by terminating its engine worker. Unsaved session state is lost."""
        return RunInfo.model_validate(await manager.cancel_run(run_id))

    @tool
    async def get_logs(gmat_session: str, offset: int = 0, limit: int = 16384) -> dict[str, Any]:
        """Read native stdout/stderr by byte offset, including while a mission is running (max 64 KiB)."""
        session = manager.session(gmat_session)
        if session.backend == "desktop":
            return await session.worker.rpc("logs", offset=offset, limit=limit)
        return manager.get_logs(gmat_session, offset, limit)

    @tool
    def list_artifacts(run_id: str) -> dict[str, Any]:
        """List run snapshots, provenance, logs, reports and data products (up to 1000 files)."""
        return manager.list_artifacts(run_id)

    @tool
    def read_artifact(
        run_id: str, artifact_id: str, offset: int = 0, limit: int = 16384
    ) -> dict[str, Any]:
        """Read a listed artifact by ID and byte offset (max 64 KiB); binary chunks use base64."""
        return manager.read_artifact(run_id, artifact_id, offset, limit)

    @tool
    async def configure_results(
        gmat_session: str, spec: ResultsSpec, expected_version: str | None = None
    ) -> dict[str, Any]:
        """Stage native ReportFile sampling. spec.datasets: id, spacecraft, frame, body,
        cartesian=true, keplerian=true, groundtrack=false, parameters=[].
        Frame is required for Cartesian/elements; body for elements/ground tracks.
        Sampling follows native published epochs; no fixed cadence or interpolation.
        """
        return await manager.configure_results(gmat_session, spec.model_dump(), expected_version)

    @tool
    def list_datasets(run_id: str) -> dict[str, Any]:
        """List immutable run datasets, column units, frames, epochs and quality."""
        return manager.list_datasets(run_id)

    @tool
    def query_results(
        run_id: str,
        dataset_id: str,
        columns: list[str] | None = None,
        start: float | None = None,
        end: float | None = None,
        offset: int = 0,
        limit: int = 200,
    ) -> dict[str, Any]:
        """Read at most 1000 samples/256 KiB. start/end use native GMAT A1ModJulian;
        offset is the original sample index, not an index into filtered results.
        """
        return manager.query_results(
            run_id, dataset_id, columns=columns, start=start, end=end, offset=offset, limit=limit
        )

    @tool
    def export_results(run_id: str, dataset_id: str) -> dict[str, Any]:
        """Export every collected sample as CSV, returned as a run artifact."""
        return manager.export_results(run_id, dataset_id)

    @tool
    async def plot_results(
        run_id: str,
        dataset_id: str,
        kind: Literal["time_history", "ground_track", "orbit_3d"] = "time_history",
        columns: list[str] | None = None,
    ) -> CallToolResult:
        """Generate PNG/SVG artifacts and an inline image. Time histories require
        columns sharing units; other plots select collected position/ground-track roles.
        """
        data = await manager.plot_results(run_id, dataset_id, kind, columns)
        preview = Path(data.pop("preview")).read_bytes()
        if len(preview) > 2 * 1024 * 1024:
            raise GmatError("PREVIEW_LIMIT", "Preview exceeded 2 MiB; read the plot artifacts")
        return CallToolResult(
            content=[
                TextContent(type="text", text=__import__("json").dumps(data)),
                ImageContent(
                    type="image", mime_type="image/png", data=base64.b64encode(preview).decode()
                ),
            ],
            structured_content=data,
        )

    @tool
    async def edit_mission(
        gmat_session: str,
        expected_version: str,
        changes: list[EditChange],
        dry_run: bool = False,
        validation: Literal["parse", "initialize"] = "parse",
    ) -> dict[str, Any]:
        """Atomic edits with a script diff. ops: create_object, set_field,
        append_command, insert_command, replace_command, remove_command, move_command.
        Command edits use command_id/text/position(before|after)/target_id.
        """
        return await manager.edit_mission(
            gmat_session,
            expected_version,
            [c.model_dump(exclude_none=True) for c in changes],
            dry_run,
            validation,
        )

    @tool
    async def undo_edit(gmat_session: str, expected_version: str) -> dict[str, Any]:
        """Restore the previous committed edit in a fresh engine."""
        return await manager.restore_edit(gmat_session, expected_version)

    @tool
    async def redo_edit(gmat_session: str, expected_version: str) -> dict[str, Any]:
        """Restore the next undone edit; creates a new model version."""
        return await manager.restore_edit(gmat_session, expected_version, redo=True)

    @tool
    def get_solver_results(run_id: str) -> dict[str, Any]:
        """Native solver status and version-qualified diagnostics, separately from execution."""
        return manager.get_solver_results(run_id)

    @tool
    async def save_project(
        gmat_session: str, name: str, inputs: list[str] | None = None
    ) -> dict[str, Any]:
        """Save mission and explicitly listed relative input files; installed data remain external."""
        return await manager.save_project(gmat_session, name, inputs)

    @tool
    def list_projects() -> dict[str, Any]:
        """List saved projects retained across server restarts."""
        return manager.list_projects()

    @tool
    async def open_project(project_id: str, profile_id: str | None = None) -> dict[str, Any]:
        """Open a saved project in a fresh session; optional explicit backend substitution."""
        return await manager.open_project(project_id, profile_id)

    @tool
    def list_runs(offset: int = 0, limit: int = 100) -> dict[str, Any]:
        """List retained runs, including historical manifests imported at startup."""
        return manager.list_runs(offset, limit)

    @tool
    async def start_study(gmat_session: str, spec: StudySpec) -> dict[str, Any]:
        """Freeze a baseline and start cases/grid/optimize. Parameter keys are Object.Field.
        spec: mode, profiles, cases:[{field:value}], grid:{field:[values]},
        variables:[{field,lower,upper,integer}], metrics:[{name,source:runtime|dataset,
        object,field,dataset_id,column,reduce:final|minimum|maximum|mean,
        transform:identity|difference|abs_difference|angular_distance,reference}],
        objective:{metric,direction:minimize|maximize}, constraints:[{metric,op,value,tolerance}],
        max_evaluations=100, timeout=3600, seed=0, inputs:[relative paths].
        """
        return await manager.start_study(gmat_session, spec.model_dump(exclude_none=True))

    @tool
    def get_study(study_id: str) -> dict[str, Any]:
        """Inspect asynchronous study status, budgets and best feasible case."""
        return manager.get_study(study_id)

    @tool
    async def cancel_study(study_id: str) -> dict[str, Any]:
        """Cancel queued/running cases; preserve case artifacts and the baseline."""
        return await manager.cancel_study(study_id)

    @tool
    def list_study_cases(study_id: str, offset: int = 0, limit: int = 100) -> dict[str, Any]:
        """Read a bounded page of study parameters, outcomes and metrics."""
        return manager.list_study_cases(study_id, offset, limit)

    @tool
    def compare_runs(run_ids: list[str]) -> dict[str, Any]:
        """Compare run outcomes and available datasets; engine identities stay separate."""
        return manager.compare_runs(run_ids)

    @tool
    async def list_desktops() -> dict[str, Any]:
        """Discover opted-in local GMAT-Qt instances; authentication tokens are never returned."""
        return await manager.list_desktops()

    @tool
    async def attach_desktop(desktop_id: str, profile_id: str) -> SessionInfo:
        """Attach to one live GMAT-Qt document using its matching installation profile."""
        return SessionInfo.model_validate(await manager.attach_desktop(desktop_id, profile_id))

    @tool
    async def detach_desktop(gmat_session: str) -> dict[str, Any]:
        """Detach without closing GMAT-Qt. An MCP-owned active run receives a normal stop request."""
        if manager.session(gmat_session).backend != "desktop":
            raise GmatError("INVALID_ARGUMENT", "Session is not a desktop attachment")
        return await manager.close_session(gmat_session)

    @tool
    async def build_desktop(gmat_session: str, expected_version: str) -> SessionInfo:
        """Build the current GUI editor explicitly; reject stale versions and pending panel edits."""
        return SessionInfo.model_validate(await manager.build_desktop(gmat_session, expected_version))

    @tool
    async def pause_run(run_id: str) -> dict[str, Any]:
        """Cooperatively pause a desktop run at a native interruption checkpoint."""
        return await manager.control_desktop_run(run_id, "pause")

    @tool
    async def resume_run(run_id: str) -> dict[str, Any]:
        """Resume a paused desktop run."""
        return await manager.control_desktop_run(run_id, "resume")

    @server.resource("gmat://runs/{run_id}/datasets/{dataset_id}")
    def dataset_resource(run_id: str, dataset_id: str) -> str:
        from .results import metadata

        return json.dumps(metadata(Path(manager.get_run(run_id)["directory"]), dataset_id))

    @server.resource("gmat://profiles")
    def profiles_resource() -> str:
        return json.dumps(manager.list_profiles())

    @server.resource("gmat://sessions/{gmat_session}")
    def session_resource(gmat_session: str) -> str:
        return json.dumps(manager.session(gmat_session).describe())

    @server.resource("gmat://runs/{run_id}")
    def run_resource(run_id: str) -> str:
        return json.dumps(manager.get_run(run_id))

    @server.resource("gmat://runs/{run_id}/artifacts/{artifact_id}")
    def artifact_resource(run_id: str, artifact_id: str) -> str:
        return json.dumps(manager.read_artifact(run_id, artifact_id))

    return server
