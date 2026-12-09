#!/usr/bin/env python3
"""Run an OCRT hyperspectral angular LUT using isolated native solves.

Example: python run_hyperspectral.py --ocrt-root PATH --exe ENGINE --outdir NEW_PATH
  --start 443 --stop 445 --step 1 -- --surface black --sza 30 ...
Active water inelastic components share their depth-resolved excitation fields
across requested wavelengths and observers. SRF integration is a separate step.
"""
from __future__ import annotations

import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import csv
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time


class RunError(ValueError):
    """An invalid request or incomplete engine result."""


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def wavelength_grid(start: str, stop: str, step: str) -> list[str]:
    try:
        lo, hi, delta = (Decimal(v) for v in (start, stop, step))
        if not all(v.is_finite() for v in (lo, hi, delta)):
            raise RunError("Wavelengths and step must be finite.")
        if not Decimal(330) <= lo < hi <= Decimal(1100):
            raise RunError("Require 330 <= start < stop <= 1100 nm (at least two wavelengths).")
        if not Decimal(0) < delta <= hi - lo:
            raise RunError("Step must be positive and no larger than stop - start.")
        if any(v % Decimal("0.001") for v in (lo, hi, delta)):
            raise RunError("Wavelength precision cannot exceed 0.001 nm (native CSV precision).")
        count = (hi - lo) / delta
        if count != count.to_integral_value():
            raise RunError("Stop must lie exactly on the inclusive start/step grid.")
        return [format((lo + i * delta).normalize(), "f") for i in range(int(count) + 1)]
    except InvalidOperation as exc:
        raise RunError("Invalid decimal wavelength or step.") from exc


def _finite(value, name):
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise RunError(f"{name} requires a finite number.") from exc
    if not math.isfinite(number):
        raise RunError(f"{name} requires a finite number.")
    return number


def validate_engine_args(args: list[str]) -> dict[str, str]:
    forbidden = {"--wavelength", "--vza", "--raa", "--view-as-node", "--lut",
                 "--plan-only",
                 "--lut-output", "--help", "-h", "--version", "--examples",
                 "--ccrr-compare", "--ccrr-output", "--scalar-ff-iop"}
    options = {}
    for i, token in enumerate(args):
        if not token.startswith("-") or token[1:2].isdigit():
            continue
        name = token.split("=", 1)[0]
        if (name in forbidden or name.startswith(("--batch", "--output", "--inelastic"))):
            raise RunError(f"{name} conflicts with hyperspectral angular LUT mode.")
        if "=" in token or not token.startswith("--"):
            raise RunError(f"Use native '--option value' syntax, not {token!r}.")
        if name in options:
            raise RunError(f"Duplicate engine option: {name}")
        options[name] = args[i + 1] if i + 1 < len(args) else ""
    if "--sza" not in options or "--surface" not in options:
        raise RunError("Supply --sza and --surface in the engine arguments after '--'.")
    if not 0 <= _finite(options["--sza"], "--sza") < 90:
        raise RunError("--sza must be in [0, 90) degrees.")
    if options["--surface"] not in {"black", "flat", "black_fresnel_ocean", "ocean"}:
        raise RunError("Unsupported --surface for hyperspectral mode.")
    if options["--surface"] in {"flat", "black_fresnel_ocean", "ocean"}:
        if "--wind-speed" not in options or _finite(options["--wind-speed"], "--wind-speed") < 0:
            raise RunError("Ocean/Fresnel surfaces require explicit nonnegative --wind-speed.")
    for canonical, alias in (("--lut-vza-step", "--vza-gap"), ("--lut-raa-step", "--raa-gap")):
        if canonical in options and alias in options:
            raise RunError(f"Specify only one of {canonical} and {alias}.")
    expected_geometry(options)  # Validate before creating any outputs.
    return options


def expected_geometry(options):
    vstep = _finite(options.get("--lut-vza-step", options.get("--vza-gap", "2.5")), "VZA step")
    rstep = _finite(options.get("--lut-raa-step", options.get("--raa-gap", "2.5")), "RAA step")
    vmax = _finite(options.get("--lut-vza-max", "85"), "VZA maximum")
    if not (0 < vstep <= 90 and 0 < rstep <= 180 and 0 < vmax < 90):
        raise RunError("Invalid angular grid: VZA step (0,90], RAA step (0,180], VZA maximum (0,90).")
    ocean = options["--surface"] == "ocean"
    nv = math.floor(vmax / vstep + (1e-9 if ocean else 0)) + 1
    nr = math.floor(360 / rstep + (0.5 if ocean else 0))
    if nv > 512 or nr > 512:
        raise RunError("This driver supports at most 512 points on each angular axis.")
    sza = round(float(options["--sza"]), 6)
    return [(sza, round(i * vstep, 6), round(j * rstep, 6))
            for i in range(nv) for j in range(nr)]


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_identity(root):
    files = sorted(p for p in (root / "src").rglob("*") if p.is_file() and p.suffix in {".c", ".h"})
    if not files:
        raise RunError(f"No C sources found under {root / 'src'}.")
    records = {p.relative_to(root).as_posix(): sha256_file(p) for p in files}
    digest = hashlib.sha256(json.dumps(records, sort_keys=True).encode("utf-8")).hexdigest()
    return {"sha256": digest, "files": records,
            "note": "Source snapshot identity; this does not prove the binary was built from it."}


def validate_csv(path: Path, wavelength: str, reference_header=None, reference_geometry=None,
                 expected_surface=None):
    geometry = []
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        header = reader.fieldnames
        required = {"wavelength_nm", "sza_deg", "vza_deg", "raa_deg"}
        if not header or len(set(header)) != len(header) or not required.issubset(header):
            raise RunError(f"Invalid native LUT header: {path.name}")
        if expected_surface is not None and ((expected_surface == "ocean") != ("case_kind" in header)):
            raise RunError(f"CSV does not match requested surface {expected_surface}: {path.name}")
        signals = ({"Rrs_I", "Rrs_Q", "Rrs_U", "rrs_I", "rrs_Q", "rrs_U",
                    "TOA_rho_I", "TOA_rho_Q", "TOA_rho_U", "water_converged"}
                   if "case_kind" in header else {"rho_I", "rho_Q", "rho_U"})
        if not signals.issubset(header):
            raise RunError(f"Missing radiometric fields in native LUT: {path.name}")
        if reference_header is not None and header != reference_header:
            raise RunError(f"CSV schema changed at {wavelength} nm.")
        for row_number, row in enumerate(reader, 2):
            if None in row or any(value is None or value == "" for value in row.values()):
                raise RunError(f"Incomplete CSV row {row_number}: {path.name}")
            values = {key: _finite(value, f"{path.name}:{row_number}:{key}")
                      for key, value in row.items() if key != "case_kind"}
            if "case_kind" in row and row["case_kind"] != "ocean_rrs_grid":
                raise RunError(f"Unexpected case_kind at {path.name}:{row_number}.")
            if abs(values["wavelength_nm"] - float(wavelength)) > 1e-7:
                raise RunError(f"Wrong wavelength at {path.name}:{row_number}.")
            if "water_converged" in values and values["water_converged"] != 1:
                raise RunError(f"Water solve did not converge at {path.name}:{row_number}.")
            geometry.append(tuple(round(values[key], 6) for key in ("sza_deg", "vza_deg", "raa_deg")))
    if not geometry or len(set(geometry)) != len(geometry):
        raise RunError(f"Empty or duplicate angular grid in {path.name}.")
    if reference_geometry is not None and geometry != reference_geometry:
        raise RunError(f"Incomplete or inconsistent angular grid at {wavelength} nm.")
    return header, geometry, len(geometry)


def save_manifest(outdir, manifest):
    temporary = outdir / "manifest.json.tmp"
    temporary.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    temporary.replace(outdir / "manifest.json")


def parser():
    result = argparse.ArgumentParser(description=__doc__, allow_abbrev=False,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    result.add_argument("--ocrt-root", required=True, type=Path, help="OCRT_C directory containing src/ and inputs/.")
    result.add_argument("--exe", required=True, type=Path, help="Engine path; relative paths are resolved under --ocrt-root.")
    result.add_argument("--outdir", required=True, type=Path, help="New output directory (must not already exist).")
    result.add_argument("--start", required=True, help="Inclusive first wavelength, nm.")
    result.add_argument("--stop", required=True, help="Inclusive final wavelength, nm.")
    result.add_argument("--step", required=True, help="Uniform wavelength step, nm.")
    result.add_argument("--oxygen-band-layers", type=int, metavar="COUNT",
                        help="Elastic runs: set atmospheric layers at 684-698 and 748-781 nm when O2 is active. "
                             "An explicit native --n-layers takes precedence.")
    result.add_argument("--threads", type=int, default=1, help="OpenMP threads per native solve (default: 1).")
    result.add_argument("--workers", type=int, default=1,
                        help="Concurrent independent C processes (default: 1); total CPU threads = workers x threads.")
    result.add_argument("--raa-max", type=float,
                        help="Keep RAA 0..this value in the combined CSV; raw native LUTs retain the full RAA grid.")
    result.add_argument("--timeout", type=float, default=3600, help="Seconds allowed per wavelength (default: 3600).")
    result.add_argument("--plan-only", action="store_true", help="Print plan; do not run the engine or create outputs.")
    result.add_argument("--inelastic", choices=["none", "raman", "chl", "cdom", "all"], default="none",
                        help="Select a water inelastic component, or all three. --plan-only previews required wavelengths.")
    result.add_argument("--inelastic-toa", action="store_true",
                        help="Propagate generated water radiance through the coupled atmosphere to TOA and report its surface return.")
    result.add_argument("--chl-yield", type=float, help="Constant chlorophyll fluorescence yield (default model: Morrison).")
    result.add_argument("--inelastic-depth", type=float, help="Black-bottom source column depth in metres (default: 30).")
    result.add_argument("engine_args", nargs=argparse.REMAINDER, help="Native engine scene options after '--'.")
    return result


def inelastic_spectral_plan(wavelengths, process, root=None):
    """Spectral dependencies only. The same six values are compiled into the C interface."""
    limits_file = (root or Path(__file__).resolve().parents[1]) / "src" / "rt_inelastic_plan_limits.inc"
    cdom_lo, cdom_hi, chl_lo, chl_hi, shift_lo, shift_hi = limits_file.read_text("ascii").strip().split(",")
    output = list(map(float, wavelengths))
    intervals = set()
    if process in ("cdom", "all"):
        intervals.add((int(cdom_lo), int(cdom_hi)))
    if process in ("chl", "all"):
        intervals.add((int(chl_lo), int(chl_hi)))
    if process in ("raman", "all"):
        low, high = float(shift_lo), float(shift_hi)
        for nm in output:
            first = math.floor(1 / (1 / nm + high / 1e7))
            last = math.ceil(1 / (1 / nm + low / 1e7))
            intervals.add((first, last))
    excitation = {nm for first, last in intervals for nm in range(first, last + 1)}
    requested = set(output)
    return {"status": "planned", "rt_executed": False, "input_coverage": "unchecked",
            "inelastic": process, "excitation_step_nm": 1, "output_nm": output,
            "excitation_nm": sorted(excitation), "additional_nm": sorted(excitation - requested),
            "elastic_solve_nm": sorted(excitation | requested)}


def excitation_bands_text(nodes):
    bands = []
    for nm in nodes:
        if bands and nm == bands[-1][1] + 1:
            bands[-1][1] = nm
        else:
            bands.append([nm, nm])
    return ", ".join(str(lo) if lo == hi else f"{lo}-{hi}" for lo, hi in bands)


def prepare(args):
    wavelengths = wavelength_grid(args.start, args.stop, args.step)
    if args.oxygen_band_layers is not None:
        if args.inelastic != "none":
            raise RunError("--oxygen-band-layers applies only to elastic runs.")
        if not 2 <= args.oxygen_band_layers < 2147483647:
            raise RunError("--oxygen-band-layers requires a native layer count of at least 2.")
    if args.threads < 1 or args.workers < 1 or not math.isfinite(args.timeout) or args.timeout <= 0:
        raise RunError("--threads and --workers must be positive; --timeout must be finite and positive.")
    if args.raa_max is not None and not (math.isfinite(args.raa_max) and 0 <= args.raa_max <= 360):
        raise RunError("--raa-max must be finite and in [0, 360] degrees.")
    engine_args = list(args.engine_args)
    if not engine_args or engine_args[0] != "--":
        raise RunError("Separate native engine options with '--'.")
    engine_args.pop(0)
    if args.inelastic == "none" and (args.chl_yield is not None or args.inelastic_depth is not None):
        raise RunError("--chl-yield and --inelastic-depth require an active inelastic component.")
    if args.inelastic_toa and args.inelastic == "none":
        raise RunError("--inelastic-toa requires an active --inelastic component.")
    if args.chl_yield is not None and (args.inelastic not in ("chl","all") or not 0 <= args.chl_yield <= 1):
        raise RunError("--chl-yield requires chl or all and a yield in [0,1].")
    if args.inelastic_depth is not None and (not math.isfinite(args.inelastic_depth) or args.inelastic_depth <= 0):
        raise RunError("--inelastic-depth must be finite and positive.")
    options = validate_engine_args(engine_args)
    geometry = expected_geometry(options)
    selected_count = sum(args.raa_max is None or row[2] <= args.raa_max + 1e-9 for row in geometry)
    root, outdir = args.ocrt_root.resolve(), args.outdir.resolve()
    if outdir.exists():
        raise RunError(f"Output directory already exists; choose a new path: {outdir}")
    if not root.is_dir() or not (root / "inputs").is_dir():
        raise RunError(f"OCRT root must contain src/ and inputs/: {root}")
    exe = args.exe
    exe = exe.resolve() if exe.is_absolute() else (root / exe).resolve()
    if not exe.is_file():
        raise RunError(f"Engine does not exist: {exe}")
    if args.inelastic != "none":
        plan = inelastic_spectral_plan(wavelengths, args.inelastic, root if (root/"src/rt_inelastic_plan_limits.inc").is_file() else None)
        if args.inelastic_toa:
            plan["inelastic_toa"]=True
        print(f"[OCRT] 비탄성 산란({args.inelastic}) 선택으로 필수 여기 파장의 1 nm 탄성 시뮬레이션을 자동 활성화합니다.\n"
              f"[OCRT] 필수 여기 대역 {excitation_bands_text(plan['excitation_nm'])} nm. "
              f"출력 {len(wavelengths)}개, 여기 {len(plan['excitation_nm'])}개, "
              f"추가 {len(plan['additional_nm'])}개, 중복 제거 후 총 {len(plan['elastic_solve_nm'])}개.",
              file=sys.stderr)
        if args.plan_only:
            return plan, None, options
        if options.get("--surface") != "ocean" or options.get("--water-model") != "ocrt":
            raise RunError("Active water inelastic transport requires --surface ocean --water-model ocrt.")
        env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OMP_DYNAMIC="FALSE")
        plan.update(physics="first_event_water_inelastic",cwd=str(root),outdir=str(outdir),
                    engine={"path":str(exe),"sha256":sha256_file(exe)},source=source_identity(root),
                    created_utc=utc_now(),engine_args=engine_args)
        return plan, env, options
    env = os.environ.copy()
    for name in ("OCRT_NATIVE_COUPLED_LUT_OFF", "OCRT_GRID_VIEW_INTERP"):
        if name in env:
            raise RunError(f"Unset {name}: native angular LUT execution is required.")
    if env.get("OCRT_ALLOW_LEGACY_CELL_REPLAY", "0") not in {"", "0"}:
        raise RunError("Unset OCRT_ALLOW_LEGACY_CELL_REPLAY: per-angle replay is prohibited.")
    env["OMP_NUM_THREADS"] = str(args.threads)
    env["OMP_DYNAMIC"] = "FALSE"
    refine_oxygen = (args.oxygen_band_layers is not None and "--n-layers" not in options
                     and _finite(options.get("--gas-column-o2", "-1"), "O2 column") != 0)
    jobs = []
    for index, wavelength in enumerate(wavelengths):
        stem = f"{index:06d}_{wavelength.replace('.', 'p')}nm"
        csv_path = outdir / "wavelengths" / (stem + ".csv")
        layers = []
        nm = float(wavelength)
        if refine_oxygen and (684 <= nm <= 698 or 748 <= nm <= 781):
            layers = ["--n-layers", str(args.oxygen_band_layers)]
        jobs.append({"wavelength_nm": wavelength, "status": "planned", "csv": str(csv_path),
                     "stdout_log": str(outdir / "logs" / (stem + ".stdout.log")),
                     "stderr_log": str(outdir / "logs" / (stem + ".stderr.log")),
                     "argv": [str(exe), *engine_args, *layers, "--wavelength", wavelength,
                              "--output-full-grid", str(csv_path)]})
        if layers:
            jobs[-1]["environment_overrides"] = {"OCRT_ADVANCED": "1"}
    manifest = {"schema_version": 1, "mode": "hyperspectral_angular_lut", "physics": "elastic",
                "inelastic": "none", "srf_applied": False, "internal_excitation_lut": False,
                "status": "planned", "created_utc": utc_now(), "cwd": str(root), "outdir": str(outdir),
                "wavelengths_nm": wavelengths, "step_nm": args.step, "threads_per_solve": args.threads,
                "workers": args.workers, "maximum_cpu_threads": args.workers * args.threads,
                "raa_max_selected": args.raa_max, "native_rows_per_wavelength": len(geometry),
                "selected_rows_per_wavelength": selected_count,
                "progress_event_log": "events.jsonl",
                "progress_note": "While running, events.jsonl and progress.json record current status; the full manifest is checkpointed at start and finish.",
                "timeout_seconds": args.timeout, "engine": {"path": str(exe), "sha256": sha256_file(exe),
                "version": None, "version_query_status": "not_run"}, "source": source_identity(root),
                "environment": {key: value for key, value in env.items()
                                if key.startswith(("OCRT_", "OMP_"))},
                "scientific_validation": "not_established_by_this_driver", "jobs": jobs}
    return manifest, env, options


def _run_job(job, root, env, timeout, geometry, surface, selected_count):
    """One worker owns only its process/output files, never the shared manifest."""
    result = {"status": "running", "started_utc": utc_now()}
    started = time.monotonic()
    try:
        with open(job["stdout_log"], "wb") as stdout, open(job["stderr_log"], "wb") as stderr:
            if "environment_overrides" in job:
                env = {**env, **job["environment_overrides"]}
            completed = subprocess.run(job["argv"], cwd=root, env=env, stdout=stdout, stderr=stderr,
                                       timeout=timeout, check=False)
        result["returncode"] = completed.returncode
        if completed.returncode != 0:
            raise RunError(f"Engine failed at {job['wavelength_nm']} nm (return code {completed.returncode}).")
        header, _, count = validate_csv(Path(job["csv"]), job["wavelength_nm"], None, geometry,
                                       expected_surface=surface)
        result.update(status="complete", rows=count, native_rows=count, selected_rows=selected_count,
                      sha256=sha256_file(job["csv"]), _header=header)
    except Exception as exc:
        result.update(status="failed", error=f"{type(exc).__name__}: {exc}")
    result.update(elapsed_seconds=time.monotonic() - started, finished_utc=utc_now())
    return result


def _run_jobs(args, manifest, env, options, outdir, root):
    """Bounded submission; only the caller thread updates manifest/progress."""
    jobs = manifest["jobs"]
    geometry = expected_geometry(options)
    next_index, completed_count = 0, 0
    counts = {"complete": 0, "failed": 0, "cancelled": 0}
    header, first_error, interrupted = None, None, False
    active = {}
    last_progress = 0.0

    with (outdir / "events.jsonl").open("x", encoding="utf-8") as events:
        def record(index, update):
            jobs[index].update(update)
            events.write(json.dumps({"job_index": index, "wavelength_nm": jobs[index]["wavelength_nm"],
                                     **update}, ensure_ascii=False) + "\n")
            events.flush()

        def progress(force=False):
            nonlocal last_progress
            now = time.monotonic()
            if not force and now - last_progress < 2:
                return
            temporary = outdir / "progress.json.tmp"
            temporary.write_text(json.dumps({"updated_utc": utc_now(), "jobs_total": len(jobs),
                                             "submitted": next_index, "finished": completed_count,
                                             "running": len(active), **counts,
                                             "stopping_after_error": first_error}, indent=2) + "\n",
                                 encoding="utf-8")
            temporary.replace(outdir / "progress.json")
            last_progress = now

        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            def fill_slots():
                nonlocal next_index
                while first_error is None and next_index < len(jobs) and len(active) < args.workers:
                    index = next_index
                    next_index += 1
                    record(index, {"status": "running", "submitted_utc": utc_now()})
                    future = executor.submit(_run_job, dict(jobs[index]), root, env, args.timeout,
                                             geometry, options["--surface"],
                                             manifest["selected_rows_per_wavelength"])
                    active[future] = index

            fill_slots()
            progress(force=True)
            while active:
                try:
                    done, _ = wait(active, timeout=1, return_when=FIRST_COMPLETED)
                    for future in done:
                        index = active.pop(future)
                        if future.cancelled():
                            result = {"status": "cancelled", "finished_utc": utc_now()}
                        else:
                            result = future.result()
                            candidate_header = result.pop("_header", None)
                            if result["status"] == "complete":
                                if header is None:
                                    header = candidate_header
                                elif header != candidate_header:
                                    result.update(status="failed", error=f"CSV schema changed at {jobs[index]['wavelength_nm']} nm.")
                        if result["status"] == "failed" and first_error is None:
                            first_error = result["error"]
                        record(index, result)
                        counts[result["status"]] += 1
                        completed_count += 1
                        print(f"[{completed_count}/{len(jobs)}] {jobs[index]['wavelength_nm']} nm: "
                              f"{result['status']} ({result.get('native_rows', 0)} native / "
                              f"{result.get('selected_rows', 0)} selected rows)", flush=True)
                    if first_error is not None:
                        for future in active:
                            future.cancel()
                    else:
                        fill_slots()
                    progress()
                except KeyboardInterrupt:
                    interrupted = True
                    first_error = first_error or "Interrupted by user; waiting for timeout-bounded active processes."
                    for future in active:
                        future.cancel()
            progress(force=True)
        if first_error is not None:
            for index in range(next_index, len(jobs)):
                jobs[index]["status"] = "not_run"
            events.write(json.dumps({"event": "submission_stopped", "not_run": len(jobs) - next_index,
                                     "error": first_error, "utc": utc_now()}) + "\n")
            events.flush()
            if interrupted:
                raise KeyboardInterrupt
            raise RunError(first_error)
    return header


def execute(args, manifest, env, options):
    outdir, root = Path(manifest["outdir"]), Path(manifest["cwd"])
    outdir.mkdir(parents=True, exist_ok=False)
    manifest["status"] = "running"
    save_manifest(outdir, manifest)
    try:
        (outdir / "wavelengths").mkdir()
        (outdir / "logs").mkdir()
        version = subprocess.run([manifest["engine"]["path"], "--version"], cwd=root, env=env,
                                 capture_output=True, timeout=30, check=False)
        manifest["engine"]["version"] = version.stdout.decode("utf-8", errors="replace").strip()
        manifest["engine"]["version_query_status"] = "complete" if version.returncode == 0 else "failed"
        manifest["engine"]["version_stderr"] = version.stderr.decode("utf-8", errors="replace").strip()
        if version.returncode != 0:
            raise RunError(f"Engine --version failed with return code {version.returncode}.")
        save_manifest(outdir, manifest)
        header = _run_jobs(args, manifest, env, options, outdir, root)
        partial = outdir / "spectral_lut.partial.csv"
        total_rows = 0
        raa_column = header.index("raa_deg")
        with partial.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(header)
            for job in manifest["jobs"]:
                if sha256_file(job["csv"]) != job["sha256"]:
                    raise RunError(f"Wavelength output changed before combination: {job['csv']}")
                with open(job["csv"], encoding="utf-8-sig", newline="") as source:
                    reader = csv.reader(source)
                    next(reader)
                    for row in reader:
                        if args.raa_max is not None and float(row[raa_column]) > args.raa_max + 1e-9:
                            continue
                        writer.writerow(row)
                        total_rows += 1
        final = outdir / "spectral_lut.csv"
        partial.rename(final)
        manifest.update(status="complete", finished_utc=utc_now(), combined_csv=str(final),
                        combined_sha256=sha256_file(final), total_rows=total_rows,
                        native_total_rows=sum(job["native_rows"] for job in manifest["jobs"]),
                        selected_total_rows=total_rows)
        save_manifest(outdir, manifest)
        return 0
    except (OSError, RunError, UnicodeError, csv.Error, subprocess.TimeoutExpired, KeyboardInterrupt) as exc:
        message = "Interrupted by user." if isinstance(exc, KeyboardInterrupt) else str(exc)
        manifest.update(status="failed", error=message, finished_utc=utc_now())
        save_manifest(outdir, manifest)
        print(f"error: {message}\nFailure details: {outdir / 'manifest.json'}", file=sys.stderr)
        return 130 if isinstance(exc, KeyboardInterrupt) else 1


def execute_inelastic(args, manifest, env, options):
    """Write water-leaving spectra as complete native point observations in angular-grid order."""
    from run_inelastic import compute
    root, outdir = Path(manifest["cwd"]), Path(manifest["outdir"])
    geometry = [(vza,raa) for _,vza,raa in expected_geometry(options)
                if args.raa_max is None or raa <= args.raa_max + 1e-9]
    scene = list(manifest["engine_args"])
    for flag in ("--lut-vza-step","--lut-raa-step","--lut-vza-max","--vza-gap","--raa-gap"):
        if flag in scene:
            at=scene.index(flag)
            del scene[at:at+2]
    outdir.mkdir(parents=True,exist_ok=False)
    manifest["status"]="running"
    save_manifest(outdir,manifest)
    partial=outdir/"spectral_lut.partial.csv"
    try:
        with partial.open("x",encoding="utf8",newline="") as f:
            writer=None
            count=0
            def output(row):
                nonlocal writer,count
                if writer is None:
                    writer=csv.DictWriter(f,fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                count+=1
            _,diagnostics=compute(root,Path(manifest["engine"]["path"]),scene,args.inelastic,
                                  manifest["output_nm"],geometry,workers=args.workers,timeout=args.timeout,
                                  constant_yield=args.chl_yield,depth=args.inelastic_depth,env=env,consume=output,
                                  toa=args.inelastic_toa)
        if count != len(geometry)*len(manifest["output_nm"]):
            raise RunError("Inelastic spectral grid is incomplete")
        final=outdir/"spectral_lut.csv"
        partial.rename(final)
        manifest.update(status="complete",rt_executed=True,input_coverage="checked",finished_utc=utc_now(),
                        combined_csv=str(final),combined_sha256=sha256_file(final),
                        total_rows=count,diagnostics=diagnostics)
        save_manifest(outdir,manifest)
        return 0
    except (ImportError,OSError,ValueError,RuntimeError,ArithmeticError,KeyboardInterrupt,subprocess.TimeoutExpired) as exc:
        msg="Interrupted by user." if isinstance(exc,KeyboardInterrupt) else str(exc)
        manifest.update(status="failed",error=msg,finished_utc=utc_now())
        save_manifest(outdir,manifest)
        print(f"error: {msg}",file=sys.stderr)
        return 130 if isinstance(exc,KeyboardInterrupt) else 1


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        manifest, env, options = prepare(args)
        if args.plan_only:
            print(json.dumps(manifest, indent=2, ensure_ascii=False))
            return 0
        if args.inelastic != "none":
            return execute_inelastic(args,manifest,env,options)
        return execute(args, manifest, env, options)
    except (OSError, RunError, InvalidOperation) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
