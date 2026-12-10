"""Compare public native CPU output against the Python-driven GPU build on matched scenes."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import ocrt_native


GEOMETRY = ["--sza", "40", "--vza", "30", "--raa", "90", "--pressure", "1013.25"]
WATER = ["--surface", "ocean", "--water-model", "ocrt", "--ocrt-chl", "1", "--ocrt-tsm", "0.1",
         "--ocrt-adom440", "0.05", "--water-temperature", "20", "--wind-speed", "3"]
# An optically shallow column and a small, explicitly matched quadrature make this parity test repeatable.
WATER_GRID = ["--n-mu", "8", "--n-layers", "12", "--n-mu-water", "16", "--water-m-max", "2",
              "--debug-water-n-layers", "12", "--ocrt-mie-truncation", "--gas-column-o2", "0"]
MODES = ("atmosphere", "fresnel", "ocean", "raman", "cdom", "chl", "all")
OPTICS = ("Lu_air", "Lu_water", "elastic_rrs", "delta_rrs", "total_rrs",
          "Lu_coupled_air", "Ltoa_elastic", "Ltoa_inelastic", "Ltoa_total", "coupled_rrs")


def scene(mode):
    if mode == "raman_330":
        return ["--surface", "ocean", "--water-model", "ocrt", "--ocrt-chl", "10", "--ocrt-tsm", "1",
                "--ocrt-tsm-species", "red_clay", "--ocrt-adom440", "0.05", "--water-temperature", "20",
                "--water-salinity", "38.4", "--wind-speed", "3", *GEOMETRY, "--aod-555", "0",
                "--debug-water-max-depth", "30", "--debug-water-tau-max-target", "256",
                "--debug-water-max-tau", "256", "--debug-water-n-layers", "120", "--n-mu-water", "48",
                "--water-m-max", "6", "--debug-water-max-orders", "600", "--ocrt-mie-truncation",
                "--wavelength", "330", "--inelastic", "raman", "--inelastic-toa"]
    if mode == "atmosphere":
        return ["--surface", "black", "--wavelength", "555", *GEOMETRY]
    if mode == "fresnel":
        return ["--surface", "black_fresnel_ocean", "--wind-speed", "4", "--wavelength", "761", *GEOMETRY]
    args = [*WATER, *GEOMETRY, "--wavelength", "680", *WATER_GRID]
    if mode != "ocean":
        args += ["--inelastic", mode, "--inelastic-toa", "--inelastic-depth", "2"]
    return args


def measured(mode, raw):
    if mode in ("atmosphere", "fresnel", "ocean"):
        hits = re.findall(r"\b([A-Za-z][A-Za-z_0-9]*)=([-+\d.eE]+)", raw)
        values = dict(hits)
        if values.get("conv") != "1":
            raise ValueError("Native SOS did not converge")
        names = ["TOA_rho"]
        if mode == "ocean":
            names.extend(["Rrs0plus", "TOA_rho_water_total"])
        return {f"{s}_{k}": float(values[f"{s}_{k}"]) for s in names for k in "IQU"}
    result = json.loads(raw)
    expected = "raman" if mode == "raman_330" else mode
    if result["mode"] != expected or result["converged"] != 1 or result["diagnostics"]["inelastic_toa"] is not True:
        raise ValueError("Inelastic dispatch or convergence failure")
    fields = {f"{s}_{k}": float(result[f"{s}_{k}"]) for s in OPTICS for k in "IQU"}
    fields.update({s: float(result[s]) for s in ("Ed_air", "Ed_direct", "Ed_diffuse", "Ed_return_air", "Ed_coupled_air")})
    return fields


def collect(args):
    core = args.core.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", OCRT_PYTHON=sys.executable, OCRT_INELASTIC_WORKERS=str(args.workers),
               OCRT_WATER_VALUE_NPHI="360", OCRT_ADVANCED="1", OCRT_DEBUG="1", PYTHONDONTWRITEBYTECODE="1")
    bindir = (args.bin_dir or core / ("build" if args.backend == "cpu" else "build/gpu")).resolve()
    exe = bindir / ("ocrt.exe" if os.name == "nt" else "ocrt")
    for mode in args.cases:
        if mode == "raman_330":
            env.pop("OCRT_WATER_VALUE_NPHI", None)
        else:
            env["OCRT_WATER_VALUE_NPHI"] = "360"
        if args.backend == "gpu":
            tracedir = out / f"trace_{mode}"
            tracedir.mkdir()
            env["OCRT_GPU_TRACE_DIR"] = str(tracedir)
        start = time.perf_counter()
        options = dict(cwd=core, env=env, capture_output=True)
        if args.backend == "cpu":
            result = subprocess.run([str(exe), *scene(mode)], **options)
        else:
            result = ocrt_native.run(scene(mode), backend="gpu", core=core, bin_dir=bindir, **options)
        elapsed = time.perf_counter() - start
        if result.returncode:
            raise RuntimeError(result.stderr.decode("utf-8", "replace")[-4500:])
        stdout = result.stdout.decode("utf-8")
        data = measured(mode, stdout)
        if not all(map(math.isfinite, data.values())):
            raise ValueError(f"Nonfinite observation in {mode}")
        record = dict(case=mode, backend=args.backend, args=scene(mode), workers=args.workers,
                      water_azimuth=int(env.get("OCRT_WATER_VALUE_NPHI", "9600")), seconds=elapsed, data=data,
                      binary_sha256=hashlib.sha256(exe.read_bytes()).hexdigest())
        if mode not in ("atmosphere", "fresnel", "ocean"):
            diag = json.loads(stdout)["diagnostics"]
            record["excitation_nm"] = diag["excitation_nm"]
            record["max_excitation_residual"] = diag["max_excitation_residual"]
            worker = exe.with_name("ocrt_inelastic_rt" + exe.suffix)
            record["worker_sha256"] = hashlib.sha256(worker.read_bytes()).hexdigest()
        if args.backend == "gpu":
            traces = [json.loads(path.read_text(encoding="utf-8")) for path in tracedir.glob("*.json")]
            launches = sum(t["vector_launches"] + t["scalar_launches"] for t in traces)
            if not launches:
                raise ValueError(f"No CUDA execution traces for {mode}")
            record["traces"] = len(traces)
            record["cuda_launches"] = launches
            record["devices"] = sorted({t["device"] for t in traces})
        (out / f"{mode}.json").write_text(json.dumps(record, indent=2, allow_nan=False), encoding="utf-8")
        print(f"{mode}: {elapsed:.3f}s", flush=True)


def compare(args):
    verdict = {}
    for mode in args.cases:
        a, b = (json.loads((path / f"{mode}.json").read_text(encoding="utf-8")) for path in (args.cpu, args.gpu))
        if (a["args"] != b["args"] or a["water_azimuth"] != b["water_azimuth"]
                or a.get("excitation_nm") != b.get("excitation_nm")):
            raise ValueError(f"Different inputs for {mode}")
        err = {k: abs(b["data"][k] - v) for k, v in a["data"].items()}
        mismatched = [k for k, v in a["data"].items() if not math.isclose(
            b["data"][k], v, rel_tol=args.rtol, abs_tol=args.atol)]
        verdict[mode] = dict(max_absolute=max(err.values()), mismatched=mismatched, fields=len(err),
                             cpu_seconds=a["seconds"], gpu_seconds=b["seconds"])
    print(json.dumps(verdict, indent=2))
    return int(any(row["mismatched"] for row in verdict.values()))


def excitation(args):
    """Compare the depth-, angle- and polarization-resolved fields consumed by the three source models."""
    import numpy as np
    core = args.core.resolve()
    sys.path[:0] = [str(core / "scripts"), str(core.parent / "OCRT_Inelastic")]
    from inelastic_fields import load_native, raman_tensor
    solar = np.loadtxt(core.parent / "OCRT_Inelastic/data/solar/f0_tsis_1nm.txt", encoding="utf-8")
    wave = 555
    f0 = float(np.interp(wave, *solar.T))
    fields = []
    worker = "ocrt_inelastic_rt" + (".exe" if os.name == "nt" else "")
    env = dict(os.environ, OCRT_ADVANCED="1", OCRT_DEBUG="1", OCRT_WATER_VALUE_NPHI="360",
               OCRT_INELASTIC_DEPTH_M="2", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    with tempfile.TemporaryDirectory() as tmp:
        for folder in (core / "build", args.gpu_dir.resolve()):
            path = Path(tmp) / "field.bin"
            proc = subprocess.run([str(folder / worker), *WATER, *GEOMETRY, *WATER_GRID,
                                   "--wavelength", str(wave), "--review-excitation-f0", str(f0),
                                   "--review-excitation-out", str(path)], cwd=core, env=env, capture_output=True)
            if proc.returncode:
                raise RuntimeError(proc.stderr.decode("utf-8","replace")[-4500:])
            field = load_native(path)
            field["raman_tensor"] = raman_tensor(field)
            fields.append(field)
            path.unlink()
    keys = ("depth_m", "mu_abs", "mu_weight", "beam_stokes_W_m2_nm", "sky_top_fourier",
            "scattered_fourier", "raman_tensor", "Ed_W_m2_nm", "Eu_W_m2_nm", "E0_W_m2_nm",
            "a_chl_m1", "a_cdom_m1")
    errors = {}
    for key in keys:
        a, b = (np.asarray(f[key]) for f in fields)
        if a.shape != b.shape:
            raise ValueError(f"Different field dimensions for {key}")
        errors[key] = dict(shape=list(a.shape), max_abs=float(np.max(np.abs(a - b))),
                           passed=bool(np.allclose(a, b, rtol=2e-8, atol=2e-12)))
    print(json.dumps(dict(wavelength_nm=wave, f0=f0, source_depth_m=2, fields=errors), indent=2))
    return int(any(not entry["passed"] for entry in errors.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="action", required=True)
    sample = subs.add_parser("collect")
    sample.add_argument("--backend", choices=("cpu", "gpu"), required=True)
    sample.add_argument("--core", type=Path, required=True)
    sample.add_argument("--bin-dir", type=Path)
    sample.add_argument("--out", type=Path, required=True)
    sample.add_argument("--workers", type=int, default=4)
    diff = subs.add_parser("compare")
    diff.add_argument("--cpu", type=Path, required=True)
    diff.add_argument("--gpu", type=Path, required=True)
    diff.add_argument("--rtol", type=float, default=2e-8)
    diff.add_argument("--atol", type=float, default=2e-12)
    field = subs.add_parser("excitation")
    field.add_argument("--core", type=Path, required=True)
    field.add_argument("--gpu-dir", type=Path, required=True)
    for sub in (sample, diff):
        sub.add_argument("--cases", nargs="+", choices=(*MODES, "raman_330"), default=MODES)
    args = parser.parse_args()
    if args.action == "compare":
        return compare(args)
    if args.action == "excitation":
        return excitation(args)
    collect(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
