"""Compare ordinary GPU/CPU OCRT outputs on the same optical data and CPU settings."""
import argparse
import json
import math
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import time


def run(exe, core, scene):
    env = dict(os.environ, OCRT_GPU_STATS="1", OCRT_CORE_ROOT=str(core), OMP_NUM_THREADS="1")
    if "--n-mu" in scene:
        env["OCRT_ADVANCED"] = "1"
    start = time.perf_counter()
    proc = subprocess.run([str(exe), *scene], cwd=core, env=env, capture_output=True, timeout=600)
    elapsed = time.perf_counter() - start
    err = proc.stderr.decode(errors="replace")
    if proc.returncode:
        raise RuntimeError(f"{exe}: {err[-3000:]}")
    row = proc.stdout.decode(errors="replace")
    values = {key: float(value) for key, value in re.findall(
        r"(\b[A-Za-z][\w.+-]*)=([-+\d.]+(?:[eE][-+]?\d+)?|nan|inf)\b", row, re.I)}
    if not {"TOA_rho_I", "TOA_rho_Q", "TOA_rho_U"}.issubset(values):
        raise ValueError("Unrecognized native output")
    match = re.search(r'OCRT_GPU_STATS device="([^"]+)" vector_launches=(\d+) scalar_launches=(\d+)', err)
    return elapsed, values, (dict(device=match[1], vectors=int(match[2]), scalars=int(match[3])) if match else None)


def compare(core, cpu, gpu, large=False, repeats=1):
    geometry = "--sza 40 --vza 30 --raa 90 --pressure 1013.25 --wind-speed 3".split()
    cases = {"rayleigh_555": "--surface black_fresnel_ocean --wavelength 555",
             "aerosol_555": "--surface black_fresnel_ocean --wavelength 555 --mie inputs/M80C.mie --aod-555 0.3",
             "coupled_ocean_443": "--surface ocean --wavelength 443 --water-model ocrt --ocrt-chl 0 --ocrt-tsm 0 --ocrt-adom440 0.1"}
    if large:
        cases = {"aerosol_555_64mu_400levels": cases["aerosol_555"] + " --n-mu 64 --n-layers 400"}
    out = []
    for name, options in cases.items():
        scene = geometry + options.split()
        cpu_times, gpu_times = [], []
        for trial in range(repeats):
            if trial % 2 == 0:
                c, expected, _ = run(cpu, core, scene)
                g, actual, stats = run(gpu, core, scene)
            else:
                g, actual, stats = run(gpu, core, scene)
                c, expected, _ = run(cpu, core, scene)
            cpu_times.append(c)
            gpu_times.append(g)
        if actual.keys() != expected.keys() or not stats or stats["vectors"] + stats["scalars"] == 0:
            raise AssertionError(f"Output keys or GPU dispatch failed: {name}")
        error = {}
        for key, ref in expected.items():
            val = actual[key]
            if math.isnan(ref) and math.isnan(val):
                continue
            if not math.isfinite(val) or not math.isfinite(ref):
                raise AssertionError((name, key, ref, val))
            error[key] = abs(val-ref)
            if not math.isclose(val, ref, rel_tol=1e-8, abs_tol=1e-12):
                raise AssertionError((name, key, ref, val))
        fields = ["TOA_rho_I", "TOA_rho_Q", "TOA_rho_U"]
        out.append(dict(case=name, argv=scene, reference_binary=cpu.name,
                        cpu_s=median(cpu_times), gpu_s=median(gpu_times), cpu_trials_s=cpu_times, gpu_trials_s=gpu_times,
                        gpu_stats=stats, cpu_toa=[expected[f] for f in fields], gpu_toa=[actual[f] for f in fields],
                        maximum_finite_absolute_difference=max(error.values()), parsed_fields=len(expected)))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("--core", "--cpu", "--gpu", "--output"):
        p.add_argument(key, required=True, type=Path)
    p.add_argument("--large", action="store_true", help="Use a 64-stream-per-hemisphere, 400-layer aerosol scene.")
    p.add_argument("--repeats", type=int, default=1)
    a = p.parse_args()
    if a.repeats < 1:
        p.error("--repeats must be positive")
    result = compare(a.core.resolve(), a.cpu.resolve(), a.gpu.resolve(), a.large, a.repeats)
    a.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
