"""Build a 350-1100 nm Rayleigh LUT over a black Fresnel ocean with O3 and H2O off."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


def main():
    project = Path(__file__).resolve().parents[3]
    core = project / "code" / "OCRT_C"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true", help="Compute the LUT (default: preview only).")
    parser.add_argument("--gas-free", action="store_true",
                        help="Set all six gas columns to zero to reproduce the original R38 example.")
    parser.add_argument("--mean-cross-sections", action="store_true",
                        help="Produce only the original native 1 nm mean-cross-section LUT.")
    parser.add_argument("--reuse-mean-dir", type=Path,
                        help="Reuse the checked native baseline in this directory for resolved O2.")
    parser.add_argument("--band-worker", type=Path,
                        help="Rayleigh band worker executable, absolute or relative to code/OCRT_C.")
    parser.add_argument("--groups", type=int, default=64, help="Maximum O2 profile groups per 0.25 nm.")
    parser.add_argument("--band-layers", type=int, default=3200, help="Atmospheric layers per resolved O2 solve.")
    parser.add_argument("--outdir", type=Path,
                        help="New result directory. Relative paths start at the current directory.")
    parser.add_argument("--workers", type=int, default=4, help="Concurrent wavelengths (default: 4).")
    parser.add_argument("--exe", type=Path,
                        default=Path("build") / ("ocrt_x86-64-v3.exe" if os.name == "nt" else "ocrt"),
                        help="OCRT executable, absolute or relative to code/OCRT_C.")
    args = parser.parse_args()

    resolved = not (args.gas_free or args.mean_cross_sections)
    if (args.reuse_mean_dir or args.band_worker) and not resolved:
        parser.error("--reuse-mean-dir and --band-worker apply to resolved O2 only.")
    if args.workers < 1 or not 1 <= args.groups <= 128 or args.band_layers < 2:
        parser.error("Use positive workers, 1-128 groups and at least two band layers.")
    if args.outdir is None:
        directory = "rayleigh_350_1100" if args.gas_free else "rayleigh_350_1100_usstd76_o3_h2o_off"
        if resolved:
            directory = "rayleigh_350_1100_o2_resolved"
        args.outdir = project / "task" / directory
    band_worker = core/(args.band_worker or Path("build")/("ocrt_rayleigh_band_rt.exe" if os.name == "nt" else "ocrt_rayleigh_band_rt"))
    if resolved and args.run and not band_worker.is_file():
        parser.error(f"Build the spectral worker first: {band_worker}")
    unfinished = ((args.outdir/"rayleigh_band_manifest.json").is_file()
                  and not (args.outdir/"toa_rayleigh.csv").exists())
    if args.reuse_mean_dir and args.outdir.exists() and not unfinished:
        parser.error("--reuse-mean-dir requires a new directory or an unfinished matching Rayleigh run.")

    # R38 surface and geometry. The gas profile supplies all columns without an override.
    scene = [
        "--surface", "black_fresnel_ocean", "--sza", "40", "--pressure", "1013.25",
        "--wind-speed", "5", "--n-water", "1.34", "--decouple-sunglint",
        "--lut-vza-step", "30", "--lut-vza-max", "60", "--lut-raa-step", "90",
    ]
    scene.extend(["--atm-profile", "usstd76", "--gas-column-o3", "0", "--gas-column-h2o", "0"])
    if args.gas_free:
        for gas in ("no2", "o2", "co2", "ch4"):
            scene.extend([f"--gas-column-{gas}", "0"])

    command = [
        sys.executable, "-X", "utf8", str(core / "scripts" / "run_hyperspectral.py"),
        "--ocrt-root", str(core), "--exe", str(args.exe), "--outdir", str(args.outdir),
        "--start", "350", "--stop", "1100", "--step", "1",
        "--workers", str(args.workers), "--threads", "1",
    ]
    if not args.gas_free:
        command += ["--oxygen-band-layers", "25600"]
    print("Gas absorption: all six gas columns set to zero." if args.gas_free else
          "Gas absorption: O3 and H2O zero; O2, NO2, CO2 and CH4 from usstd76.", flush=True)
    if args.run:
        if resolved:
            sys.path.insert(0, str(core/"scripts"))
            from rayleigh_band import generate_product
        if not args.reuse_mean_dir and not (resolved and unfinished):
            result = subprocess.run([*command, "--", *scene])
            if result.returncode:
                return result.returncode
        if resolved:
            path = generate_product(core, args.reuse_mean_dir or args.outdir, args.outdir, scene,
                                    band_worker, groups=args.groups, layers=args.band_layers,
                                    workers=args.workers, native_exe=args.exe)
            print(path)
        else:
            print(args.outdir.resolve() / "spectral_lut.csv")
        return 0

    preview = subprocess.run([*command, "--plan-only", "--", *scene],
                             stdout=subprocess.PIPE, encoding="utf-8")
    if preview.returncode:
        return preview.returncode
    plan = json.loads(preview.stdout)
    waves = plan["wavelengths_nm"]
    views = plan["selected_rows_per_wavelength"]
    print(f"{waves[0]} to {waves[-1]} nm, step {plan['step_nm']} nm. "
          f"{len(waves)} wavelengths x {views} views = {len(waves) * views} rows.")
    filename = "toa_rayleigh.csv" if resolved else "spectral_lut.csv"
    if resolved:
        print(f"49 O2 bins use solar-weighted fine spectra; up to {4*args.groups} native grid "
              f"solves per bin at {args.band_layers} atmospheric layers.")
    print(f"Add --run to write {Path(plan['outdir']) / filename}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
