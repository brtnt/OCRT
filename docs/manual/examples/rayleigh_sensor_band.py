"""Apply a tabulated energy-response function to the hyperspectral Rayleigh example."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

CORE = Path(__file__).resolve().parents[3] / "code" / "OCRT_C"
sys.path.insert(0, str(CORE / "scripts"))
from rayleigh_band import GasBands, integrate_oxygen_bin, sha256_file
from run_hyperspectral import expected_geometry, validate_engine_args


def read_response(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not {"wavelength_nm", "response"}.issubset(reader.fieldnames or []):
            raise ValueError("The SRF CSV requires wavelength_nm and response columns.")
        pairs = [(float(r["wavelength_nm"]), float(r["response"])) for r in reader]
    if len(pairs) < 2:
        raise ValueError("The SRF needs at least two wavelength samples.")
    wave, response = np.asarray(pairs).T
    if (not np.isfinite(wave).all() or np.any(np.diff(wave) <= 0) or
            not np.isfinite(response).all() or np.any(response < 0) or not np.any(response > 0)):
        raise ValueError("Use increasing finite vacuum wavelengths and a nonnegative, nonzero response.")
    # Retain the nearest zero on either side to preserve linearly interpolated wings.
    positive = np.flatnonzero(response > 0)
    keep = slice(max(0, int(positive[0])-1), min(len(wave), int(positive[-1])+2))
    wave, response = wave[keep], response[keep]
    if wave[0] < 349.5 or wave[-1] > 1100.5:
        raise ValueError("The support of the SRF must lie within the LUT edges, 349.5 to 1100.5 nm.")
    return wave, response


def read_solar(core):
    source = core.parent / "OCRT_Inelastic/data/solar/source/f0_tsis_hires.txt"
    with source.open(encoding="utf-8-sig") as stream:
        for line in stream:
            if line.strip() == "/end_header":
                break
        wave, flux = np.loadtxt(stream, unpack=True)
    if (wave[0] > 349.5 or wave[-1] < 1100.5 or not np.isfinite(wave).all() or np.any(np.diff(wave) <= 0)
            or not np.isfinite(flux).all() or np.any(flux < 0)):
        raise ValueError("Unexpected TSIS solar irradiance table.")
    # Source units are mW cm^-2 um^-1. Convert to W m^-2 nm^-1.
    return wave, flux * 0.01


def continuum_weight(lo, hi, srf, solar):
    """Exact integral of the two piecewise-linear tables over the clipped bin."""
    x, r = srf
    w, e = solar
    knots = np.unique(np.r_[lo, x[(x > lo) & (x < hi)], w[(w > lo) & (w < hi)], hi])
    f, y = np.interp(knots, w, e), np.interp(knots, x, r)
    area = np.diff(knots) * (2*f[:-1]*y[:-1] + f[:-1]*y[1:] +
                             f[1:]*y[:-1] + 2*f[1:]*y[1:]) / 6
    return float(area.sum())


def uniform_bin_response(center, srf):
    """A response constant across an entire LUT bin can reuse its band integral exactly."""
    x, y = srf
    lo, hi = center - .5, center + .5
    if x[0] > lo or x[-1] < hi:
        return None
    left, right = np.interp([lo, hi], x, y)
    if left == right and np.all(y[(x > lo) & (x < hi)] == left):
        return float(left)
    return None


def run(lut_dir, response_file, output, worker, workers):
    if workers < 1:
        raise ValueError("--workers must be positive.")
    if output.exists():
        raise FileExistsError(f"Choose a new output file: {output}")
    if not output.parent.is_dir():
        raise ValueError("The output parent directory does not exist.")
    meta = json.loads((lut_dir/"rayleigh_band_manifest.json").read_text(encoding="utf8"))
    product = lut_dir/"toa_rayleigh.csv"
    if meta["status"] != "complete" or sha256_file(product) != meta["toa_sha256"]:
        raise ValueError("The Rayleigh TOA table does not match a completed spectral calculation.")
    scene = meta["scene_args"]
    geometry = expected_geometry(validate_engine_args(scene))
    views = [(v, a) for _, v, a in geometry]
    sza = geometry[0][0]
    srf = read_response(response_file)
    x, r = srf
    response_area = float(np.sum(np.diff(x)*(r[1:]+r[:-1])*.5))
    solar_file = CORE.parent/"OCRT_Inelastic/data/solar/source/f0_tsis_hires.txt"
    solar_hash = sha256_file(solar_file)
    solar = read_solar(CORE)
    gas = GasBands(CORE, scene)
    continuum = {}
    flat_bins = {c: level for c in range(350, 1101)
                 if (level := uniform_bin_response(c, srf)) is not None and level > 0}
    resolved_flat = {}
    with product.open(encoding="utf8", newline="") as stream:
        for row in csv.DictReader(stream):
            center = int(row["wavelength_nm"])
            if x[0] >= center+.5 or x[-1] <= center-.5:
                continue
            view = float(row["vza_deg"]), float(row["raa_deg"])
            stokes = tuple(float(row["rho_"+s]) for s in "IQU")
            if row["spectral_treatment"] == "native_center":
                continuum.setdefault(center, {})[view] = stokes
            elif center in flat_bins:
                energy = flat_bins[center] * float(row["F0_band_W_m2"])
                resolved_flat.setdefault(center, (energy, {}))[1][view] = stokes
    if sha256_file(gas.directory/"spectra.json") != meta["gas_manifest_sha256"]:
        raise ValueError("The installed gas optical-depth tables differ from those of the TOA LUT.")
    verify_worker = True
    numerator = np.zeros((len(views), 3))
    total_solar = 0.
    with tempfile.TemporaryDirectory(dir=output.parent) as scratch:
        for center in range(350, 1101):
            lo, hi = max(center-.5, x[0]), min(center+.5, x[-1])
            if lo >= hi:
                continue
            incident = continuum_weight(lo, hi, srf, solar)
            if incident == 0:
                continue
            if center in continuum:
                energy = incident
                values = continuum[center]
            elif center in resolved_flat:
                energy, values = resolved_flat[center]
            else:
                if verify_worker:
                    if not worker.is_file() or sha256_file(worker) != meta["worker_sha256"]:
                        raise ValueError("Use the band worker that produced this Rayleigh LUT.")
                    verify_worker = False
                energy, values, _ = integrate_oxygen_bin(
                    gas, center, scene, CORE, worker, groups=meta["groups"],
                    layers=meta["layers"], reference_vza=meta["reference_vza_deg"], workers=workers,
                    workdir=scratch, response=srf)
            if energy > 0:
                total_solar += energy
                numerator += energy * np.asarray([values[view] for view in views])
        if not math.isfinite(total_solar) or total_solar <= 0 or not np.isfinite(numerator).all():
            raise ValueError("The SRF has no valid response-weighted irradiance or radiance.")
        sha = sha256_file(response_file)
        rho = numerator / total_solar
        radiance = numerator * math.cos(math.radians(sza)) / (math.pi * response_area)
        partial = Path(scratch)/"sensor.csv"
        with partial.open("w", newline="", encoding="utf8") as stream:
            writer = csv.writer(stream)
            writer.writerow(["sza_deg","vza_deg","raa_deg","srf_sha256","solar_source_sha256","response_area_nm",
                             "F0_response_mean_W_m2_nm", *["Ltoa_"+s+"_W_m2_sr_nm" for s in "IQU"],
                             "rho_I","rho_Q","rho_U","DoLP"])
            for (v, a), L, stokes in zip(views, radiance, rho):
                if stokes[0] <= 0:
                    raise ValueError("Band DoLP requires positive intensity.")
                writer.writerow([sza,v,a,sha,solar_hash,response_area,total_solar/response_area,*L,*stokes,
                                 math.hypot(stokes[1],stokes[2])/stokes[0]])
        # Windows rename fails if the output already exists. On POSIX an
        # exclusive hard link gives the same no-overwrite behavior.
        if os.name == "nt":
            partial.rename(output)
        else:
            os.link(partial, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lut-dir", type=Path, required=True, help="Directory with the completed toa_rayleigh.csv.")
    parser.add_argument("--srf", type=Path, required=True, help="CSV with vacuum wavelength_nm and energy response.")
    parser.add_argument("--output", type=Path, required=True, help="New sensor-band CSV.")
    parser.add_argument("--worker", type=Path, default=CORE/"build"/("ocrt_rayleigh_band_rt.exe" if os.name=="nt" else "ocrt_rayleigh_band_rt"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    try:
        run(args.lut_dir, args.srf, args.output, args.worker, args.workers)
    except (OSError, ValueError, KeyError, RuntimeError) as error:
        parser.exit(2, f"error: {error}\n")
