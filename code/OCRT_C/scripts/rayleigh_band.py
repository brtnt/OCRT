"""Solar-weighted elastic TOA Stokes integration for the Rayleigh LUT example."""
import csv
import hashlib
import json
import math
import os
import subprocess
import tempfile
from contextlib import contextmanager
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from inelastic_gas_bands import GasBands, WINDOWS
from run_hyperspectral import expected_geometry, sha256_file, validate_engine_args


@contextmanager
def _writer(directory):
    """One writer, including after a process exits unexpectedly or the host sleeps."""
    with (directory/"rayleigh_band.lock").open("a+b") as stream:
        stream.seek(0, os.SEEK_END)
        if stream.tell() == 0:
            stream.write(b"0")
            stream.flush()
        stream.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as error:
            raise RuntimeError(f"Another Rayleigh generator is using {directory}") from error
        yield


def _save_json(path, obj):
    # Keep the last completed bin readable across an interruption during a write.
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False, encoding="utf8") as stream:
        temp = Path(stream.name)
        try:
            json.dump(obj, stream, indent=2, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        except BaseException:
            stream.close()
            temp.unlink(missing_ok=True)
            raise
    try:
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def _digest(payload):
    return hashlib.sha256(json.dumps(payload, allow_nan=False, sort_keys=True,
                                     separators=(",", ":")).encode("ascii")).hexdigest()


def integrate_oxygen_bin(gas, center, scene_args, root, worker, *, groups, layers,
                         workdir, workers=1, reference_vza=30., response=None):
    """Return solar energy, normalized (I,Q,U) by (VZA,RAA), and number of RT nodes.

    At each representative wavelength the native worker computes the whole angular
    grid. A common set of vertical O2 optical depths is constructed using the
    reference VZA. Relative azimuth is never used to choose a profile.
    An optional (vacuum nm, energy response) table weights the fine samples before
    opacity grouping. Zero support in this bin returns (0, {}, 0).
    """
    root, worker, workdir = (Path(p).resolve() for p in (root, worker, workdir))
    if gas.band(center) not in ("o2a", "o2b"):
        raise ValueError(f"No resolved oxygen optical depths at {center:g} nm.")
    opts = validate_engine_args(scene_args)
    if opts["--surface"] not in ("black_fresnel_ocean", "black"):
        raise ValueError("Rayleigh band integration requires a black or black Fresnel boundary.")
    if "--n-layers" in opts or "--band-toa-elastic" in opts or "--band-gas-profile" in opts:
        raise ValueError("Pass layer count and gas profiles through the band integrator.")
    if not isinstance(layers, int) or layers < 2 or not isinstance(workers, int) or workers < 1:
        raise ValueError("The band integrator requires >=2 atmospheric layers and >=1 worker.")
    grid = expected_geometry(opts)
    nodes = gas.toa_solar_nodes(center, reference_vza, groups=groups, response=response, profile_mapping=True)
    if not nodes:
        return 0., {}, 0
    weights = np.asarray([n[2] for n in nodes], dtype=float)
    if not np.isfinite(weights).all() or np.min(weights) <= 0:
        raise ValueError(f"Invalid solar quadrature at {center:g} nm")
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE", OCRT_ADVANCED="1")
    with tempfile.TemporaryDirectory(dir=workdir) as scratch:
        folder = Path(scratch)

        def solve(item):
            i, (_, wave, _, profile) = item
            gasfile, output = folder/f"gas_{i}.txt", folder/f"grid_{i}.csv"
            np.savetxt(gasfile, profile, fmt="%.17g")
            cmd = [str(worker), *scene_args, "--n-layers", str(layers),
                   "--wavelength", format(wave, ".15g"), "--band-toa-elastic",
                   "--band-gas-profile", "o2", str(gasfile), "--output-full-grid", str(output)]
            # Windows wall-clock timeouts include time spent suspended. A clean
            # retry handles sleep during an otherwise subsecond native solve.
            try:
                p = subprocess.run(cmd, cwd=root, env=env, capture_output=True, timeout=600)
            except subprocess.TimeoutExpired:
                output.unlink(missing_ok=True)
                p = subprocess.run(cmd, cwd=root, env=env, capture_output=True, timeout=600)
            if p.returncode:
                detail = p.stderr.decode("utf-8", errors="replace")[-2000:]
                raise RuntimeError(f"Resolved RT failed at {center:g} nm, node {i}: {detail}")
            with output.open(newline="", encoding="utf-8-sig") as stream:
                rows = list(csv.DictReader(stream))
            actual = [(float(r["sza_deg"]), float(r["vza_deg"]), float(r["raa_deg"])) for r in rows]
            if actual != grid or any(abs(float(r["wavelength_nm"])-wave) > .000501 for r in rows):
                raise ValueError(f"Incomplete or incorrect RT grid at {center:g} nm, node {i}")
            rho = np.array([[float(r["rho_"+s]) for s in "IQU"] for r in rows])
            if not np.isfinite(rho).all():
                raise ValueError(f"Nonfinite TOA Stokes reflectance at {center:g} nm, node {i}")
            return rho

        # Preserve a deterministic summation order for every worker count.
        with ThreadPoolExecutor(max_workers=workers) as pool:
            rhos = np.stack(list(pool.map(solve, enumerate(nodes))))
    mean = np.average(rhos, weights=weights, axis=0)
    return float(weights.sum()), {(v, a): tuple(row) for (_, v, a), row in zip(grid, mean)}, len(nodes)


def generate_product(ocrt_root, mean_dir, outdir, scene, worker, *, groups, layers, workers,
                     reference_vza=30., native_exe=None):
    """Combine native continuum rows and 49 resolved O2 bins of the 751-band example."""
    core, mean_dir, outdir, worker = (Path(p).resolve() for p in (ocrt_root, mean_dir, outdir, worker))
    native = json.loads((mean_dir/"manifest.json").read_text(encoding="utf8"))
    mean_path = mean_dir/"spectral_lut.csv"
    mean_hash = sha256_file(mean_path)
    exe = Path(native_exe or native["engine"]["path"])
    if not exe.is_absolute():
        exe = core/exe
    if (native["status"] != "complete" or native["physics"] != "elastic"
            or native["combined_sha256"] != mean_hash or native["engine"]["sha256"] != sha256_file(exe)):
        raise ValueError("The native mean-cross-section LUT or engine does not match its completed manifest.")
    centers = list(range(350, 1101))
    opts = validate_engine_args(scene)
    geometry = expected_geometry(opts)
    if list(map(float, native["wavelengths_nm"])) != centers or len(native["jobs"]) != len(centers):
        raise ValueError("This example requires a complete 350-1100 nm native grid at 1 nm.")
    for center, job in zip(centers, native["jobs"]):
        args = job["argv"]
        base = args[1:args.index("--wavelength")]
        if (base != scene and base != [*scene, "--n-layers", "25600"]) or float(job["wavelength_nm"]) != center:
            raise ValueError("Native scene differs from the requested Rayleigh example.")
    if native["total_rows"] != len(centers)*len(geometry) or native["raa_max_selected"] is not None:
        raise ValueError("The native LUT must contain every requested angular cell.")
    gas = GasBands(core, scene)
    solar_path = core.parent/"OCRT_Inelastic/data/solar/f0_tsis_1nm.txt"
    solar_table = dict(np.loadtxt(solar_path))
    prefix = ["wavelength_nm", "sza_deg", "vza_deg", "raa_deg", "spectral_treatment", "F0_band_W_m2"]
    fields = [*prefix, *["Ltoa_"+s+"_W_m2_sr" for s in "IQU"], *["rho_"+s for s in "IQU"]]
    oxygen = {i for name in ("o2a", "o2b")
              for i in range(int(WINDOWS[name][0]), int(WINDOWS[name][1])+1)}
    if not worker.is_file() or any(gas.band(i) not in ("o2a", "o2b") for i in oxygen):
        raise ValueError("Resolved oxygen requires the updated native worker and matching standard O2 assets.")
    output, metadata = outdir/"toa_rayleigh.csv", outdir/"rayleigh_band_manifest.json"
    outdir.mkdir(parents=True, exist_ok=True)
    manifest = dict(status="running", scene_args=scene, groups=groups,
                    grouping="vertical transmittance profile, molecular-column weighted variance splitting",
                    max_transmission_span_for_early_stop=.001,
                    spectral_segments_per_nm=4, layers=layers, reference_vza_deg=reference_vza,
                    response="unit-energy-response boxcar, center +/-0.5 vacuum nm",
                    solar_sha256=sha256_file(solar_path), mean_lut_sha256=mean_hash,
                    native_exe_sha256=native["engine"]["sha256"], worker_sha256=sha256_file(worker),
                    gas_manifest_sha256=sha256_file(gas.directory/"spectra.json"), nodes_by_center={},
                    quadrature_sha256=sha256_file(Path(__file__).with_name("inelastic_gas_bands.py")),
                    generator_sha256=sha256_file(Path(__file__)),
                    treatment="O2 A/B: solar-weighted RT on grouped fine optical depths. "
                    "Elsewhere: native center reflectance, scaled by the 1 nm mean TSIS solar spectrum.")
    signature = _digest(manifest)
    progress = outdir/"rayleigh_band_progress.json"
    with _writer(outdir), tempfile.TemporaryDirectory(dir=outdir) as scratch:
        if output.exists():
            raise FileExistsError(f"Rayleigh band product already exists in {outdir}")
        cache = {}
        if metadata.exists():
            if json.loads(metadata.read_text(encoding="utf8")).get("run_signature") != signature:
                raise ValueError("Existing Rayleigh results have a different configuration or source checksum.")
        if progress.exists():
            saved = json.loads(progress.read_text(encoding="utf8"))
            if (saved["run_signature"] != signature or saved["bin_sha256"] != _digest(saved["bins"])
                    or not set(map(int, saved["bins"])).issubset(oxygen)):
                raise ValueError("Rayleigh progress checksum or run configuration does not match.")
            cache = saved["bins"]
        manifest["run_signature"] = signature
        _save_json(metadata, manifest)
        partial = Path(scratch)/output.name
        try:
            with partial.open("w", encoding="utf8", newline="") as out, mean_path.open(encoding="utf8", newline="") as inp:
                csvout, csvin = csv.writer(out), csv.DictReader(inp)
                csvout.writerow(fields)
                for center in centers:
                    if center in oxygen:
                        key = str(center)
                        if key in cache:
                            energy, n, angles = cache[key]
                            if (not 0 < n <= groups*4 or not math.isfinite(energy) or energy <= 0.
                                    or [(v,a) for v,a,*_ in angles] != [(v,a) for _,v,a in geometry]
                                    or not np.isfinite(np.array(angles)).all()
                                    or any(len(row) != 5 for row in angles)):
                                raise ValueError(f"Invalid Rayleigh checkpoint at {center} nm.")
                            values = {(v,a):(i,q,u) for v,a,i,q,u in angles}
                        else:
                            energy, values, n = integrate_oxygen_bin(gas, center, scene, core, worker,
                                groups=groups, layers=layers, workdir=scratch, workers=workers, reference_vza=reference_vza)
                            cache[key] = [energy, n, [[v,a,*values[v,a]] for _,v,a in geometry]]
                            _save_json(progress, dict(run_signature=signature, bin_sha256=_digest(cache), bins=cache))
                        manifest["nodes_by_center"][center] = n
                        treatment = "resolved_O2_1nm"
                        print(f"O2 {center} nm: {n} RT nodes", flush=True)
                    else:
                        energy, values = solar_table[center], {}
                        treatment = "native_center"
                    for sza, vza, raa in geometry:
                        row = next(csvin)
                        if tuple(float(row[k]) for k in fields[:4]) != (center, sza, vza, raa):
                            raise ValueError(f"Wrong native geometry at {center:g} nm")
                        stokes = values[vza, raa] if center in oxygen else tuple(float(row["rho_"+s]) for s in "IQU")
                        radiance = [energy * gas.mu / math.pi * x for x in stokes]
                        csvout.writerow([center, sza, vza, raa, treatment, energy, *radiance, *stokes])
                if next(csvin, None) is not None:
                    raise ValueError("Extra native rows")
            manifest.update(status="complete", total_rows=len(centers)*len(geometry),
                            toa_sha256=sha256_file(partial))
            partial.replace(output)
        except BaseException:
            manifest["status"] = "failed"
            raise
        finally:
            _save_json(metadata, manifest)
        if manifest["status"] == "complete":
            progress.unlink(missing_ok=True)
    return output
