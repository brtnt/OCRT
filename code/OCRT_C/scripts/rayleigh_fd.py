"""Run the standard, direction-resolved Rayleigh LUT with independent native scenes."""
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
from contextlib import closing
from datetime import datetime, timezone
import hashlib
from importlib.util import find_spec
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from rayleigh_fd_store import RAA, VZA, connect, controller_lock, count, export, save, scene_path, write_json

HERE = Path(__file__).resolve().parent
WAVES = tuple(range(350, 1101))
SUN = tuple(i * 2.5 for i in range(35))
WINDS = (2, 4, 8, 12, 20)
SCENE = ("--surface", "black_fresnel_ocean", "--decouple-sunglint", "--n-water", "1.34",
         "--atm-profile", "usstd76", "--pressure", "1013", "--gas-column-o3", "0",
         "--gas-column-h2o", "0", "--aod-555", "0", "--pssa", "--n-layers", "40",
         "--n-mu", "24", "--sos-max-orders", "128", "--sos-tolerance", "1e-7",
         "--vza", "0", "--raa", "0")
_worker = None


def axis(selection, full, name):
    if selection is None:
        return list(full)
    if not selection or len(selection) != len(set(selection)) or not set(selection).issubset(full):
        raise ValueError(f"Choose distinct {name} values on the FD grid.")
    return sorted(selection)


def configuration(args):
    return dict(method="standard-ipss", wavelengths=axis(args.bands, WAVES, "wavelength"),
                winds=axis(args.winds, WINDS, "wind"), sza=axis(args.szas, SUN, "SZA"),
                vza=VZA.tolist(), raa=RAA.tolist(), vertical_layers=40,
                flat_sos_tolerance=1e-7, flat_sos_max_orders=128, scene_args=list(SCENE),
                spectral="TSIS-weighted 1 nm flat bands; seven representatives in 684–698 and "
                         "748–781 nm inclusive; one representative elsewhere")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def identity(core, exe, config):
    data = core.parent / "OCRT_Inelastic/data"
    gas = data / "gas_bands"
    metadata = json.loads((gas / "spectra.json").read_text(encoding="utf8"))
    files = [data / "solar/f0_tsis_1nm.txt", gas / "spectra.json", core / "inputs/afgl_atm/afgl_usstd76.dat"]
    files += [core / "inputs/xsec" / f"xsec_{g}.dat" for g in ("o2", "no2", "co2", "ch4", "o3", "h2o")]
    files += [gas / row["file"] for name in ("o2a", "o2b") for row in metadata["assets"][name]["pieces"]]
    files += [HERE / name for name in ("rayleigh_fd.py", "rayleigh_fd_store.py", "rayleigh_fd_spectral.py",
                                        "inelastic_gas_bands.py")]
    files += [core.parent / "OCRT_Python/ocrt_py" / name for name in ("backend.py","molprofile.py","rayleigh.py")]
    hashes = {p.relative_to(core.parent).as_posix(): digest(p) for p in files}
    details = dict(configuration=config, sources=hashes, executable_sha256=digest(exe))
    signature = hashlib.sha256(json.dumps(details, sort_keys=True).encode()).hexdigest()
    return dict(signature=signature, **details)


def prepare(root, manifest):
    path = root / "manifest.json"
    if path.exists():
        if json.loads(path.read_text(encoding="utf8")) != manifest:
            raise ValueError("Output belongs to different inputs, axes or solver. Select a new directory.")
    else:
        if any(item.name != "controller.lock" for item in root.iterdir()):
            raise ValueError("Output contains existing files without a matching FD manifest.")
        write_json(path, manifest)


def initialize(core, exe, root, threads):
    global _worker
    os.environ["OCRT_PY_GPU"] = "0"
    from rayleigh_fd_spectral import SpectralInputs
    env = {k:v for k,v in os.environ.items() if not k.upper().startswith(("FD_", "OCRT_"))}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OCRT_ADVANCED="1", OCRT_IPSS_NQUAD="2", OCRT_COXMUNK_FOURIER_NPHI="72",
               OCRT_SURFACE_PERSIST_CACHE_MODE="off")
    _worker = core, exe, root, threads, env, SpectralInputs(core)


def solve_scene(job):
    from threadpoolctl import threadpool_limits
    nm, sza, wind = job
    core, exe, root, threads, env, spectra = _worker
    start = monotonic()
    with threadpool_limits(limits=1, user_api="blas"):
        band = spectra.band(nm)
        nodes = np.column_stack((band.wave_nm, band.oxygen_depth))
        def transport(chunk):
            with TemporaryDirectory(dir=root / "scratch") as tmp:
                inp, out = Path(tmp) / "gas.bin", Path(tmp) / "stokes.bin"
                chunk.astype("<f8").tofile(inp)
                command = [str(exe), *SCENE, "--sza", str(sza), "--wind-speed", str(wind),
                           "--wavelength", str(chunk[0, 0])]
                result = subprocess.run(command, cwd=core, env=dict(env, FD_INPUT=str(inp), FD_OUTPUT=str(out)),
                                        capture_output=True)
                if result.returncode:
                    raise RuntimeError(f"Native FD failed at {nm} nm, SZA {sza}, wind {wind}: "
                                       + result.stderr.decode(errors="replace")[-2000:])
                fields = np.fromfile(out, dtype="<f8").reshape(len(chunk), len(VZA)*len(RAA), 3)
                if not np.isfinite(fields).all() or np.any(fields[:,:,0] <= 0):
                    raise ArithmeticError(f"Invalid native Stokes at {nm} nm, SZA {sza}, wind {wind}")
                return fields
        nthreads = min(len(nodes), threads)
        if nthreads == 1:
            fields = transport(nodes)
        else:
            with ThreadPoolExecutor(nthreads) as pool:
                fields = np.concatenate(list(pool.map(transport, np.array_split(nodes, nthreads))))
        rho = band.integrate(fields).reshape(len(VZA),len(RAA),3) / np.cos(np.deg2rad(sza))
    with closing(connect(scene_path(root,sza,wind))) as db:
        save(db,nm,rho,band.f0,len(nodes),monotonic()-start)


def pending_jobs(root, config):
    seen = {}
    for wind in config["winds"]:
        for sza in config["sza"]:
            path = scene_path(root,sza,wind)
            completed = set()
            if path.is_file():
                # A process can stop after creating the file but before the first table.
                with closing(connect(path)) as db:
                    completed.update(row[0] for row in db.execute("SELECT nm FROM sheets"))
            seen[wind,sza] = completed
    selected = set(config["wavelengths"])
    for nm in dict.fromkeys([555,687,761,*config["wavelengths"]]):
        if nm in selected:
            for (wind,sza), completed in seen.items():
                if nm not in completed:
                    yield nm,sza,wind


def stamp():
    return datetime.now(timezone.utc).isoformat()


def run_standard(core, args):
    core = core.resolve()
    config = configuration(args)
    capacity = os.cpu_count() or 1
    threads = 1 if args.threads is None else args.threads
    if threads < 1:
        raise ValueError("--threads must be positive.")
    workers = min(16,max(1,capacity//threads)) if args.workers is None else args.workers
    if workers < 1 or workers * threads > capacity:
        raise ValueError("Workers × threads must fit the available logical CPUs.")
    root = (args.outdir or core.parents[1] / "task/rayleigh_fd_standard").resolve()
    total = len(config["wavelengths"])*len(config["sza"])*len(config["winds"])
    if args.status:
        if (root/"manifest.json").is_file():
            cfg = json.loads((root/"manifest.json").read_text(encoding="utf8")).get("configuration",{})
            if cfg.get("method")!="standard-ipss":
                raise ValueError("Output is not a standard FD LUT.")
            total=len(cfg["wavelengths"])*len(cfg["sza"])*len(cfg["winds"])
        print(f"{count(root):,}/{total:,} saved sheets in {root}")
        return 0
    print(f"Standard IPSS, 40 layers, SOS tolerance 1e-7, O2 B/A 7/7; {workers} processes × {threads} thread(s).")
    print(f"{len(config['wavelengths'])} bands × {len(config['sza'])} SZA × {len(config['winds'])} winds "
          f"× 33 VZA × 37 RAA = {total*1221:,} cells. Output: {root/'rayleigh_fd.nc'}", flush=True)
    if not args.run:
        return 0
    for module in ("netCDF4","threadpoolctl"):
        if find_spec(module) is None:
            raise ImportError(f"The standard FD calculation requires {module}.")
    name = "ocrt_rayleigh_fd.exe" if os.name=="nt" else "ocrt_rayleigh_fd"
    exe = (core / (args.fd_worker or Path("build")/name)).resolve()
    if not exe.is_file():
        raise FileNotFoundError(f"Build the standard FD worker with tools/rayleigh_fd/build_worker.py: {exe}")
    with controller_lock(root):
        manifest = identity(core,exe,config)
        prepare(root,manifest)
        (root/"scratch").mkdir(exist_ok=True)
        initial = count(root)
        if initial == total and (root/"rayleigh_fd.nc").is_file():
            print(export(root,config,manifest["signature"]))
            return 0
        sessions = root/"sessions.json"
        history = json.loads(sessions.read_text(encoding="utf8")) if sessions.is_file() else []
        record = dict(started=stamp(),initial_sheets=initial,workers=workers,threads=threads)
        history.append(record)
        write_json(sessions,history)
        start = last = monotonic()
        done = initial
        jobs = pending_jobs(root,config)
        try:
            with ProcessPoolExecutor(max_workers=workers,initializer=initialize,
                                     initargs=(core,exe,root,threads)) as pool:
                pending = set()
                try:
                    while True:
                        while len(pending)<2*workers:
                            job=next(jobs,None)
                            if job is None:
                                break
                            pending.add(pool.submit(solve_scene,job))
                        if not pending:
                            break
                        finished,pending=wait(pending,timeout=20,return_when=FIRST_COMPLETED)
                        for future in finished:
                            future.result()
                            done+=1
                        if monotonic()-last>=20:
                            print(f"{done:,}/{total:,} sheets saved",flush=True)
                            last=monotonic()
                finally:
                    for future in pending:
                        future.cancel()
            if count(root)!=total:
                raise RuntimeError("Missing FD sheets before NetCDF export.")
            print(export(root,config,manifest["signature"]))
            record["status"]="complete"
        except BaseException:
            record["status"]="interrupted_or_failed"
            raise
        finally:
            record.update(finished=stamp(),elapsed_s=monotonic()-start,final_sheets=count(root))
            write_json(sessions,history)
    return 0
