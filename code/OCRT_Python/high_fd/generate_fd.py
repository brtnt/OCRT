"""Generate the 400-layer, deterministic IPSSM(4) Rayleigh full-direction LUT."""
import argparse
from concurrent.futures import ProcessPoolExecutor, FIRST_COMPLETED, wait
from contextlib import closing
from datetime import datetime, timezone
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

# The outer workers own concurrency; NumPy must not start a thread pool per wind.
for variable in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[variable] = '1'
import numpy as np
from threadpoolctl import threadpool_limits
from fd_paths import HERE, DEFAULT_CORE, configure, native_path
from spectral_presets import DEFAULT_PRESET, PRESETS, add_spectral_options, select_band
from transport import centered_profile, integrate_radiance, solve_sphere
from fd_spectrum import Spectra
from plane_fd import tail

sys.path.insert(0, str(DEFAULT_CORE/'scripts'))
import rayleigh_fd_store
from rayleigh_fd_store import VZA, RAA, connect, controller_lock, count, export, save, scene_path, write_json

WORKER = None
GPU_DEVICE = None
WINDS = [2,4,8,12,20]
SZAS = [i * 2.5 for i in range(35)]
WAVES = list(range(350,1101))


def stamp():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def subset(values, allowed, axis):
    if values is None:
        return list(allowed)
    if not values or len(values)!=len(set(values)) or not set(values)<=set(allowed):
        raise ValueError(f'Choose distinct {axis} values on the existing FD grid.')
    return sorted(values)


def configuration(args):
    preset, b, a = args.spectral_preset, args.o2b_groups, args.o2a_groups
    cfg = dict(method='ipssm4', wavelengths=subset(args.bands,WAVES,'wavelength'),
               sza=subset(args.szas,SZAS,'SZA'), winds=subset(args.winds,WINDS,'wind'),
               vza=VZA.tolist(), raa=RAA.tolist(), spherical_order=4, vertical_layers=400,
               flat_sos_tolerance=1e-10, flat_sos_max_orders=128,
               geometry='Black Fresnel ocean, n=1.34, separate direct sunglint, no subsurface source',
               atmosphere='1013 hPa; sea level, latitude 45; US62 Rayleigh, AFGL usstd76; '
                          'AOD=0; O3=H2O=0; O2/NO2/CO2/CH4 nominal',
               spectral_preset=preset, o2b_groups=b, o2a_groups=a,
               spectral=f'1 nm flat response. O2 B 684–698 nm: {b or PRESETS[preset] or "auto"}; '
                        f'O2 A 748–781 nm: {a or PRESETS[preset] or "auto"}. One point elsewhere.',
               spectral_scope='full_radiance',
               response='unit flat box from center-0.5 to center+0.5 nm, normalized by its width',
               stokes='TSIS-weighted pi*L/F0: spherical orders 1–4 plus the kappa-weighted '
                      'converged plane order-5+ remainder at each representative.',
               compute_backend='cuda-fp64' if args.backend=='gpu' else 'cpu-fp64')
    if args.optimize_surface:
        cfg['surface_kernel']='independent-single-wind'
    return cfg


def provenance(core, gpu_device):
    root = core.parent
    files = sorted(p for p in (core/'inputs').rglob('*') if p.is_file())
    files += [core/'scripts/inelastic_gas_bands.py', root/'OCRT_Inelastic/data/solar/f0_tsis_1nm.txt']
    gas = root/'OCRT_Inelastic/data/gas_bands'
    meta = read(gas/'spectra.json')
    files += [gas/'spectra.json', *(gas/rec['file']
              for name in ('o2a','o2b') for rec in meta['assets'][name]['pieces'])]
    inputs = {p.relative_to(root).as_posix():digest(p) for p in files}
    runtime = {p.name:digest(p) for p in HERE.glob('*.py') if p.name != 'build_native.py'}
    runtime['rayleigh_fd_store.py'] = digest(Path(rayleigh_fd_store.__file__))
    for name in ('moment_sos','quad_sheet','rayleigh','sheet_batched'):
        p = native_path(name)
        runtime['native/'+p.name] = digest(p)
    details = dict(optical_sources=inputs,implementation=runtime)
    if gpu_device is not None:
        from fd_gpu_runtime import backend_provenance
        details['cuda']=backend_provenance(gpu_device)
    return details


def prepare_manifest(root, config, details):
    signature = hashlib.sha256(json.dumps([config,details],sort_keys=True).encode()).hexdigest()
    manifest = root/'manifest.json'
    if manifest.exists():
        saved = read(manifest)
        if (saved.get('signature') != signature or saved.get('configuration') != config
                or saved.get('provenance') != details):
            raise ValueError('Output belongs to different inputs, axes or solver. Choose another directory.')
    else:
        if any(path.name != 'controller.lock' for path in root.iterdir()):
            raise ValueError('Existing files have no matching FD manifest. Choose a new output directory.')
        write_json(manifest,dict(signature=signature,configuration=config,provenance=details))
    return signature


def init_worker(core, out, threads, preset, b_groups, a_groups, optimize_surface, gpu_device):
    global WORKER, GPU_DEVICE
    configure(core, optimize_surface)
    GPU_DEVICE = gpu_device
    if gpu_device is not None:
        from fd_gpu_runtime import configure_cache
        configure_cache()
        import cupy as cp
        cp.cuda.Device(gpu_device).use()
    WORKER = Spectra(core), Path(out), threads, preset, b_groups, a_groups


def geometries(szas):
    s,v,r=np.meshgrid(szas,VZA,RAA,indexing='ij')
    return np.stack((s,v,r),axis=-1).reshape(len(szas),len(VZA)*len(RAA),3)


def band_scene(wind,nm,szas):
    spectra,root,threads,preset,b_groups,a_groups=WORKER
    with threadpool_limits(limits=1,user_api='blas'), TemporaryDirectory(dir=root/'scratch') as tmp:
        start=monotonic()
        sel=select_band(spectra,nm,centered_profile(spectra,nm),preset,b_groups,a_groups)
        geom=geometries(szas)
        # Anchor selection is independent of viewing and solar angle. Each
        # spherical source field supplies all directions for all pending SZAs.
        directions=geom.reshape(-1,3)
        kappa_solver=None
        if GPU_DEVICE is None:
            sphere=solve_sphere(sel.anchor_spec,directions,wind,'cpu',threads).sum(axis=1)
        else:
            from fd_gpu_kappa import gpu_kappas
            from fd_gpu_volume import observer_volume
            kappa_solver=gpu_kappas
            sphere=solve_sphere(sel.anchor_spec,directions,wind,'gpu',threads,
                                first_volume=observer_volume).sum(axis=1)
        sphere=sphere.reshape(sel.count,len(szas),geom.shape[1],3)
        f0=float(sel.line_spec['weight_energy'].sum())
        shared_time=(monotonic()-start)/len(szas)
        for index,sza in enumerate(szas):
            start=monotonic()
            remainder=tail(sel.anchor_spec,spectra,sza,wind,threads,tmp,kappa_solver)
            stokes=integrate_radiance(sel,sphere[:,index]+remainder)
            rho=stokes.reshape(len(VZA),len(RAA),3)/np.cos(np.deg2rad(sza))
            with closing(connect(scene_path(root,sza,wind))) as db:
                save(db,nm,rho,f0,sel.count,shared_time+monotonic()-start)
    return len(szas)


def planned_jobs(config,root):
    completed={}
    for w in config["winds"]:
        for sz in config["sza"]:
            path=scene_path(root,sz,w)
            if path.is_file():
                with closing(connect(path)) as db:
                    completed[w,sz]={r[0] for r in db.execute("SELECT nm FROM sheets")}
            else: completed[w,sz]=set()
    # Measure both a weak-absorption centre and the two O2 bands early in the actual run.
    wave_order=dict.fromkeys([555,687,761,*config["wavelengths"]])
    for nm in wave_order:
        if nm not in config["wavelengths"]: continue
        for w in config["winds"]:
            angles=[sz for sz in config["sza"] if nm not in completed[w,sz]]
            if angles: yield w,nm,angles


def progress(root,initial,total,start):
    n=count(root)
    elapsed=monotonic()-start
    print(f"{n:,}/{total:,} wavelength-angle sheets; {elapsed/60:.1f} min this invocation; +{n-initial:,} saved",flush=True)
    return n


def execute(config,root,core,workers,threads,gpu_device=None):
    root.mkdir(parents=True,exist_ok=True)
    with controller_lock(root):
        optimize_surface='surface_kernel' in config
        configure(core, optimize_surface)
        sig=prepare_manifest(root,config,provenance(core,gpu_device))
        (root/'scratch').mkdir(exist_ok=True)
        total=len(config['wavelengths'])*len(config['winds'])*len(config['sza'])
        initial=count(root)
        jobs=iter(planned_jobs(config,root))
        sessions=root/'sessions.json'
        history=read(sessions) if sessions.exists() else []
        session=dict(started=stamp(),initial_sheets=initial,workers=workers,threads=threads)
        session['controller_sha256']=digest(HERE/'generate_fd.py')
        history.append(session)
        write_json(sessions,history)
        start=last=monotonic()
        print(f"{config['method']}, {workers} processes × {threads} threads; {initial:,}/{total:,} saved",flush=True)
        pool=ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context("spawn"),initializer=init_worker,
                                 initargs=(str(core),str(root),threads,config['spectral_preset'],config.get('o2b_groups'),config.get('o2a_groups'),optimize_surface,gpu_device))
        pending=set()
        try:
            while True:
                while len(pending)<2*workers:
                    job=next(jobs,None)
                    if job is None:
                        break
                    pending.add(pool.submit(band_scene,*job))
                if not pending:
                    break
                finished,pending=wait(pending,timeout=20,return_when=FIRST_COMPLETED)
                for future in finished:
                    future.result()
                if monotonic()-last>=20:
                    progress(root,initial,total,start)
                    last=monotonic()
            pool.shutdown(wait=True)
            if count(root)!=total:
                raise RuntimeError('Missing sheets before final NetCDF assembly.')
            artifact=export(root,config,sig)
            session['status']='complete'
            print(artifact,flush=True)
        except BaseException:
            for child in list((getattr(pool,'_processes',{}) or {}).values()):
                if child.is_alive():
                    child.terminate()
            pool.shutdown(wait=True,cancel_futures=True)
            session['status']='interrupted_or_failed'
            raise
        finally:
            session.update(finished=stamp(),elapsed_s=monotonic()-start,final_sheets=count(root))
            write_json(sessions,history)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('plan','status','run'))
    p.add_argument('--precision',choices=('high',),default='high')
    p.add_argument('--method',choices=('ipssm4',),default='ipssm4')
    p.add_argument('--backend',choices=('cpu','gpu'),default='cpu')
    p.add_argument('--device',type=int,default=0,help='CUDA device index (default 0).')
    p.add_argument('--optimize-surface',action='store_true',help='Use the independent single-wind CPU surface helper.')
    p.add_argument('--workers',type=int)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--core',type=Path,default=DEFAULT_CORE)
    p.add_argument('--out',type=Path)
    p.add_argument('--bands',type=int,nargs='+')
    add_spectral_options(p)
    p.add_argument('--szas',type=float,nargs='+')
    p.add_argument('--winds',type=int,nargs='+')
    args=p.parse_args()
    gpu=args.backend=='gpu'
    capacity=os.cpu_count() or 1
    if args.device<0 or (not gpu and args.device):
        p.error('--device requires a nonnegative index and --backend gpu.')
    if args.threads < 1:
        p.error('--threads must be positive.')
    if args.workers is None:
        default=1 if gpu else min(8,max(1,capacity//2))
        args.workers=min(default,max(1,capacity//args.threads))
    if args.workers < 1 or args.threads*args.workers > capacity:
        p.error('Workers × threads must be between one and the available logical CPU count.')
    try:
        cfg=configuration(args)
    except ValueError as exc:
        p.error(str(exc))
    run_name='ipssm4'+('-independent-surface' if args.optimize_surface else '')+('-gpu' if gpu else '')
    root=(args.out or Path.cwd()/'outputs'/run_name).resolve()
    if args.action=='status' and (root/'manifest.json').is_file():
        cfg=read(root/'manifest.json')['configuration']
    dims=[len(cfg[name]) for name in ('wavelengths','sza','winds','vza','raa')]
    if args.action=='plan':
        print('Bands × SZA × winds × VZA × RAA: '+' × '.join(map(str,dims))+f' = {np.prod(dims):,} cells.')
        print(f"IPSSM(4), 400 layers, plane SOS tolerance 1e-10, {cfg['compute_backend']}. "
              f"{args.workers} processes × {args.threads} CPU threads.")
        print(f"{cfg['spectral']}\n{cfg['geometry']}\n{cfg['atmosphere']}\nOutput: {root}")
    elif args.action=='status':
        print(f"{count(root):,}/{np.prod(dims[:3]):,} wavelength/SZA/wind sheets in {root}")
    else:
        execute(cfg,root,args.core.resolve(),args.workers,args.threads,args.device if gpu else None)


if __name__=='__main__':
    main()
