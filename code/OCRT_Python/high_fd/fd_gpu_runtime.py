"""Identify the exact CUDA implementation when opening an IPSSM(4) checkpoint."""
import hashlib
import os
from pathlib import Path
from tempfile import gettempdir


def configure_cache():
    """CuPy reads the compiler-cache location on its first import, also in spawned workers."""
    path = Path(os.environ.setdefault('CUPY_CACHE_DIR', str(Path(gettempdir()) / 'ocrt_fd_doublek7_cupy')))
    path.mkdir(parents=True, exist_ok=True)


def backend_provenance(device):
    configure_cache()
    import cupy as cp

    here = Path(__file__).resolve().parent
    files = {name: here / name for name in (
        'fd_gpu_runtime.py', 'fd_gpu_kappa.py', 'fd_gpu_volume.py',
        'gpu_moments.py', 'spherical_kernels.cu')}
    files.update({f.name: f for f in here.glob('fd_gpu_volume*.cu')})
    for name in ('sphere/operators.inc', 'lut_generation_pilot/moment_sos.cpp'):
        files[name] = here / 'source' / name
    hashes = {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in files.items()}
    with cp.cuda.Device(device):
        props = cp.cuda.runtime.getDeviceProperties(device)
        return dict(implementation=hashes, cupy=cp.__version__,
                    compute_capability=f"{props['major']}.{props['minor']}",
                    driver=cp.cuda.runtime.driverGetVersion(),
                    runtime=cp.cuda.runtime.runtimeGetVersion(),
                    device=props['name'].decode('utf8'))
