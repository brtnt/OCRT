"""Find sources in this checkout and native helpers built for the selected core."""
import os
from pathlib import Path


HERE = Path(__file__).resolve().parent
DEFAULT_CORE = HERE.parents[1] / 'OCRT_C'
_core = DEFAULT_CORE
_surface = 'quad_sheet'


def configure(core, optimize_surface):
    global _core, _surface
    _core = Path(core).resolve()
    _surface = 'single_wind_surface' if optimize_surface else 'quad_sheet'


def native_path(name, core=None):
    if name == 'quad_sheet':
        name = _surface
    if name == 'sheet_batched':
        suffix = '.exe' if os.name == 'nt' else ''
    else:
        suffix = '.dll' if os.name == 'nt' else '.so'
    path = (core or _core) / 'build' / 'high_fd' / (name + suffix)
    if not path.is_file():
        raise FileNotFoundError(f'Missing {path}. Build the high-precision helpers with {HERE / "build_native.py"}.')
    return path
