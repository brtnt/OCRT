"""Bindings for the common FP64 spectral and angular kernels (ABI v1)."""
import ctypes as ct
from pathlib import Path
import sys

import numpy as np

_name = {"win32": "ocrt_inelastic.dll", "darwin": "libocrt_inelastic.dylib"}.get(
    sys.platform, "libocrt_inelastic.so")
try:
    _lib = ct.CDLL(str(Path(__file__).resolve().parents[1] / "lib" / _name))
except OSError as exc:
    raise ImportError("Build the standalone library with python build_native.py") from exc

_D, _N = ct.c_double, ct.c_size_t
_A = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")


def _bind(name, result_type, *arg_types):
    fn = getattr(_lib, "oi_" + name)
    fn.argtypes, fn.restype = arg_types, result_type
    return fn


if _bind("abi_version", ct.c_int)() != 1:
    raise ImportError("Incompatible OCRT inelastic kernel library")
chl_density = _bind("chl_density", _D, _D)
morrison = _bind("morrison", _D, *([_D] * 6))
cdom_eta = _bind("cdom_eta", _D, _D, _D)
raman_removal = _bind("raman_removal", _D, _D)
shift_density = _bind("shift_density", _D, _D)
shift_mass = _bind("shift_mass", _D, _D, _D)
raman_photon_density = _bind("raman_photon_density", _D, _D, _D)
_cdom = _bind("cdom_row", None, _D, _A, _N, _A)
_raman = _bind("raman_row", None, _D, _A, _N, _A)
_raman_bounds = _bind("raman_excitation_bounds", ct.c_int, _D, _A)
_source_row = _bind("source_row", ct.c_int, _A, _N, _D, ct.c_uint, _D, _A, _A, _A)
_phase = _bind("raman_phase", None, _D, _A)
_matrix = _bind("raman_matrix", ct.c_int, _D, _D, _D, _D, _A)
_project = _bind("project", None, _N, _N, _N, _A, _A, _A, _A)
_integrate = _bind("integrate", None, _N, _N, _N, _N, _A, _A, _A)
_limits = np.empty(2)
_bind("shift_limits", None, _A)(_limits)
SHIFT_LIMITS = tuple(map(float, _limits))


def _f64(x):
    return np.ascontiguousarray(x, dtype=np.float64)


def cdom_row(ex, em):
    em = _f64(em)
    out = np.empty_like(em)
    _cdom(ex, em, em.size, out)
    return out


def raman_row(em, ex):
    ex = _f64(ex)
    out = np.empty_like(ex)
    _raman(em, ex, ex.size, out)
    return out


def raman_excitation_bounds(em):
    bounds = np.empty(2)
    if _raman_bounds(em, bounds):
        raise ValueError("Raman output must be within 330–1100 nm")
    return tuple(map(float, bounds))


def source_weights(grid, emission, chl, cdom, raman, cdom_scale):
    """Build all enabled component operators from the same C implementation."""
    flags = int(chl) + 2*int(cdom) + 4*int(raman)
    matrices = tuple(np.empty((len(emission), len(grid))) if active else None
                     for active in (chl, cdom, raman))
    empty = np.empty(0)
    if flags:
        for i, em in enumerate(emission):
            rows = [m[i] if m is not None else empty for m in matrices]
            if _source_row(grid, len(grid), em, flags, cdom_scale, *rows):
                raise ValueError("Invalid finite-window source grid")
    return matrices


def phase(mu):
    out = np.empty((3, 3))
    _phase(mu, out)
    return out


def matrix(incoming, outgoing):
    out = np.empty((3, 3))
    if _matrix(*incoming, *outgoing, out):
        raise ValueError("Invalid direction cosine or azimuth")
    return out


def project(weights, matrices, incident, xp):
    """Project [Z,W,in,3] to [Z,W,out,3]. Same matrices for all batch rows."""
    nz, nx, ni, _ = incident.shape
    no = len(matrices)
    if xp is np:
        result = np.empty((nz, nx, no, 3))
        _project(nz * nx, ni, no, _f64(weights), _f64(matrices), _f64(incident), result)
        return result
    return xp.einsum("i,oiab,zwib->zwoa", xp.asarray(weights),
                     xp.asarray(matrices), incident, optimize=True) / (4 * np.pi)


def integrate(weights, data, xp):
    """Reduce the excitation axis of [Z,W,...] using W[emission,excitation]."""
    nz, nx = data.shape[:2]
    ne = weights.shape[0]
    tail = data.shape[2:]
    nc = int(np.prod(tail, dtype=int))
    if xp is np:
        result = np.empty((nz, ne) + tail)
        _integrate(nz, nx, ne, nc, _f64(weights), _f64(data), result)
        return result
    return xp.matmul(xp.asarray(weights), data.reshape(nz, nx, nc)).reshape((nz, ne) + tail)

