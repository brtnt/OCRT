"""Direct-beam and sea-reflected first atmospheric scatter for the GPU FD runner."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import os
from pathlib import Path
from tempfile import gettempdir

import numpy as np
from threadpoolctl import threadpool_limits


@lru_cache(maxsize=1)
def _kernel():
    import cupy as cp
    import quad_sheet
    # Reuse the same Rayleigh analyzers, Fresnel amplitudes, Cox–Munk slope
    # and Sancer shadowing as the frozen, wind-specific quadrature DLL.
    source = (Path(quad_sheet.__file__).parent/"source/sphere/operators.inc").read_text(encoding="utf8")
    basics = source[source.index("constexpr double pi="):source.index("using Analyzers=")]
    rayleigh = source[source.index("M rayleigh("):source.index("void reflect(")]
    masking = source[source.index("inline double rough_lambda("):source.index("/* Importance sample")]
    reflection = source[source.index("inline double rough_sun_I("):]
    masking = masking.replace("rough_lambda(double mu)", "rough_lambda(double mu,double rough_sigma2)")
    reflection = (reflection.replace("const M& analyzer)", "const M& analyzer,double rough_sigma2)")
                  .replace("rough_lambda(mu_o)", "rough_lambda(mu_o,rough_sigma2)")
                  .replace("rough_lambda(mu_i)", "rough_lambda(mu_i,rough_sigma2)"))
    code = (basics+rayleigh+masking+reflection).replace("std::","")
    code += Path(__file__).with_name("fd_gpu_volume.cu").read_text(encoding="utf8")
    return cp.RawKernel(code, "sea_scatter", options=("--std=c++17",
                        "--device-as-default-execution-space", "--fmad=false"))


def _surface(integral, angles, wind):
    os.environ.setdefault("CUPY_CACHE_DIR", str(Path(gettempdir())/"ocrt_fd_doublek7_cupy"))
    import cupy as cp
    grid = integral.grid
    nv, xv, wv, nm, xm, wm, na, xa, wa = grid
    radii = 6371.+integral.z
    d2 = (radii-6371.)*(radii+6371.)
    incident_chords = np.sqrt((6371.*xm[:, None])**2+d2)
    incident_chords[:, 0] = 6371.*xm
    incident = (radii[1:]+radii[:-1])/(incident_chords[:, 1:]+incident_chords[:, :-1])
    nl = len(radii)-1
    args = [cp.asarray(np.ascontiguousarray(x)) for x in (
        radii, d2, integral.z, xv, wv, xm, wm, np.cos(xa), np.sin(xa), wa,
        incident_chords[:, :-1], incident, integral.tau, integral.ray, integral.weight, integral.table)]
    kernel = _kernel()
    result = np.zeros((len(angles),3))
    ng = len(integral.weight)
    # All resident quantities belong to this invocation. Direction tiles bound
    # device workspace. Each spectral chunk keeps <= 8 attenuation weights in registers.
    for start in range(0, len(angles), 64):
        tile = angles[start:start+64]
        geom = cp.asarray(np.ascontiguousarray(np.deg2rad(tile)))
        terms = cp.empty((len(tile), nl*nv*nm, 3), dtype=cp.float64)
        for g0 in range(0, ng, 8):
            kernel(((terms.size//3+127)//128,), (128,), (
                geom, *args, np.float64(.003+.00512*wind), np.int32(len(tile)),
                np.int32(nl), np.int32(ng), np.int32(nv), np.int32(nm), np.int32(na),
                np.int32(integral.sun_grid), np.int32(g0), np.int32(min(8,ng-g0)), terms))
            result[start:start+len(tile)] += terms.sum(axis=1).get()
    if not np.isfinite(result).all():
        raise ArithmeticError("Nonfinite GPU sea-reflected first-order scatter")
    result[(angles[:,0]==0) | (angles[:,2]%180.==0), 2] = 0.
    result[(angles[:,0]==0) & (angles[:,1]==0), 1] = 0.
    return result


def observer_volume(spec, geometry, wind, *, workers=4, degree=16):
    """Return the frozen CPU direct-beam and CUDA sea-reflected [directions,3] fields."""
    from moment_first import _bare
    from quad_sheet import SurfaceIntegral
    geometry = np.asarray(geometry, dtype=float)
    if (geometry.ndim!=2 or geometry.shape[1]!=3 or not len(geometry) or
            not np.isfinite(geometry).all() or np.any(geometry[:,:2]<0) or
            np.max(geometry[:,0])>85 or np.max(geometry[:,1])>80 or
            not np.isfinite(wind) or wind<0 or workers<1):
        raise ValueError("Expected daytime FD geometry (SZA ≤ 85°, VZA ≤ 80°) and finite wind")
    integral = SurfaceIntegral(spec)
    _, by_pair = np.unique(geometry[:,:2], axis=0, return_inverse=True)
    order = np.argsort(by_pair,kind="stable")
    groups = np.split(order,np.flatnonzero(np.diff(by_pair[order]))+1)
    def direct(ids):
        s,v = geometry[ids[0],:2]
        az = geometry[ids,2]
        values = _bare.compute(spec,[v],az,s,degree)[0]
        values[az%180.==0,2] = 0.
        return ids,values
    bare = np.empty((len(geometry),3))
    with threadpool_limits(limits=1), ThreadPoolExecutor(max_workers=workers) as pool:
        pending = [pool.submit(direct,ids) for ids in groups]
        canonical = geometry.copy()
        nadir = geometry[:,1]==0
        canonical[nadir | (geometry[:,0]==0),2] = 0.
        angles, inverse = np.unique(canonical, axis=0, return_inverse=True)
        surface = _surface(integral, angles, wind)[inverse]
        q = surface[nadir,1].copy()
        azimuth = geometry[nadir,2]
        surface[nadir,1] = q*np.cos(np.deg2rad(2*azimuth))
        surface[nadir,2] = -q*np.sin(np.deg2rad(2*azimuth))
        surface[nadir & (geometry[:,2]%90.==0),2] = 0.
        for job in pending:
            ids, values = job.result()
            bare[ids] = values
    return bare,surface
