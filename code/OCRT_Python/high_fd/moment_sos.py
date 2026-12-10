"""Deterministic polarized order-1..4 spherical review solver, one optical node at a time.

Outputs shape (order, direction, Stokes) in pi L/F0. The first order includes
both reflected first-order categories; do not additionally add bare or reflected
single-scattering terms. Direct sun-glint with zero atmospheric events is excluded.
"""
import ctypes as ct
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from fd_paths import native_path


@dataclass(frozen=True)
class Grid:
    solar_intervals:int=48
    surface_mu_intervals:int=16
    surface_phi_intervals:int=16
    per_layer:int=1
    max_optical_per_panel:int=1
    mu_gauss:int=12
    phi_gauss:int=8
    slope_gauss:int=10
    height_subdivisions:int=1


@lru_cache(maxsize=None)
def _gauss(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return np.ascontiguousarray(.5*(x+1)),np.ascontiguousarray(.5*w)


@lru_cache(maxsize=1)
def _native():
    f=ct.CDLL(str(native_path("moment_sos"))).moment_orders
    p=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS");i=ct.c_int
    f.argtypes=[i,p,p,p,ct.c_double,i,i,i,i,i,i,p,p,i,p,p,i,p,p,i,p,i,i,p,p]
    f.restype=i
    return f


def compute(spec, geometry_deg, *, wind, grid=Grid(), max_order=4, workers=1,return_first_boundary=False):
    """One wind and arbitrary list of geometries, with all input groups included.

    Values in geometry_deg are (SZA, VZA, public surface-anchored RAA).
    Each spectral node requires its own order fields before band integration.
    """
    geometry=np.ascontiguousarray(np.deg2rad(geometry_deg),dtype=np.float64)
    if geometry.ndim!=2 or geometry.shape[1]!=3 or not len(geometry) or not np.isfinite(geometry).all():
        raise ValueError("Expected finite SZA/VZA/RAA triples.")
    if np.any(geometry[:,:2]<0) or np.any(geometry[:,0]>np.pi) or np.any(geometry[:,1]>=np.pi/2):
        raise ValueError("SZA must be 0..180 degrees and VZA 0..<90, at the surface.")
    if not 1<=max_order<=4 or workers<1 or wind<=0:
        raise ValueError("Invalid order, thread count or wind")
    z,ta,sc,w=[np.ascontiguousarray(spec[k],dtype=np.float64) for k in ("z_edges_km","tau_total","tau_rayleigh","weight")]
    if ta.shape!=(len(w),len(z)-1) or sc.shape!=ta.shape or z[0]!=0 or min(np.diff(z))<=0:
        raise ValueError("Invalid optical grid")
    if not all(np.isfinite(v).all() for v in (z,ta,sc,w)) or np.min(sc)<0 or np.any(ta+1e-14<sc) or np.any(w<0) or abs(w.sum()-1)>1e-10:
        raise ValueError("Invalid per-node optical thicknesses or weights")
    counts=[grid.solar_intervals,grid.surface_mu_intervals,grid.surface_phi_intervals,grid.per_layer,
            grid.max_optical_per_panel]
    positions=[]
    for n in (grid.mu_gauss,grid.phi_gauss,grid.slope_gauss):
        positions.extend([n,*_gauss(n)])
    if not isinstance(grid.height_subdivisions,int) or grid.height_subdivisions<1:
        raise ValueError("height_subdivisions must be a strictly positive integer")
    subs=grid.height_subdivisions
    if subs>1:
        z=np.r_[(z[:-1,None]+np.diff(z)[:,None]*np.arange(subs)/subs).ravel(),z[-1]]
        ta=np.repeat(ta/subs,subs,axis=1);sc=np.repeat(sc/subs,subs,axis=1)
    result=np.zeros((max_order,len(geometry),3));first_boundary=np.zeros_like(result[0])
    for i,wt in enumerate(w):
        field=np.empty_like(result)
        ground=np.empty_like(first_boundary)
        status=_native()(len(z)-1,z,ta[i],sc[i],wind,*counts,*positions,len(geometry),geometry,
                         max_order,workers,field,ground)
        if status!=0 or not np.isfinite(field).all() or not np.isfinite(ground).all():
            raise RuntimeError(f"Deterministic moment SOS failed on node {i} (status {status})")
        result+=wt*field
        first_boundary+=wt*ground
    return (result,first_boundary) if return_first_boundary else result
