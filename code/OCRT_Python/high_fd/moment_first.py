"""Accurate observed first-order volume for the full spherical characteristic solver.

This replaces only the first atmospheric event observed directly from space.
The diffuse ocean reflection *after* that event must still come from the
first-order surface boundary; upper atmospheric orders are not changed.
"""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from threadpoolctl import threadpool_limits

from quad_sheet import SurfaceIntegral

import fd_bare_angular as _bare


def observer_volume(spec,geometry_deg,wind,*,workers=4,degree=16):
    """Band-integrated (bare, solar-side surface) in pi L/F0; each is [direction,3]."""
    geometry=np.asarray(geometry_deg,dtype=float)
    if geometry.ndim!=2 or geometry.shape[1]!=3 or not len(geometry):
        raise ValueError("Expected a non-empty list of (SZA, VZA, RAA)")
    if (not np.isfinite(geometry).all() or np.any(geometry[:,:2]<0) or
            np.max(geometry[:,0])>85 or np.max(geometry[:,1])>80):
        raise ValueError("This LUT first-order transport was verified on 0–85° solar, 0–80° view zenith")
    kernel=SurfaceIntegral(spec)
    pairs,inverse=np.unique(geometry[:,:2],axis=0,return_inverse=True)
    assignments=np.argsort(inverse,kind="stable")
    groups=np.split(assignments,np.flatnonzero(np.diff(inverse[assignments]))+1)
    bare=np.empty((len(geometry),3));reflected=np.empty_like(bare)
    def direct(group):
        s,v=geometry[group[0],:2]
        az=geometry[group,2]
        val=_bare.compute(spec,[v],az,s,degree)[0]
        val[np.mod(az,180.)==0,2]=0.
        return group,val
    # The zero-VZA Stokes rotation is exact, and the radial solar case is
    # independent of azimuth. Use a dictionary so nonrectangular direction
    # subsets and output repetitions incur no redundant surface evaluation.
    jobs={}
    for i,(s,v,a) in enumerate(geometry):
        key=(s,v,0. if v==0 or s==0 else a)
        jobs.setdefault(key,[]).append(i)
    def solar(key):
        s,v,a=key
        return key,kernel.point(s,v,a,wind)
    with threadpool_limits(limits=1),ThreadPoolExecutor(max_workers=workers) as pool:
        for group,value in pool.map(direct,groups): bare[group]=value
        for (s,v,a),value in pool.map(solar,jobs):
            inds=jobs[(s,v,a)]
            reflected[inds]=value
            if v==0:
                az=geometry[inds,2]
                reflected[inds,1]=value[1]*np.cos(np.deg2rad(2*az))
                reflected[inds,2]=-value[1]*np.sin(np.deg2rad(2*az))
                reflected[np.asarray(inds)[az%90.==0],2]=0.
    return bare,reflected


def replace_volume(orders,ground_first,bare,solar_side):
    """Preserve the observer-side and both-side reflection, each exactly once."""
    result=np.array(orders,dtype=float,copy=True)
    expected=result.shape[1:]
    if expected!=np.shape(ground_first) or expected!=np.shape(bare) or expected!=np.shape(solar_side):
        raise ValueError("Inconsistent Stokes directions for order-1 substitution")
    result[0]=np.asarray(ground_first)+bare+solar_side
    return result
