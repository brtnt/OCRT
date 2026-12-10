"""Spherical atmospheric orders 1–4 for the hyperspectral FD Rayleigh LUT.

All output values are deterministic, dimensionless pi L/F0. The caller adds
the matched plane higher-order remainder and converts to reflectance/radiance.
The reflection of the direct Sun into the detector without atmospheric
scattering is not an atmospheric scattering order.
"""
from threading import Lock

import numpy as np

import moment_sos
import moment_first

_MOMENT_LOCK=Lock()


def default_grid():
    return moment_sos.Grid(solar_intervals=144,surface_mu_intervals=32,surface_phi_intervals=28,
                           per_layer=1,max_optical_per_panel=1,mu_gauss=20,phi_gauss=12,
                           slope_gauss=18,height_subdivisions=1)


def geometry_orders(spec,geometry_deg,wind,workers=4,grid=None):
    """Return order × direction × Stokes in the local optical meridian.

    One global optical solution per node and wind supplies every direction
    and SZA requested together. Each node has its own altitude-dependent gas
    absorption. Only band-integrated Stokes is returned.
    """
    geom=np.ascontiguousarray(geometry_deg,dtype=float)
    if geom.ndim!=2 or geom.shape[1]!=3 or geom.shape[0]==0 or not np.isfinite(geom).all():
        raise ValueError("Expected a nonempty N × 3 finite SZA, VZA, RAA array")
    if (np.any(geom[:,:2]<0) or np.any(geom[:,0]>85) or np.any(geom[:,1]>80)
            or not np.isfinite(wind) or wind<=0 or workers<1):
        raise ValueError("The daytime FD solver covers SZA 0–85°, VZA 0–80°, positive wind and workers")
    # With the Sun at zenith the atmosphere and the isotropic rough surface
    # are invariant under a common azimuth rotation. Stokes is expressed in
    # each ray's own meridian. Choose one meridian for all identical views.
    requested_count=len(geom)
    axis=geom[:,0]==0
    inverse=None
    if np.any(axis):
        geom=geom.copy()
        geom[axis,2]=np.where(geom[axis,1]==0,0.,90.)
        geom,inverse=np.unique(geom,axis=0,return_inverse=True)
    if grid is None: grid=default_grid()
    with _MOMENT_LOCK:
        orders,boundary=moment_sos.compute(spec,geom,wind=wind,workers=workers,grid=grid,
                                         max_order=4,return_first_boundary=True)
    bare,solar=moment_first.observer_volume(spec,geom,wind,workers=workers)
    result=moment_first.replace_volume(orders,boundary,bare,solar)
    if inverse is not None:
        axis=geom[:,0]==0
        result[:,axis,2]=0.
        result[:,axis & (geom[:,1]==0),1]=0.
        result=result[:,inverse]
    if result.shape!=(4,requested_count,3) or not np.isfinite(result).all():
        raise ArithmeticError("Invalid spherical Stokes")
    return result
