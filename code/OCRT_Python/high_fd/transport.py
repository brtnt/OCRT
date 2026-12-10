"""Spherical IPSSM(4) transport and signed band radiance integration."""
import numpy as np
from doublek7 import gas_depth


def one_profile(spec, index):
    single=dict(spec)
    for name in ('wave_nm','weight_energy','tau_o2','tau_other','tau_rayleigh','tau_total'):
        single[name]=spec[name][index:index+1]
    single['weight']=np.ones(1)
    return single


def solve_sphere(spec, geometry, wind, backend, threads, *, first_volume=None):
    count=len(spec['wave_nm'])
    jobs=[(one_profile(spec,i),geometry,wind,threads) for i in range(count)]
    if backend=='cpu':
        from fd_spherical import geometry_orders
        return np.stack([geometry_orders(*job) for job in jobs])
    from gpu_moments import Transport
    from moment_first import observer_volume, replace_volume
    # The frozen native implementation uses a common reference meridian at the pole.
    # Build the same reduced set before evaluating independent CUDA work items.
    effective=geometry.copy()
    axis=effective[:,0]==0
    effective[axis,2]=np.where(effective[axis,1]==0,0.,90.)
    effective, inverse=np.unique(effective,return_inverse=True,axis=0)
    rays=Transport(spec,effective,wind)
    outputs=[]
    for i,(single,_,_,_) in enumerate(jobs):
        raw,boundary=rays.solve(i)
        bare,solar=(first_volume or observer_volume)(single,effective,wind,workers=threads)
        orders=replace_volume(raw,boundary,bare,solar)
        pole=effective[:,0]==0
        orders[:,pole,2]=0.
        orders[:,pole & (effective[:,1]==0),1]=0.
        outputs.append(orders[:,inverse])
    return np.stack(outputs)


def centered_profile(spectra,nm):
    wave=np.array([float(nm)])
    oxygen=spectra._gas('o2',wave)
    other=sum(spectra._gas(k,wave) for k in ('no2','co2','ch4'))
    ray=spectra.ray(nm)
    return dict(z_edges_km=spectra.z, wave_nm=wave, weight=np.ones(1),
                weight_energy=np.array([spectra.f0[nm]]), tau_o2=oxygen,tau_other=other,
                tau_rayleigh=ray[None,:],tau_rayleigh_ref=ray,
                tau_total=ray[None,:]+oxygen+other,o2_column=spectra.o2col)


def integrate_radiance(selection, complete_anchors):
    """Solar-weighted band pi L/F0, with [representative, direction, IQU] input."""
    if hasattr(selection,'integrate'):
        return selection.integrate(complete_anchors)
    fields=selection.reconstruct(gas_depth(selection.line_spec),complete_anchors)
    return np.einsum('g,gdc->dc',selection.energy_weights,fields)
