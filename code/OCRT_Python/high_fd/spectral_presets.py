"""Fixed oxygen-band budgets and the original adaptive PACE rule for the review LUT."""
from dataclasses import dataclass, replace

import numpy as np
from doublek7 import adaptive_selection, gas_depth, _physical_spec, _subset

PRESETS={'coarse':7,'fine':16,'max':32,'auto':None}
DEFAULT_PRESET='coarse'


def add_spectral_options(parser):
    parser.add_argument('--spectral-preset',choices=tuple(PRESETS),default=DEFAULT_PRESET,
                        help='Default coarse: seven representatives per resolved 1 nm O2 band.')
    parser.add_argument('--o2b-groups',type=positive_count,help='Override the total per band at 684–698 nm.')
    parser.add_argument('--o2a-groups',type=positive_count,help='Override the total per band at 748–781 nm.')


def positive_count(value):
    count=int(value)
    if not 1<=count<=10001:
        raise ValueError('The resolved input for a 1 nm band contains 10,001 spectral samples.')
    return count


def resolve_count(nm,preset,b_groups=None,a_groups=None):
    if preset not in PRESETS:
        raise ValueError(f'Unknown spectral preset {preset}')
    if 684<=nm<=698:
        override=b_groups
    elif 748<=nm<=781:
        override=a_groups
    else:
        return 1
    return PRESETS[preset] if override is None else positive_count(override)


def _raw_band(spectra,nm):
    band=spectra.groups(0.).band(nm)
    centers,_,layers,solar,z,_=spectra.assets[band]
    lo,hi=np.searchsorted(centers,[nm-.50000001,nm+.50000001])
    wave=centers[lo:hi]
    if len(wave)!=10001 or abs(wave[0]-(nm-.5))>1.e-9 or abs(wave[-1]-(nm+.5))>1.e-9:
        raise ValueError('Missing resolved 10,001-point spectrum within the 1 nm response')
    return wave,solar[lo:hi],layers[:,lo:hi],z


def _solar_projection(lines,raw_wave,solar):
    """Project the original trapezoidal TSIS energy onto linear wavelength basis functions."""
    x=lines['wave_nm']
    if len(x)<2 or np.any(np.diff(x)<=0.) or abs(x[0]-raw_wave[0])>1.e-9 or abs(x[-1]-raw_wave[-1])>1.e-9:
        raise ValueError('Solar projection requires ordered wavelength knots including both band edges')
    dx=np.diff(raw_wave)
    source=solar*(.5*(np.r_[0.,dx]+np.r_[dx,0.]))
    total=source.sum()
    # The two neighbouring wavelength knots share each raw trapezoidal mass.
    # Partition of unity conserves the integral of any constant field and the
    # interpolant integrates exactly against this same discrete solar spectrum.
    left=np.clip(np.searchsorted(x,raw_wave,side='right')-1,0,len(x)-2)
    t=np.clip((raw_wave-x[left])/(x[left+1]-x[left]),0.,1.)
    mass=(np.bincount(left,weights=source*(1.-t),minlength=len(x))
          +np.bincount(left+1,weights=source*t,minlength=len(x)))
    mass*=total/mass.sum()
    # Correct only the final rounding unit, leaving all physical weights positive.
    for index in (len(x)-1,int(np.argmax(mass)),len(x)//2,0):
        difference=total-mass.sum()
        if difference==0.:
            break
        mass[index]+=difference
    if np.any(mass<=0.) or abs(mass.sum()-total)>2*np.spacing(total):
        raise ArithmeticError('The projected solar quadrature did not conserve incoming energy')
    return dict(lines,weight_energy=mass,weight=mass/mass.sum())


def _project_adaptive(selection,raw_wave,solar):
    lines=_solar_projection(selection.line_spec,raw_wave,solar)
    if selection.count==1:
        anchor=dict(selection.anchor_spec,weight_energy=np.array([lines['weight_energy'].sum()]),
                    weight=np.ones(1))
    else:
        anchor=_subset(lines,selection.indices)
    return replace(selection,line_spec=lines,anchor_spec=anchor,energy_weights=lines['weight'])


def supported_lines(spectra,nm,spec,count):
    """Use recorded local spectroscopy where the original RTSOS grid has too few wavelengths."""
    centers,solar,layers,z=_raw_band(spectra,nm)
    np.testing.assert_allclose(z,spectra.z,rtol=0,atol=1.e-12)
    n=max(201,count)
    ids=np.rint(np.linspace(0,len(centers)-1,n)).astype(int)
    wave=centers[ids]
    widths=.5*(np.r_[0.,np.diff(wave)]+np.r_[np.diff(wave),0.])
    oxygen=np.asarray(layers[:,ids].T,dtype=float)
    other=sum(spectra._gas(k,wave) for k in ('no2','co2','ch4'))
    return _physical_spec(spectra,spec,wave,oxygen,other,widths*solar[ids]),widths/widths.sum()


@dataclass
class FixedSelection:
    line_spec: dict
    anchor_spec: dict
    ids: np.ndarray
    mass: np.ndarray
    mapping: np.ndarray
    ils_weights: np.ndarray
    rule: str
    grid_source: str

    @property
    def count(self):
        return len(self.ids)

    @property
    def energy_weights(self):
        return self.line_spec['weight']

    @property
    def anchor_depth(self):
        return gas_depth(self.anchor_spec)

    def integrate(self,values):
        # For linear wavelength reconstruction, integrating first gives the
        # same result and avoids allocating a large wavelength-by-view cube.
        return np.einsum('g,gdc->dc',self.mass,values)

    def reconstruct(self,depth,values):
        if len(depth)!=len(self.energy_weights) or not np.array_equal(depth,gas_depth(self.line_spec)):
            raise ValueError('Fixed profile mapping is defined on its input spectral grid')
        if self.mapping is None:
            return values
        return np.einsum('ga,adc->gdc',self.mapping,values)

    def metadata(self):
        return dict(count=self.count,reason=self.rule,grid_source=self.grid_source,
                    anchor_wave_nm=self.anchor_spec['wave_nm'].tolist(),anchor_depth=self.anchor_depth.tolist(),
                    fine_grid_samples=len(self.energy_weights),representative_energy_weights=self.mass.tolist())


def select_band(spectra,nm,spec,preset=DEFAULT_PRESET,b_groups=None,a_groups=None):
    count=resolve_count(nm,preset,b_groups,a_groups)
    auto=adaptive_selection(spectra,nm,spec)
    if not (684<=nm<=698 or 748<=nm<=781):
        return auto
    raw_wave,solar,_,_=_raw_band(spectra,nm)
    if count is None or count==auto.count:
        return _project_adaptive(auto,raw_wave,solar)
    if count==1:
        single=adaptive_selection(spectra,nm,spec,monochromatic=True)
        return _project_adaptive(single,raw_wave,solar)
    from fixed_groups import select_fixed
    lines,ils=auto.line_spec,auto.ils_weights
    source='local gas data at the original RTSOS spectral grid'
    if count>len(lines['weight']):
        lines,ils=supported_lines(spectra,nm,spec,count)
        source='resolved local gas table, resampled to supply distinct wavelengths'
    lines=_solar_projection(lines,raw_wave,solar)
    if count==len(lines['weight']):
        return FixedSelection(lines,lines,np.arange(count),lines['weight'],None,ils,'all line samples',source)
    ids,mass,mapping=select_fixed(lines,count,rule='transmission',return_mapping=True)
    return FixedSelection(lines,_subset(lines,ids),ids,mass,mapping,ils,'transmission',source)
