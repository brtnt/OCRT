"""RTSOS-style adaptive spectral reconstruction for the IPSSM(4) correction.

The optical coordinate is vertical absorbing-gas optical depth, summed over
all layers. Stokes vectors here are in pi L/F0, so the existing positive
solar-energy weights remain in the outer spectral quadrature.
"""
from dataclasses import dataclass
import numpy as np


TARGET_OFFSETS = np.array([0., .1, .5, 1., 3., 5., 10.])
# (starting edge, step, sample count) from RTSOS WV_LBL_GRID.f90:10–46.
# The first sample of each original segment is one step past the starting
# edge; the preceding segment supplies the value at that edge.
_O2_SEGMENTS = ((666., .5, 40), (686., .005, 2800), (700., .01, 5100),
                (751., .5, 14), (758., .005, 4400), (780., .01, 7600))


def gas_depth(spec):
    """Return vertical gas optical depth for each existing Rayleigh FD group."""
    return (np.asarray(spec["tau_total"]) - np.asarray(spec["tau_rayleigh"])).sum(axis=1)


def _representative_indices(depth, count):
    """Mirror RTSOS's first candidate and up to two duplicate retries."""
    selected = []
    for target in np.min(depth) + TARGET_OFFSETS[:count]:
        near = np.argsort(np.abs(depth-target), kind="stable")[:3]
        choice = near[0]
        if selected and abs(depth[choice]-depth[selected[-1]]) < 1.e-6:
            alternatives = [j for j in near[1:] if abs(depth[j]-depth[selected[-1]]) > 1.e-6]
            if not alternatives:
                return None
            choice = alternatives[0]
        # The original finally uses MINLOC over the full table for the
        # selected optical value; choose the first index at this depth.
        selected.append(int(np.argmin(abs(depth - depth[choice]))))
    return np.asarray(selected)


def _optical_decision(depth, ils_weights, monochromatic=False):
    depth, w = np.asarray(depth, dtype=float), np.asarray(ils_weights, dtype=float)
    if depth.ndim!=1 or w.shape!=depth.shape or not len(depth) or not np.isfinite(depth).all() or np.any(depth<0):
        raise ValueError("Expected one nonnegative gas optical depth per spectral sample.")
    if not np.isfinite(w).all() or np.any(w<0.) or not np.isclose(w.sum(),1.,rtol=1.e-12,atol=0.):
        raise ValueError("The ILS weights must be nonnegative and add up to one.")
    low, high = float(depth.min()), float(depth.max())
    # Use the local Fortran definition -ln(<exp(-tau)>_ILS). This equivalent
    # expression also remains finite for wholly opaque optical inputs.
    floor=float(depth[w>0].min())
    effective = floor - np.log(w[w>0] @ np.exp(-(depth[w>0]-floor)))
    count=1
    if effective>.01 and low<1. and high-low>.2:
        count=3 if high<.5 else (5 if high<5. else 7)
    return (1 if monochromatic else count), float(effective), low, high


def _physical_spec(spectra, base, wave, oxygen, other, energy):
    ray=np.stack([spectra.ray(v) for v in wave])
    return dict(base, wave_nm=wave, weight_energy=energy, weight=energy/energy.sum(),
                tau_rayleigh=ray, tau_o2=oxygen, tau_other=other, tau_total=ray+oxygen+other)


def _lines(spectra, nm, spec):
    """Get local gas profiles on the RTSOS wavelength knots for a flat 1 nm ILS."""
    key = "o2b" if 684<=nm<=698 else ("o2a" if 748<=nm<=781 else None)
    if key is None:
        if len(spec["weight"]) != 1:
            raise ValueError("Expected one FD profile outside the resolved oxygen intervals.")
        return spec, np.ones(1)
    if key not in spectra.assets:
        groups=spectra.groups(0.)
        if groups.band(nm) != key:
            raise ValueError(f"Missing resolved {key} spectroscopy for {nm} nm.")
        info=groups._meta["assets"][key]
        spectra.assets[key]=spectra.module._spectrum(groups.directory, info)
    fine, _, layers, solar, z, _ = spectra.assets[key]
    if not np.allclose(z, spec["z_edges_km"], atol=1.e-12, rtol=0.):
        raise ValueError("Oxygen spectroscopy and scattering profiles use different shell boundaries.")
    knots=[]
    for start,step,count in _O2_SEGMENTS:
        axis = start + step*np.arange(1,count+1)
        knots.extend(axis[(axis>nm-.5) & (axis<nm+.5)])
    wave=np.r_[nm-.5, knots, nm+.5]
    if wave[0]<fine[0]-1.e-10 or wave[-1]>fine[-1]+1.e-10 or np.any(np.diff(wave)<=0.):
        raise ValueError(f"Missing or unordered oxygen fine grid at {nm} nm.")
    # Slice the source range before doing the 39 independent interpolations.
    lo=max(0, np.searchsorted(fine, wave[0], side="left")-1)
    hi=min(len(fine), np.searchsorted(fine, wave[-1], side="right")+1)
    f=fine[lo:hi]
    oxygen=np.column_stack([np.interp(wave, f, row[lo:hi]) for row in layers])
    other=sum(spectra._gas(k,wave) for k in ("no2","co2","ch4"))
    dx=np.diff(wave)
    widths=.5*(np.r_[0.,dx]+np.r_[dx,0.])
    energy=widths*np.interp(wave, f, solar[lo:hi])
    return _physical_spec(spectra,spec,wave,oxygen,other,energy), widths/widths.sum()


def _subset(spec, ids):
    ans=dict(spec)
    for key in ("wave_nm","weight_energy","tau_o2","tau_rayleigh","tau_total","tau_other"):
        ans[key]=np.asarray(spec[key])[ids]
    ans["weight"]=ans["weight_energy"]/ans["weight_energy"].sum()
    return ans


@dataclass
class AdaptiveSelection:
    """Spectral state for the requested geometry, with a selection independent of Stokes."""
    nm: int
    source: str
    count: int
    requested_count: int
    reason: str
    effective_tau: float
    min_tau: float
    max_tau: float
    line_spec: dict
    ils_weights: np.ndarray
    energy_weights: np.ndarray
    anchor_spec: dict
    anchor_depth: np.ndarray
    indices: object

    def reconstruct(self, target_depth, signed_anchor_delta):
        return _reconstruct_at(target_depth,self.anchor_depth,signed_anchor_delta,self.max_tau)

    def metadata(self):
        axis=np.asarray(self.line_spec["wave_nm"])
        return dict(nm=int(self.nm), anchor_source=self.source, count=self.count,
                    requested_count=self.requested_count, reason=self.reason,
                    effective_tau=self.effective_tau, minimum_tau=self.min_tau, maximum_tau=self.max_tau,
                    fine_grid_samples=len(axis), fine_grid_steps_nm=np.unique(np.round(np.diff(axis),9)).tolist(),
                    anchor_wave_nm=self.anchor_spec["wave_nm"].tolist(), anchor_depth=self.anchor_depth.tolist(),
                    indices=None if self.indices is None else self.indices.tolist(),
                    selector_weighting="normalized ILS only; current 1 nm response is flat",
                    band_weighting="normalized trapezoid widths times local TSIS F0")


def adaptive_selection(spectra, nm, spec, *, monochromatic=False, anchor_source="line_grid"):
    """Select the actual local 1/3/5/7 RTSOS branch for a prepared 1 nm FD band.

    The non-grey tests use unscaled vertical absorbing-gas optical depths
    and the ILS, independently of solar energy or viewing air mass. With
    line_grid (default) representative profiles are actual line samples.
    Using fd instead picks representative profiles from the existing FD
    groups for multi-point branches, preserving the earlier 687/761 test.
    Outside FD's resolved oxygen intervals its sole available spectrum is
    reused; sub-nm optical variability cannot be tested from that input.
    """
    if anchor_source not in ("line_grid","fd"):
        raise ValueError("anchor_source must be 'line_grid' or 'fd'.")
    if nm != int(nm) or not 350<=nm<=1100:
        raise ValueError("The FD grid covers integer band centres between 350 and 1100 nm.")
    line,ils=_lines(spectra,nm,spec)
    depth=gas_depth(line)
    count,eff,low,high=_optical_decision(depth,ils,monochromatic)
    requested=count
    source=line if anchor_source=="line_grid" else spec
    origin_depth=depth if anchor_source=="line_grid" else gas_depth(spec)
    ids=_representative_indices(origin_depth,count) if count>1 else None
    reason="optical_threshold"
    if monochromatic:
        reason="monochromatic"
    elif len(depth)==1:
        reason="fd_single_state"
    elif count>1 and ids is None:
        reason="duplicate_fallback"
        count=1
    if count==1:
        if len(depth)==1:
            anchor=line
            ids=np.array([0],dtype=int)
        else:
            # Even in the MONOCHROMATIC_FLAG branch, the PACE source selects
            # the optical/scattering wavelength nearest the band centre and
            # inserts a layer-wise ILS-arithmetic mean of gas optical depth.
            # See 1207-1209, 1243–1253 of main_PACE_Simulator_DoubleK.f90.
            center=np.argmin(abs(line["wave_nm"]-nm))
            anchor=_physical_spec(spectra,spec,line["wave_nm"][center:center+1],
                                  np.sum(ils[:,None]*line["tau_o2"],axis=0,keepdims=True),
                                  np.sum(ils[:,None]*line["tau_other"],axis=0,keepdims=True),
                                  np.array([line["weight_energy"].sum()]))
            ids=None
    else:
        anchor=_subset(source,ids)
    return AdaptiveSelection(nm, anchor_source,count,requested,reason,eff,low,high,line,ils,line["weight"],
                             anchor,gas_depth(anchor),ids)


def _arrays(depth, indices, anchor_delta):
    x = np.asarray(depth, dtype=float)
    ids = np.asarray(indices)
    values = np.asarray(anchor_delta, dtype=float)
    if (x.ndim != 1 or not np.isfinite(x).all() or np.any(x < 0.) or ids.shape != (7,)
            or not np.issubdtype(ids.dtype, np.integer) or np.any(ids < 0) or np.any(ids >= len(x))):
        raise ValueError("Expected a finite nonnegative optical coordinate and seven valid indices.")
    knots = x[ids]
    if not np.all(np.diff(knots) > 0.):
        raise ValueError("The seven nominal absorption coordinates must be strictly ordered.")
    if values.ndim != 3 or values.shape[0] != 7 or values.shape[-1] != 3 or not np.isfinite(values).all():
        raise ValueError("Expected finite signed correction [7, direction, IQU].")
    return x, ids, knots, values


def _shape(knots, intensity, maximum):
    """Reference subroutine DOUBLEKPARA_EVALUATION, including its fallbacks."""
    magnitude = np.abs(intensity)
    if np.any(magnitude[:3] < 1.e-10):
        return np.zeros(len(knots)-1), None
    with np.errstate(divide="ignore", invalid="ignore"):
        slopes = np.log(magnitude[:-1] / magnitude[1:]) / np.diff(knots)
    # The source uses a zero rate on a rising interval and turns off the
    # short-interval power-law form if it finds any rising interval.
    rising = np.any(slopes < 0.)
    slopes = np.maximum(slopes, 0.)
    # A later pair of exact zeros makes the original log(0/0) undefined.
    # Continuation of a zero exponentially weighted lower anchor is zero;
    # choose a finite rate of zero for the wholly zero interval.
    slopes[np.isnan(slopes)] = 0.
    if rising:
        return slopes, None

    log_ratio = np.log(magnitude[0] / magnitude[1])
    next_log_ratio = np.log(magnitude[1] / magnitude[2])
    if next_log_ratio <= 0.:
        return slopes, None
    ratio = log_ratio / next_log_ratio
    if ratio > 12.:
        return slopes, None

    def equation(a):
        return (knots[1] + a)**(ratio + 1) - (knots[0] + a) * (knots[2] + a)**ratio

    lo, hi = 0., min(maximum, 1.)
    flo = equation(lo)
    if flo * equation(hi) >= 0.:
        return slopes, None
    for _ in range(100):
        alpha = .5 * (lo + hi)
        fmid = equation(alpha)
        # The local Fortran bisection tests the absolute function value.
        if abs(fmid) < 1.e-6:
            beta = -log_ratio / np.log((knots[0] + alpha) / (knots[1] + alpha))
            return slopes, (alpha, beta)
        if flo * fmid < 0.:
            hi = alpha
        else:
            lo, flo = alpha, fmid
    raise ArithmeticError("The reference power-law root failed to converge.")


def reconstruct(gas_tau, indices, signed_anchor_delta):
    """Use RTSOS spectral shape and component anchors on a signed correction.

    Output is [all groups, directions, IQU]. The shape parameters are fitted
    using |I| alone. The power-law branch scales each first component anchor
    over the first two intervals; otherwise each lower component anchor is
    multiplied by a common exponential attenuation. The final interval is
    continued beyond the seventh depth. No angular or spectral smoothing is
    applied and no held-out spherical values enter the fit.
    """
    x, _, knots, values = _arrays(gas_tau, indices, signed_anchor_delta)
    return _reconstruct_at(x,knots,values,x.max())


def _reconstruct_at(gas_tau, knots, signed_anchor_delta, maximum):
    """Reconstruct 1/3/5/7 signed vectors at arbitrary output opacities."""
    x=np.asarray(gas_tau, dtype=float)
    knots=np.asarray(knots, dtype=float)
    values=np.asarray(signed_anchor_delta,dtype=float)
    count=len(knots)
    if (x.ndim!=1 or not len(x) or not np.isfinite(x).all() or np.any(x<0.)
            or knots.ndim!=1 or count not in (1,3,5,7)
            or np.any(knots<0.) or not np.all(np.isfinite(knots))
            or values.ndim!=3 or values.shape[0]!=count or values.shape[-1]!=3
            or not np.isfinite(values).all()):
        raise ValueError("Expected nonnegative optical depths and 1/3/5/7 finite signed IQU profiles.")
    if count==1:
        # PACE repeats the single solution at every subwavelength.
        return np.repeat(values,len(x),axis=0)
    if np.any(np.diff(knots)==0):
        raise ValueError("Adjacent multiple representative profiles have identical absorption strength.")
    if np.all(np.diff(knots)>0):
        left=np.clip(np.searchsorted(knots, x, side="right")-1,0,count-2)
    else:
        # When two target levels exceed the largest available opacity, the
        # original MINLOC duplicate retry may choose a lower final knot.
        nearest=np.argmin(abs(x[:,None]-knots),axis=1)
        left=np.clip(nearest-(x<knots[nearest]).astype(int),0,count-2)
    distance = x - knots[left]
    output = np.empty((len(x), values.shape[1], 3))
    for j in range(values.shape[1]):
        slopes, power = _shape(knots, values[:, j, 0], maximum)
        # Setting the factor to one at distance zero also handles a finite
        # anchor directly adjacent to an I=0 anchor (infinite rate).
        factor = np.ones_like(x)
        moved = distance != 0.
        factor[moved] = np.exp(-slopes[left[moved]] * distance[moved])
        output[:, j] = values[left, j] * factor[:, None]
        if power is not None:
            alpha, beta = power
            low = left < 2
            factor = ((knots[0] + alpha) / (x[low] + alpha))**beta
            output[low, j] = values[0, j] * factor[:, None]
    return output
