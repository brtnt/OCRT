"""One-nm Rayleigh FD spectral quadrature and signed Stokes reconstruction.

The standard FD makes one transport solve in the continuum and seven per
oxygen band. In the strong-line branch Double-K reconstructs the line
radiances in gas optical depth. Elsewhere in the oxygen windows a fixed
budget selects line profiles using their vertical transmittance.
"""
from dataclasses import dataclass
from functools import lru_cache
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

# RTSOS PACE simulator WV_LBL_GRID: first sample is an increment past each edge.
_O2_SEGMENTS = ((666., .5, 40), (686., .005, 2800), (700., .01, 5100),
                (751., .5, 14), (758., .005, 4400), (780., .01, 7600))
TARGET_OFFSETS = np.array([0., .1, .5, 1., 3., 5., 10.])
AIRMASSES = np.array([1., 1.5, 2., 3., 4., 6., 8., 12., 16.])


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


def _features(gas,ray,mass):
    """Surface transmission and Rayleigh-weighted midpoint transmission through gas."""
    over=np.cumsum(gas[:,::-1],axis=1)[:,::-1]
    # Mid-shell optical depths assume uniform extinction within each shell.
    mid=over-.5*gas
    fraction=mass@ray
    if fraction.sum()<=0. or np.any(ray.sum(axis=1)<=0.):
        raise ValueError('Positive Rayleigh scattering is required for this FD transmission rule.')
    scale=ray.sum(axis=1)/fraction.sum()
    fraction=fraction/fraction.sum()
    ground=np.exp(-over[:,:1]*AIRMASSES[None,:])
    above=(np.exp(-mid[:,:,None]*AIRMASSES[None,None,:])
           *np.sqrt(fraction)[None,:,None]*scale[:,None,None])
    features=np.concatenate((ground,above.reshape(len(gas),-1)),axis=1)
    return features-features[0]


def _transmission(gas,ray,mass,count,preserve):
    # Greedily add the point with the largest energy-weighted optical
    # reconstruction residual. Every line is reconstructed on the nearest
    # segment between two actual optical profiles in transmission space.
    # The number of transported states is exactly count.
    f=_features(gas,ray,mass)
    norm=np.einsum('ij,ij->i',f,f)
    fixed=list(preserve)
    if not fixed:
        mean=mass@f
        first=int(np.argmin(norm-2*(f@mean)))
        fixed=[first]
    ids=[]
    distance=[]
    left=np.zeros(len(gas),dtype=int)
    right=left.copy()
    fraction=np.zeros(len(gas))
    best=np.full(len(gas),np.inf)
    chosen=np.zeros(len(gas),dtype=bool)
    for j in range(count):
        if j<len(fixed):
            idx=int(fixed[j])
        else:
            score=mass*best
            score[chosen]=-1.
            idx=int(np.argmax(score))
        chosen[idx]=True
        dist=np.maximum(norm+norm[idx]-2*(f@f[idx]),0.)
        if j==0:
            best=dist.copy()
        for i,old in enumerate(ids):
            separation=dist[old]
            if separation<=0.:
                continue
            projection=.5*(distance[i]+separation-dist)
            ratio=np.clip(projection/separation,0.,1.)
            error=np.maximum(distance[i]-2*ratio*projection+ratio**2*separation,0.)
            better=error<best
            best[better]=error[better]
            left[better]=i
            right[better]=j
            fraction[better]=ratio[better]
        ids.append(idx)
        distance.append(dist)
    mapping=np.zeros((len(gas),count))
    rows=np.arange(len(gas))
    mapping[rows,left]=1.-fraction
    mapping[rows,right]+=fraction
    # A representative reproduces its own absorption, wavelength and Stokes
    # even in the presence of optically indistinguishable spectra.
    mapping[ids,:]=0.
    mapping[ids,np.arange(count)]=1.
    return np.array(ids),mapping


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


@dataclass
class Band:
    """Optical data for the native worker and reconstruction for one output band."""
    wave_nm: np.ndarray
    oxygen_depth: np.ndarray
    f0: float
    weights: np.ndarray
    line_depth: np.ndarray | None = None
    anchor_depth: np.ndarray | None = None

    def integrate(self, anchor_piL_F0):
        fields = np.asarray(anchor_piL_F0, dtype=float)
        if fields.ndim != 3 or fields.shape[0] != len(self.wave_nm) or fields.shape[2] != 3:
            raise ValueError("Expected one [direction, IQU] field per representative")
        if self.line_depth is not None:
            fields = _reconstruct_at(self.line_depth, self.anchor_depth, fields, self.line_depth.max())
        return np.einsum("g,gdc->dc", self.weights, fields)


class SpectralInputs:
    """Read a checkout's gas, F0 and AFGL inputs; all computations use local data."""
    def __init__(self, core):
        core = Path(core).resolve()
        self.data = core.parent / "OCRT_Inelastic" / "data"
        self.f0 = dict(np.loadtxt(self.data / "solar" / "f0_tsis_1nm.txt"))
        afgl = np.loadtxt(core / "inputs" / "afgl_atm" / "afgl_usstd76.dat")
        self.z = afgl[:, 0]
        self.gas = {}
        for gas, i in (("o2", 6), ("no2", 8), ("co2", 7), ("ch4", 9)):
            spectrum = np.loadtxt(core / "inputs" / "xsec" / f"xsec_{gas}.dat")
            axis, cross = spectrum[0], spectrum[1:]
            if len(cross) != len(self.z) or axis[0] > 350 or axis[-1] < 1100:
                raise ValueError(f"Incomplete absorption table for {gas}")
            n = (afgl[:, 3] * afgl[:, i] * 1e-6)[:, None]
            # Exact layer integral of the product of two linear profiles.
            depth = (2*cross[:-1]*n[:-1] + cross[:-1]*n[1:] + cross[1:]*n[:-1] + 2*cross[1:]*n[1:]) * (np.diff(self.z)[:, None]*1e5/6.)
            self.gas[gas] = axis, depth
        sys.path.insert(0, str(core.parent / "OCRT_Python"))
        try:
            from ocrt_py.rayleigh import tau_rayleigh_bodhaine
            from ocrt_py.molprofile import us62_layer_fraction
        finally:
            sys.path.pop(0)
        self.rayleigh_tau = tau_rayleigh_bodhaine
        self.fraction = np.array([us62_layer_fraction(a,b) for a,b in zip(self.z[:-1],self.z[1:])])
        loader = importlib.util.spec_from_file_location("fd_gas_bands", core / "scripts" / "inelastic_gas_bands.py")
        gas_module = importlib.util.module_from_spec(loader)
        loader.loader.exec_module(gas_module)
        self.read_spectrum = gas_module._spectrum
        self.gas_data = self.data / "gas_bands"
        self.assets = json.loads((self.gas_data/"spectra.json").read_text(encoding="utf8"))["assets"]
        self.resolved = {}

    def _depth(self, name, wave):
        axis, layers = self.gas[name]
        return np.stack([np.interp(wave, axis, level) for level in layers], axis=1)

    @lru_cache(maxsize=751)
    def band(self, nm):
        """Create the overlap-free 1 or 7 representative states for an integer bin."""
        if not 350 <= nm <= 1100 or nm != int(nm):
            raise ValueError("Expected an integer band centre between 350 and 1100 nm")
        key = "o2b" if 684 <= nm <= 698 else ("o2a" if 748 <= nm <= 781 else None)
        if key is None:
            wave = np.array([float(nm)])
            return Band(wave, self._depth("o2", wave), float(self.f0[nm]), np.ones(1))
        if key not in self.resolved:
            self.resolved[key] = self.read_spectrum(self.gas_data, self.assets[key])
        fine, _, layers, solar, z, _ = self.resolved[key]
        if not np.allclose(z, self.z, rtol=0., atol=1e-12):
            raise ValueError("Resolved oxygen and AFGL layer altitudes differ")
        lo, hi = np.searchsorted(fine, [nm-.50000001,nm+.50000001])
        raw_wave, raw_solar = fine[lo:hi], solar[lo:hi]
        if len(raw_wave) != 10001:
            raise ValueError(f"Incomplete resolved oxygen data within {nm} ± 0.5 nm")
        knots = []
        for start, step, count in _O2_SEGMENTS:
            axis = start + step*np.arange(1, count+1)
            knots.extend(axis[(axis>nm-.5) & (axis<nm+.5)])
        wave = np.r_[nm-.5,knots,nm+.5]
        # Weak bands whose reference grid has fewer than seven points need
        # the original fine spectroscopy for the fixed seven-state solve.
        if len(wave) < 7:
            ids = np.rint(np.linspace(0,len(raw_wave)-1,201)).astype(int)
            wave = raw_wave[ids]
            oxygen = np.asarray(layers[:,lo:hi][:,ids].T, dtype=float)
        else:
            left, right = max(0,lo-1), min(len(fine),hi+1)
            oxygen = np.column_stack([np.interp(wave, fine[left:right], row[left:right]) for row in layers])
        ray = np.stack([self.rayleigh_tau(float(w),1013.,45.,0.)*self.fraction for w in wave])
        other = sum(self._depth(gas, wave) for gas in ("no2","co2","ch4"))
        gas = (ray + oxygen + other) - ray
        depth = gas.sum(axis=1)
        dx = np.diff(wave)
        flat = .5*(np.r_[0.,dx]+np.r_[dx,0.])
        decision, _, _, _ = _optical_decision(depth,flat/flat.sum())
        line = _solar_projection({"wave_nm": wave},raw_wave,raw_solar)
        weights = line["weight"]
        energy = float(line["weight_energy"].sum())
        ids = _representative_indices(depth,7) if decision == 7 and len(knots)+2 >= 7 else None
        if ids is not None:
            return Band(wave[ids], oxygen[ids], energy, weights, depth, depth[ids])
        normalized = weights/weights.sum()
        ids, mapping = _transmission(np.maximum(gas,0.),ray,normalized,7,())
        mass = normalized @ mapping
        if np.any(mass<=0.) or not np.isclose(mass.sum(),1.,rtol=0.,atol=2e-12):
            raise ArithmeticError("Seven-state reconstruction did not conserve solar energy")
        return Band(wave[ids], oxygen[ids], energy, mass)
