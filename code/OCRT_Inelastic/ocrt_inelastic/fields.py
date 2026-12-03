"""Explicit physical input contracts for the standalone source calculation."""
from dataclasses import dataclass
import csv

import numpy as np

from . import kernels as k
from .spectral import DOMAIN, FOUR_PI, MIN_EXCITATION_NM, match_wavelengths, raman_window_masses


@dataclass(frozen=True)
class FieldConvention:
    wavelength: str = "nm"
    depth: str = "m_down"
    radiance: str = "W m-2 sr-1 nm-1"
    scalar_and_beam: str = "W m-2 nm-1"
    coefficient: str = "m-1"
    normalization: str = "absolute_energy"
    frame: str = "ocrt_meridian_perpendicular_mu_up_phi_rad"
    origin: str = "elastic_only"


SI = FieldConvention()


@dataclass
class ElasticField:
    depth_m: object
    wavelength_nm: object
    convention: FieldConvention
    # Either precomputed E0 (fluorescence only), or angular samples as below.
    scalar_irradiance: object = None
    directions: object = None
    solid_angle_sr: object = None
    scattered_diffuse: object = None
    boundary_diffuse: object = None
    beam_stokes: object = None
    beam_direction: object = None
    a_phyto: object = None
    a_cdom: object = None
    water_absorption: object = None
    water_elastic_scattering: object = None
    water_absorption_class: str | None = None


def axis(values, name, surface=False):
    a = np.asarray(values, dtype=float)
    if a.ndim != 1 or not a.size or not np.isfinite(a).all() or np.any(np.diff(a) <= 0):
        raise ValueError(f"{name} must be finite, nonempty and strictly increasing")
    if surface and a[0] != 0.:
        raise ValueError(f"{name} must start at the surface (0 m)")
    return a


def directions(values):
    a = np.asarray(values, dtype=float)
    if a.ndim != 2 or a.shape[1] != 2 or not len(a) or not np.isfinite(a).all() or np.any(abs(a[:, 0]) > 1):
        raise ValueError("directions must be (mu,phi radians) with mu in [-1,1]")
    return a


def check_stokes(s):
    if (not np.isfinite(s).all() or np.any(s[..., 0] < 0) or
            np.any(np.hypot(s[..., 1], s[..., 2]) > s[..., 0] * (1. + 1e-12))):
        raise ValueError("Nonphysical incident Stokes intensity or linear polarization")
    return s


def interpolate_depth(z, values, target):
    """Linear interpolation on physical metres, never extrapolating."""
    if target[0] < z[0] or target[-1] > z[-1]:
        raise ValueError("Excitation/profile does not cover the requested physical depth")
    if np.array_equal(z, target):
        return values
    if len(z) == 1:
        return np.broadcast_to(values[:1], (len(target),) + values.shape[1:])
    right = np.clip(np.searchsorted(z, target, side="right"), 1, len(z)-1)
    f = ((target-z[right-1])/(z[right]-z[right-1])).reshape((-1,) + (1,)*(values.ndim-1))
    return values[right-1] * (1.-f) + values[right] * f


@dataclass(frozen=True)
class YieldProfile:
    depth_m: object
    yields: object

    @classmethod
    def from_csv(cls, path):
        with open(path, newline="", encoding="utf-8-sig") as f:
            r = csv.DictReader(f)
            if r.fieldnames != ["depth_m", "yield"]:
                raise ValueError("Yield CSV requires depth_m,yield")
            rows = list(r)
        return cls([float(row["depth_m"]) for row in rows], [float(row["yield"]) for row in rows])

    def at(self, target):
        target = axis(target, "requested profile depth_m")
        z = axis(self.depth_m, "profile depth_m", surface=True)
        y = np.asarray(self.yields, dtype=float)
        if y.shape != z.shape or not np.all((y >= 0) & (y <= 1)):
            raise ValueError("Prescribed yields must be finite and in [0,1]")
        return interpolate_depth(z, y, target)


def raman_budget(wavelength_nm, absorption, elastic_scattering, classification):
    """Pure-water loss ledger; no fitting or automatic classification of existing inputs."""
    x = np.atleast_1d(np.asarray(wavelength_nm, dtype=float))
    if x.ndim != 1 or not np.all((x >= MIN_EXCITATION_NM) & (x <= DOMAIN[1])):
        raise ValueError(f"Water Raman ledger requires wavelengths in {MIN_EXCITATION_NM}–1100 nm")
    if classification not in ("true_absorption_excludes_raman", "absorption_includes_raman_loss"):
        raise ValueError("Water absorption needs an explicit, known Raman-loss classification")
    removal = np.array([k.raman_removal(v) for v in x])
    a, b, bn = np.broadcast_arrays(np.asarray(absorption, dtype=float),
                                   np.asarray(elastic_scattering, dtype=float), removal)
    if a.shape[-1] != len(x) or not np.isfinite(a).all() or not np.isfinite(b).all() or min(a.min(initial=0), b.min(initial=0)) < 0:
        raise ValueError("Invalid water absorption or elastic scattering")
    included = classification == "absorption_includes_raman_loss"
    true_a = a-bn if included else a
    if np.any(true_a < 0):
        raise ValueError("Water absorption minus Raman removal would be negative")
    # Preserve the declared total in the 'includes' case, avoiding double removal.
    extinction = a+b if included else a+b+bn
    below, inside, above = raman_window_masses(x)
    return dict(nonradiative_absorption=true_a, elastic_scattering=b, photon_removal=bn,
                extinction=extinction, emission_below_330_kernel_mass=below,
                emission_in_window_kernel_mass=inside, emission_above_1100_kernel_mass=above)


class Samples:
    """Select explicit spectral dependencies; use common physical depth for all components."""
    def __init__(self, field, plan, depth):
        if not isinstance(field, ElasticField) or field.convention != SI:
            raise ValueError("Provide a physical elastic field with explicit absolute-SI convention")
        self.field = field
        self.depth = depth
        self.z = axis(field.depth_m, "field depth_m", surface=True)
        self.x = axis(field.wavelength_nm, "field wavelength_nm")
        if self.x[0] <= 0:
            raise ValueError("Field wavelengths must be positive vacuum nm")
        self.idx, present = match_wavelengths(self.x, plan.excitation_nm)
        if not present.all():
            missing = plan.excitation_nm[~present]
            raise ValueError(f"Missing {len(missing)} required excitation sample(s); "
                             f"first {missing[0]:g} nm, last {missing[-1]:g} nm")
        if depth[0] < self.z[0] or depth[-1] > self.z[-1]:
            raise ValueError("Insufficient physical depth coverage in elastic field")
        self.shape = (len(self.z), len(self.x))
        self.incident = self.angular = self.solid = self.beam = self.beam_dirs = None
        self.e0_parts = {}
        f = field
        angular_fields = (f.directions, f.solid_angle_sr, f.scattered_diffuse, f.boundary_diffuse,
                          f.beam_direction, f.beam_stokes)
        if f.scalar_irradiance is not None:
            if plan.options.raman != "off" or any(v is not None for v in angular_fields):
                raise ValueError("Scalar-only E0 is exclusive and cannot drive vector Raman")
            self.e0 = self.read(f.scalar_irradiance, (), "E0", nonnegative=True)
            return
        self.e0 = np.zeros((len(depth), len(self.idx)))
        if any(v is not None for v in angular_fields[:4]):
            self.angular = directions(f.directions)
            self.solid = np.asarray(f.solid_angle_sr, dtype=float)
            if (self.solid.shape != (len(self.angular),) or not np.all(self.solid > 0) or
                    not np.isclose(self.solid.sum(), FOUR_PI, rtol=1e-9, atol=0)):
                raise ValueError("Diffuse solid-angle weights must be positive and sum to 4*pi")
            for name, v in (("scattered_diffuse", f.scattered_diffuse),
                            ("unscattered_boundary_diffuse", f.boundary_diffuse)):
                if v is not None:
                    part = self.read(v, (len(self.angular), 3), "diffuse IQU", stokes=True)
                    self.e0_parts[name] = part[..., 0] @ self.solid
                    self.incident = part if self.incident is None else self.incident+part
            if self.incident is None:
                raise ValueError("Diffuse geometry requires a diffuse field")
            self.e0 += sum(self.e0_parts.values())
        if any(v is not None for v in angular_fields[4:]):
            self.beam = self.read(f.beam_stokes, (3,), "direction-integrated beam IQU", stokes=True)
            bd = np.asarray(f.beam_direction, dtype=float)
            if bd.shape == (2,):
                bd = np.broadcast_to(bd, (len(self.x), 2))
            if bd.shape != (len(self.x), 2):
                raise ValueError("Provide one beam direction or a direction per excitation wavelength")
            self.beam_dirs = directions(bd)[self.idx]
            self.e0_parts["direct_beam"] = self.beam[..., 0]
            self.e0 += self.e0_parts["direct_beam"]
        if self.beam is None and self.incident is None:
            raise ValueError("Supply E0, a direct beam or a diffuse field")

    def read(self, value, tail, name, uniform=False, nonnegative=False, stokes=False, active=None):
        if value is None:
            raise ValueError(f"Missing {name}")
        v = np.asarray(value, dtype=float)
        if uniform and (v.ndim == 0 or v.shape == (len(self.x),)):
            v = np.broadcast_to(v, self.shape)
        if v.shape != self.shape + tail:
            raise ValueError(f"{name} expected shape {self.shape + tail}, got {v.shape}")
        a = v[:, self.idx if active is None else self.idx[active]]
        if not np.isfinite(a).all():
            raise ValueError(f"{name} is not finite on required samples")
        if nonnegative and np.any(a < 0):
            raise ValueError(f"Negative {name}")
        if stokes:
            check_stokes(a)
        return interpolate_depth(self.z, a, self.depth)

    def coefficient(self, name, active=None):
        return self.read(getattr(self.field, name), (), name, uniform=True, nonnegative=True, active=active)

