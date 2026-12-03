"""Single-event underwater volume sources; public arrays are always host FP64."""
from dataclasses import dataclass
import numpy as np

from . import kernels as k
from .fields import Samples, YieldProfile, axis, directions, raman_budget
from .spectral import DOMAIN, FOUR_PI, Morrison, trap_weights
from .units import PHOTONS_PER_J_NM


@dataclass
class Sources:
    depth_m: np.ndarray
    output_nm: np.ndarray
    outgoing: np.ndarray
    chl: np.ndarray
    cdom: np.ndarray
    raman: np.ndarray
    diagnostics: dict
    units: str = "W m-3 sr-1 nm-1"

    @property
    def total(self):
        return self.chl + self.cdom + self.raman


def _backend(name):
    if name == "cpu":
        return np
    if name != "cuda":
        raise ValueError("Supported source backends are cpu and cuda")
    try:
        import cupy
        if cupy.cuda.runtime.getDeviceCount() < 1:
            raise RuntimeError("No CUDA device")
    except (ImportError, OSError, RuntimeError) as e:
        raise RuntimeError("CUDA source backend unavailable") from e
    return cupy


def _host(a, xp):
    return a if xp is np else xp.asnumpy(a)


def _grid_matrices(incoming, outgoing):
    return np.array([[k.matrix(inc, out) for inc in incoming] for out in outgoing])


def _raman_source(plan, s, outgoing, xp):
    nz, nx = s.e0.shape
    result = np.empty((nz, len(plan.output_nm), len(outgoing), 3))
    incident = xp.asarray(s.incident) if s.incident is not None else None
    beam = xp.asarray(s.beam) if s.beam is not None else None
    beam_groups = []
    if beam is not None:
        unique, group = np.unique(s.beam_dirs, axis=0, return_inverse=True)
        beam_groups = [(d, np.flatnonzero(group == i)) for i, d in enumerate(unique)]
    # Keep direction-pair matrices independent of depth and wavelength. Bound
    # temporary memory when a caller supplies a high-resolution angular grid.
    for start in range(0, len(outgoing), 16):
        out = outgoing[start:start+16]
        if incident is None:
            angular = xp.zeros((nz, nx, len(out), 3), dtype=float)
        else:
            angular = k.project(s.solid, _grid_matrices(s.angular, out), incident, xp)
        for d, indices in beam_groups:
            # Each spectral beam uses its own exact direction; no angle binning.
            pick = xp.asarray(indices)
            m = xp.asarray(_grid_matrices([d], out)[:, 0])
            angular[:, pick] += xp.einsum("oab,zxb->zxoa", m, beam[:, pick]) / FOUR_PI
        result[:, :, start:start+len(out)] = _host(k.integrate(plan.raman_weights, angular, xp), xp)
    return result


def _fluorescence(plan, s, outgoing, y, constituent, xp):
    is_chl = constituent == "chl"
    weights = plan.chl_weights if is_chl else plan.cdom_weights
    w = plan.chl_interval if is_chl else plan.cdom_interval
    active = w > 0.
    w = w[active]
    excitation = plan.excitation_nm[active]
    incident = s.e0[:, active] * s.coefficient("a_phyto" if is_chl else "a_cdom", active)
    intensity = _host(k.integrate(weights[:, active], xp.asarray(incident), xp), xp)
    photons = w * excitation * PHOTONS_PER_J_NM
    absorbed_photons = incident @ photons
    absorbed_energy = incident @ w
    if is_chl:
        intensity *= y[:, None]
        # Integrated emission budget for the entire finite window, even when
        # the user requests only one output in the far wing of the band.
        em = np.linspace(*DOMAIN, 3081)
        p = np.array([k.chl_density(v) for v in em])
        measure = trap_weights(em) * p
        emitted_photons = y * absorbed_photons * measure.sum()
        emitted_energy = y * (incident @ (w * excitation)) * (measure/em).sum()
    else:
        emitted_photons = incident @ (photons * plan.cdom_photon_budget[active])
        emitted_energy = incident @ (w * plan.cdom_energy_budget[active])
    if (np.any(emitted_energy > absorbed_energy * (1.+1e-10)) or
            np.any(emitted_photons > absorbed_photons * (1.+1e-10))):
        raise ValueError(f"{constituent} emitted photon or energy budget exceeds absorption")
    result = np.zeros((len(s.depth), len(plan.output_nm), len(outgoing), 3))
    result[..., 0] = intensity[:, :, None]
    budget = dict(absorbed_photons_m3_s=absorbed_photons, absorbed_energy_W_m3=absorbed_energy,
                  emitted_photons_m3_s=emitted_photons, emitted_energy_W_m3=emitted_energy)
    return result, budget


def compute_sources(plan, depth_m, outgoing, field=None, *, yield_profile=None, backend="cpu"):
    """Return generated I,Q,U at physical depths and outgoing directions, without transport.

    depth_m can be a subset of the input field's physical depth range. Each
    component has shape [depth,output_nm,outgoing,3]. Directions are (mu,phi).
    Inputs must be elastic SI fields; the result cannot be fed back as excitation.
    """
    xp = _backend(backend)
    depth = axis(depth_m, "requested depth_m")
    if depth[0] < 0:
        raise ValueError("Underwater depth cannot be negative")
    out = directions(outgoing)
    opt = plan.options
    if (opt.chl == "prescribed") != isinstance(yield_profile, YieldProfile):
        raise ValueError("Supply a YieldProfile exactly when Chl mode is prescribed")
    if yield_profile is not None and not isinstance(yield_profile, YieldProfile):
        raise ValueError("Invalid yield profile")
    diag = dict(event_order="single_event", backend=backend, coverage_policy="require_planned_excitation",
                excitation_nm=plan.excitation_nm, elastic_solve_nm=plan.elastic_solve_nm,
                raman_coverage=plan.raman_coverage,
                quadrature_tail_cutoff_kernel_mass=plan.shift_cutoff_mass,
                cdom_nominal_excitation_omitted_nm=[310., 330.] if opt.cdom == "hawes" else None,
                cdom_excitation_used_nm=[330., 490.] if opt.cdom == "hawes" else None)
    shape = (len(depth), len(plan.output_nm), len(out), 3)
    chl = cdom = raman = None
    if len(plan.excitation_nm):
        s = Samples(field, plan, depth)
        diag["scalar_irradiance_W_m2_nm"] = s.e0
        if s.e0_parts:
            diag["scalar_irradiance_components_W_m2_nm"] = s.e0_parts
        if opt.chl != "off":
            if opt.chl == "morrison":
                par = s.e0 @ plan.par_weights
                params = (opt.morrison or Morrison()).parameters
                y = np.array([k.morrison(p, *params) for p in par])
                diag["scalar_PAR_umol_m2_s"] = par
            elif opt.chl == "constant":
                y = np.full(len(depth), .02 if opt.constant_yield is None else opt.constant_yield)
            else:
                y = yield_profile.at(depth)
            diag["chl_yield"] = y
            chl, diag["chl_budget"] = _fluorescence(plan, s, out, y, "chl", xp)
        if opt.cdom != "off":
            cdom, diag["cdom_budget"] = _fluorescence(plan, s, out, None, "cdom", xp)
        if opt.raman != "off":
            diag["water_absorption_class"] = field.water_absorption_class
            diag["water_budget"] = raman_budget(
                plan.excitation_nm, s.coefficient("water_absorption"),
                s.coefficient("water_elastic_scattering"), field.water_absorption_class)
            raman = _raman_source(plan, s, out, xp)
    def complete(value):
        if value is None:
            return np.zeros(shape)
        if not np.isfinite(value).all():
            raise ArithmeticError("Nonfinite source result")
        return value
    return Sources(depth, plan.output_nm, out, complete(chl), complete(cdom), complete(raman), diag)

