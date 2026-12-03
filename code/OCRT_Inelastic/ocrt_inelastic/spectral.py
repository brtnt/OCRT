"""Spectral dependencies and one-event source operators in vacuum nm."""
from dataclasses import dataclass
from math import ceil, floor, isfinite
import numpy as np

from . import kernels as k
from .units import PAR_FACTOR

DOMAIN = (330., 1100.)
MIN_EXCITATION_NM = floor(k.raman_excitation_bounds(DOMAIN[0])[0])
FOUR_PI = 4. * np.pi


@dataclass(frozen=True)
class Morrison:
    phi_min: float = .03
    phi_max: float = .09
    Ek: float = 55.
    Et: float = 634.
    qI: float = .35

    def __post_init__(self):
        if not np.isfinite(k.morrison(0., *self.parameters)):
            raise ValueError("Invalid Morrison yields or PAR scales")

    @property
    def parameters(self):
        return self.phi_min, self.phi_max, self.Ek, self.Et, self.qI


@dataclass(frozen=True)
class Options:
    chl: str = "off"
    cdom: str = "off"
    raman: str = "off"
    constant_yield: float | None = None
    morrison: Morrison | None = None
    efficiency_scale: float | None = None

    def __post_init__(self):
        if self.chl not in ("off", "constant", "morrison", "prescribed"):
            raise ValueError("Unknown Chl mode")
        if self.cdom not in ("off", "hawes") or self.raman not in ("off", "water"):
            raise ValueError("Unknown CDOM or Raman mode")
        if self.constant_yield is not None and (
                self.chl != "constant" or not 0 <= self.constant_yield <= 1):
            raise ValueError("constant_yield requires constant mode and a value in [0,1]")
        if self.morrison is not None and (self.chl != "morrison" or not isinstance(self.morrison, Morrison)):
            raise ValueError("Morrison parameters require morrison mode")
        if self.efficiency_scale is not None and (
                self.cdom != "hawes" or not isfinite(self.efficiency_scale) or self.efficiency_scale < 0):
            raise ValueError("Nonnegative finite efficiency_scale requires hawes mode")


def trap_weights(x):
    x = np.asarray(x, dtype=float)
    dif = np.diff(x)
    if x.ndim != 1 or not len(dif) or not np.all(dif > 0):
        raise ValueError("Quadrature nodes must increase")
    w = np.zeros_like(x)
    w[:-1] += .5 * dif
    w[1:] += .5 * dif
    return w


def match_wavelengths(grid, requested):
    """Match sampled vacuum nm, tolerating only sub-nanometre floating-point noise."""
    right = np.minimum(np.searchsorted(grid, requested), len(grid)-1)
    left = np.maximum(right-1, 0)
    indices = np.where(abs(grid[left]-requested) < abs(grid[right]-requested), left, right)
    return indices, abs(grid[indices]-requested) <= 1e-9


@dataclass(frozen=True)
class Plan:
    options: Options
    output_nm: np.ndarray
    excitation_nm: np.ndarray
    integration_step_nm: float
    chl_interval: np.ndarray
    par_weights: np.ndarray
    chl_weights: np.ndarray | None
    cdom_interval: np.ndarray
    cdom_weights: np.ndarray | None
    cdom_photon_budget: np.ndarray | None
    cdom_energy_budget: np.ndarray | None
    raman_weights: np.ndarray | None
    raman_coverage: tuple
    shift_cutoff_mass: float
    emission_above_1100_kernel_mass: np.ndarray | None
    emission_below_330_kernel_mass: np.ndarray | None = None

    @property
    def elastic_solve_nm(self):
        """Union for a future caller that also needs elastic output wavelengths."""
        if not self.excitation_nm.size:
            return np.sort(self.output_nm)
        _, shared = match_wavelengths(self.excitation_nm, self.output_nm)
        return np.union1d(self.excitation_nm, self.output_nm[~shared])


def _interval(grid, low, high):
    indices = np.flatnonzero((grid >= low) & (grid <= high))
    weights = np.zeros(grid.size)
    weights[indices] = trap_weights(grid[indices])
    return weights


def _excitation_grid(intervals, step):
    """Merge outward-bracketed intervals on one lattice anchored at 330 nm."""
    if not intervals:
        return np.empty(0)
    first = floor((min(lo for lo, _ in intervals) - DOMAIN[0]) / step)
    last = ceil((max(hi for _, hi in intervals) - DOMAIN[0]) / step)
    lattice = np.round(DOMAIN[0] + step * np.arange(first, last + 1), 12)
    lattice = lattice[(lattice >= MIN_EXCITATION_NM) & (lattice <= DOMAIN[1])]
    # Common integration endpoints give identical cells for a single line and
    # for that same line requested alongside other components or outputs.
    grid = np.unique(np.r_[lattice, MIN_EXCITATION_NM, DOMAIN, 370., 400., 490., 690., 700.])
    needed = np.zeros(grid.size, dtype=bool)
    for lo, hi in intervals:
        left = grid.searchsorted(lo, side="right") - 1
        right = grid.searchsorted(hi, side="left")
        needed[left:right+1] = True
    return grid[needed]


def raman_window_masses(excitation):
    """Shift probability below, inside and above the output window, per incoming nm."""
    low, high = k.SHIFT_LIMITS
    shifts = 1e7 / excitation[:, None] - 1e7 / np.array(DOMAIN)
    edges = np.clip(shifts, low, high)
    below = np.array([k.shift_mass(low, a) for a in edges[:, 0]])
    inside = np.array([k.shift_mass(a, b) for a, b in edges])
    above = np.array([k.shift_mass(b, high) for b in edges[:, 1]])
    return below, inside, above


def _raman_coverage(outputs, intervals):
    coverage = []
    smin, smax = k.SHIFT_LIMITS
    retained = k.shift_mass(smin, smax)
    for em, (lo, hi) in zip(outputs, intervals):
        at_330 = np.clip(1e7/DOMAIN[0] - 1e7/em, smin, smax)
        coverage.append(dict(emission_nm=float(em), status="COMPLETE",
                             required_excitation_nm=[lo, hi], available_excitation_nm=[lo, hi],
                             retained_shift_kernel_mass=retained, missing_shift_kernel_mass=0.,
                             excitation_below_330_kernel_mass=k.shift_mass(at_330, smax),
                             excitation_above_500_model_extension=hi > 500.))
    return tuple(coverage)


def make_plan(output_nm, options=Options(), step_nm=1.):
    """Plan only required elastic excitation samples, independently of output spacing."""
    if not isinstance(options, Options):
        raise ValueError("Use an Options instance")
    em = np.array(output_nm, dtype=float, copy=True)
    if (em.ndim != 1 or not em.size or not np.isfinite(em).all()
            or np.any((em < DOMAIN[0]) | (em > DOMAIN[1]))):
        raise ValueError("wavelength_outside_runtime_range or invalid output (330–1100 nm)")
    _, first_occurrences = np.unique(em, return_index=True)
    em = em[np.sort(first_occurrences)]
    if not np.isfinite(step_nm) or step_nm <= 0:
        raise ValueError("integration step must be positive and finite")
    raman_intervals = [k.raman_excitation_bounds(v) for v in em] if options.raman == "water" else []
    intervals = raman_intervals.copy()
    if options.cdom == "hawes":
        intervals.append((330., 490.))
    if options.chl != "off":
        intervals.append((370., 700.))
    grid = _excitation_grid(intervals, step_nm)
    chl = np.zeros(grid.size)
    par = np.zeros(grid.size)
    cdom = np.zeros(grid.size)
    scale = 1. if options.efficiency_scale is None else options.efficiency_scale
    wc, wd, wr = k.source_weights(grid, em, options.chl != "off", options.cdom != "off",
                                  options.raman != "off", scale)
    photon_budget = energy_budget = None
    if options.chl != "off":
        chl = _interval(grid, 370., 690.)
        if options.chl == "morrison":
            par = _interval(grid, 400., 700.) * grid * PAR_FACTOR
    if options.cdom != "off":
        cdom = _interval(grid, 330., 490.)
        photon_budget, energy_budget = np.zeros_like(grid), np.zeros_like(grid)
        # Absolute finite-window efficiency, evaluated regardless of requested outputs.
        window = np.linspace(*DOMAIN, 3081)
        dw = trap_weights(window)
        for i in np.flatnonzero(cdom):
            ex = grid[i]
            eta = k.cdom_row(ex, window) * scale
            photon_budget[i] = eta @ dw
            energy_budget[i] = eta @ (dw * ex / window)
        if max(photon_budget.max(), energy_budget.max()) > 1. + 1e-12:
            raise ValueError("CDOM photon or energy budget exceeds absorption over 330–1100 nm")
    coverage = _raman_coverage(em, raman_intervals)
    cutoff = 0.
    blue_loss = red_loss = None
    if wr is not None:
        slo, shi = k.SHIFT_LIMITS
        cutoff = k.shift_mass(0., slo) + k.shift_mass(shi, float("inf"))
        blue_loss, _, red_loss = raman_window_masses(grid)
    plan = Plan(options, em, grid, float(step_nm), chl, par, wc, cdom,
                wd, photon_budget, energy_budget, wr, coverage,
                cutoff, red_loss, blue_loss)
    for array in vars(plan).values():
        if isinstance(array, np.ndarray):
            array.setflags(write=False)
    return plan

