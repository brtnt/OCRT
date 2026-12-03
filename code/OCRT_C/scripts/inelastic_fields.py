"""First-event water emission built from native Fourier fields in SI units."""
from functools import lru_cache
from pathlib import Path
import numpy as np

def load_native(path):
    """Read a completed scratch stream. All angular radiances are already in SI."""
    path = Path(path)
    with path.open("rb") as stream:
        if stream.read(8) != b"OCRTEX01":
            raise ValueError("Unknown excitation stream")
        def read(dtype, n):
            data = np.fromfile(stream, dtype=dtype, count=n)
            if len(data) != n:
                raise ValueError("Incomplete excitation stream")
            return data
        nz, nq, nsky, convention = map(int, read("<u4", 4))
        wl, f0, toa, water, mu0, qb, ext = read("<f8", 7)
        # Footer dimensions must account for the exact length before allocating fields.
        stream.seek(-80, 2)
        diag = read("<f8", 8)
        nm, orders = map(int, read("<u4", 2))
        if stream.read(8) != b"OCRTEND1":
            raise ValueError("Missing excitation completion marker")
        size = 80 + 8*(nz + 2*nq + nsky*3*nq + nm*nz*6*nq) + 80
        if path.stat().st_size != size or min(nz, nq, nm) < 1:
            raise ValueError("Excitation dimensions disagree with stream length")
        stream.seek(80)
        tau, mu, weight = read("<f8", nz), read("<f8", nq), read("<f8", nq)
        sky = read("<f8", nsky*3*nq).reshape(nsky, 3, nq)
        scattered = read("<f8", nm*nz*6*nq).reshape(nm, nz, 3, 2, nq)
    if not all(np.isfinite(x).all() for x in (tau, mu, weight, sky, scattered, diag,
                                                [wl, f0, toa, water, mu0, qb, ext])):
        raise ValueError("Nonfinite field or metadata")
    if not (nz >= 2 and tau[0] == 0 and np.all(np.diff(tau) > 0) and ext > 0 and
            0 < mu0 <= 1 and toa > 0 and water > 0 and f0 >= 0 and abs(qb) <= 1 and
            np.all((mu > 0) & (mu < 1)) and np.all(np.diff(mu) > 0) and
            np.all(weight > 0) and np.isclose(weight.sum(), 1, atol=1e-12, rtol=0)):
        raise ValueError("Invalid depth, direct beam, or angular quadrature")
    beam = ((f0 / toa * water) * np.exp(-tau/mu0))[:, None] * np.array([1., qb, 0.])
    field = dict(wavelength_nm=wl, F0_W_m2_nm=f0, native_toa=toa, native_water=water,
                 transport_extinction_m1=ext, depth_m=tau/ext, tau_transport=tau,
                 mu_abs=mu, mu_weight=weight, mu_beam=-mu0, phi_beam_rad=0.,
                 beam_Q_over_I=qb, beam_stokes_W_m2_nm=beam, q_convention=convention,
                 sky_top_fourier=sky, scattered_fourier=scattered, max_orders=orders,
                 water_max_residual=diag[0], a_chl_m1=diag[1], a_cdom_m1=diag[2],
                 a_water_m1=diag[3], b_water_m1=diag[4],
                 native_surface_Ed_Eu_EdDirect_W_m2_nm=diag[5:])
    field.update(irradiances(field))
    return field


def irradiances(field):
    """Rows are depths, columns are direct beam, unscattered sky, scattered light."""
    tau, mu, w = (field[k] for k in ("tau_transport", "mu_abs", "mu_weight"))
    sky_top = field["sky_top_fourier"]
    trans = np.exp(-tau[:, None]/mu)
    sky_i = trans * (sky_top[0, 0] if len(sky_top) else 0)
    down, up = field["scattered_fourier"][0, :, 0].transpose(1, 0, 2)
    beam = field["beam_stokes_W_m2_nm"][:, 0]
    solid = 2*np.pi*w
    horiz = mu*solid
    return dict(E0_W_m2_nm=np.column_stack([beam, sky_i@solid, (down+up)@solid]),
                Ed_W_m2_nm=np.column_stack([-field["mu_beam"]*beam, sky_i@horiz, down@horiz]),
                Eu_W_m2_nm=np.column_stack([np.zeros_like(beam), np.zeros_like(beam), up@horiz]))


def _basis(mu, phi):
    """Local (p, s) electric axes with p × s = propagation direction."""
    mu, phi = np.broadcast_arrays(mu, phi)
    cp, sp = np.cos(phi), np.sin(phi)
    p = np.stack([mu * cp, mu * sp, -np.sqrt((1.-mu)*(1.+mu))], axis=-1)
    s = np.stack([-sp, cp, np.zeros_like(phi)], axis=-1)
    return p, s


def _stokes_tensors(mu, phi):
    p, s = _basis(mu, phi)
    pp, ss = p[..., :, None]*p[..., None, :], s[..., :, None]*s[..., None, :]
    ps = p[..., :, None]*s[..., None, :]
    return .5*np.stack([pp+ss, pp-ss, ps+ps.swapaxes(-1, -2)], axis=-3)


@lru_cache(maxsize=8)
def _angular_moments(mu_nodes, mu_weights):
    """Native I,Q cosine/U sine Fourier convention; includes dOmega."""
    mu = np.array(mu_nodes)
    mu_signed = np.stack([-mu, mu])[:, :, None]
    phi = 2*np.pi*np.arange(8)/8
    # The p,s dyads have degree <= 2 in incoming azimuth: their contraction
    # with modes 0..2 has degree <= 4. Eight equispaced samples integrate
    # it exactly. Modes >= 3 are orthogonal, even for a sharply peaked beam.
    dyads = _stokes_tensors(mu_signed, phi)
    arg = np.arange(3)[:, None]*phi
    cos = 2*np.cos(arg)
    cos[0] = 1.
    series = np.stack([cos, cos, 2*np.sin(arg)], axis=-1)
    return (2*np.pi/len(phi))*np.einsum("j,hjpcab,mpc->mchjab", mu_weights, dyads, series)



from dataclasses import dataclass
from operator import index as integer_index

import numpy as np
from ocrt_inelastic import Morrison, YieldProfile
from ocrt_inelastic import kernels
from ocrt_inelastic.fields import axis, directions, interpolate_depth
from ocrt_inelastic.source import _fluorescence


@dataclass
class FluorescenceResult:
    chl: np.ndarray
    cdom: np.ndarray
    diagnostics: dict
    units: str = "W m-3 sr-1 nm-1"


class FluorescenceBridge:
    """Collect spectral samples on common physical depths, using the source plan's weights.

    The native standalone fluorescence reducer needs only depth, E0 and
    component absorption. Its use here preserves its photon/energy ledgers and
    also allows a target depth grid starting below the surface.
    """
    def __init__(self, plan, depth_m, outgoing, *, yield_profile=None):
        self.plan = plan
        self.depth = axis(depth_m, "target depth_m")
        if self.depth[0] < 0:
            raise ValueError("Water depth must be nonnegative")
        self.outgoing = directions(outgoing)
        if (plan.options.chl == "prescribed") != (yield_profile is not None):
            raise ValueError("Supply a yield profile exactly for prescribed Chl yield")
        if yield_profile is not None and not isinstance(yield_profile, YieldProfile):
            raise ValueError("Invalid prescribed Chl yield profile")
        self.yield_profile = yield_profile
        x = plan.excitation_nm
        self.required = (((plan.options.chl != "off") & (x >= 370.) & (x <= 700.)) |
                         ((plan.options.cdom != "off") & (x >= 330.) & (x <= 490.)))
        self.seen = np.zeros(len(x), dtype=bool)
        shape = (len(self.depth), len(x))
        self.e0 = np.zeros(shape)
        self._absorption = {name: np.zeros(shape) for name in ("a_phyto", "a_cdom")}

    def coefficient(self, name, active):
        return self._absorption[name][:, active]

    def add(self, index, e0_components, a_chl_m1=None, a_cdom_m1=None):
        """Ingest [depth, direct/sky/scattered] scalar irradiance in W m-2 nm-1."""
        j = integer_index(index)
        if not 0 <= j < len(self.seen):
            raise IndexError("Excitation index is outside the spectral plan")
        if self.seen[j]:
            raise ValueError(f"Duplicate excitation at {self.plan.excitation_nm[j]:g} nm")
        if not self.required[j]:
            self.seen[j] = True
            return
        parts = np.asarray(e0_components, dtype=float)
        if parts.shape != (len(self.depth), 3) or not np.all(np.isfinite(parts) & (parts >= 0)):
            raise ValueError("Expected three nonnegative finite scalar irradiances at each depth")
        for name, value, weights in (("a_phyto", a_chl_m1, self.plan.chl_interval),
                                     ("a_cdom", a_cdom_m1, self.plan.cdom_interval)):
            if weights[j] == 0:
                continue
            coeff = np.asarray(value, dtype=float)
            if coeff.shape not in ((), self.depth.shape) or not np.all(np.isfinite(coeff) & (coeff >= 0)):
                raise ValueError(f"Invalid {name} in m-1 at {self.plan.excitation_nm[j]:g} nm")
            self._absorption[name][:, j] = coeff
        self.e0[:, j] = parts.sum(axis=1)
        self.seen[j] = True

    def add_field(self, index, field):
        """Read one D1 archive/mapping. Interpolate in metres within its native water column."""
        wl = float(field["wavelength_nm"])
        j = integer_index(index)
        if not 0 <= j < len(self.seen) or not abs(self.plan.excitation_nm[j]-wl) <= 1.e-9:
            raise ValueError("Excitation wavelength does not match its planned index")
        if not self.required[j]:
            self.add(j, None)
            return
        z = axis(field["depth_m"], "native water depth_m", surface=True)
        e0 = np.asarray(field["E0_W_m2_nm"], dtype=float)
        if e0.shape != (len(z), 3):
            raise ValueError("Invalid native scalar irradiance array")
        parts = interpolate_depth(z, e0, self.depth)

        def read_absorption(key, active):
            if not active:
                return None
            a = np.asarray(field[key], dtype=float)
            if a.ndim == 0:
                return a
            if a.shape != z.shape:
                raise ValueError(f"{key} must be homogeneous or sampled on the native depth grid")
            return interpolate_depth(z, a, self.depth)

        self.add(j, parts, read_absorption("a_chl_m1", self.plan.chl_interval[j]),
                 read_absorption("a_cdom_m1", self.plan.cdom_interval[j]))

    def finish(self):
        pending = self.plan.excitation_nm[self.required & ~self.seen]
        if len(pending):
            raise ValueError(f"Missing {len(pending)} fluorescence excitation bands; first {pending[0]:g} nm")
        opt = self.plan.options
        diag = {}
        shape = (len(self.depth), len(self.plan.output_nm), len(self.outgoing), 3)
        if opt.chl == "off":
            chl = np.zeros(shape)
        else:
            if opt.chl == "morrison":
                par = self.e0 @ self.plan.par_weights
                params = (opt.morrison or Morrison()).parameters
                y = np.array([kernels.morrison(v, *params) for v in par])
                diag["scalar_PAR_umol_m2_s"] = par
            elif opt.chl == "constant":
                y = np.full(len(self.depth), .02 if opt.constant_yield is None else opt.constant_yield)
            else:
                y = self.yield_profile.at(self.depth)
            diag["chl_yield"] = y
            chl, diag["chl_budget"] = _fluorescence(self.plan, self, self.outgoing, y, "chl", np)
        if opt.cdom == "off":
            cdom = np.zeros(shape)
        else:
            cdom, diag["cdom_budget"] = _fluorescence(self.plan, self, self.outgoing, None, "cdom", np)
        if not np.isfinite(chl).all() or not np.isfinite(cdom).all():
            raise ArithmeticError("Nonfinite fluorescence source")
        return FluorescenceResult(chl, cdom, diag)


def raman_tensor(field):
    """Project the direct beam and modes 0..2 onto the six Cartesian source moments."""
    mu = field["mu_abs"]
    moments = _angular_moments(tuple(mu), tuple(field["mu_weight"]))
    scat = field["scattered_fourier"][:3]
    sky = field["sky_top_fourier"][:3]
    if field["q_convention"] != 1:
        raise ValueError("Unsupported incident Stokes convention")
    # Harmonics omitted by the native solution (e.g. a zenith sun) carry zero amplitude.
    coherency = np.einsum("mzchj,mchjab->zab", scat, moments[:len(scat)], optimize=True)
    if len(sky):
        atten = np.exp(-field["tau_transport"][:, None] / mu)
        coherency += np.einsum("mcj,zj,mcjab->zab", sky, atten, moments[:len(sky), :, 0], optimize=True)
    coherency += np.einsum("zc,cab->zab", field["beam_stokes_W_m2_nm"],
                           _stokes_tensors(field["mu_beam"], field["phi_beam_rad"]))
    irradiance = field["E0_W_m2_nm"].sum(axis=1)
    tol = max(1e-30, 1e-12 * irradiance.max())
    if not np.allclose(coherency.trace(axis1=1,axis2=2), irradiance, rtol=1e-10, atol=tol):
        raise ValueError("Polarization tensor trace differs from scalar irradiance")
    if np.linalg.eigvalsh(coherency).min() < -100 * tol:
        raise ValueError("Nonphysical incident polarization")
    phase = kernels.phase(0.)
    t = (-2*phase[0,1]*coherency +
         .5*(phase[0,0]+phase[0,1])*irradiance[:,None,None]*np.eye(3))/(4*np.pi)
    return t[:,[0,1,2,0,0,1],[0,1,2,1,2,2]]

