"""Pure-Rayleigh FD plane solution and the kappa-weighted order-5+ residual.

Units are pi*L/F0. The native solver returns all 33 VZAs and 37 RAAs from
one transport solution at each spectral node. No directional simulations
are launched here. Each Python worker uses its own temporary native files.
"""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits


from fd_paths import native_path
R = 6371.0
VZA = np.arange(33) * 2.5
RAA = np.arange(37) * 5.0
LAYERS = 400
PROFILE_SIZE = 3 * LAYERS + 1
VZA_NODE = 62.5  # Traditional FD interpolation has this explicit output ordinate.


def _native(data, kappa, *, sza, wind, workers, core, scratch, merged_gas=False):
    exe = native_path("sheet_batched", core)
    args = [str(exe), "--sza", str(sza), "--vza", str(VZA_NODE), "--raa", "90",
            "--wavelength", str(data[0, 0]), "--surface", "black_fresnel_ocean",
            "--decouple-sunglint", "--wind-speed", str(wind), "--n-water", "1.34",
            "--atm-profile", "usstd76", "--pressure", "1013", "--gas-column-o3", "0",
            "--gas-column-h2o", "0", "--aod-555", "0", "--pssa", "--n-layers",
            str(LAYERS), "--n-mu", "24", "--sos-max-orders", "128", "--sos-tolerance", "1e-10"]
    if merged_gas:
        for gas in ("no2","co2","ch4"):
            args.extend(("--gas-column-"+gas,"0"))
    common = {k:v for k,v in os.environ.items() if not k.startswith("FD_")}
    common.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                  OCRT_ADVANCED="1", OCRT_COXMUNK_FOURIER_NPHI="72",
                  OCRT_SURFACE_PERSIST_CACHE_MODE="off", OCRT_IPSS_NQUAD="2")

    def run(indices):
        with TemporaryDirectory(prefix="fd_plane_", dir=scratch) as tmp:
            root = Path(tmp)
            src, out = root / "i.bin", root / "o.bin"
            data[indices].astype("<f8").tofile(src)
            env = dict(common, FD_INPUT=str(src), FD_OUTPUT=str(out))
            if kappa is None:
                env["FD_PROFILES"] = "1"
                shape = (len(indices), PROFILE_SIZE)
            else:
                table = root / "k.bin"
                kappa[indices].astype("<f8").tofile(table)
                env["FD_KAPPA"] = str(table)
                shape = (len(indices), len(VZA), len(RAA), 7)
            child = subprocess.run(args, cwd=core, env=env, capture_output=True)
            if child.returncode:
                raise RuntimeError(f"FD native exit {child.returncode} for SZA {sza}, wind {wind}: "
                                   +child.stderr.decode(errors="replace")[-2000:])
            result = np.fromfile(out, dtype="<f8").reshape(shape)
            if not np.isfinite(result).all():
                raise FloatingPointError("Non-finite native plane output")
            return result

    chunks = np.array_split(np.arange(len(data)), min(workers, len(data)))
    if len(chunks) == 1:
        return run(chunks[0])
    with ThreadPoolExecutor(len(chunks)) as pool:
        return np.concatenate(list(pool.map(run, chunks)))


def _sun_lengths(delta_r2, radial_sun):
    """Forward-ray length in each shell, including both sides of the tangent.

    delta_r2[i,j] is boundary-radius[j]^2 minus scatter-radius[i]^2 and
    radial_sun is the dot product of position with the outgoing sun direction.
    """
    b = radial_sun[:, None]
    q = np.sqrt(np.maximum(0., b*b + delta_r2))
    # Intersection with the ball on the forward half-line. Rationalizing the
    # exit root avoids cancellation for nearly vertical rays from a boundary.
    if np.all(b > 0):
        coverage = np.maximum(0., delta_r2) / (q + b)
    else:
        coverage = np.maximum(0., q-b) - np.maximum(0., -q-b)
        outgoing = radial_sun > 0
        coverage[outgoing] = np.maximum(0., delta_r2[outgoing])/(q[outgoing]+b[outgoing])
    shadow = (radial_sun < 0) & (radial_sun**2 >= -delta_r2[:, 0])
    return np.diff(coverage, axis=1), shadow


def _same_shell_kappas(profiles, sza, workers):
    edges = profiles[0, :LAYERS+1]
    if abs(edges[0]) > 1e-9 or not np.all(np.diff(edges) > 0):
        raise ValueError("Expected a monotone ground-anchored IPSS grid")
    beta = np.ascontiguousarray(profiles[:, LAYERS+1:2*LAYERS+1].T)
    omega = np.ascontiguousarray(profiles[:, 2*LAYERS+1:].T)
    delta_tau = np.diff(edges)[:, None] * beta
    above = np.vstack([np.cumsum(delta_tau[::-1], axis=0)[::-1][1:], np.zeros((1, len(profiles)))])
    us, ss = np.cos(np.deg2rad(sza)), np.sin(np.deg2rad(sza))
    # 2-point Gauss per physical segment; the FD native configuration
    # records two and aborts if it receives another quadrature rule.
    nodes = .5 * (1 + np.array([-1., 1.])/np.sqrt(3.))
    cos_az = np.cos(np.deg2rad(180. - RAA))
    radial_change = edges * (2*R + edges)

    def directional(vza):
        uv, sv = np.cos(np.deg2rad(vza)), np.sin(np.deg2rad(vza))
        end = radial_change / (np.sqrt((R*uv)**2 + radial_change) + R*uv)
        step = np.diff(end)
        from_near = step[:, None] * nodes
        los_s = (end[:-1,None] + from_near).ravel()
        height2 = los_s*(2*R*uv + los_s)
        delta_r2 = radial_change[None,:] - height2[:,None]
        tau_segment = step[:,None] * beta
        view_above = np.vstack([np.cumsum(tau_segment[::-1],axis=0)[::-1][1:],np.zeros((1,len(profiles)))])
        tau_view = (view_above[:,None,:] + (step[:,None]-from_near)[:,:,None]*beta[:,None,:]).reshape(-1,len(profiles))
        source = np.repeat(.5*step[:,None] * beta*omega,2,axis=0) * np.exp(-tau_view)
        airmass = 1/uv + 1/us
        # expm1 preserves the optically thin single-scatter limit.
        plane = (omega*np.exp(-airmass*above)*(-np.expm1(-airmass*delta_tau))).sum(axis=0)/(uv*airmass)
        ans = np.empty((len(RAA),len(profiles)))
        for j, c in enumerate(cos_az):
            if j and (sza == 0 or vza == 0):
                ans[j:] = ans[0]
                break
            direction = R*us + los_s*(uv*us-sv*c*ss)
            lengths, shadow = _sun_lengths(delta_r2,direction)
            transmitted = np.exp(-(lengths@beta))
            transmitted[shadow,:] = 0.
            spherical = (source*transmitted).sum(axis=0)
            ans[j] = np.divide(spherical,plane,out=np.ones_like(plane),where=plane>1e-300)
        return ans

    with threadpool_limits(limits=1):
        if workers == 1:
            values = [directional(vza) for vza in VZA]
        else:
            with ThreadPoolExecutor(min(workers,len(VZA))) as pool:
                values = list(pool.map(directional,VZA))
    return np.transpose(values,(2,0,1)).copy()


def _kappas(profiles, sza, workers):
    # Some gas/solver configurations choose different shell elevations by
    # wavelength. Only truly coincident physical grids share path geometry.
    sections = []
    for i, row in enumerate(profiles):
        for section in sections:
            if np.max(np.abs(row[:LAYERS+1]-profiles[section[0],:LAYERS+1])) < 1e-10:
                section.append(i)
                break
        else:
            sections.append([i])
    result = np.empty((len(profiles), len(VZA), len(RAA)))
    for section in sections:
        result[section] = _same_shell_kappas(profiles[section], sza, workers)
    return result


def tail(spec, spectra, sza, wind, workers, scratch, kappa_solver=None):
    """Return kappa*(converged plane SOS minus orders 1..4), per spectral node and FD view."""
    oxy = spec["tau_o2"]
    minor = sum(spectra._gas(k, spec["wave_nm"]) for k in ("no2", "co2", "ch4"))
    merged = len(oxy) == 1 and not np.array_equal(spec["tau_other"], minor)
    if merged:
        # The native worker adds the minor gases at a real node. A synthesized
        # one-node state supplies its integrated minor gases alongside oxygen.
        oxy = oxy + spec["tau_other"]
    inputs = np.column_stack((spec["wave_nm"], oxy))
    opts = dict(sza=sza, wind=wind, workers=workers, scratch=scratch,
                core=spectra.core, merged_gas=merged)
    profile = _native(inputs, None, **opts)
    kappa = (kappa_solver or _kappas)(profile, sza, workers)
    solved = _native(inputs, kappa, **opts)
    np.testing.assert_array_equal(solved[...,0], kappa)
    return solved[...,4:7].reshape(len(oxy), len(VZA)*len(RAA), 3)
