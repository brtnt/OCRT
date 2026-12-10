"""Double-precision CUDA integration of the FD spherical/plane single-scatter ratio."""
import os
from pathlib import Path
from tempfile import gettempdir

import numpy as np


_INTEGRATE = r"""
extern "C" __global__ void solar_transmission(
        const double *change, const double *los, const double *height2,
        const double *sun_slope, double ground_dot, const double *beta,
        const double *source, double *out, int layers, int views, int azimuths,
        int profiles) {
    long long id = (long long)blockDim.x * blockIdx.x + threadIdx.x;
    const int nodes = 2 * layers;
    if (id >= (long long)nodes * azimuths * views * profiles) return;
    const int p = id % nodes;
    long long ray = id / nodes;
    const int az = ray % azimuths;
    const int view = (ray / azimuths) % views;
    const int profile = ray / ((long long)azimuths * views);
    const int pos = view * nodes + p;
    const double b = ground_dot + los[pos] * sun_slope[view * azimuths + az];
    const double h = height2[pos];
    const double b2 = b * b;
    if (b < 0.0 && b2 >= h - change[0]) {
        out[id] = 0.0;
        return;
    }
    const double *ext = beta + (long long)profile * layers;
    double tau = 0.0;
    double prev = 0.0;
    if (b > 0.0) {
        // A forward ray moving outward never visits shells below this node.
        for (int j = p / 2; j < layers; ++j) {
            const double delta = change[j+1] - h;
            const double q = sqrt(fmax(0.0, b2 + delta));
            const double cover = fmax(0.0, delta) / (q + b);
            tau += (cover - prev) * ext[j];
            prev = cover;
        }
    } else {
        const double q0 = sqrt(fmax(0.0, b2 + change[0] - h));
        prev = fmax(0.0, q0-b) - fmax(0.0, -q0-b);
        for (int j = 0; j < layers; ++j) {
            const double q = sqrt(fmax(0.0, b2 + (change[j+1]-h)));
            const double cover = fmax(0.0, q-b) - fmax(0.0, -q-b);
            tau += (cover - prev) * ext[j];
            prev = cover;
        }
    }
    out[id] = source[((long long)profile * views + view) * nodes + p] * exp(-tau);
}
"""


def _reverse_above(increments):
    """Optical thickness strictly above each shell (last axis ascends)."""
    result = np.zeros_like(increments)
    result[..., :-1] = np.cumsum(increments[..., :0:-1], axis=-1)[..., ::-1]
    return result


def _coincident(cp, kernel, profiles, sza, views, azimuths, layers):
    radius = 6371.
    edges = profiles[0, :layers+1]
    if abs(edges[0]) > 1.e-9 or np.any(np.diff(edges) <= 0):
        raise ValueError("Expected a monotone ground-anchored IPSS grid")
    beta = profiles[:, layers+1:2*layers+1]
    omega = profiles[:, 2*layers+1:]
    uv = np.cos(np.deg2rad(views))[:, None]
    sv = np.sin(np.deg2rad(views))[:, None]
    us, ss = np.cos(np.deg2rad(sza)), np.sin(np.deg2rad(sza))
    # At solar zenith all relative azimuths represent the same ray.
    az = azimuths[:1] if sza == 0 else azimuths
    slope = uv*us - sv*np.cos(np.deg2rad(180.-az))[None, :]*ss
    change = edges * (2*radius + edges)
    end = change / (np.sqrt((radius*uv)**2 + change) + radius*uv)
    step = np.diff(end, axis=-1)
    node = .5*(1.+np.array([-1., 1.])/np.sqrt(3.))
    near = step[:, :, None] * node
    los = (end[:, :-1, None] + near).reshape(len(views), -1)
    height2 = los * (2*radius*uv + los)
    airmass = 1/uv + 1/us
    # Bound per-launch memory even for custom high-resolution spectral groups.
    hosts = []
    gchange, glos, gh, gslope = [cp.asarray(np.ascontiguousarray(x))
                                 for x in (change, los, height2, slope)]
    for start in range(0, len(beta), 4):
        ext = beta[start:start+4]
        sca = omega[start:start+4]
        depth = ext * np.diff(edges)
        vertical = _reverse_above(depth)
        plane = ((sca[:, None, :]*np.exp(-airmass*vertical[:, None, :])
                  *(-np.expm1(-airmass*depth[:, None, :]))).sum(axis=-1)
                 / (uv*airmass).ravel())
        view_depth = ext[:, None, :] * step
        tau = (_reverse_above(view_depth)[..., None] +
               (step[:, :, None]-near)*ext[:, None, :, None])
        source = (.5*view_depth*sca[:, None, :])[..., None]*np.exp(-tau)
        values = cp.empty((len(ext), len(views), len(az), 2*layers), dtype=cp.float64)
        kernel(((values.size+127)//128,), (128,),
               (gchange, glos, gh, gslope, np.float64(radius*us),
                cp.asarray(np.ascontiguousarray(ext)), cp.asarray(np.ascontiguousarray(source)),
                values, np.int32(layers), np.int32(len(views)), np.int32(len(az)), np.int32(len(ext))))
        spherical = values.sum(axis=-1).get()
        hosts.append(np.divide(spherical, plane[..., None], out=np.ones_like(spherical),
                               where=plane[..., None]>1.e-300))
    result = np.concatenate(hosts)
    if len(az) == 1 and len(azimuths) != 1:
        return np.repeat(result, len(azimuths), axis=-1)
    result[:, views == 0, :] = result[:, views == 0, :1]
    return result


def gpu_kappas(profiles, sza, workers=1, *, vza=None, raa=None):
    """Return [profile, VZA, RAA] using the quadrature and shell profiles from plane_fd.

    workers is accepted for the CPU solver's call signature. CUDA owns the
    parallelism within a call. Optical data are local to this call.
    """
    os.environ.setdefault("CUPY_CACHE_DIR", str(Path(gettempdir())/"ocrt_fd_doublek7_cupy"))
    import cupy as cp
    profiles = np.asarray(profiles, dtype=np.float64)
    if profiles.ndim != 2 or not len(profiles) or profiles.shape[1] < 4 or (profiles.shape[1]-1) % 3:
        raise ValueError("Expected [profiles, 3*layers+1] extinction and albedo data")
    views = np.asarray(np.arange(33)*2.5 if vza is None else vza, dtype=float)
    azimuths = np.asarray(np.arange(37)*5. if raa is None else raa, dtype=float)
    if any(a.ndim != 1 or not a.size or not np.isfinite(a).all() for a in (views, azimuths)):
        raise ValueError("VZA and RAA must be finite nonempty 1D arrays")
    if not np.isfinite(profiles).all() or not np.isfinite(sza) or not 0 <= sza < 90:
        raise ValueError("Finite shell data and daylight SZA are required")
    if np.any((views < 0) | (views >= 90)):
        raise ValueError("The plane denominator requires 0 <= VZA < 90")
    layers = (profiles.shape[1]-1)//3
    kernel = cp.RawKernel(_INTEGRATE, "solar_transmission", options=("--fmad=false",))
    sections = []
    for i, row in enumerate(profiles):
        for section in sections:
            if np.max(np.abs(row[:layers+1]-profiles[section[0], :layers+1])) < 1.e-10:
                section.append(i)
                break
        else:
            sections.append([i])
    result = np.empty((len(profiles), len(views), len(azimuths)))
    for section in sections:
        result[section] = _coincident(cp, kernel, profiles[section], sza, views, azimuths, layers)
    return result
