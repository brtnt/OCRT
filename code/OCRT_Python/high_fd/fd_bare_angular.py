"""Band-integrated single scattering of the direct solar beam on a spherical FD grid."""
import numpy as np


def outgoing_shell_lengths(projection, radius_delta):
    """Distances inside shells for outward rays; radius_delta = r_shell² - r_point²."""
    if np.any(projection <= 0):
        raise ValueError("This sheet requires sun and observer to be above the local horizon")
    projection = projection[..., None]
    discriminant = np.maximum(projection**2 + radius_delta, 0.)
    exit_dist = np.maximum(radius_delta, 0.) / (np.sqrt(discriminant) + projection)
    return np.diff(exit_dist, axis=-1)


def compute(spec, angles, azimuths, sza, degree):
    z = spec["z_edges_km"]
    dz = np.diff(z)
    radius = 6371.
    shell_delta = z * (2 * radius + z)
    mu_s, sin_s = np.cos(np.deg2rad(sza)), np.sin(np.deg2rad(sza))
    cos_raa, sin_raa = np.cos(np.deg2rad(azimuths)), np.sin(np.deg2rad(azimuths))
    phase_scale = 2 * (1 - .0279) / (2 + .0279)
    quad, weights = np.polynomial.legendre.leggauss(degree)
    layers = np.repeat(np.arange(len(dz)), degree)
    tau = np.ascontiguousarray(spec["tau_total"].T)
    scatter = np.ascontiguousarray(spec["tau_rayleigh"][:, layers].T)
    spectral_weights = spec["weight"]
    result = np.empty((len(angles), len(azimuths), 3))
    for iv, vza in enumerate(np.deg2rad(angles)):
        cos_v, sin_v = np.cos(vza), np.sin(vza)
        view_proj_surface = radius * cos_v
        boundary = shell_delta / (np.sqrt(view_proj_surface**2 + shell_delta) + view_proj_surface)
        half_step = np.diff(boundary) / 2
        path = (boundary[:-1, None] + half_step[:, None] * (quad+1)).ravel()
        weight_path = ((half_step/dz)[:, None] * weights).ravel()
        delta = shell_delta - (path*(2*view_proj_surface + path))[:, None]
        view = outgoing_shell_lengths(view_proj_surface + path, delta)
        cos_phase = mu_s*cos_v + sin_s*sin_v*cos_raa
        proj_sun = radius*mu_s + cos_phase[:, None]*path
        # Work in one common frame per requested meridian, including the VZA=0 limit.
        sun_n = mu_s*sin_v - sin_s*cos_v*cos_raa
        sun_e = -sin_s*sin_raa
        phase = np.column_stack((.75*phase_scale*(1+cos_phase**2)+1-phase_scale,
                                 .75*phase_scale*(sun_e**2-sun_n**2), 1.5*phase_scale*sun_n*sun_e))/4
        for first in range(0, len(azimuths), 4):
            az = slice(first, first+4)
            sun = outgoing_shell_lengths(proj_sun[az], delta)
            slant = (sun + view) / dz
            transmission = np.exp(-(slant @ tau))
            transmission *= scatter
            spectral_sum = transmission @ spectral_weights
            result[iv, az] = (spectral_sum @ weight_path)[:, None] * phase[az]
    return result
