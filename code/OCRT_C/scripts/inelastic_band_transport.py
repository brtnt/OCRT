"""Conservative 1 nm radiometric integration for the inelastic transport driver."""
from math import fsum

import numpy as np


def prepare_groups(gas, wavelengths, folder, *, excitation=False):
    """Write per-run immutable worker profiles shared by all views and threads."""
    result = {}
    role = "excitation" if excitation else "emission"
    for index, center in enumerate(wavelengths):
        band = gas.band(center)
        if not band or (excitation and band not in ("o2a", "o2b")):
            continue
        species = "h2o" if band == "h2o" else "o2"
        groups = []
        for number, (half, wave, weight, profile) in enumerate(gas.nodes(center, excitation=excitation)):
            filename = folder / f"{role}_{index}_{number}.txt"
            np.savetxt(filename, profile, fmt="%.17g")
            groups.append((half, wave, weight, ("--band-gas-profile", species, filename)))
        if not groups or any(not np.isfinite(wt) or wt <= 0 for _, _, wt, _ in groups):
            raise ValueError(f"Invalid {band} quadrature at {center:g} nm")
        result[center] = groups
    return result


def excitation_moments(center, groups, capture, use_chl):
    """Reduce F0=1 solves to absolute Raman tensors, PAR and absorbed Chl photons.

    The fluorescence bridge multiplies its inputs by the nominal wavelength.
    Carry the true first moment through that interface and retain the separate
    zeroth moment for the absorbed-energy budget. O2 does not overlap CDOM.
    """
    par_parts = absorbed_photon_moment = absorbed_energy = tensor = None
    residual = 0.
    for half, wave, weight, profile_args in groups:
        parts, moment, aph, _, err = capture(wave, 1., profile_args)
        if par_parts is None:
            par_parts = np.zeros_like(parts)
            absorbed_energy = np.zeros(parts.shape[0])
            absorbed_photon_moment = np.zeros_like(absorbed_energy)
            if moment is not None:
                tensor = np.zeros_like(moment)
        par_parts += (weight * wave / center) * parts
        if use_chl and (center != 690. or half == 0):
            # The source plan already applies a half-cell at its 690 nm endpoint.
            energy = (weight * (2. if center == 690. else 1.)) * parts.sum(axis=1) * aph
            absorbed_energy += energy
            absorbed_photon_moment += (wave / center) * energy
        if moment is not None:
            tensor += weight * moment
        residual = max(residual, err)
    scalar = par_parts.sum(axis=1)
    coefficient = np.divide(absorbed_photon_moment, scalar, out=np.zeros_like(scalar), where=scalar > 0)
    return par_parts, tensor, coefficient, 0., residual, absorbed_energy - absorbed_photon_moment


def simpson_wavelengths(center):
    return (center - .5, center - .25, center, center + .25, center + .5)


def band_observation(center, view, groups, volume, elastic, *, toa_groups=None, toa_solar_groups=None,
                     coupled_volume=None, toa_elastic=None, flux=None, node_map=map):
    """Integrate surface radiances and irradiance separately before forming Rrs."""
    spectra = [volume(w, view) for w in simpson_wavelengths(center)]
    row = spectra[2].copy()
    # Preserve center-wavelength geometry and optical-depth diagnostics; report
    # the worst convergence residual and order across all volume-source nodes.
    for key in ("residual", "orders"):
        row[key] = max(s[key] for s in spectra)
    for key in ("Lu_air", "Lu_water"):
        for stokes in "IQU":
            field = key + "_" + stokes
            row[field] = fsum(coeff*s[field] for coeff, s in zip((1,4,2,4,1), spectra)) / 12.
    elastic_rows = [(weight, elastic(w, view, profile)) for _,w,weight,profile in groups]
    def integral(key):
        return fsum(weight*r[key] for weight,r in elastic_rows)
    row["f0"] = fsum(weight for weight,_ in elastic_rows)
    row["Ed_air"] = integral("Ed_per_F0")
    row["Ed_direct"] = integral("Ed_direct_per_F0")
    row["Ed_diffuse"] = integral("Ed_diffuse_per_F0")
    if row["Ed_air"] <= 0 or not np.isclose(row["Ed_air"], row["Ed_direct"] + row["Ed_diffuse"],
                                             rtol=1e-10, atol=0):
        raise ValueError(f"Inconsistent band-integrated Ed at {center:g} nm and {view}")
    for stokes in "IQU":
        elastic_lw = integral("Lu_per_F0_" + stokes)
        row["elastic_rrs_"+stokes] = elastic_lw / row["Ed_air"]
        row["delta_rrs_"+stokes] = row["Lu_air_"+stokes] / row["Ed_air"]
        row["total_rrs_"+stokes] = (elastic_lw + row["Lu_air_"+stokes]) / row["Ed_air"]
    if toa_groups is not None:
        # Outgoing source tables already contain the incident solar excitation.
        # Use ordinary wavelength widths for their radiances and returned flux.
        def emitted_node(node):
            _,w,width,profile=node
            return width,coupled_volume(w,view,profile)
        def solar_node(node):
            _,w,weight,profile=node
            return weight,toa_elastic(w,view,profile)
        emitted=list(node_map(emitted_node,toa_groups))
        solar_toa=list(node_map(solar_node,toa_solar_groups))
        def source_integral(key):
            return fsum(width*r[key] for width,r in emitted)
        row["Ed_return_air"],flux_iterations,flux_residual=flux
        for stokes in "IQU":
            row["Lu_coupled_air_"+stokes] = source_integral("Lu_coupled_air_"+stokes)
            row["Ltoa_elastic_"+stokes] = fsum(weight*r["Ltoa_per_F0_"+stokes] for weight,r in solar_toa)
            row["Ltoa_inelastic_"+stokes] = source_integral("Ltoa_inelastic_"+stokes)
            row["Ltoa_total_"+stokes] = row["Ltoa_elastic_"+stokes] + row["Ltoa_inelastic_"+stokes]
        row["coupling_iterations"] = max(flux_iterations,max(r["coupling_iterations"] for _,r in emitted))
        row["coupling_residual"] = max(flux_residual,max(r["coupling_residual"] for _,r in emitted))
    return row
