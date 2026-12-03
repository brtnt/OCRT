"""Explicit spectral unit conversions at module boundaries. No solar or pi factor."""
import numpy as np

H, C, N_A = 6.62607015e-34, 299792458., 6.02214076e23
PHOTONS_PER_J_NM = 1e-9 / (H * C)
PAR_FACTOR = 1e6 * PHOTONS_PER_J_NM / N_A


def wavelength_to_nm(values, unit):
    if unit not in ("nm", "um"):
        raise ValueError("Specify nm or um for wavelengths")
    x = np.asarray(values, dtype=float)
    if not np.isfinite(x).all() or np.any(x <= 0):
        raise ValueError("Wavelengths must be positive and finite")
    return x * (1000. if unit == "um" else 1.)


def density_to_per_nm(values, denominator_unit):
    if denominator_unit not in ("nm", "um"):
        raise ValueError("Specify nm or um for the spectral denominator")
    return np.asarray(values, dtype=float) / (1000. if denominator_unit == "um" else 1.)


def energy_to_photons(energy, wavelength_nm):
    return np.asarray(energy, dtype=float) * (wavelength_to_nm(wavelength_nm, "nm") * PHOTONS_PER_J_NM)


def photons_to_energy(photons, wavelength_nm):
    return np.asarray(photons, dtype=float) / (wavelength_to_nm(wavelength_nm, "nm") * PHOTONS_PER_J_NM)

