"""Compare the public FD run with a completed standard LUT using matched sheets."""
import argparse
import itertools
import json
from pathlib import Path

from netCDF4 import Dataset
import numpy as np


BANDS = (350, 555, 687, 761, 1100)
WINDS = (2, 20)
SZAS = (0, 80, 85)
VZA = np.arange(33) * 2.5
RAA = np.arange(37) * 5.
DIMENSIONS = ("wind", "wavelength", "raa", "vza", "sza")
FIELDS = tuple(f"{prefix}_{s}" for prefix in ("rho", "Ltoa") for s in "IQU")


def valid_array(variable, index):
    a = variable[index]
    if np.ma.getmaskarray(a).any() or not np.isfinite(a).all():
        raise ValueError(f"Missing or nonfinite {variable.name} values")
    return np.asarray(a)


def inspect_grid(file):
    if getattr(file, "complete", 0) != 1 or getattr(file, "model", None) != "standard-ipss":
        raise ValueError("Expected a completed standard-ipss LUT")
    axes = {name: valid_array(file[name], slice(None)) for name in DIMENSIONS}
    for name, unit in {"wind": "m s-1", "wavelength": "nm", "raa": "degree", "vza": "degree", "sza": "degree"}.items():
        if file[name].dimensions != (name,) or file[name].units != unit or not np.all(np.diff(axes[name]) > 0):
            raise ValueError(f"Unexpected {name} coordinate metadata or ordering")
    np.testing.assert_array_equal(axes["vza"], VZA)
    np.testing.assert_array_equal(axes["raa"], RAA)
    for name in FIELDS:
        var = file[name]
        unit = "1" if name.startswith("rho_") else "W m-2 sr-1"
        if var.dimensions != DIMENSIONS or var.units != unit or np.dtype(var.dtype) != np.dtype("f4"):
            raise ValueError(f"Unexpected TOA variable dimensions, units or storage type: {name}")
    if (file["F0"].dimensions != ("wavelength", "sza") or file["F0"].units != "W m-2"
            or file["spectral_nodes"].dimensions != file["F0"].dimensions):
        raise ValueError("Unexpected F0 or spectral-node coordinates")
    ids = {}
    for name, values in (("wind", WINDS), ("wavelength", BANDS), ("sza", SZAS)):
        ids[name] = {}
        for value in values:
            match = np.flatnonzero(axes[name] == value)
            if match.size != 1:
                raise ValueError(f"The test requires {name}={value}.")
            ids[name][value] = int(match[0])
    return ids


def sheet_index(ids, wind, band, sza):
    return ids["wind"][wind], ids["wavelength"][band], slice(None), slice(None), ids["sza"][sza]


def compare(candidate, reference, tolerance):
    coordinates = dict(wavelength_nm=BANDS, wind_m_s=WINDS, sza_deg=SZAS,
                       vza_deg=VZA.tolist(), raa_deg=RAA.tolist())
    result = dict(geometry=coordinates, bands={}, grid_and_units_checked=True,
                  total_cells=len(BANDS)*len(WINDS)*len(SZAS)*len(VZA)*len(RAA),
                  max_allowed_fraction_of_reference_I=tolerance)
    all_ok = True
    with Dataset(candidate) as test, Dataset(reference) as ref:
        ti, ri = inspect_grid(test), inspect_grid(ref)
        for band in BANDS:
            nodes = 7 if band in (687, 761) else 1
            f0_delta = 0.
            f0_bits = True
            fields = {name: dict(different_float32_values=0, max_abs_difference=0.,
                                 max_fraction_of_reference_I=0., worst_geometry=None) for name in FIELDS}
            for sza in SZAS:
                energies = []
                for ds, ix in ((test, ti), (ref, ri)):
                    key = (ix["wavelength"][band], ix["sza"][sza])
                    if valid_array(ds["spectral_nodes"], key).item() != nodes:
                        raise ValueError(f"Expected {nodes} spectral representatives at {band} nm, {sza} degrees")
                    energies.append(valid_array(ds["F0"], key))
                if min(x.item() for x in energies) <= 0.:
                    raise ValueError("F0 must be positive")
                f0_bits &= energies[0].dtype == energies[1].dtype and energies[0].tobytes() == energies[1].tobytes()
                f0_delta = max(f0_delta, float(abs(energies[0]-energies[1])))
            for wind, sza in itertools.product(WINDS, SZAS):
                tk = sheet_index(ti, wind, band, sza)
                rk = sheet_index(ri, wind, band, sza)
                for prefix in ("rho", "Ltoa"):
                    intensity = valid_array(ref[prefix+"_I"], rk).astype(np.float64)
                    if (intensity <= 0.).any() or (valid_array(test[prefix+"_I"], tk) <= 0.).any():
                        raise ValueError(f"Nonpositive {prefix}_I at {wind}, {sza}, {band}")
                    for s in "IQU":
                        name = f"{prefix}_{s}"
                        a = valid_array(test[name], tk)
                        b = valid_array(ref[name], rk)
                        delta = np.abs(a.astype(np.float64) - b)
                        ratio = delta/intensity
                        it, iv = np.unravel_index(np.argmax(ratio),ratio.shape)
                        stats = fields[name]
                        stats["different_float32_values"] += int(np.count_nonzero(a.view("u4") != b.view("u4")))
                        stats["max_abs_difference"] = max(stats["max_abs_difference"], float(delta.max()))
                        if ratio[it, iv] > stats["max_fraction_of_reference_I"]:
                            stats["max_fraction_of_reference_I"] = float(ratio[it, iv])
                            stats["worst_geometry"] = dict(wind_m_s=wind, sza_deg=sza,
                                                           raa_deg=float(RAA[it]), vza_deg=float(VZA[iv]))
            same = all(v["different_float32_values"] == 0 for v in fields.values())
            worst = max(v["max_fraction_of_reference_I"] for v in fields.values())
            all_ok &= bool(f0_bits) and (same if tolerance == 0. else worst <= tolerance)
            result["bands"][str(band)] = dict(spectral_nodes_per_1nm=nodes,
                F0_float64_bitwise_equal=bool(f0_bits), F0_max_abs_difference_W_m2=f0_delta,
                all_six_fields_bitwise_equal=same, fields=fields)
    result["total_stokes_values"] = result["total_cells"] * len(FIELDS)
    result["total_different_float32_values"] = sum(v["different_float32_values"]
        for b in result["bands"].values() for v in b["fields"].values())
    result["pass"] = bool(all_ok)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-fraction-of-I", dest="tolerance", type=float, default=0.,
                        help="Default 0 requires bitwise equality. Always report all deviations.")
    args = parser.parse_args()
    if not np.isfinite(args.tolerance) or args.tolerance < 0.:
        parser.error("Tolerance must be finite and nonnegative.")
    report = compare(args.candidate, args.reference, args.tolerance)
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf8")
    print(f"{report['total_stokes_values']:,} values, {report['total_different_float32_values']:,} bitwise differences")
    raise SystemExit(0 if report["pass"] else 1)
