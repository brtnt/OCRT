"""Exercise a real worker with manufactured emission, an analytic water slab and a thin atmosphere."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np


CORE = Path(__file__).resolve().parents[3] / "code" / "OCRT_C"
HERE = Path(__file__).resolve().parent
TENSOR = 0.1 * np.array([[1.6, 0., -.31], [0., .65, 0.], [-.31, 0., 1.25]])
ISOTROPIC = .1 * np.eye(3)
SZA = 40.
# Choose an air quadrature node to avoid view-direction interpolation in the Beer test.
MU = np.polynomial.legendre.leggauss(48)[0][-9]
VZA = float(np.rad2deg(np.arccos(MU)))
RAA = 70.
F0 = 2.


def gas_profile(core, target, tau):
    data = np.loadtxt(core / "inputs/afgl_atm/afgl_usstd76.dat", encoding="utf8")
    z = data[:, 0]
    density = data[:, 3] * data[:, 6] * 1.e-6
    column = .5 * (density[:-1] + density[1:]) * np.diff(z) * 1.e5
    np.savetxt(target, np.column_stack((z[:-1], z[1:], tau * column / column.sum(), column)),
               fmt="%.17g")


def write_source(path, tensor):
    z = np.array([0., 1.7, 3.3, 9.])
    with path.open("w", encoding="ascii") as f:
        f.write(f"OCRT_VOLUME_1 555 {len(z)} 0\n")
        for level in z:
            components = tensor[(0, 1, 2, 0, 0, 1), (0, 1, 2, 1, 2, 2)] * (1. + .11 * level)
            f.write(" ".join(f"{x:.17g}" for x in (level, *components)) + "\n")


def slab(mu_air, phi_deg, n, tensor):
    """Polarized emitting slab without scattering, followed by a flat Fresnel interface."""
    mu = np.sqrt(1. - (1. - mu_air**2) / n**2)
    phi = np.deg2rad(phi_deg + 180.)
    p = np.array([mu*np.cos(phi), mu*np.sin(phi), -np.sqrt(1.-mu**2)])
    s = np.array([-np.sin(phi), np.cos(phi), 0.])
    pp, ss, ps = p @ tensor @ p, s @ tensor @ s, p @ tensor @ s
    ext, height = .2, 9.
    x = ext*height/mu
    integral = (1.-np.exp(-x))/ext + .11*mu/ext**2*(1.-(1.+x)*np.exp(-x))
    rp = ((mu-n*mu_air)/(mu+n*mu_air))**2
    rs = ((n*mu-mu_air)/(n*mu+mu_air))**2
    tp, ts = (1.-rp)/n**2, (1.-rs)/n**2
    return integral*np.array([tp*pp+ts*ss, tp*pp-ts*ss, np.sqrt(tp*ts)*2.*ps])


def vec(row, prefix):
    return np.array([row[prefix + "_" + s] for s in "IQU"])


def run(worker, core, work, tensor=TENSOR, coupled=True, pressure=0., gas_tau=0.,
        scattering=1.e-9, aerosol=0., raa=RAA, f0=F0, air_mu=24, wind=0., sza=SZA,
        elastic=False):
    source = work / "source.txt"
    write_source(source, tensor)
    args = ["--surface", "ocean", "--water-model", "iop", "--iop-a", ".2",
            "--iop-b", str(scattering), "--iop-bb", str(scattering * .10),
            "--sza", str(sza), "--vza", str(VZA), "--raa", str(raa), "--wind-speed", str(wind),
            "--wavelength", "555", "--n-mu-water", "48", "--water-m-max", "2",
            "--n-mu", str(air_mu), "--m-max", "2", "--n-layers", "40",
            "--pressure", str(pressure), "--aod-555", str(aerosol)]
    if aerosol:
        args += ["--mie", str(core / "inputs/M50C.mie")]
    for gas in ("o3", "h2o", "no2", "o2", "co2", "ch4"):
        if gas == "o2" and gas_tau:
            path = work / "o2.dat"
            gas_profile(core, path, gas_tau)
            args += ["--band-gas-profile", "o2", str(path)]
        else:
            args += ["--gas-column-" + gas, "0"]
    if not elastic:
        args += ["--review-volume-source", str(source), "--review-emission-f0", str(f0)]
        if coupled:
            args += ["--volume-toa"]
    env = dict(os.environ, OCRT_ADVANCED="1", OCRT_DEBUG="1", OMP_NUM_THREADS="1",
               OMP_DYNAMIC="FALSE", OCRT_SURFACE_PERSIST_CACHE_MODE="off")
    p = subprocess.run([str(worker), *args], cwd=core, env=env, capture_output=True,
                       encoding="utf8", errors="replace", timeout=480)
    if p.returncode:
        raise RuntimeError(f"Worker code {p.returncode}: {p.stderr[-2500:]}")
    if elastic:
        row, = (line for line in p.stdout.splitlines() if " TOA_rho_I=" in line)
        return {k:float(v) for k,v in (token.split("=") for token in row.split() if "=" in token)}
    rows = [line for line in p.stdout.splitlines() if line.startswith("OCRT_VOLUME_RESULT ")]
    if len(rows) != 1:
        raise RuntimeError(f"Expected one source result, found {len(rows)}")
    return {k: float(v) for k, v in (item.split("=") for item in rows[0].split()[1:])}


def relative_error(actual, expected):
    return float(np.max(np.abs(actual - expected)) / abs(expected[0]))


def audit(args, work):
    core = args.core.resolve()
    worker = args.worker.resolve()
    cases = {}
    rows = {}
    errors = {}

    def compare(name, value, limit):
        if not math.isfinite(value) or abs(value) > limit:
            errors[name] = {"value": value, "limit": limit}
        return value

    def obtain(name, **kwargs):
        r = run(worker, core, work, coupled=not args.baseline, **kwargs)
        rows[name] = r
        print(name, "done", flush=True)
        if not args.baseline:
            field = vec(r, "Ltoa_inelastic")
            compare(name + "_Stokes_cone", max(0., np.linalg.norm(field[1:]) - field[0]), 2.e-12)
            compare(name + "_total", float(np.max(abs(vec(r, "Ltoa_total")
                    - vec(r, "Ltoa_elastic") - field))), 1.e-12)
        return r

    clear = obtain("clear")
    above_theory = slab(MU, RAA, clear["n_water"], TENSOR)
    clear_key = "Lu_air" if args.baseline else "Ltoa_inelastic"
    cases["clear_vs_analytic_slab"] = dict(
        VZA_deg=VZA, expected=above_theory.tolist(), computed=vec(clear, clear_key).tolist(),
        max_absolute_error_over_I=compare("clear_vs_slab", relative_error(vec(clear, clear_key), above_theory), .001))
    tau = .35
    gas = obtain("absorption_only", gas_tau=tau)
    mu0 = np.cos(np.deg2rad(SZA))
    measured_tau = -mu0 * np.log(gas["Ed_direct"] / clear["Ed_direct"])
    cases["known_absorption"] = dict(input_vertical_tau=tau, measured_vertical_tau=measured_tau)
    compare("known_absorption_tau", measured_tau-tau, .002)
    if not args.baseline:
        exact = np.exp(-tau/MU)
        expected = vec(clear, clear_key)*exact
        cases["known_absorption"].update(
            expected_transmittance=exact, expected=expected.tolist(), computed=vec(gas, clear_key).tolist(),
            max_absolute_error_over_I=compare("Beer", relative_error(vec(gas, clear_key), expected), .002))
        for label, r in (("clear", clear), ("absorption_only", gas)):
            compare(label + "_no_scattering_return", r["Ed_return_air"], 1.e-14)
    if args.baseline:
        print("Baseline phase complete", flush=True)
    else:
        # Upper/lower symmetry of the Rayleigh Mueller kernel sends half the scattered
        # power from each ray to either hemisphere. In the thin limit its scattering
        # probability is tau/mu and the boundary photon flux is L*mu*dOmega.
        thin = obtain("thin_rayleigh", pressure=2., tensor=ISOTROPIC)
        thin_tau = -mu0*np.log(thin["Ed_direct"]/clear["Ed_direct"])
        x, w = np.polynomial.legendre.leggauss(128)
        angular_integral = np.pi*.5*sum(wj*slab((u+1.)*.5, 0., thin["n_water"], ISOTROPIC)[0]
                                         for u, wj in zip(x, w))
        expected = thin_tau*angular_integral
        cases["thin_rayleigh_return"] = dict(vertical_tau=thin_tau, expected_first_order=expected,
            computed=thin["Ed_return_air"], relative_error=compare("thin_rayleigh_hemisphere",
            thin["Ed_return_air"]/expected - 1., .035))
        thin_pol = obtain("thin_rayleigh_polarized", pressure=2.)
        cases["thin_rayleigh_polarized_limit"] = dict(
            source_analytic_vacuum=above_theory.tolist(), atmosphere_TOA=vec(thin_pol,clear_key).tolist(),
            max_change_over_vacuum_I=compare("polarized_vacuum_limit",
            relative_error(vec(thin_pol,clear_key), above_theory), .001))
        # A genuinely scattering water body makes propagation of the atmospheric return observable.
        common = dict(pressure=1013.25, scattering=.20)
        ray = obtain("rayleigh", **common)
        names = ("ocrt_x86-64-v3.exe", "ocrt.exe") if os.name == "nt" else ("ocrt",)
        builds = [core / "build" / name for name in names]
        engine = next((p for p in builds if p.is_file()), builds[0])
        original = run(engine, core, work, elastic=True, **common)
        expected_elastic = vec(original, "TOA_rho") * F0*mu0/np.pi
        cases["elastic_TOA_standard_binary"] = dict(expected_radiance=expected_elastic.tolist(),
            measured=vec(ray, "Ltoa_elastic").tolist(), max_absolute_error_over_I=compare("elastic_core",
            relative_error(vec(ray,"Ltoa_elastic"), expected_elastic), 3.e-8))
        mirror = obtain("mirror", raa=360.-RAA, **common)
        double = obtain("twice_source", tensor=2.*TENSOR, **common)
        weak = obtain("weak_source", tensor=1.e-8*TENSOR, **common)
        zero = obtain("zero_source", tensor=0.*TENSOR, **common)
        other_f0 = obtain("twice_f0", f0=2*F0, **common)
        other_sza = obtain("other_solar_direction", sza=55., **common)
        ref = vec(ray, clear_key)
        for key, other, expected in (("mirror", mirror, ref * [1,1,-1]), ("source_linearity", double, 2*ref),
                                     ("weak_source_linearity", weak, 1.e-8*ref),
                                     ("solar_irradiance_independence", other_f0, ref),
                                     ("solar_direction_independence", other_sza, ref)):
            cases[key] = compare(key, relative_error(vec(other, clear_key), expected), 2.e-7)
        compare("return_linearity", double["Ed_return_air"]/ray["Ed_return_air"] - 2., 1.e-6)
        compare("zero_return", zero["Ed_return_air"], 1.e-14)
        compare("zero_toa", float(np.max(abs(vec(zero, clear_key)))), 1.e-14)
        delta_surface = vec(ray, "Lu_coupled_air") - vec(ray, "Lu_air")
        if not (ray["Ed_return_air"] > 0 and delta_surface[0] > 0):
            errors["surface_feedback"] = {"Ed_return_air": ray["Ed_return_air"], "delta_I": float(delta_surface[0])}
        cases["rayleigh_water_feedback"] = dict(downward_return=ray["Ed_return_air"],
            surface_IQU_change=delta_surface.tolist(), TOA=ref.tolist(),
            iterations=ray["coupling_iterations"], residual=ray["coupling_residual"])
        if not args.fast:
            aer = obtain("aerosol_rayleigh", aerosol=.1, **common)
            if not aer["Ed_return_air"] > 0.:
                errors["aerosol_return"] = aer["Ed_return_air"]
            cases["aerosol_rayleigh"] = dict(TOA=vec(aer, clear_key).tolist(),
                Ed_return_air=aer["Ed_return_air"], iterations=aer["coupling_iterations"])
            rough = obtain("rough_surface", aerosol=.1, wind=3., **common)
            rough_mirror = obtain("rough_surface_mirror", aerosol=.1, wind=3., raa=360.-RAA, **common)
            cases["rough_meridional_symmetry"] = dict(TOA=vec(rough, clear_key).tolist(),
                Ed_return_air=rough["Ed_return_air"], iterations=rough["coupling_iterations"],
                relative_error=compare("rough_mirror", relative_error(vec(rough_mirror, clear_key),
                vec(rough, clear_key)*[1,1,-1]), 2.e-7))
    return {"results": cases, "raw": rows, "errors": errors}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--core", type=Path, default=CORE)
    ap.add_argument("--worker", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--baseline", action="store_true", help="Check the manufactured inputs in a legacy surface worker.")
    ap.add_argument("--fast", action="store_true", help="Omit the aerosol case.")
    args = ap.parse_args()
    with tempfile.TemporaryDirectory(prefix="ocrt_toa_qa_") as folder:
        result = audit(args, Path(folder))
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print(json.dumps(result["errors"], indent=2), flush=True)
    raise SystemExit(bool(result["errors"]))


if __name__ == "__main__":
    main()
