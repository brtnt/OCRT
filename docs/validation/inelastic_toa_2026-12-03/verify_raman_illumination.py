"""Measure the sky's direct contribution to the directional Raman pump in a real coupled scene."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--core", type=Path, required=True)
    ap.add_argument("--worker", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    core = args.core.resolve()
    sys.path[:0] = [str(core / "scripts"), str(core.parent / "OCRT_Inelastic")]
    from inelastic_fields import load_native, irradiances, raman_tensor

    scene = ["--surface", "ocean", "--water-model", "ocrt", "--ocrt-chl", "5", "--ocrt-tsm", "1",
             "--ocrt-tsm-species", "red_clay", "--ocrt-adom440", ".05", "--water-temperature", "20",
             "--water-salinity", "38.4", "--sza", "40", "--vza", "30", "--raa", "90", "--wind-speed", "3",
             "--pressure", "1013.25", "--aod-555", ".1", "--mie", str(core / "inputs/M50C.mie"),
             "--debug-water-max-depth", "30", "--debug-water-n-layers", "120", "--n-mu-water", "48",
             "--water-m-max", "2", "--debug-water-max-orders", "600", "--ocrt-mie-truncation",
             "--wavelength", "466", "--review-excitation-f0", "1"]
    env = dict(os.environ, OCRT_ADVANCED="1", OCRT_DEBUG="1", OMP_NUM_THREADS="1",
               OCRT_INELASTIC_DEPTH_M="30", OCRT_SURFACE_PERSIST_CACHE_MODE="off", OMP_DYNAMIC="FALSE")
    with tempfile.TemporaryDirectory(prefix="ocrt_raman_sky_") as tmp:
        path = Path(tmp) / "excitation.bin"
        p = subprocess.run([str(args.worker.resolve()), *scene, "--review-excitation-out", str(path)],
                           cwd=core, env=env, capture_output=True, encoding="utf8", errors="replace",
                           timeout=480)
        if p.returncode:
            raise RuntimeError(p.stderr[-2200:])
        full = load_native(path)
    moment = raman_tensor(full)
    # Exact linear decomposition of the captured field, with its water-scattered part
    # kept distinct; it can contain photons initially coming from either sun or sky.
    parts = []
    fields = ["beam_stokes_W_m2_nm", "sky_top_fourier", "scattered_fourier"]
    for keep in fields:
        partial = dict(full)
        for name in fields:
            if name != keep:
                partial[name] = np.zeros_like(full[name])
        partial.update(irradiances(partial))
        parts.append(raman_tensor(partial))
    np.testing.assert_allclose(sum(parts), moment, rtol=2.e-13, atol=2.e-15)
    z = full["depth_m"]
    # For an upward direction in the sun's principal plane, p=(mu,0,-sin theta)
    # and s=(0,1,0). Trace against p⊗p+s⊗s gives the Raman radiant intensity.
    mu = .6
    st = np.sqrt(1.-mu**2)
    contraction = np.array([mu**2, 1., st**2, 0., -2.*mu*st, 0.])
    records = []
    for depth in (0., 5., 15.):
        response = np.array([np.interp(depth, z, part @ contraction) for part in parts])
        scalar = [np.interp(depth, z, col) for col in full["E0_W_m2_nm"].T]
        assert np.all(response > 0.) and all(x > 0. for x in scalar)
        records.append(dict(depth_m=depth, scalar_E0_direct_sky_scattered=scalar,
                            directional_Raman_moment_direct_sky_scattered=response.tolist(),
                            unscattered_sky_fraction=float(response[1]/response.sum())))
    result = dict(excitation_wavelength_nm=466, F0_W_m2_nm=1., outgoing_water_mu=mu, outgoing_azimuth_deg=0.,
                  directional_moment_description="Before multiplying by the Raman wavelength redistribution coefficient",
                  pressure_hPa=1013.25, aerosol_optical_depth_555=.1, chl_mg_m3=5, tsm_g_m3=1,
                  aDOM440_m1=.05, sza_deg=40., wind_m_s=3., water_mu_nodes=len(full["mu_abs"]),
                  transmitted_sky_fourier_orders=list(range(len(full["sky_top_fourier"]))),
                  records=records, max_superposition_abs_error=float(np.max(np.abs(sum(parts)-moment))))
    args.output.write_text(json.dumps(result, indent=2)+"\n", encoding="utf8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
