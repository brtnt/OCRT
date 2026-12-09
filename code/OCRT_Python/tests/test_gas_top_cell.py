"""Constant gas density gives an independent two-endpoint optical-depth check."""
from types import SimpleNamespace

import numpy as np
import pytest

from ocrt_py.absorption import N_GAS
from ocrt_py.atmos import apply_gas_absorption
from ocrt_py.atmos_batch import apply_gas_absorption_batch


@pytest.mark.parametrize("cross_section", [0.0, 5e-24])
def test_top_cell_scattering_depth(cross_section):
    # 1e5 ppm of 1e19 molecules/cm3 over 1 km gives 1e23 gas molecules/cm2.
    gas_profile = SimpleNamespace(z_km=np.array([0., 2.]), n_total=np.full(2, 1e19),
                                  mr=np.full((N_GAS, 2), 1e5), column_default=np.ones(N_GAS))
    tables = [SimpleNamespace(available=False) for _ in range(N_GAS)]
    tables[2] = SimpleNamespace(available=True, n_layers=1, wl=[760., 762.],
                                sigma=np.full((1, 2), cross_section))
    gas = SimpleNamespace(atm=gas_profile, xsec=tables, overridden=[False] * N_GAS)
    heights = np.array([[1., 0.], [2., 0.]])
    h = np.array([[0., 0.2], [0., 0.3]])
    particle = np.array([[0.25, 0.4], [0.3, 0.15]])
    molecular = np.array([[0.75, 0.5], [0.65, 0.8]])
    batch = SimpleNamespace(nt=1, h=h.copy(), mu_sun=np.full(2, 0.8),
                            xdel=particle.copy(), ydel=molecular.copy())
    apply_gas_absorption_batch(batch, gas, 761., heights)

    for i in range(2):
        single = SimpleNamespace(n_layers=1, h=h[i].copy(), mu_sun=0.8,
                                 xdel=particle[i].copy(), ydel=molecular[i].copy())
        apply_gas_absorption(single, gas, 761., heights[i])
        extinction = h[i, 1] + cross_section * 1e23 * heights[i, 0]
        np.testing.assert_allclose(single.h[1], extinction, rtol=1e-14)
        for name, initial in (("xdel", particle[i]), ("ydel", molecular[i])):
            actual = getattr(single, name)
            np.testing.assert_allclose(actual * extinction, initial * h[i, 1], rtol=1e-14)
            np.testing.assert_array_equal(actual, getattr(batch, name)[i])
