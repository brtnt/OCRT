"""Regression checks for solar/response weighting of layer-resolved O2 nodes."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from inelastic_gas_bands import GasBands


class SolarBandNodes(unittest.TestCase):
    def setUp(self):
        # Two O2 layers have distinct spectra and share one constant incident F0.
        self.gas = GasBands(Path("."), ["--sza", "40"])
        self.wave = np.linspace(760.5, 761.5, 1001)
        x = self.wave-761
        self.tau = np.array([.012+3.*np.exp(-((x-.02)/.03)**2),
                             .0002+.8*np.exp(-((x+.11)/.015)**2)])
        self.gas._meta = {"assets":{"o2a":{"step_nm":.001}}}
        self.gas._spectra["o2a"] = (self.wave,self.tau.sum(axis=0),self.tau,
                                    np.full(len(x),2.),np.array([0.,1.,2.]),np.array([5.,3.]))

    def test_closure_at_each_interface(self):
        nodes = self.gas.toa_solar_nodes(761., 30., groups=8, profile_mapping=True)
        self.assertLessEqual(len(nodes), 32)
        self.assertAlmostEqual(sum(row[2] for row in nodes), 2., places=12)
        mu = 1/(1/self.gas.mu+1/np.cos(np.radians(30.)))
        for level in range(2):
            signal = 2*np.exp(-self.tau[level:].sum(axis=0)/mu)
            exact = np.sum(.5*(signal[1:]+signal[:-1])*np.diff(self.wave))
            grouped = sum(w*np.exp(-profile[level:,2].sum()/mu) for _,_,w,profile in nodes)
            self.assertAlmostEqual(grouped, exact, places=12)

    def test_compact_response_and_partial_bins(self):
        # Identically 0.3 inside its tabulated interval with nonzero end values.
        # Both endpoints lie between the spectroscopy grid samples.
        nodes = self.gas.toa_solar_nodes(761., 30., response=([760.9821,761.0034],[.3,.3]),
                                         groups=8,profile_mapping=True)
        self.assertAlmostEqual(sum(row[2] for row in nodes), 2*.3*(761.0034-760.9821), places=13)
        self.assertTrue(all(760.9821 <= row[1] <= 761.0034 for row in nodes))
        triangle = ([761.00013,761.00023,761.00047],[0.,1.,0.])
        nodes = self.gas.toa_solar_nodes(761., 30., response=triangle,profile_mapping=True)
        self.assertAlmostEqual(sum(row[2] for row in nodes), triangle[0][-1]-triangle[0][0], places=13)
        self.assertEqual(self.gas.toa_solar_nodes(761.,30.,response=([762.,763.],[1.,1.])), [])
        self.assertEqual(self.gas.toa_solar_nodes(761.,30.,response=([760.,762.],[0.,0.])), [])

    def test_profile_mapping_is_opt_in(self):
        implicit = self.gas.toa_solar_nodes(761., 30., groups=3)
        explicit = self.gas.toa_solar_nodes(761., 30., groups=3, profile_mapping=False)
        for original, actual in zip(implicit, explicit, strict=True):
            self.assertEqual(original[:3], actual[:3])
            np.testing.assert_array_equal(original[3],actual[3])


if __name__ == "__main__":
    unittest.main()
