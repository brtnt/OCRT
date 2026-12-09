"""Spectral response conventions for the Rayleigh example."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

import numpy as np


SCRIPT = Path(__file__).resolve().parents[3]/"docs/manual/examples/rayleigh_sensor_band.py"
SPEC = importlib.util.spec_from_file_location("rayleigh_sensor_example", SCRIPT)
example = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(example)


class ResponseTests(unittest.TestCase):
    def test_linear_solar_times_linear_response(self):
        # With local coordinate u in [0,1], F=2+u and R=u, integral is 4/3.
        grid = np.array([760.5, 761.5])
        self.assertAlmostEqual(example.continuum_weight(*grid, (grid, np.array([0., 1.])),
                                                        (grid, np.array([2., 3.]))), 4/3)

    def test_srf_knots_inside_one_bin_are_included(self):
        wave = np.array([760.5, 760.8, 761.1, 761.5])
        srf = wave, np.array([0., 1., 0., 0.])
        solar = np.array([760., 762.]), np.ones(2)
        self.assertAlmostEqual(example.continuum_weight(760.5, 761.5, srf, solar), .3)

    def test_only_whole_flat_bins_can_reuse_a_band_result(self):
        x = np.array([760.4, 760.5, 761., 761.5, 761.6])
        self.assertEqual(example.uniform_bin_response(761, (x, np.array([0.,2.,2.,2.,0.]))), 2)
        self.assertIsNone(example.uniform_bin_response(761, (x, np.array([0.,2.,1.,2.,0.]))))
        self.assertIsNone(example.uniform_bin_response(761, (x[2:], np.ones(3))))

    def test_response_input_and_coverage(self):
        with tempfile.TemporaryDirectory() as scratch:
            csv_file = Path(scratch)/"response.csv"
            def read(samples):
                csv_file.write_text("wavelength_nm,response\n"+samples, encoding="utf8")
                return example.read_response(csv_file)
            wave, response = read("200,0\n760.5,0\n761,1\n761.5,0\n1200,0\n")
            np.testing.assert_array_equal(wave, [760.5,761,761.5])
            np.testing.assert_array_equal(response, [0,1,0])
            for invalid in ("300,0\n761,1\n", "760,1\n759,1\n", "760,0\n761,0\n",
                            "760,-1\n761,1\n", "760,nan\n761,1\n"):
                with self.assertRaises(ValueError):
                    read(invalid)


if __name__ == "__main__":
    unittest.main()
