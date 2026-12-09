"""Contract tests; set OCRT_TEST_ROOT/EXE for native Rayleigh equivalence."""
import csv
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "run_hyperspectral.py"
SPEC = importlib.util.spec_from_file_location("hyperspectral", SCRIPT)
hs = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(hs)

ENGINE_ARGS = ["--sza", "30", "--surface", "black", "--pressure", "1013.25",
               "--lut-vza-step", "30", "--lut-vza-max", "60", "--lut-raa-step", "90"]
for gas in ("h2o", "o3", "no2", "o2", "co2", "ch4"):
    ENGINE_ARGS += ["--gas-column-" + gas, "0"]


class Contracts(unittest.TestCase):
    def test_oxygen_band_layers_are_opt_in_and_respect_native_scene(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "src").mkdir()
            (root / "src" / "main.c").write_text("/* fixture */", encoding="ascii")
            (root / "inputs").mkdir()
            base = ["--ocrt-root", str(root), "--exe", sys.executable,
                    "--outdir", str(root / "out"), "--start", "683", "--stop", "782",
                    "--step", "1", "--plan-only"]
            o2_on = ENGINE_ARGS.copy()
            o2_arg = o2_on.index("--gas-column-o2")
            del o2_on[o2_arg:o2_arg + 2]

            def plan(extra, scene):
                parsed = hs.parser().parse_args([*base, *extra, "--", *scene])
                return hs.prepare(parsed)[0]["jobs"]

            opt_in = ["--oxygen-band-layers", "25600"]
            jobs = plan(opt_in, o2_on)
            for job in jobs:
                wavelength = int(job["wavelength_nm"])
                selected = 684 <= wavelength <= 698 or 748 <= wavelength <= 781
                self.assertEqual("--n-layers" in job["argv"], selected)
                self.assertEqual("environment_overrides" in job, selected)
                if selected:
                    self.assertEqual(job["argv"][job["argv"].index("--n-layers")+1], "25600")
                    self.assertEqual(job["environment_overrides"], {"OCRT_ADVANCED": "1"})
            for extra, scene in (([], o2_on), (opt_in, ENGINE_ARGS)):
                self.assertTrue(all("--n-layers" not in j["argv"] for j in plan(extra, scene)))
            for job in plan(opt_in, o2_on + ["--n-layers", "1600"]):
                self.assertEqual(job["argv"].count("--n-layers"), 1)
                self.assertEqual(job["argv"][job["argv"].index("--n-layers")+1], "1600")
                self.assertNotIn("environment_overrides", job)
            for invalid in (["--oxygen-band-layers", "1"], [*opt_in, "--inelastic", "raman"]):
                with self.assertRaises(hs.RunError):
                    plan(invalid, o2_on)

    @unittest.skipUnless(os.environ.get("OCRT_INELASTIC_TEST_EXE"), "Set OCRT_INELASTIC_TEST_EXE to the direct C build")
    def test_direct_inelastic_preview_matches_driver(self):
        exe = os.environ["OCRT_INELASTIC_TEST_EXE"]
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "unused.csv"
            for process in ("raman", "cdom", "chl", "all"):
                cmd = [exe, *ENGINE_ARGS, "--wavelength", "443.125", "--inelastic", process,
                       "--output-full-grid", str(output)]
                preview = subprocess.run(cmd + ["--plan-only"], cwd=directory, capture_output=True)
                self.assertEqual(preview.returncode, 0, preview.stderr)
                self.assertEqual(json.loads(preview.stdout), hs.inelastic_spectral_plan([443.125], process))
                self.assertIn("자동 활성화", preview.stderr.decode("utf-8"))
                actual = subprocess.run(cmd, cwd=directory, capture_output=True)
                self.assertNotEqual(actual.returncode, 0)
                self.assertEqual(actual.stdout, b"")
                self.assertFalse(output.exists())

    def test_exact_decimal_grid_and_boundaries(self):
        self.assertEqual(hs.wavelength_grid("440", "440.3", "0.1"),
                         ["440", "440.1", "440.2", "440.3"])
        self.assertEqual(len(hs.wavelength_grid("330", "1100", "1")), 771)

    def test_invalid_grids(self):
        for grid in [("330", "330", "1"), ("440", "439", "1"),
                     ("329", "331", "1"), ("1099", "1101", "1"),
                     ("440", "442", "0"), ("440", "442", "-1"),
                     ("NaN", "442", "1"), ("440", "Infinity", "1"),
                     ("440", "441", "0.3"), ("440", "440.001", "0.0001")]:
            with self.subTest(grid=grid), self.assertRaises(ValueError):
                hs.wavelength_grid(*grid)

    def test_conflicting_native_modes(self):
        for extra in [("--wavelength", "443"), ("--batch", "x.csv"),
                      ("--batch-full-grid", "x.csv"), ("--output-full-grid", "x.csv"),
                      ("--output", "x.csv"), ("--vza", "30"), ("--raa", "90"),
                      ("--help",), ("--version",)]:
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                hs.validate_engine_args(ENGINE_ARGS + list(extra))
        hs.validate_engine_args(ENGINE_ARGS)

    def test_csv_validation_and_geometry(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "lut.csv"
            header = ["sza_deg", "wavelength_nm", "vza_deg", "raa_deg", "rho_I", "rho_Q", "rho_U"]
            def write(rows):
                with path.open("w", newline="", encoding="utf-8") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(header)
                    writer.writerows(rows)
            rows = [[30, 440, 0, 0, .1, -.01, 0], [30, 440, 30, 90, .2, -.02, -.001]]
            write(rows)
            first_header, first_geometry, count = hs.validate_csv(path, "440")
            self.assertEqual(count, 2)
            with self.assertRaises(ValueError):
                hs.validate_csv(path, "440", expected_surface="ocean")
            for wl in ("441",):
                with self.assertRaises(ValueError):
                    hs.validate_csv(path, wl)
            rows[1][4] = "nan"
            write(rows)
            with self.assertRaises(ValueError):
                hs.validate_csv(path, "440")
            rows[1][4] = .2
            rows[1][2] = 60
            write(rows)
            with self.assertRaises(ValueError):
                hs.validate_csv(path, "440", first_header, first_geometry)

    def test_plan_only_and_unimplemented_inelastic_do_not_write(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "src").mkdir()
            (root / "src" / "main.c").write_text("/* test-only source identity */", encoding="utf-8")
            (root / "inputs").mkdir()
            out = root / "output"
            cmd = [sys.executable, str(SCRIPT), "--ocrt-root", str(root),
                   "--exe", sys.executable, "--outdir", str(out), "--start", "440",
                   "--stop", "442", "--step", "1", "--plan-only"]
            result = subprocess.run(cmd + ["--"] + ENGINE_ARGS, capture_output=True, text=True, encoding="utf-8", errors="replace")
            self.assertEqual(result.returncode, 0, result.stderr)
            json.loads(result.stdout)
            self.assertFalse(out.exists())
            for process in ("raman", "chl", "cdom", "all"):
                result = subprocess.run(cmd + ["--inelastic", process, "--"] + ENGINE_ARGS,
                                        capture_output=True, text=True, encoding="utf-8", errors="replace")
                self.assertEqual(result.returncode, 0, result.stderr)
                plan = json.loads(result.stdout)
                self.assertFalse(plan["rt_executed"])
                self.assertEqual(plan["inelastic"], process)
                self.assertEqual(plan["output_nm"], [440, 441, 442])
                self.assertIn("1 nm", result.stderr)
                self.assertFalse(out.exists())
                result = subprocess.run(cmd[:-1] + ["--inelastic", process, "--"] + ENGINE_ARGS,
                                        capture_output=True, text=True, encoding="utf-8", errors="replace")
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertFalse(out.exists())

    def test_inelastic_wavelength_dependencies(self):
        plan = hs.inelastic_spectral_plan(range(330, 1101), "all")
        self.assertEqual(plan["excitation_nm"], list(range(291, 855)))
        self.assertEqual(plan["additional_nm"], list(range(291, 330)))
        self.assertEqual(plan["elastic_solve_nm"], list(range(291, 1101)))
        sparse = hs.inelastic_spectral_plan([330, 1100], "raman")
        self.assertEqual(sparse["excitation_nm"], [*range(291, 305), *range(761, 855)])
        self.assertEqual(sparse["elastic_solve_nm"], sorted(sparse["excitation_nm"] + [330, 1100]))
        for process, required in (("cdom", range(330, 491)), ("chl", range(370, 701))):
            plan = hs.inelastic_spectral_plan([443, 443.125], process)
            self.assertEqual(plan["excitation_nm"], list(required))
            self.assertEqual(plan["additional_nm"], [nm for nm in required if nm != 443])
            self.assertEqual(plan["elastic_solve_nm"], sorted([*required, 443.125]))

    def test_geometry_only_csv_is_not_a_successful_calculation(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "empty_physics.csv"
            path.write_text("sza_deg,wavelength_nm,vza_deg,raa_deg\n30,440,0,0\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                hs.validate_csv(path, "440")

    def test_water_convergence_is_required(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "water.csv"
            header = ["case_kind", "sza_deg", "wavelength_nm", "vza_deg", "raa_deg",
                      "Rrs_I", "Rrs_Q", "Rrs_U", "rrs_I", "rrs_Q", "rrs_U",
                      "TOA_rho_I", "TOA_rho_Q", "TOA_rho_U", "water_converged"]
            row = ["ocean_rrs_grid", 30, 440, 0, 0, .1, -.01, 0, .1, -.01, 0, .1, -.01, 0, 0]
            for include_flag in (True, False):
                with path.open("w", newline="", encoding="utf-8") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(header if include_flag else header[:-1])
                    writer.writerow(row if include_flag else row[:-1])
                with self.assertRaises(ValueError):
                    hs.validate_csv(path, "440")


@unittest.skipUnless(os.environ.get("OCRT_TEST_EXE") and os.environ.get("OCRT_TEST_ROOT"),
                     "Set OCRT_TEST_EXE and OCRT_TEST_ROOT for real C engine tests")
class NativeRayleigh(unittest.TestCase):
    def command(self, output, extra=()):
        return [sys.executable, str(SCRIPT), "--ocrt-root", os.environ["OCRT_TEST_ROOT"],
                "--exe", os.environ["OCRT_TEST_EXE"], "--outdir", str(output),
                "--start", "440", "--stop", "442", "--step", "1", *extra,
                "--", *ENGINE_ARGS]

    def test_three_wavelength_lut_matches_direct_engine(self):
        with tempfile.TemporaryDirectory(prefix="ocrt 한글 ") as directory:
            root = Path(directory)
            output = root / "spectrum"
            result = subprocess.run(self.command(output, ("--workers", "2", "--raa-max", "180")),
                                    capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=180)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            with (output / "spectral_lut.csv").open(newline="", encoding="utf-8") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 27)
            env = {**os.environ, "OMP_NUM_THREADS": "1"}
            for wavelength in (440, 441, 442):
                direct = root / f"direct_{wavelength}.csv"
                cmd = [os.environ["OCRT_TEST_EXE"], *ENGINE_ARGS, "--wavelength", str(wavelength),
                       "--output-full-grid", str(direct)]
                baseline = subprocess.run(cmd, cwd=os.environ["OCRT_TEST_ROOT"], env=env,
                                          capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=60)
                self.assertEqual(baseline.returncode, 0, baseline.stderr)
                with direct.open(newline="", encoding="utf-8") as stream:
                    expected = [row for row in csv.DictReader(stream) if float(row["raa_deg"]) <= 180]
                actual = [row for row in rows if float(row["wavelength_nm"]) == wavelength]
                self.assertEqual(actual, expected)
            before = (output / "spectral_lut.csv").read_bytes()
            repeated = subprocess.run(self.command(output), capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=30)
            self.assertNotEqual(repeated.returncode, 0)
            self.assertEqual((output / "spectral_lut.csv").read_bytes(), before)

    def test_timeout_does_not_publish_completed_spectrum(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "timeout"
            result = subprocess.run(self.command(output, ("--timeout", "0.000001", "--workers", "2")),
                                    capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=30)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse((output / "spectral_lut.csv").exists())
            manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
            self.assertIn("fail", manifest["status"].lower())

    def test_pure_water_spectrum_matches_direct_engine(self):
        args = ["--sza", "30", "--surface", "ocean", "--wind-speed", "0", "--pressure", "0",
                "--water-model", "ocrt", "--ocrt-chl", "0", "--ocrt-tsm", "0",
                "--ocrt-adom440", "0", "--lut-vza-step", "30", "--lut-vza-max", "30",
                "--lut-raa-step", "11"]
        for gas in ("h2o", "o3", "no2", "o2", "co2", "ch4"):
            args += ["--gas-column-" + gas, "0"]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            output = root / "water"
            cmd = [sys.executable, str(SCRIPT), "--ocrt-root", os.environ["OCRT_TEST_ROOT"],
                   "--exe", os.environ["OCRT_TEST_EXE"], "--outdir", str(output),
                   "--start", "555", "--stop", "556", "--step", "1", "--", *args]
            result = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=180)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            with (output / "spectral_lut.csv").open(newline="", encoding="utf-8") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 132)  # ocean rounds 360/11 to 33 RAA samples
            env = {**os.environ, "OMP_NUM_THREADS": "1"}
            for wavelength in (555, 556):
                direct = root / f"water_direct_{wavelength}.csv"
                result = subprocess.run([os.environ["OCRT_TEST_EXE"], *args,
                                         "--wavelength", str(wavelength),
                                         "--output-full-grid", str(direct)],
                                        cwd=os.environ["OCRT_TEST_ROOT"], env=env,
                                        capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=90)
                self.assertEqual(result.returncode, 0, result.stderr)
                with direct.open(newline="", encoding="utf-8") as stream:
                    expected = list(csv.DictReader(stream))
                self.assertEqual([row for row in rows if float(row["wavelength_nm"]) == wavelength],
                                 expected)


if __name__ == "__main__":
    unittest.main()
