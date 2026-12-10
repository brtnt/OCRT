"""Check workflow selection, native argument passthrough and executable isolation."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import ocrt_native as launcher


class DispatchTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.project = Path(tmp.name).resolve()
        self.core = self.project / "code/OCRT_C"
        self.bin = self.core / "build/gpu"
        self.suffix = ".exe" if os.name == "nt" else ""
        for directory in (self.bin, self.core / "inputs", self.core / "scripts", self.project / "docs/manual/examples"):
            directory.mkdir(parents=True)
        (self.bin / ("ocrt" + self.suffix)).write_bytes(b"OCRT_GPU_STATS device=")
        for script in ("run_hyperspectral", "run_inelastic"):
            (self.core / f"scripts/{script}.py").touch()
        for script in ("rayleigh_hyperspectral", "rayleigh_sensor_band"):
            (self.project / f"docs/manual/examples/{script}.py").touch()

    def launch(self, mode, args, **kw):
        with patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 5)) as proc:
            result = launcher.run(args, core=self.core, bin_dir=self.bin, mode=mode, **kw)
        self.assertEqual(result.returncode, 5)
        return proc.call_args.args[0], proc.call_args.kwargs

    def test_native_options_stay_native(self):
        original = ["--vza", "-0.5", "--output", "test path.csv", "--xyz"]
        cmd, opts = self.launch("native", original)
        self.assertEqual(cmd, [str(self.bin / ("ocrt" + self.suffix)), *original])
        self.assertEqual(opts["env"]["OCRT_CORE_ROOT"], str(self.core))
        self.assertNotIn("cwd", opts)

    def test_hyperspectral_separator(self):
        original = ["--threads", "2", "--", "--surface", "ocean", "--exe", "scene-option"]
        cmd, _ = self.launch("hyperspectral", original)
        self.assertEqual(cmd[-len(original):], original)
        self.assertEqual(cmd[cmd.index("--exe") + 1], str(self.bin / ("ocrt" + self.suffix)))
        self.assertEqual(cmd[cmd.index("--ocrt-root") + 1], str(self.core))

    def test_never_substitute_other_workers(self):
        with self.assertRaisesRegex(ValueError, "--fd-worker"):
            self.launch("rayleigh-fd", ["--fd-worker=build/cpu"])
        with self.assertRaisesRegex(ValueError, "different OCRT"):
            self.launch("inelastic", ["--root", str(self.project)])
        (self.bin / ("ocrt_inelastic_rt" + self.suffix)).write_bytes(b"cpu worker")
        with self.assertRaisesRegex(ValueError, "CUDA backend"):
            self.launch("native", ["--inelastic", "raman"])

    def test_spectral_workers(self):
        cmd, _ = self.launch("rayleigh-fd", ["--bands", "555"])
        self.assertEqual(cmd[cmd.index("--fd-worker") + 1], str(self.bin / ("ocrt_rayleigh_fd" + self.suffix)))
        cmd, _ = self.launch("rayleigh-fd", ["--profile=r38"])
        self.assertIn("--exe", cmd)
        self.assertIn("--band-worker", cmd)
        cmd, _ = self.launch("rayleigh-fd", ["--gas-free"])
        self.assertIn("--exe", cmd)
        self.assertNotIn("--band-worker", cmd)
        cmd, _ = self.launch("rayleigh-srf", ["--output", "example.csv"])
        self.assertIn("--worker", cmd)

    def test_high_mode_uses_local_controller(self):
        packaged = self.core.parent / "OCRT_Python/high_fd/generate_fd.py"
        packaged.parent.mkdir(parents=True)
        packaged.touch()
        cmd, _ = self.launch("rayleigh-fd-high", ["plan"], env={})
        self.assertIn(str(packaged), cmd)
        folder = self.project / "high precision"
        folder.mkdir()
        (folder / "generate_fd.py").touch()
        cmd, _ = self.launch("rayleigh-fd-high", ["plan"], env={"OCRT_HIGH_FD_DIR": str(folder)})
        self.assertIn(str(folder / "generate_fd.py"), cmd)
        self.assertEqual(cmd[cmd.index("--backend") + 1], "gpu")
        self.assertEqual(cmd[cmd.index("--precision") + 1], "high")


if __name__ == "__main__":
    unittest.main()
