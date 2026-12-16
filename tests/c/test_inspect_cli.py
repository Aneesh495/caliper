"""Exercise artifact errors through the native inspection command."""
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest


CLI = Path(sys.argv.pop(1)).resolve()


class InspectArtifactTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        self.scan = self.path / "scan.ply"
        self.scan.write_text(
            "ply\nformat ascii 1.0\nelement vertex 1\n"
            "property float x\nproperty float y\nproperty float z\n"
            "end_header\n0.2 0.2 0\n", encoding="ascii")
        self.mesh = self.path / "cad.stl"
        triangle = struct.pack("<12fH", 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0)
        self.mesh.write_bytes(bytes(80) + struct.pack("<I", 1) + triangle)

    def inspect(self, *options):
        return subprocess.run([str(CLI), "inspect", str(self.scan), str(self.mesh), *options],
                              check=False, capture_output=True, text=True)

    def test_requested_artifacts_are_written(self):
        ply, csv = self.path / "out.ply", self.path / "out.csv"
        result = self.inspect("--output", str(ply), "--csv", str(csv))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue(ply.read_text().startswith("ply\n"))
        self.assertTrue(csv.read_text().startswith("point_index,"))

    def test_unwritable_destination_is_an_operational_error(self):
        for option in ("--output", "--csv"):
            for path in [self.path / "missing" / "report", Path("/dev/full")]:
                if path == Path("/dev/full") and not path.exists():
                    continue
                with self.subTest(option=option, path=path):
                    result = self.inspect(option, str(path))
                    self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                    self.assertIn(str(path), result.stderr)


if __name__ == "__main__":
    unittest.main()
