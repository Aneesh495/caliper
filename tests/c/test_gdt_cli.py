"""Exercise the native GD&T command and its process exit contract."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


CLI = Path(sys.argv.pop(1)).resolve()


class GdtCliTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.scan = Path(self.temp.name) / "sample.ply"

    def run_gdt(self, points, *options):
        header = ("ply\nformat ascii 1.0\n"
                  f"element vertex {len(points)}\n"
                  "property float x\nproperty float y\nproperty float z\n"
                  "end_header\n")
        self.scan.write_text(header + "".join(f"{x} {y} {z}\n" for x, y, z in points), encoding="ascii")
        return subprocess.run([str(CLI), "gdt", str(self.scan), *options],
                              capture_output=True, text=True, check=False)

    def test_inadequate_scan_never_prints_a_compliance_report(self):
        result = self.run_gdt([(1, 0, 0)] * 4)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("at least five scan vertices", result.stderr)
        self.assertNotIn("Overall Result", result.stdout)

    def test_invalid_and_missing_limits_are_rejected(self):
        points = [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0), (1, 0, 0)]
        for options, diagnostic in [
            (("--flatnes", "0.1"), "unknown gdt option"),
            (("--flatness",), "requires a value"),
            (("--cylindricity", "--flatness", "0.1"), "requires a value"),
            (("--flatness", "0.1mm"), "a positive finite number"),
            (("--flatness", "0"), "a positive finite number"),
            (("--cylindricity", "inf"), "a positive finite number"),
        ]:
            with self.subTest(options=options):
                result = self.run_gdt(points, *options)
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertIn(diagnostic, result.stderr)
                self.assertNotIn("Overall Result", result.stdout)

    def test_valid_limits_keep_both_inspection_statuses(self):
        points = [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0), (1, 0, 0.04)]
        passed = self.run_gdt(points, "--flatness", "0.05", "--cylindricity", "0.04")
        self.assertEqual(passed.returncode, 0, passed.stdout + passed.stderr)
        self.assertIn("[COMPLIANT]", passed.stdout)
        failed = self.run_gdt(points, "--flatness", "0.02")
        self.assertEqual(failed.returncode, 2, failed.stdout + failed.stderr)
        self.assertIn("[NON-COMPLIANT]", failed.stdout)


if __name__ == "__main__":
    unittest.main()
