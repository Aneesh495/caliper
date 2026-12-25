"""Regression tests for Python CLI numeric option validation."""

import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from caliper.geometry import TriangleMesh

ROOT = Path(__file__).resolve().parents[2]


def run_cli(*args):
    return subprocess.run(
        [sys.executable, "-m", "caliper.cli", *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )


class TestCliValidation(unittest.TestCase):
    def test_benchmark_uses_measured_positive_duration_and_reports_missing_support(self):
        import argparse
        import contextlib
        import io
        from unittest.mock import patch
        from caliper.cli import cmd_benchmark
        for times, expected_status, expected_text in (
            ([0., 5e-7, 0., 1e-3], 0, "800,000,000"),
            ([1., 1., 0., 1e-3], 1, "UNRESOLVED"),
        ):
            out = io.StringIO()
            with self.subTest(times=times), \
                 patch("caliper.synthetic.generate_engine_piston_mesh", return_value=[0]), \
                 patch("caliper.synthetic.sample_mesh_surface", return_value=[(0., 0., 0.)]), \
                 patch("caliper.cli.InspectionPipeline"), \
                 patch("caliper.cli.time.perf_counter", side_effect=times), \
                 contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(cmd_benchmark(argparse.Namespace(quick=True)), expected_status)
                self.assertIn(expected_text, out.getvalue())
                if expected_status:
                    self.assertNotIn("completed successfully", out.getvalue())

    def test_invalid_tolerances_are_rejected(self):
        cases = [("--tolerance", v) for v in ("-1", "0", "nan", "inf")]
        cases += [(opt, v) for opt in ("--flatness-tol", "--cylindricity-tol") for v in ("-1", "nan", "inf")]
        for option, value in cases:
            with self.subTest(option=option, value=value):
                result = run_cli("inspect", "--scan", "missing.ply", "--cad", "missing.stl", f"{option}={value}")
                self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
                self.assertIn("finite number in mm", result.stderr)
                self.assertNotIn("Traceback", result.stderr)

    def test_nonpositive_scenario_points_are_rejected(self):
        for value in ("0", "-5"):
            with self.subTest(value=value):
                result = run_cli("scenario", "--points", value)
                self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
                self.assertIn("must be a positive integer", result.stderr)
                self.assertNotIn("Traceback", result.stderr)


    def test_scenario_reports_a_blocked_output_directory(self):
        with tempfile.TemporaryDirectory() as scratch:
            output = Path(scratch) / "existing-file"
            output.write_text("keep", encoding="utf-8")
            result = run_cli("scenario", "--name", "piston", "--points", "50",
                             "--output-dir", str(output))
            self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
            self.assertIn("Cannot write scenario artifacts", result.stderr)
            self.assertIn(str(output), result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            self.assertNotIn("Artifacts   :", result.stdout)
            self.assertEqual(output.read_text(encoding="utf-8"), "keep")

    def test_inspect_rejects_a_truncated_cad_mesh(self):
        with tempfile.TemporaryDirectory() as scratch:
            work = Path(scratch)
            scan = work / "scan.ply"
            scan.write_text(
                "ply\nformat ascii 1.0\nelement vertex 1\nproperty float x\n"
                "property float y\nproperty float z\nend_header\n0 0 0\n",
                encoding="utf-8",
            )
            mesh = TriangleMesh([((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0))])
            cad = work / "mesh.stl"
            mesh.save_stl_binary(str(cad))
            valid = cad.read_bytes()
            # Keep one complete triangle so a partial mesh could otherwise be inspected.
            short = valid[:80] + struct.pack("<I", 2) + valid[84:] + b"\0" * 20
            for data, diagnostic in [
                (valid[:82], "Incomplete binary STL header"),
                (short, "Binary STL declares 2 triangles; triangle 2 is incomplete"),
            ]:
                with self.subTest(diagnostic=diagnostic):
                    cad.write_bytes(data)
                    with self.assertRaisesRegex(ValueError, diagnostic):
                        TriangleMesh.load_stl_binary(str(cad))
                    result = run_cli("inspect", "--scan", str(scan), "--cad", str(cad), "--no-sor",
                                     "--output-dir", str(work / "report"))
                    self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                    self.assertIn(diagnostic, result.stderr)
                    self.assertNotIn("Traceback", result.stderr)
                    self.assertNotIn("METROLOGY INSPECTION RESULT", result.stdout)
                    self.assertFalse((work / "report").exists())

    def test_ascii_ply_loader_rejects_wrong_or_missing_format(self):
        from caliper.geometry import PointCloud

        with tempfile.TemporaryDirectory() as scratch:
            scan = Path(scratch) / "scan.ply"
            payload = ("element vertex 1\nproperty float x\nproperty float y\n"
                       "property float z\nend_header\n1 2 3\n")
            for header, diagnostic in [
                ("wrong\nformat ascii 1.0\n", "PLY magic"),
                ("ply\nformat binary_little_endian 1.0\n", "ASCII PLY 1.0"),
                ("ply\n", "PLY header is missing its format"),
            ]:
                with self.subTest(header=header):
                    scan.write_text(header + payload, encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, diagnostic):
                        PointCloud.load_ply(str(scan))

            scan.write_text("ply\nformat ascii 1.0\n" + payload, encoding="utf-8")
            self.assertEqual(PointCloud.load_ply(str(scan)).points, [(1., 2., 3.)])

    def test_ply_vertex_count_is_respected(self):
        from caliper.geometry import PointCloud

        with tempfile.TemporaryDirectory() as scratch:
            work = Path(scratch)
            scan = work / "scan.ply"
            cad = work / "mesh.stl"
            TriangleMesh([((0., 0., 0.), (1., 0., 0.), (0., 1., 0.))]).save_stl_binary(str(cad))
            header = ("ply\nformat ascii 1.0\nelement vertex 2\nproperty float x\n"
                      "property float y\nproperty float z\n")
            scan.write_text(header + "end_header\n0 0 0\n", encoding="utf-8")
            result = run_cli("inspect", "--scan", str(scan), "--cad", str(cad), "--no-sor",
                             "--output-dir", str(work / "report"))
            self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
            self.assertIn("PLY declares 2 vertices but contains 1", result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            self.assertFalse((work / "report").exists())

            scan.write_text(header.replace("vertex 2", "vertex 3") +
                            "element face 1\nproperty list uchar int vertex_indices\n"
                            "end_header\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n", encoding="utf-8")
            self.assertEqual(PointCloud.load_ply(str(scan)).points,
                             [(0., 0., 0.), (1., 0., 0.), (0., 1., 0.)])

    def test_inspect_rejects_nonfinite_geometry_before_writing_a_report(self):
        with tempfile.TemporaryDirectory() as scratch:
            work = Path(scratch)
            scan = work / "scan.ply"
            cad = work / "mesh.stl"
            header = ("ply\nformat ascii 1.0\nelement vertex 1\nproperty float x\n"
                      "property float y\nproperty float z\nend_header\n")
            TriangleMesh([((0., 0., 0.), (1., 0., 0.), (0., 1., 0.))]).save_stl_binary(str(cad))
            valid_cad = cad.read_bytes()
            for scan_row, mesh_bytes, message in (
                ("nan 0 0", valid_cad, "PLY vertex 1 has non-finite coordinates"),
                ("0 0 -inf", valid_cad, "PLY vertex 1 has non-finite coordinates"),
                ("0 0 0", valid_cad[:96] + struct.pack("<f", float("inf")) + valid_cad[100:],
                 "STL triangle 1 has non-finite coordinates"),
            ):
                with self.subTest(scan_row=scan_row, message=message):
                    scan.write_text(header + scan_row + "\n", encoding="utf-8")
                    cad.write_bytes(mesh_bytes)
                    output = work / "reports"
                    result = run_cli("inspect", "--scan", str(scan), "--cad", str(cad), "--no-sor",
                                     "--output-dir", str(output))
                    self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                    self.assertIn(message, result.stderr)
                    self.assertNotIn("Traceback", result.stderr)
                    self.assertNotIn("METROLOGY INSPECTION RESULT", result.stdout)
                    self.assertFalse(output.exists())

    def test_inspect_reports_output_directory_error_without_traceback(self):
        with tempfile.TemporaryDirectory() as scratch:
            work = Path(scratch)
            scan = work / "scan.ply"
            scan.write_text(
                "ply\nformat ascii 1.0\nelement vertex 1\nproperty float x\n"
                "property float y\nproperty float z\nend_header\n0 0 0\n",
                encoding="utf-8",
            )
            cad = work / "mesh.stl"
            TriangleMesh([((0., 0., 0.), (1., 0., 0.), (0., 1., 0.))]).save_stl_binary(str(cad))
            output = work / "existing.txt"
            output.write_text("keep me", encoding="utf-8")
            args = ("inspect", "--scan", str(scan), "--cad", str(cad), "--no-sor")
            result = run_cli(*args, "--output-dir", str(output))
            self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
            self.assertIn("Cannot write inspection artifacts:", result.stderr)
            self.assertIn(str(output), result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            self.assertEqual(output.read_text(encoding="utf-8"), "keep me")
            report_dir = work / "reports"
            result = run_cli(*args, "--output-dir", str(report_dir))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertTrue((report_dir / "manifest.json").is_file())

            # A directory at a requested artifact path fails after mkdir succeeds.
            (report_dir / "certificate.md").unlink()
            (report_dir / "certificate.md").mkdir()
            result = run_cli(*args, "--output-dir", str(report_dir))
            self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
            self.assertIn("Cannot write inspection artifacts:", result.stderr)
            self.assertIn("certificate.md", result.stderr)
            self.assertNotIn("Traceback", result.stderr)

    def test_ply_rejects_nonfinite_optional_properties(self):
        from caliper.geometry import PointCloud

        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch) / "scan.ply"
            fields = "x y z nx ny nz deviation_mm red green blue".split()
            header = ("ply\nformat ascii 1.0\nelement vertex 1\n" +
                      "".join(f"property float {name}\n" for name in fields) + "end_header\n")
            values = "1 2 3 0 0 1 0.02 0 10 255".split()
            for index, bad in ((3, "nan"), (6, "inf"), (7, "-inf")):
                with self.subTest(field=fields[index]):
                    row = list(values)
                    row[index] = bad
                    path.write_text(header + " ".join(row) + "\n", encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, rf"non-finite property {fields[index]}"):
                        PointCloud.load_ply(str(path))
            path.write_text(header + " ".join(values) + "\n", encoding="utf-8")
            self.assertEqual(PointCloud.load_ply(str(path)).points, [(1., 2., 3.)])

    def test_inspect_supports_console_only(self):
        with tempfile.TemporaryDirectory() as scratch:
            work = Path(scratch)
            scan = work / "scan.ply"
            scan.write_text(
                "ply\nformat ascii 1.0\nelement vertex 1\nproperty float x\n"
                "property float y\nproperty float z\nend_header\n0 0 0\n",
                encoding="utf-8",
            )
            cad = work / "mesh.stl"
            TriangleMesh([((0., 0., 0.), (1., 0., 0.), (0., 1., 0.))]).save_stl_binary(str(cad))
            output = work / "reports"
            args = ("inspect", "--scan", str(scan), "--cad", str(cad), "--no-sor",
                    "--output-dir", str(output))
            no_exports = ("--no-html", "--no-svg", "--no-report", "--no-csv")
            console = run_cli(*args, *no_exports)
            self.assertEqual(console.returncode, 0, console.stdout + console.stderr)
            self.assertIn("METROLOGY INSPECTION RESULT", console.stdout)
            self.assertFalse(output.exists(), "console-only runs must not create an output directory")

            csv = run_cli(*args, *no_exports, "--csv")
            self.assertEqual(csv.returncode, 0, csv.stdout + csv.stderr)
            self.assertEqual(sorted(p.name for p in output.iterdir()), ["deviations.csv"])
