"""Regression tests for Python CLI numeric option validation."""

import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def run_cli(*args):
    return subprocess.run(
        [sys.executable, "-m", "caliper.cli", *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )


class TestCliValidation(unittest.TestCase):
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
