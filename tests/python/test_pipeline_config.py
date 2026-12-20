"""The Python entry points enforce the same tolerance range as the CLI."""
import unittest
from types import SimpleNamespace

from caliper.pipeline import InspectionConfig, InspectionPipeline


class TestInspectionTolerance(unittest.TestCase):
    def test_direct_and_simple_pipeline_limits_are_positive_and_finite(self):
        for value in (float("inf"), float("-inf"), float("nan"), 0.0, -0.05):
            with self.subTest(value=value):
                with self.assertRaisesRegex(ValueError, "tolerance_mm"):
                    InspectionConfig(tolerance_mm=value)
                with self.assertRaisesRegex(ValueError, "tolerance_mm"):
                    InspectionPipeline(tolerance_mm=value)

    def test_derived_band_limits_are_validated_after_normalization(self):
        for value in (float("inf"), float("nan"), 0.0):
            with self.subTest(value=value):
                with self.assertRaisesRegex(ValueError, "tolerance_mm"):
                    InspectionConfig(tolerance_band=SimpleNamespace(upper_tol=value))
        normalized = InspectionConfig(tolerance_band=SimpleNamespace(upper_tol=-0.03))
        self.assertEqual(InspectionPipeline(config=normalized).tolerance_mm, 0.03)
        self.assertEqual(InspectionPipeline(tolerance_mm=0.01).tolerance_mm, 0.01)
