"""Dashboard rendering controls must be valid before any sampling."""
import unittest

from caliper.geometry import PointCloud, TriangleMesh
from caliper.pipeline import InspectionPipeline
from caliper.viewer import generate_html_viewer


class ViewerLimitsTests(unittest.TestCase):
    def setUp(self):
        mesh = TriangleMesh(triangles=[((0, 0, 0), (4, 0, 0), (0, 4, 0))])
        cloud = PointCloud(points=[(1, 1, .01), (2, 1, .02), (1, 2, .03)])
        self.result = InspectionPipeline(run_sor=False).run(mesh, cloud)

    def test_invalid_point_limit_rejected(self):
        for limit in (0, -1, 1.5, True):
            with self.subTest(limit=limit):
                with self.assertRaisesRegex(ValueError, "max_display_points"):
                    generate_html_viewer(self.result, max_display_points=limit)

    def test_invalid_tolerance_rejected(self):
        for value in (0, -1, float("nan"), float("inf")):
            with self.subTest(value=value):
                with self.assertRaisesRegex(ValueError, "tolerance_band"):
                    generate_html_viewer(self.result, tolerance_band=value)

    def test_valid_controls_keep_dashboard(self):
        html = generate_html_viewer(self.result, max_display_points=1, tolerance_band=.25)
        self.assertIn("<!DOCTYPE html>", html)
        self.assertIn("0.25", html)
