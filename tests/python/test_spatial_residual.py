import json
import math
from types import SimpleNamespace as NS
import unittest
from caliper.report import spatial_residual_summary, generate_json_manifest

class SpatialResidualTests(unittest.TestCase):
    def test_density_and_negative_cell_boundary(self):
        base = spatial_residual_summary([(-0.1,0,0),(1.1,0,0)], [.01,1], 1)
        dense = spatial_residual_summary([(-0.1,0,0)]*100+[(1.1,0,0)], [.01]*100+[1], 1)
        self.assertEqual(dense["occupied_cells"], 2)
        self.assertAlmostEqual(base["cell_balanced_rmse_mm"], math.sqrt(.50005))
        self.assertAlmostEqual(dense["cell_balanced_rmse_mm"], base["cell_balanced_rmse_mm"])
        self.assertAlmostEqual(dense["point_rmse_mm"], .1)
        self.assertAlmostEqual(dense["effective_cells"], 101**2/10001)
        self.assertAlmostEqual(dense["max_cell_fraction"], 100/101)
        self.assertEqual(dense["worst_cell_rmse_mm"], 1)
        for points, devs, size in [([],[],1), ([(0,0,0)],[],1),
                                   ([(math.inf,0,0)],[1],1), ([(0,0,0)],[math.nan],1),
                                   ([(0,0,0)],[0],0)]:
            with self.assertRaises(ValueError):
                spatial_residual_summary(points, devs, size)
        self.assertEqual(spatial_residual_summary([(0,0,0)], [0], 1)["point_rmse_mm"], 0)

    def test_explicit_json_diagnostic_does_not_change_disposition(self):
        stats=NS(point_count=2, mean_deviation=.5, std_deviation=.5,
                 rmse=.707, max_positive=1, max_negative=0)
        result=NS(statistics=stats, metadata={}, disposition="REWORK", gdt_results=[],
                  defects=[], scanned_points=NS(points=[(0,0,0),(1,0,0)]),
                  signed_deviations=[0,1])
        old=json.loads(generate_json_manifest(result))
        new=json.loads(generate_json_manifest(result, spatial_cell_size_mm=1))
        self.assertEqual(new.pop("spatial_residual_diagnostic")["occupied_cells"], 2)
        self.assertEqual(new,old)
