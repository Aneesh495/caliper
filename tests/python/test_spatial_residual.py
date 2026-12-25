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

class SpatialPhaseTests(unittest.TestCase):
    def test_same_geometry_different_phase_and_translation_control(self):
        from caliper.report import spatial_phase_sensitivity
        points = [(0,0,0)]*10+[(1,0,0)]
        deviations = [0]*10+[1]
        phases = [(i/24,0,0) for i in range(24)]
        actual = spatial_phase_sensitivity(points, deviations, 24, phase_offsets=phases)
        self.assertEqual(actual["phase_count"], 24)
        self.assertAlmostEqual(actual["min_cell_rmse_mm"], math.sqrt(1/11))
        self.assertAlmostEqual(actual["max_cell_rmse_mm"], math.sqrt(1/2))
        self.assertEqual([s["occupied_cells"] for s in actual["samples"]].count(2), 1)
        shifted = spatial_phase_sensitivity([(x+48,y-48,z+24) for x,y,z in points],
                                            deviations,24,(48,-48,24),phase_offsets=phases)
        self.assertEqual([s["occupied_cells"] for s in actual["samples"]],
                         [s["occupied_cells"] for s in shifted["samples"]])
        self.assertAlmostEqual(shifted["mean_cell_mse_root_mm"], actual["mean_cell_mse_root_mm"])
        constant = spatial_phase_sensitivity(points, [3]*11, 24, phase_offsets=phases)
        self.assertEqual(constant["min_cell_rmse_mm"],3)
        self.assertEqual(constant["max_cell_rmse_mm"],3)

    def test_phase_diagnostic_opt_in_and_limits(self):
        from caliper.report import spatial_phase_sensitivity
        for phases in [[],[(0,0)],[(1,0,0)],[(0,0,0)]*2,[(math.inf,0,0)],
                       [(i/100,0,0) for i in range(65)]]:
            with self.subTest(phases=phases), self.assertRaises(ValueError):
                spatial_phase_sensitivity([(0,0,0)],[1],1,phase_offsets=phases)
        stats=NS(point_count=2, mean_deviation=.5, std_deviation=.5,
                 rmse=.707, max_positive=1, max_negative=0)
        result=NS(statistics=stats, metadata={}, disposition="REWORK", gdt_results=[],
                  defects=[], scanned_points=NS(points=[(0,0,0),(.25,0,0)]),
                  signed_deviations=[0,1])
        old=json.loads(generate_json_manifest(result,spatial_cell_size_mm=1))
        new=json.loads(generate_json_manifest(result,spatial_cell_size_mm=1,
                                             spatial_phase_offsets=[(0,0,0),(.125,0,0)]))
        self.assertEqual(new.pop("spatial_phase_diagnostic")["phase_count"],2)
        self.assertEqual(new,old)
        with self.assertRaises(ValueError):
            generate_json_manifest(result,spatial_phase_offsets=[(0,0,0)])
