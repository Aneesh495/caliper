import unittest

from caliper.geometry import TriangleMesh


class DistanceBoundsTests(unittest.TestCase):
    def test_far_query_not_clamped_to_arbitrary_initial_distance(self):
        triangle = ((0., 0., 0.), (1., 0., 0.), (0., 1., 0.))
        mesh = TriangleMesh([triangle])
        self.assertEqual(mesh.evaluate_signed_distances([(0., 0., 2e30),
                                                         (0., 0., -2e30)]),
                         [2e30, -2e30])

    def test_empty_surface_has_no_closest_triangle(self):
        mesh = TriangleMesh([])
        self.assertEqual(mesh.evaluate_signed_distances([]), [])
        with self.assertRaises(ValueError):
            mesh.evaluate_signed_distances([(0., 0., 0.)])
