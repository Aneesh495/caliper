"""The public point-cloud helpers require an integral positive neighbor count."""
import unittest

from caliper.geometry import PointCloud


class NeighborCountTests(unittest.TestCase):
    def test_invalid_counts_fail_even_on_empty_clouds(self):
        for points in ([], [(0., 0., 0.), (1., 0., 0.), (0., 1., 0.)]):
            cloud = PointCloud(points)
            for method in (cloud.filter_sor, cloud.estimate_normals):
                for value in (0, -1, True, 1.5):
                    with self.subTest(points=len(points), method=method.__name__, value=value):
                        with self.assertRaisesRegex(ValueError, "k must be a positive integer"):
                            method(k=value)

    def test_invalid_outlier_alpha_rejected_before_small_cloud_shortcut(self):
        for points in ([], [(0., 0., 0.), (1., 0., 0.), (0., 1., 0.)]):
            cloud = PointCloud(points)
            for alpha in (float("nan"), float("inf"), float("-inf"), -1, True):
                with self.subTest(points=len(points), alpha=alpha):
                    with self.assertRaisesRegex(ValueError, "alpha must be a finite non-negative number"):
                        cloud.filter_sor(k=1, alpha=alpha)
            self.assertIsInstance(cloud.filter_sor(k=1, alpha=0), PointCloud)

    def test_default_neighbors_keep_small_clouds_supported(self):
        points = [(0., 0., 0.), (1., 0., 0.)]
        cloud = PointCloud(points)
        self.assertEqual(cloud.filter_sor().points, points)
        cloud.estimate_normals()
        self.assertEqual(cloud.normals, [(0., 0., 1.), (0., 0., 1.)])


if __name__ == "__main__":
    unittest.main()
