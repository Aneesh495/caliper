import math
from pathlib import Path
import tempfile
import unittest
from caliper.geometry import PointCloud

class PlyPrecision(unittest.TestCase):
    def test_float64_fields_round_trip_without_decimal_quantization(self):
        points=[(1.000000000000001, -3.141592653589793, 1.23e-12),
                (1.2345678912345678e15, -0.0, 1.2345678912345678e-18)]
        normals=[(1.0, 2.3e-12, 0.0), (0.0, 1.0, -1.7e-12)]
        deviations=[1.456789123e-12, -0.123456789123456]
        cloud=PointCloud(points,normals,deviations)
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/"roundtrip.ply"
            cloud.save_ply(p)
            got=PointCloud.load_ply(p)
        self.assertEqual(got.points,points)
        self.assertEqual(got.normals,normals)
        self.assertEqual(got.deviations,deviations)
        self.assertEqual(math.copysign(1,got.points[1][1]),-1)
