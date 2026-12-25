import itertools
import math
import unittest

from caliper.core import point_triangle_closest_pt
from caliper.geometry import TriangleMesh


class DegenerateDistanceTests(unittest.TestCase):
    def test_collinear_and_repeated_vertices_reduce_to_segment(self):
        p=(1.,1.,0.)
        for vertices in ([(0.,0.,0.),(0.,0.,0.),(2.,0.,0.)],
                         [(0.,0.,0.),(1.,0.,0.),(2.,0.,0.)]):
            for tri in itertools.permutations(vertices):
                with self.subTest(tri=tri):
                    q,d=point_triangle_closest_pt(p,tri)
                    self.assertEqual(q,(1.,0.,0.))
                    self.assertEqual(d,1.)
        q,d=point_triangle_closest_pt(p,[(0.,0.,0.)]*3)
        self.assertEqual(q,(0.,0.,0.));self.assertAlmostEqual(d,math.sqrt(2.))

    def test_degenerate_face_has_no_orientation(self):
        mesh=TriangleMesh([((0.,0.,0.),(0.,0.,0.),(2.,0.,0.))])
        self.assertEqual(mesh.evaluate_signed_distances([(1.,0.,1.),(1.,0.,-1.)]),[1.,1.])
