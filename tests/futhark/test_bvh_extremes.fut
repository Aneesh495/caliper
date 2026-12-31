import "../../src/futhark/bvh"
import "../../src/futhark/math"

def same_box (a: aabb) (b: aabb): bool =
  a.min_pt.0 == b.min_pt.0 && a.min_pt.1 == b.min_pt.1 && a.min_pt.2 == b.min_pt.2 &&
  a.max_pt.0 == b.max_pt.0 && a.max_pt.1 == b.max_pt.1 && a.max_pt.2 == b.max_pt.2

def check_empty_identity: bool =
  let positive = aabb_make (1e200, 2e200, 3e200) (4e200, 5e200, 6e200)
  let negative = aabb_make (-6e200, -5e200, -4e200) (-3e200, -2e200, -1e200)
  in same_box (aabb_union aabb_empty positive) positive &&
     same_box (aabb_union negative aabb_empty) negative

def check_norm_range: bool =
  let origin = aabb_from_point (0.0, 0.0, 0.0)
  let large = point_aabb_dist (3e200, 4e200, 0.0) origin
  let tiny = point_aabb_dist (3e-200, 4e-200, 0.0) origin
  in f64.abs (large / 5e200 - 1.0) < 1e-14 &&
     f64.abs (tiny / 5e-200 - 1.0) < 1e-14

def check_midpoint_range: bool =
  let b = aabb_make (1e308, -1.6e308, -1e308) (1.6e308, -1e308, 1e308)
  let c = aabb_center b
  in f64.abs (c.0 / 1.3e308 - 1.0) < 1e-14 &&
     f64.abs (c.1 / (-1.3e308) - 1.0) < 1e-14 && c.2 == 0.0 &&
     point_inside_aabb c b

def check_lower_bound: bool =
  let box = aabb_make (-1.0, -2.0, -3.0) (1.0, 2.0, 3.0)
  let pts = [(0.0,0.0,0.0), (2.0,4.0,6.0), (-2.0,-4.0,-6.0), (1e200,1e200,0.0)]
  in all (\p -> point_aabb_lower_bound p box <= point_aabb_dist p box) pts

entry main: bool = check_empty_identity && check_norm_range && check_midpoint_range && check_lower_bound
