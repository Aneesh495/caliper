import "../../src/futhark/aabb_tree"
import "../../src/futhark/bvh"
import "../../src/futhark/math"

def literal_nearest [m] (p: vec3) (boxes: [m]aabb): (i64, f64) =
  if m == 0 then (-1, 0.0)
  else loop (idx, d) = (0i64, point_aabb_dist p boxes[0]) for i in 1..<m do
         let candidate = point_aabb_dist p boxes[i]
         in if candidate < d then (i, candidate) else (idx, d)

def matches_scan [n] [m] (points: [n]vec3) (boxes: [m]aabb): bool =
  let hits = nearest_aabbs points boxes
  in all (\i ->
       let (idx, d) = literal_nearest points[i] boxes
       in hits[i].index == idx && hits[i].distance == d &&
          hits[i].leaf_evaluations <= m &&
          hits[i].node_visits <= 2*m-1) (iota n)

def disjoint_boxes [n] (ids: [n]i64): [n]aabb =
  map (\i ->
    let x = f64.i64 i * 8.0
    in aabb_make (x, -1.0, -1.0) (x+1.0, 1.0, 1.0)) ids

def check_grid: bool =
  let boxes = disjoint_boxes (iota 256)
  let points = tabulate 256 (\i -> (f64.i64 i*8.0+0.5, 0.0, 0.0))
  let hits = nearest_aabbs points boxes
  -- Each point is inside exactly one box. Search the near child first.
  in matches_scan points boxes &&
     all (\i -> hits[i].index == i && hits[i].distance == 0.0 &&
                hits[i].leaf_evaluations <= 2 && hits[i].node_visits <= 17) (iota 256)

def check_permuted_odd: bool =
  let boxes = disjoint_boxes (map (\i -> (17*i) % 63) (iota 63))
  let points = tabulate 127 (\i -> (f64.i64 i*4.0-1.5, 2.0, -3.0))
  in matches_scan points boxes

def check_equal_and_overlap: bool =
  let coincident = replicate 31 (aabb_make (-1.0,-1.0,-1.0) (1.0,1.0,1.0))
  let hit = (nearest_aabbs [(0.0,0.0,0.0)] coincident)[0]
  let tie = [aabb_from_point (-1.0,0.0,0.0), aabb_from_point (1.0,0.0,0.0)]
  let tie_hit = (nearest_aabbs [(0.0,0.0,0.0)] tie)[0]
  in hit.index == 0 && hit.leaf_evaluations == 31 && hit.node_visits == 61 &&
     tie_hit.index == 0 && tie_hit.distance == 1.0 &&
     matches_scan [(0.0,0.0,0.0),(2.0,3.0,4.0)] coincident

def check_invalid_empty_single: bool =
  let empty: [0]aabb = []
  let p: vec3 = (0.0,0.0,0.0)
  let bad = aabb_make (1.0,0.0,0.0) (0.0,0.0,0.0)
  let box = aabb_from_point (1.0,0.0,0.0)
  let near = (nearest_aabbs [p] [box])[0]
  let empty_hit = (nearest_aabbs [p] empty)[0]
  let invalid_hit = (nearest_aabbs [p] [box,bad])[0]
  let outside_hit = (nearest_aabbs [(1e151,0.0,0.0)] [box])[0]
  in near.index == 0 && near.distance == 1.0 && near.leaf_evaluations == 1 &&
     empty_hit.index == -1 && invalid_hit.index == -1 && outside_hit.index == -1

entry main: bool =
  check_grid && check_permuted_odd && check_equal_and_overlap && check_invalid_empty_single
