-- Generic nearest-box queries over a compact heap of axis-aligned bounds.
import "math"
import "bvh"

type box_hit =
  { index: i64
  , distance: f64
  , leaf_evaluations: i64
  , node_visits: i64
  }

def no_box_hit: box_hit =
  {index = -1, distance = 0.0, leaf_evaluations = 0, node_visits = 0}

-- Keep all coordinate differences and the scaled norm in a finite range.
def box_query_coord (p: vec3): bool =
  f64.abs p.0 <= 1e150 && f64.abs p.1 <= 1e150 && f64.abs p.2 <= 1e150

def box_query_valid (b: aabb): bool =
  box_query_coord b.min_pt && box_query_coord b.max_pt &&
  b.min_pt.0 <= b.max_pt.0 && b.min_pt.1 <= b.max_pt.1 &&
  b.min_pt.2 <= b.max_pt.2

-- Heap indices 1..m-1 are internal nodes; m..2m-1 are original leaves.
-- No power-of-two padding or reordered input identity is required.
def build_aabb_tree [m] (boxes: [m]aabb) =
  let initial = tabulate (2*m) (\i -> if i >= m then boxes[i-m] else aabb_empty)
  in loop nodes = initial for offset < i64.max 0 (m-1) do
       let i = m - offset - 1
       let box = aabb_union nodes[2*i] nodes[2*i+1]
       in nodes with [i] = box

def nearer_child [k] (p: vec3) (tree: [k]aabb) (parent: i64): i64 =
  let left = parent*2
  let right = left+1
  in if point_aabb_lower_bound p tree[left] <= point_aabb_lower_bound p tree[right]
     then left else right

-- After a subtree is exhausted, visit its sibling only if it was first
-- in the deterministic near-first order. Otherwise ascend and repeat.
-- The ordering depends only on p and the immutable bounds, not on best.
def next_box_subtree [k] (p: vec3) (tree: [k]aabb) (node: i64): i64 =
  let (_, next) =
    loop (cur, next) = (node, 0i64) while cur > 1 && next == 0 do
      let parent = cur / 2
      let first = nearer_child p tree parent
      let other = if first == 2*parent then first+1 else first-1
      in if cur == first then (0, other) else (parent, 0)
  in next

-- Evaluator returns a point in the corresponding leaf box and its distance
-- from p. With the lower-bound contract this traversal serves multiple
-- abstract primitives without duplicating the stackless walk.
def search_aabb_tree [k] (p: vec3) (tree: [k]aabb)
    (evaluate: i64 -> (vec3, f64)): (vec3, box_hit) =
  let m = k / 2
  in if m == 0 || !(box_query_coord p) then (p, no_box_hit)
     else
       let (seed_q, seed_d) = evaluate 0
       let (_, idx, q, dist, evaluations, visits) =
         loop (node, idx, q, dist, evaluations, visits) =
           (1i64, 0i64, seed_q, seed_d, 1i64, 0i64)
         while node != 0 do
           let visits = visits+1
           let box = tree[node]
           let bound = point_aabb_lower_bound p box
           in if bound > dist then
                (next_box_subtree p tree node, idx, q, dist, evaluations, visits)
              else if node < m then
                (nearer_child p tree node, idx, q, dist, evaluations, visits)
              else
                let leaf = node-m
                let next = next_box_subtree p tree node
                in if leaf == 0 then (next, idx, q, dist, evaluations, visits)
                   else
                     let (candidate_q, d) = evaluate leaf
                     let better = d < dist || (d == dist && leaf < idx)
                     in (next, if better then leaf else idx,
                         if better then candidate_q else q,
                         if better then d else dist, evaluations+1, visits)
       in (q, {index = idx, distance = dist, leaf_evaluations = evaluations, node_visits = visits})

def clamp_to_aabb (p: vec3) (b: aabb): vec3 =
  ( f64.max b.min_pt.0 (f64.min b.max_pt.0 p.0)
  , f64.max b.min_pt.1 (f64.min b.max_pt.1 p.1)
  , f64.max b.min_pt.2 (f64.min b.max_pt.2 p.2)
  )

def nearest_box_in_tree [k] (p: vec3) (tree: [k]aabb): box_hit =
  let m = k / 2
  let (_, hit) = search_aabb_tree p tree (\i ->
    let box = tree[m+i]
    in (clamp_to_aabb p box, point_aabb_dist p box))
  in hit

-- Construct once and reuse across all independent point queries.
def nearest_aabbs [n] [m] (points: [n]vec3) (boxes: [m]aabb): [n]box_hit =
  if all box_query_valid boxes then
    let tree = build_aabb_tree boxes
    in map (\p -> nearest_box_in_tree p tree) points
  else replicate n no_box_hit

entry fut_nearest_boxes [n] [m] (points: [n][3]f64)
  (mins: [m][3]f64) (maxs: [m][3]f64): ([n]i64, [n]f64, [n]i64, [n]i64) =
  let boxes = map2 (\lo hi -> aabb_make (v3_from_array lo) (v3_from_array hi)) mins maxs
  let hits = nearest_aabbs (map v3_from_array points) boxes
  in (map (\h -> h.index) hits, map (\h -> h.distance) hits,
      map (\h -> h.leaf_evaluations) hits, map (\h -> h.node_visits) hits)
