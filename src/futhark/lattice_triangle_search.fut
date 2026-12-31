-- Abstract bounded integer-lattice triangle queries.
import "math"
import "mesh"
import "bvh"
import "aabb_tree"
import "distance"

type lattice_triangle_hit = {point: vec3, hit: box_hit}

def lattice_coord (p: vec3): bool =
  f64.abs p.0 <= 1024.0 && f64.abs p.1 <= 1024.0 && f64.abs p.2 <= 1024.0 &&
  p.0 == f64.floor p.0 && p.1 == f64.floor p.1 && p.2 == f64.floor p.2

def lattice_triangle_valid ((a,b,c): triangle): bool =
  lattice_coord a && lattice_coord b && lattice_coord c

-- Integer intermediates of the Voronoi classification fit exactly in
-- binary64 at this coordinate bound. Clamp the rounded projection to
-- the closed leaf box to make the traversal's containment contract true.
def lattice_triangle_candidate (p: vec3) (tri: triangle): (vec3, f64) =
  let (projected, _) = point_triangle_closest p tri
  let q = clamp_to_aabb projected (aabb_from_triangle tri)
  in (q, v3_dist p q)

def no_lattice_triangle: lattice_triangle_hit =
  {point = (0.0,0.0,0.0), hit = no_box_hit}

def nearest_lattice_triangles [n] [m] (points: [n]vec3) (tris: [m]triangle): [n]lattice_triangle_hit =
  if m == 0 || !(all lattice_triangle_valid tris) then replicate n no_lattice_triangle
  else
    let tree = build_aabb_tree (map aabb_from_triangle tris)
    in map (\p ->
         if lattice_coord p then
           let (q, hit) = search_aabb_tree p tree (\i -> lattice_triangle_candidate p tris[i])
           in {point = q, hit = hit}
         else no_lattice_triangle) points

entry fut_nearest_lattice_triangles [n] [m] (points: [n][3]f64)
    (a: [m][3]f64) (b: [m][3]f64) (c: [m][3]f64):
    ([n]i64, [n]f64, [n][3]f64, [n]i64, [n]i64) =
  let tris = tabulate m (\i -> (v3_from_array a[i], v3_from_array b[i], v3_from_array c[i]))
  let results = nearest_lattice_triangles (map v3_from_array points) tris
  in (map (\r -> r.hit.index) results, map (\r -> r.hit.distance) results,
      map (\r -> v3_to_array r.point) results, map (\r -> r.hit.leaf_evaluations) results,
      map (\r -> r.hit.node_visits) results)
