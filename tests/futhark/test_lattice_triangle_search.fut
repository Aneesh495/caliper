import "../../src/futhark/lattice_triangle_search"
import "../../src/futhark/math"
import "../../src/futhark/mesh"

def literal_triangle [m] (p: vec3) (tris: [m]triangle): (i64, vec3, f64) =
  let (q0, d0) = lattice_triangle_candidate p tris[0]
  in loop (idx, q, d) = (0i64, q0, d0) for i in 1..<m do
       let (cq, cd) = lattice_triangle_candidate p tris[i]
       in if cd < d then (i, cq, cd) else (idx, q, d)

def matches_literal [n] [m] (points: [n]vec3) (tris: [m]triangle): bool =
  let hits = nearest_lattice_triangles points tris
  in all (\i ->
    let (idx, q, d) = literal_triangle points[i] tris
    let actual = hits[i]
    in actual.hit.index == idx && actual.hit.distance == d &&
       v3_dist actual.point q == 0.0 && actual.hit.leaf_evaluations <= m) (iota n)

def spaced_triangles [m] (ids: [m]i64): [m]triangle =
  map (\i ->
    let x = f64.i64 i * 4.0 - 512.0
    in ((x,0.0,0.0),(x+1.0,0.0,0.0),(x,1.0,0.0))) ids

def check_spaced: bool =
  let tris = spaced_triangles (iota 256)
  let points = tabulate 256 (\i -> (f64.i64 i*4.0-512.0,0.0,1.0))
  let hits = nearest_lattice_triangles points tris
  in matches_literal points tris &&
     all (\i -> hits[i].hit.index == i && hits[i].hit.distance == 1.0 &&
        hits[i].hit.leaf_evaluations <= 2 && hits[i].hit.node_visits <= 17) (iota 256)

def check_odd_permutation: bool =
  let tris = spaced_triangles (map (\i -> (17*i)%63) (iota 63))
  let points = tabulate 127 (\i -> (f64.i64 i*2.0-512.0, 2.0, -3.0))
  in matches_literal points tris

def check_degenerate_ties_and_bounds: bool =
  let seg: triangle = ((0.0,0.0,0.0),(2.0,0.0,0.0),(2.0,0.0,0.0))
  let far: triangle = ((4.0,0.0,0.0),(4.0,0.0,0.0),(4.0,0.0,0.0))
  let area: triangle = ((0.0,0.0,0.0),(4.0,0.0,0.0),(0.0,4.0,0.0))
  let seg_hit = (nearest_lattice_triangles [(1.0,1.0,0.0)] [seg,seg,far])[0]
  let area_hit = (nearest_lattice_triangles [(1.0,1.0,3.0)] [area])[0]
  let invalid_q = (nearest_lattice_triangles [(0.5,0.0,0.0)] [area])[0]
  let outside = (nearest_lattice_triangles [(1025.0,0.0,0.0)] [area])[0]
  let empty: [0]triangle = []
  let empty_hit = (nearest_lattice_triangles [(0.0,0.0,0.0)] empty)[0]
  let invalid_tri: triangle = ((0.0,0.0,0.0),(0.5,0.0,0.0),(0.0,1.0,0.0))
  let rejected_mesh = (nearest_lattice_triangles [(0.0,0.0,0.0)] [area,invalid_tri])[0]
  let wide: triangle = ((-1024.0,-1024.0,-1024.0),(1024.0,-1024.0,-1024.0),(-1024.0,1024.0,-1024.0))
  let wide_hit = (nearest_lattice_triangles [(-1.0,-1.0,1024.0)] [wide])[0]
  in seg_hit.hit.index == 0 && seg_hit.hit.distance == 1.0 &&
     v3_dist seg_hit.point (1.0,0.0,0.0) == 0.0 &&
     area_hit.hit.distance == 3.0 && v3_dist area_hit.point (1.0,1.0,0.0) < 1e-12 &&
     invalid_q.hit.index == -1 && outside.hit.index == -1 && empty_hit.hit.index == -1 &&
     rejected_mesh.hit.index == -1 &&
     wide_hit.hit.index == 0 && f64.abs (wide_hit.hit.distance-2048.0) < 1e-9 &&
     matches_literal [(1.0,1.0,0.0),(3.0,0.0,0.0),(7.0,4.0,5.0)] [seg,area,seg,far]

entry main: bool = check_spaced && check_odd_permutation && check_degenerate_ties_and_bounds
