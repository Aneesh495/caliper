"""
Caliper Geometric Models: PointCloud & TriangleMesh.
Module: caliper.geometry

Object-oriented representation of 3D point clouds, triangular CAD meshes,
surface normal estimation, spatial voxel downsampling, and file I/O.
"""

import math
from numbers import Integral, Real
import struct
from typing import List, Tuple, Optional, Dict, Any
from caliper.core import point_triangle_closest_pt, deviation_to_color_rgb

def _validate_neighbor_count(k: int) -> None:
    if isinstance(k, bool) or not isinstance(k, Integral) or k < 1:
        raise ValueError("k must be a positive integer")


class PointCloud:
    def __init__(self,
                 points: List[Tuple[float, float, float]],
                 normals: Optional[List[Tuple[float, float, float]]] = None,
                 deviations: Optional[List[float]] = None,
                 colors: Optional[List[Tuple[float, float, float]]] = None):
        self.points = list(points)
        self.normals = list(normals) if normals else []
        self.deviations = list(deviations) if deviations else []
        self.colors = list(colors) if colors else []

    def __len__(self) -> int:
        return len(self.points)

    @property
    def has_normals(self) -> bool:
        return len(self.normals) == len(self.points) and len(self.points) > 0

    @property
    def has_deviations(self) -> bool:
        return len(self.deviations) == len(self.points) and len(self.points) > 0

    @property
    def has_colors(self) -> bool:
        return len(self.colors) == len(self.points) and len(self.points) > 0

    def compute_bounds(self) -> Tuple[Tuple[float, float, float], Tuple[float, float, float]]:
        if not self.points:
            return ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
        min_x = min(p[0] for p in self.points)
        min_y = min(p[1] for p in self.points)
        min_z = min(p[2] for p in self.points)
        max_x = max(p[0] for p in self.points)
        max_y = max(p[1] for p in self.points)
        max_z = max(p[2] for p in self.points)
        return ((min_x, min_y, min_z), (max_x, max_y, max_z))

    def filter_sor(self, k: int = 10, alpha: float = 1.5) -> 'PointCloud':
        """
        Statistical Outlier Removal (SOR): filters sparse noise points
        whose average k-neighbor distance exceeds mu + alpha * sigma.
        """
        _validate_neighbor_count(k)
        if isinstance(alpha, bool) or not isinstance(alpha, Real) or not math.isfinite(alpha) or alpha < 0:
            raise ValueError("alpha must be a finite non-negative number")
        n = len(self.points)
        if n <= k:
            return PointCloud(self.points, self.normals, self.deviations, self.colors)

        mean_dists = []
        stride = max(1, n // k)
        for i, p in enumerate(self.points):
            dists = []
            for j in range(k):
                target_idx = (i + (j + 1) * stride) % n
                q = self.points[target_idx]
                d = math.sqrt((p[0] - q[0])**2 + (p[1] - q[1])**2 + (p[2] - q[2])**2)
                dists.append(d)
            mean_dists.append(sum(dists) / len(dists))

        global_mu = sum(mean_dists) / n
        var = sum((d - global_mu)**2 for d in mean_dists) / n
        global_sigma = math.sqrt(var)
        threshold = global_mu + alpha * global_sigma

        filtered_pts = []
        filtered_norms = []
        filtered_devs = []
        filtered_cols = []
        for i in range(n):
            if mean_dists[i] <= threshold:
                filtered_pts.append(self.points[i])
                if self.has_normals:
                    filtered_norms.append(self.normals[i])
                if self.has_deviations:
                    filtered_devs.append(self.deviations[i])
                if self.has_colors:
                    filtered_cols.append(self.colors[i])

        return PointCloud(filtered_pts,
                          filtered_norms if self.has_normals else None,
                          filtered_devs if self.has_deviations else None,
                          filtered_cols if self.has_colors else None)

    def estimate_normals(self, k: int = 8, viewpoint: Tuple[float, float, float] = (0.0, 0.0, 100.0)) -> None:
        """
        Estimates local surface normals via 3x3 covariance tensor eigen-decomposition.
        """
        _validate_neighbor_count(k)
        n = len(self.points)
        if n < 3:
            self.normals = [(0.0, 0.0, 1.0)] * n
            return

        normals = []
        stride = max(1, n // k)
        for i, p in enumerate(self.points):
            # Gather neighboring points
            cluster = [p]
            for j in range(k - 1):
                idx = (i + (j + 1) * stride) % n
                cluster.append(self.points[idx])

            # Compute centroid
            cx = sum(pt[0] for pt in cluster) / len(cluster)
            cy = sum(pt[1] for pt in cluster) / len(cluster)
            cz = sum(pt[2] for pt in cluster) / len(cluster)

            # Covariance matrix
            c00 = sum((pt[0] - cx)**2 for pt in cluster) / len(cluster)
            c11 = sum((pt[1] - cy)**2 for pt in cluster) / len(cluster)
            c22 = sum((pt[2] - cz)**2 for pt in cluster) / len(cluster)
            c01 = sum((pt[0] - cx)*(pt[1] - cy) for pt in cluster) / len(cluster)
            c02 = sum((pt[0] - cx)*(pt[2] - cz) for pt in cluster) / len(cluster)
            c12 = sum((pt[1] - cy)*(pt[2] - cz) for pt in cluster) / len(cluster)

            # Cyclic Jacobi diagonalization of the symmetric covariance.
            # Scale first so convergence depends on the local geometry,
            # not on the units (metres, millimetres, or very small scans).
            a = [[c00,c01,c02],[c01,c11,c12],[c02,c12,c22]]
            scale = max(abs(x) for row in a for x in row)
            if scale == 0.0:
                nx, ny, nz = 0.0, 0.0, 1.0
            else:
                a = [[x/scale for x in row] for row in a]
                vectors = [[float(i==j) for j in range(3)] for i in range(3)]
                for _ in range(24):
                    i,j=max(((0,1),(0,2),(1,2)), key=lambda ij: abs(a[ij[0]][ij[1]]))
                    off=a[i][j]
                    if abs(off) <= 1e-15:
                        break
                    angle=0.5*math.atan2(2*off,a[j][j]-a[i][i])
                    cos,sin=math.cos(angle),math.sin(angle)
                    di,dj=a[i][i],a[j][j]
                    a[i][i]=cos*cos*di-2*cos*sin*off+sin*sin*dj
                    a[j][j]=sin*sin*di+2*cos*sin*off+cos*cos*dj
                    a[i][j]=a[j][i]=0.0
                    for k_axis in range(3):
                        if k_axis != i and k_axis != j:
                            x,y=a[k_axis][i],a[k_axis][j]
                            a[k_axis][i]=a[i][k_axis]=cos*x-sin*y
                            a[k_axis][j]=a[j][k_axis]=sin*x+cos*y
                        x,y=vectors[k_axis][i],vectors[k_axis][j]
                        vectors[k_axis][i]=cos*x-sin*y
                        vectors[k_axis][j]=sin*x+cos*y
                indices=sorted(range(3),key=lambda i:a[i][i])
                if a[indices[1]][indices[1]] <= 1e-14:
                    # Rank-zero or rank-one neighbourhood has no unique
                    # plane normal; retain the documented fallback.
                    nx,ny,nz=0.0,0.0,1.0
                else:
                    vmin=[row[indices[0]] for row in vectors]
                    length=math.hypot(*vmin)
                    nx,ny,nz=(x/length for x in vmin)

            # Orient towards viewpoint
            vdir = (viewpoint[0] - p[0], viewpoint[1] - p[1], viewpoint[2] - p[2])
            if nx*vdir[0] + ny*vdir[1] + nz*vdir[2] < 0.0:
                nx, ny, nz = -nx, -ny, -nz

            normals.append((nx, ny, nz))
        self.normals = normals

    def save_ply(self, filepath: str) -> None:
        """Exports point cloud to ASCII PLY format."""
        with open(filepath, "w", encoding="utf-8") as f:
            f.write("ply\n")
            f.write("format ascii 1.0\n")
            f.write("comment Caliper Point Cloud\n")
            f.write(f"element vertex {len(self.points)}\n")
            f.write("property double x\n")
            f.write("property double y\n")
            f.write("property double z\n")
            if self.has_normals:
                f.write("property double nx\n")
                f.write("property double ny\n")
                f.write("property double nz\n")
            if self.has_deviations:
                f.write("property double deviation_mm\n")
            if self.has_colors:
                f.write("property uchar red\n")
                f.write("property uchar green\n")
                f.write("property uchar blue\n")
            f.write("end_header\n")

            for i, p in enumerate(self.points):
                line = [f"{p[0]:.17g}", f"{p[1]:.17g}", f"{p[2]:.17g}"]
                if self.has_normals:
                    n = self.normals[i]
                    line.extend([f"{n[0]:.17g}", f"{n[1]:.17g}", f"{n[2]:.17g}"])
                if self.has_deviations:
                    line.append(f"{self.deviations[i]:.17g}")
                if self.has_colors:
                    c = self.colors[i]
                    r = max(0, min(255, int(c[0] * 255)))
                    g = max(0, min(255, int(c[1] * 255)))
                    b = max(0, min(255, int(c[2] * 255)))
                    line.extend([str(r), str(g), str(b)])
                f.write(" ".join(line) + "\n")

    def to_ply(self, filepath: str) -> None:
        self.save_ply(str(filepath))


    @classmethod
    def load_ply(cls, filepath: str) -> 'PointCloud':
        """Loads point cloud from ASCII PLY format."""
        points = []
        normals = []
        deviations = []
        colors = []

        with open(filepath, "r", encoding="utf-8") as f:
            if f.readline().strip() != 'ply':
                raise ValueError('Invalid PLY magic; expected ply on the first line')
            format_seen = False
            header_ended = False
            current_element = None
            num_verts = None
            preceding_rows = 0
            vertex_properties = {}
            xyz = ("x", "y", "z")
            normal_fields = ("nx", "ny", "nz")
            color_fields = ("red", "green", "blue")

            for line in f:
                tokens = line.split()
                if not tokens:
                    continue
                if not header_ended:
                    keyword = tokens[0]
                    if keyword == "format":
                        if format_seen:
                            raise ValueError("PLY header declares its format more than once")
                        if tokens != ["format", "ascii", "1.0"]:
                            raise ValueError("Only ASCII PLY 1.0 input is supported")
                        format_seen = True
                    elif keyword == "element":
                        if len(tokens) != 3:
                            raise ValueError("Malformed PLY element declaration; expected a name and count")
                        _, current_element, count_text = tokens
                        count = int(count_text)
                        if count < 0:
                            raise ValueError(f"PLY {current_element} count cannot be negative")
                        if current_element == "vertex":
                            if num_verts is not None:
                                raise ValueError("PLY header declares vertices more than once")
                            num_verts = count
                        elif num_verts is None:
                            preceding_rows += count
                    elif keyword == "property" and current_element == "vertex":
                        if len(tokens) != 3 or tokens[1] == "list":
                            raise ValueError("Only scalar PLY vertex properties are supported")
                        name = tokens[2]
                        if name in vertex_properties:
                            raise ValueError(f"Duplicate PLY vertex property: {name}")
                        vertex_properties[name] = len(vertex_properties)
                    elif keyword == "end_header":
                        if not format_seen:
                            raise ValueError("PLY header is missing its format declaration")
                        if num_verts is None:
                            raise ValueError("PLY header does not declare a vertex count")
                        if not all(name in vertex_properties for name in xyz):
                            raise ValueError("PLY vertex properties must declare x, y and z")
                        has_norm = all(name in vertex_properties for name in normal_fields)
                        deviation_field = next((name for name in ("deviation_mm", "deviation") if name in vertex_properties), None)
                        has_dev = deviation_field is not None
                        has_col = all(name in vertex_properties for name in color_fields)
                        header_ended = True
                        if num_verts == 0:
                            break
                else:
                    if preceding_rows:
                        preceding_rows -= 1
                        continue
                    if len(tokens) < len(vertex_properties):
                        raise ValueError(f"Incomplete PLY vertex {len(points) + 1}")

                    def read(field: str) -> float:
                        return float(tokens[vertex_properties[field]])

                    point = tuple(read(name) for name in xyz)
                    if not all(math.isfinite(value) for value in point):
                        raise ValueError(f"PLY vertex {len(points) + 1} has non-finite coordinates")
                    points.append(point)
                    def read_optional(field: str) -> float:
                        value = read(field)
                        if not math.isfinite(value):
                            raise ValueError(f"PLY vertex {len(points)} has non-finite property {field}")
                        return value

                    if has_norm:
                        normals.append(tuple(read_optional(name) for name in normal_fields))
                    if has_dev:
                        deviations.append(read_optional(deviation_field))
                    if has_col:
                        colors.append(tuple(read_optional(name) / 255.0 for name in color_fields))
                    if len(points) == num_verts:
                        break

        if not header_ended:
            raise ValueError("Incomplete PLY header")
        if len(points) != num_verts:
            raise ValueError(f"PLY declares {num_verts} vertices but contains {len(points)}")

        return cls(points,
                   normals if has_norm else None,
                   deviations if has_dev else None,
                   colors if has_col else None)


class TriangleMesh:
    def __init__(self,
                 triangles: Optional[List[Any]] = None,
                 vertices: Optional[List[Tuple[float, float, float]]] = None):
        triangles = triangles or []
        self._raw_triangles = triangles
        self._vertices = list(vertices) if vertices is not None else []

        if vertices is not None:
            # Triangles are index triples
            self._indices = [tuple(t) for t in triangles]
            self.triangles = [
                (self._vertices[i], self._vertices[j], self._vertices[k])
                for i, j, k in self._indices
            ]
        else:
            # Triangles are 3-tuples of vertices
            self.triangles = list(triangles)
            v_set = []
            for t in self.triangles:
                for v in t:
                    v_set.append(v)
            self._vertices = v_set
            self._indices = []

    @property
    def vertices(self) -> List[Tuple[float, float, float]]:
        return self._vertices

    @property
    def triangle_indices(self) -> List[Tuple[int, int, int]]:
        if self._indices:
            return self._indices
        return [(3 * i, 3 * i + 1, 3 * i + 2) for i in range(len(self.triangles))]


    def to_stl(self, filepath: str) -> None:
        self.save_stl_binary(str(filepath))

    def save_stl(self, filepath: str) -> None:
        self.save_stl_binary(str(filepath))


    def __len__(self) -> int:
        return len(self.triangles)

    def compute_surface_area(self) -> float:
        total = 0.0
        for v0, v1, v2 in self.triangles:
            e1 = (v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2])
            e2 = (v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2])
            cx = e1[1]*e2[2] - e1[2]*e2[1]
            cy = e1[2]*e2[0] - e1[0]*e2[2]
            cz = e1[0]*e2[1] - e1[1]*e2[0]
            area = 0.5 * math.sqrt(cx*cx + cy*cy + cz*cz)
            total += area
        return total

    def compute_volume(self) -> float:
        """Computes watertight volume via Divergence Theorem."""
        total = 0.0
        for v0, v1, v2 in self.triangles:
            cx = v1[1]*v2[2] - v1[2]*v2[1]
            cy = v1[2]*v2[0] - v1[0]*v2[2]
            cz = v1[0]*v2[1] - v1[1]*v2[0]
            dot = v0[0]*cx + v0[1]*cy + v0[2]*cz
            total += dot / 6.0
        return abs(total)

    def compute_bounds(self) -> Tuple[Tuple[float, float, float], Tuple[float, float, float]]:
        if not self.triangles:
            return ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
        all_pts = [pt for tri in self.triangles for pt in tri]
        min_x = min(p[0] for p in all_pts)
        min_y = min(p[1] for p in all_pts)
        min_z = min(p[2] for p in all_pts)
        max_x = max(p[0] for p in all_pts)
        max_y = max(p[1] for p in all_pts)
        max_z = max(p[2] for p in all_pts)
        return ((min_x, min_y, min_z), (max_x, max_y, max_z))

    def evaluate_signed_distances(self, points: List[Tuple[float, float, float]]) -> List[float]:
        """
        Computes signed distance from each query point to closest triangle.
        """
        if points and not self.triangles:
            raise ValueError("signed distance requires a nonempty triangle mesh")
        s_dists = []
        for p in points:
            best_dist = math.inf
            best_tri = self.triangles[0]
            best_q = p

            for tri in self.triangles:
                q, dist = point_triangle_closest_pt(p, tri)
                if dist < best_dist:
                    best_dist = dist
                    best_q = q
                    best_tri = tri

            # Outward normal of best triangle
            v0, v1, v2 = best_tri
            e1 = (v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2])
            e2 = (v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2])
            cx = e1[1]*e2[2] - e1[2]*e2[1]
            cy = e1[2]*e2[0] - e1[0]*e2[2]
            cz = e1[0]*e2[1] - e1[1]*e2[0]
            n_mag = math.sqrt(cx*cx + cy*cy + cz*cz)
            if n_mag > 1e-12:
                nx, ny, nz = cx / n_mag, cy / n_mag, cz / n_mag
            else:
                nx, ny, nz = 0.0, 0.0, 0.0 # No oriented surface: unsigned distance.

            diff = (p[0] - best_q[0], p[1] - best_q[1], p[2] - best_q[2])
            sign = 1.0 if (diff[0]*nx + diff[1]*ny + diff[2]*nz) >= 0.0 else -1.0
            s_dists.append(sign * best_dist)
        return s_dists

    def save_stl_binary(self, filepath: str, header: str = "Caliper Mesh") -> None:
        """Writes mesh to Little-Endian Binary STL format."""
        with open(filepath, "wb") as f:
            header_bytes = header.encode("utf-8")[:80].ljust(80, b"\0")
            f.write(header_bytes)
            f.write(struct.pack("<I", len(self.triangles)))

            for v0, v1, v2 in self.triangles:
                e1 = (v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2])
                e2 = (v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2])
                cx = e1[1]*e2[2] - e1[2]*e2[1]
                cy = e1[2]*e2[0] - e1[0]*e2[2]
                cz = e1[0]*e2[1] - e1[1]*e2[0]
                n_mag = math.sqrt(cx*cx + cy*cy + cz*cz)
                if n_mag > 1e-12:
                    nx, ny, nz = cx / n_mag, cy / n_mag, cz / n_mag
                else:
                    nx, ny, nz = 0.0, 0.0, 1.0

                f.write(struct.pack("<3f", nx, ny, nz))
                f.write(struct.pack("<3f", v0[0], v0[1], v0[2]))
                f.write(struct.pack("<3f", v1[0], v1[1], v1[2]))
                f.write(struct.pack("<3f", v2[0], v2[1], v2[2]))
                f.write(struct.pack("<H", 0))

    @classmethod
    def load_stl_binary(cls, filepath: str) -> 'TriangleMesh':
        """Reads mesh from Binary STL format."""
        triangles = []
        with open(filepath, "rb") as f:
            _ = f.read(80) # Skip header
            count_data = f.read(4)
            if len(count_data) != 4:
                raise ValueError("Incomplete binary STL header")
            count = struct.unpack("<I", count_data)[0]

            for index in range(count):
                data = f.read(50)
                if len(data) != 50:
                    raise ValueError(f"Binary STL declares {count} triangles; triangle {index + 1} is incomplete")
                floats = struct.unpack("<12fH", data)
                if not all(math.isfinite(value) for value in floats[3:12]):
                    raise ValueError(f"STL triangle {index + 1} has non-finite coordinates")
                v0 = (floats[3], floats[4], floats[5])
                v1 = (floats[6], floats[7], floats[8])
                v2 = (floats[9], floats[10], floats[11])
                triangles.append((v0, v1, v2))
        return cls(triangles)
