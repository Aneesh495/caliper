"""
caliper/report.py
ASME Y14.5 / ISO 1101 Quality Control Certificate and SVG Profile Generator.

Generates formal metrology certificates (JSON, Markdown, ASCII), CSV point logs,
and high-resolution vector SVG 2D cross-sectional slices with tolerance bands
and deviation callouts.
"""

from __future__ import annotations

import csv
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Tuple

if TYPE_CHECKING:
    from caliper.pipeline import InspectionResult


def spatial_residual_summary(points, deviations, cell_size_mm: float, origin=(0.0, 0.0, 0.0)) -> Dict[str, Any]:
    """Compare point and occupied-cell weighted residuals on an explicit grid.

    Cells receive equal weight, not estimated surface area. This is a diagnostic,
    never a tolerance disposition or a correction for within-cell sampling bias.
    """
    if not math.isfinite(cell_size_mm) or cell_size_mm <= 0:
        raise ValueError("cell size must be positive and finite")
    if len(origin) != 3 or not all(math.isfinite(x) for x in origin):
        raise ValueError("grid origin must contain three finite coordinates")
    if len(points) != len(deviations) or not points:
        raise ValueError("expected one residual for each nonempty point set")
    if not all(math.isfinite(d) for d in deviations):
        raise ValueError("residuals must be finite")
    scale = max(abs(d) for d in deviations)
    cells = {}
    for point, d in zip(points, deviations):
        if len(point) != 3 or not all(math.isfinite(x) for x in point):
            raise ValueError("points must contain three finite coordinates")
        coordinates = [(x-o)/cell_size_mm for x, o in zip(point, origin)]
        if not all(math.isfinite(x) for x in coordinates):
            raise ValueError("grid coordinate out of range")
        key = tuple(math.floor(x) for x in coordinates)
        cells.setdefault(key, []).append((d/scale)**2 if scale else 0.0)
    counts = [len(v) for v in cells.values()]
    sums = [math.fsum(v) for v in cells.values()]
    total = len(points)
    means = [s/n for s, n in zip(sums, counts)]
    return {"cell_size_mm": cell_size_mm, "origin_mm": list(origin),
            "occupied_cells": len(cells), "point_count": total,
            "max_cell_fraction": max(counts)/total,
            "effective_cells": total**2/sum(n*n for n in counts),
            "point_rmse_mm": scale*math.sqrt(math.fsum(sums)/total),
            "cell_balanced_rmse_mm": scale*math.sqrt(math.fsum(means)/len(means)),
            "worst_cell_rmse_mm": scale*math.sqrt(max(means))}


def spatial_phase_sensitivity(points, deviations, cell_size_mm: float,
                              origin=(0.0, 0.0, 0.0), *, phase_offsets=None) -> Dict[str, Any]:
    """Sample sensitivity to grid alignment without claiming a continuous bound.

    Offsets are fractional cell widths in [0, 1), with at most 64 distinct
    entries. The default eight half-cell translations form a finite diagnostic,
    not proof that intermediate phases or area-weighted errors are bounded.
    """
    if phase_offsets is None:
        phase_offsets = [(x, y, z) for x in (0.0, 0.5)
                         for y in (0.0, 0.5) for z in (0.0, 0.5)]
    if not 1 <= len(phase_offsets) <= 64:
        raise ValueError("expected 1 to 64 distinct phase offsets")
    if len(origin) != 3 or not all(math.isfinite(x) for x in origin):
        raise ValueError("grid origin must contain three finite coordinates")
    if not math.isfinite(cell_size_mm) or cell_size_mm <= 0:
        raise ValueError("cell size must be positive and finite")
    samples = []
    seen = set()
    for offset in phase_offsets:
        if len(offset) != 3 or not all(math.isfinite(x) and 0 <= x < 1 for x in offset):
            raise ValueError("phase offsets must contain three finite fractions in [0, 1)")
        key = tuple(offset)
        if key in seen:
            raise ValueError("duplicate phase offset")
        seen.add(key)
        shifted = tuple(o + cell_size_mm*f for o, f in zip(origin, offset))
        summary = spatial_residual_summary(points, deviations, cell_size_mm, shifted)
        samples.append({"phase_offset": list(offset), "origin_mm": list(shifted),
                        "occupied_cells": summary["occupied_cells"],
                        "cell_balanced_rmse_mm": summary["cell_balanced_rmse_mm"]})
    values = [s["cell_balanced_rmse_mm"] for s in samples]
    hi = max(values)
    root = hi*math.sqrt(math.fsum((v/hi)**2 for v in values)/len(values)) if hi else 0.0
    return {"phase_count": len(samples), "samples": samples,
            "min_cell_rmse_mm": min(values), "max_cell_rmse_mm": hi,
            "mean_cell_mse_root_mm": root}


def spatial_axis_phase_integral(points, deviations, cell_size_mm: float,
                                origin=(0.0, 0.0, 0.0), *, axis: int) -> Dict[str, Any]:
    """Exact phase partition on one selected axis, with other axes fixed.

    Geometry uses rational arithmetic on the represented finite binary floats.
    Occupancy changes only at a normalized coordinate's residue modulo one;
    each open interval has constant assignments. Integrate cell MSE over the
    complete unit phase using those interval widths, reporting essential
    extrema. Residual arithmetic is floating point, not exact real arithmetic.
    This is not a three-dimensional phase integral or a tolerance disposition.
    The 256-point bound keeps the quadratic reference algorithm explicit.
    """
    if type(axis) is not int or not 0 <= axis <= 2:
        raise ValueError("axis must be 0, 1, or 2")
    if not 1 <= len(points) <= 256 or len(points) != len(deviations):
        raise ValueError("exact axis phase expects 1 to 256 points and matching residuals")
    if not math.isfinite(cell_size_mm) or cell_size_mm <= 0:
        raise ValueError("cell size must be positive and finite")
    if len(origin) != 3 or not all(math.isfinite(x) for x in origin):
        raise ValueError("grid origin must contain three finite coordinates")
    if not all(math.isfinite(d) for d in deviations):
        raise ValueError("residuals must be finite")
    h = Fraction(float(cell_size_mm))
    origin_q = [Fraction(float(o)) for o in origin]
    coords = []
    for point in points:
        if len(point) != 3 or not all(math.isfinite(x) for x in point):
            raise ValueError("points must contain three finite coordinates")
        coords.append(tuple((Fraction(float(x)) - o)/h for x, o in zip(point, origin_q)))
    scale = max(abs(d) for d in deviations)
    errors = [(d/scale)**2 if scale else 0.0 for d in deviations]
    cuts = sorted({Fraction(0), Fraction(1), *(p[axis] % 1 for p in coords)})
    values, weights, intervals = [], [], []
    for start, end in zip(cuts, cuts[1:]):
        phase = (start + end)/2
        cells = {}
        for point, error in zip(coords, errors):
            key = tuple(math.floor(q-phase if j == axis else q)
                        for j, q in enumerate(point))
            cells.setdefault(key, []).append(error)
        mse = math.fsum(math.fsum(v)/len(v) for v in cells.values())/len(cells)
        values.append(mse)
        weights.append(float(end-start))
        intervals.append({"phase_start": str(start), "phase_end": str(end),
                          "occupied_cells": len(cells),
                          "cell_balanced_rmse_mm": scale*math.sqrt(min(1.0,mse))})
    integrated = math.fsum(w*m for w,m in zip(weights,values))
    return {"axis": axis, "cell_size_mm": cell_size_mm, "origin_mm": list(origin),
            "interval_count": len(intervals), "intervals": intervals,
            "essential_min_cell_rmse_mm": scale*math.sqrt(min(1.0,min(values))),
            "essential_max_cell_rmse_mm": scale*math.sqrt(min(1.0,max(values))),
            "integrated_cell_mse_root_mm": scale*math.sqrt(min(1.0,integrated))}


def generate_json_manifest(result: InspectionResult, indent: int = 2, *,
                           spatial_cell_size_mm: Optional[float] = None,
                           spatial_origin=(0.0, 0.0, 0.0),
                           spatial_phase_offsets=None,
                           spatial_phase_integral_axis=None) -> str:
    """Generate machine-readable JSON quality inspection manifest.

    Args:
        result: The InspectionResult object.
        indent: JSON indentation spaces.

    Returns:
        Formatted JSON string.
    """
    data: Dict[str, Any] = {
        "caliper_version": "1.4.0",
        "standard": "ASME Y14.5-2018 / ISO 1101:2017",
        "metadata": result.metadata,
        "disposition": result.disposition,
        "statistics": {
            "point_count": result.statistics.point_count,
            "mean_deviation_mm": round(result.statistics.mean_deviation, 6),
            "std_deviation_mm": round(result.statistics.std_deviation, 6),
            "rmse_mm": round(result.statistics.rmse, 6),
            "max_positive_mm": round(result.statistics.max_positive, 6),
            "max_negative_mm": round(result.statistics.max_negative, 6),
        },
        "gdt_tolerances": [
            {
                "feature": g.feature_name,
                "characteristic": g.characteristic,
                "measured_mm": round(g.measured_value, 6),
                "tolerance_limit_mm": round(g.tolerance_limit, 6),
                "bonus_tolerance_mm": round(g.bonus_tolerance, 6),
                "passed": g.passed,
                "details": g.details,
            }
            for g in result.gdt_results
        ],
        "defects": [
            {
                "id": d.cluster_id,
                "type": d.defect_type,
                "point_count": d.point_count,
                "peak_deviation_mm": round(d.peak_deviation, 6),
                "bounding_box_min": [round(x, 4) for x in d.bounding_box_min],
                "bounding_box_max": [round(x, 4) for x in d.bounding_box_max],
            }
            for d in result.defects
        ],
    }
    if spatial_cell_size_mm is not None:
        data["spatial_residual_diagnostic"] = spatial_residual_summary(
            result.scanned_points.points, result.signed_deviations,
            spatial_cell_size_mm, spatial_origin)
    if spatial_phase_offsets is not None:
        if spatial_cell_size_mm is None:
            raise ValueError("phase offsets require a spatial cell size")
        data["spatial_phase_diagnostic"] = spatial_phase_sensitivity(
            result.scanned_points.points, result.signed_deviations,
            spatial_cell_size_mm, spatial_origin, phase_offsets=spatial_phase_offsets)
    if spatial_phase_integral_axis is not None:
        if spatial_cell_size_mm is None:
            raise ValueError("phase integral requires a spatial cell size")
        data["spatial_axis_phase_integral"] = spatial_axis_phase_integral(
            result.scanned_points.points, result.signed_deviations,
            spatial_cell_size_mm, spatial_origin, axis=spatial_phase_integral_axis)
    return json.dumps(data, indent=indent)


def generate_markdown_certificate(result: InspectionResult) -> str:
    """Generate human-readable Markdown quality inspection certificate.

    Args:
        result: The InspectionResult object.

    Returns:
        Markdown formatted string.
    """
    meta = result.metadata
    part_id = meta.get("part_id", "UNKNOWN-PART")
    timestamp = meta.get("timestamp", "N/A")
    operator = meta.get("operator", "Automated Metrology")

    lines = [
        f"# Dimensional Inspection Certificate: {part_id}",
        "",
        f"- Standard: ASME Y14.5-2018 / ISO 1101:2017",
        f"- Inspection Timestamp: {timestamp}",
        f"- Operator: {operator}",
        f"- Final Disposition: **{result.disposition}**",
        "",
        "## 1. Global Surface Deviation Statistics",
        "",
        "| Metric | Measured Value | Unit |",
        "| :--- | :--- | :--- |",
        f"| Evaluated Points | {result.statistics.point_count:,} | samples |",
        f"| Root Mean Square Error (RMSE) | {result.statistics.rmse:.4f} | mm |",
        f"| Arithmetic Mean Deviation | {result.statistics.mean_deviation:+.4f} | mm |",
        f"| Standard Deviation (1-sigma) | {result.statistics.std_deviation:.4f} | mm |",
        f"| Maximum Excess Material (Burr) | +{result.statistics.max_positive:.4f} | mm |",
        f"| Maximum Material Deficit (Void) | {result.statistics.max_negative:.4f} | mm |",
        "",
        "## 2. Geometric Dimensioning & Tolerancing (GD&T) Results",
        "",
        "| Feature | Characteristic | Measured | Limit | Bonus | Status |",
        "| :--- | :--- | :--- | :--- | :--- | :--- |",
    ]

    for g in result.gdt_results:
        status = "PASSED" if g.passed else "**FAILED**"
        lines.append(
            f"| {g.feature_name} | {g.characteristic} | {g.measured_value:.4f} mm | "
            f"{g.tolerance_limit:.4f} mm | {g.bonus_tolerance:.4f} mm | {status} |"
        )

    lines.extend([
        "",
        f"## 3. Detected Defect Clusters ({len(result.defects)})",
        "",
    ])

    if result.defects:
        lines.extend([
            "| ID | Classification | Point Count | Peak Error | Bounding Box Extents |",
            "| :--- | :--- | :--- | :--- | :--- |",
        ])
        for d in result.defects:
            bbox_str = (
                f"[{d.bounding_box_min[0]:.1f}, {d.bounding_box_min[1]:.1f}, {d.bounding_box_min[2]:.1f}] to "
                f"[{d.bounding_box_max[0]:.1f}, {d.bounding_box_max[1]:.1f}, {d.bounding_box_max[2]:.1f}]"
            )
            lines.append(
                f"| #{d.cluster_id} | {d.defect_type} | {d.point_count} | {d.peak_deviation:.4f} mm | {bbox_str} |"
            )
    else:
        lines.append("No morphological defect clusters detected above threshold.")

    lines.append("")
    return "\n".join(lines)


def export_point_deviations_csv(result: InspectionResult, file_path: str | Path) -> None:
    """Export scanned point coordinates and signed deviations to CSV file.

    Args:
        result: The InspectionResult object.
        file_path: Destination CSV path.
    """
    path = Path(file_path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["index", "x_mm", "y_mm", "z_mm", "signed_deviation_mm"])
        pts = result.scanned_points.points
        devs = result.signed_deviations
        for i, (p, d) in enumerate(zip(pts, devs)):
            writer.writerow([i, f"{p[0]:.6f}", f"{p[1]:.6f}", f"{p[2]:.6f}", f"{d:.6f}"])


def generate_svg_cross_section(
    result: InspectionResult,
    plane_axis: str = "z",
    plane_coord: float = 0.0,
    slab_thickness: float = 1.0,
    svg_width: int = 800,
    svg_height: int = 600,
    tolerance_band: float = 0.25,
) -> str:
    """Generate vector SVG cross-sectional 2D profile with tolerance callouts.

    Intersects the nominal CAD mesh with a cutting plane, selects points within
    the slab thickness, and plots the nominal outline and measured deviations.

    Args:
        result: The InspectionResult object.
        plane_axis: Cutting plane normal axis ('x', 'y', or 'z').
        plane_coord: Cutting plane coordinate value along chosen axis in mm.
        slab_thickness: Thickness of slab slice in mm (+/- half thickness).
        svg_width: SVG image pixel width.
        svg_height: SVG image pixel height.
        tolerance_band: Bilateral tolerance band in mm for visualization.

    Returns:
        Valid standalone SVG XML string.
    """
    pts = result.scanned_points.points
    devs = result.signed_deviations

    axis_idx = {"x": 0, "y": 1, "z": 2}[plane_axis.lower()]
    u_idx = (axis_idx + 1) % 3
    v_idx = (axis_idx + 2) % 3
    u_name = ["X", "Y", "Z"][u_idx]
    v_name = ["X", "Y", "Z"][v_idx]

    half_slab = slab_thickness * 0.5
    slice_points: List[Tuple[float, float, float]] = []

    for p, d in zip(pts, devs):
        dist_to_plane = abs(p[axis_idx] - plane_coord)
        if dist_to_plane <= half_slab:
            slice_points.append((p[u_idx], p[v_idx], d))

    if not slice_points:
        return f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_width}" height="{svg_height}"><text x="50" y="50" fill="red">No points in slice at {plane_axis}={plane_coord} mm</text></svg>'

    all_u = [sp[0] for sp in slice_points]
    all_v = [sp[1] for sp in slice_points]
    min_u, max_u = min(all_u), max(all_u)
    min_v, max_v = min(all_v), max(all_v)

    padding = 60
    range_u = max(max_u - min_u, 1.0)
    range_v = max(max_v - min_v, 1.0)

    usable_w = svg_width - 2 * padding
    usable_h = svg_height - 2 * padding
    scale = min(usable_w / range_u, usable_h / range_v)

    center_u = 0.5 * (min_u + max_u)
    center_v = 0.5 * (min_v + max_v)

    def to_svg(u: float, v: float) -> Tuple[float, float]:
        sx = (svg_width / 2.0) + (u - center_u) * scale
        sy = (svg_height / 2.0) - (v - center_v) * scale
        return sx, sy

    svg_elements: List[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {svg_width} {svg_height}" width="{svg_width}" height="{svg_height}">',
        '<style>',
        '  .bg { fill: #0f172a; }',
        '  .grid { stroke: #1e293b; stroke-width: 1; stroke-dasharray: 4,4; }',
        '  .axis { stroke: #475569; stroke-width: 1.5; }',
        '  .text-label { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; font-size: 11px; fill: #94a3b8; }',
        '  .text-title { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; font-size: 14px; font-weight: 700; fill: #f8fafc; }',
        '  .pt-pass { fill: #10b981; }',
        '  .pt-pos { fill: #ef4444; }',
        '  .pt-neg { fill: #3b82f6; }',
        '</style>',
        f'<rect class="bg" width="{svg_width}" height="{svg_height}" rx="8"/>',
        f'<text class="text-title" x="{padding}" y="32">Section Profile: Plane {plane_axis.upper()} = {plane_coord:.2f} mm (Slab +/-{half_slab:.2f} mm)</text>',
        f'<text class="text-label" x="{padding}" y="48">Points in Slice: {len(slice_points):,} | Bilateral Tol: +/-{tolerance_band:.3f} mm</text>',
    ]

    for sp in slice_points:
        sx, sy = to_svg(sp[0], sp[1])
        dev = sp[2]
        if abs(dev) <= tolerance_band:
            color = "#10b981"
        elif dev > tolerance_band:
            color = "#ef4444"
        else:
            color = "#3b82f6"
        svg_elements.append(f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="2" fill="{color}" opacity="0.85"/>')

    legend_x = svg_width - 190
    legend_y = 30
    svg_elements.extend([
        f'<rect x="{legend_x - 10}" y="{legend_y - 10}" width="180" height="75" rx="6" fill="#1e293b" stroke="#334155" opacity="0.9"/>',
        f'<circle cx="{legend_x + 5}" cy="{legend_y + 10}" r="4" fill="#10b981"/>',
        f'<text class="text-label" x="{legend_x + 20}" y="{legend_y + 14}">In Tolerance (|d| &lt;= {tolerance_band}mm)</text>',
        f'<circle cx="{legend_x + 5}" cy="{legend_y + 30}" r="4" fill="#ef4444"/>',
        f'<text class="text-label" x="{legend_x + 20}" y="{legend_y + 34}">Excess Material (+d)</text>',
        f'<circle cx="{legend_x + 5}" cy="{legend_y + 50}" r="4" fill="#3b82f6"/>',
        f'<text class="text-label" x="{legend_x + 20}" y="{legend_y + 54}">Void Deficit (-d)</text>',
    ])

    svg_elements.append("</svg>")
    return "\n".join(svg_elements)


def save_svg_cross_section(
    result: InspectionResult,
    output_path: str | Path,
    plane_axis: str = "z",
    plane_coord: float = 0.0,
    slab_thickness: float = 1.0,
    tolerance_band: float = 0.25,
) -> Path:
    """Save vector SVG cross section to file.

    Args:
        result: The InspectionResult object.
        output_path: Path to target .svg file.
        plane_axis: Normal axis ('x', 'y', 'z').
        plane_coord: Coordinate along axis in mm.
        slab_thickness: Slab slice depth in mm.
        tolerance_band: Bilateral tolerance in mm.

    Returns:
        The written Path.
    """
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    svg = generate_svg_cross_section(
        result,
        plane_axis=plane_axis,
        plane_coord=plane_coord,
        slab_thickness=slab_thickness,
        tolerance_band=tolerance_band,
    )
    path.write_text(svg, encoding="utf-8")
    return path


# Convenient aliases for top-level export
generate_qc_certificate = generate_markdown_certificate
export_svg_cross_section = generate_svg_cross_section

