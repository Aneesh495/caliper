/**
 * Caliper Metrology Engine: Standalone High-Performance Native CLI
 * File: caliper_main.c
 *
 * Standalone native terminal application for high-throughput 3D optical
 * inspection, CAD deviation analysis, and ASME Y14.5 GD&T compliance verification.
 */

#include "caliper_io.h"
#include "caliper_bridge.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <errno.h>
#include <math.h>

#define CALIPER_VERSION "1.4.0"

static void print_banner(void) {
    printf("\n");
    printf("  ===============================================================\n");
    printf("  Caliper Metrology Engine (v%s)\n", CALIPER_VERSION);
    printf("  High-Throughput Optical Metrology & GD&T Inspection Platform\n");
    printf("  ===============================================================\n\n");
}

static void print_usage(const char *prog_name) {
    print_banner();
    printf("Usage:\n");
    printf("  %s inspect <scan.ply> <cad.stl> [options]\n", prog_name);
    printf("  %s gdt <scan.ply> [options]\n", prog_name);
    printf("  %s info <geometry.stl|ply>\n", prog_name);
    printf("  %s version\n\n", prog_name);
    printf("Options:\n");
    printf("  --tolerance <mm>     Set nominal bilateral tolerance (default: 0.050 mm)\n");
    printf("  --flatness <mm>      Set flatness tolerance limit (default: 0.025 mm)\n");
    printf("  --cylindricity <mm>  Set cylindricity tolerance limit (default: 0.030 mm)\n");
    printf("  --output <file.ply>  Output false-color deviation point cloud\n");
    printf("  --csv <report.csv>   Export statistical inspection report to CSV\n\n");
}

static int cmd_inspect(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Error: inspect requires <scan.ply> and <cad.stl>\n");
        return 1;
    }

    const char *scan_path = argv[2];
    const char *cad_path = argv[3];
    double tolerance_mm = 0.050;
    const char *output_path = NULL;
    const char *csv_path = NULL;

    for (int i = 4; i < argc; ++i) {
        const char *option = argv[i];
        if (strcmp(option, "--tolerance") != 0 && strcmp(option, "--output") != 0 &&
            strcmp(option, "--csv") != 0) {
            fprintf(stderr, "Error: unknown inspect option: %s\n", option);
            return 1;
        }
        if (i + 1 == argc || argv[i + 1][0] == '\0' || strncmp(argv[i + 1], "--", 2) == 0) {
            fprintf(stderr, "Error: %s requires a value\n", option);
            return 1;
        }
        const char *value = argv[++i];
        if (strcmp(option, "--tolerance") == 0) {
            char *end;
            errno = 0;
            tolerance_mm = strtod(value, &end);
            if (end == value || *end != '\0' || errno == ERANGE ||
                !isfinite(tolerance_mm) || tolerance_mm <= 0.0) {
                fprintf(stderr, "Error: --tolerance must be a positive finite number in mm\n");
                return 1;
            }
        } else if (strcmp(option, "--output") == 0) {
            output_path = value;
        } else {
            csv_path = value;
        }
    }

    print_banner();
    printf("Loading scan point cloud: %s\n", scan_path);
    CaliperPointCloud *scan_pc = caliper_read_ply_ascii(scan_path);
    if (!scan_pc) {
        fprintf(stderr, "Failed to load scan point cloud: %s\n", scan_path);
        return 1;
    }
    printf("  Loaded %zu scan vertices.\n", scan_pc->num_points);

    printf("Loading reference CAD model: %s\n", cad_path);
    CaliperMesh *cad_mesh = caliper_read_stl_binary(cad_path);
    if (!cad_mesh) {
        fprintf(stderr, "Failed to load CAD model: %s\n", cad_path);
        caliper_pointcloud_free(scan_pc);
        return 1;
    }
    printf("  Loaded %zu reference triangles.\n", cad_mesh->num_triangles);

    printf("\nInitializing Caliper Metrology Acceleration Engine...\n");
    CaliperEngine *engine = caliper_engine_create(8);
    CaliperInspectionSummary summary;

    printf("Executing parallel Signed Distance Field deviation analysis...\n");
    bool ok = caliper_run_inspection(engine, scan_pc, cad_mesh, tolerance_mm, &summary);
    if (!ok) {
        fprintf(stderr, "Inspection pipeline execution failed.\n");
        caliper_engine_free(engine);
        caliper_mesh_free(cad_mesh);
        caliper_pointcloud_free(scan_pc);
        return 1;
    }

    printf("\n--- Dimensional Inspection Certificate ---\n");
    printf("Evaluated Points:       %zu\n", summary.evaluated_points);
    printf("Specified Tolerance:    +/- %.4f mm\n", tolerance_mm);
    printf("In-Tolerance Ratio:     %.2f %%\n", summary.in_tolerance_pct);
    printf("Mean Deviation:         %.4f mm\n", summary.mean_deviation_mm);
    printf("Standard Deviation (s): %.4f mm\n", summary.std_dev_mm);
    printf("Root Mean Square (RMS): %.4f mm\n", summary.rmse_mm);
    printf("Max Excess Material:   +%.4f mm\n", summary.max_positive_mm);
    printf("Max Missing Material:   %.4f mm\n", summary.max_negative_mm);
    printf("Inspection Decision:    %s\n", summary.inspection_passed ? "[PASS]" : "[REWORK/SCRAP]");

    bool artifacts_ok = true;
    if (output_path) {
        printf("\nExporting false-color deviation map: %s\n", output_path);
        if (!caliper_write_ply_ascii(output_path, scan_pc)) {
            fprintf(stderr, "Error: cannot write deviation map: %s\n", output_path);
            artifacts_ok = false;
        }
    }
    if (csv_path) {
        printf("Exporting metrology log table: %s\n", csv_path);
        if (!caliper_write_csv_report(csv_path, scan_pc)) {
            fprintf(stderr, "Error: cannot write inspection CSV: %s\n", csv_path);
            artifacts_ok = false;
        }
    }

    caliper_engine_free(engine);
    caliper_mesh_free(cad_mesh);
    caliper_pointcloud_free(scan_pc);
    if (!artifacts_ok) return 1;
    return summary.inspection_passed ? 0 : 2;
}

static int cmd_gdt(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Error: gdt requires <scan.ply>\n");
        return 1;
    }

    const char *scan_path = argv[2];
    double flatness_tol = 0.025;
    double cylindricity_tol = 0.030;

    for (int i = 3; i < argc; ++i) {
        const char *option = argv[i];
        double *tolerance;
        if (strcmp(option, "--flatness") == 0) {
            tolerance = &flatness_tol;
        } else if (strcmp(option, "--cylindricity") == 0) {
            tolerance = &cylindricity_tol;
        } else {
            fprintf(stderr, "Error: unknown gdt option: %s\n", option);
            return 1;
        }
        if (i + 1 == argc || argv[i + 1][0] == '\0' || strncmp(argv[i + 1], "--", 2) == 0) {
            fprintf(stderr, "Error: %s requires a value\n", option);
            return 1;
        }
        const char *value = argv[++i];
        char *end;
        errno = 0;
        *tolerance = strtod(value, &end);
        if (end == value || *end != '\0' || errno == ERANGE ||
            !isfinite(*tolerance) || *tolerance <= 0.0) {
            fprintf(stderr, "Error: %s must be a positive finite number in mm\n", option);
            return 1;
        }
    }

    print_banner();
    printf("Loading scan point cloud: %s\n", scan_path);
    CaliperPointCloud *scan_pc = caliper_read_ply_ascii(scan_path);
    if (!scan_pc) {
        fprintf(stderr, "Failed to load scan point cloud: %s\n", scan_path);
        return 1;
    }

    if (scan_pc->num_points < 5) {
        fprintf(stderr, "Error: gdt requires at least five scan vertices\n");
        caliper_pointcloud_free(scan_pc);
        return 1;
    }
    CaliperEngine *engine = caliper_engine_create(8);
    CaliperGdtSummary gdt;
    if (!caliper_evaluate_gdt_sample(engine, scan_pc, flatness_tol, cylindricity_tol, &gdt)) {
        fprintf(stderr, "GD&T sample evaluation failed.\n");
        caliper_engine_free(engine);
        caliper_pointcloud_free(scan_pc);
        return 1;
    }

    printf("\n--- ASME Y14.5 GD&T Verification Summary ---\n");
    printf("Flatness:        Measured = %.4f mm | Limit = %.4f mm | %s\n",
           gdt.measured_flatness_mm, gdt.flatness_tolerance_mm, gdt.flatness_passed ? "PASS" : "FAIL");
    printf("Cylindricity:    Measured = %.4f mm | Limit = %.4f mm | %s\n",
           gdt.measured_cylindricity_mm, gdt.cylindricity_tolerance_mm, gdt.cylindricity_passed ? "PASS" : "FAIL");
    printf("Perpendicular:   Measured = %.4f mm | Limit = %.4f mm | %s\n",
           gdt.measured_perpendicularity_mm, gdt.perpendicularity_tolerance_mm, gdt.perpendicularity_passed ? "PASS" : "FAIL");
    printf("True Position:   Measured = %.4f mm | Limit = %.4f mm (Bonus: +%.4f mm) | %s\n",
           gdt.measured_position_mm, gdt.position_tolerance_mm, gdt.position_bonus_mm, gdt.position_passed ? "PASS" : "FAIL");
    printf("Overall Result:  %s\n", gdt.overall_gdt_passed ? "[COMPLIANT]" : "[NON-COMPLIANT]");

    caliper_engine_free(engine);
    caliper_pointcloud_free(scan_pc);
    return gdt.overall_gdt_passed ? 0 : 2;
}

static int cmd_info(int argc, char **argv) {
    if (argc != 3) {
        fprintf(stderr, "Error: info requires one ASCII PLY or binary STL file\n");
        return 1;
    }
    const char *path = argv[2];
    const char *suffix = strrchr(path, '.');
    if (suffix && (strcmp(suffix, ".ply") == 0 || strcmp(suffix, ".PLY") == 0)) {
        CaliperPointCloud *cloud = caliper_read_ply_ascii(path);
        if (cloud) {
            printf("ASCII PLY: %zu vertices\n", cloud->num_points);
            caliper_pointcloud_free(cloud);
            return 0;
        }
        fprintf(stderr, "Error: Cannot read ASCII PLY: %s\n", path);
    } else if (suffix && (strcmp(suffix, ".stl") == 0 || strcmp(suffix, ".STL") == 0)) {
        CaliperMesh *mesh = caliper_read_stl_binary(path);
        if (mesh) {
            printf("Binary STL: %zu triangles\n", mesh->num_triangles);
            caliper_mesh_free(mesh);
            return 0;
        }
        fprintf(stderr, "Error: Cannot read binary STL: %s\n", path);
    } else {
        fprintf(stderr, "Error: info supports ASCII PLY and binary STL\n");
    }
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        print_usage(argv[0]);
        return 0;
    }

    if (strcmp(argv[1], "inspect") == 0) {
        return cmd_inspect(argc, argv);
    } else if (strcmp(argv[1], "gdt") == 0) {
        return cmd_gdt(argc, argv);
    } else if (strcmp(argv[1], "info") == 0) {
        return cmd_info(argc, argv);
    } else if (strcmp(argv[1], "version") == 0 || strcmp(argv[1], "--version") == 0) {
        printf("Caliper Metrology Engine version %s\n", CALIPER_VERSION);
        return 0;
    } else {
        print_usage(argv[0]);
        return 1;
    }
}
