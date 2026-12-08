#!/usr/bin/env python3
"""
Q-MAT Simplification Sweep & Spike Analysis Optimizer.

This script:
1. Accepts individual .off/.obj files OR entire directories of models.
2. Supports flexible range syntax for simplification steps (e.g. '30000:-1000:5000;').
3. Runs 'qmat_cli.exe' for each model and target vertex count, isolating outputs into:
   '<out_root>/<mesh_name>_<simplify_count>'
4. Uses 'detect_and_visualize_spikes.py' to analyze spikes at every level.
5. Applies 'fix_face_normals' to automatically fix face normal winding order and export
   clean, consistently-oriented PLY files with (nx, ny, nz) vertex normals.
6. Produces per-model detailed sweep reports and a global cross-model summary report.

Usage Examples:
    # Single model with interval 30000:-1000:5000:
    & "C:\\ProgramData\\anaconda3\\python.exe" qmat_spike_search.py "C:\\Users\\alirz\\Projects\\Graphics\\Neural QMAT\\Data\\smooth\\bear.off" --simplify "30000:-1000:5000;"

    # Process all .off files in smooth directory:
    & "C:\\ProgramData\\anaconda3\\python.exe" qmat_spike_search.py "C:\\Users\\alirz\\Projects\\Graphics\\Neural QMAT\\Data\\smooth" --simplify "30000:-1000:5000;"

    # Fast resume mode (skip re-running qmat_cli if output already exists):
    & "C:\\ProgramData\\anaconda3\\python.exe" qmat_spike_search.py "C:\\Users\\alirz\\Projects\\Graphics\\Neural QMAT\\Data\\smooth" --simplify "30000:-1000:5000;" --skip-existing
"""

import os
import sys
import subprocess
import argparse
import time
import json
import csv
import numpy as np
from pathlib import Path
from typing import List, Dict, Any, Optional

# Import spike detection & normal fixing logic directly from detect_and_visualize_spikes.py
current_dir = Path(__file__).resolve().parent
sys.path.insert(0, str(current_dir))

# Also ensure scripts folder is in sys.path if running from parent
scripts_dir = current_dir / "experiments" / "spike_experiments" / "scripts"
if scripts_dir.exists():
    sys.path.insert(0, str(scripts_dir))

try:
    from detect_and_visualize_spikes import load_medial_mesh, SpikeAnalyzer, fix_face_normals
except ImportError as e:
    print(f"Error importing from detect_and_visualize_spikes.py: {e}", file=sys.stderr)
    print("Ensure detect_and_visualize_spikes.py is in the same directory.", file=sys.stderr)
    sys.exit(1)


# ─────────────────────────────────────────────────────────────────────────────
# Range / Interval Parser
# ─────────────────────────────────────────────────────────────────────────────

def parse_simplify_spec(specs: List[str]) -> List[int]:
    """
    Parses simplify specifications which can be:
    - Single integers: "5000", "1000"
    - Interval syntax: "30000:-1000:5000" (start:step:end) or "5000:1000:30000"
    - Semicolon-terminated ranges: "30000:-1000:5000;"
    Returns a sorted, unique list of integers (descending).
    """
    targets = set()
    for spec in specs:
        spec = spec.strip().rstrip(';')
        if not spec:
            continue
        sub_specs = spec.split()
        for s in sub_specs:
            s = s.strip().rstrip(';')
            if not s:
                continue
            if ':' in s:
                parts = [int(p) for p in s.split(':')]
                if len(parts) == 2:
                    start, end = parts
                    step = -1000 if start > end else 1000
                    targets.update(range(start, end + (1 if step > 0 else -1), step))
                elif len(parts) == 3:
                    start, step, end = parts
                    if start > end and step > 0:
                        step = -step
                    elif start < end and step < 0:
                        step = -step
                    targets.update(range(start, end + (1 if step > 0 else -1), step))
            else:
                targets.add(int(s))

    return sorted([t for t in targets if t > 0], reverse=True)


# ─────────────────────────────────────────────────────────────────────────────
# Normal Fixing & PLY Export Helper
# ─────────────────────────────────────────────────────────────────────────────

def export_ply_with_fixed_normals(
    centers: np.ndarray,
    radii: np.ndarray,
    faces: np.ndarray,
    output_path: Path
) -> Path:
    """Exports a medial mesh to .ply with consistent face winding and (nx, ny, nz) normals."""
    from plyfile import PlyData, PlyElement

    if len(faces) > 0:
        fixed_faces, face_normals, vertex_normals = fix_face_normals(
            centers, faces, orient_outward=True
        )
    else:
        fixed_faces = np.empty((0, 3), dtype=np.int64)
        vertex_normals = np.zeros((len(centers), 3), dtype=np.float64)

    v_types = [
        ('x', 'f4'), ('y', 'f4'), ('z', 'f4'),
        ('radius', 'f4'),
        ('nx', 'f4'), ('ny', 'f4'), ('nz', 'f4')
    ]
    v_data = np.empty(len(centers), dtype=v_types)
    v_data['x'] = centers[:, 0]
    v_data['y'] = centers[:, 1]
    v_data['z'] = centers[:, 2]
    v_data['radius'] = radii
    v_data['nx'] = vertex_normals[:, 0]
    v_data['ny'] = vertex_normals[:, 1]
    v_data['nz'] = vertex_normals[:, 2]
    el_verts = PlyElement.describe(v_data, 'vertex')

    elements = [el_verts]
    if len(fixed_faces) > 0:
        f_data = np.empty(len(fixed_faces), dtype=[('vertex_indices', 'i4', (3,))])
        f_data['vertex_indices'] = fixed_faces
        elements.append(PlyElement.describe(f_data, 'face'))

    output_path.parent.mkdir(parents=True, exist_ok=True)
    PlyData(elements, text=False).write(str(output_path))
    return output_path


# ─────────────────────────────────────────────────────────────────────────────
# CLI Execution Wrapper
# ─────────────────────────────────────────────────────────────────────────────

def run_qmat_cli(
    cli_exe: Path,
    input_mesh: Path,
    simplify_target: Optional[int],
    output_prefix: str,
    output_dir: Path,
    k_factor: float = 0.00001,
    skip_existing: bool = False
) -> bool:
    """Executes qmat_cli.exe with specified parameters."""
    output_dir.mkdir(parents=True, exist_ok=True)

    if skip_existing:
        ply_candidate = find_generated_ply(output_dir, output_prefix, simplify_target)
        if ply_candidate and ply_candidate.stat().st_size > 100:
            print(f"  [Cached] Output already exists in {output_dir.name} -> Skipping CLI execution.")
            return True

    cmd = [
        str(cli_exe.resolve()),
        str(input_mesh.resolve()),
        "--output", output_prefix,
        "--out", str(output_dir.resolve()),
        "--k", str(k_factor)
    ]

    if simplify_target is not None and simplify_target > 0:
        cmd.extend(["--simplify", str(simplify_target)])

    print(f"\n[Running QMAT CLI] Model: '{input_mesh.stem}' | Target: {simplify_target if simplify_target else 'Raw'}")
    print(f"  Command: {' '.join(cmd)}")

    start_t = time.time()
    result = subprocess.run(cmd, cwd=str(cli_exe.parent), capture_output=True, text=True)
    elapsed = time.time() - start_t

    if result.returncode != 0:
        print(f"  [ERROR] qmat_cli failed with return code {result.returncode}", file=sys.stderr)
        print(f"  Stderr: {result.stderr.strip()}", file=sys.stderr)
        return False

    print(f"  [SUCCESS] Completed in {elapsed:.2f}s")
    return True


def find_generated_ply(output_dir: Path, prefix: str, simplify_target: Optional[int]) -> Optional[Path]:
    """Finds the .ply output file generated by qmat_cli in the target folder."""
    if simplify_target:
        candidate = output_dir / f"{prefix}___v_{simplify_target}.ply"
        if candidate.exists() and candidate.stat().st_size > 100:
            return candidate

    ply_files = [p for p in output_dir.glob("*.ply") if not p.stem.endswith("_clean") and not p.stem.endswith("_fixed_normals")]
    if ply_files:
        ply_files.sort(key=lambda p: p.stat().st_mtime, reverse=True)
        return ply_files[0]

    ma_files = list(output_dir.glob("*.ma"))
    if ma_files:
        ma_files.sort(key=lambda p: p.stat().st_mtime, reverse=True)
        return ma_files[0]

    return None


# ─────────────────────────────────────────────────────────────────────────────
# Spike Analysis
# ─────────────────────────────────────────────────────────────────────────────

def fix_ply_file_normals(ply_path: Path) -> Path:
    """
    Reads any .ply file (such as raw C++ output from qmat_cli),
    fixes its face normal orientation / vertex winding order,
    and overwrites it with consistent face winding and (nx, ny, nz) vertex normals.
    """
    ply_path = Path(ply_path)
    if not ply_path.exists() or ply_path.suffix.lower() != '.ply':
        return ply_path
    
    try:
        medial_mesh = load_medial_mesh(ply_path)
        if medial_mesh.n_faces > 0:
            export_ply_with_fixed_normals(
                centers=medial_mesh.centers,
                radii=medial_mesh.radii,
                faces=medial_mesh.faces,
                output_path=ply_path
            )
            print(f"  [Normal Fix Applied] Overwrote '{ply_path.name}' with fixed face winding and vertex normals.")
    except Exception as e:
        print(f"  [Warning] Could not fix normals on '{ply_path.name}': {e}", file=sys.stderr)

    return ply_path


def analyze_sweep_stage(
    file_path: Path,
    simplify_target: Optional[int],
    output_dir: Path,
    prefix: str,
    tau: float = 0.025,
    k_sigmoid: float = 100.0,
    export_fixed_ply: bool = True
) -> Dict[str, Any]:
    """Loads medial mesh, fixes raw C++ PLY normals, computes spike statistics, and exports clean PLYs."""
    # 1. Fix face normals on the C++ exported .ply file in-place
    if file_path.suffix.lower() == '.ply':
        fix_ply_file_normals(file_path)

    # 2. Load the normal-fixed medial mesh
    medial_mesh = load_medial_mesh(file_path)
    analyzer = SpikeAnalyzer(medial_mesh, default_tau=tau, default_k=k_sigmoid)

    n_v = medial_mesh.n_verts
    n_e = medial_mesh.n_edges
    n_f = medial_mesh.n_faces

    n_spike_e = analyzer.n_spike_edges
    pct_spike_e = (n_spike_e / max(1, n_e)) * 100.0

    n_spike_f = analyzer.n_faces_with_spike_edges
    pct_spike_f = (n_spike_f / max(1, n_f)) * 100.0

    n_clean_f = len(analyzer.clean_faces)
    pct_clean_f = (n_clean_f / max(1, n_f)) * 100.0

    mean_gamma = float(np.mean(medial_mesh.stability_ratios)) if n_e > 0 else 1.0
    min_gamma = float(np.min(medial_mesh.stability_ratios)) if n_e > 0 else 1.0

    # 3. Apply fix_face_normals and export clean PLY (spike faces stripped + fixed normals)
    clean_ply_path = None
    if export_fixed_ply and n_f > 0:
        target_tag = f"___v_{simplify_target}" if simplify_target else "_raw"
        clean_ply_path = output_dir / f"{prefix}{target_tag}_clean.ply"
        export_ply_with_fixed_normals(
            centers=medial_mesh.centers,
            radii=medial_mesh.radii,
            faces=analyzer.clean_faces,
            output_path=clean_ply_path
        )

    return {
        "target_simplify": simplify_target if simplify_target else "Raw (Voronoi)",
        "file_path": str(file_path),
        "clean_ply_path": str(clean_ply_path) if clean_ply_path else None,
        "vertices": n_v,
        "edges": n_e,
        "faces": n_f,
        "spike_edges": n_spike_e,
        "spike_edge_pct": pct_spike_e,
        "spike_faces": n_spike_f,
        "spike_face_pct": pct_spike_f,
        "clean_faces": n_clean_f,
        "clean_face_pct": pct_clean_f,
        "spike_branches": len(analyzer.branch_components),
        "mean_gamma": mean_gamma,
        "min_gamma": min_gamma
    }


def find_optimal_simplification(results: List[Dict[str, Any]], spike_threshold_pct: float = 0.05) -> Optional[Dict[str, Any]]:
    """
    Finds the optimal simplification level:
    The highest-vertex stage where spikes have been cleanly eliminated (<= threshold %).
    """
    clean_stages = [
        r for r in results
        if r["spike_edge_pct"] <= spike_threshold_pct and r["target_simplify"] != "Raw (Voronoi)"
    ]
    
    if not clean_stages:
        non_raw = [r for r in results if r["target_simplify"] != "Raw (Voronoi)"]
        if non_raw:
            return min(non_raw, key=lambda x: x["spike_edge_pct"])
        return results[0] if results else None

    # Sort descending by vertex count to find the highest-detail stage that is spike-free
    clean_stages.sort(key=lambda x: x["vertices"], reverse=True)
    return clean_stages[0]


def print_comparison_table(mesh_name: str, results: List[Dict[str, Any]], optimal: Optional[Dict[str, Any]] = None):
    """Prints a formatted comparison table for a single model."""
    print("\n" + "=" * 115)
    print(f" SPIKE SWEEP REPORT FOR: {mesh_name.upper()}")
    print("=" * 115)
    header = f"{'Target':<14} | {'Verts':<8} | {'Edges':<8} | {'Faces':<8} | {'Spike Edges (%)':<18} | {'Spike Faces (%)':<18} | {'Branches':<9} | {'Mean Gamma':<10}"
    print(header)
    print("-" * 115)

    for r in results:
        target_str = str(r['target_simplify'])
        is_opt = optimal and r == optimal
        marker = " <-- [OPTIMAL]" if is_opt else ""
        
        spike_e_str = f"{r['spike_edges']:,} ({r['spike_edge_pct']:.2f}%)"
        spike_f_str = f"{r['spike_faces']:,} ({r['spike_face_pct']:.2f}%)"
        
        row = f"{target_str:<14} | {r['vertices']:<8,} | {r['edges']:<8,} | {r['faces']:<8,} | {spike_e_str:<18} | {spike_f_str:<18} | {r['spike_branches']:<9,} | {r['mean_gamma']:<10.4f}{marker}"
        print(row)

    print("=" * 115)
    if optimal:
        print(f"[Result] Best Simplification Target for '{mesh_name}': {optimal['target_simplify']} vertices")
        print(f"  - Final Vertices:  {optimal['vertices']:,}")
        print(f"  - Spike Edges:     {optimal['spike_edges']:,} ({optimal['spike_edge_pct']:.2f}%)")
        print(f"  - Spike Branches:  {optimal['spike_branches']:,}")
        print(f"  - Clean Faces:     {optimal['clean_faces']:,} / {optimal['faces']:,} ({optimal['clean_face_pct']:.2f}%)")
        print(f"  - Mean Stability:  Gamma = {optimal['mean_gamma']:.4f}")
        if optimal.get("clean_ply_path"):
            print(f"  - Clean Mesh PLY:  {optimal['clean_ply_path']} (normals fixed)\n")


# ─────────────────────────────────────────────────────────────────────────────
# Single Model Pipeline
# ─────────────────────────────────────────────────────────────────────────────

def process_single_model(
    input_mesh: Path,
    cli_exe: Path,
    out_root: Path,
    simplify_targets: List[int],
    tau: float = 0.025,
    k_factor: float = 0.00001,
    include_raw: bool = True,
    skip_existing: bool = False
) -> Dict[str, Any]:
    """Runs simplification sweep on a single 3D mesh."""
    mesh_name = input_mesh.stem
    sweep_results = []
    raw_verts = None

    # 1. Raw Voronoi Baseline
    if include_raw:
        raw_folder = out_root / f"{mesh_name}_raw"
        success = run_qmat_cli(
            cli_exe=cli_exe,
            input_mesh=input_mesh,
            simplify_target=None,
            output_prefix=mesh_name,
            output_dir=raw_folder,
            k_factor=k_factor,
            skip_existing=skip_existing
        )
        if success:
            ply_file = find_generated_ply(raw_folder, mesh_name, None)
            if ply_file:
                stats = analyze_sweep_stage(
                    ply_file, simplify_target=None, output_dir=raw_folder, prefix=mesh_name, tau=tau
                )
                sweep_results.append(stats)
                raw_verts = stats["vertices"]

    # 2. Simplification targets
    active_targets = [t for t in simplify_targets if raw_verts is None or t < raw_verts]

    for target in active_targets:
        run_folder = out_root / f"{mesh_name}_{target}"
        success = run_qmat_cli(
            cli_exe=cli_exe,
            input_mesh=input_mesh,
            simplify_target=target,
            output_prefix=mesh_name,
            output_dir=run_folder,
            k_factor=k_factor,
            skip_existing=skip_existing
        )
        if not success:
            continue

        ply_file = find_generated_ply(run_folder, mesh_name, target)
        if ply_file:
            stats = analyze_sweep_stage(
                ply_file, simplify_target=target, output_dir=run_folder, prefix=mesh_name, tau=tau
            )
            sweep_results.append(stats)

    if not sweep_results:
        return {"model": mesh_name, "status": "FAILED", "results": []}

    optimal = find_optimal_simplification(sweep_results)
    print_comparison_table(mesh_name, sweep_results, optimal)

    # Export master optimal clean PLY in out_root
    if optimal and optimal.get("file_path"):
        opt_medial = load_medial_mesh(optimal["file_path"])
        opt_analyzer = SpikeAnalyzer(opt_medial, default_tau=tau)
        master_opt_ply = out_root / f"{mesh_name}_optimal_clean.ply"
        export_ply_with_fixed_normals(
            centers=opt_medial.centers,
            radii=opt_medial.radii,
            faces=opt_analyzer.clean_faces,
            output_path=master_opt_ply
        )
        print(f"[Master Clean PLY Saved] -> {master_opt_ply.resolve()} (face normals fixed)")

    # Save per-model reports
    model_json = out_root / f"{mesh_name}_spike_sweep_report.json"
    model_csv = out_root / f"{mesh_name}_spike_sweep_report.csv"
    with open(model_json, "w", encoding="utf-8") as f:
        json.dump(sweep_results, f, indent=2)
    with open(model_csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(sweep_results[0].keys()))
        writer.writeheader()
        writer.writerows(sweep_results)

    return {
        "model": mesh_name,
        "input_path": str(input_mesh),
        "raw_vertices": raw_verts,
        "optimal_target": optimal["target_simplify"] if optimal else None,
        "optimal_vertices": optimal["vertices"] if optimal else None,
        "optimal_spike_edge_pct": optimal["spike_edge_pct"] if optimal else None,
        "optimal_clean_face_pct": optimal["clean_face_pct"] if optimal else None,
        "optimal_mean_gamma": optimal["mean_gamma"] if optimal else None,
        "stages_tested": len(sweep_results),
        "results": sweep_results
    }


# ─────────────────────────────────────────────────────────────────────────────
# Batch Processing Driver
# ─────────────────────────────────────────────────────────────────────────────

def run_batch(
    target_path: Path,
    cli_exe: Path,
    out_root: Path,
    simplify_targets: List[int],
    tau: float = 0.025,
    k_factor: float = 0.00001,
    include_raw: bool = True,
    skip_existing: bool = False
):
    """Processes one file or all .off / .obj files in a directory."""
    if target_path.is_file():
        files_to_process = [target_path]
    elif target_path.is_dir():
        files_to_process = sorted(list(target_path.glob("*.off")) + list(target_path.glob("*.obj")))
        if not files_to_process:
            print(f"Error: No .off or .obj files found in directory: {target_path}", file=sys.stderr)
            sys.exit(1)
    else:
        print(f"Error: Path '{target_path}' does not exist.", file=sys.stderr)
        sys.exit(1)

    print(f"================================================================")
    print(f" Q-MAT BATCH SIMPLIFICATION & SPIKE OPTIMIZER")
    print(f" Models to process: {len(files_to_process)}")
    print(f" Simplification Targets: {len(simplify_targets)} steps ({simplify_targets[0]} -> {simplify_targets[-1]})")
    print(f" Stability Threshold tau: {tau}")
    print(f" Output Directory:  {out_root}")
    print(f" Skip Existing:     {skip_existing}")
    print(f" Normal Fixing:     ENABLED (consistent winding + nx, ny, nz)")
    print(f"================================================================")

    global_summaries = []
    total_start = time.time()

    for idx, mesh_file in enumerate(files_to_process, 1):
        print(f"\n[{idx}/{len(files_to_process)}] Processing Model: {mesh_file.name}...")
        summary = process_single_model(
            input_mesh=mesh_file,
            cli_exe=cli_exe,
            out_root=out_root,
            simplify_targets=simplify_targets,
            tau=tau,
            k_factor=k_factor,
            include_raw=include_raw,
            skip_existing=skip_existing
        )
        global_summaries.append(summary)

    total_time = time.time() - total_start

    # Global cross-model summary table
    if len(files_to_process) > 1:
        print("\n" + "=" * 115)
        print(" " * 35 + "GLOBAL CROSS-MODEL OPTIMAL SIMPLIFICATION SUMMARY")
        print("=" * 115)
        header = f"{'Model':<18} | {'Raw Verts':<10} | {'Optimal Target':<16} | {'Final Verts':<12} | {'Spike (%)':<10} | {'Clean Faces (%)':<15} | {'Mean Gamma':<10}"
        print(header)
        print("-" * 115)

        for s in global_summaries:
            if s.get("status") == "FAILED":
                print(f"{s['model']:<18} | FAILED")
                continue
            r_v = f"{s['raw_vertices']:,}" if s['raw_vertices'] else "N/A"
            f_v = f"{s['optimal_vertices']:,}" if s['optimal_vertices'] else "N/A"
            spk_pct = f"{s['optimal_spike_edge_pct']:.2f}%" if s['optimal_spike_edge_pct'] is not None else "N/A"
            cln_pct = f"{s['optimal_clean_face_pct']:.2f}%" if s['optimal_clean_face_pct'] is not None else "N/A"
            gam = f"{s['optimal_mean_gamma']:.4f}" if s['optimal_mean_gamma'] is not None else "N/A"
            row = f"{s['model']:<18} | {r_v:<10} | {str(s['optimal_target']):<16} | {f_v:<12} | {spk_pct:<10} | {cln_pct:<15} | {gam:<10}"
            print(row)

        print("=" * 115)
        print(f"Total Batch Time: {total_time:.2f}s across {len(files_to_process)} models.\n")

        # Save global master report
        master_csv = out_root / "all_models_optimal_simplification_report.csv"
        master_json = out_root / "all_models_optimal_simplification_report.json"
        
        flat_summaries = []
        for s in global_summaries:
            flat_summaries.append({
                "model": s.get("model"),
                "raw_vertices": s.get("raw_vertices"),
                "optimal_target": s.get("optimal_target"),
                "optimal_vertices": s.get("optimal_vertices"),
                "optimal_spike_edge_pct": s.get("optimal_spike_edge_pct"),
                "optimal_clean_face_pct": s.get("optimal_clean_face_pct"),
                "optimal_mean_gamma": s.get("optimal_mean_gamma"),
                "stages_tested": s.get("stages_tested")
            })

        with open(master_json, "w", encoding="utf-8") as f:
            json.dump(flat_summaries, f, indent=2)

        with open(master_csv, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(flat_summaries[0].keys()))
            writer.writeheader()
            writer.writerows(flat_summaries)

        print(f"[Master Reports Saved]")
        print(f"  JSON: {master_json}")
        print(f"  CSV:  {master_csv}")


# ─────────────────────────────────────────────────────────────────────────────
# CLI Entry Point
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Run Q-MAT CLI across models with interval simplification steps and search for optimal spike-free targets."
    )
    parser.add_argument(
        "input",
        type=str,
        nargs="?",
        default=r"C:\Users\alirz\Projects\Graphics\Neural QMAT\Data\smooth",
        help="Path to an input 3D mesh (.off/.obj) OR directory containing meshes (default: smooth dataset)."
    )
    parser.add_argument(
        "--cli",
        type=str,
        default=r"D:\projects\graphics\QMAT_CLI\build\Release\qmat_cli.exe",
        help="Path to qmat_cli.exe executable."
    )
    parser.add_argument(
        "--out",
        type=str,
        default=r"D:\projects\graphics\QMAT_CLI\output",
        help="Root directory where per-run folders (<mesh>_<count>) will be stored."
    )
    parser.add_argument(
        "--simplify",
        type=str,
        nargs="+",
        default=["30000:-1000:5000;"],
        help="Interval range or list of counts, e.g. '30000:-1000:5000;' or '30000 20000 10000'."
    )
    parser.add_argument(
        "--tau",
        type=float,
        default=0.025,
        help="Spike stability threshold tau (default: 0.025)."
    )
    parser.add_argument(
        "--k",
        type=float,
        default=0.00001,
        help="K factor for Q-MAT slab initialization (default: 0.00001)."
    )
    parser.add_argument(
        "--skip-raw",
        action="store_true",
        help="Skip computing the raw unsimplified Voronoi baseline."
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip executing qmat_cli if output .ply already exists in target folder."
    )

    args = parser.parse_args()

    target_path = Path(args.input)
    cli_exe = Path(args.cli)
    out_root = Path(args.out)

    simplify_targets = parse_simplify_spec(args.simplify)
    if not simplify_targets:
        print("Error: No valid simplification targets parsed.", file=sys.stderr)
        sys.exit(1)

    if not cli_exe.exists():
        print(f"Error: QMAT CLI executable '{cli_exe}' does not exist.", file=sys.stderr)
        sys.exit(1)

    run_batch(
        target_path=target_path,
        cli_exe=cli_exe,
        out_root=out_root,
        simplify_targets=simplify_targets,
        tau=args.tau,
        k_factor=args.k,
        include_raw=not args.skip_raw,
        skip_existing=args.skip_existing
    )


if __name__ == "__main__":
    main()
