#!/usr/bin/env python3
"""
Structural MAT Simplification Sweep, Spike Optimizer, and Normal Fixer.

This script:
1. Executes the Structural MAT headless binary (/home/alireza/Projects/structural-mat/build-headless/structural_mat) via WSL.
2. Accepts single meshes (.obj, .off, .ply) or entire directories of models.
3. Supports interval target syntax (e.g. '500:-50:100' or single values like '140').
4. Configures parameters such as --samples (e.g. 50000, 80000), --w-triangle, --w-stable-ratio, --cad/--organic, --sigma.
5. Isolates each run into: <out_root>/<mesh_name>_<target_vertices>/
6. Computes exact sphere radii for medial vertices by querying distances to the normalized surface mesh.
7. Evaluates stability ratios and detects spike branches via 'detect_and_visualize_spikes.py'.
8. Automatically applies 'fix_face_normals' to correct face winding order and computes (nx, ny, nz) vertex normals.
9. Exports clean, spike-removed meshes (*_clean.ply) and full CSV/JSON reports.

Usage:
    # Single target test:
    & "C:\\ProgramData\\anaconda3\\python.exe" structural_mat_search.py "\\\\wsl.localhost\\Ubuntu\\home\\alireza\\Projects\\structural-mat\\data\\chair.obj" --target-vertices 140 --samples 80000

    # Range sweep:
    & "C:\\ProgramData\\anaconda3\\python.exe" structural_mat_search.py "\\\\wsl.localhost\\Ubuntu\\home\\alireza\\Projects\\structural-mat\\data\\chair.obj" --target-vertices "300:-50:100" --samples 80000
"""

import os
import sys
import subprocess
import argparse
import time
import json
import csv
from pathlib import Path
from typing import List, Dict, Any, Optional, Tuple

import numpy as np

# Ensure local modules can be imported
current_dir = Path(__file__).resolve().parent
sys.path.insert(0, str(current_dir))

# Also search experiments scripts dir
exp_scripts = current_dir / "experiments" / "spike_experiments" / "scripts"
if exp_scripts.exists():
    sys.path.insert(0, str(exp_scripts))

try:
    from detect_and_visualize_spikes import MedialMesh, SpikeAnalyzer, fix_face_normals
except ImportError as e:
    print(f"Error importing from detect_and_visualize_spikes.py: {e}", file=sys.stderr)
    sys.exit(1)


# -----------------------------------------------------------------------------
# Path and WSL Helpers
# -----------------------------------------------------------------------------

def win_to_wsl_path(path: str | Path) -> str:
    """Converts a Windows path or UNC path to a WSL Ubuntu path."""
    p_str = str(path).replace('\\', '/')
    
    # Check if already a WSL UNC path: //wsl.localhost/Ubuntu/... or //wsl$/Ubuntu/...
    if p_str.startswith('//wsl.localhost/Ubuntu') or p_str.startswith('//wsl$/Ubuntu'):
        wsl_path = p_str.split('/Ubuntu', 1)[1]
        return wsl_path
    
    # Check standard Windows drive: C:/... or D:/...
    if len(p_str) >= 2 and p_str[1] == ':':
        drive = p_str[0].lower()
        rest = p_str[2:]
        return f"/mnt/{drive}{rest}"
    
    return p_str


def wsl_to_win_path(path: str) -> Path:
    """Converts a WSL Linux path to a Windows UNC / drive path."""
    p = path.replace('\\', '/')
    if p.startswith('/mnt/'):
        parts = p[5:].split('/', 1)
        drive = parts[0].upper()
        rest = parts[1] if len(parts) > 1 else ''
        return Path(f"{drive}:/{rest}")
    elif p.startswith('/home/'):
        return Path(f"//wsl.localhost/Ubuntu{p}")
    elif p.startswith('/'):
        return Path(f"//wsl.localhost/Ubuntu{p}")
    return Path(path)


# -----------------------------------------------------------------------------
# Range Parser
# -----------------------------------------------------------------------------

def parse_target_spec(specs: List[str]) -> List[int]:
    """
    Parses simplify / target vertex specs:
    - Single numbers: "140", "5000"
    - Ranges: "500:-50:100", "100:50:500", "5000:-500:500;"
    Returns a sorted unique list of integers (descending).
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
                    step = -50 if start > end else 50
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


# -----------------------------------------------------------------------------
# OBJ / PLY Loaders and Exporters
# -----------------------------------------------------------------------------

def load_obj_medial(filepath: str | Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Loads vertices, triangle faces, and line edges from a Structural MAT OBJ file."""
    vertices = []
    faces = []
    lines = []

    with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            parts = line.strip().split()
            if not parts:
                continue
            tag = parts[0]
            if tag == 'v' and len(parts) >= 4:
                vertices.append([float(parts[1]), float(parts[2]), float(parts[3])])
            elif tag == 'f' and len(parts) >= 4:
                # 1-indexed to 0-indexed
                f_idx = [int(x.split('/')[0]) - 1 for x in parts[1:4]]
                faces.append(f_idx)
            elif tag == 'l' and len(parts) >= 3:
                l_idx = [int(parts[1]) - 1, int(parts[2]) - 1]
                lines.append(l_idx)

    v_arr = np.array(vertices, dtype=np.float64) if vertices else np.empty((0, 3), dtype=np.float64)
    f_arr = np.array(faces, dtype=np.int64) if faces else np.empty((0, 3), dtype=np.int64)
    l_arr = np.array(lines, dtype=np.int64) if lines else np.empty((0, 2), dtype=np.int64)
    return v_arr, f_arr, l_arr


def compute_normalized_surface_and_radii(surface_path: Path, medial_vertices: np.ndarray) -> Tuple[np.ndarray, float]:
    """
    Normalizes the input surface mesh using the exact Structural MAT normalization formula:
      center = (min_coords + max_coords) / 2.0
      scale_factor = 1.0 / max(max_coords - min_coords)
      V_norm = (V - center) * scale_factor
    Then computes the shortest distance from each medial vertex to the surface (which equals sphere radius r_i).
    """
    import trimesh
    surf = trimesh.load_mesh(str(surface_path), process=False)
    V_surf = np.array(surf.vertices, dtype=np.float64)
    
    min_coords = V_surf.min(axis=0)
    max_coords = V_surf.max(axis=0)
    center = (min_coords + max_coords) / 2.0
    extents = max_coords - min_coords
    largest_dim = np.max(extents)
    scale_factor = 1.0 / largest_dim if largest_dim > 1e-9 else 1.0

    surf_norm = surf.copy()
    surf_norm.vertices = (V_surf - center) * scale_factor

    if len(medial_vertices) == 0:
        return np.empty(0, dtype=np.float64), scale_factor

    # Query nearest point distance on normalized surface
    _, distances, _ = surf_norm.nearest.on_surface(medial_vertices)
    return distances, scale_factor


def export_ply_with_fixed_normals(
    centers: np.ndarray,
    radii: np.ndarray,
    faces: np.ndarray,
    edges: Optional[np.ndarray],
    filepath: Path,
    orient_outward: bool = True
) -> Dict[str, Any]:
    """
    Exports a medial mesh to PLY format ensuring:
    1. Consistent face vertex winding order via fix_face_normals.
    2. Outward pointing face normals on closed components.
    3. Area-weighted vertex unit normals (nx, ny, nz) in the vertex header.
    4. Sphere radius property included.
    """
    from plyfile import PlyData, PlyElement

    n_verts = len(centers)
    n_faces = len(faces)

    if n_faces > 0:
        fixed_faces, face_normals, vertex_normals = fix_face_normals(
            centers,
            faces,
            orient_outward=orient_outward
        )
    else:
        fixed_faces = np.empty((0, 3), dtype=np.int64)
        face_normals = np.empty((0, 3), dtype=np.float64)
        vertex_normals = np.zeros((n_verts, 3), dtype=np.float64)

    # Build vertex structured array
    v_types = [
        ('x', 'f4'), ('y', 'f4'), ('z', 'f4'),
        ('radius', 'f4'),
        ('nx', 'f4'), ('ny', 'f4'), ('nz', 'f4')
    ]
    v_data = np.zeros(n_verts, dtype=v_types)
    v_data['x'] = centers[:, 0].astype(np.float32)
    v_data['y'] = centers[:, 1].astype(np.float32)
    v_data['z'] = centers[:, 2].astype(np.float32)
    v_data['radius'] = radii.astype(np.float32)
    v_data['nx'] = vertex_normals[:, 0].astype(np.float32)
    v_data['ny'] = vertex_normals[:, 1].astype(np.float32)
    v_data['nz'] = vertex_normals[:, 2].astype(np.float32)
    vert_elem = PlyElement.describe(v_data, 'vertex')

    elements = [vert_elem]

    # Face element
    if len(fixed_faces) > 0:
        f_types = [('vertex_indices', 'i4', (3,))]
        f_data = np.zeros(len(fixed_faces), dtype=f_types)
        f_data['vertex_indices'] = fixed_faces.astype(np.int32)
        face_elem = PlyElement.describe(f_data, 'face')
        elements.append(face_elem)

    # Edge element
    if edges is not None and len(edges) > 0:
        e_types = [('vertex1', 'i4'), ('vertex2', 'i4')]
        e_data = np.zeros(len(edges), dtype=e_types)
        e_data['vertex1'] = edges[:, 0].astype(np.int32)
        e_data['vertex2'] = edges[:, 1].astype(np.int32)
        edge_elem = PlyElement.describe(e_data, 'edge')
        elements.append(edge_elem)

    filepath.parent.mkdir(parents=True, exist_ok=True)
    PlyData(elements, text=True, comments=['Structural MAT fixed normals and radius']).write(str(filepath))

    return {
        'num_vertices': n_verts,
        'num_faces': len(fixed_faces),
        'num_edges': len(edges) if edges is not None else 0,
        'has_vertex_normals': True,
        'has_radius': True,
        'output_path': str(filepath)
    }


# -----------------------------------------------------------------------------
# Structural MAT Execution Runner
# -----------------------------------------------------------------------------

class StructuralMatRunner:
    def __init__(
        self,
        binary_wsl_path: str = "/home/alireza/Projects/structural-mat/build-headless/structural_mat",
        samples: int = 50000,
        w_triangle: float = 5e-06,
        w_stable_ratio: float = 0.025,
        use_blue_noise: bool = True,
        is_cad: bool = True,
        sigma: float = 45.0,
        preserve_boundary: bool = True
    ):
        self.binary_wsl_path = binary_wsl_path
        self.samples = samples
        self.w_triangle = w_triangle
        self.w_stable_ratio = w_stable_ratio
        self.use_blue_noise = use_blue_noise
        self.is_cad = is_cad
        self.sigma = sigma
        self.preserve_boundary = preserve_boundary

    def run_single(
        self,
        input_mesh_win: Path,
        target_vertices: int,
        out_dir_win: Path,
        skip_existing: bool = False
    ) -> Dict[str, Any]:
        """Runs structural_mat for a given model and target vertex count."""
        mesh_name = input_mesh_win.stem
        out_dir_win.mkdir(parents=True, exist_ok=True)

        out_obj_win = out_dir_win / f"{mesh_name}_{target_vertices}.obj"
        init_ply_win = out_dir_win / f"{mesh_name}_initial.ply"

        wsl_input = win_to_wsl_path(input_mesh_win)
        wsl_out_obj = win_to_wsl_path(out_obj_win)
        wsl_init_ply = win_to_wsl_path(init_ply_win)

        result_info = {
            'mesh_name': mesh_name,
            'input_path': str(input_mesh_win),
            'target_vertices': target_vertices,
            'output_dir': str(out_dir_win),
            'output_obj': str(out_obj_win),
            'status': 'UNKNOWN',
            'elapsed_sec': 0.0
        }

        if skip_existing and out_obj_win.exists() and out_obj_win.stat().st_size > 50:
            print(f"  [SKIP] Output already exists: {out_obj_win.name}")
            result_info['status'] = 'CACHED'
            return result_info

        # Build WSL Command argument list
        wsl_args = [
            "wsl.exe", "-d", "Ubuntu", "-e",
            self.binary_wsl_path,
            "--input", wsl_input,
            "--output", wsl_out_obj,
            "--target-vertices", str(target_vertices),
            "--samples", str(self.samples),
            "--w-triangle", str(self.w_triangle),
            "--w-stable-ratio", str(self.w_stable_ratio),
            "--sigma", str(self.sigma),
            "--export-initial", wsl_init_ply
        ]
        if self.use_blue_noise:
            wsl_args.append("--blue-noise")
        else:
            wsl_args.append("--no-blue-noise")

        if self.is_cad:
            wsl_args.append("--cad")
        else:
            wsl_args.append("--organic")

        if not self.preserve_boundary:
            wsl_args.append("--no-boundary-preserve")
        
        print(f"  [EXEC] Running structural_mat (target: {target_vertices} verts, samples: {self.samples})...")
        t0 = time.time()
        try:
            res = subprocess.run(
                wsl_args,
                capture_output=True,
                text=True,
                timeout=900
            )
            elapsed = time.time() - t0
            result_info['elapsed_sec'] = round(elapsed, 2)

            log_file = out_dir_win / "structural_mat_exec.log"
            log_file.write_text(f"STDOUT:\n{res.stdout}\n\nSTDERR:\n{res.stderr}\n", encoding='utf-8')

            if res.returncode == 0 and out_obj_win.exists():
                print(f"  [OK] Completed in {elapsed:.2f}s -> {out_obj_win.name}")
                result_info['status'] = 'SUCCESS'
            else:
                print(f"  [ERROR] Execution failed with return code {res.returncode}", file=sys.stderr)
                result_info['status'] = f'FAILED (code {res.returncode})'
        except subprocess.TimeoutExpired:
            print(f"  [TIMEOUT] structural_mat timed out after 600s", file=sys.stderr)
            result_info['status'] = 'TIMEOUT'
        except Exception as e:
            print(f"  [EXCEPTION] {e}", file=sys.stderr)
            result_info['status'] = f'ERROR: {str(e)}'

        return result_info


# -----------------------------------------------------------------------------
# Analysis and Optimization Orchestrator
# -----------------------------------------------------------------------------

def analyze_and_optimize_structural_mat(
    input_mesh: Path,
    targets: List[int],
    runner: StructuralMatRunner,
    out_root: Path,
    spike_tau: float = 0.08,
    spike_k: float = 25.0,
    skip_existing: bool = False
) -> Dict[str, Any]:
    """Sweeps target vertices for a single input model and optimizes spike criteria."""
    mesh_name = input_mesh.stem
    print(f"\n{'='*75}")
    print(f"Processing Model: {mesh_name} | Targets ({len(targets)}): {targets}")
    print(f"{'='*75}")

    stage_results = []
    best_clean_stage = None
    min_spike_percentage = 100.0

    for target in targets:
        stage_dir = out_root / f"{mesh_name}_{target}"
        run_info = runner.run_single(input_mesh, target, stage_dir, skip_existing=skip_existing)
        
        obj_path = stage_dir / f"{mesh_name}_{target}.obj"
        if not obj_path.exists():
            continue

        # 1. Load OBJ
        v_mat, f_mat, l_mat = load_obj_medial(obj_path)
        if len(v_mat) == 0:
            continue

        # 2. Compute Radii via distance query to normalized surface
        radii, scale_factor = compute_normalized_surface_and_radii(input_mesh, v_mat)

        # 3. Create MedialMesh & Analyze Spikes
        medial = MedialMesh(v_mat, radii, edges=l_mat if len(l_mat) > 0 else None, faces=f_mat, name=f"{mesh_name}_{target}")
        analyzer = SpikeAnalyzer(medial, default_tau=spike_tau, default_k=spike_k)

        n_faces = medial.n_faces
        n_spike_faces = analyzer.n_faces_with_spike_edges
        spike_pct = (n_spike_faces / n_faces * 100.0) if n_faces > 0 else 0.0

        # 4. Export Fixed PLY (Full mesh with vertex winding fixed and normals)
        full_ply_path = stage_dir / f"{mesh_name}_{target}_full.ply"
        export_ply_with_fixed_normals(
            centers=medial.centers,
            radii=medial.radii,
            faces=medial.faces,
            edges=medial.edges,
            filepath=full_ply_path,
            orient_outward=True
        )

        # 5. Export Clean Mesh PLY (Spike faces removed, normals fixed)
        clean_ply_path = stage_dir / f"{mesh_name}_{target}_clean.ply"
        clean_export_info = export_ply_with_fixed_normals(
            centers=medial.centers,
            radii=medial.radii,
            faces=analyzer.clean_faces,
            edges=medial.edges,
            filepath=clean_ply_path,
            orient_outward=True
        )

        stage_data = {
            'target_vertices': target,
            'actual_vertices': medial.n_verts,
            'actual_faces': medial.n_faces,
            'actual_edges': medial.n_edges,
            'spike_edges': analyzer.n_spike_edges,
            'spike_faces': n_spike_faces,
            'clean_faces': len(analyzer.clean_faces),
            'spike_face_percentage': round(spike_pct, 2),
            'full_ply': str(full_ply_path),
            'clean_ply': str(clean_ply_path),
            'elapsed_sec': run_info.get('elapsed_sec', 0.0)
        }
        stage_results.append(stage_data)

        print(f"  -> Target: {target:5d} | Verts: {medial.n_verts:5d} | Faces: {medial.n_faces:5d} | "
              f"Spikes: {analyzer.n_spike_edges:4d} edges, {n_spike_faces:4d} faces ({spike_pct:5.2f}%)")

        if spike_pct < min_spike_percentage:
            min_spike_percentage = spike_pct
            best_clean_stage = stage_data

    # Write per-model CSV & JSON summary
    report_csv = out_root / f"{mesh_name}_sweep_report.csv"
    with open(report_csv, 'w', newline='', encoding='utf-8') as f:
        fieldnames = ['target_vertices', 'actual_vertices', 'actual_faces', 'actual_edges',
                      'spike_edges', 'spike_faces', 'clean_faces', 'spike_face_percentage',
                      'elapsed_sec', 'full_ply', 'clean_ply']
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(stage_results)

    report_json = out_root / f"{mesh_name}_sweep_report.json"
    with open(report_json, 'w', encoding='utf-8') as f:
        json.dump({
            'mesh_name': mesh_name,
            'input_mesh': str(input_mesh),
            'spike_tau': spike_tau,
            'spike_k': spike_k,
            'best_clean_stage': best_clean_stage,
            'stages': stage_results
        }, f, indent=2)

    return {
        'mesh_name': mesh_name,
        'input_mesh': str(input_mesh),
        'best_stage': best_clean_stage,
        'stages': stage_results
    }


# -----------------------------------------------------------------------------
# Main CLI Entry Point
# -----------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Structural MAT Simplification Sweep, Spike Optimizer, and Normal Fixer."
    )
    parser.add_argument(
        "input",
        type=str,
        help="Input mesh file (.obj, .off, .ply) or directory containing surface meshes."
    )
    parser.add_argument(
        "--target-vertices", "--simplify",
        type=str,
        nargs="+",
        default=["140"],
        help="Target vertex counts or range specs (e.g. '140', '500:-50:100', '30000:-1000:5000;')."
    )
    parser.add_argument(
        "--samples",
        type=int,
        default=50000,
        help="Number of surface samples for Voronoi generation (default: 50000, or 80000)."
    )
    parser.add_argument(
        "--w-triangle",
        type=float,
        default=5e-06,
        help="Quality weight w1 (default: 5e-06)."
    )
    parser.add_argument(
        "--w-stable-ratio",
        type=float,
        default=0.025,
        help="Stability ratio weight (default: 0.025)."
    )
    parser.add_argument(
        "--sigma",
        type=float,
        default=45.0,
        help="Feature angle threshold in degrees (default: 45)."
    )
    parser.add_argument(
        "--organic",
        action="store_true",
        help="Treat input as organic model instead of CAD."
    )
    parser.add_argument(
        "--no-blue-noise",
        action="store_true",
        help="Disable blue-noise sampling."
    )
    parser.add_argument(
        "--no-boundary-preserve",
        action="store_true",
        help="Disable boundary feature preservation."
    )
    parser.add_argument(
        "--out",
        type=str,
        default="experiments/structural_mat_experiments/results",
        help="Root output directory for results (default: experiments/structural_mat_experiments/results)."
    )
    parser.add_argument(
        "--tau",
        type=float,
        default=0.08,
        help="Stability ratio spike threshold tau (default: 0.08)."
    )
    parser.add_argument(
        "--k",
        type=float,
        default=25.0,
        help="Sigmoid sharpness factor k (default: 25.0)."
    )
    parser.add_argument(
        "--binary",
        type=str,
        default="/home/alireza/Projects/structural-mat/build-headless/structural_mat",
        help="WSL path to structural_mat executable."
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip re-executing structural_mat if output already exists."
    )

    args = parser.parse_args()

    # Parse targets
    targets = parse_target_spec(args.target_vertices)
    if not targets:
        print("Error: No valid target vertex count specified.", file=sys.stderr)
        sys.exit(1)

    out_root = Path(args.out).resolve()
    out_root.mkdir(parents=True, exist_ok=True)

    input_path = Path(args.input)
    if not input_path.exists():
        # Try checking WSL UNC
        input_path = wsl_to_win_path(args.input)
        if not input_path.exists():
            print(f"Error: Input path not found: {args.input}", file=sys.stderr)
            sys.exit(1)

    runner = StructuralMatRunner(
        binary_wsl_path=args.binary,
        samples=args.samples,
        w_triangle=args.w_triangle,
        w_stable_ratio=args.w_stable_ratio,
        use_blue_noise=not args.no_blue_noise,
        is_cad=not args.organic,
        sigma=args.sigma,
        preserve_boundary=not args.no_boundary_preserve
    )

    # Collect files to process
    if input_path.is_file():
        mesh_files = [input_path]
    else:
        mesh_files = sorted([
            p for p in input_path.iterdir()
            if p.suffix.lower() in ['.obj', '.off', '.ply', '.stl']
        ])

    print(f"Found {len(mesh_files)} mesh(es) to process.")
    all_model_summaries = []

    for mesh_file in mesh_files:
        model_res = analyze_and_optimize_structural_mat(
            input_mesh=mesh_file,
            targets=targets,
            runner=runner,
            out_root=out_root,
            spike_tau=args.tau,
            spike_k=args.k,
            skip_existing=args.skip_existing
        )
        all_model_summaries.append(model_res)

    # Write Master Cross-Model Report
    master_csv = out_root / "all_models_structural_mat_report.csv"
    with open(master_csv, 'w', newline='', encoding='utf-8') as f:
        fieldnames = ['mesh_name', 'best_target_vertices', 'actual_vertices', 'actual_faces',
                      'spike_faces', 'spike_face_percentage', 'full_ply', 'clean_ply']
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for res in all_model_summaries:
            best = res.get('best_stage')
            if best:
                writer.writerow({
                    'mesh_name': res['mesh_name'],
                    'best_target_vertices': best['target_vertices'],
                    'actual_vertices': best['actual_vertices'],
                    'actual_faces': best['actual_faces'],
                    'spike_faces': best['spike_faces'],
                    'spike_face_percentage': best['spike_face_percentage'],
                    'full_ply': best['full_ply'],
                    'clean_ply': best['clean_ply']
                })

    print(f"\nAll sweeps complete! Results saved to: {out_root}")
    print(f"Master summary report: {master_csv}")


if __name__ == "__main__":
    main()
