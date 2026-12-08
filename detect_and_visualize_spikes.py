#!/usr/bin/env python3
"""
Medial Mesh Spike Branch Detection, Analysis, and Polyscope Visualization.

Based on formulations from:
- Q-MAT: Computing Medial Axis Transform by Quadratic Error Minimization (Li et al., ACM TOG)
- Structural MAT: Clean and Scalable Medial Axis Simplification (Wang et al., ACM TOG 2026)

Key Metrics:
- Stability Ratio: Gamma_ij = 1 - (|r_i - r_j| / ||c_i - c_j||) in [0, 1]
- Pure Spike: Gamma_ij -> 0.0 (smaller sphere internally tangent to larger sphere)
- Stable Edge: Gamma_ij -> 1.0 (equal radii / structural symmetry)
- Sigmoid Weight: Psi(x) = 1 / (1 + exp(-k * (x - tau)))

Features:
- Reads .ply and .ma medial meshes.
- Classifies spike edges, spike vertices, and spike faces.
- Interactive Polyscope GUI with live threshold slider.
- Face color quantity: highlights faces containing spike edges (Red) vs non-spike faces (Blue).
- Interactive Checkbox to remove/hide spike faces and switch between Clean and Original mesh!
- fix_face_normals: Fixes and unifies vertex winding order so all face normals are consistently oriented outward.
- Export clean filtered mesh to .ply file with corrected face normals and vertex normals (nx, ny, nz).

Usage:
    & "C:\\ProgramData\\anaconda3\\python.exe" detect_and_visualize_spikes.py "D:\\projects\\graphics\\QMAT_CLI\\output\\bear\\bear___v_30000.ply"
"""

import os
import sys
import argparse
import numpy as np
from pathlib import Path
from collections import defaultdict, deque
import networkx as nx

try:
    import polyscope as ps
    import polyscope.imgui as psim
except ImportError:
    print("Error: 'polyscope' is not installed in the active environment.", file=sys.stderr)
    print("Please run this script using your conda environment:", file=sys.stderr)
    print("  & 'C:\\ProgramData\\anaconda3\\python.exe' detect_and_visualize_spikes.py <mesh_file>", file=sys.stderr)
    sys.exit(1)


# ─────────────────────────────────────────────────────────────────────────────
# 1. Medial Mesh Data Structure & Loaders
# ─────────────────────────────────────────────────────────────────────────────

class MedialMesh:
    """Represents a 3D Medial Axis Transform (MAT) mesh with sphere centers, radii, edges, and faces."""
    def __init__(self, centers: np.ndarray, radii: np.ndarray, edges: np.ndarray = None, faces: np.ndarray = None, name: str = "medial_mesh"):
        self.name = name
        self.centers = np.ascontiguousarray(centers, dtype=np.float64)  # (N, 3)
        self.radii = np.ascontiguousarray(radii, dtype=np.float64)      # (N,)
        self.n_verts = len(self.centers)

        # Process faces
        if faces is not None and len(faces) > 0:
            self.faces = np.ascontiguousarray(faces, dtype=np.int64)
        else:
            self.faces = np.empty((0, 3), dtype=np.int64)

        # Process / extract edges
        if edges is not None and len(edges) > 0:
            self.edges = np.ascontiguousarray(edges, dtype=np.int64)
        else:
            self.edges = self._extract_unique_edges_from_faces()

        self.n_edges = len(self.edges)
        self.n_faces = len(self.faces)

        # Build edge to index map
        self.edge_to_idx = {tuple(sorted((int(u), int(v)))): i for i, (u, v) in enumerate(self.edges)}

        # Precompute face edges indices: (F, 3)
        if self.n_faces > 0:
            face_edge_idxs = []
            for f in self.faces:
                e1 = tuple(sorted((int(f[0]), int(f[1]))))
                e2 = tuple(sorted((int(f[1]), int(f[2]))))
                e3 = tuple(sorted((int(f[2]), int(f[0]))))
                face_edge_idxs.append([
                    self.edge_to_idx.get(e1, -1),
                    self.edge_to_idx.get(e2, -1),
                    self.edge_to_idx.get(e3, -1)
                ])
            self.face_edge_indices = np.array(face_edge_idxs, dtype=np.int64)
        else:
            self.face_edge_indices = np.empty((0, 3), dtype=np.int64)

        # Topology analysis (edge-to-face count, boundaries, non-manifold edges)
        self._analyze_topology()

        # Precompute edge lengths and stability ratios
        self._compute_edge_metrics()

    def _extract_unique_edges_from_faces(self) -> np.ndarray:
        """Extracts unique undirected edges from triangle faces."""
        if len(self.faces) == 0:
            return np.empty((0, 2), dtype=np.int64)
        
        edges_set = set()
        for f in self.faces:
            n = len(f)
            for i in range(n):
                u, v = int(f[i]), int(f[(i + 1) % n])
                if u != v:
                    edges_set.add(tuple(sorted((u, v))))
        return np.array(list(edges_set), dtype=np.int64)

    def _analyze_topology(self):
        """Analyzes edge-to-face incidence to find boundary, interior, and non-manifold edges."""
        self.edge_face_counts = np.zeros(self.n_edges, dtype=np.int32)
        if self.n_faces == 0 or self.n_edges == 0:
            self.is_boundary_edge = np.ones(self.n_edges, dtype=bool)
            self.is_non_manifold_edge = np.zeros(self.n_edges, dtype=bool)
            return

        counts = defaultdict(int)
        for f in self.faces:
            n = len(f)
            for i in range(n):
                e = tuple(sorted((int(f[i]), int(f[(i + 1) % n]))))
                counts[e] += 1

        for e, idx in self.edge_to_idx.items():
            self.edge_face_counts[idx] = counts.get(e, 0)

        self.is_boundary_edge = (self.edge_face_counts == 1) | (self.edge_face_counts == 0)
        self.is_non_manifold_edge = (self.edge_face_counts > 2)

    def _compute_edge_metrics(self):
        """Computes Euclidean lengths and Q-MAT / Structural MAT stability ratios."""
        if self.n_edges == 0:
            self.edge_lengths = np.empty(0, dtype=np.float64)
            self.stability_ratios = np.empty(0, dtype=np.float64)
            self.difference_distances = np.empty(0, dtype=np.float64)
            return

        v1 = self.edges[:, 0]
        v2 = self.edges[:, 1]

        c1 = self.centers[v1]
        c2 = self.centers[v2]
        r1 = self.radii[v1]
        r2 = self.radii[v2]

        # Euclidean distance between centers ||c1 - c2||
        diff_c = c1 - c2
        dist_c = np.linalg.norm(diff_c, axis=1)
        self.edge_lengths = dist_c

        # Radius difference |r1 - r2|
        diff_r = np.abs(r1 - r2)

        # Difference distance dh(m1, m2) = ||c1 - c2|| - |r1 - r2|
        self.difference_distances = dist_c - diff_r

        # Stability Ratio: Gamma = 1 - (|r1 - r2| / ||c1 - c2||)
        eps = 1e-12
        ratios = 1.0 - (diff_r / np.maximum(dist_c, eps))
        coincident = dist_c < eps
        ratios[coincident & (diff_r < eps)] = 1.0
        ratios[coincident & (diff_r >= eps)] = 0.0

        # Clip to [0.0, 1.0] as defined in Q-MAT and Structural MAT
        self.stability_ratios = np.clip(ratios, 0.0, 1.0)


def load_ply_medial_mesh(filepath: str | Path) -> MedialMesh:
    """Loads a medial mesh from a .ply file, extracting coordinates and radius attributes."""
    try:
        from plyfile import PlyData
        plydata = PlyData.read(str(filepath))
        vert_elem = plydata['vertex']
        
        # Coordinates
        x = np.asarray(vert_elem['x'])
        y = np.asarray(vert_elem['y'])
        z = np.asarray(vert_elem['z'])
        centers = np.column_stack([x, y, z]).astype(np.float64)

        # Search for radius property
        prop_names = [p.name for p in vert_elem.properties]
        radius_prop_candidates = [
            'radius', 'r', 'rad', 'scalar_radius', 'radius_function',
            'quality', 'scalar', 'val', 'f_dc_0'
        ]
        
        chosen_prop = None
        for cand in radius_prop_candidates:
            if cand in prop_names:
                chosen_prop = cand
                break

        if chosen_prop:
            radii = np.asarray(vert_elem[chosen_prop]).astype(np.float64)
            print(f"Loaded radius from vertex property: '{chosen_prop}'")
        else:
            print(f"Warning: No explicit radius property found in PLY ({prop_names}). Defaulting radius to 0.01.", file=sys.stderr)
            radii = np.full(len(centers), 0.01, dtype=np.float64)

        # Load faces if present (handling triangles and polygons)
        faces = []
        if 'face' in plydata:
            face_elem = plydata['face']
            prop_names_face = [p.name for p in face_elem.properties]
            face_prop = 'vertex_indices' if 'vertex_indices' in prop_names_face else ('vertex_index' if 'vertex_index' in prop_names_face else None)
            if face_prop:
                raw_faces = face_elem[face_prop]
                for f in raw_faces:
                    f_arr = np.asarray(f, dtype=np.int64)
                    if len(f_arr) == 3:
                        faces.append(f_arr)
                    elif len(f_arr) > 3:
                        for i in range(1, len(f_arr) - 1):
                            faces.append([f_arr[0], f_arr[i], f_arr[i + 1]])

        faces = np.array(faces, dtype=np.int64) if len(faces) > 0 else None

        # Load edges if present
        edges = None
        if 'edge' in plydata:
            edge_elem = plydata['edge']
            e_props = [p.name for p in edge_elem.properties]
            if 'vertex1' in e_props and 'vertex2' in e_props:
                edges = np.column_stack([edge_elem['vertex1'], edge_elem['vertex2']]).astype(np.int64)
            elif 'v1' in e_props and 'v2' in e_props:
                edges = np.column_stack([edge_elem['v1'], edge_elem['v2']]).astype(np.int64)

        return MedialMesh(centers, radii, edges=edges, faces=faces, name=Path(filepath).stem)

    except Exception as e:
        import trimesh
        mesh = trimesh.load(str(filepath), process=False)
        centers = np.asarray(mesh.vertices, dtype=np.float64)
        faces = np.asarray(mesh.faces, dtype=np.int64) if hasattr(mesh, 'faces') else None
        
        radii = np.full(len(centers), 0.01, dtype=np.float64)
        if hasattr(mesh, 'vertex_attributes'):
            for key in ['radius', 'r', 'scalar_radius', 'quality']:
                if key in mesh.vertex_attributes:
                    radii = np.asarray(mesh.vertex_attributes[key], dtype=np.float64)
                    break
        return MedialMesh(centers, radii, faces=faces, name=Path(filepath).stem)


def load_ma_medial_mesh(filepath: str | Path) -> MedialMesh:
    """Loads a .ma file (Q-MAT format: 'v x y z r', 'e v1 v2', 'f v1 v2 v3')."""
    centers = []
    radii = []
    edges = []
    faces = []

    with open(filepath, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            tag = parts[0].lower()

            if tag == 'v' and len(parts) >= 5:
                centers.append([float(parts[1]), float(parts[2]), float(parts[3])])
                radii.append(float(parts[4]))
            elif tag == 'e' and len(parts) >= 3:
                edges.append([int(parts[1]), int(parts[2])])
            elif tag == 'f' and len(parts) >= 4:
                faces.append([int(parts[1]), int(parts[2]), int(parts[3])])

    centers = np.array(centers, dtype=np.float64) if centers else np.empty((0, 3), dtype=np.float64)
    radii = np.array(radii, dtype=np.float64) if radii else np.empty(0, dtype=np.float64)
    edges = np.array(edges, dtype=np.int64) if edges else None
    faces = np.array(faces, dtype=np.int64) if faces else None

    return MedialMesh(centers, radii, edges=edges, faces=faces, name=Path(filepath).stem)


def load_medial_mesh(filepath: str | Path) -> MedialMesh:
    """Dispatches to the appropriate loader based on file extension."""
    ext = Path(filepath).suffix.lower()
    if ext == '.ply':
        return load_ply_medial_mesh(filepath)
    elif ext == '.ma':
        return load_ma_medial_mesh(filepath)
    else:
        try:
            return load_ply_medial_mesh(filepath)
        except Exception:
            return load_ma_medial_mesh(filepath)


# ─────────────────────────────────────────────────────────────────────────────
# 2. Spike Analysis & Branch Classification
# ─────────────────────────────────────────────────────────────────────────────

class SpikeAnalyzer:
    """Analyzes stability metrics, detects spike branches, and organizes connected components."""

    def __init__(self, mesh: MedialMesh, default_tau: float = 0.025, default_k: float = 100.0):
        self.mesh = mesh
        self.tau = default_tau
        self.k = default_k
        self.recompute(self.tau, self.k)

    def recompute(self, tau: float, k: float = 100.0):
        """Recomputes spike classification, sigmoid weights, and connected branches."""
        self.tau = tau
        self.k = k

        # 1. Edge-level spike mask (Gamma <= tau)
        self.is_spike_edge = self.mesh.stability_ratios <= self.tau
        self.n_spike_edges = int(np.sum(self.is_spike_edge))

        # 2. Sigmoid weighting factor Psi(Gamma) from Structural MAT
        # Psi(x) = 1 / (1 + exp(-k * (x - tau)))
        exponent = -self.k * (self.mesh.stability_ratios - self.tau)
        exponent = np.clip(exponent, -50.0, 50.0)  # avoid numerical overflow
        self.sigmoid_weights = 1.0 / (1.0 + np.exp(exponent))

        # 3. Vertex-level stability
        self.vertex_min_stability = np.ones(self.mesh.n_verts, dtype=np.float64)
        self.vertex_spike_degree = np.zeros(self.mesh.n_verts, dtype=np.int32)
        
        if self.mesh.n_edges > 0:
            for idx, (u, v) in enumerate(self.mesh.edges):
                gamma = self.mesh.stability_ratios[idx]
                if gamma < self.vertex_min_stability[u]:
                    self.vertex_min_stability[u] = gamma
                if gamma < self.vertex_min_stability[v]:
                    self.vertex_min_stability[v] = gamma
                if self.is_spike_edge[idx]:
                    self.vertex_spike_degree[u] += 1
                    self.vertex_spike_degree[v] += 1

        self.is_spike_vertex = self.vertex_min_stability <= self.tau

        # 4. Face-level stability & Spike Edge Count per Face
        if self.mesh.n_faces > 0:
            f_e = self.mesh.face_edge_indices  # (F, 3)
            valid_mask = (f_e >= 0) & (f_e < self.mesh.n_edges)
            
            # Count spike edges in each face
            spike_edges_matrix = np.zeros_like(f_e, dtype=bool)
            spike_edges_matrix[valid_mask] = self.is_spike_edge[f_e[valid_mask]]
            self.face_spike_edge_counts = np.sum(spike_edges_matrix, axis=1)  # (F,) 0..3

            # Faces with ANY spike edge (>= 1 spike edge)
            self.face_has_spike_edge = (self.face_spike_edge_counts >= 1)
            self.n_faces_with_spike_edges = int(np.sum(self.face_has_spike_edge))

            # Faces with 2 or 3 spike edges (Major spike face)
            self.is_major_spike_face = (self.face_spike_edge_counts >= 2)

            # Mean face stability
            stability_matrix = np.ones_like(f_e, dtype=np.float64)
            stability_matrix[valid_mask] = self.mesh.stability_ratios[f_e[valid_mask]]
            self.face_stability_ratios = np.mean(stability_matrix, axis=1)

            # Face RGB colors for full mesh:
            # - Red/Coral [0.95, 0.22, 0.18] for faces WITH spike edges
            # - Cool Slate/Blue [0.35, 0.65, 0.88] for faces WITHOUT spike edges
            self.face_spike_colors = np.zeros((self.mesh.n_faces, 3), dtype=np.float64)
            self.face_spike_colors[:] = [0.35, 0.65, 0.88]
            self.face_spike_colors[self.face_has_spike_edge] = [0.95, 0.22, 0.18]

            # Clean faces subset (0 spike edges)
            self.clean_face_indices = np.where(~self.face_has_spike_edge)[0]
            self.clean_faces = self.mesh.faces[self.clean_face_indices] if len(self.clean_face_indices) > 0 else np.empty((0, 3), dtype=np.int64)

        else:
            self.face_stability_ratios = np.empty(0, dtype=np.float64)
            self.face_spike_edge_counts = np.empty(0, dtype=np.int32)
            self.face_has_spike_edge = np.empty(0, dtype=bool)
            self.is_major_spike_face = np.empty(0, dtype=bool)
            self.n_faces_with_spike_edges = 0
            self.face_spike_colors = np.empty((0, 3), dtype=np.float64)
            self.clean_face_indices = np.empty(0, dtype=np.int64)
            self.clean_faces = np.empty((0, 3), dtype=np.int64)

        # 5. Connected Spike Branch Decomposition (Graph BFS via NetworkX)
        self._decompose_spike_branches()

    def _decompose_spike_branches(self):
        """Groups contiguous spike edges into connected branch components."""
        self.spike_edge_branch_ids = np.full(self.mesh.n_edges, -1, dtype=np.int32)
        self.branch_components = []

        if self.n_spike_edges == 0:
            return

        G = nx.Graph()
        spike_edge_indices = np.where(self.is_spike_edge)[0]
        
        for e_idx in spike_edge_indices:
            u, v = self.mesh.edges[e_idx]
            G.add_edge(int(u), int(v), edge_idx=int(e_idx))

        components = list(nx.connected_components(G))
        components.sort(key=len, reverse=True)

        for comp_id, comp_nodes in enumerate(components):
            subg = G.subgraph(comp_nodes)
            comp_edge_indices = [data['edge_idx'] for _, _, data in subg.edges(data=True)]
            for e_idx in comp_edge_indices:
                self.spike_edge_branch_ids[e_idx] = comp_id
            
            self.branch_components.append({
                'id': comp_id,
                'num_nodes': len(comp_nodes),
                'num_edges': len(comp_edge_indices),
                'nodes': list(comp_nodes),
                'edge_indices': comp_edge_indices
            })


# ─────────────────────────────────────────────────────────────────────────────
# Curve Network Vertex Compacting Helper
# ─────────────────────────────────────────────────────────────────────────────

def compact_curve_network(nodes: np.ndarray, edges: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Given a global nodes array and a subset of edges, extracts ONLY the nodes that are
    actually referenced by the edges, and remaps edge indices to [0, N_used-1].
    Returns (compact_nodes, compact_edges, used_node_indices).
    """
    if len(edges) == 0 or len(nodes) == 0:
        return np.empty((0, 3), dtype=np.float64), np.empty((0, 2), dtype=np.int64), np.empty(0, dtype=np.int64)

    used_nodes, inv_indices = np.unique(edges, return_inverse=True)
    compact_nodes = nodes[used_nodes]
    compact_edges = inv_indices.reshape(edges.shape)
    return compact_nodes, compact_edges, used_nodes


# ─────────────────────────────────────────────────────────────────────────────
# Normal Orientation Correction Function
# ─────────────────────────────────────────────────────────────────────────────

def fix_face_normals(vertices: np.ndarray, faces: np.ndarray, orient_outward: bool = True) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Fixes and unifies the face normal orientation (vertex winding order) of a 3D triangle mesh.
    
    Algorithm:
    1. Builds dual edge-to-face adjacency graph across 2-manifold shared edges.
    2. Traverses faces via BFS per connected manifold patch, enforcing consistent
       opposite edge traversals between adjacent faces.
    3. Flips neighbor face vertex ordering [v0, v2, v1] whenever an inconsistency is detected.
    4. Computes normalized unit face normals and area-weighted vertex normals.
    5. Optionally verifies closed components using signed volume and flips outward if negative.

    Parameters:
        vertices: (N, 3) float array of vertex coordinates
        faces: (F, 3) int array of triangle face vertex indices
        orient_outward: whether to ensure closed components point outward (positive signed volume)

    Returns:
        fixed_faces: (F, 3) int array with consistent winding order
        face_normals: (F, 3) float array of normalized face normals
        vertex_normals: (N, 3) float array of area-weighted vertex normals
    """
    if len(faces) == 0:
        return faces.copy(), np.empty((0, 3), dtype=np.float64), np.zeros((len(vertices), 3), dtype=np.float64)

    vertices = np.ascontiguousarray(vertices, dtype=np.float64)
    fixed_faces = np.array(faces, dtype=np.int64, copy=True)
    n_faces = len(fixed_faces)
    n_verts = len(vertices)

    # 1. Build edge to face adjacency
    edge_to_faces = defaultdict(list)
    for f_idx, f in enumerate(fixed_faces):
        for i in range(3):
            u, v = int(f[i]), int(f[(i + 1) % 3])
            edge_key = (min(u, v), max(u, v))
            edge_to_faces[edge_key].append(f_idx)

    # Dual graph adjacency across 2-manifold shared edges
    face_adj = defaultdict(list)
    for edge_key, incident in edge_to_faces.items():
        if len(incident) == 2:
            f1, f2 = incident
            face_adj[f1].append(f2)
            face_adj[f2].append(f1)

    # 2. Propagate consistent winding via BFS per component
    visited = np.zeros(n_faces, dtype=bool)
    components = []

    for start_f in range(n_faces):
        if visited[start_f]:
            continue

        comp_faces = []
        queue = deque([start_f])
        visited[start_f] = True

        while queue:
            curr_f = queue.popleft()
            comp_faces.append(curr_f)
            curr_verts = fixed_faces[curr_f]
            curr_directed = {
                (curr_verts[0], curr_verts[1]): True,
                (curr_verts[1], curr_verts[2]): True,
                (curr_verts[2], curr_verts[0]): True
            }

            for neighbor_f in face_adj[curr_f]:
                if not visited[neighbor_f]:
                    neighbor_verts = fixed_faces[neighbor_f]
                    shared = set(curr_verts).intersection(set(neighbor_verts))
                    if len(shared) == 2:
                        u, v = list(shared)
                        curr_dir = (u, v) if (u, v) in curr_directed else (v, u)
                        n_directed = {
                            (neighbor_verts[0], neighbor_verts[1]): True,
                            (neighbor_verts[1], neighbor_verts[2]): True,
                            (neighbor_verts[2], neighbor_verts[0]): True
                        }
                        if curr_dir in n_directed:
                            # Inconsistent edge traversal -> Flip neighbor face vertices
                            fixed_faces[neighbor_f] = [neighbor_verts[0], neighbor_verts[2], neighbor_verts[1]]
                    visited[neighbor_f] = True
                    queue.append(neighbor_f)

        components.append(comp_faces)

    # 3. Compute normalized unit face normals
    v0 = vertices[fixed_faces[:, 0]]
    v1 = vertices[fixed_faces[:, 1]]
    v2 = vertices[fixed_faces[:, 2]]
    cross_prod = np.cross(v1 - v0, v2 - v0)
    face_areas = np.linalg.norm(cross_prod, axis=1)
    eps = 1e-12
    face_normals = cross_prod / np.maximum(face_areas[:, np.newaxis], eps)

    # 4. Outward Check for Closed Components via Signed Volume
    if orient_outward:
        for comp in components:
            comp_arr = np.array(comp, dtype=np.int64)
            c_faces = fixed_faces[comp_arr]
            c_v0 = vertices[c_faces[:, 0]]
            c_v1 = vertices[c_faces[:, 1]]
            c_v2 = vertices[c_faces[:, 2]]
            signed_vol = np.sum(np.einsum('ij,ij->i', c_v0, np.cross(c_v1, c_v2))) / 6.0
            if signed_vol < -1e-8:
                fixed_faces[comp_arr] = fixed_faces[comp_arr][:, [0, 2, 1]]
                face_normals[comp_arr] = -face_normals[comp_arr]

    # 5. Compute area-weighted vertex normals
    vertex_normals = np.zeros((n_verts, 3), dtype=np.float64)
    for i in range(3):
        np.add.at(vertex_normals, fixed_faces[:, i], cross_prod)
    v_norms = np.linalg.norm(vertex_normals, axis=1, keepdims=True)
    vertex_normals = vertex_normals / np.maximum(v_norms, eps)

    return fixed_faces, face_normals, vertex_normals


# ─────────────────────────────────────────────────────────────────────────────
# 3. Polyscope Visualization & Interactive GUI
# ─────────────────────────────────────────────────────────────────────────────

class PolyscopeVisualizer:
    """Manages Polyscope registration, scalar/color fields, and ImGui interactive controls."""

    def __init__(self, analyzer: SpikeAnalyzer):
        self.analyzer = analyzer
        self.mesh = analyzer.mesh
        
        # Interactive UI state
        self.gui_tau = analyzer.tau
        self.gui_k = analyzer.k
        self.color_spike_faces_enabled = True   # Checkbox: Color spike faces (Red vs Blue)
        self.filter_spike_faces_enabled = False # Checkbox: Remove/Hide spike faces (Switch Clean vs Original)

        # Initialize Polyscope
        ps.init()
        ps.set_program_name("Medial Axis Spike Analyzer")
        ps.set_up_dir("z_up")
        ps.set_ground_plane_mode("none")

        # Register structures
        self._register_structures()

        # Set user ImGui callback
        ps.set_user_callback(self._imgui_callback)

    def _register_structures(self):
        """Registers the medial mesh, curve networks, and scalar/color quantities in Polyscope."""
        # 1. Full Curve Network (All Edges)
        if self.mesh.n_edges > 0:
            ps_net = ps.register_curve_network(
                "Full Medial Network",
                self.mesh.centers,
                self.mesh.edges,
                enabled=True,
                radius=0.001
            )
            # Stability Ratio: 0 = Pure Spike (Cold/Blue), 1 = Stable Core (Hot/Red)
            ps_net.add_scalar_quantity("Stability_Ratio (Gamma)", self.mesh.stability_ratios, defined_on='edges', cmap='coolwarm', enabled=True)
            ps_net.add_scalar_quantity("Sigmoid_Weight (Psi)", self.analyzer.sigmoid_weights, defined_on='edges', cmap='viridis')
            ps_net.add_scalar_quantity("Is_Spike_Edge", self.analyzer.is_spike_edge.astype(np.float64), defined_on='edges', cmap='jet')
            ps_net.add_scalar_quantity("Is_Boundary_Edge", self.mesh.is_boundary_edge.astype(np.float64), defined_on='edges', cmap='blues')
            ps_net.add_scalar_quantity("Spike_Branch_ID", self.analyzer.spike_edge_branch_ids.astype(np.float64), defined_on='edges', cmap='spectral')
            ps_net.add_scalar_quantity("Vertex_Radius (r)", self.mesh.radii, defined_on='nodes', cmap='plasma')
            ps_net.add_scalar_quantity("Vertex_Min_Stability", self.analyzer.vertex_min_stability, defined_on='nodes', cmap='coolwarm')

        # 2. Surface Mesh (either Clean Filtered Faces or Original All Faces)
        self._update_surface_mesh_structure()

        # 3. Isolated Spike Branches Network (High-visibility Highlight)
        spike_edge_indices = np.where(self.analyzer.is_spike_edge)[0]
        if len(spike_edge_indices) > 0:
            spike_edges = self.mesh.edges[spike_edge_indices]
            c_nodes, c_edges, used_nodes = compact_curve_network(self.mesh.centers, spike_edges)
            ps_spikes = ps.register_curve_network(
                "Detected Spikes (Gamma <= tau)",
                c_nodes,
                c_edges,
                enabled=True,
                radius=0.002,
                color=(0.95, 0.2, 0.1)  # Vivid Red
            )
            ps_spikes.add_scalar_quantity("Branch_ID", self.analyzer.spike_edge_branch_ids[spike_edge_indices].astype(np.float64), defined_on='edges', cmap='spectral')
            ps_spikes.add_scalar_quantity("Spike_Stability", self.mesh.stability_ratios[spike_edge_indices], defined_on='edges', cmap='coolwarm')
            ps_spikes.add_scalar_quantity("Vertex_Radius (r)", self.mesh.radii[used_nodes], defined_on='nodes', cmap='plasma')

        # 4. Stable Core Network (Non-Spikes)
        stable_edge_indices = np.where(~self.analyzer.is_spike_edge)[0]
        if len(stable_edge_indices) > 0:
            stable_edges = self.mesh.edges[stable_edge_indices]
            c_nodes, c_edges, used_nodes = compact_curve_network(self.mesh.centers, stable_edges)
            ps_stable = ps.register_curve_network(
                "Stable Medial Core (Non-Spike)",
                c_nodes,
                c_edges,
                enabled=False,
                radius=0.0015,
                color=(0.2, 0.7, 0.9)
            )
            ps_stable.add_scalar_quantity("Stability_Ratio", self.mesh.stability_ratios[stable_edge_indices], defined_on='edges', cmap='coolwarm')
            ps_stable.add_scalar_quantity("Vertex_Radius (r)", self.mesh.radii[used_nodes], defined_on='nodes', cmap='plasma')

        # 5. Point Cloud (Spheres)
        ps_pts = ps.register_point_cloud(
            "Medial Spheres",
            self.mesh.centers,
            enabled=False,
            radius=0.002
        )
        ps_pts.add_scalar_quantity("Radius (r)", self.mesh.radii, enabled=True, cmap='plasma')
        ps_pts.add_scalar_quantity("Vertex_Stability", self.analyzer.vertex_min_stability, cmap='coolwarm')

    def _update_surface_mesh_structure(self):
        """Registers or re-registers the Surface Mesh according to the filter checkbox state."""
        if self.mesh.n_faces == 0:
            return

        mesh_name = "Medial Triangle Sheets"
        was_enabled = ps.get_surface_mesh(mesh_name).is_enabled() if ps.has_surface_mesh(mesh_name) else True

        if self.filter_spike_faces_enabled:
            # Show ONLY clean faces (without any spike edges)
            active_faces = self.analyzer.clean_faces
            if len(active_faces) > 0:
                ps_mesh = ps.register_surface_mesh(
                    mesh_name,
                    self.mesh.centers,
                    active_faces,
                    enabled=was_enabled,
                    transparency=0.85
                )
                clean_stabilities = self.analyzer.face_stability_ratios[self.analyzer.clean_face_indices]
                ps_mesh.add_scalar_quantity("Face_Stability_Ratio", clean_stabilities, defined_on='faces', cmap='coolwarm', enabled=True)
                clean_colors = np.full((len(active_faces), 3), [0.35, 0.65, 0.88], dtype=np.float64)
                ps_mesh.add_color_quantity("Clean_Face_Color (Blue)", clean_colors, defined_on='faces', enabled=self.color_spike_faces_enabled)
                ps_mesh.add_scalar_quantity("Vertex_Radius (r)", self.mesh.radii, defined_on='vertices', cmap='plasma')
            elif ps.has_surface_mesh(mesh_name):
                ps.remove_surface_mesh(mesh_name)
        else:
            # Show ALL original faces
            ps_mesh = ps.register_surface_mesh(
                mesh_name,
                self.mesh.centers,
                self.mesh.faces,
                enabled=was_enabled,
                transparency=0.85
            )
            ps_mesh.add_color_quantity(
                "Spike_Face_Colors (Red=Spike, Blue=Stable)",
                self.analyzer.face_spike_colors,
                defined_on='faces',
                enabled=self.color_spike_faces_enabled
            )
            ps_mesh.add_scalar_quantity("Spike_Edges_Per_Face", self.analyzer.face_spike_edge_counts.astype(np.float64), defined_on='faces', cmap='jet')
            ps_mesh.add_scalar_quantity("Has_Spike_Edge", self.analyzer.face_has_spike_edge.astype(np.float64), defined_on='faces', cmap='coolwarm')
            ps_mesh.add_scalar_quantity("Face_Stability_Ratio", self.analyzer.face_stability_ratios, defined_on='faces', cmap='coolwarm')
            ps_mesh.add_scalar_quantity("Vertex_Radius (r)", self.mesh.radii, defined_on='vertices', cmap='plasma')

    def _update_quantities(self):
        """Refreshes all Polyscope scalar and color quantities after interactive parameter change."""
        self.analyzer.recompute(self.gui_tau, self.gui_k)

        # Update Full Curve Network
        if self.mesh.n_edges > 0 and ps.has_curve_network("Full Medial Network"):
            net = ps.get_curve_network("Full Medial Network")
            net.add_scalar_quantity("Stability_Ratio (Gamma)", self.mesh.stability_ratios, defined_on='edges', cmap='coolwarm')
            net.add_scalar_quantity("Sigmoid_Weight (Psi)", self.analyzer.sigmoid_weights, defined_on='edges', cmap='viridis')
            net.add_scalar_quantity("Is_Spike_Edge", self.analyzer.is_spike_edge.astype(np.float64), defined_on='edges', cmap='jet')
            net.add_scalar_quantity("Spike_Branch_ID", self.analyzer.spike_edge_branch_ids.astype(np.float64), defined_on='edges', cmap='spectral')
            net.add_scalar_quantity("Vertex_Min_Stability", self.analyzer.vertex_min_stability, defined_on='nodes', cmap='coolwarm')

        # Update Surface Mesh
        self._update_surface_mesh_structure()

        # Re-register isolated spikes network
        spike_edge_indices = np.where(self.analyzer.is_spike_edge)[0]
        if len(spike_edge_indices) > 0:
            spike_edges = self.mesh.edges[spike_edge_indices]
            was_enabled = ps.get_curve_network("Detected Spikes (Gamma <= tau)").is_enabled() if ps.has_curve_network("Detected Spikes (Gamma <= tau)") else True
            c_nodes, c_edges, used_nodes = compact_curve_network(self.mesh.centers, spike_edges)
            ps_spikes = ps.register_curve_network(
                "Detected Spikes (Gamma <= tau)",
                c_nodes,
                c_edges,
                enabled=was_enabled,
                radius=0.002,
                color=(0.95, 0.2, 0.1)
            )
            ps_spikes.add_scalar_quantity("Branch_ID", self.analyzer.spike_edge_branch_ids[spike_edge_indices].astype(np.float64), defined_on='edges', cmap='spectral')
            ps_spikes.add_scalar_quantity("Spike_Stability", self.mesh.stability_ratios[spike_edge_indices], defined_on='edges', cmap='coolwarm')
            ps_spikes.add_scalar_quantity("Vertex_Radius (r)", self.mesh.radii[used_nodes], defined_on='nodes', cmap='plasma')
        elif ps.has_curve_network("Detected Spikes (Gamma <= tau)"):
            ps.remove_curve_network("Detected Spikes (Gamma <= tau)")

        # Re-register stable core network
        stable_edge_indices = np.where(~self.analyzer.is_spike_edge)[0]
        if len(stable_edge_indices) > 0:
            stable_edges = self.mesh.edges[stable_edge_indices]
            was_enabled = ps.get_curve_network("Stable Medial Core (Non-Spike)").is_enabled() if ps.has_curve_network("Stable Medial Core (Non-Spike)") else False
            c_nodes, c_edges, used_nodes = compact_curve_network(self.mesh.centers, stable_edges)
            ps_stable = ps.register_curve_network(
                "Stable Medial Core (Non-Spike)",
                c_nodes,
                c_edges,
                enabled=was_enabled,
                radius=0.0015,
                color=(0.2, 0.7, 0.9)
            )
            ps_stable.add_scalar_quantity("Stability_Ratio", self.mesh.stability_ratios[stable_edge_indices], defined_on='edges', cmap='coolwarm')
            ps_stable.add_scalar_quantity("Vertex_Radius (r)", self.mesh.radii[used_nodes], defined_on='nodes', cmap='plasma')
        elif ps.has_curve_network("Stable Medial Core (Non-Spike)"):
            ps.remove_curve_network("Stable Medial Core (Non-Spike)")

    def _save_clean_mesh(self):
        """Exports the cleaned medial mesh (without spike faces) with fixed normal orientation."""
        out_path = Path(f"{self.mesh.name}_clean_tau_{self.gui_tau:.4f}.ply")
        try:
            from plyfile import PlyData, PlyElement
            
            # Clean faces with fixed normal orientation (consistent vertex ordering)
            raw_clean_faces = self.analyzer.clean_faces
            if len(raw_clean_faces) > 0:
                fixed_faces, face_normals, vertex_normals = fix_face_normals(
                    self.mesh.centers,
                    raw_clean_faces,
                    orient_outward=True
                )
            else:
                fixed_faces = np.empty((0, 3), dtype=np.int64)
                vertex_normals = np.zeros((self.mesh.n_verts, 3), dtype=np.float64)

            # Vertex element with coordinates, radius, and fixed normals (nx, ny, nz)
            v_types = [
                ('x', 'f4'), ('y', 'f4'), ('z', 'f4'),
                ('radius', 'f4'),
                ('nx', 'f4'), ('ny', 'f4'), ('nz', 'f4')
            ]
            v_data = np.empty(self.mesh.n_verts, dtype=v_types)
            v_data['x'] = self.mesh.centers[:, 0]
            v_data['y'] = self.mesh.centers[:, 1]
            v_data['z'] = self.mesh.centers[:, 2]
            v_data['radius'] = self.mesh.radii
            v_data['nx'] = vertex_normals[:, 0]
            v_data['ny'] = vertex_normals[:, 1]
            v_data['nz'] = vertex_normals[:, 2]
            el_verts = PlyElement.describe(v_data, 'vertex')

            # Face element with fixed vertex winding
            elements = [el_verts]
            if len(fixed_faces) > 0:
                f_data = np.empty(len(fixed_faces), dtype=[('vertex_indices', 'i4', (3,))])
                f_data['vertex_indices'] = fixed_faces
                elements.append(PlyElement.describe(f_data, 'face'))

            PlyData(elements, text=False).write(str(out_path))
            print(f"\n[Export] Successfully exported clean mesh with fixed face normals:")
            print(f"  Path:  {out_path.resolve()}")
            print(f"  Faces: {len(fixed_faces):,} clean triangles (consistent winding order)")
        except Exception as e:
            print(f"[Export Error] Could not save clean mesh: {e}", file=sys.stderr)

    def _imgui_callback(self):
        """Renders interactive ImGui control panel in Polyscope."""
        psim.SetNextWindowPos((20, 20), psim.ImGuiCond_FirstUseEver)
        psim.SetNextWindowSize((380, 620), psim.ImGuiCond_FirstUseEver)

        expanded, _ = psim.Begin("MAT Spike Analysis", True)
        if not expanded:
            psim.End()
            return

        psim.TextUnformatted(f"Model: {self.mesh.name}")
        psim.Separator()

        # ─── CHECKBOX 1: Filter/Remove Spike Faces ─────────────────────────────
        changed_filter, self.filter_spike_faces_enabled = psim.Checkbox(
            "Remove Spike Faces (Show Clean Mesh Only)",
            self.filter_spike_faces_enabled
        )
        if psim.IsItemHovered():
            psim.SetTooltip("Toggle between:\n- CHECKED: Clean mesh (spike faces removed)\n- UNCHECKED: Original full mesh (all faces)")

        if changed_filter:
            self._update_surface_mesh_structure()

        # ─── CHECKBOX 2: Color Spike Faces Quantity ───────────────────────────
        changed_cb, self.color_spike_faces_enabled = psim.Checkbox(
            "Color Spike Faces (add_color_quantity)",
            self.color_spike_faces_enabled
        )
        if psim.IsItemHovered():
            psim.SetTooltip("Colors faces with spike edges RED, clean faces BLUE.")

        if changed_cb:
            self._update_surface_mesh_structure()

        psim.Separator()

        # ─── PARAMETERS ───────────────────────────────────────────────────────
        changed_tau, self.gui_tau = psim.SliderFloat(
            "Threshold (tau)",
            self.gui_tau,
            v_min=0.0,
            v_max=0.30,
            format="%.4f"
        )
        if psim.IsItemHovered():
            psim.SetTooltip("Edges with Gamma <= tau are classified as unstable spikes.\nDefault in papers: tau = 0.025 - 0.05")

        changed_k, self.gui_k = psim.SliderFloat(
            "Sharpness (k)",
            self.gui_k,
            v_min=10.0,
            v_max=200.0,
            format="%.1f"
        )

        if changed_tau or changed_k:
            self._update_quantities()

        psim.Separator()
        # ─── STATISTICS ───────────────────────────────────────────────────────
        psim.TextUnformatted("--- Mesh Statistics ---")
        psim.TextUnformatted(f"Total Vertices: {self.mesh.n_verts:,}")
        psim.TextUnformatted(f"Total Edges:    {self.mesh.n_edges:,}")
        if self.mesh.n_faces > 0:
            if self.filter_spike_faces_enabled:
                n_shown = len(self.analyzer.clean_faces)
                psim.TextColored((0.35, 0.85, 0.4, 1.0), f"Visible Clean Faces:{n_shown:,} / {self.mesh.n_faces:,}")
            else:
                psim.TextUnformatted(f"Total Faces:    {self.mesh.n_faces:,}")

        psim.Spacing()
        pct_edges = (self.analyzer.n_spike_edges / max(1, self.mesh.n_edges)) * 100.0
        psim.TextColored((1.0, 0.35, 0.3, 1.0), f"Spike Edges:        {self.analyzer.n_spike_edges:,} ({pct_edges:.1f}%)")
        
        if self.mesh.n_faces > 0:
            pct_faces_with_spikes = (self.analyzer.n_faces_with_spike_edges / max(1, self.mesh.n_faces)) * 100.0
            psim.TextColored((1.0, 0.35, 0.3, 1.0), f"Faces w/ Spikes:    {self.analyzer.n_faces_with_spike_edges:,} ({pct_faces_with_spikes:.1f}%)")
            n_clean = len(self.analyzer.clean_faces)
            pct_clean = (n_clean / max(1, self.mesh.n_faces)) * 100.0
            psim.TextColored((0.35, 0.75, 1.0, 1.0), f"Clean Faces (0 spk):{n_clean:,} ({pct_clean:.1f}%)")
        
        psim.TextUnformatted(f"Spike Branches:     {len(self.analyzer.branch_components):,} connected groups")

        if self.mesh.n_edges > 0:
            min_g = float(np.min(self.mesh.stability_ratios))
            max_g = float(np.max(self.mesh.stability_ratios))
            mean_g = float(np.mean(self.mesh.stability_ratios))
            psim.TextUnformatted(f"Stability Gamma: min={min_g:.3f}, mean={mean_g:.3f}, max={max_g:.3f}")

        psim.Separator()
        # ─── PRESET BUTTONS ───────────────────────────────────────────────────
        psim.TextUnformatted("--- Quick Presets ---")
        if psim.Button("tau = 0.01 (Strict)"):
            self.gui_tau = 0.01
            self._update_quantities()
        psim.SameLine()
        if psim.Button("tau = 0.025 (Paper)"):
            self.gui_tau = 0.025
            self._update_quantities()
        psim.SameLine()
        if psim.Button("tau = 0.05 (Default)"):
            self.gui_tau = 0.05
            self._update_quantities()

        psim.Spacing()
        if psim.Button("Export Clean Mesh (.ply)"):
            self._save_clean_mesh()

        psim.Separator()
        psim.TextUnformatted("--- Visual Legend ---")
        if self.filter_spike_faces_enabled:
            psim.TextColored((0.35, 0.85, 0.4, 1.0), "[Mode] CLEAN MESH (Spike faces removed)")
        else:
            psim.TextColored((0.95, 0.25, 0.2, 1.0), "[Red]  Face has >= 1 Spike Edge")
            psim.TextColored((0.35, 0.65, 0.9, 1.0), "[Blue] Clean Face (0 Spike Edges)")

        psim.End()

    def show(self):
        """Opens the interactive Polyscope 3D viewer."""
        print("\nOpening Polyscope viewer...")
        print("  - Check 'Remove Spike Faces' to instantly switch between Clean and Original mesh.")
        print("  - Check 'Color Spike Faces' to color-code Spike (Red) vs Stable (Blue) faces.")
        print("  - Click 'Export Clean Mesh (.ply)' to export with consistently oriented face normals.\n")
        ps.show()


# ─────────────────────────────────────────────────────────────────────────────
# 4. CLI Entry Point
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Detect and visualize Medial Axis Transform (MAT) spike branches using Polyscope."
    )
    parser.add_argument(
        "input",
        type=str,
        nargs="?",
        default=r"D:\projects\graphics\QMAT_CLI\output\bear\bear___v_30000.ply",
        help="Path to the input medial mesh (.ply or .ma file)."
    )
    parser.add_argument(
        "--tau",
        type=float,
        default=0.025,
        help="Spike stability threshold tau (default: 0.025 as in Structural MAT / Q-MAT)."
    )
    parser.add_argument(
        "--k",
        type=float,
        default=100.0,
        help="Sigmoid transition sharpness factor k (default: 100.0)."
    )
    parser.add_argument(
        "--no-gui",
        action="store_true",
        help="Run in headless analysis mode without launching the Polyscope GUI."
    )

    args = parser.parse_args()
    input_path = Path(args.input)

    if not input_path.exists():
        print(f"Error: Input file '{input_path}' not found.", file=sys.stderr)
        matches = list(Path(".").glob("**/*.ma")) + list(Path(".").glob("**/*.ply"))
        if matches:
            print(f"Found alternative mesh files you can try:", file=sys.stderr)
            for m in matches[:5]:
                print(f"  {m}", file=sys.stderr)
        sys.exit(1)

    print(f"Loading medial mesh from: {input_path}")
    medial_mesh = load_medial_mesh(input_path)
    print(f"Mesh loaded successfully: {medial_mesh.n_verts:,} vertices, {medial_mesh.n_edges:,} edges, {medial_mesh.n_faces:,} faces.")

    print(f"\nAnalyzing spikes with tau = {args.tau}, k = {args.k}...")
    analyzer = SpikeAnalyzer(medial_mesh, default_tau=args.tau, default_k=args.k)

    print(f"Analysis Results:")
    print(f"  - Spike Edges:        {analyzer.n_spike_edges:,} / {medial_mesh.n_edges:,} ({(analyzer.n_spike_edges / max(1, medial_mesh.n_edges))*100:.2f}%)")
    if medial_mesh.n_faces > 0:
        print(f"  - Faces w/ Spikes:    {analyzer.n_faces_with_spike_edges:,} / {medial_mesh.n_faces:,} ({(analyzer.n_faces_with_spike_edges / max(1, medial_mesh.n_faces))*100:.2f}%)")
        n_clean = len(analyzer.clean_faces)
        print(f"  - Clean Faces (0 spk):{n_clean:,} / {medial_mesh.n_faces:,} ({(n_clean / max(1, medial_mesh.n_faces))*100:.2f}%)")
    print(f"  - Spike Branches:     {len(analyzer.branch_components):,} connected components")

    if not args.no_gui:
        viz = PolyscopeVisualizer(analyzer)
        viz.show()


if __name__ == "__main__":
    main()
