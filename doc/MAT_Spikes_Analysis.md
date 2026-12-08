# Analysis of Spikes in Medial Axis Transform (MAT) Computation

A comprehensive synthesis of spike characteristics, mathematical formulations, and pruning methodologies based on **Q-MAT** (*Li et al., ACM TOG*) and **Structural MAT** (*Wang et al., ACM TOG 2026*).

---

## 1. What Are Spikes? (Definition & Causes)

- **Instability of the MAT:** The medial axis is notoriously hypersensitive to boundary noise and variations. Infinitesimally small perturbations on an object's boundary cause large, extraneous branches to jut out from the primary medial sheets.
- **Geometric Morphology:** Spikes manifest as dangling 1D line segments or long, thin, degenerate 2D triangles sticking out from the main medial surface.
- **Geometric Insignificance:** Spikes contribute negligibly to defining or reconstructing the true volume/geometry of the object, but drastically inflate structural complexity, data size, and vertex count.
- **Causes in 3D:**
  1. **Surface Noise / Perturbations:** Roughness, digitization artifacts, or discretization noise on the boundary surface.
  2. **Delaunay Slivers in 3D Voronoi Methods:** Even on a perfectly smooth, noise-free surface, 3D boundary point sampling produces near-cocircular quadruples of points called **slivers** (flat tetrahedra with near-zero volume). The circumcenters of these sliver tetrahedra lie far away from the true medial axis, spawning dense clusters of artificial spike branches.

---

## 2. Quantitative Metric: The Stability Ratio

Both papers define a continuous geometric metric to quantitatively assess whether an edge in the medial mesh is a spike or a stable structural feature.

Given a medial edge $e_{ij} = (m_i, m_j)$ connecting two medial spheres $m_i = (c_i, r_i)$ and $m_j = (c_j, r_j)$:

### Mathematical Formula

$$\Gamma_{ij} = \text{Spike}(e_{ij}) = \frac{d_h(m_i, m_j)}{\|c_i - c_j\|} = 1 - \frac{|r_i - r_j|}{\|c_i - c_j\|}$$

where $d_h(m_i, m_j) = \|c_i - c_j\| - |r_i - r_j|$ is the difference distance between the two spheres (*Choi & Seidel, 2001*).

### Properties & Physical Interpretation

- **Normalized Range:** Strictly bounded within $[0, 1]$.
- **$\Gamma_{ij} = 0$ (Pure Spike):** $|r_i - r_j| = \|c_i - c_j\|$. The smaller sphere is internally tangent to the larger sphere. The edge orientation reflects local radius variation along the boundary normal rather than geometric medial span.
- **$\Gamma_{ij} = 1$ (Completely Stable Edge):** $r_i = r_j$. Both spheres have identical radii, representing a symmetric medial sheet equidistant from opposing boundary surfaces.
- **Continuous Ranking:** Provides a graded measurement of geometric significance, allowing optimization queues to smoothly distinguish noise ($\to 0$) from authentic structural symmetry ($\to 1$).

---

## 3. Spike Pruning in Q-MAT (*Li et al.*)

Q-MAT incorporates the stability ratio directly into an extended Quadric Error Metric (QEM) edge collapse framework.

### A. Modified Edge Collapse Cost

$$c_{ij} = (\Gamma_{ij} + k) \cdot E^e_{m_i, m_j}(m_g)$$

where:
- $E^e_{m_i, m_j}(m_g)$ is the Slab Quadratic Error (SQE) resulting from contracting $e_{ij}$ to the optimal sphere $m_g$.
- $k$ is an importance/balancing constant, experimentally chosen as **$k = 10^{-5}$** (for bounding box diagonal $= 1$).

### B. Two-Stage Simplification Dynamics

1. **Early Stage (Spike Elimination):** Because the initial approximation error $E$ is near zero ($E \ll k$), the collapse priority is governed primarily by $(\Gamma_{ij} + k)$. Edges with small $\Gamma_{ij}$ (spikes) are selected and collapsed first, quickly pruning spurious branches.
2. **Later Stage (Geometric Simplification):** As simplification progresses, accumulated approximation error $E$ grows and becomes the dominant term in $c_{ij}$. The algorithm naturally transitions to simplifying redundant interior vertices across smooth, stable medial sheets.

### C. Parameter Sensitivity ($k$)

- **$k$ too large (e.g., $10^{-3}$):** Prunes spikes rapidly, but delays error dominance, causing vertex clustering and non-uniform triangle quality.
- **$k$ too small or $k = 0$ (Pure error without $\Gamma$):** Error $E$ dominates from the start. Stable interior edges are collapsed prematurely while spikes persist down to very low vertex counts ($<500$ vertices).

### D. Selective Boundary Protection

To prevent legitimate open boundary edges of the medial axis from shrinking:
- Tangent bounding planes are added as soft constraints to boundary spheres and cones.
- These constraint terms are weighted by the **squared stability ratio ($\Gamma_{ij}^2$)**. Unstable spikes ($\Gamma \approx 0$) receive negligible protection and are pruned freely, while stable boundaries ($\Gamma \approx 1$) remain intact.

---

## 4. Spike Pruning in Structural MAT (*Wang et al.*)

Structural MAT improves upon Q-MAT by integrating the stability ratio with explicit surface correspondence (Restricted Voronoi Diagrams) and a sigmoid weighting strategy.

### A. Sigmoid-Weighted Prioritization Function

$$\text{Cost}(e) = \Psi(\text{Spike}(e)) \cdot E(e \to v_{\text{new}})$$

where the weighting factor $\Psi(x)$ is defined as:

$$\Psi(x) = \frac{1}{1 + e^{-k(x - \tau)}}$$

- **Stability Threshold ($\tau$):** Set to $\tau = 0.025$.
- **Sharpness Parameter ($k$):** Set to $k = 100$ (or $k \ge 50$) to create a sharp, near-binary transition.

### B. Transition Behavior

- **Spike Branches ($\text{Spike}(e) \le \tau$):** $\Psi(x) \to 0$, forcing the collapse cost toward zero. All spike branches are flushed from the priority queue before legitimate geometry is modified.
- **Stable Branches ($\text{Spike}(e) > \tau$):** $\Psi(x) \to 1$, ensuring simplification is guided purely by surface reconstruction fidelity $E$ and Laplacian mesh smoothness.

### C. Invaginated Cell Filtering

Structural MAT tracks surface patches using Restricted Voronoi Diagrams (RVD). Feature vertices associated with *invaginated cells* (concave artifacts caused by boundary noise/spikes) are excluded from sharp-feature snapping, preventing spurious spike vertices from locking onto boundary features.

---

## 5. Comparative Overview of Spike Filtering Approaches

| Method | Spike Handling Mechanism | Strengths | Limitations / Failure Modes |
| :--- | :--- | :--- | :--- |
| **Angle-Based Filtering** *(Dey & Zhao)* | Filters Voronoi poles subtending small contact angles | Simple local geometric filter | Frequently destroys topological homotopy; threshold is hard to tune globally |
| **$\lambda$-Medial Axis** *(Chazal & Lieutier)* | Discards medial spheres with radius $r < \lambda$ | Guarantees homotopy preservation | Blunts sharp corners and over-smooths fine, thin geometric features |
| **Scale Axis Transform (SAT)** *(Miklos et al.)* | Scales spheres by $s > 1$, removes subsumed spheres, scales back by $1/s$ | Very effective at removing spikes | Non-intuitive parameter $s$; fills small holes and alters object topology if $s$ is too large |
| **Power Crust** *(Amenta et al.)* | Uses weighted Voronoi diagram of poles | Converges under dense sampling | Still leaves spurious spike structures on noisy CAD/organic models |
| **MATFP / VMAS** | RPD optimization / surface tessellation | Feature-aware | Prone to optimizer instability and unwanted spike artifacts under noise |
| **Q-MAT & Structural MAT** | Continuous **Stability Ratio** combined with QEM / Sigmoid prioritization | Fast, removes spikes in the earliest iterations, preserves topology (via Link Condition for $N < 200$), and retains sharp features | Heuristic topology preservation below 200 vertices on high-genus shapes |
