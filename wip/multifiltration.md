# Multiparameter Chromatic Filtrations — Research Notes & MWE

Status: **MWE implemented on `dev/multifiltrations`** in `src/chalc/multifiltration.py` with tests in `tests/test_multifiltration.py`.

---

## 1. Mathematical Structure & Representation Implications

From Sections 2, 4, and 5 of *Multiparameter Chromatic Filtrations*:

* **Shared underlying complex:** Both the multiparameter chromatic alpha filtration $\mathcal{A}_{\mathbf{r}}(X, \mu)$ and the multiparameter chromatic Delaunay--Čech filtration $\operatorname{Del\check{C}}_{\mathbf{r}}(X, \mu)$ live on the same finite complex $\mathcal{A}_\infty(X, \mu) = \operatorname{Del}(X, \mu)$, already computed by `chalc.chromatic.delaunay(points, colours)`.
* **Continuous multi-criticality:**
  * Monochromatic simplices $\sigma \subseteq X_i$ are **1-critical**: born iff $r_i \ge R(\sigma)$ (with $r_j \ge 0$ for $j \ne i$).
  * Polychromatic simplices ($\#\mu(\sigma) \ge 2$) are **continuously multi-critical** (not 1-critical, and not even finitely multi-critical in continuous $\mathbb{R}_{\ge 0}^s$). For example, a bichromatic edge $\{x_0, x_1\}$ at distance $L$ has birth upper set $\{(r_0, r_1) \in \mathbb{R}_{\ge 0}^2 \mid r_0 + r_1 \ge L\}$, whose minimal boundary is a continuous line segment; higher-dimensional polychromatic simplices have smooth convex minimal boundaries.
* **Boundary support ($\mathbf{r} \in \partial \mathbb{R}_{\ge 0}^s$):**
  When $r_i = 0$ for some $i \in \mu(\sigma)$, the ball $D(x, 0) = \{x\}$ is a singleton. Thus a simplex $\sigma$ can enter only if there is a **unique** vertex $x_0 \in \sigma$ with $r_{\mu(x_0)} = 0$, and $y = x_0$ satisfies both $\|x_0 - x\|_2 \le r_{\mu(x)}$ and $x_0 \in \operatorname{Vor}(x, X_{\mu(x)})$ for every $x \in \sigma$. This rule is identical for $\mathcal{A}_{\mathbf{r}}$ and $\operatorname{Del\check{C}}_{\mathbf{r}} = \check{C}_{\mathbf{r}} \cap \mathcal{A}_{\infty \mathbf{q}}$ and matches Figure 4.2 of the manuscript.
* **Why a two-layer representation is needed:**
  1. **Continuous oracle (`is_born(sigma, r)` / `filtration_at(r)`):** Needed to inspect or plot complexes at arbitrary parameter choices $\mathbf{r} \in \mathbb{R}_{\ge 0}^s$ and along rays $t \mapsto t\mathbf{q}$.
  2. **Finite grid discretization (`to_multicritical_grid`):** Existing multiparameter persistence libraries require **finitely multi-critical** inputs (a finite list of incomparable minimal birth grades per simplex). Restricting to a finite 2D grid $G_0 \times G_1$ of size $m \times n$ turns every simplex's birth set $B(\sigma) \cap (G_0 \times G_1)$ into a finite staircase with at most $\min(m, n)$ Pareto-minimal corners.

---

## 2. Ecosystem Survey & Empirical Findings

| Library | Input Format | Invariants / Visuals | Notes |
| :--- | :--- | :--- | :--- |
| **`multipers` (2.7.1)** | `mp.SimplexTreeMulti(num_parameters=s, kcritical=True)` (list of minimal birth vectors per simplex) $\to$ `mp.Slicer(st)` | Hilbert function (`integrate_measure` of Hilbert signed measure), rank signed barcodes, MMA 2D interval decompositions, multiparameter persistence landscapes; Matplotlib plotting built in | **Best choice for Python/Matplotlib paper figures.** Bundles `mpfree` internally. |
| **RIVET** | Text file (`--datatype bifiltration`): `v0 v1 ; r0_1 r1_1 r0_2 r1_2 ...` | Hilbert heatmap, bigraded Betti numbers $\xi_0, \xi_1, \xi_2$, interactive fibered barcodes | Useful interactive viewer; `pyrivet` is largely unmaintained on Python 3.13/3.14. Supported via `to_rivet_bifiltration()`. |
| **`mpfree` / `2pac`** | `SCC2020` graded chain complex | Minimal presentations, bigraded Betti numbers | Already wrapped inside `multipers`. |

### Concrete `multipers 2.7.1` Quirks Found During Testing

1. **Python version wheels:** Prebuilt wheels for `multipers 2.7.1` are available on PyPI for **Python 3.13** (`cp313`), but **not yet for Python 3.14 / 3.14t** (on 3.14t, `uv`/`pip` falls back to an old `1.2.1` sdist that fails to build without isolated NumPy). Keeping `multipers` as an optional/lazy import preserves full Python 3.14t compatibility in `chalc` while allowing invariant computations in a Python 3.13 environment (`uv run --with multipers --python 3.13 ...`).
2. **Native `kcritical=True` support:**
   * `mp.signed_measure(slicer, degrees=[0, 1], invariant="hilbert", grid=grid)` — **works natively**.
   * `mp.signed_measure(slicer, degrees=[0, 1], invariant="rank", grid=grid)` — **works natively**.
   * `mp.module_approximation(slicer, box=box)` and `mma.landscapes(...)` — **work natively**.
   * `invariant="euler"` — raises `NotImplementedError("Not implemented for k-critical filtrations yet.")` in 2.7.1. Compute the Euler surface from the Hilbert surfaces ($\chi = \sum_k (-1)^k \beta_k$) if needed.
3. **API gotchas:**
   * `grid` passed to `mp.signed_measure(..., grid=grid)` **must** be a list of NumPy arrays (`[np.asarray(g0), np.asarray(g1)]`); passing plain Python lists triggers `AttributeError: 'list' object has no attribute 'dtype'`.
   * `mp.point_measure.integrate_measure(*sm_h[deg], filtration_grid=grid)` uses the keyword `filtration_grid=` (not `filtrations=`).
   * `mma.plot(degree=..., box=...)` does **not** accept `ax=`; call `plt.sca(ax)` beforehand to plot into a specific Matplotlib subplot.

---

## 3. Implementation in `chalc.multifiltration`

Implemented in `src/chalc/multifiltration.py` with **zero new hard dependencies** (only `numpy` and `chalc` are needed for 1D and 2D; `scipy` is lazily imported only for $d \ge 3$; `multipers` is lazily imported only in `to_multipers()`):

* **`ChromaticMultifiltration`** (base class):
  * Canonicalises arbitrary colour labels to `{0, ..., s - 1}` and computes `base_complex = chalc.chromatic.delaunay(points, canonical_colours)`.
  * `is_born(simplex, radii) -> bool`: handles negative radii, vertices, exact boundary $\mathcal{A}_{\infty \mathbf{q}}$ checks when any $r_c = 0$, and delegates strictly positive interior queries to subclasses.
  * `filtration_at(radii) -> Filtration`: builds the exact simplicial complex at `radii` (preserving vertex colours) for direct visualization with `chalc.plotting.draw_filtration`.
  * `slice_along_ray(direction, ...) -> Filtration`: computes the 1-parameter slice $t \mapsto K_{t\mathbf{q}}$ (closed-form on $\partial \Delta^{s-1}$, binary search with automatic upper-bound expansion in the interior).
  * `to_multicritical_grid(grid, as_indices=False)`: extracts Pareto-minimal critical birth points on a finite grid using an **$O(m + n)$ monotone staircase walk** for $s = 2$ (checking at most $m + n + 1$ points per simplex instead of $m \cdot n$).
  * `to_multipers(grid, squeeze=False)`: exports directly to a `kcritical=True` `multipers.SimplexTreeMulti`.
  * `to_rivet_bifiltration(grid)`: exports RIVET `--datatype bifiltration` text.
* **`ChromaticDelCechMultifiltration`**:
  * Precomputes monochromatic 1-parameter Čech radii via `chalc.chromatic.delaunay_cech`.
  * Polychromatic interior test: closed-form $r_{c_0} + r_{c_1} \ge \|x_0 - x_1\|_2$ for edges; exact interval intersection in 1D; exact closed-form disk intersection (centers + pairwise circle–circle intersections) in 2D; SLSQP convex feasibility in $d \ge 3$.
* **`ChromaticAlphaMultifiltration`**:
  * Precomputes monochromatic 1-parameter alpha radii via `chalc.chromatic.alpha` and per-colour Voronoi neighbors from each monochromatic Delaunay triangulation.
  * In 2D, precomputes the exact Voronoi intersection polyhedron $P(\sigma) = \bigcap_{x \in \sigma} \operatorname{Vor}(x, X_{\mu(x)})$ per polychromatic simplex as a 0D point, 1D line/ray/segment, or 2D halfplane intersection (no bounding-box approximation, no `shapely` required), giving exact closed-form `is_born` checks. Uses exact interval intersection in 1D and SLSQP convex feasibility in $d \ge 3$.

---

## 4. Verification & Benchmarks

Verified on a random 25-point bichromatic 2D cloud (`seed=42`, $30 \times 30$ grid on $[0, 0.9]^2$):

* **1-parameter diagonal slice ($r_0 = r_1 = t$):** matches `chalc.chromatic.alpha` to `1.77e-10` and `chalc.chromatic.delaunay_cech` to `6.08e-11`.
* **Figure 4.2 boundary test:** exact match for $a=(-1,0), b=(1,0)$ (colour 0), $c=(-1,1)$ (colour 1) at $r_1 = 0$ vs. $r_1 > 0$.
* **Grid inclusion & staircase exactness:** exhaustive verification on every $(i, j)$ grid point confirms $\mathcal{A}_{\mathbf{r}} \subseteq \operatorname{Del\check{C}}_{\mathbf{r}}$ and exact upper-set equivalence (`alpha` has 295 simplices vs. `delcech` 319 simplices on the grid).
* **Homotopy-equivalence cross-check in `multipers 2.7.1` (Proposition 4.1 / Section 5):**
  Despite differing simplex sets (295 vs. 319), `ChromaticAlphaMultifiltration` and `ChromaticDelCechMultifiltration` produced **bit-for-bit identical** invariants:
  * Hilbert functions $H_0, H_1$: `max_diff = 0` (`7.9 ms`).
  * Rank signed measures $H_0$ (89 rectangles) and $H_1$ (100 rectangles): exact array equality (`32.2 ms`).
  * MMA landscapes $H_0, H_1$ ($k = 0, 1$, $30 \times 30$): `max_diff = 0.0` (`68.9 ms`).
* **Pure-Python staircase timing (25 points, $30 \times 30$ grid):** `~620 ms` (alpha), `~470 ms` (Delaunay--Čech).

---

## 5. MWE Recipe for Paper Figures

Run in a Python 3.13 environment with both `chalc` and `multipers` installed:

```python
import matplotlib.pyplot as plt
import multipers as mp
import numpy as np
from multipers.plots import plot_signed_measure, plot_surface

import chalc as ch
from chalc.multifiltration import ChromaticAlphaMultifiltration

# 1. Sample a small 2D bichromatic point cloud
rng = np.random.default_rng(42)
points = rng.uniform(-1.0, 1.0, size=(2, 25))
colours = rng.integers(0, 2, size=25).tolist()

mf = ChromaticAlphaMultifiltration(points, colours)

# 2. Plot complex snapshots at selected (r_0, r_1) parameters
fig_snap, axes = plt.subplots(2, 2, figsize=(8, 8))
for ax, (r0, r1) in zip(
	axes.flat,
	[(0.2, 0.2), (0.6, 0.2), (0.2, 0.6), (0.6, 0.6)],
	strict=True,
):
	ch.plotting.draw_filtration(mf.filtration_at([r0, r1]), points, ax=ax)
	ax.set_title(rf"$r = ({r0}, {r1})$")

# 3. Export to multipers on a 2D grid and plot invariants
grid = [np.linspace(0.0, 0.9, 40), np.linspace(0.0, 0.9, 40)]
box = [[0.0, 0.0], [0.9, 0.9]]
st = mf.to_multipers(grid)
slicer = mp.Slicer(st)

sm_hilbert = mp.signed_measure(slicer, degrees=[0, 1], invariant="hilbert", grid=grid)
sm_rank = mp.signed_measure(slicer, degrees=[0, 1], invariant="rank", grid=grid)
mma = mp.module_approximation(slicer, box=box)

fig_inv, axes = plt.subplots(2, 2, figsize=(10, 8))
surf_h1 = mp.point_measure.integrate_measure(*sm_hilbert[1], filtration_grid=grid)
plot_surface(grid, surf_h1, ax=axes[0, 0])
axes[0, 0].set_title(r"Hilbert function $\beta_1(r_0, r_1)$")

plot_signed_measure(sm_rank[1], ax=axes[0, 1])
axes[0, 1].set_title(r"Rank signed barcode ($H_1$)")

plt.sca(axes[1, 0])
mma.plot(degree=1, box=box)
axes[1, 0].set_title(r"MMA ($H_1$)")

ls1 = mma.landscapes(degree=1, ks=[0], box=box, resolution=[40, 40])[0]
plot_surface(grid, ls1, ax=axes[1, 1])
axes[1, 1].set_title(r"Multiparameter landscape ($H_1, k=0$)")
```

---

## 6. Future Work (Post-MWE)

* **Exact analytical $r_1^*(r_0)$:** Instead of stepping `is_born` along a discrete grid, for 2-parameter problems in 2D one can compute the exact minimal $r_1$ as a function of $r_0$ directly on each simplex (even faster, especially for fine grids $100 \times 100+$).
* **C++ acceleration:** Move the 2D/3D predicates and staircase extractor into C++ (parallelized with TBB over `Filtration`'s contiguous per-dimension arenas) if larger point clouds ($n \ge 200$) or 3D complexes are needed.
* **Optional packaging:** Once `multipers` publishes Python 3.14 wheels, add a `multifiltration` optional dependency group in `pyproject.toml`.
* **`SCC2020` export:** Add a lightweight `to_scc2020(grid)` serializer if direct interoperability with `mpfree` / `2pac` CLI tools is ever desired.
