# Changelog

## 18.0.1

Changes since 18.0.0.

### Fixed

- **NLopt SLSQP projection near-miss & tangent-intersection stability (`_solver.h`, `_solver.cxx`)**:
  - Separate Phase-I feasibility certification (`SOLVER_FEAS_TOL = 1e-9`) from
    post-convergence sanity verification (`SOLVER_TOL = 1e-7`) so `SOLVER_FEAS_TOL`
    is strictly tighter than the final SLSQP retry's constraint tolerance (`1e-8`),
    eliminating the $(10^{-8}, 10^{-7}]$ dead zone where Phase-I accepted an empty
    ball–polyhedron intersection that projection SLSQP could not satisfy
    (`NLOPT_ROUNDOFF_LIMITED`, `status=-4`).
  - Check unconverged (`status <= 0`) projection iterates against
    `std::min(constraint_tol, SOLVER_FEAS_TOL)` before skipping Phase-I so truly
    infeasible subproblems certify emptiness immediately instead of retrying until
    failure.
  - Apply zero-overhead Slater regularization on projection retries (`attempt > 0`
    only, after Phase-I has certified feasibility within `SOLVER_FEAS_TOL`) by
    relaxing inequality bounds by `constraint_tol` (`1e-9`, then `1e-8`), preventing
    Kraft's inner QP subproblem from failing with `NLOPT_FAILURE` (`status=-1`) at
    degenerate/anti-parallel tangent ball–polyhedron intersections.

## 18.0.0

Changes since 17.0.0.

### Breaking API changes

- **`MultiparameterChromaticFiltration.to_multicritical_grid` returns CSR `MulticriticalGrid`**:
  Replace the returned Python `dict[tuple[int, ...], list[tuple[float, ...]]]`
  with a frozen `MulticriticalGrid` dataclass storing born simplices and
  Pareto-minimal critical birth grades in five contiguous Compressed Sparse Row
  (CSR) NumPy arrays (`vertices` [`uint32`], `simplex_offsets` [`int64`],
  `corners` [`float64` or `int32`], `corner_offsets` [`int64`], and
  `dim_offsets` [`int64`]), along with zero-copy helpers `simplex(i)`,
  `corners_of(i)`, `simplices_in_dimension(d)`, and convenience `.to_dict()`.
- **`MultiparameterChromaticFiltration.to_multipers` streams directly to `multipers.Slicer`**:
  Return a `kcritical=True` `multipers.Slicer` directly instead of a
  `multipers.SimplexTreeMulti`, ready for `mp.signed_measure`,
  `mp.module_approximation`, and `slicer.persistence_on_line`.

### Added

- Export `MulticriticalGrid` from `chalc.multiparameter` (and
  `chalc.multiparameter.base`).
- Expose `ChromaticMultifiltrationBase.to_multipers_packed(axes, *, max_num_threads=None)`
  in `chalc.multiparameter._core`, packing sorted CSR boundary columns and
  certified facet-monotonic critical grades directly into NumPy arrays in C++
  with the GIL released.

### Performance

- **CSR grid export (`to_multicritical_grid`)**: Eliminate per-simplex and
  per-corner CPython `dict`/`list`/`tuple`/`float` materialization, cutting
  peak memory by **1.6×–2.7×** and speeding up end-to-end 2D/3D grid
  discretization by **1.2×–1.75×** on high-corner-count `DelCech` and
  `DelRips` workloads (e.g., 3D 2c $n = 5{,}000$ `DelRips`: 1.21 s / 913 MiB →
  758 ms / 367 MiB; 2D 2c $n = 5{,}000$ `DelCech`: 235 ms / 245 MiB →
  134 ms / 91 MiB).
- **Direct `multipers.Slicer` streaming (`to_multipers`)**: Bypass
  `SimplexTreeMulti` and Python loops via `multipers.slicer._from_packed` (with
  automatic fallback to the public `mp.Slicer(return_type_only=True, kcritical=True)`
  constructor), certifying facet monotonicity directly in C++ so
  `multipers`'s `kcritical` `make_filtration_non_decreasing()` is never needed.
- **Stack-allocated parameter buffers (`RadiiVec` & `LocalCenters2D`)**:
  Replace per-simplex heap-allocated `Eigen::VectorXd` parameter buffers across
  `base.cxx` and `alpha.cxx` with fixed-capacity stack-allocated Eigen matrices
  bounded by `MAX_NUM_COLOURS` (`16`), eliminating per-simplex `malloc`/`free`
  and allocator contention across TBB worker threads.

## 17.0.0

Changes since 16.0.0.

### Breaking API changes

- Narrow `chalc::Colour` from `uint16_t` to `uint8_t` (the simplex colour
  bitmask `chalc::Colours` remains `uint16_t`, with `MaxColoursChromatic = 16`).
  NumPy colour arrays passed to `chalc.chromatic.delaunay`, `alpha`,
  `delaunay_cech`, and `delaunay_rips` now bind zero-copy to
  `NDArray[np.uint8]` via `Eigen::Ref<const Eigen::VectorX<Colour>>`.
- Validate raw colour labels before canonicalisation across all chromatic
  builders (`delaunay`, `alpha`, `delaunay_cech`, `delaunay_rips`), raising
  `ValueError` if any label is outside `[0, MaxColoursChromatic)`.
- Reject duplicate spatial coordinates across all chromatic builders
  (`delaunay`, `alpha`, `delaunay_cech`, `delaunay_rips`,
  `intersect_with_cech`), raising `ValueError`.
- C++ API:
  - Change colour array parameters on `chalc::delaunay`, `alpha`,
    `delaunay_cech`, `delaunay_rips` (and their `*_parallel` variants) from
    `const std::vector<Colour>&` to `std::span<const Colour>`.
  - Remove `const` qualification from mutable handle-returning `Filtration`
    methods (`simplices_begin`, `simplices_end`, `get_simplex`,
    `simplex_unchecked`), eliminating internal `const_cast`s.
  - Make C++ `Filtration::Simplex` and `Filtration::SimplicesIterator`
    lightweight non-owning handles (valid while the parent `Filtration` remains
    alive and unmoved; Python `Simplex` handles and iterators continue to keep
    the parent `Filtration` alive via an owning Python reference).
  - Remove the Debug-only fallback diagnostic API (`FallbackStats`,
    `last_fallback_stats()`, and Python `chalc.chromatic._last_fallback_stats`).

### Added

- **Multiparameter chromatic filtrations (`chalc.multiparameter`)**: Add
  `MultiparameterChromaticFiltration` (base class),
  `MultiparameterChromaticAlpha`, `MultiparameterChromaticDelCech`, and
  `MultiparameterChromaticDelRips`, backed by C++23 engines and NLopt
  (`LD_SLSQP`) in `chalc.multiparameter._core` (zero `scipy` dependency):
  - Exact continuous parameter queries (`is_born`, `filtration_at`) and
    1-parameter ray slicing (`slice_along_ray`).
  - Finite grid discretization into Pareto-minimal critical birth grades
    (`to_multicritical_grid`), with direct export to `multipers`
    (`to_multipers`, `kcritical=True`) and RIVET (`to_rivet_bifiltration`).
  - Keyword-only `max_num_threads: int | None = None` on all three constructors
    (inherited as default, exposed via read-only `.max_num_threads`) and on
    `filtration_at`, `slice_along_ray`, `to_multicritical_grid`, `to_multipers`,
    and `to_rivet_bifiltration` (validating `max_num_threads > 0`).
- Expose `chalc.chromatic.intersect_with_cech(filtration, points, *, max_num_threads=None, exact_precision=False)`
  to populate 1-parameter Čech filtration values in-place on an existing
  `Filtration` (unified with `delaunay_cech`).
- Add shared header-only C++ geometry module `src/chalc/geometry/`
  (`linear_algebra.h`, `cech_geometry.h`, `alpha_geometry.h`).
- Expose `Filtration.size_in_dimension(dim)` and lazy
  `Filtration.simplices_in_dimension(dim)` (`Iterator[Simplex]`) in Python so
  callers can inspect or iterate over a single dimension without materialising
  `Filtration.simplices`.
- Add C++ helpers `Filtration::reserve_dim`,
  `Filtration::for_each_cofacet_vertex`,
  `Filtration::find_simplex_sorted_unchecked`,
  `Filtration::add_simplex_sorted_unchecked`, and dimension-range
  `simplices_begin(start_dim, end_dim)` / `simplices_end(end_dim)`.
- Accept arbitrary Python sequences (`py::sequence`) with overflow checks for
  simplex vertex inputs in `Filtration` (`has_simplex`, `get_simplex`,
  `add_simplex`).

### Performance

- **SoA `Filtration` layout & removal of `shared_ptr<State>`**: Inline
  filtration storage directly into `Filtration` (eliminating atomic
  `shared_ptr` refcount overhead on every handle and iterator), convert
  `SingleDimStorage` from AoS to SoA (`filt_values`, `colours`, `trie_links`,
  `first_cofacet`, `facet_idxs`, `cofacet_pool`, `trie_map`), and pack
  `ext_vertex` into `CofacetNode` alignment padding at zero extra memory cost.
- **Faster `complete_complex` and Python bindings**: Rewrite
  `Filtration::complete_complex(n, k)` bottom-up dimension-by-dimension with
  overflow-checked binomial counts, pre-reserved arenas/cofacet pools, and
  lexicographic subset stepping; use `<bit>` operations (`std::popcount`,
  `std::countr_zero`) in `colours_to_vector`; use stack buffers for Python
  vertex-sequence validation/lookups; and switch `chalc.plotting` and
  `chalc.morphisms` from `filtration.simplices` materialisation to
  `simplices_in_dimension` and `get_simplex`.
- **Static CGAL dimensions & pre-insertion colouring in `delaunay`**: Dispatch
  CGAL `Delaunay_triangulation` on static `CGAL::Dimension_tag<1..5>` (falling
  back to `Dynamic_dimension_tag` above 5), set vertex colours prior to
  full-cell insertion (eliminating `propagate_colours()`), reserve
  per-dimension storage, and insert via `add_simplex_sorted_unchecked`.
- **Helly's theorem & task-group parallelism in `delaunay_cech`**: Solve
  minimum enclosing balls only up to `min(delX.dimension(), ambient_dim)` and
  propagate higher-dimensional filtration values upwards via Helly's theorem;
  dispatch dimensions `1 .. solve_max_dim` concurrently in a single
  `oneapi::tbb::task_group` inside `delaunay_cech_parallel`.
- **Chromatic `alpha` fast paths & workspace reuse**: Reuse per-worker
  `AlphaWorkspace<Dim>` scratch buffers specialised for `Dim = 2, 3, Dynamic`,
  add a closed-form midpoint fast path for edges (`p == 1`) in
  `alpha_simplex_double`, iterate active colours via bitmask `countr_zero`,
  traverse external coface vertices directly via `for_each_cofacet_vertex`, and
  skip TBB `task_arena` creation below small-input thresholds.
- **Shared closed-form geometry fast paths (`src/chalc/geometry/`)**: Add
  certified stack-allocated double-precision closed-form solvers (with exact
  arithmetic fallback) for 3- and 4-point minimum enclosing balls
  (`cech_geometry.h`), low-dimensional 1-parameter constrained miniballs
  (`alpha_geometry.h`), closed-form affine subspace solves
  (`solve_affine_subspace_closed_form`), and squared-distance 2D circle
  intersections (`for_each_circle_intersection_2d`).
- **Multiparameter C++ engine optimizations**: Convex squared-slack NLopt
  `LD_SLSQP` formulation with local $O(1)$ rescaling and pairwise/centroid
  pre-checks; bottom-up Helly's theorem for $\dim \sigma > d$; closed-form
  singleton-colour Delaunay–Čech curves (2-ball, 3-ball, and precomputed 3D
  `(3, 1)` sweeps); unified `BaseComplexKind` single-pass construction;
  compact `std::variant` lazy `AlphaPolyhedron` cache with lock-free
  acquire/release atomic reads; 2D active-halfplane pruning; 3D Alpha `(1, 1)`
  edge cutoffs, segment fast path, and warm-starting; 1-parameter diagonal
  birth time $t^*(\sigma)$ pruning and bracket tightening; grid dimension drop
  ($s \to s - 1$) with monotonicity and `zero_frontier` pruning; lazy cached
  $(n, s)$ Voronoi boundary distance matrix; stack-allocated `GridTuple` and
  lexicographic Pareto filtering; flag-complex reduction for
  `MultiparameterChromaticDelRips`; and OneAPI TBB parallelism across
  `to_multicritical_grid`, `slice_along_ray`, and `filtration_at` (concurrent
  dimension `task_group` and fine-grained `parallel_for` with deterministic
  output across thread counts, delivering ~3×–5.3× multi-core speedups on
  2D/3D workloads).
- **`ConstrainedMiniball` submodule (`1275bcc`)**: Add closed-form rank-1 and
  well-conditioned rank-2 fast paths in `solve_min_norm_double` and
  `solve_intermediate_exact`, pass `points`, `A`, and `b` by value with move
  semantics, and replace per-call `std::random_device()` with a
  `thread_local std::mt19937_64` in the exact solver path (eliminating
  cross-core hardware `RDRAND` serialization and speeding up multi-threaded
  exact-precision `alpha` and `delaunay_cech` by 3×–13×).

### Fixed

- Fix a latent branch issue in `alpha_simplex_double` so `has_ambiguous` is
  checked via `else if` after `certainly_non_empty`.
- Fix `check_and_recompute_inverted_cech_simplex` to cap recomputed values
  against cofacets only when `p < solve_max_dim`, avoiding comparison against
  unpopulated higher-dimensional slots before Helly propagation.
- Remove scale-breaking additive padding (`+ 1e-15`, `SCALE_ABS_PAD`, and
  `scale_floor`) from `alpha_simplex_double` and `chalc::geometry`, replacing
  it with scale-invariant relative enclosure checks across all colour classes
  (including singletons) and unifying `UNIT_SYSTEM_DET_TOL = 1e-6` with
  `GRAM_DET_TOL = UNIT_SYSTEM_DET_TOL * UNIT_SYSTEM_DET_TOL` (`1e-12`).
- Break Python cyclic imports in `chalc.multiparameter` by extracting `base.py`
  so Sphinx AutoAPI resolves all imports with zero warnings.

### Documentation and development

- Update `docs/source/index.rst`, `docs/source/installation.rst` (adding
  `NLopt`), and `docs/source/thread_safety.rst`, and regenerate `.pyi` stubs
  (`src/chalc/chromatic.pyi`, `src/chalc/filtration.pyi`,
  `src/chalc/multiparameter/_core.pyi`).
- Add `[tool.uv] cache-keys` in `pyproject.toml`, expand `Makefile` (`stubs`
  now includes `chalc.multiparameter._core` and `clean` removes stubs, docs,
  wheels/builds, CMake cache, and the `.venv` editable install), and refine
  `.clang-tidy` checks.
- Add comprehensive multiparameter tests in `tests/test_multiparameter.py`
  (including 4D/4-colour and free-threaded concurrency tests), and expand
  `tests/test_chromatic.py` / `tests/test_filtration.py` for invalid raw colour
  labels, duplicate points, `np.uint8` colour arrays, `size_in_dimension`, and
  `simplices_in_dimension`.

## 16.0.0

Changes since 15.0.1.

### Breaking API changes

- Replace combinatorial lexicographic simplex labels on `Filtration` with dense,
  arbitrary per-dimension IDs `0, ..., len(simplices[d]) - 1` (for vertices, the
  ID of vertex `v` remains `v`). Higher-dimensional IDs are local insertion-order
  indices with no semantic meaning or cross-filtration stability guarantees; match
  simplices across filtrations by `simplex.vertices`.
- Remove negative and non-positive in-band placeholders for `None`:
  - `Filtration.boundary_matrix(max_dimension=None)` now raises `ValueError` if
    `max_dimension` is negative (previously accepted `-1` as an alias for `None`).
  - `chalc.chromatic.alpha`, `chalc.chromatic.delaunay_cech`, and
    `chalc.chromatic.delaunay_rips` now default `max_num_threads` to `None`
    instead of `0`, and raise `ValueError` for any non-positive integer (`<= 0`).
- Make `max_num_threads` and the new `exact_precision` parameter **keyword-only**
  on `chalc.chromatic.alpha`, `chalc.chromatic.delaunay_cech`, and
  `chalc.chromatic.delaunay_rips`.
- Default `exact_precision` to `False` on `chalc.chromatic.alpha`,
  `chalc.chromatic.delaunay_cech`, and `chalc.chromatic.delaunay_rips`, enabling
  hybrid double-precision with automatic exact fallback by default. Pass
  `exact_precision=True` to evaluate all simplices directly in exact arithmetic.
- C++ API: template `chalc::delaunay_rips`, `chalc::alpha`, `chalc::delaunay_cech`
  (and their `*_parallel` variants) on `chalc::ArithmeticPrecision` (`EXACT`,
  `DOUBLE`), rename `Filtration::dim_size` to `Filtration::size_in_dimension`, and
  require C++23 in the `ConstrainedMiniball` submodule.

### Added

- Add `exact_precision: bool = False` (keyword-only) to `chalc.chromatic.alpha`,
  `chalc.chromatic.delaunay_cech`, and `chalc.chromatic.delaunay_rips` for fast
  IEEE-754 `double` computation with automatic single-simplex fallback to exact
  `CGAL::Mpzf` / CGAL QP arithmetic whenever ill-conditioning, rank ambiguity,
  near-degeneracy, extreme scale overflow/underflow, or monotonicity inversion is
  detected. Both `exact_precision=False` and `exact_precision=True` guarantee a
  valid monotonic filtration (`filtration.is_filtration() == True`) and
  bitwise-identical results between single-threaded (`max_num_threads=1`) and
  parallel executions.
- Add `ComputationPrecision::DOUBLE_WITH_FALLBACK` (row-equilibrated Eigen
  `JacobiSVD` with numerical certificates and deterministic iterative Welzl) to
  the `ConstrainedMiniball` submodule.
- Add `Filtration::for_each_facet` and a breadth-first single-simplex overload
  `Filtration::propagate_filt_values_down(dim, simplex_idx)` in the C++ API.

### Performance

- **Arena + hash-trie `Filtration` rewrite**: Replace per-simplex heap nodes and
  combinatorial `lex_label` hashing with contiguous per-dimension flat arenas and
  an open-addressed `boost::unordered_flat_map` hash-trie. This removes
  combinatorial overflow limits (supporting up to $2^{32} - 1$ vertices and
  $2^{32} - 1$ simplices per dimension), reduces memory footprint, and improves
  cache locality during filtration construction, lookup, and traversal.
- **Hybrid precision (`exact_precision=False`)**: Deliver ~8×–19× end-to-end
  speedups (and ~17×–150× filtration-phase speedups) on 2D and 3D multi-colour
  point clouds for `delaunay_cech` and `alpha`, bringing total runtime close to
  that of computing the Delaunay triangulation alone while maintaining
  machine-precision accuracy and zero fallbacks on generic point clouds.
- **Exact `alpha` optimization**: Unify exact `alpha` / `alpha_parallel` to pass
  one representative vertex per colour to `ConstrainedMiniball` and check only
  strictly external coface vertices, yielding a ~1.3×–1.8× speedup even when
  `exact_precision=True`.
- **Deterministic `boundary_matrix()`**: Order boundary matrix columns
  deterministically by `(filtration_time, dimension, lexicographic_vertices)`
  independent of simplex insertion order.

### Fixed

- Tighten `Filtration` bounds checks (`get_simplex`, `has_simplex`, duplicate
  and negative/out-of-range vertex validation) and match simplices by canonical
  vertex sequences in `SubfiltrationInclusion`.
- Make `Simplex` handles store stable `(state, dim, idx)` references rather than
  raw pointers so handles remain valid across insertions and keep underlying
  filtration state alive.
- Fix an ODR-use of `oneapi::tbb::task_arena::automatic` that caused undefined
  symbol errors in unoptimized Debug builds.

### Documentation and development

- Update `docs/source/installation.rst` for `boost-unordered` and
  `boost-property-map` dependencies, update `docs/source/thread_safety.rst` for
  arena-backed `Filtration` handle lifetime and `SubfiltrationInclusion`, and
  clarify relative-cycle docstrings on `FiltrationInclusion` and
  `FiltrationGluing`.
- Document determinism, filtration-validity, and exact-fallback guarantees across
  `chalc.chromatic` docstrings and regenerated `.pyi` stubs.
- Expand test coverage for `exact_precision=False` (determinism, cancellation at
  large coordinate offsets, regular grids and co-spherical degeneracies, extreme
  scales, keyword-only enforcement, and Debug-only fallback rate diagnostics).

## 15.0.1

### Fixed
- Prevent the legend in `plot_sixpack` from overlapping with the axes of diagrams.

## 15.0.0

Changes since 14.2.0.

### Breaking API changes

- Move persistence types and filtration morphisms from `chalc.sixpack` to
  `chalc.morphisms`.
- Rename `FiltrationQuotient` to `FiltrationGluing`, `SubChromaticQuotient` to
  `SubChromaticGluing`, and `KChromaticQuotient` to `KChromaticGluing`.
- Replace `SimplexPairings` with `AugmentedPersistenceModule`, which associates
  interval pairings with endpoint entrance times and homological degrees. Use
  `module.intervals(degrees)` to obtain birth/death arrays: an integer selects
  one array, while a sequence or `None` returns a dictionary indexed by degree.
  `module.pairings` is a read-only mapping from birth indices to death indices,
  with `None` representing infinite death. `module.degrees` is a read-only
  mapping from birth indices to homological degrees.
- Access the modules of a `SixPack` through `kernel`, `domain`, `image`,
  `codomain`, `cokernel`, and `relative` attributes. The abbreviated diagram
  names (`ker`, `dom`, `im`, `cod`, `cok`, `rel`) are replaced by these full names
  in `PersistenceModuleName`. Iterating over a pack yields `(name, module)` pairs
  instead of mapping keys; the mapping interface and in-place `filter` API are
  removed.
- Construct a `SixPack` with `SixPackPairings`, entrance times, and simplex
  degrees, plus optional `SixPackRepresentatives` and `SixPackMorphisms`.
  Each module has compact endpoint indices; `pack.pairings` retains the original
  ambient indices. Distinct endpoints with equal entrance times remain distinct.
  The pack takes ownership of the supplied dataclasses and reindexes their data.
- Store representative-cycle supports and natural-map columns in
  `SixPackRepresentatives` and `SixPackMorphisms` as one-dimensional `np.int64`
  arrays. Relative representatives are pairs of these arrays. Direct
  construction should supply array values, for example
  `np.asarray(indices, dtype=np.int64)`.
- Return an `np.int64` array from `AugmentedPersistenceModule.nonempty_degrees()`
  instead of a list.
- Remove zero-persistence intervals when constructing a `SixPack`, including
  their representatives and coefficients in the natural maps.
- Rename `sixpack(max_diagram_dimension=...)` to
  `sixpack(max_homological_degree=...)`, `SixPack.names()` to
  `SixPack.module_names()`, and `max_nonempty_dimension()` to
  `max_nonempty_degree()`. Replace `pack.get_matrix(name, degree)` with
  `getattr(pack, name).intervals(degree)`. Entrance times and degrees now belong
  to individual modules rather than being exposed as shared arrays on the pack.
- Replace `SixPack.save` / `from_file` with `to_hdf5` / `from_hdf5` and a new HDF5
  layout. Files written by 14.2.0 must be converted or recomputed before loading
  with the new API.
- Replace `plot_diagram(pack, name, ...)` with
  `plot_persistence_diagram(module, ...)`. Plotting functions use `degrees`
  instead of `dimensions`. Replace `draw_filtration`'s `time` and
  `include_colours` arguments with an optional `select(simplex, index)` callback,
  where `index` is the simplex's zero-based boundary-matrix index. The remaining
  plotting options are keyword-only, as are `animation_length` and subsequent
  arguments to `animate_filtration`.
- Require `phimaker >= 0.5.0`.

### Added

- Export `IndexArray` as the shared type for one-dimensional `np.int64` arrays.
  Accept NumPy degree arrays and integer scalars in interval queries and plotting,
  and NumPy integer scalars when looking up an interval by birth index.
- Add `sixpack(get_representatives=True)` to compute representative cycles for
  all six modules and the natural maps between kernel, domain, image, codomain,
  and cokernel. Access them through `pack.representatives` and `pack.morphisms`.
  Generator indices are local to each module. For inclusions, all representative
  supports use codomain boundary-matrix indices. For gluing maps, kernel and
  domain supports use domain indices, while image, codomain, and cokernel
  supports use codomain indices.
- Represent relative cycles by pairs of chains `(a, b)` satisfying `da = 0`
  and `f(a) = db`. For gluing maps, `a` uses domain indices and `b` uses codomain
  indices; for inclusions, both use codomain indices.
- Preserve modules, original pairings, representatives, maps, and the endpoint
  relabelling through HDF5 round trips, including both chains of each relative
  representative. Add `AugmentedPersistenceModule.to_hdf5` for writing individual
  modules. Consumer `pack.metadata` is assigned directly and is not serialized.
  Gluing metadata records the maps into the mapping cylinder, the subfiltration
  containing each domain simplex, and the domain-to-codomain simplex map.
- Add `ChromaticSheaf.from_chromatic_points` to construct persistence modules
  indexed by subsets of colours, restricted by `max_num_colours`. Query modules
  with `stalk` and inclusion maps with `morphism`. Include the zero module at
  the empty colour set, support nonconsecutive colour labels, and cache composed
  maps and identities.
- Add `PersistenceModuleMorphism` for sparse maps over F2 between interval bases,
  with identity and zero maps and composition using `@`. Validate generator
  indices, homological degrees, and interval compatibility; remove coefficients
  between disjoint intervals after composition.
- Add `SubfiltrationInclusion(subfiltration, filtration)` for filtrations with
  the same vertex set. Reject different vertex universes and support
  subfiltrations of lower dimension. Shared simplices must have matching
  filtration times.
- Include all boundary faces of simplices selected by `draw_filtration` by
  default. Pass `include_faces=False` to draw only the selected simplices.
- Expose separate feature and truncation legend controls in
  `plot_persistence_diagram`, which consistently returns its axes, including for
  empty diagrams. `plot_sixpack` calculates default truncations for module names
  omitted from a supplied mapping.
- Declare free-threaded Python support in both native extensions. Independent
  computations and concurrent reads of unchanged data can run without caller
  locks; conflicting reads and writes to shared data require a common lock.

### Fixed

- Apply homological degree limits correctly to kernel intervals and the relative
  homology of gluing maps, accounting for shifted degrees in the mapping cylinder.
- Validate interval indices, entrance-time ordering, and degrees before
  filtering; reject representatives and maps that refer to invalid generators.
  Reject malformed HDF5 datasets with a `RuntimeError`, including mismatched
  generator keys in the two components of relative representatives.
- Reindex shared interval endpoints consistently and restore generator index
  maps when loading HDF5 files.
- Handle empty diagrams, infinite intervals, and multi-digit homological degrees
  in plots. Apply persistence thresholds before truncating displayed
  coordinates, honor scatter colour overrides, and fix colour argument typing
  and a Matplotlib warning.
- Draw each selected simplex from its own boundary-matrix label, preventing
  unrelated triangles from appearing when drawing selected cycles and faces.
- Solve induced persistence maps over F2 with empty or dependent columns and
  unsorted supports; reject inconsistent systems and discard coefficients
  between disjoint intervals after solving.
- Fix C++ build compatibility with Eigen 5 and GCC in C++23 mode.

### Array storage and processing

- Keep endpoint-index helpers, degree selection, and sparse-solver results as
  NumPy arrays. Retain lists for incrementally built Rust inputs and sets for
  mutable F2 elimination work.
- Write sparse HDF5 supports using array operations and load rows as array views
  into the flat support buffers. Store the two components of relative
  representatives in separate sparse groups.
- Compare array-valued persistence containers by their contents, preserving
  equality checks and HDF5 round-trip comparisons.

### Documentation and development

- Make GUDHI comparisons optional through the `test-gudhi` dependency group.
  The standard test group and development installs no longer require GUDHI;
  only the five marked comparison tests skip when it is absent. Add
  `make tests-gudhi` to run the complete suite with GUDHI installed.
- Update the example notebook for the persistence API, representatives, natural
  maps, plotting, and HDF5, including examples of drawing selected representative
  cycles. Upgrade it to notebook format 4.5 with cell IDs.
- Add a thread-safety documentation page covering independent computations,
  shared reads, caller locks, plotting, HDF5, and free-threaded Python. Test
  concurrent computations, reads, and synchronized updates, and check that
  importing chalc leaves the GIL disabled on free-threaded builds.
- Update Sphinx API references, omit notebook checkpoints from API discovery,
  and refresh installation and build instructions.
- Separate documentation dependencies from development dependencies and add
  Makefile targets for installation, tests, dependency updates, lockfiles, and
  distributions. Refresh dependency locks, pybind11 3, ConstrainedMiniball,
  vcpkg baselines, CI actions, and package license metadata.
- Add Lefthook pre-commit formatting for Python, C++, TOML, and notebook output
  cleanup, with explicit dependency groups for the hook tools.
- Expand tests for persistence modules, degree limits, representatives, natural
  maps, HDF5 validation and round trips, and plotting. Cover sheaf construction,
  induced maps, composition, interval validation, and selected-simplex geometry.
