# 105 — Dynamic BVH-Accelerated Radiative View Factors $F_{ij}(\mathbf{q}(t))$ for Moving & Occluding Enclosures

- **Cycle:** 104 (Slot 0 — Build Slice 27 Research Part A)
- **Date:** 2026-12-20
- **Status:** Research complete; live Nim prototype verified in `f64`/`f32`, `ARC`/`ORC`, and `-march=native` (`vault/prototypes/cycle104_dynamic_view_factors_proto.nim`).
- **Builds on:** Note 101 (`101-graybody-radiative-enclosure-exchange.md`), Note 103 (`103-slice26-preflight.md`), Note 104 (`104-slice26-build-results.md`).

---

## 1. Focus Question

Build Slice 26 integrated surface-to-surface gray-body radiative exchange $\mathbf{W} = \mathbf{E}(\mathbf{S} + \mathbf{S}\mathbf{R}^{1/2}\mathbf{M}^{-1}\mathbf{R}^{1/2}\mathbf{S})\mathbf{E}$ inside the monolithic SPD thermal PCG, but currently relies on static analytical or user-supplied view factors $F_{ij}$. How should `nim-physics` compute **dynamic, occlusion-aware radiative view factors $F_{ij}(\mathbf{q}(t))$** for moving/articulated 3D enclosures (rigid bodies, articulated links, planar enclosure walls, and moving baffles/shutters) with:
1. High accuracy & low variance at interactive ray budgets ($N \in [256, 4096]$ rays/surface),
2. Exact reciprocity ($A_i F_{ij} = A_j F_{ji}$), closure ($\sum_j F_{ij} \le 1$ with implicit ambient sink), and **zero phantom flux through opaque baffles** (even for reflective shields $\varepsilon \ll 1$),
3. Zero per-ray heap allocation, pose-dirty temporal caching (zero cost on static frames), and 100% bitwise determinism across `f64`/`f32`/`ARC`/`ORC`/`AVX2`?

---

## 2. Cartograph Registry & Live Codebase Audit

Inspected `.cartograph/departments/` (`woodworking`) and all 31 widgets in `.cartograph/library/universal/` (read-only; no files edited in `.cartograph/library/`):

| Existing Widget / Module | Version | What Exists | Reuse / Gap for Build Slice 27 Part A |
|---|---|---|---|
| `universal-dynamic-bvh3d-nim` (`src/nim_physics/collision/broadphase.nim`) | v1.1.0 | Catto 2025 greedy-SAH 3D `DynamicBvh3D[T]`, fat AABBs with displacement lookahead, read-only `rootNode`/`nodeBounds`/`nodeLeft`/`nodeRight`/`nodeUserId`/`nodeIsLeaf`. | **Reuse directly** as the dynamic occlusion acceleration structure. **Gap:** no zero-alloc fixed-stack BVH raycast helper (`rayAabb` + stack traversal) inside the widget yet. |
| `universal-static-bvh3d-nim` (`collision/static_bvh.nim`) | v1.0.0 | Flat binned-SAH static triangle mesh BVH + Woop (2013) watertight ray-triangle intersection. | Reusable later for static triangle-mesh enclosure cavities; not needed for dynamic primitive enclosures. |
| `universal-onb3d-nim` | v1.0.0 | Duff et al. (2017) branchless singularity-free 3D orthonormal basis (`buildOnb`). | **Reuse directly** for cosine-weighted hemisphere direction transforms without polar singularities. |
| `universal-aabb3d-nim` | v1.0.0 | Generic `Aabb[T]` fitting, merge, expand, absolute-rotation transformed bounds. | **Reuse directly** for dynamic radiative surface bounds. |
| `universal-rheology3d-nim` (`fluid/rheology.nim`) | v1.7.0 | `projectSymmetricViewFactors` (zero-preserving Sinkhorn–Knopp), `buildGrayBodyExchangeMatrix` (Gebhart–Oppenheim SPD Cholesky), Howell C-41/C-11/C-14, `diffT4Factored`. | **Reuse directly** for post-raycast reciprocity/closure projection and gray-body $\mathbf{W}, \mathbf{w}_a$ assembly. |
| `universal-fluid-coupling3d-nim` (`fluid/multiphysics_world.nim`) | v1.9.0 | Monolithic SPD radiative + discrete-enthalpy thermal PCG (`setRadiativeEnclosure`, `SolidRadiativeEdge[T]`). | **Extend in Slice 27** with dynamic view-factor refresh & pose-dirty caching feeding `setRadiativeEnclosure` (or zero-alloc in-place edge update). |
| `src/nim_physics/collision/queries.nim` | live | Ize (2013) watertight `rayAabb`, `raycastSphere`, `raycastBox`, `raycastCapsule`, GJK `raycastShape`. | **Gap / Trap caught:** `queries.raycast` allocates a `seq` stack on every ray (`@[(tree.rootNode, ...)]`), and `raycastSphere` returns `t=0` self-hit when starting inside a hollow sphere (breaks concave enclosures). |
| **QMC / View-Factor Ray Engine** | *none* | No existing QMC (Halton / Roberts $R_4$), radiative surface primitive sampler, or dynamic view-factor engine widget in `.cartograph/library/`. | **New reusable core** in Slice 27 (candidate extraction: `universal-view-factor3d-nim` v1.0.0 or extension to `universal-dynamic-bvh3d-nim` v1.2.0 + `universal-rheology3d-nim` v1.8.0). |

---

## 3. Method Comparison & Mathematical Formulation

### 3.1 Candidate Methods for Dynamic Occluding Enclosures

| Method | Occlusion Handling | Geometry Support | Complexity | Determinism / `nim-physics` Fit |
|---|---|---|---|---|
| **Analytical Contour Integrals + Visibility Rays** (Howell 2020; Walton 2002) | Approximate (center-to-center or sub-patch visibility) | Polygons only (fails on spheres/capsules without tessellation) | $O(N_s^2)$ | Poor for curved primitives & partial baffle occlusion. |
| **Hemicube Rasterization** (Cohen & Greenberg 1985) | Exact up to pixel aliasing | Requires triangle tessellation + 5-face Z-buffer | $O(N_s \cdot R^2)$ | Aliasing at grazing edges/corners; requires software rasterizer; poor for thin baffles & spheres. |
| **Cosine-Weighted Hemisphere Ray Tracing on `DynamicBvh`** (Malley 1988; Modest 2013; Pharr et al. 2023) | **Exact** analytic ray-primitive occlusion on spheres, boxes, capsules, quads, hulls | **Native** to `nim-physics` `ConvexShape` + planar patches, zero tessellation | $O(N_s \cdot N_{\text{ray}} \log N_s)$ | **Ideal:** zero-alloc fixed-stack BVH traversal, trivially parallel per surface, 100% deterministic with QMC. |

**Decision:** Cosine-weighted hemisphere ray tracing over `DynamicBvh[T]` with **Quasi-Monte Carlo (4D Halton / Roberts $R_4$)** sampling, followed by **zero-preserving symmetric Sinkhorn–Knopp** projection (`projectSymmetricViewFactors`) and **Gebhart–Oppenheim** exchange assembly (`buildGrayBodyExchangeMatrix`).

### 3.2 Integral Formulation & 4D QMC Sampling

The diffuse view factor between surface $i$ (area $A_i$) and surface $j$ is the 4D integral:
$$F_{ij} = \frac{1}{A_i} \int_{A_i} \int_{\Omega^+(\mathbf{x})} V(\mathbf{x}, \boldsymbol{\omega}; j) \, \frac{\cos\theta}{\pi} \, d\omega \, dA(\mathbf{x})$$
where $V(\mathbf{x}, \boldsymbol{\omega}; j) \in \{0, 1\}$ is 1 iff the closest surface hit by ray $\mathbf{x} + t\boldsymbol{\omega}$ ($t > 0$) is surface $j$.

Sampling $\mathbf{u} = (u_1, u_2, u_3, u_4) \in [0, 1)^4$:
1. $(u_1, u_2) \mapsto (\mathbf{x}, \mathbf{n})$ uniformly by area on surface $i$ (`rskQuad`, `rskSphere`, `rskBox`, `rskCapsule`).
2. $(u_3, u_4) \mapsto \boldsymbol{\omega} = \sqrt{u_3}\cos(2\pi u_4)\mathbf{t}_1 + \sqrt{u_3}\sin(2\pi u_4)\mathbf{t}_2 + \sqrt{1 - u_3}\mathbf{n}$ via Malley's disk method and Duff et al. (2017) ONB (`t1, t2 = buildOnb(n)`), whose PDF is exactly $\cos\theta / \pi$.
3. Estimator: $\hat{F}_{ij} = \frac{1}{N}\sum_{r=1}^N \mathbf{1}[\text{hit}(\mathbf{x}_r + \varepsilon_{\text{off}}\mathbf{n}_r, \boldsymbol{\omega}_r) = j]$. Rays missing all BVH primitives naturally contribute to the implicit open-environment ambient sink $\hat{F}_{i,\text{amb}} = 1 - \sum_j \hat{F}_{ij}$.

We compared three 100% deterministic 4D samplers:
- **SplitMix64 PRNG (`skPrng`):** $O(N^{-1/2})$ baseline.
- **4D Halton (`skHalton4D`):** Radical inverses in coprime bases $(2, 3, 5, 7)$ with deterministic per-surface Cranley–Patterson shift modulo 1.
- **4D Roberts $R_4$ (`skRobertsR4`, Roberts 2018):** Additive Kronecker recurrence $u_k(r) = \{s_k + r / \phi_4^{k+1}\}$ where $\phi_4^5 = \phi_4 + 1$ ($\phi_4 \approx 1.1673039782614187$) — $O(1)$ per sample, zero bit-reversal loops, zero lookup tables.

### 3.3 Reciprocity, Closure & Zero-Preservation under Sinkhorn–Knopp

Raw ray-traced $\hat{F}_{ij}$ satisfies $\sum_j \hat{F}_{ij} \le 1$ by construction, but violates reciprocity ($A_i \hat{F}_{ij} \ne A_j \hat{F}_{ji}$) by sampling noise $O(N^{-1/2})$ to $O(N^{-1})$. Applying Slice 26's `projectSymmetricViewFactors`:
1. Symmetrize area-weighted exchange: $S^{(0)}_{ij} = \frac{1}{2}(A_i \hat{F}_{ij} + A_j \hat{F}_{ji})$.
2. Iterate $S^{(k+1)}_{ij} = d_i S^{(k)}_{ij} d_j$ with $d_i = \sqrt{A_i / \sum_j S^{(k)}_{ij}}$ (closed enclosure, or only when $\sum_j S^{(k)}_{ij} > A_i$ for open enclosures).
3. **Exact zero-preservation:** If surface $i$ and surface $j$ are mutually occluded ($\hat{F}_{ij} = \hat{F}_{ji} = 0$), then $S^{(0)}_{ij} = 0 \implies S^{(k)}_{ij} = 0$ identically for all $k$. Likewise, flat/convex self-view $S_{ii} = 0$ remains strictly zero.

### 3.4 Pose-Dirty Temporal Caching

Each radiative surface caches its last-refreshed `Transform[T]`. On every physics step, `isDirty` checks:
$$\|\mathbf{p}_i - \mathbf{p}_i^{\text{cache}}\|^2 > \delta_p^2 \quad \text{or} \quad 1 - |\mathbf{q}_i \cdot \mathbf{q}_i^{\text{cache}}| > 1 - \cos(\delta_\theta / 2)$$
Static enclosures skip BVH raycasting, Sinkhorn–Knopp, and Gebhart–Oppenheim Cholesky entirely (**0 rays, 0.000 ms**). Moving bodies update only their own `DynamicBvh` proxy via `bvh.update(proxyId, aabb, disp)` and trigger a deterministic refresh.

---

## 4. Empirical Results (`vault/prototypes/cycle104_dynamic_view_factors_proto.nim`)

Compiled and run on Nim 2.4.4 (`-d:release`, `-ffp-contract=off`) across `float64`/`float32`, `--mm:arc`/`--mm:orc`, and `--passC:"-march=native"`.

### 4.1 Analytical Howell Benchmarks & QMC Variance Reduction

**6-Face Closed Unit Cube ($1 \times 1 \times 1$ m, RMS error across all 30 off-diagonal $F_{ij}$, exact $F_{\text{opp}} = 0.1998248957$, $F_{\text{adj}} = 0.2000437761$):**

| Sampler | $N = 64$ RMS | $N = 256$ RMS | $N = 1024$ RMS | $N = 4096$ RMS | Improvement vs PRNG at $N=4096$ |
|---|---|---|---|---|---|
| `skPrng` (SplitMix64) | `2.866e-02` | `1.731e-02` | `8.403e-03` | `4.069e-03` (f64) / `4.074e-03` (f32) | $1.00\times$ |
| `skHalton4D` (bases 2,3,5,7) | `1.001e-02` | `8.200e-03` | `2.453e-03` | **`1.008e-03`** (f64 & f32) | **$4.04\times$ lower RMS** (~$16\times$ fewer rays) |
| `skRobertsR4` ($\phi_4$ lattice) | `1.809e-02` | **`6.471e-03`** | `2.580e-03` | `1.332e-03` (f64 & f32) | **$3.05\times$ lower RMS** (zero bit-reversal) |

**Individual Analytical Benchmarks (`float64` / `float32`):**
- **B1 — Howell C-11 Parallel Plates ($1 \times 1$ m, $c = 1$ m, exact $F_{12} = 0.1998248957$):** `skHalton4D` reaches `6.061e-04` at $N=256$ and `8.587e-04` at $N=1024$; `skRobertsR4` reaches `2.324e-03` at $N=1024$ and `2.201e-03` at $N=4096$.
- **B2 — Howell C-14 Perpendicular Plates ($1 \times 1$ m shared edge, exact $F_{12} = 0.2000437761$):** `skRobertsR4` reaches `8.250e-04` at $N=256$ and `1.802e-03` at $N=1024$ with zero grazing-edge self-hits.
- **B3 — Concentric Spheres ($R_1 = 0.5, R_2 = 1.0$, closed, inward outer wall, exact $F_{12}=1, F_{21}=0.25, F_{22}=0.75$, $N=1024$):**
  - `skRobertsR4`: `F12=1.000000`, `F21=0.250000`, `F22=0.750000`, `err = 0.00e+00` (f64) / `1.90e-08` (f32), `rawRecip = 0.00e+00`, `skIters = 1`.
  - `skHalton4D`: `err <= 9.51e-14` (f64) / `1.90e-08` (f32), `rawRecip = 1.95e-03`, `skClosure = 9.51e-14` (53 iters).
  - `skPrng`: `err <= 8.12e-14` (f64) / `1.90e-08` (f32), `rawRecip = 6.84e-03`, `skClosure = 8.11e-14` (56 iters).
- **B4 — 6-Face Closed Cube ($N=2048$):** `maxDiag = 0.0e+00`, `postRecip = 0.0e+00`, `postClos = 6.64e-14..8.87e-14` (f64) / `1.49e-08` (f32), `maxErr = 4.067e-03` (`skRobertsR4`) vs `1.112e-02` (`skPrng`).

### 4.2 Moving Opaque Baffle / Sliding Shutter & Coupled Thermal PCG (B5)

Two $1 \times 1$ m plates ($z = \pm 0.5$ m, $\varepsilon = 0.85$) with an opaque sliding baffle ($1.1 \times 1.1 \times 0.02$ m, $\varepsilon_3 = 0.95$) sliding from $x = 1.5$ m (0% occlusion) to $x = 0.0$ m (100% occlusion), $N = 2048$ (`skRobertsR4`):

| Occlusion | Baffle $x$ (m) | Raw $F_{12}$ | Sym $F_{12}$ | $W_{12}$ (m²) | $W_{13}$ (m²) |
|---|---|---|---|---|---|
| 0% (open) | `1.50` | `0.208984` | `0.204102` | `0.147614` | `0.022555` |
| 25% closed | `0.75` | `0.162109` | `0.156250` | `0.113678` | `0.174270` |
| 50% closed | `0.50` | `0.074707` | `0.076172` | `0.056749` | `0.272948` |
| 75% closed | `0.25` | `0.009277` | `0.016357` | `0.014543` | `0.346898` |
| 100% closed ($\varepsilon_3=0.95$, single node) | `0.00` | **`0.000000`** | **`0.000000`** | `0.003221`* | `0.380712` |
| 100% closed ($\varepsilon_3=1.0$, blackbody) | `0.00` | **`0.0e+00`** | **`0.0e+00`** | **`0.0e+00`** | — |

*\*See Trap 1 below for why a single-node gray baffle leaks indirect radiosity across its faces and how split-face radiosity cures it to `0.0e+00` even at $\varepsilon_3 = 0.10$!*

**40-Step Coupled Transient (20 closed static + 10 sliding open + 10 open static, $T_0 = (900, 300, 450)$ K, $T_{\text{amb}} = 300$ K, $\Delta t = 1$ s):**
- **Pose-dirty cache:** `11 / 40` refreshes (**29 zero-cost cache hits = 72.5% skip**), `33,792` total rays.
- **Final temperatures:** `(563.028, 332.869, 367.420)` K (f64) / `(563.023, 332.868, 367.425)` K (f32).
- **First-Law energy conservation:** `maxFirstLawRelErr = 6.199e-15` (f64, `maxPcgIters = 12`) / `1.726e-07` (f32, `maxPcgIters = 5`), `hotMonotonicCooling = true`.

### 4.3 Performance & Bitwise Determinism (B6)

On a 10-body mixed scene (6 cube enclosure quads + sphere + rotated box + rotated capsule + interior two-sided baffle, `10,240` rays/refresh):
- **Throughput:** `3.814 ms/refresh` (`2.69 Mrays/s`) in `f64 ARC`; `3.767 ms/refresh` (`2.72 Mrays/s`) in `f32 ARC` (single-threaded; trivially $4\times$–$8\times$ faster across `ForkJoinPool` threads since each surface row `i` is independent).
- **Bitwise Determinism (`ARC SSE2 == ORC SSE2 == ARC -march=native`):**
  - `float64`: **`0x8DA358DFD0E837C2`** (exact across all 3 builds)
  - `float32`: **`0xEA24BB3B31374413`** (exact across all 3 builds)

---

## 5. Traps Caught & Solved Empirically (B7)

1. **Trap 1 — Single-Node Gray Baffle Phantom Transmission (CRITICAL PHYSICS TRAP):**
   - **Symptom:** Even when $F_{12} = S_{12} = 0$ strictly at 100% occlusion, representing an opaque reflective radiation shield ($\varepsilon_3 = 0.10, \rho_3 = 0.90$) as a single radiosity node (`rskBox`) produces **`W12 = 0.059323 m^2`** — **40.2% of the unoccluded open-shutter conductance** leaking straight through solid metal!
   - **Root cause:** In a gray-body radiosity network, a single node $J_3$ redistributes reflected flux $(1 - \varepsilon_3)G_3$ uniformly over *both* faces of the solid shield.
   - **Cure:** Split opaque baffles/shields with $\varepsilon < 1$ into optically disjoint **radiosity patches** ($3^-$ facing $-Z$, $3^+$ facing $+Z$) that share the same bulk **thermal DOF** $T_3$ in `MultiPhysicsCoupler`. Verified empirically: **`W12 = 0.0e+00 m^2`** and **`W(1,3+) = 0.0e+00`** strictly, while $W(1,3^-) = 0.040824$ and $W(2,3^+) = 0.041424$ couple cleanly through $T_3$.
2. **Trap 2 — `queries.raycast` Per-Ray Heap Allocation:**
   - **Symptom:** Live `src/nim_physics/collision/queries.nim:99` allocates `var stack: seq[...] = @[...]` on every raycast call.
   - **Cure:** Fixed-size stack `array[64, tuple[idx: int32, dist: T]]` (`raycastClosestZeroAlloc`) eliminates 100% of per-ray heap allocations, is lock-free/thread-safe for parallel surface sampling, and delivers an immediate **`1.38x` speedup** (`5.184 ms -> 3.769 ms` f64; `5.287 ms -> 3.844 ms` f32 on 10,240 rays with identical `10,240` hits).
3. **Trap 3 — Concave / Hollow Enclosure `t=0` Self-Hit:**
   - **Symptom:** Live `queries.raycastSphere` returns `hit=true, fraction=0.0` when `dot(m,m) - r^2 <= 0` (ray origin inside sphere), breaking inward-facing hollow shells (concentric spheres).
   - **Cure:** For `inward = true` surfaces, compute the **exit root** $t_+ = (-b + \sqrt{b^2 - ac})/a \in [t_{\min}, t_{\max}]$ (`t = 0.499900` exact from $r = 0.5001$ along $+Z$ vs naive `t = 0.000000`), and allow `skipSelf = -1` so concave self-view $F_{22}$ is captured accurately.
4. **Trap 4 — 4D QMC Dimension Independence:**
   - Surface position $(u_1, u_2)$ and hemisphere direction $(u_3, u_4)$ must use independent 4D low-discrepancy dimensions (`skHalton4D` bases 2,3,5,7 or `skRobertsR4` $\phi_4^{-1..-4}$); pairing two 2D sequences correlates position with ray angle. Independent 4D Halton cuts 6-face cube RMS error by **$4.04\times$** over PRNG at $N=4096$.

---

## 6. Preliminary Build Slice 27 Part A API & Invariant Gate Ideas

- **Core Types (generic `T: SomeFloat`, zero-alloc steady state):**
  - `RadSurfaceKind* = enum rskQuad, rskSphere, rskBox, rskCapsule`
  - `RadSurfaceDef*[T: SomeFloat]` (binds to `(kind, own, sub)` thermal DOF — allowing multiple split-face radiosity patches on one solid body! — plus local offset `Transform[T]`, primitive dimensions, `inward`, `twoSidedOccluder`, `emissivity`)
  - `DynamicViewFactorSystem*[T: SomeFloat]` (owns `DynamicBvh[T]`, preallocated `rawF`, `symS`, `wMat`, `wAmb`, `cachedXfs`, `posTol`, `rotCosTol`, `sampler: ViewFactorSamplerKind`, `raysPerSurface: int`)
  - `refreshDynamicRadiativeEnclosure*[T: SomeFloat](c: var MultiPhysicsCoupler[T]; dvf: var DynamicViewFactorSystem[T]; world: PhysicsWorld[T]; ...)` — updates poses from live `PhysicsWorld` / `Articulation` bodies, skips work when `!isDirty()`, runs parallel-safe zero-alloc BVH raycasting per surface row (deterministic row order), projects via `projectSymmetricViewFactors`, builds $\mathbf{W}, \mathbf{w}_a$ via `buildGrayBodyExchangeMatrix`, and updates `c.solidRadiativeEdges` in-place with **0 steady-state allocations**.
- **Proposed Slice 27 Part A Gates (`DVF-1..4`):**
  - `DVF-1`: Howell C-11, C-14, Concentric Spheres ($R_1/R_2=0.5$), and 6-Face Cube accuracy (`RMS < 3e-3` at $N=1024$ Halton4D), exact reciprocity (`<= 1e-13` f64 / `1e-6` f32), and exact diagonal zero on flat/convex faces.
  - `DVF-2`: Moving reflective shield ($\varepsilon = 0.10$, split-face radiosity sharing thermal DOF $T_3$) 0% $\to$ 100% occlusion: monotonic $F_{12}$ drop and **strict `W12 == 0.0`** at 100% occlusion.
  - `DVF-3`: Coupled dynamic-shutter transient inside monolithic thermal PCG: First-Law `relErr <= 1e-12` (f64) / `1e-5` (f32), Second-Law monotonicity, and exact pose-dirty cache hit count on static frames.
  - `DVF-4`: Zero steady-state allocations on cached frames and refresh frames (after warmup) + bitwise-exact `S == T1 == T4 == T8 == ARC == ORC == AVX2` hashes.

---

## 7. References

1. **Modest, M. F. (2013).** *Radiative Heat Transfer*, 3rd ed., Academic Press (Ch. 4–5: View factors, Monte Carlo ray tracing, gray-body enclosure radiosity).
2. **Howell, J. R., Mengüç, M. P., Daun, K., & Siegel, R. (2020).** *Thermal Radiation Heat Transfer*, 7th ed., CRC Press (Catalog C-11, C-14, C-41; reciprocity & closure).
3. **Duff, T., Burgess, J., Christensen, P., Hery, C., Kensler, A., Liani, M., & Villemin, R. (2017).** "Building an Orthonormal Basis, Revisited." *JCGT* 6(1), 1–8.
4. **Ize, T. (2013).** "Robust BVH Ray Traversal." *JCGT* 2(2), 12–27.
5. **Roberts, M. (2018).** "The Unreasonable Effectiveness of Quasirandom Sequences." *Extreme Learning* (Generalized golden ratio $R_d$ Kronecker sequences).
6. **Sinkhorn, R., & Knopp, P. (1967).** "Concerning Nonnegative Matrices and Doubly Stochastic Matrices." *Pacific J. Math.* 21(2), 343–348.
7. **Pharr, M., Jakob, W., & Humphreys, G. (2023).** *Physically Based Rendering*, 4th ed., MIT Press (Malley cosine-weighted hemisphere sampling & Halton QMC).
