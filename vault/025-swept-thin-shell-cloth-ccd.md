# 025 — Swept Thin-Shell & Cloth Continuous Collision Detection (VF & EE CCD)

**Cycle:** 24 (Slot 0 — Research Wake, targeting Build Slice 7 at Cycle 27)
**Date:** 2026-12-17
**Compiler / Verification Environment:** Nim 2.4.4, GCC 14.2.0 (x86-64, `--passC:"-ffp-contract=off"`), `-d:release --mm:arc -d:nimAllocStats`.
**Prototypes:** `vault/prototypes/cycle24_cloth_ccd_proto.nim`, `vault/prototypes/cycle24_cloth_ccd_verify.nim`.

---

## 1. Problem Statement & Motivation

In `nim-physics` Layer 5 (`src/nim_physics/soft/xpbd.nim`), current self-collision uses discrete end-of-substep particle–particle sphere repulsion via `SpatialHash3D` with minimum distance `2 * vertexRadius`. That fails on thin shells and cloth in two fundamental ways:
1. **Interior / edge pass-through:** Whenever triangle edge length exceeds `2 * vertexRadius` (standard for any cloth mesh), a vertex or crossing edge passes straight through the interior of a triangle or between two edges without any vertex pair coming within `2 * vertexRadius`.
2. **High-speed tunneling:** Discrete end-of-substep checks miss fast trajectories (`|v| * h > thickness`), and even when penetration is detected late, an end-of-substep normal can point to the *wrong* side of the cloth, pushing the vertex further through instead of restoring non-intersection.

To guarantee intersection-free thin-shell and cloth simulation in both `float32` and `float64` with **zero steady-state heap allocations**, we need continuous **Vertex–Face (VF)** and **Edge–Edge (EE)** collision detection paired with momentum-conserving XPBD contact projection.

---

## 2. Literature Comparison: Cubic Coplanarity vs Tight Inclusion vs Additive CCD

### 2.1 Cubic Coplanarity Root-Finding (Provot 1997; Bridson et al. 2002)
Solves the cubic coplanarity determinant $\det(x_1(t)-x_0(t),\,x_2(t)-x_0(t),\,x_3(t)-x_0(t)) = 0$ for $t \in [0, 1]$, then evaluates point–triangle or segment–segment distance at each real root.
- **Fundamental failure modes:**
  1. **Coplanar / parallel motion:** When all 4 vertices move in a common plane (e.g., cloth sliding flat on a table or two coplanar triangles colliding edge-on), $\det(t) \equiv 0$ identically; standard root brackets miss the entry time completely.
  2. **Finite-thickness grazing ($\xi > 0$):** Two primitives can come within thickness $\xi$ without ever becoming coplanar ($\det(t) \neq 0$ for all $t \in [0, 1]$), causing guaranteed **false negatives**.
  3. **Floating-point catastrophic cancellation:** Wang et al. (2021) showed cubic solvers produce large false-negative counts on a 59M-query benchmark.

### 2.2 Tight Inclusion CCD (Wang, Ferguson, Schneider, Panozzo, SIGGRAPH 2021, ACM TOG 40(4))
Reformulates VF and EE CCD as an origin-inclusion problem $0 \in F([t_0,t_1] \times [u_0,u_1] \times [v_0,v_1])$ using exact floating-point rounding error bounds $\text{err} = \text{filter} \cdot \max(|x|, 1)^3$ and axis-aligned minimum separation $\text{ms}$:
- Reference `Tight-Inclusion` constants (`interval_root_finder.cpp`):
  - `float64`: `vffilter = 6.661338147750939e-15` (no ms) / `7.549516567451064e-15` (with ms); `eefilter = 6.217248937900877e-15` / `7.105427357601002e-15`.
  - `float32`: `vffilter = 3.576279e-06` (no ms) / `4.053116e-06` (with ms); `eefilter = 3.337861e-06` / `3.814698e-06`.
- **Critical `float32` scaling trap:** Because $\text{err} \propto \max(|x|, 1)^3$, evaluating Tight Inclusion in raw world coordinates at $100\text{ m}$ blows up the `float32` error box to $\sim 4\text{ m}$. Shifting all 8 stencil points by `-a0` (stencil-local origin) reduces $\max(|x|, 1)$ to primitive scale ($\sim 1\text{ m}$), keeping `err` at $\sim 4 \times 10^{-6}\text{ m}$.
- **Geometry nuance:** Tight Inclusion's `ms` is an **$L_\infty$ cube** $[-\text{ms}, +\text{ms}]^3$ (corners at Euclidean radius $\sqrt{3}\,\text{ms}$), not an $L_2$ sphere of radius $\xi$.
- **Strengths:** Provably zero false negatives even at $\xi = 0$, and runs with **0 heap allocations** using a fixed-capacity stack min-heap (512 `TiBox[T]` slots).
- **Weaknesses:** 5.6×–6.3× slower than Additive CCD (`1.7–3.4 µs/query`), and returns `toi` only (needs an extra closest-point evaluation for barycentric weights & normal).

### 2.3 Additive CCD (ACCD — Li et al., SIGGRAPH 2021, *Codimensional Incremental Potential Contact*, ACM TOG 40(4), Algorithm 1)
Iterative conservative advancement directly on Euclidean $L_2$ squared distance $d^2(x)$ (via Ericson 2005 §5.1.5 VF Voronoi & §5.1.9 EE segment–segment kernels):
1. Shift all 8 stencil vertices by `-a0` for stencil-local precision.
2. Center relative displacements: $\bar{p} = \frac{1}{4}\sum_{i=0}^3 p_i$, $p_i \leftarrow p_i - \bar{p}$, tightening the Lipschitz velocity bound:
   - VF: $l_p = \|p_0\| + \max(\|p_1\|, \|p_2\|, \|p_3\|)$
   - EE: $l_p = \max(\|p_0\|, \|p_1\|) + \max(\|p_2\|, \|p_3\|)$
3. Cancellation-safe gap to offset surface $\xi \ge 0$: $\text{gap}(d^2, \xi) = (d^2 - \xi^2) / (\sqrt{d^2} + \xi) = d - \xi$.
4. Conservative lower-bound accumulation: advance $x_i \leftarrow x_i + t_l p_i$ with $t_l = 0.9 \cdot \text{gap} / l_p$ (initial step $t_l = (\text{gap}_0 - g)/l_p$), terminating with `hit = true` at the safe lower-bound `toi = t` as soon as `t > 0` and `gap < g`, or `hit = false` as soon as `t > tMax`.

**Critical Adaptation for Single-Pass XPBD (`gCap`):**
In C-IPC (Li et al. 2021), ACCD sets $g = s \cdot \text{gap}_0$ (e.g. $s = 0.1$) because it runs inside a barrier line search. In single-pass XPBD collision detection, uncapped $g = 0.1 \cdot \text{gap}_0$ causes conservative false positives when two primitives start $0.5\text{ m}$ apart and graze past each other at $4\text{ cm}$ distance (`4 cm < 5 cm`). Capping the stopping gap to $g = \min(s \cdot \text{gap}_0,\; g_{\max})$ with $g_{\max} = \max(10^{-4}\text{ m},\; 0.1\,\xi)$ preserves the exact conservative lower-bound TOI guarantee (zero false negatives, zero TOI overshoots) while driving false positives to **0** on grazing passes.

---

## 3. Empirical Nim 2.4.4 Benchmark & Accuracy Results

### 3.1 Analytical & Adversarial Cases (`cycle24_cloth_ccd_proto.nim`, `-d:release --mm:arc`)
| Test Case | Ground Truth TOI | ACCD (`f32` / `f64`) | Fixed-Stack TI (`f32` / `f64`) | Cubic Coplanarity |
| --- | :---: | :---: | :---: | :---: |
| **T1:** High-speed VF (`50 m/s`, `dz = 0.833 m`, `xi = 0`) | `0.500000` | `0.450000` (2 iters, safe lower bound) | `0.499023` (256 iters) | `0.500000` (after bisection fix) |
| **T1b:** High-speed VF (`xi = 2 mm`) | `0.497600` | `0.447840` (2 iters, safe lower bound) | `0.497070` | misses finite-thickness grazing |
| **T2:** High-speed EE Scissor | `0.370000` | `0.333000` (2 iters) | `0.369873` (256 iters) | `0.370000` |
| **T3:** Coplanar VF Slide (`det === 0` everywhere) | `0.500000` | `0.450000` (2 iters) | `0.499988` / `0.499999` | **`hit = false` (FALSE NEGATIVE)** |
| **T4:** Large Coords (`1e5 m` shift, `xi = 2 mm`) | `0.498000` | `0.448200` (2 iters) | `0.492188` (256 iters) | — |

### 3.2 Randomized 4,000-Query Stress Test vs Exact $L_2$ Oracle (`cycle24_cloth_ccd_verify.nim`, `xi = 1 mm`, `gCap = 1e-4`)
| Method | Precision | Query Type | Hits / Oracle | False Neg (FN) | False Pos (FP) | TOI Overshoot | Avg Iters | Time (ns/q) | Heap Allocs |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **ACCD (capped `g=1e-4`)** | `float32` | VF (2,000) | `90 / 90` | **0** | **0** | **0** | `5.16` | **308.2** | **0** |
| **ACCD (capped `g=1e-4`)** | `float32` | EE (2,000) | `258 / 258` | **0** | **0** | **0** | `8.54` | **547.5** | **0** |
| **ACCD (capped `g=1e-4`)** | `float64` | VF (2,000) | `90 / 90` | **0** | **0** | **0** | `5.16` | **333.4** | **0** |
| **ACCD (capped `g=1e-4`)** | `float64` | EE (2,000) | `258 / 258` | **0** | **0** | **0** | `8.54` | **540.7** | **0** |
| **Tight Inclusion (fixed-stack)** | `float32` | VF / EE | $L_\infty$ cube | **0** | 6 / 14 ($L_\infty$) | — | `24.2 / 49.5` | `1726.6 / 3448.7` | **0** |
| **Tight Inclusion (fixed-stack)** | `float64` | VF / EE | $L_\infty$ cube | **0** | 6 / 14 ($L_\infty$) | — | `24.2 / 49.5` | `1750.8 / 3440.1` | **0** |
| **Cubic Coplanarity (fixed)** | `float32` | VF / EE | `90 / 90`, `254 / 258` | **0 / 4** | 0 / 0 | — | 1 | `275.9 / 281.6` | 0 |
| **Cubic Coplanarity (fixed)** | `float64` | VF / EE | `90 / 90`, `254 / 258` | **0 / 4** | 0 / 0 | — | 1 | `366.3 / 374.5` | 0 |

**Key Takeaways:**
1. **Capped-gap ACCD is the clear primary runtime solver for `nim-physics` Layer 5:** 0 false negatives, 0 false positives, 0 TOI overshoots, 0 heap allocations, ~`310–548 ns/query` (5.6×–6.3× faster than Tight Inclusion), native Euclidean $L_2$ thickness $\xi$, and directly yields barycentric weights $(w_0, w_1, w_2)$ / $(s, t)$ and pre-impact normal $\hat{n}$ at `toi`.
2. **Fixed-stack Tight Inclusion** is worth shipping alongside ACCD as an exact zero-thickness ($\xi = 0$) verification oracle and optional high-rigor predicate (still 0 heap allocations).
3. **Cubic Coplanarity is rejected** — even with an exact bisection root-finder, it suffers false negatives on both coplanar sliding (`T3`) and finite-thickness non-coplanar EE grazing (`4 / 258` missed hits).

---

## 4. Integration Architecture for `nim-physics` Layer 5 (`soft/`)

1. **Surface Topology on `SoftBody[T]`:**
   - Store `tris*: seq[array[3, int32]]` and canonical deduplicated `surfEdges*: seq[array[2, int32]]` (each edge ordered `a < b`, sorted lexicographically).
   - Populated automatically by `initClothSoftBody` from `ClothMesh.tris` (and optionally boundary faces for tet meshes).
2. **Swept Broadphase (Reusing Cartograph `universal-dynamic-bvh3d-nim`):**
   - For high-speed cloth, `SpatialHash3D` with cell size `2 * vertexRadius` degrades when a vertex sweeps many cells in one substep.
   - Maintain reusable `triBvh: DynamicBvh3D[T]` and `edgeBvh: DynamicBvh3D[T]` in `SoftScratch[T]`, updating each leaf with the swept AABB `merge(aabb(prevLocalPos), aabb(localPos))` expanded by `thickness = 2 * vertexRadius`.
   - Filter out topologically adjacent primitives (VF: `v in tri`; EE: shared endpoint) and sort candidate pairs canonically `(v, triIdx)` / `(eA, eB)` for bitwise determinism.
3. **Pre-Impact Normal & Momentum-Conserving XPBD Projection:**
   - On an ACCD hit at conservative `toi` (where $d(\text{toi}) > \xi$, guaranteed non-penetrating), compute the **entry-side unit normal** $\hat{n} = \text{normalize}(p_A(\text{toi}) - p_B(\text{toi}))$ and barycentric weights $(w_0, w_1, w_2)$ or $(s, t)$.
   - Project end-of-substep `localPos` so $\hat{n} \cdot (p_A(1) - p_B(1)) \ge \xi$:
     - VF: $W = m_v^{-1} + \sum_{k=0}^2 w_k^2 m_{f_k}^{-1}$, $\lambda = -C / W$, $\Delta v = +\lambda m_v^{-1} \hat{n}$, $\Delta f_k = -\lambda w_k m_{f_k}^{-1} \hat{n}$.
     - EE: $W = (1-s)^2 m_{a_0}^{-1} + s^2 m_{a_1}^{-1} + (1-t)^2 m_{b_0}^{-1} + t^2 m_{b_1}^{-1}$, $\lambda = -C / W$, applying weighted impulses to all 4 endpoints.
   - Because $\sum \text{weights} = 0$, linear momentum is conserved to machine precision (`~1e-6` f32 / `~1e-15` f64).
   - Apply Müller (2020) §3.5 positional Coulomb friction on relative tangential displacement after normal projection.

---

## 5. Cartograph Search, Reuse & Extraction Plan

- **Searched:** `.cartograph/departments/` (only `woodworking`; no physics/collision department) and `.cartograph/library/` via `rg -i "ccd|continuous|swept|cloth|triangle|interval|cubic|root" --glob "widget.json"`.
  - Found `universal-cloth-bending-nim` (dihedral/isometric bending only) and `universal-gjk-epa3d-nim` (static/convex GJK/EPA, no VF/EE thin-shell CCD). No existing VF/EE CCD or closest-point-on-triangle widget exists in Cartograph.
- **Reuse in Build Slice 7:** `universal-dynamic-bvh3d-nim` (already installed in `cg/universal_dynamic_bvh3d_nim`) for swept triangle/edge broadphase in `SoftScratch[T]`.
- **Extract in Build Slice 7:** `universal-thin-shell-ccd-nim` (domain `universal`, language `nim`) — portable, zero-dep, zero-alloc generic `T: SomeFloat` module exporting `closestPointOnTriangle`, `closestPointsSegmentSegment`, `accdVertexFace`, `accdEdgeEdge`, `tiVertexFace`, and `tiEdgeEdge`.

---

## 6. Proposed Verification Gates (for Build Slice 7)

- **CCD-1 (Zero False Negatives & Zero TOI Overshoot):** 2,000 random VF + 2,000 random EE queries vs exact `float64` $L_2$ oracle: `FN == 0`, `overshoot == 0` in both `float32` and `float64`.
- **CCD-2 (Coplanar, High-Speed & Large-Coordinate Invariance):** T1–T4 (high-speed VF pass-through, EE scissor, coplanar `det === 0` slide, `1e5 m` shifted stencil) all hit with safe lower-bound TOI in both `float32` and `float64`.
- **CCD-3 (Zero-Allocation Narrowphase):** `-d:nimAllocStats` confirms `allocCount == 0` over 4,000 ACCD and fixed-stack TI queries.
- **CCD-4 (Cloth Tunneling & Momentum Conservation):** High-speed projectile vertex / crossing cloth sheets in `stepSoftBody` with `enableSweptCcd = true`: 0 triangle pass-throughs (where discrete spatial hash tunnels), linear momentum conserved to `< 1e-5` (`f32`) / `< 1e-13` (`f64`), and bitwise deterministic state hash.

---

## 7. References

1. M. Li, D. M. Kaufman, C. Jiang, "Codimensional Incremental Potential Contact" (C-IPC), *ACM Trans. Graph.* (SIGGRAPH 2021), 40(4), Algorithm 1 (Additive CCD).
2. B. Wang, Z. Ferguson, T. Schneider, X. Jiang, M. Attene, D. Panozzo, "A Large-Scale Benchmark and an Inclusion-Based Algorithm for Continuous Collision Detection", *ACM Trans. Graph.* (SIGGRAPH 2021), 40(4); reference repo `Continuous-Collision-Detection/Tight-Inclusion`.
3. C. Ericson, *Real-Time Collision Detection*, Morgan Kaufmann, 2005 (§5.1.5 Closest Point on Triangle, §5.1.9 Closest Points of Two Line Segments).
4. R. Bridson, R. Fedkiw, J. Anderson, "Robust Treatment of Collisions, Contact and Friction for Cloth Animation", *ACM Trans. Graph.* (SIGGRAPH 2002), 21(3).
5. M. Müller, M. Macklin, N. Chentanez, S. Jeschke, T.-Y. Kim, "Detailed Rigid Body Simulation with Extended Position Based Dynamics", *Computer Graphics Forum* (SCA 2020), §3.5.
