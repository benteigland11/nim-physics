# 058 — Two-Way Fluid–Soft Body & Fluid–Articulation Coupling (Cycle 57, Slot 1)

**Cycle:** 57 (Slot 1 — Research, synthesis, vault building)
**Date:** 2026-12-18
**Scope:** Research + empirical Nim prototypes of variational two-way XPBD-PBF coupling between Layer 6 `PbfFluidSystem[T]` and (1) Layer 5 `SoftBody[T]` (tet mesh / cloth) and (2) Layer 3 `Articulation[T]` (Featherstone). All prototypes live in `/tmp/nim_physics_c57/` (scratch, not committed). `src/` was not modified. Every number below comes from a command run in this session on Nim 2.4.4.

---

## 1. Cartograph Audit (search first)

- `.cartograph/departments` → `/home/box/.local/share/cartograph/Departments` and `.cartograph/library` → `Widget_Library` are both linked. Only department: `woodworking` (not relevant). No `cartograph link` needed.
- Library: 28 `universal-*-nim` widgets + 4 `modeling/` woodworking widgets (Python/OpenSCAD, not relevant).

| Widget | Version | Relevance / fit |
|---|---|---|
| `universal-pbf-fluid3d-nim` | 1.0.0 | Core Layer 6 XPBD-PBF, CSR hash, Akinci samplers. Direct reuse. Keyword `akinci` hits here. Planned upgrade to v1.1.0 (Morton, note 057). |
| `universal-featherstone-aba-nim` | 1.0.0 | ABA/RNEA, O(d) `querySpatialImpulseResponse`, O(n) `applyImpulseFullTree`. Direct reuse for articulation reactions. Only other `coupling` keyword hit (inertia coupling block), not fluid coupling. |
| `universal-snh-xpbd-nim` | 1.0.0 | SNH tet XPBD. Reuse for soft elasticity. |
| `universal-cloth-bending-nim` | 1.0.0 | Cloth bending; relevant to cloth–fluid coupling. |
| `universal-spatial-hash3d-nim` | 1.0.0 | Candidate for dynamic boundary neighbor queries; previously rejected for parallel CSR (note 056). |
| `universal-fork-join-pool-nim` | 1.2.0 | `parallelTeam` used by the prototypes' parallel Jacobi passes. |
| `universal-fp-state-hash-nim` | 1.0.0 | State hashing for determinism checks. |
| `universal-bench-stats-nim` | 1.0.0 | `measureAllocDelta` used for the allocation audit. |
| `universal-radix-sort64-nim` | 1.0.0 | Morton re-sort (Slice 15 locality item). |
| `universal-gjk-epa3d-nim` | 1.1.1 | Only `barycentr` keyword hit; not a coupling fit. |
| others (aabb3d, contact-manifold3d, dynamic/static-bvh3d, gen-arena, graph/hypergraph-coloring, heightfield3d, inertia3d, onb3d, quat3d, rigid-rotation, rotational-ccd3d, simd4, swing-twist3d, symplectic-integrators, thin-shell-ccd, union-find) | 1.0.0–1.1.0 | Searched; no fluid–soft or fluid–articulation coupling content. |

Findings: no widget covers buoyancy, Morton codes, soft-body surfaces as fluid boundaries, or fluid coupling. **No fluid–soft or fluid–articulation coupling widget exists.** All universal widgets are Nim.

**Widget plan for Build Slice 15 (proposal only; nothing registered, deployed, released or merged):**
1. `universal-morton3d-nim` v1.0.0 + `universal-pbf-fluid3d-nim` v1.1.0 (carried from note 057).
2. New candidate `universal-fluid-coupling3d-nim` v1.0.0: barycentric Akinci surface binding for deformable meshes, exact shared-vertex generalized inverse mass, canonical ascending-i reaction reduction, and per-link spatial impulse reduction for articulations. Extract only after Slice 15 gates pass.
3. Reuse unchanged: fork-join-pool 1.2.0, fp-state-hash 1.0.0, bench-stats 1.0.0, featherstone-aba 1.0.0, snh-xpbd 1.0.0, cloth-bending 1.0.0.

---

## 2. Literature Basis

Verified this session via web search:
- Akinci, N., Ihmsen, M., Akinci, G., Solenthaler, B., Teschner, M. (2012). "Versatile rigid-fluid coupling for incompressible SPH." *ACM Trans. Graph.* 31(4), Article 62. Momentum-conserving two-way coupling via boundary particles; handles one-layer/thin boundaries. Boundary mass $\Psi_b = \rho_0 / \sum_k W_{bk}$.
- Akinci, N., Cornelis, J., Akinci, G., Teschner, M. (2013). "Coupling elastic solids with smoothed particle hydrodynamics fluids." *Computer Animation and Virtual Worlds* 24(3–4), 195–203. Samples triangulated solid surfaces with boundary particles; adaptively adds samples on expansion and removes on compression.
- Bender, J., Teschner, M. (2019). "Interlinked SPH Pressure Solvers for Strong Fluid-Rigid Coupling." *ACM Trans. Graph.* 38(1), Article 5 (January 2019). Notes that in Akinci-style schemes the boundary-particle velocities of rigid objects are held fixed during the pressure solve, and that Akinci et al. (2013) extended the 2012 concept to elastic solids.

From earlier vault notes (053/054), not re-verified this session: Macklin & Müller (2013) "Position Based Fluids"; Macklin, Müller, Chentanez (2016) XPBD; Featherstone (2008) *Rigid Body Dynamics Algorithms*; Bender et al. survey on position-based simulation.

Design consequence (Akinci 2013): deformable surfaces need boundary samples that follow the surface. Our prototype attaches samples by barycentric coordinates to surface triangles, so samples track deformation without resampling. Adaptive insertion/removal was not prototyped.

---

## 3. Prototype Design

**Soft coupling (`acopl.nim`, `common.nim`).** Surface samples: `bkVertex` (surface vertices), `bkTriCentroid` (one per surface triangle, weights 1/3), `bkTriGrid` (barycentric grid at ~dx spacing). Sample position $x_b = \sum_k w_k x_{v_k}$, optionally inset inward along the current triangle normal by `inset`. Each Jacobi density iteration computes $S_i$ including the soft body's generalized inverse mass. `exactS` accumulates vertex gradients (captures shared-vertex cross terms, per-thread stamp scratch); `approxS` sums $\sum_k w_k^2 m_{v_k}^{-1}$ per sample. Reactions are distributed to vertices by $w_k m^{-1}$, reduced serially in ascending fluid index. Soft constraint sweeps (`solveConstraintsOnce`) run before (`soBefore`) or after (`soAfter`) the coupling iterations.

**Articulation coupling (`artcoupl.nim`).** Link box surfaces sampled with `sampleBoxBoundary` (inset shrinks the sampled box). Reaction impulses are converted to link-frame spatial impulses via `worldPointWrenchInLink`, reduced per link in canonical ascending-i order, and applied with `applyImpulseFullTree`. The pass-A denominator uses the per-link lumped spatial wrench dotted with its impulse response; cross-link coupling terms are **not** included, so the articulation $S$ is approximate. Modes: `amIterImpulse` (apply impulse each iteration and integrate the velocity delta), `amPostImpulse` (accumulate, apply once per substep), `amPostWrench` (convert accumulated impulse to `fExt` for the next ABA step), `amKinematic`.

**Unit trap found:** the positional impulse must be multiplied by $1/\Delta t_{sub}$ to become a velocity impulse. Without it, articulation reactions were far too weak and the chain sank.

**Measurement bug found and fixed:** the link-box submerged-volume routine decomposed each box into 6 negatively oriented tets, so partial submersion was wrong (reported 148% / 0%). After flipping orientation it reproduces 0, 0.25, 0.5, 0.75, 1.0 for axis-aligned planes at h = −0.1, −0.05, 0, 0.05, 0.1 and 0.5 for a 45°-rotated box. Water surface is the 95th-percentile particle y + 0.5 dx; submerged fraction uses exact clipped tet volume over current volume.

**Measurement caveat:** `computeEnergyAndMomentum` reads link velocities `v[]`, which `stepArticulationSE` does not refresh; momentum reads call `recomputeLinkVelocities()` first.

---

## 4. Empirical Results

### 4.1 Soft body: zero-g momentum (off-center 5×5×5 fluid slug, vel (2, 0.1, 0); 0.2 m cube, density 500; |P0| = 31.2890, |L0| = 2.9033; 90 frames)

| Case | max \|dP\| | max \|dL\| |
|---|---|---|
| f64 vertex, E=1e4, inset 0.65 dx | 1.188e-12 | 7.530e-03 |
| f64 centroid | 1.784e-12 | 1.234e-02 |
| f64 grid | 1.070e-12 | 3.230e-03 |
| f32 vertex | 1.018e-03 | 7.530e-03 |
| f32 centroid | 1.395e-03 | 1.234e-02 |
| f32 grid | 1.864e-03 | 3.230e-03 |
| f64 centroid, approx S | 1.152e-12 | 1.167e-02 |
| f64 centroid, soft-before | 1.286e-12 | 1.248e-02 |
| f64 centroid, no soft solve | 6.402e-14 | 1.290e-02 |
| f32 centroid, no soft solve | 5.313e-05 | 1.289e-02 |
| f64 centroid, E=1e5 | 1.393e-12 | 5.108e-01 |
| f64 centroid, 8 substeps | 2.161e-11 | 5.023e-03 |

Earlier E=1e5 runs (no inset): f64 vertex max|dP| 1.612e-12, max|dL| 3.990e-01; kinematic boundary max|dP| 9.895 (expected: fixed boundary absorbs momentum).

Reading: linear momentum is conserved to roundoff in f64 and ~1e-3 in f32. Angular momentum drift at E=1e4 is ~1e-2 and is present even with the soft solve disabled, consistent with the O(dt) positional-shift drift documented in notes 054/056. At E=1e5 the SNH solve dominates (|dL| ~0.5). Isolated soft body (manual loop, earlier this session): E=1e4 max|dL| 2.692e-05 (no spin) / 5.635e-03 (spin); E=1e5 5.615e-01 / 5.610e-01.

### 4.2 Soft body: Archimedes buoyancy (tank 10×8×10, dx 0.05, 300 frames, mean of last 60, damping 0.5)

Inset sweep, f64, centroid unless noted, E=1e4, rho 0.5 (reference 50%):

| Inset | vertex | centroid | grid |
|---|---|---|---|
| 0 | 16.0% | 20.3% | 16.1% |
| 0.25 dx | 24.1% | 31.9% | 24.5% |
| 0.5 dx | 41.7% | 43.9% | 32.2% |
| 0.65 dx | 56.4% | **49.5%** | 37.1% |
| 0.8 dx | 66.8% | 54.5% | 39.4% |

Density / precision matrix, centroid, inset 0.65 dx, E=1e4:

| Case | submerged | reference | error |
|---|---|---|---|
| f64 rho 0.3 | 27.6% | 30% | 2.4 pp |
| f64 rho 0.5 | 49.5% | 50% | 0.5 pp |
| f64 rho 0.8 | 100.0% | 80% | 20.0 pp (max volume error 13.8%) |
| f32 rho 0.3 | 32.7% | 30% | 2.7 pp |
| f32 rho 0.5 | 56.5% | 50% | 6.5 pp |
| f32 rho 0.8 | 100.0% | 80% | 20.0 pp |
| f64 dynPsi, rho 0.5 | 50.8% | 50% | 0.8 pp |
| f64 approx S, rho 0.5 | 49.2% | 50% | 0.8 pp |
| f64 soft-before, rho 0.5 | 48.6% | 50% | 1.4 pp |
| f32 dynPsi, rho 0.5 | 55.2% | 50% | 5.2 pp |
| f32 approx S, rho 0.5 | 55.7% | 50% | 5.7 pp |
| f32 vertex, inset 0.65 | 59.1% | 50% | 9.1 pp |
| f32 grid, inset 0.65 | 43.6% | 50% | 6.4 pp |

rho 0.8 with inset **0.5 dx**: f64 E=1e4 78.9% (err 1.1 pp, max vol err 4.9%); f64 E=1e5 82.4% (err 2.4 pp). With inset 0.65 dx and E=1e5: 90.3%. rho 0.3, E=1e5, inset 0.65: 13.4% (err 16.6 pp), avg surface speed 6.196, max vol err 22.1% — unstable/jittery regime.

Reading: the best inset depends on density. 0.65 dx is best at rho 0.3–0.5; 0.5 dx is better at rho 0.8, where 0.65 dx over-compresses the soft cube (volume error 13.8%) and it sinks. No single inset fits all densities; a density- or pressure-dependent hydrodynamic offset is an open design question. Stiffness: at E=1e5 avg surface speed was 2.791 and volume error 10.3%; E=3e5 was unstable (volume error 106.1%) in the earlier no-inset sweep.

### 4.3 Cloth patch (9×9 vertices, 0.3×0.3 m, centroid samples = 128, areal density 0.6 kg/m², 300 frames)

f64: surface 0.4005, cloth y in [0.4615, 0.4660], 0/81 vertices below surface, max speed 0.0255.
f32: surface 0.4009, cloth y in [0.4618, 0.4666], 0/81 below, max speed 0.0202.

The cloth stayed ~0.06 m **above** the water and never wetted. Cause not diagnosed (possibly drop setup, two-sided Akinci boundary, or insufficient sampling contact). **Cloth–fluid coupling is not validated.**

### 4.4 Articulation: zero-g momentum (3-link chain unless noted, |P0| 31.2890, |L0| 3.0409, 90 frames)

| Case | max \|dP\| | max \|dL\| |
|---|---|---|
| f64 spherical, iter impulse | 1.440e-02 | 2.546e-02 |
| f64 spherical, post impulse | 1.399e-02 | 2.276e-02 |
| f64 spherical, post wrench | 1.146e+00 | 3.526e-02 |
| f64 kinematic boundary | 7.273e+00 | 2.275e-01 |
| f32 iter impulse | 1.441e-02 | 2.545e-02 |
| f32 post impulse | 1.399e-02 | 2.275e-02 |
| f32 post wrench | 1.146e+00 | 3.526e-02 |
| f64 1-link | 2.993e-02 | 5.487e-02 |
| f32 1-link | 2.982e-02 | 5.485e-02 |
| f64 revolute 3-link | 9.226e-03 | 1.668e-02 |
| f64 spherical, 8 substeps | 8.654e-03 | 1.194e-02 |

The post-impulse and post-wrench modes initially exploded to NaN because the accumulated impulse was scaled by $1/\Delta t$ twice; after removing the duplicate factor they are stable. Post-wrench lags one substep: at frame 0 |dP| ≈ 1.14 while the articulation has not yet moved, then recovers (frame 9 |dP| ≈ 0.034).

Isolated spherical chain, no fluid (f64): max|dP| 2.703e-02 and max|dL| 6.136e-02 at 2 substeps; 6.753e-03 / 1.529e-02 at 8 substeps; 1.688e-03 / 3.820e-03 at 32 substeps; 1.778e-02 / 4.902e-02 with zero joint rates. So the coupled |dP| ~1e-2 is at or below the articulation integrator's own drift, and is **not** evidence of coupling leakage — but articulation linear momentum is not conserved to roundoff the way the soft coupling's is.

Response check: `querySpatialImpulseResponse` point velocity on a rotated floating box matched the analytic rigid response and `applyImpulseFullTree` exactly: (0.47100688613194913, −0.8524786363557092, 0.4015697401307957).

### 4.5 Articulation: Archimedes buoyancy (inset 0.5 dx, iter impulse, 300 frames, mean of last 60)

Inset sweep, f64, rho 0.5: 1-link 0.2 m box: 0 → 12.5%, 0.3 dx → 29.2%, 0.5 dx → 44.8%, 0.65 dx → 57.4%. 2-link 0.18×0.14×0.14 spherical: 0 → 4.0%, 0.3 dx → 24.3%, 0.5 dx → 42.5%, 0.65 dx → 56.6%. Small 3-link 0.12×0.10×0.10 at 0.5 dx: 30.7% (only 8 samples/link).

| Case | submerged | reference | error | max \|dq\| last 60 |
|---|---|---|---|---|
| f64 2-link spherical rho 0.3 | 21.3% | 30% | 8.7 pp | 0.5983 |
| f64 2-link spherical rho 0.5 | 42.5% | 50% | 7.5 pp | 0.0818 |
| f64 2-link spherical rho 0.8 | 70.1% | 80% | 9.9 pp | 0.2170 |
| f32 2-link spherical rho 0.3 | 31.2% | 30% | 1.2 pp | 0.3896 |
| f32 2-link spherical rho 0.5 | 61.9% | 50% | 11.9 pp | 0.1804 |
| f32 2-link spherical rho 0.8 | 82.8% | 80% | 2.8 pp | 0.1210 |
| f64 1-link rho 0.3 | 24.1% | 30% | 5.9 pp | — |
| f64 1-link rho 0.5 | 44.8% | 50% | 5.2 pp | — |
| f64 1-link rho 0.8 | 71.2% | 80% | 8.8 pp | — |
| f64 2-link revolute rho 0.5 | 41.5% | 50% | 8.5 pp | 0.1512 |
| f64 2-link post impulse rho 0.5 | 37.7% | 50% | 12.3 pp | 0.5222 |
| f64 2-link post wrench rho 0.5 | 42.6% | 50% | 7.4 pp | 0.1239 |

All runs finite (no NaN). Errors are mostly within ~10 pp, comparable to the ±8% rigid FLD-7 band, but f32 rho 0.5 (11.9 pp) and post impulse (12.3 pp) exceed it. Joint rates had not fully settled in the last 60 frames (up to 0.5983), so joint stability is only partially assessed. Links were not clamped to tank walls; final link x stayed within [0.159, 0.348] of the 0.5 m tank.

### 4.6 Bitwise determinism T = 1, 2, 4, 8 (pool path, 120 frames unless noted) and timing per frame

| Scene | f64 hashes T=1/2/4/8 | match | f64 ms/frame T=1 → 8 |
|---|---|---|---|
| Soft drop, centroid, inset 0.65 | `60321144DF608510` ×4 | yes | 17.662 / 10.025 / 5.773 / 4.894 |
| Soft drop f32 | `DDD1574F8722DD1A` ×4 | yes | 17.045 / 9.595 / 5.580 / 4.714 |
| Soft zero-g f64 (90 frames) | `2604F3E13D482228` ×4 | yes | 1.746 / 1.104 / 1.084 / 1.271 |
| Soft zero-g f32 (90 frames) | `666A54263C58A1F5` ×4 | yes | 1.596 / 1.004 / 0.987 / 1.334 |
| Cloth f64 | `1A29E6DD82A34FB1` ×4 | yes | 16.373 / 9.085 / 5.238 / 4.806 |
| Articulation tank f64, parallel pass A | T1 = T2 = `6D6BDCEB370C6805`; T4 and T8 differ **and change between runs** | **no** | 17.586 / 9.740 / 5.601 / 4.885 |
| Articulation tank f32, parallel pass A | T1 = T2 = `50C79FEA77EB8B47`; T4/T8 differ between runs | **no** | 16.653 / 9.142 / 5.218 / 7.295 |
| Articulation f64, serial pass A | `6D6BDCEB370C6805` ×4 (= pure serial) | yes | 17.619 / 11.224 / 7.853 / 7.270 |
| Articulation f32, serial pass A | `50C79FEA77EB8B47` ×4 (= pure serial) | yes | 16.653 / 10.638 / 7.638 / 14.784 (T=8 outlier, single run) |

ORC release reproduced the soft hashes exactly (drop f64 `60321144DF608510`, f32 `DDD1574F8722DD1A`, zg, cloth) and the serial-pass-A articulation hashes.

Root cause of the articulation failure: `querySpatialImpulseResponse` is declared `art: var Articulation[T]` and writes shared scratch (`impPath`, `fImp`), so concurrent pass-A threads race. Serializing pass A restores determinism but cuts T=8 speedup from ~3.6× to ~2.4× (f64: 17.619 → 7.270 ms). Slice 15 needs per-thread impulse-query scratch (or a non-mutating query) to keep both.

Soft parallel speedup at T=8 is ~3.6× (f64 drop). Timings are single runs on a shared box; treat as indicative.

### 4.7 Allocation audit (`-d:nimAllocStats`, 10 warm-up + 60 measured steps)

| Scene | serial | T=4 | T=8 |
|---|---|---|---|
| Soft drop f64, ARC | 0 (0.00/step) | 1 (0.02/step) | 2 (0.03/step) |
| Soft drop f32, ARC | 0 | 1 | 2 |
| Soft cloth f64, ARC | 0 | 1 | 1 |
| Same, ORC | identical counts | | |
| Articulation f64/f32, ARC and ORC | 240 (4.00/step) | 240 | 240 |

Soft coupling is 0.00 allocs/step serially, but the parallel path shows 1–2 allocations over 60 steps; source not identified. Articulation coupling allocates 4.00/step: the per-substep `newSeq` snapshot buffers (`base0`, `dq0`) and post-mode accumulators, with 2 substeps. A fix moving these into scene fields was written in scratch but **not compiled or measured** before the stop order, so 0.00 allocs/step is **not yet demonstrated** for the articulation coupler.

---

## 5. Preliminary API / Invariant Plan for Build Slice 15

(To be finalized by Cycle 58 Slot 2 pre-flight.)

- `SoftFluidBinding[T]`: sample kind, barycentric indices/weights, rest psi, inset; `buildSoftFluidBinding(sb, fluid, kind)`.
- `FluidSoftCoupler[T]` / `stepFluidWithSoftBodies`: variational density constraint with exact shared-vertex S, serial ascending-i reaction reduction, per-thread stamp scratch (already deterministic).
- `FluidArticulationCoupler[T]` / `stepFluidWithArticulations`: per-link Akinci samples, per-link spatial impulse reduction in canonical order, `applyImpulseFullTree`; iterative-impulse mode as default; post-wrench only as lagged option.
- Invariants: positional→velocity impulse factor $1/\Delta t_{sub}$ applied exactly once; equal-and-opposite reactions; no shared mutable articulation scratch inside parallel passes; preallocated scratch for 0.00 allocs/step; hydrodynamic inset configurable per body.
- Proposed gates (draft): FSC-1 f64 |dP| ≤ 1e-10 soft coupling; FSC-2 |dL| bounded and reported against isolated-body drift; FSC-3 soft buoyancy within ±8 pp for rho 0.3/0.5/0.8 with a documented inset policy; FAC-1 articulation buoyancy within ±10 pp; FAC-2 bitwise T=1..8 with parallel pass A; FAC-3 0.00 allocs/step serial and T=4/8; FSC-4 cloth wetting/floating validated or explicitly deferred.

---

## 6. Open Issues for Cycle 58 (Slot 2 pre-flight)

1. Articulation parallel pass A is nondeterministic (shared scratch in `querySpatialImpulseResponse`).
2. Articulation coupler allocates 4.00/step; fix unmeasured. Soft parallel path shows 1–2 allocations per 60 steps.
3. Inset calibration is density-dependent (soft 0.65 dx good at rho ≤ 0.5, 0.5 dx better at rho 0.8).
4. Articulation S omits cross-link terms.
5. Cloth patch hovered above the water; cloth coupling unvalidated.
6. Soft bodies at E ≥ 1e5 show large angular-momentum drift from the SNH solve and instability at E=3e5.
7. XPBD positional vs velocity-impulse coupling comparison and a fully settled joint-stability study were not completed.
8. Articulation links have no tank-wall containment.
