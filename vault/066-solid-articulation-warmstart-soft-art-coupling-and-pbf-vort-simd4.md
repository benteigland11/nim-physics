# 066 — Persistent Rigid–Articulation Contact Warm-Starting, Direct Soft–Articulation 2-Way Contact (6/6 Couplings) & `Simd4` Vorticity/Overflow Verification

**Cycle:** 65 (Slot 1 — Research, Synthesis & Empirical Prototyping)
**Date:** 2026-12-19
**Target Build Slice:** Build Slice 17 (Cycle 67)
**Status:** Empirically verified on Nim 2.4.4 (`-d:release --threads:on --mm:arc --passC:"-ffp-contract=off"` and `-mavx2`, plus `-d:nimAllocStats`) across `float32`/`float64`. Completes all design & verification prerequisites for Build Slice 17 Pre-Flight (Cycle 66).

---

## 1. Problem Statement & Motivation

Build Slice 16 (`064-slice16-build-results.md`) unified all four physics paradigms (Rigid, Soft, Articulation, Fluid) inside `MultiPhysicsCoupler[T]`, and Cycle 64 (`065-pbf-single-pass-neighbor-search-and-simd4-vectorization.md`) established the `ContigSlab + Simd4` PBF acceleration path. Before freezing Build Slice 17 in Cycle 66, three concrete architectural gaps remained:

1. **Cold-start Rigid–Articulation PGS (`resolveRigidArtContacts`):** Slice 16 clears `c.raContacts` every substep with `jnAcc = 0, jtAcc = 0` and lacks AABB broadphase pre-filtering. For coupled multi-link resting contacts (e.g., an articulated robot standing on a rigid floor, or a rigid stack resting on an articulated platform), cold-start PGS requires 4× more iterations to eliminate tilt and sag.
2. **Missing 6th pairwise coupling (Direct Soft–Articulation 2-way contact):** Among the $\binom{4}{2} = 6$ cross-paradigm pairs (Rigid–Fluid, Soft–Fluid, Articulation–Fluid, Rigid–Soft, Rigid–Articulation, Soft–Articulation), direct **Soft–Articulation** contact is the sole missing link. Without it, a soft deformable body passes straight through articulated robot links unless mediated by fluid particles.
3. **Final two Build Slice 17 PBF unknowns from Note 065:**
   - Vectorizing `pbfVortCurlWorker` and `pbfVortXsphWorker` with the fused $r$-cancelled Wendland C2 `Simd4` kernel + SoA `velX/Y/Z`.
   - Stress-testing `ContigSlab`'s deterministic overflow CSR fallback under heavy forced overflow (`ovCount > 0`) to prove exact neighbor-set equality and bitwise determinism across `T = 1..8` and `SSE2 == AVX2`.

---

## 2. Literature & Reference Engine Synthesis

### 2.1 Persistent Contact Warm-Starting for Featherstone Articulations
- **Featherstone (2008)** (*Rigid Body Dynamics Algorithms*, Ch. 7) & **Mirtich (1996)** (*Impulse-based Dynamic Simulation of Rigid Body Systems*, Ch. 4): Once ABA Pass 2 factors ($I^A, U, D, \text{cholBase}$) are cached, the exact $6\times 6$ link operational-space inverse inertia $K_{l,l}$ is constant during a substep's velocity-level PGS solve, and `applyImpulseFullTree` updates all link velocities in $O(n)$ (or $O(d)$ along the ancestor chain).
- **Catto (2005, 2009, 2014, 2024)** (Box2D / GDC): Persistent contact caching transfers converged normal ($j_n$) and tangential ($j_{t1}, j_{t2}$) impulses across substeps by matching `featureId` (with local-space proximity fallback when `featureId == 0`), clamping warm-started friction to $\|\mathbf{j}_t\| \le \mu j_n$, and **disabling warm-starting on bouncing impacts** ($v_{n,0} < -v_{\text{restThresh}}$) so stored impulses never inject artificial energy into elastic collisions.
- **Duff et al. (2017)** (*Building an Orthonormal Basis, Revisited*, JCGT 6(1)): Re-projecting the previous substep's tangent impulse from `duffOnb(oldNormal)` onto `duffOnb(newNormal)` preserves static friction cleanly as articulated links rotate.
- **Bullet3 (`btMultiBodyConstraintSolver`, Coumans 2014) & NVIDIA PhysX 5 (`PxArticulationReducedCoordinate`):** Both engines warm-start articulated PGS contacts identically to rigid contacts, applying the cached impulse $\mathbf{j}_{\text{ws}} = \alpha_{\text{ws}}(j_n \hat{\mathbf{n}} + j_{t1}\hat{\mathbf{t}}_1 + j_{t2}\hat{\mathbf{t}}_2)$ (typically $\alpha_{\text{ws}} \in [0.85, 1.0]$) before the first PGS iteration using the articulation's impulse propagator.

### 2.2 Direct Soft–Articulation 2-Way Contact (Generalized Inverse Mass)
- **Müller et al. (2020)** (*Detailed Rigid Body Simulation with Extended Position Based Dynamics*, SCA 2020): Two-way coupling between an XPBD particle/vertex (inverse mass $w_i = m_i^{-1}$) and a rigid/articulated body uses the sum of generalized inverse masses $w_{\text{tot}}(\hat{\mathbf{d}}) = w_i + w_{\text{art}}(\hat{\mathbf{d}})$.
- For an articulated link $l$ at contact point $\mathbf{p}$ in world direction $\hat{\mathbf{d}}$, the exact operational-space inverse mass is:
  $$w_{\text{art}}(\hat{\mathbf{d}}) = \mathbf{f}_l(\mathbf{p}, \hat{\mathbf{d}})^T \, K_{l,l} \, \mathbf{f}_l(\mathbf{p}, \hat{\mathbf{d}}), \quad \mathbf{f}_l = \texttt{worldPointWrenchInLink}(a, l, \mathbf{p}, \hat{\mathbf{d}})$$
- Applying equal-and-opposite impulse $+\mathbf{J}$ to soft vertex $i$ ($\Delta \mathbf{v}_i = w_i \mathbf{J}$) and $-\mathbf{J}$ to link $l$ via `applyImpulseFullTree` conserves total linear momentum $\mathbf{P}$ and angular momentum $\mathbf{L}$ across `{Soft, Articulation}` **to machine epsilon** ($\sim 10^{-16}$ in `float64`).
- **Positional penetration under gravity:** Because `stepSoftBody` runs internal XPBD substeps before `resolveSoftArtContacts`, pure velocity-level Baumgarte allows ~3.9 cm steady-state sag under gravity. Adding a **mass-weighted positional pushback** $\Delta \mathbf{p}_i = \alpha_{\text{push}} \frac{w_i}{w_i + w_{\text{art}}(\hat{\mathbf{n}})} \max(0, \text{pen} - \text{slop}) \hat{\mathbf{n}}$ (without altering velocities) cuts steady-state penetration nearly **10×** while preserving the exact static torque deflection on the articulated arm.

---

## 3. Empirical Prototype Results (Nim 2.4.4, Xeon 8-Core)

All prototypes were compiled and run in `/tmp/` against `/workspace/nim-physics/src` with:
`nim c -r -d:release --mm:arc --passC:"-ffp-contract=off"` (plus `-d:nimAllocStats` for allocation checks and `--threads:on` + `-mavx2` for PBF).

### 3.1 Persistent Rigid–Articulation Contact Warm-Starting (Floating-Base 4-Legged Robot, 16 Coupled Contacts)

A floating-base 5-link quadruped (8 kg torso + 4× 1 kg revolute-Z legs, PD `k=120, d=8`, `stepArticulationSE`) standing on a static rigid floor (`mu=0.8`, `g=-9.81 m/s^2`, `subDt=1/120 s`, 240 steps, `float64`). Warm-start cache uses sorted `(artIdx, linkIdx, rBindIdx)` keys, `featureId` match with 2 cm rigid-local spatial fallback, Duff ONB tangent reprojection, and Coulomb cone clamping:

| Solver Variant | `iters` | `wsScale` | Steady `maxPen` (m) | `baseY` (m) | Steady `maxTilt` (deg) | `wsHits` |
|---|---:|---:|---:|---:|---:|---:|
| Cold PGS (Slice 16 baseline) | 1 | 0.00 | `0.004034` | `0.49693` | `0.1640°` | 0 |
| Cold PGS (Slice 16 default) | 4 | 0.00 | `0.003942` | `0.49621` | `0.0178°` | 0 |
| Cold PGS (4× cost) | 16 | 0.00 | `0.003911` | `0.49611` | `0.0018°` | 0 |
| **Warm PGS** | **1** | **0.90** | `0.003926` | `0.49619` | **`0.0180°`** | 3,760 |
| **Warm PGS** | **4** | **0.85** | `0.003912` | `0.49611` | **`0.0030°`** | 3,760 |
| **Warm PGS (recommended)** | **4** | **0.95** | `0.003908` | `0.49610` | **`0.0010°`** | 3,760 |
| **Warm PGS** | **4** | **1.00** | `0.003906` | `0.49609` | **`0.0000°`** | 3,760 |

**Key findings:**
- 1 warm-started iteration (`0.0180°`) matches 4 cold iterations (`0.0178°`).
- 4 warm-started iterations at `wsScale = 0.95` (`0.0010°`) cut tilt **17.8×** vs 4 cold iterations and beat 16 cold iterations (`0.0018°`) at **1/4th the PGS cost**; `wsScale = 1.00` reaches `0.0000°` tilt with 100% cache hit rate (`3,760 / 3,760`).
- **Bounce guard verification:** Seeding a poisoned previous cache entry (`jn = 50.0`) into a high-speed impact (`vn0 = -2.0 m/s`, `e = 0.75`, `mu = 0`) produced `wsHits = 0` and exact restitution **`e_meas = 0.750000000838` (`f64`) / `0.750000000000` (`f32`)**.

### 3.2 Direct Soft–Articulation 2-Way Contact: Exact Conservation, Gravity Deflection & Zero-Alloc

1. **Zero-G Floating-Base Exact Single-Call Conservation** (2-link floating-base articulation + 2×2×2 tetrahedral soft cube, 18 simultaneous vertex contacts, off-center impact, `e = 0.6`, `mu = 0.5`, `posPushFrac = 0`):
   - **`float64`:** `|dP| = 5.088e-16`, `|dL| = 6.939e-17` (machine epsilon).
   - **`float32`:** `|dP| = 7.159e-07`, `|dL| = 6.018e-08` (machine epsilon).
2. **Gravity Soft Cube Dropped on Fixed-Base Articulated Arm** (1 kg soft cube, `E = 3e4 Pa`, dropped on 2 kg revolute-Z arm, `k = 500, d = 40`, 3.0 s; analytical static equilibrium `q_analytic = -0.03139 rad`):
   - `posPushFrac = 0.0`: `q0 = -0.03120 rad`, `maxPenEnd = 0.038848 m`
   - `posPushFrac = 0.5`: `q0 = -0.03198 rad`, `maxPenEnd = 0.007146 m` (5.4× reduction)
   - `posPushFrac = 1.0`: `q0 = -0.03199 rad` (within 1.9% of analytic), **`maxPenEnd = 0.003978 m` (9.8× reduction)**
3. **Steady-State Heap Allocations (`-d:nimAllocStats`, 50 steps of warm-started `solveRigidArt` + `resolveSoftArt`):**
   - **`(allocCount: 0, deallocCount: 0)` — `0.00 allocs/step`**.

### 3.3 Two Engineering Traps Caught by Prototyping
1. **`computeAba` prerequisite for `precomputeSpatialInvInertia`:** Calling `precomputeSpatialInvInertia` before `computeAba` has populated Pass 2 factors produces zero inverse inertia ($K_{l,l} = 0$) and silent zero impulses. Inside `MultiPhysicsCoupler`, `stepArticulationSE` / `stepArticulationRk4ZeroAlloc` always calls `computeAba` first, and standalone tests/helpers must ensure `computeAba` has run before querying $K_L$.
2. **Explicit RK4 vs Implicit PD Stability:** `stepArticulationRk4ZeroAlloc` evaluates joint spring-dampers explicitly; stiff PD joints with $|h \cdot d / I| > 2.78$ diverge under RK4, whereas `stepArticulationSE` uses unconditionally stable implicit PD (`dtImplicit = subDt`). Robots with stiff PD servos should use `useArtRk4 = false` (implicit SE) or smaller `subDt`.

### 3.4 `ContigSlab` Forced-Overflow Stress Test & Fused Wendland C2 `Simd4` Vorticity/XSPH

Benchmarked with `nim c -r -d:release --threads:on --mm:arc --passC:"-ffp-contract=off"` (SSE2) and `-mavx2` (AVX2), 8-rep mean:

| Scene | `maxSlab` | `maxCnt` | Overflow Particles / Entries | `cntMis` / `setMis` | Vort+XSPH `T=1` (Scalar → `Simd4`) | Vort+XSPH `T=8` (Scalar → `Simd4`) | `T=1 == T=8` & `SSE2 == AVX2` Hash |
|---|---:|---:|---|---:|---:|---:|---|
| `f32 16k` normal | 96 | 44 | `0 / 0` | `0 / 0` | `10.44 → 5.90 ms` (**`1.77×`** SSE2) / `9.40 → 5.75 ms` (**`1.64×`** AVX2) | `1.83 → 1.28 ms` (**`1.43×`**) / `1.87 → 1.21 ms` (**`1.55×`**) | `EFAF26B2033D186F` (exact) |
| `f32 16k` **OVERFLOW** | **16** | 44 | **`16,158 (98.6%) / 259,903`** | **`0 / 0`** | `9.33 → 7.49 ms` (`1.24×`) | `1.69 → 1.42 ms` (`1.19×`) | `8BCE0E03C6072CBF` (exact) |
| `f32 32k` normal | 96 | 44 | `0 / 0` | `0 / 0` | `19.77 → 12.05 ms` (**`1.64×`**) / `19.40 → 11.77 ms` (**`1.65×`**) | `3.42 → 2.17 ms` (**`1.58×`**) / `3.29 → 2.12 ms` (**`1.55×`**) | `9C314D365623C208` (exact) |
| `f64 16k` normal | 96 | 44 | `0 / 0` | `0 / 0` | `7.64 → 7.96 ms` (`0.96×`) / `7.44 → 7.55 ms` (`0.98×`) | `1.53 → 1.53 ms` (`1.00×`) / `1.48 → 1.49 ms` (`0.99×`) | `7ECAC168C3D3A02F` (exact) |

**Key findings:**
- Even with **98.6% of particles overflowing** (`259,903` overflow entries), `ContigSlab` achieves `cntMis = 0`, `setMis = 0`, and 100% bitwise-identical hashes across `T=1 == T=8` and `SSE2 == AVX2`.
- Fused $r$-cancelled Wendland C2 `Simd4` Vorticity+XSPH delivers **`1.55–1.77×`** speedup in `float32` (`3.29 → 2.12 ms` at 32k `T=8`) and `0.98–1.00×` parity in `float64` (confirming that `float32` gets the major SIMD win while `float64` can use either `Simd4` or scalar $r$-cancelled with identical `SSE2 == AVX2` determinism).
- **Updated 32k `f32` `T=8` end-to-end projection:** `5.15 ms` (`ContigSlab`) + `4.87 ms` (`Simd4` 4-iter solver) + `2.12 ms` (`Simd4` Vort+XSPH) + `~0.5 ms` (grid+pack) = **`~12.6 ms` (~79 FPS)** vs `34.89 ms` (28.7 FPS) baseline — a **`2.77×`** end-to-end speedup.

---

## 4. Cartograph Registry Audit

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists; no physics department.
- **Widgets searched & verified on disk (`.cartograph/library/universal/`, Nim supported in all):**
  1. **`universal-onb3d-nim`** (`src/onb3d_lib.nim`): **DIRECT REUSE.** `duffOnb` + tangent-plane reprojection for Rigid–Articulation warm-start cache and Soft–Articulation friction basis.
  2. **`universal-featherstone-aba-nim` v1.1.0** (`src/featherstone_aba_lib.nim`): **DIRECT REUSE.** Precomputed `K_L`, `applyImpulseFullTree`, `ArtRk4Scratch`.
  3. **`universal-contact-manifold3d-nim`** (`src/contact_manifold3d_lib.nim`): **DIRECT REUSE.** `featureId` tracking enables exact Rigid–Articulation manifold point matching.
  4. **`universal-simd4-nim`** (`src/simd4_lib.nim`): **DIRECT REUSE.** `Float4[T]`, `splat4`, `set4`, `unpack4`, `sqrt4`, `max4` for `ContigSlab` filter + `Simd4` PBF Pass A/B/Vort/XSPH.
  5. **`universal-fork-join-pool-nim`** (`src/fork_join_pool_lib.nim`): **DIRECT REUSE.** `parallelFor` for all parallel PBF passes.
  6. **`universal-pbf-fluid3d-nim` v1.1.0** (`src/pbf_fluid3d_lib.nim`): **UPGRADE CANDIDATE → `v1.2.0` in Build Slice 17** (add `ContigSlab` with deterministic overflow fallback + fused Wendland C2 `Simd4` Pass A/B/Vort/XSPH).
  7. **`universal-fluid-coupling3d-nim` v1.1.0** (`src/fluid_coupling3d_lib.nim`): **SUFFICIENT AS-IS** (reused without breaking changes).

---

## 5. Build Slice 17 API Spec & Numerical Invariant Test Plan (Feeding Cycle 66 Pre-Flight)

### 5.1 `MultiPhysicsConfig[T]` Additions (`src/nim_physics/fluid/multiphysics_world.nim`)
```nim
enableRigidArtWarmStart*: bool     # Default true
rigidArtWarmStartScale*: T         # Default T(0.95)
rigidArtRestitutionThresh*: T      # Default T(0.25) m/s (skip warm-start on bounces)
enableSoftArtContact*: bool        # Default true (completes 6/6 pairwise couplings)
softArtPgsIters*: int              # Default 6
softArtBaumgarte*: T               # Default T(0.2)
softArtSlop*: T                    # Default T(0.0005)
softArtPosPushFrac*: T             # Default T(0.8) (mass-weighted positional pushback)
softArtFriction*: T                # Default T(0.5)
softArtRestitution*: T             # Default T(0.1)
```

### 5.2 `MultiPhysicsCoupler[T]` Scratch Additions (Zero-Alloc)
- `raWarmCache: RaWarmCache[T]` (double-buffered `prev` / `curr` sorted by `(artIdx, linkIdx, rBindIdx)`, pre-allocated capacity, swapped in $O(1)$ per substep).
- `saContacts: seq[SaContact[T]]` (pre-allocated capacity, `setLen(0)` per substep, AABB-filtered via `overlaps(linkAabb, sbAabb)`).
- `resolveRigidArtContacts` adds `overlaps(linkAabb, rAabb)` broadphase pre-filter before `collideShapes`.

### 5.3 Verification Gates for Build Slice 17 (`tests/test_slice17_*.nim`)
1. **`RA-WS-1` (Quadruped Standing Convergence):** Warm-started `iters=4, ws=0.95` reduces steady tilt by $\ge 10\times$ vs cold `iters=4` and matches/beats cold `iters=16`.
2. **`RA-WS-2` (Bounce Guard & Conservation):** High-speed impact (`vn0 < -0.25`) skips warm-starting even with populated cache, preserving `e = 0.75` to `< 1e-6` and `|dP|, |dL| < 1e-13` (`f64`).
3. **`SA-1` (Zero-G Soft–Articulation Conservation):** Off-center multi-vertex impact on 2-link floating-base articulation conserves `|dP| < 1e-13`, `|dL| < 1e-13` (`f64`) and `< 1e-5` (`f32`).
4. **`SA-2` (Gravity Soft–Articulation Arm Deflection):** Soft cube dropped onto PD-controlled articulated arm matches analytical static deflection within 5% and keeps steady penetration `< 0.008 m`.
5. **`SA-3` (6/6 Unified MultiPhysicsCoupler Zero-Alloc & Determinism):** All 6 pairwise couplings active simultaneously under `-d:nimAllocStats` yield `0.00 allocs/step` and bitwise-identical hashes across `serial == T=1,2,4,8` and `ARC == ORC`.
6. **`PBF-SLAB-1..4` (ContigSlab + Simd4 Full Pipeline):** `countMismatch == 0` & exact set equality under both normal (`maxSlab=96`) and forced overflow (`maxSlab=16`), `0.00 allocs/step`, bitwise-identical hashes across `T=1..8` & `SSE2 == AVX2`, and `>= 2.2×` end-to-end speedup on `pbf_morton_mixed_32k` at `T=8`.
