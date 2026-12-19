# 074 — Persistent Soft–Articulation Contact Warm-Starting (`SaWarmCache[T]`) & Unified Multiphase XSPH / Cohesion in `MultiPhysicsCoupler[T]`

- **Cycle:** 73 (Slot 1 — Research & Synthesis for Build Slice 19)
- **Date:** 2026-12-19
- **Status:** Empirically verified in Nim 2.4.4 (`float64` & `float32`, SSE2 ARC, AVX2 ARC, SSE2 ORC, `-d:nimAllocStats`, `--passC:"-ffp-contract=off"`)
- **Prototypes:**
  - `vault/prototypes/cycle73_sa_warmstart_proto.nim`
  - `vault/prototypes/cycle73_mp_xsph_cohesion_proto.nim`

---

## 1. Motivation & Context

Build Slice 17 (`068`) shipped persistent Rigid–Articulation contact warm-starting (`RaWarmCache[T]`) and direct Soft–Articulation two-way contact (`resolveSoftArtContacts`, completing 6/6 pairwise couplings), while Build Slice 18 (`072`) shipped Multiphase Volume-Fraction XPBD-PBF, All-Paradigm Frame-Level CFL (Design A+), and Unified 4-Paradigm `ContigSlab + Simd4`. Two high-leverage gaps remained inside `src/nim_physics/fluid/multiphysics_world.nim`:

1. **Cold-Started Soft–Articulation Contacts:** `resolveSoftArtContacts` currently resets `jnAcc = 0, jt1Acc = 0, jt2Acc = 0` every substep, forcing multi-contact soft-body grasping/draping against Featherstone articulations to pay high PGS iteration counts or suffer joint-angle sag and friction creep. Furthermore, All-Paradigm CFL (Slice 18) can abruptly change `subDt` by 2×–4× between frames, creating a subtle **variable-`subDt` Baumgarte + warm-start trap**.
2. **Missing Fluid–Fluid XSPH, Vorticity Confinement & Inter-Phase Cohesion in `MultiPhysicsCoupler[T]`:** Standalone `pbf_solver.nim` executes Cleary harmonic-mean multiphase XSPH, symmetric Akinci `cohesionMatrix`, and vorticity confinement (`pbfSlabMultiphaseVortXsphWorker` + CSR), whereas `stepMultiPhysicsImpl` stops after Step 6 (PBF density/lambda/dx), Step 7 (single-phase uniform `surfaceTensionGamma`), and Step 8 (fluid–solid boundary viscosity & adhesion).

This note resolves both bottlenecks with zero-allocation, bitwise-deterministic, cross-ISA-verified algorithms ready for Cycle 74 (Slot 2 Pre-Flight) and Build Slice 19.

---

## 2. Pillar 1: Persistent Soft–Articulation Contact Warm-Starting (`SaWarmCache[T]`)

### 2.1 Algorithmic Design (Zero-Alloc Two-Pointer Merge, $O(C_{\text{prev}} + C_{\text{curr}})$)

Unlike rigid–rigid manifolds (which require geometric feature matching), every soft–articulation contact in `resolveSoftArtContacts` is uniquely and deterministically identified by the 4-tuple `(aIdx, lIdx, sIdx, vIdx)`, and the contact generation loop naturally visits contacts in **strictly ascending lexicographical order** of that tuple!

- **Canonical 64-bit packed key:**
  $$\text{key} = (\text{uint64}(a) \ll 48) \mid (\text{uint64}(l) \ll 36) \mid (\text{uint64}(s) \ll 24) \mid (\text{uint64}(v) \& \text{0xFFFFFF})$$
  (supports up to 65,535 articulations, 4,095 links/art, 4,095 soft bodies, 16.7M vertices/soft body).
- **Double-buffered sorted `seq[SaWarmEntry[T]]`** (`saWarmPrev`, `saWarmCurr`):
  - Because `saWarmCurr` is emitted in strictly ascending key order, `saWarmPrev` is **already sorted** on the next substep—**no hash table, no `sort()`, and no $O(C^2)$ scan**. A single cursor `prevCursor` advances monotonically through `saWarmPrev` in $O(C_{\text{prev}} + C_{\text{curr}})$ with **0 heap allocations**.
- **Tangent reprojection (Duff 2017 ONB):** Stores world-space tangent impulse `jtWorld = jt1 * t1 + jt2 * t2` (mirroring `RaWarmEntry[T]` in `066`), reprojecting onto the new contact's tangent plane `(t1, t2)` and clamping to the Coulomb disk `|jt| <= mu * jn`.
- **Two Critical Traps Caught Empirically:**
  1. **Trap 1 — XPBD Resting-Contact Bounce Guard False-Trigger:** Gating warm-start with `isBounce = vn0 < -restThresh` when `rest == 0` falsely killed **100% of warm-start hits (`0/1,440`)** on resting soft contacts because XPBD internal elastic pullback produces small transient negative `vn0`. **Fix:** `isBounce = rest > T(0) and vn0 < -restThresh` (exact restitution `e = 0.750000` still preserved on real impacts while resting hit rate jumps to **100%**).
  2. **Trap 2 — All-Paradigm CFL Variable-`subDt` Baumgarte Velocity Spike:** When All-Paradigm CFL abruptly drops `subDt` by 4× (`1/120 -> 1/480 s`), raw Baumgarte bias `(beta / subDt) * (pen - slop)` jumps **4×**, producing a **3.1× post-jump velocity spike** (`0.11028 -> 0.34474 m/s`) even when warm-start impulses are scaled by `dtRatio = clamp(subDt / prevSubDt, 0.25, 2.0)` (Catto 2024, Box2D v3). **Fix:** Cap the Baumgarte frequency at `min(baumgarte / subDt, maxBiasRate)` (e.g. `24.0 Hz`) alongside `dtRatio` scaling, cutting `postJumpMaxVy` by **4.00×** (`0.34474 -> 0.08619 m/s`, below the pre-jump resting state).

### 2.2 Empirical Verification (`vault/prototypes/cycle73_sa_warmstart_proto.nim`)

#### 1A — Heavy Soft Block (6.0 kg) on 2-Link Articulated Arm (1.0 kg/link, 240 steps, `posPush = 0.25`)

| Config | `f64` `q0` (rad) | `f64` `|q0 - ref|` | `f64` `q1Span` | `f64` `meanPen` (m) | `f32` `q0` (rad) | Hits / Contacts |
|---|---:|---:|---:|---:|---:|---:|
| `cold_it1` | `-0.0969` | `0.0027` | `0.00101` | `0.008678` | `-0.0969` | `0 / 1070` |
| **`warm1_095`** | **`-0.0994`** | **`0.0002` (13.5×)** | **`0.00034` (3.0×)** | `0.010482` | **`-0.0994`** | **`1080 / 1080`** |
| `cold_it2` | `-0.0973` | `0.0023` | `0.00017` | `0.010780` | `-0.0973` | `0 / 1080` |
| **`warm2_095`** | **`-0.0995`** | **`0.0001` (23.0×)** | **`0.00013`** | **`0.010430`** | **`-0.0994`** | **`1080 / 1080`** |
| `cold_it4` | `-0.0978` | `0.0018` | `0.00013` | `0.010709` | `-0.0978` | `0 / 1080` |
| **`warm4_095`** | **`-0.0995`** | **`0.0001` (18.0×)** | `0.00016` | **`0.010381`** | **`-0.0995`** | **`1080 / 1080`** |
| `cold_it16` (ref) | `-0.0996` | `0.0000` | `0.00016` | `0.010393` | `-0.0995` | `0 / 1080` |

*Key result:* `warm1_095` (1 PGS iteration) is **13.5× closer** to the converged `cold_it16` joint angle than `cold_it1` and **9× closer** than `cold_it4`; `warm2_095` matches `cold_it16` to **`0.0001 rad`** and **`0.037 mm`** mean penetration at **8× fewer PGS iterations**.

#### 1B — Soft Block on 20° Inclined Articulated Ramp (`mu = 0.75 > tan(20°) = 0.364`, 240 steps)

| Config | `f64` `slideDist` (m) | `f64` err vs `it16` | `f32` `slideDist` (m) | Warm Hits |
|---|---:|---:|---:|---:|
| `cold_it1` | `0.25040` | `-0.01689` | `0.25013` | `0` |
| **`warm1_095`** | **`0.26585`** | **`-0.00144` (11.7×)** | **`0.26572`** | **`2671`** |
| `cold_it2` | `0.26797` | `+0.00068` | `0.26781` | `0` |
| **`warm2_095`** | **`0.26707`** | **`-0.00022` (3.1×)** | **`0.26696`** | **`2671`** |
| `cold_it16` (ref) | `0.26729` | `0.00000` | `0.26720` | `0` |

#### 1C, 1D, 1E — Conservation, Bounce Guard, CFL Jump, Zero-Alloc & Cross-ISA Determinism

- **1C Zero-G Conservation (active warm-start, `hits = 9`):** `|dP| = 0.000e+00`, `|dL| = 0.000e+00` in both `float64` and `float32`.
- **1C Bounce Guard (poisoned `jn = 500`, `vn0 = -2.0 m/s`, `e = 0.75`):** `hits = 0`, `vOut = 1.500000 m/s` (exact `e = 0.750000`) in both `float64` and `float32`.
- **1D Variable-`subDt` CFL Jump (`1/120 -> 1/480 s`, 4× drop):**
  - Uncapped Baumgarte: `preMax|vy| = 0.11028 m/s -> postJumpMaxVy = 0.34474 m/s` (**3.1× spike**).
  - **Hertz-capped Baumgarte (`24.0 Hz`) + `dtRatio`:** `postJumpMaxVy = 0.08619 m/s` (`f64`) / `0.08612 m/s` (`f32`) — **4.00× reduction**.
- **1E Zero-Alloc & Cross-ISA Determinism (60 active steady-state steps, `hits = 18/step`):**
  - `-d:nimAllocStats`: **`(allocCount: 0, deallocCount: 0)`** in both **SSE2 ARC** and **SSE2 ORC**.
  - Bitwise hashes: **`SSE2 ARC == AVX2 ARC == SSE2 ORC`** — `C6D9F0AE9B75B8BB` (`float64`), `794805F448A2C113` (`float32`).

---

## 3. Pillar 2: Unified Multiphase XSPH, Vorticity & Inter-Phase Cohesion inside `MultiPhysicsCoupler[T]`

### 3.1 Architecture & Zero-New-Scratch Integration

Inside `stepMultiPhysicsImpl` (`src/nim_physics/fluid/multiphysics_world.nim`), after Step 6 computes the updated fluid velocity `f.vel[i] = (pred[i] - pos[i]) / subDt` while `f.scratch.ffSlab` (or CSR `f.scratch.ffOff/ffIdx`) is still fresh on `pred`, an opt-in unified pass `applyUnifiedFluidXsphCohesion` (gated by `c.cfg.enableFluidXsphCohesion: bool = false` for 100% bitwise backward compatibility with Slice 16–18 tests) executes:

1. **Multiphase branch (`f.isMultiphase == true`):**
   - **Cleary (1998) harmonic-mean momentum-conserving XSPH:**
     $$\Delta \mathbf{v}_i \mathrel{+}= \sum_j \frac{2 c_i c_j}{c_i + c_j} \cdot \frac{2 m_j}{m_i + m_j} \cdot \frac{2 V_0}{\phi_i + \phi_j} W_{ij} (\mathbf{v}_j - \mathbf{v}_i)$$
     Because $m_i \Delta \mathbf{v}_{ij} + m_j \Delta \mathbf{v}_{ji} \equiv \mathbf{0}$ identically for any density ratio, total linear momentum is conserved to machine epsilon.
   - **Symmetric Akinci (2013) inter-phase cohesion (`cohesionMatrix`):**
     $$\Delta \mathbf{v}_i \mathrel{+}= -\sum_j \gamma_{p(i),p(j)} m_j C(r_{ij}) \frac{\mathbf{x}_i - \mathbf{x}_j}{r_{ij}} \Delta t_{\text{sub}}$$
     Since $\gamma_{pq} = \gamma_{qp}$, $m_i \Delta \mathbf{v}_{ij} + m_j \Delta \mathbf{v}_{ji} \equiv \mathbf{0}$.
   - **Per-phase Macklin & Müller (2013) vorticity confinement** (skipped with zero overhead when all `ph.vorticityEps == 0`).
2. **Single-phase branch (`f.isMultiphase == false`):**
   - **Momentum-conserving symmetric XSPH** using `2 * m / (rho_i + rho_j)` (upgrading from asymmetric `m / rho_j` so coupled single-phase XSPH also conserves $\mathbf{P}$ to machine epsilon) + optional `vorticityEps`.
3. **Zero new `PbfScratch[T]` fields:** Reuses existing pre-allocated SoA buffers `predX/Y/Z`, `velX/Y/Z`, `dpX/Y/Z`, `vortX/Y/Z`, `vortMag`, `rho`, `ffSlab`, and `ffOff/ffIdx`. Supports both `ContigSlab` and `CSR`, serial and `ForkJoinPool` parallel execution.
4. **Precision-aware vorticity normalization trap caught:** In `float32`, `vortNormEps = 1e-7` is below floating-point cancellation noise on symmetric initial grids, causing `n = e / |e|` unit-vector flips between Slab and CSR summation orders. Setting `vortNormEps = when T is float32: T(1e-4) else: T(1e-7)` and running the pass *inside* `stepMultiPhysicsImpl` on the fresh `pred` neighbor graph (rather than post-step) eliminates stale-neighbor divergence.

### 3.2 Empirical Verification (`vault/prototypes/cycle73_mp_xsph_cohesion_proto.nim`)

| Benchmark | Metric | `float64` | `float32` | Notes |
|---|---|---:|---:|---|
| **2A** Zero-G 4-Paradigm 10:1 Collision | `xsphCohMax|dP|` (Slab) | **`5.352e-15`** | **`4.293e-06`** | Machine-epsilon conservation at 10:1 density ratio |
| **2A** Zero-G 4-Paradigm 10:1 Collision | `xsphCohMax|dP|` (CSR) | **`3.582e-15`** | **`3.820e-06`** | Matches Slab conservation |
| **2B** Oil–Water (500 vs 1000) + Rigid + Soft | `fluidKE` baseline -> unified | `0.7646 -> 0.3308 J` (**2.31×**) | `0.7831 -> 0.3147 J` (**2.49×**) | Cleary XSPH damping with `gamma=0.05/0.002`, `dY=+0.0705 m` |
| **2C** `N = 2,048` Parallel Coupled Step (`T = 8`) | Frame time (`AVX2 ARC`) | **`2.92 ms`** | **`2.76 ms`** | Full 4-paradigm step + unified XSPH/vort/cohesion |
| **2C** Thread Determinism | `Serial == T1 == T4 == T8` | **`true`** | **`true`** | 100% bitwise identical |
| **2C** Cross-ISA / GC Determinism | `SSE2 ARC == AVX2 ARC == SSE2 ORC` | **`648EA9F8FB2C4FE1`** | **`D2BA85CFD14F2549`** | 100% bitwise identical |
| **2C** Heap Allocations (`-d:nimAllocStats`) | Steady-state coupled step | **`(0, 0)`** (ARC & ORC) | **`(0, 0)`** (ARC & ORC) | Zero heap allocations |

---

## 4. Cartograph Audit & Build Slice 19 Plan

- **Searched `.cartograph/library/`** (`universal-*-nim` and `widget.json` grep for `warm`, `contact.?cache`, `coupling`, `multiphysics`, `xsph`, `cohesion`).
- **Existing widgets reused:** `universal-fluid-coupling3d-nim` (`v1.1.0`), `universal-pbf-fluid3d-nim` (`v1.3.0`), `universal-featherstone-aba-nim` (`v1.1.0`), `universal-snh-xpbd-nim`, `universal-simd4-nim`, `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`, `universal-morton3d-nim`.
- **No standalone Soft–Articulation warm-start or coupled multiphase-XSPH widget exists.**
- **Planned Build Slice 19 Cartograph deliverables (combined with Cycle 72 `073`):**
  1. Extract & validate `universal-rheology3d-nim` `v1.0.0` (Papanastasiou Bingham/Herschel–Bulkley, Power-Law, Drucker–Prager / $\mu(I)$, Macklin granular friction).
  2. Upgrade & validate `universal-pbf-fluid3d-nim` `v1.3.0 -> v1.4.0` (Weiler 2018 Block-Jacobi PCG viscoplasticity + granular friction).
  3. Upgrade & validate `universal-fluid-coupling3d-nim` `v1.1.0 -> v1.2.0` (`SaWarmCache[T]` with Hertz-capped Baumgarte + `dtRatio`, plus unified multiphase XSPH / vorticity / inter-phase cohesion inside `MultiPhysicsCoupler[T]`).

---

## 5. References

1. Catto, E. (2005, 2014, 2024). *Iterative Dynamics with Temporal Coherence* & Box2D v3 Soft-Step / Hertz-Capped Contact Bias.
2. Duff, T. et al. (2017). *Building an Orthonormal Basis, Revisited*. JCGT 6(1), 1–8.
3. Cleary, P. W. (1998). *Modelling Confined Multi-Material Heat and Mass Flows Using SPH*. Applied Mathematical Modelling 22(12), 981–993.
4. Akinci, N., Akinci, G., & Teschner, M. (2013). *Versatile Surface Tension and Adhesion for SPH Fluids*. ACM TOG (SIGGRAPH Asia) 32(6).
5. Macklin, M. & Müller, M. (2013). *Position Based Fluids*. ACM TOG (SIGGRAPH) 32(4).
