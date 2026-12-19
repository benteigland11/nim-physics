# 070 — `ContigSlab + Simd4` inside `MultiPhysicsCoupler[T]`, Multiphase Fluid–Solid Coupling & All-Paradigm Deterministic CFL

**Cycle:** 69 (Slot 1 — Research & Prototyping for Build Slice 18)
**Date:** 2026-12-19
**Prototypes:**
- `vault/prototypes/cycle69_multiphysics_multiphase_slab_cfl_proto.nim`
- `vault/prototypes/cycle69_exp_bcd_refined.nim`
**References:**
- Hu & Adams (2007), *An incompressible multi-phase SPH method*, J. Comput. Phys. 227(1), 264–278
- Solenthaler & Pajarola (2008), *Density Contrast SPH Interfaces*, ACM SIGGRAPH / Eurographics SCA 2008
- Akinci, Ihmsen, Akinci, Solenthaler & Teschner (2012), *Versatile Rigid-Fluid Coupling for Incompressible SPH*, ACM TOG 31(4), Article 62
- Macklin, Müller, Chentanez & Kim (2014), *Unified Particle Physics for Real-Time Applications*, ACM TOG 33(4), Article 153
- Cleary (1998), *Modelling confined multi-material heat and mass flows using SPH*, Appl. Math. Modelling 22(12), 981–993

---

## 1. Motivation & Research Questions

Cycle 68 (`069-multiphase-pbf-and-deterministic-cfl-substepping.md`) verified standalone Volume-Fraction Multiphase XPBD-PBF and Deterministic CFL Adaptive Substepping. Meanwhile, Build Slice 17 accelerated standalone `PbfFluidSystem[T]` by **2.40×–2.51×** via `ContigSlab + Simd4`, while `MultiPhysicsCoupler[T]` (`src/nim_physics/fluid/multiphysics_world.nim`) still runs the legacy 2-pass scalar CSR neighbor search (`ffOff`/`sbOff`/`dbOff`) and scalar AoS `unifiedPassAWorker`/`unifiedPassBWorker` with single-phase fluid and fixed substeps.

This research wake answered four concrete questions for Build Slice 18:
1. **`ContigSlab + Simd4` inside `MultiPhysicsCoupler[T]`:** How much speedup does extending single-pass `ContigSlab` + fused $r$-cancelled Wendland C2 `Simd4` to unified 4-paradigm Pass A/B (supporting both single-phase and volume-fraction multiphase fluid) deliver while keeping 100% bitwise `T=1..8` and `SSE2==AVX2` determinism?
2. **Multiphase Fluid–Solid Coupling:** Does the phase-independent Akinci boundary volume $V_b = \psi_b / \rho_{0,\text{ref}}$ preserve exact Newton's 3rd law momentum conservation at 10:1 density ratios AND exact Archimedes stratification (intermediate-density solid settling at a 2:1 oil–water interface) across `float32` and `float64`?
3. **Unified 4-Paradigm Deterministic CFL Substepping:** Why does fluid-only CFL fail when a fast solid plunges into quiescent fluid, and how much does All-Paradigm Frame-Level Design A+ reduce first-frame penetration/density error?
4. **Zero-Alloc Multiphase Morton Sort & Candidate 3 (`SaWarmCache[T]`):** Verify `0.00 allocs/step` for multiphase Morton permutation under `-d:nimAllocStats`, and decide whether to include or defer persistent Soft–Articulation contact warm-starting (`SaWarmCache[T]`).

---

## 2. Mathematical Formulation

### 2.1 Phase-Independent Volume-Fraction Fluid–Solid Coupling

Under Volume-Fraction XPBD-PBF (Hu & Adams 2007; Solenthaler & Pajarola 2008), each fluid particle $i$ has volume $V_0 = \Delta x^3$, phase rest density $\rho_{0,i}$, mass $m_i = \rho_{0,i} V_0$, and inverse mass $w_i = 1/m_i$. Each Akinci static or dynamic boundary sample $b$ (on a Rigid body, Soft body triangle, or Articulation link) has phase-independent volume:
$$V_b = \frac{\psi_b}{\rho_{0,\text{ref}}} = \frac{1}{\sum_{l \in \mathcal{N}_b} W(|\mathbf{x}_b - \mathbf{x}_l|, H)}$$
The unified 4-paradigm unilateral volume-fraction constraint is:
$$C_i(\mathbf{x}) = \sum_j V_0 W_{ij} + \sum_{b \in \text{static}} V_b W_{ib} + \sum_{b \in \text{dyn}} V_b W_{ib} - 1 \le 0$$
Its gradients are:
$$\nabla_{\mathbf{x}_i} C_i = \sum_j V_0 \nabla W_{ij} + \sum_b V_b \nabla W_{ib}, \qquad \nabla_{\mathbf{x}_j} C_i = -V_0 \nabla W_{ij}, \qquad \nabla_{\mathbf{x}_b} C_i = -V_b \nabla W_{ib}$$
**Key Properties:**
- **Exact Single-Phase Equivalence:** When $\rho_{0,i} = \rho_{0,\text{ref}}$, $V_0 = m/\rho_0$ and $V_b = \psi_b/\rho_0$, so $C_i$, $\nabla C_i$, $S_i$, and $\Delta\lambda_i$ reduce algebraically identically to Slice 16's single-phase `MultiPhysicsCoupler`.
- **Zero Re-Sampling on Phase Change:** Existing Akinci samplers (`sampleSphereBoundary`, `sampleBoxBoundary`, deformable soft barycentric samplers, articulation link samplers) require no modification — they compute $\psi_b$ at $\rho_{0,\text{ref}}$, and the coupler simply scales by `invRho0Ref = 1 / rho0_ref`.
- **Exact Newton's 3rd Law & Buoyancy Across Density Interfaces:** Fluid particle $i$ receives $\Delta\mathbf{x}_{i,b} = \omega w_i \Delta\lambda_i V_b \nabla W_{ib}$ (momentum change $m_i \Delta\mathbf{x}_{i,b} / \Delta t = +\omega \Delta\lambda_i \Delta t^{-1} V_b \nabla W_{ib}$), while solid boundary sample $b$ receives impulse $\mathbf{J}_b = -\omega \Delta\lambda_i \Delta t^{-1} V_b \nabla W_{ib}$. Because $S_i \propto w_i = 1/(\rho_{0,i} V_0)$, the hydrostatic multiplier scales naturally as $|\Delta\lambda_i| \propto \rho_{0,i} g h$, yielding exact local Archimedes buoyancy in each phase layer.

### 2.2 All-Paradigm Deterministic CFL Substepping (Design A+)

In `MultiPhysicsCoupler[T]`, evaluating CFL only on fluid velocities (`FluidOnly-A`) fails whenever a fast rigid body, soft vertex, or articulated link strikes quiescent fluid ($\mathbf{v}_{\text{fluid}} = 0$ at frame start $\implies N_{\text{sub}} = 1$). Instead, **All-Paradigm Frame-Level Design A+** computes:
$$v_{\max} = \max\Big(\max_i \|\mathbf{v}_i\|,\; \max_r (\|\mathbf{v}_r\| + \|\boldsymbol{\omega}_r\| R_r),\; \max_{s,v} \|\mathbf{v}_{s,v}\|,\; \max_{a,l} (\|\mathbf{v}_{a,l}\| + \|\boldsymbol{\omega}_{a,l}\| R_{a,l})\Big) + \|\mathbf{g}\| \Delta t_{\text{frame}}$$
$$N_{\text{sub}} = \text{clamp}\!\left(\left\lceil \frac{\Delta t_{\text{frame}} \cdot v_{\max}}{C_{\text{CFL}} \cdot \Delta x} \right\rceil,\; N_{\min},\; N_{\max}\right), \qquad \Delta t_{\text{sub}} = \frac{\Delta t_{\text{frame}}}{N_{\text{sub}}}$$
Because IEEE-754 `max` is commutative and associative (with canonical per-paradigm scan), $N_{\text{sub}}$ is **100% bitwise-identical across `serial == T=1..8`**, preserves uniform $\Delta t_{\text{sub}}$ within each frame (keeping contact warm-starting clean), and catches fast solid plunges on Frame 0 before any tunneling occurs.

---

## 3. Empirical Verification (Nim 2.4.4, Release ARC, `-ffp-contract=off`)

### Experiment A — `ContigSlab + Simd4` Unified 4-Paradigm Multiphase Pass A + B

Full neighbor query (`ffSlab`, `sbSlab`, `dbSlab`) + 6× unified multiphase Pass A + B with 4 submerged dynamic rigid spheres (`db = 180` boundary samples, 2:1 water–oil fluid):

| Problem Size | Precision & ISA | Legacy CSR `T=1` / `T=8` | `ContigSlab+Simd4` `T=1` / `T=8` | Speedup (`T=1` / `T=8`) | Bitwise Hash (`T=1==T=8`, `SSE2==AVX2`) |
| --- | --- | --- | --- | --- | --- |
| `N = 8,000` | `f64` portable4 | `44.10 ms` / `6.02 ms` | `24.43 ms` / `3.30 ms` | `1.81×` / `1.83×` | **EXACT** (`8D274BFE54926450`) |
| `N = 8,000` | `f64` AVX2 | `42.03 ms` / `5.77 ms` | `15.23 ms` / `2.17 ms` | **`2.76×`** / **`2.65×`** | **EXACT** (`8D274BFE54926450`) |
| `N = 8,000` | `f32` SSE2 | `42.17 ms` / `5.81 ms` | `15.14 ms` / `2.15 ms` | **`2.79×`** / **`2.70×`** | **EXACT** (`E3BF24033A8A53F6`) |
| `N = 16,250` | `f64` portable4 | `84.73 ms` / `12.56 ms` | `47.55 ms` / `6.47 ms` | `1.78×` / `1.94×` | **EXACT** (`52A48ABCF49A86A2`) |
| `N = 16,250` | `f64` AVX2 | `80.98 ms` / `11.40 ms` | `29.30 ms` / `4.13 ms` | **`2.76×`** / **`2.76×`** | **EXACT** (`52A48ABCF49A86A2`) |
| `N = 16,250` | `f32` SSE2 | `82.00 ms` / `12.03 ms` | `28.83 ms` / `4.03 ms` | **`2.84×`** / **`2.98×`** | **EXACT** (`D532E2F350CF90F7`) |

- **2.76×–2.98×** coupled fluid–solid speedup at `T = 8` (`4.03 ms` f32 SSE2 / `4.13 ms` f64 AVX2 for 16.25k coupled particles), with **exact bitwise identity** across `T = 1 == T = 8` and `f64 portable4 == f64 AVX2`.

### Experiment B — 2:1 Oil–Water Interface Buoyancy & 10:1 Fluid–Rigid Momentum Conservation

- **B1 — Stratified 2:1 Tank (`water = 1000`, `oil = 500`, static Akinci floor, 2.0 s):**
  - `f64`: `yHeavy(1500) = 0.0900 m` (bottom) `< yWaterCOM = 0.1582 m <` **`yMed(750) = 0.2741 m`** (oil–water interface) `< yOilCOM = 0.4198 m`.
  - `f32`: `yHeavy(1500) = 0.1148 m` `< yWaterCOM = 0.1577 m <` **`yMed(750) = 0.2740 m`** `< yOilCOM = 0.4200 m` — **4-digit `f32`/`f64` agreement** at the interface. (With `xsphC = 0.02`, `yLight(300) = 0.3528 m > yOilCOM = 0.2774 m` floats above oil.)
- **B2 — Zero-g 10:1 Multiphase Fluid–Rigid Collision (`500` vs `5000 kg/m³` droplet hitting free rigid sphere):**
  - `f64`: **`|dP| = 3.304e-14`** (`rel = 3.616e-15`, `rVelX = +0.1352 m/s`).
  - `f32`: **`|dP| = 9.912e-06`** (`rel = 1.085e-06`, `rVelX = +0.1352 m/s`).

### Experiment C — All-Paradigm Deterministic CFL (12 m/s Rigid Plunge into Quiescent 2:1 Oil–Water Pool)

Frame 0 (`dx = 0.05 m`, `dtFrame = 1/60 s`, `cflFactor = 0.45`, `v_fluid(0) = 0`):

| Policy | Frame-0 `nSub` | Solid Displacement / Substep | Frame-0 `maxC` (`f64` / `f32`) | Notes |
| --- | --- | --- | --- | --- |
| `Fixed(2)` | 2 | `2.00 dx` | `0.095` / `0.093` | Overshoots fluid surface by 2× spacing |
| `FluidOnly-A` | **1** | **`4.00 dx`** | **`0.242`** / **`0.242`** | **10.5× worse** — blind to incoming solid |
| **`AllParadigm-A+`** | **10** | **`0.40 dx`** | **`0.023`** / **`0.023`** | **10.5× lower `maxC`**, uniform `subDt`, bitwise `T=1..8` |

### Experiment D — Zero-Alloc Multiphase Morton Sort & Candidate 3 Evaluation

- **D1 — Zero-Alloc Multiphase Morton Sort (`N = 8,192`, permuting `pos`, `vel`, `ids`, `phaseId`, `mass`, `invMass`):**
  - `f64`: `0.256 ms/sort` (`0.224 ms` AVX2), **`(allocCount: 0, deallocCount: 0)`** under `-d:nimAllocStats`.
  - `f32`: `0.253 ms/sort`, **`(allocCount: 0, deallocCount: 0)`** under `-d:nimAllocStats`.
- **D2 — Candidate 3 (`SaWarmCache[T]`) Decision:**
  - Unlike `RaWarmCache[T]` (where 16 contacts couple strongly through a single rigid body's `invMass`/`invInertia` AND the articulation's `K_L`), in `resolveSoftArtContacts` each contacting soft vertex has its own independent `wSoft = 1/m_v` (typically 8–100× larger than `kArt`), and XPBD soft constraints run as position-based steps outside the PGS loop. Slice 17's cold `resolveSoftArtContacts` already achieved `0.27%` arm deflection error and `|dP| = 2.035e-15` at `iters = 4`.
  - **Decision:** Defer `SaWarmCache[T]` to **Slice 19** (focusing Slice 18 cleanly on Multiphase XPBD-PBF + All-Paradigm Deterministic CFL + `ContigSlab+Simd4` Unified `MultiPhysicsCoupler`).

---

## 4. Cartograph Registry Audit & Slice 18 Widget Plan

- Searched `.cartograph/library/` (`rg -l -i "multiphase|cfl|adaptive|substep|warm.?start|contact.?cache|coupl|pbf|slab"` across all `widget.json`): only `universal-pbf-fluid3d-nim` (`v1.2.0`), `universal-fluid-coupling3d-nim` (`v1.1.0`), and `universal-snh-xpbd-nim` matched. No existing multiphase, CFL-adaptive, or multiphysics-coupler widget exists.
- **Slice 18 Cartograph Plan:**
  - Reuse `universal-simd4-nim`, `universal-morton3d-nim`, `universal-radix-sort64-nim`, `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`, `universal-fluid-coupling3d-nim` (`v1.1.0`).
  - Upgrade `universal-pbf-fluid3d-nim` to **`v1.3.0`** with optional multiphase `FluidPhaseDef[T]`, volume-fraction XPBD-PBF, Cleary momentum-conserving multiphase XSPH, inter-phase cohesion, zero-alloc multiphase Morton sort, and deterministic CFL adaptive substepping (zero overhead when single-phase).

---

## 5. Next Steps (Cycle 70 — Slot 2 Build Slice 18 Pre-Flight Spec Freeze)

1. Audit live `src/nim_physics/fluid/pbf_solver.nim` and `src/nim_physics/fluid/multiphysics_world.nim` for every integration trap (e.g., `dbSlab` dynamic-boundary SoA packing, soft/articulation reaction loop with `dbSlab` + `V_b = dbPsi[b] * invRho0Ref`, `fluidStateHash` hashing phase/mass arrays deterministically, single-phase fast-path parity with existing 18/18 tests).
2. Freeze exact Slice 18 public APIs, `PbfConfig`/`MultiPhysicsConfig` defaults, `MP-1..MP-8` & `CFL-1..CFL-4` & `MP-SLAB-1..3` verification gates, and verify a composed pre-flight prototype against live `src/nim_physics`.
