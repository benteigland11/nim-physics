# 061 — Unified 4-Paradigm Multi-Physics Coupling Architecture (`MultiPhysicsWorld[T]`)

- **Cycle:** 60 (Slot 0 — Research, Synthesis & Vault Building)
- **Date:** 2026-12-18
- **Prototype:** `vault/prototypes/cycle60_multiphysics_proto.nim`
- **Compiler / Runtime:** Nim 2.4.4 (Linux amd64), `-d:release --threads:on -d:nimAllocStats --passC:"-ffp-contract=off"`, tested on both `--mm:arc` and `--mm:orc` across `float32` and `float64`.

---

## 1. Problem Statement & Motivation

Through Build Slice 15 (Cycle 59), `nim-physics` ships four mature, verified 3D physics paradigms and pairwise couplers:
1. **Layer 3 Rigid Bodies** (`PhysicsWorld[T]`, `TGS_Soft`, Wide-4 SIMD, compounds, terrain, rotational CCD) + `FluidRigidCoupler[T]`
2. **Layer 3 Articulations** (`Articulation[T]`, Featherstone ABA, exact $6\times 6$ $K_L$ & $L\times L$ $K_{b,a}$) + `FluidArticulationCoupler[T]`
3. **Layer 5 Soft Bodies** (`SoftBody[T]`, coupled SNH XPBD, dihedral bending, thin-shell CCD, rigid–soft vertex impulses) + `FluidSoftCoupler[T]`
4. **Layer 6 Fluids** (`PbfFluidSystem[T]`, Wendland C2 XPBD-PBF, Akinci 2012 boundaries, Morton Z-order locality)

However, each fluid coupler currently owns its own dynamic-boundary hash grid and stepping loop (`stepFluidWithRigidBodies`, `stepFluidWithSoftBodies`, `stepFluidWithArticulations`). A scene containing rigid bodies, deformable soft bodies, and Featherstone articulations inside the **same** fluid cannot interact simultaneously through one shared pressure field without splitting the fluid step or losing momentum conservation.

**Goal for Build Slice 16 (Cycles 60–63):** Design a unified, zero-allocation, bitwise-deterministic **4-Paradigm Multi-Physics Orchestrator (`MultiPhysicsWorld[T]`)** that couples Rigid + Soft + Articulation + Fluid simultaneously through a **single tagged dynamic-boundary SoA buffer and single CSR neighbor query**, plus hydrodynamic boundary viscosity / drag (researched next in Cycle 61).

---

## 2. Theoretical Foundation & Literature Synthesis

### 2.1 Citations
- **Macklin, Müller, Chentanez & Kim (2014)**, *"Unified Particle Physics for Real-Time Applications,"* ACM Transactions on Graphics (SIGGRAPH 2014), 33(4), Article 153 (`doi:10.1145/2601097.2601152`) — unified XPBD/PBD position-based constraint framework coupling fluids, rigid bodies, and deformables in a shared substepped loop.
- **Akinci, Ihmsen, Akinci, Solenthaler & Teschner (2012)**, *"Versatile Rigid-Fluid Coupling for Incompressible SPH,"* ACM TOG (SIGGRAPH 2012), 31(4), Article 62 — boundary-particle effective mass $\psi_b = \rho_0 / \sum_l W_{bl}$ enabling uniform pressure coupling independent of sampling non-uniformity.
- **Koschier, Bender, Solenthaler & Teschner (2022)**, *"Smoothed Particle Hydrodynamics Techniques for the Physics Based Simulation of Fluids and Solids,"* Computer Graphics Forum (Eurographics 2019/2022 STAR), 41(2), 739–760 — comprehensive treatment of SPH fluid–rigid and fluid–deformable two-way coupling, Schur-complement compliance, and boundary viscosity.
- **Featherstone (2008)**, *Rigid Body Dynamics Algorithms*, Springer — $O(n)$ Articulated Body Algorithm (ABA) and operational-space inverse inertia $K_{b,a}$ for impulse-based multi-body coupling.

### 2.2 Additive 4-Paradigm Schur-Complement Theorem
Consider the combined generalized coordinate vector $\mathbf{q} = (\mathbf{q}_{\text{fluid}}, \mathbf{q}_{\text{rigid}}, \mathbf{q}_{\text{soft}}, \mathbf{q}_{\text{art}})$ of all four paradigms. Because the four paradigms occupy **disjoint generalized coordinate spaces**, the combined generalized inverse mass matrix is strictly block-diagonal:
$$\mathbf{M}^{-1} = \mathrm{diag}\!\left(\mathbf{M}_{\text{fluid}}^{-1},\; \mathbf{M}_{\text{rigid}}^{-1},\; \mathbf{M}_{\text{soft}}^{-1},\; \mathbf{M}_{\text{art}}^{-1}\right).$$

For any fluid particle $i$ at predicted position $\mathbf{p}_i$ with unilateral XPBD-PBF density constraint $C_i(\mathbf{q}) = \rho_i / \rho_0 - 1 \ge 0$, every dynamic boundary particle $b \in \mathcal{B}_{\text{dyn}}(i)$ contributes $\mathbf{g}_{ib} = (\psi_b / \rho_0) \nabla W(\mathbf{p}_i - \mathbf{x}_b)$ with $\nabla_{\mathbf{x}_b} C_i = -\mathbf{g}_{ib}$. By block-diagonality of $\mathbf{M}^{-1}$, the exact Schur-complement denominator $S_i = \nabla_{\mathbf{q}} C_i^\top \mathbf{M}^{-1} \nabla_{\mathbf{q}} C_i$ decomposes **additively with zero approximation**:
$$S_i = S_i^{\text{fluid}} + S_i^{\text{rigid}} + S_i^{\text{soft}} + S_i^{\text{art}},$$
where:
1. $S_i^{\text{fluid}} = w_i \|\nabla_{\mathbf{p}_i} C_i\|^2 + \sum_{j \in \mathcal{F}(i)} w_j \|\nabla_{\mathbf{p}_j} C_i\|^2$,
2. $S_i^{\text{rigid}} = \sum_{r \in \mathcal{R}(i)} \!\left(w_r \|\mathbf{G}_{ir}\|^2 + \boldsymbol{\tau}_{ir}^\top \mathbf{I}_{r,w}^{-1} \boldsymbol{\tau}_{ir}\right)$ with $\mathbf{G}_{ir} = \sum_{b \in r} \mathbf{g}_{ib}$, $\boldsymbol{\tau}_{ir} = \sum_{b \in r} (\mathbf{x}_b - \mathbf{x}_r) \times \mathbf{g}_{ib}$,
3. $S_i^{\text{soft}} = \sum_{v \in \mathcal{V}(i)} w_v \left\|\sum_{b \ni v} \beta_{bv} \mathbf{g}_{ib}\right\|^2$ (exact shared-vertex quadratic form),
4. $S_i^{\text{art}} = \sum_{a \in \mathcal{A}(i)} \sum_{L, M \in a(i)} \mathbf{f}_{i,a,L}^\top \mathbf{K}_{L,M}^{(a)} \mathbf{f}_{i,a,M}$ (exact full-tree cross-link spatial inverse inertia in link-local Plücker coordinates).

**Exact Linear Momentum Conservation:** With a single unified Lagrange multiplier $\Delta\lambda_i = -\omega \frac{C_i + \tilde{\alpha}\lambda_i}{S_i + \tilde{\alpha} + \varepsilon}$, each fluid–boundary pair $(i, b)$ transfers $+\frac{\Delta\lambda_i}{\Delta t_s}\mathbf{g}_{ib}$ to fluid particle $i$ and $-\frac{\Delta\lambda_i}{\Delta t_s}\mathbf{g}_{ib}$ to the owning rigid body, soft-body triangle ($\sum_m \beta_{bm} = 1$), or articulation link (via `worldPointWrenchInLink` + `applyImpulseFullTree`). The net linear momentum change across all four paradigms is identically zero.

---

## 3. Unified Tagged Dynamic-Boundary SoA & Operator Splitting

### 3.1 Single Tagged Dynamic-Boundary SoA Buffer
Instead of maintaining three separate dynamic-boundary hash grids and three CSR passes, `UnifiedCoupler[T]` packs all dynamic boundary particles into one flat SoA layout:
- `dbPos: seq[Vec3[T]]`, `dbPsi: seq[T]`
- `dbKind: seq[uint8]` (`0 = Rigid`, `1 = Soft`, `2 = Articulation`)
- `dbOwnerIdx: seq[int32]` (binding index within its paradigm)
- `dbSubIdx: seq[int32]` (sample index for soft barycentrics; link index for articulation)

One `FluidHashGrid[T]` rebuild and one `queryFluidNeighborsParallel` pass populates `dbOff/dbIdx` for all three solid paradigms simultaneously. Pass A (`unifiedPassAWorker`) is 100% read-only with fixed stack accumulators (`MaxLocalRigid = 16`, `MaxLocalSoftV = 32`, `MaxLocalArtL = 16`), and reactions are reduced in canonical ascending fluid-particle index `i = 0 ..< nf` for exact `T = 1..8` bitwise determinism.

### 3.2 Operator-Splitting Comparison: Arch A (Coarse) vs Arch B (Lockstep-Substepped)
- **Arch A (Coarse Sequential):** Steps `PhysicsWorld(dt)`, `SoftBody(dt)`, and `Articulation(dt)` once at coarse `dt`, then runs `nSub` fluid substeps applying reactions back.
- **Arch B (Lockstep-Substepped):** Advances all four paradigms together at `subDt = dt / nSub` inside each substep, coupling through the unified CSR pressure solve before committing velocities.

---

## 4. Empirical Verification Results (`cycle60_multiphysics_proto.nim`)

### 4.1 Experiment 1 (`MPW-CONSERVE`): Zero-Gravity 4-Way Simultaneous Collision
Scene: 216-particle fluid cluster + dynamic rigid box (4.096 kg) + 2×2×2 tet soft body + floating-base 2-link spherical-joint Featherstone articulation colliding simultaneously in zero gravity for 40 steps (`dt = 1/120`, `substeps = 2`, `iters = 4`, `|P0| = 9.0648 kg·m/s`, `|L0| = 0.1989 kg·m²/s`).

| Precision | Art Integrator | Inset | `max|dP|` (kg·m/s) | Rel `|dP|/|P0|` | `max|dL|` (kg·m²/s) |
|---|---|---|---|---|---|
| `float64` | `stepArticulationSE` | `0.00 dx` | `7.711e-04` | `8.51e-05` | `1.910e-02` |
| `float64` | `stepArticulationSE` | `0.50 dx` | `1.130e-04` | `1.25e-05` | `5.280e-03` |
| `float64` | `stepArticulationRk4` | `0.00 dx` | **`1.353e-11`** | **`1.49e-12`** | `1.910e-02` |
| `float64` | `stepArticulationRk4` | `0.50 dx` | **`8.273e-14`** | **`9.13e-15`** | `5.280e-03` |
| `float32` | `stepArticulationRk4` | `0.00 dx` | **`5.380e-05`** | **`5.94e-06`** | `1.910e-02` |
| `float32` | `stepArticulationRk4` | `0.50 dx` | **`4.806e-05`** | **`5.30e-06`** | `5.280e-03` |

**Three Critical Traps Caught Empirically:**
1. **Link-Local Plücker Frame Trap:** Passing world-frame wrenches to `K_L`/`K_{b,a}` or `applyImpulseFullTree` (instead of `xW.E * g` in Pass A and `worldPointWrenchInLink` in the reaction pass) corrupted momentum conservation by **100×** (`7.73e-02` vs `7.71e-04`). Furthermore, `computeAba` MUST be called after advancing `q` before `precomputeSpatialInvInertia` so cached Pass-2 factors match the new pose.
2. **Floating-Base Articulation SE vs RK4 Coriolis Drift:** Switching floating-base articulation free-flight integration from 1st-order `stepArticulationSE` to 4th-order `stepArticulationRk4` improved 4-paradigm `float64` linear momentum conservation by **10 orders of magnitude** (`1.13e-04` -> **`8.273e-14`**, machine precision!), because 1st-order SE accumulates $O(\Delta t^2 \|\omega\|^2)$ Coriolis velocity drift on a tumbling 2-link spherical tree.
3. **Allocation Trap in `stepArticulationRk4`:** Under `-d:nimAllocStats`, the unified 4-paradigm coupler with `stepArticulationSE` achieved **`0.00 allocs/step`** (both ARC and ORC), whereas `stepArticulationRk4` allocated **`20.00 allocs/step`** (10 allocs/substep from local RK4 stage `seq`s). **Action for Slice 16:** Add a zero-allocation `ArtRk4Scratch[T]` overload to `articulation.nim` so `MultiPhysicsWorld[T]` gets **both** `~1e-13` RK4 momentum conservation **and** `0.00 allocs/step`.

### 4.2 Experiments 2, 3 & 4: 4-Paradigm Simultaneous Buoyancy, Parallel Scaling & Determinism
Scene: `16×8×10` (1,280 fluid particles, `dx = 0.05 m`, initial water height `0.400 m`) tank containing simultaneously a floating dynamic rigid box (`ρ = 500`), a floating 2×2×2 tet soft cube (`ρ = 500`), and a floating 2-link articulated raft (`ρ = 500`) dropped onto the surface for 60 steps (`dt = 1/60 s`).

| Precision | Memory Mgr | Arch | Waterline `surfY` | `rigY` | `softY` | `artY` | Det (`ser,T1..8`) | Hash | `T=1` (ms) | `T=4` (ms) | `T=8` (ms) | Speedup `T=8` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `float64` | ARC | Arch B (RK4) | `0.419 m` | `0.414 m` | `0.420 m` | `0.427 m` | **PASS** | `0x5db15c1b3c748525` | `19.035` | `5.553` | `3.806` | **`5.00×`** |
| `float64` | ORC | Arch B (RK4) | `0.419 m` | `0.414 m` | `0.420 m` | `0.427 m` | **PASS** | `0x5db15c1b3c748525` | `16.957` | `5.296` | `3.956` | **`4.29×`** |
| `float32` | ARC | Arch B (RK4) | `0.419 m` | `0.416 m` | `0.421 m` | `0.425 m` | **PASS** | `0xdf6431f81d15b31d` | `16.661` | `5.162` | `3.582` | **`4.65×`** |
| `float32` | ORC | Arch B (RK4) | `0.419 m` | `0.416 m` | `0.421 m` | `0.425 m` | **PASS** | `0xdf6431f81d15b31d` | `16.851` | `5.420` | `3.522` | **`4.79×`** |

- **Arch B (Lockstep-Substepped) wins:** Keeps all three floating paradigms tightly coupled within **8 mm** of the exact 50% Archimedes waterline (`0.419 m`) with identical runtime cost to Arch A (`~18.5 ms` serial, `3.5–3.9 ms` at `T = 8`).
- **Bitwise Determinism:** 100% bitwise-identical across `serial, T = 1, 2, 4, 8` **and** identical across `--mm:arc` and `--mm:orc`.

---

## 5. Cartograph Audit & Widget Plan

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists; no physics/fluid department.
- **Registry/Library searched (`.cartograph/library/`):** Audited all 30 `universal-*-nim` widgets.
  - **Direct Reuse:**
    - `universal-pbf-fluid3d-nim` v1.1.0 (Wendland C2, CSR spatial hash, Akinci psi, Morton Z-order)
    - `universal-fluid-coupling3d-nim` v1.0.0 (barycentric Akinci deformable sampler, tet surface extractor, shared-vertex inverse mass, canonical reaction reducer)
    - `universal-featherstone-aba-nim` v1.0.0 (Plücker 6D algebra, ABA, impulse propagation, SE/RK4)
    - `universal-fork-join-pool-nim` v1.2.0 (`parallelFor` for Pass A, Pass B, and parallel CSR queries)
    - `universal-fp-state-hash-nim` v1.0.0 (4-paradigm canonical FNV-1a state hashing)
    - `universal-bench-stats-nim` v1.0.0 (`measureAllocDelta` and benchmark statistics)
  - **Planned Slice 16 Upgrade / Extraction:**
    - Upgrade `universal-fluid-coupling3d-nim` (or extract `universal-multiphysics-boundary3d-nim` v1.0.0) for the unified tagged dynamic-boundary SoA buffer + additive multi-paradigm Schur-complement reducer + Akinci 2012 tangential boundary viscosity (pending Cycle 61 research).

---

## 6. Next Steps (Cycle 61 — Slot 1)
1. Research & prototype **Akinci (2012) tangential fluid–solid boundary viscosity** (no-slip / partial-slip tangential momentum transfer conserving linear & angular momentum across rigid, soft, and articulated bodies) + **Akinci (2013) versatile surface tension / adhesion** vs **Morris/XSPH shear viscosity**.
2. Prototype **direct solid–solid contact inside `MultiPhysicsWorld[T]`** (rigid–soft two-way vertex impulses + rigid–articulation contact) alongside unified fluid coupling, plus zero-alloc `ArtRk4Scratch[T]`.
3. Design the **Large-Scale Morton Cache-Locality Benchmark (`N = 8,192..32,768`)** for `benchmarks/bench_suite.nim`.
