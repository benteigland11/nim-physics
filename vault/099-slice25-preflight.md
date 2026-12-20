# 099 — Build Slice 25 Pre-Flight Spec Freeze: Anisotropic SPD Porous Media, Deformable Porosity K(J) & Frictional Heating (Blok / Charron / Tian–Kennedy)

- **Cycle:** 98 (Slot 2 — Build Slice 25 Pre-Flight Spec Freeze)
- **Date:** 2026-12-20
- **Live Prototype:** `vault/prototypes/cycle98_slice25_preflight_proto.nim` (imports live `src/nim_physics` modules, compiled & verified in `-d:release --mm:arc` across `float64` and `float32`)
- **Depends On:** Note 097 (Anisotropic SPD Porous Tensor & Deformable Porosity $K(J)$), Note 098 (Frictional Heating & Blok/Charron Partitioning)
- **Target Modules:**
  1. `src/nim_physics/fluid/rheology.nim`
  2. `src/nim_physics/fluid/pbf_solver.nim`
  3. `src/nim_physics/dynamics/solver.nim` & `src/nim_physics/dynamics/solver_simd.nim` & `src/nim_physics/dynamics/world.nim`
  4. `src/nim_physics/soft/coupling.nim`
  5. `src/nim_physics/fluid/multiphysics_world.nim`

---

## 1. Live Codebase Audit & Integration Traps Caught

Auditing the live `src/nim_physics/` sources against Notes 097 & 098 caught **8 concrete integration traps** before Slot 3:

1. **Trap 1 — `SymMat3[T]` Already Lives in `fluid/rheology.nim`:**
   - `SymMat3[T]`, `invertSymMat3`, and `mulSymMat3Vec3` are already defined in `src/nim_physics/fluid/rheology.nim` (L49, L136, L158) and used in `pbf_solver.nim` and `multiphysics_world.nim`.
   - **Fix:** Add `symMat3FromPrincipal`, `solveAnisoDarcyForchheimerCoupled`, `evalDeformablePermeabilityScale`, and `FrictionHeatModel` / `evalFrictionHeatPartition` directly inside `rheology.nim` so `universal-rheology3d-nim` stays 100% self-contained with zero cross-widget imports.

2. **Trap 2 — `float32` Pre-Rounding Catastrophe on High-Contrast `SymMat3[float32]` ($k_1/k_2 = 10^6$):**
   - Live prototype testing revealed that forming `aD = symMat3FromPrincipal[float32](qK, mu/k1, mu/k2, mu/k3)` *before* calling the `float64`-promoted Cholesky solver degrades `float32` $SO(3)$ invariance to `1.880e-03` at $k_1/k_2 = 10^6$ (the `1e7` eigenvalue rounds away 6 of 7 mantissa bits of the `10` eigenvalue).
   - **Fix:** Provide `solveAnisoDarcyForchheimerPrincipal` taking `(qWorld, k1, k2, k3, muOverRho0, cf)` directly and forming `aD` and `gM` in `float64` internally. Verified in live prototype: `float32` $SO(3)$ error drops **23,500×** from `1.880e-03` to **`7.980e-08`**. Also add step-size stopping `dNorm <= 1e-13 * max(1e-15, uNorm)` alongside residual stopping so Newton terminates cleanly at the float64 rounding floor on $\kappa = 10^6$ matrices without burning redundant iterations.

3. **Trap 3 — Both `pbf_solver.nim` AND `applyMonolithicViscousPcg` Read `darcyAlpha`:**
   - `pbf_solver.nim` uses `darcyAlpha` in `rheoDiagWorker` (L2815) and `rheoSpmvWorker` (L2874), **and** `multiphysics_world.nim` `applyMonolithicViscousPcg` also reads `f.scratch.darcyAlpha[i]` at **L2434** (diagonal assembly) and **L2620** (SpMV).
   - **Fix:** Lazily allocate `f.scratch.darcyAlphaTensor: seq[SymMat3[T]]` only when `f.hasActiveAnisoDarcy()` is true, and wire `hasAnisoDarcy` into **all four** sites (`rheoDiagWorker`, `rheoSpmvWorker`, `applyMonolithicViscousPcg` L2434 & L2620) plus the Darcy-only path in `applyRheologyImplicitPcg`.

4. **Trap 4 — `warmStartOneContact` Signature, Simultaneous `pN + pT` & `REG-1` Bit-Identity:**
   - `dynamics/solver.nim` `warmStartOneContact` (L169) takes `c: SolverContact[T]` by value and applies `p = n*nImp + t1*tI1 + t2*tI2` simultaneously. Splitting `p` into `pN` then `pT` would perturb `linVel`/`angVel` by 1 ULP and break `REG-1`.
   - **Fix:** Change `warmStartOneContact` / `warmStartContacts` to take `c: var SolverContact[T]` / `var openArray[SolverContact[T]]`. Leave the velocity update `p = n*nImp + t1*tI1 + t2*tI2` **100% bit-for-bit unchanged**; evaluate `vtBefore` before `p` and `vtAfter` after `p`, and accumulate the exact algebraic identity `c.frictionEnergyJ -= T(0.5) * ((vt1B + vt1A)*tI1 + (vt2B + vt2A)*tI2)`. In `solveOneContact` (L270), `pT` is applied alone after `pN`, so accumulate `c.frictionEnergyJ -= (vt1*deltaJ1 + vt2*deltaJ2) + T(0.5)*(k11*deltaJ1*deltaJ1 + T(2)*k12*deltaJ1*deltaJ2 + k22*deltaJ2*deltaJ2)` (6 flops, zero extra velocity reads).

5. **Trap 5 — `dynamics/solver_simd.nim` Wide4 SIMD Contact Path (`soColoredSimd`):**
   - `world.nim` dispatches `soColoredSimd` through `warmStartColorChunkWide4` and `solveColorChunkWide4` in `dynamics/solver_simd.nim` (L190, L227), NOT `solver.nim`.
   - **Fix:** Add `frictionEnergyJ*: Float4[T]` to `SolverContactWide4[T]`, zero it in `packOneWide4`, accumulate the exact same signed midpoint formula in `warmStartColorChunkWide4` (change `w` to `var SolverContactWide4[T]`) and `solveColorChunkWide4`, and unpack it back into `contacts[ci].frictionEnergyJ` in `unpackWide4`. Guarantees exact First-Law parity and bitwise determinism across `soCanonical`, `soColoredScalar`, and `soColoredSimd` (`SSE2 == AVX2`).

6. **Trap 6 — `w.scratch.contacts` Persists Across Substeps (Unlike `w.cache.prev`):**
   - `world.nim` clears `w.scratch.contacts` once at step start (L2617 / L3116), solves across all `s in 0 ..< substeps`, and preserves `w.scratch.contacts` post-step (verified in live prototype).
   - **Fix:** In `gatherSolidThermalEdges`, read Rigid–Rigid `frictionEnergyJ` (and contact-point sweep speeds `vA, vB`) from `w.scratch.contacts` (not `w.cache.prev`) so multi-substep Rigid–Rigid frictional work is never truncated.

7. **Trap 7 — Canonical Pair Swap & Energy-Weighted Merge in `SolidThermalEdge`:**
   - `addSolidThermalEdge` (L3104–3108) swaps `(A, B) -> (B, A)` to canonicalize pair keys. Failing to swap `sweepSpeedA` and `sweepSpeedB` would assign the wrong Peclet number to each body under Blok/Tian–Kennedy partitioning.
   - **Fix:** Swap `sweepSpeedA <-> sweepSpeedB` whenever `addSolidThermalEdge` swaps `A <-> B`. During in-place pair merge (L3201–3207), sum `frictionEnergyJ` (signed across points, clamped `max(0, ...)` once per unique pair) and accumulate energy-weighted `sweepSpeedA/B`.

8. **Trap 8 — Dry-Mode & `tccNone` Gate in `applyCoupledThermalImplicitPcg` + `float32` $\Delta T$ Conservation:**
   - Currently `stepMultiPhysics` (L5100) and `applyCoupledThermalImplicitPcg` (L3249, L3461) gate solid thermal edges on `enableSolidContactConduction and solidContactThermal.kind != tccNone` and skip edges with `e.conductance <= 0`.
   - **Fix:** Trigger `gatherSolidThermalEdges` and `useContactEdges` whenever `c.cfg.enableSolidThermalCoupling and ((c.cfg.enableSolidContactConduction and c.cfg.solidContactThermal.kind != tccNone) or c.cfg.frictionHeating.kind != fhpNone)`. Inside the Picard loop (L3461), decouple conductance (`if e.conductance > T(0)`) from frictional heat injection (`if e.frictionEnergyJ > T(0)`: add `beta * q` to `thermSolidB[nA]` and `(1 - beta) * q` to `thermSolidB[nB]` directly in Joules). Because `applyCoupledThermalImplicitPcg` already solves in $\Delta T = T^{n+1} - T^n$ form, `float32` energy conservation avoids $T_0$ cancellation (`7.629e-08` vs `1.563e-04` in naive $T$ form).

---

## 2. Live Pre-Flight Prototype Verification Numbers

Run command: `nim c -r -d:release --mm:arc --hints:off vault/prototypes/cycle98_slice25_preflight_proto.nim`

| Gate / Check | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|
| `APOR-1/2` ($k_1/k_2 \le 10^6$ Newton-Cholesky + $SO(3)$) | `maxRelRes=7.160e-13`, `iters<=12`, `SO3=2.869e-12` | `maxRelRes=4.340e-12`, `iters<=15`, `SO3=7.980e-08` | PASS |
| `APOR-2` Live Rigid–Fluid Coupled Conservation & Passivity | `P_err=1.304e-17`, `L_err=9.309e-17`, `dKE=-1.137e-01 <= 0` | `P_err=2.887e-08`, `L_err=8.098e-08`, `dKE=-1.137e-01 <= 0` | PASS |
| `APOR-3` Live `SoftBody` `TetRest` Mapping & Collapse Clamp ($J=0.35 < 0.40$) | `160/160` tris mapped, `phi=1.00e-4`, `kKC=7.409e-13`, `kHM=1.479e-08` | `160/160` tris mapped, `phi=1.00e-4`, `kKC=7.426e-13`, `kHM=1.479e-08` | PASS |
| `FHEAT-1` Live `PhysicsWorld` Post-Step `scratch.contacts` | `scratch.contacts.len=1`, `cache.prev.len=1` | `scratch.contacts.len=1`, `cache.prev.len=1` | PASS |
| `FHEAT-2` Blok/Charron/Conductivity + $\Delta T$ Coupled BE | `bBl0_err=0.00e+00`, `bAdia=1.0`, `BE_E_err=4.263e-16` | `bBl0_err=0.00e+00`, `bAdia=1.0`, `BE_E_err=7.629e-08` | PASS |
| `FHEAT-3` Soft–Rigid Dynamic Impulse First Law | `FirstLawErr=1.889e-16` | `FirstLawErr=6.761e-08` | PASS |

---

## 3. Frozen Module API Specification (Build Slice 25)

### 3.1 `src/nim_physics/fluid/rheology.nim` (`universal-rheology3d-nim v1.6.0`)
- Extend `DarcyKind` with `dpkAnisotropicPorous`.
- Add `PorosityFeedbackKind* = enum pfkNone, pfkKozenyCarman, pfkHolmesMow`.
- Extend `DarcyPorousDef[T]` with zero-defaulted backward-compatible fields:
  - `permPrincipal*: Vec3[T]`, `permOrientation*: Quat[T]` (default `identityQuat[T]()`)
  - `porosityFeedback*: PorosityFeedbackKind`, `porosity0*: T`, `porosityMin*: T` (default `T(1e-4)`), `holmesMowKappa*: T`, `holmesMowM*: T`, `deformPullback*: bool`
- Add pure kernels:
  - `symMat3FromPrincipal*[T](q: Quat[T]; d1, d2, d3: T): SymMat3[T]`
  - `evalDeformablePermeabilityScale*[T](kind: PorosityFeedbackKind; phi0, jDet, hmKappa, hmM: T; phiMin = T(1e-4); phiMax = T(0.999)): tuple[phi, kScale: T]`
  - `solveAnisoDarcyForchheimerCoupled*[T](u0: Vec3[T]; wEff: SymMat3[T]; dtMi: T; aD: SymMat3[T]; cf: T; gMat: SymMat3[T]; maxIters = 16): tuple[u1, jImp: Vec3[T]; iters: int]`
  - `solveAnisoDarcyForchheimerPrincipal*[T](u0: Vec3[T]; wEff: SymMat3[T]; dtMi: T; qWorld: Quat[T]; k1, k2, k3, muOverRho0, cf: T; maxIters = 16): tuple[u1, jImp: Vec3[T]; iters: int]`
- Add Frictional Heating types & kernels:
  - `FrictionHeatPartitionKind* = enum fhpNone, fhpEqual, fhpConductivity, fhpCharron, fhpBlokPeclet`
  - `FrictionHeatModel*[T: SomeFloat] = object`: `kind*`, `efficiency*: T` (default `T(1)`, Taylor–Quinney $\eta \in [0, 1]$), `contactRadius*: T` (characteristic $a$ for Blok Peclet, m)
  - `defaultFrictionHeatModel*[T](): FrictionHeatModel[T]`
  - `evalFrictionHeatPartition*[T](m: FrictionHeatModel[T]; kA, kB, eA, eB, vA, vB: T): T`

### 3.2 `src/nim_physics/fluid/pbf_solver.nim` (`universal-pbf-fluid3d-nim v1.10.0`)
- Add `darcyAlphaTensor*: seq[SymMat3[T]]` to `PbfScratch[T]` (lazily allocated only when `hasActiveAnisoDarcy()` is true — zero allocs/memory when unused).
- Add `hasActiveAnisoDarcy*[T](f: PbfFluidSystem[T]): bool`.
- Extend `updateDarcyAlpha`, `rheoDiagWorker`, `rheoSpmvWorker`, and Darcy-only path in `applyRheologyImplicitPcg` to fold `darcyAlphaTensor[i]` into the 3×3 SPD block when `dpkAnisotropicPorous` is active.

### 3.3 `src/nim_physics/dynamics/solver.nim`, `solver_simd.nim`, `world.nim`
- Add `frictionEnergyJ*: T` to `SolverContact[T]` (zeroed in `buildSolverContact`).
- Update `warmStartOneContact` / `warmStartContacts` (`var SolverContact[T]`) and `solveOneContact` to accumulate exact signed midpoint tangential work into `c.frictionEnergyJ` without altering velocity updates (`REG-1` bit-identical).
- Mirror `frictionEnergyJ*: Float4[T]` in `SolverContactWide4[T]`, `packOneWide4`, `warmStartColorChunkWide4`, `solveColorChunkWide4`, and `unpackWide4`.

### 3.4 `src/nim_physics/soft/coupling.nim`
- Add `frictionEnergyJ*: seq[T]` and `frictionSweepSpeed*: seq[T]` to `SoftRigidScratch[T]` (reused zero-alloc, zeroed per step).
- Accumulate exact signed tangential work in step 3 (static/kinematic positional friction: `0.5 * m_i * (|vPre|^2 - |vPost|^2)`) and step 5 (dynamic two-way `applyTwoWayVertexImpulse`: `-(vTLen*jT + 0.5*kT*jT^2)`, via optional `frictionHeatOut: ptr T = nil`).

### 3.5 `src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim v1.8.0`)
- Add `sampleTetIdx*: seq[int32]` on soft bindings (populated once at bind time from `sb.tets`, `-1` for cloth/thin shells).
- Wire `darcyAlphaTensor` into `applyMonolithicViscousPcg` (L2434 & L2620) and dispatch `applyPorousRigidDarcyDrag`, `applyPorousSoftDarcyDrag` (evaluating local $J = \det(\mathbf{F})$ from `sampleTetIdx`), and `applyPorousArtDarcyDrag` (3×3 $\mathbf{W}_{\text{art}}$ from `c.artKDiag[a][l]`) to `solveAnisoDarcyForchheimerPrincipal` when `dpkAnisotropicPorous` or `porosityFeedback != pfkNone`.
- Add optional `volumetricHeatCapacity*: T` / `thermalEffusivity*: T` (if `<= 0`, derived as `sqrt(k * volumetricHeatCapacity)` when both `> 0`) to `SolidThermalState[T]`, and `frictionHeating*: FrictionHeatModel[T]` to `MultiPhysicsConfig[T]`.
- Add `frictionEnergyJ*: T`, `sweepSpeedA*, sweepSpeedB*: T` to `SolidThermalEdge[T]`, `RaContact[T]`, `SaContact[T]`, and `SoftRigidContact[T]`.
- Accumulate exact post-impulse midpoint work in `resolveRigidArtContacts` & `resolveSoftArtContacts` (both warm-start and PGS loops), gather all 4 paths into `solidThermalEdges` (Rigid–Rigid from `w.scratch.contacts`), and inject partitioned frictional heat into `applyCoupledThermalImplicitPcg` in both dry (`nf == 0`) and wet modes, independent of `solidContactThermal.kind`.

---

## 4. Frozen Verification Gate Matrix (Slot 3 Test Suite `tests/test_slice25_aniso_porous_friction_heat.nim`)

All gates run in both `float64` and `float32`:
- **`APOR-1`:** Darcy channeling refraction angle & $SO(3)$ frame-rotation invariance across $k_1/k_2 \in [1, 10^6]$.
- **`APOR-2`:** Coupled 3×3 Knupp–Lage Newton-Cholesky isotropic Citardauq parity, Rigid/Soft/Articulation momentum ($\Delta \mathbf{P} = 0$) & angular momentum ($\Delta \mathbf{L} = 0$) conservation, and unconditional passivity ($\Delta E_k \le 0$).
- **`APOR-3`:** Live `SoftBody` `TetRest` deformable Kozeny–Carman & Holmes–Mow sponge compression + pore-collapse clamp ($J < 1 - \phi_0$ stays finite & strictly positive).
- **`APOR-4`:** Monolithic 3×3 anisotropic Darcy–Brinkman PCG operator symmetry & convergence in both `applyRheologyImplicitPcg` and `applyMonolithicViscousPcg`.
- **`FHEAT-1`:** Live `PhysicsWorld` Rigid–Rigid 1-step stop, 10-step slide, 4-substep, and 3D spin+slide First-Law conservation ($|\Delta E_{\text{mech}} + \Delta E_{\text{therm}}| / K_0 \le 10^{-12}$ f64 / $10^{-5}$ f32) across `soCanonical`, `soColoredScalar`, and `soColoredSimd`.
- **`FHEAT-2`:** Partitioning accuracy across `fhpEqual`, `fhpConductivity`, `fhpCharron`, `fhpBlokPeclet` ($Pe\to 0$, $Pe\to\infty$, adiabatic insulator $\beta=1$, isothermal Dirichlet reservoir) + dry & wet coupled $G_c \ge 0$ BE solve parity.
- **`FHEAT-3`:** Live `SoftBody` (static positional + dynamic two-way impulse) and `Articulation` (Rigid–Art & Soft–Art with off-diagonal $k_{12}$) First-Law conservation.
- **`REG-1` / `ALLOC-1` / `DET-1`:** Bitwise-exact regression parity with Slice 24 when new flags are off, `0.00 allocs/step` steady state in ARC & ORC, and bitwise `S == T1 == T4 == T8` & `SSE2 == AVX2 == ORC` determinism.

---

## 5. Frozen Cartograph Widget Upgrade Plan (Slot 3)

Audited `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/universal/` (31 Nim widgets; zero duplicates; no Cartograph production deploys/releases/merges):
1. `universal-rheology3d-nim` (**`v1.5.0 -> v1.6.0`**): Add `dpkAnisotropicPorous`, `PorosityFeedbackKind`, `symMat3FromPrincipal`, `evalDeformablePermeabilityScale`, `solveAnisoDarcyForchheimerCoupled`, `solveAnisoDarcyForchheimerPrincipal`, `FrictionHeatPartitionKind`, `FrictionHeatModel`, and `evalFrictionHeatPartition`. Validate & check in.
2. `universal-pbf-fluid3d-nim` (**`v1.9.0 -> v1.10.0`**): Sync lazy `darcyAlphaTensor: seq[SymMat3[T]]`, `hasActiveAnisoDarcy`, and 3×3 anisotropic Darcy–Brinkman diagonal/SpMV folding. Validate & check in.
3. `universal-fluid-coupling3d-nim` (**`v1.7.0 -> v1.8.0`**): Sync `sampleTetIdx`, deformable/anisotropic porous Rigid/Soft/Art drag, monolithic viscous `darcyAlphaTensor`, exact midpoint frictional heating across all 4 solid–solid contact paths, and dry/wet partitioned heat injection in `applyCoupledThermalImplicitPcg`. Validate & check in.
