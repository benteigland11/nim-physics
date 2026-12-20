# Note 103 — Build Slice 26 Pre-Flight Spec Freeze: Gray-Body Radiative Enclosure Exchange, Temperature-Dependent Friction mu(T), Soft-Body Thermal Softening E(T) & Passive Archard Wear (Cycle 102, Slot 2)

**Date:** 2026-12-20
**Cycle / Slot:** Cycle 102 (Slot 2 — Pre-Flight Spec Freeze for Build Slice 26 / Cycle 103)
**Live Prototype:** `vault/prototypes/cycle102_slice26_preflight_proto.nim`
**Builds On:**
- Note 101 (`101-graybody-radiative-enclosure-exchange.md`): Symmetrized Gebhart–Oppenheim gray-body radiative exchange, Howell C-41/C-11/C-14 view factors, Sinkhorn–Knopp projection, Symmetric Max-Tangent Majorant + `diffT4Factored` + $D_{ii}$-normalized residual inside monolithic SPD thermal PCG.
- Note 102 (`102-temperature-dependent-friction-and-thermal-softening.md`): Effusivity-weighted interface temperature $T_{\text{int}}$, overflow-safe $\mu(T_{\text{int}})$ models, energy-consistent soft-body thermal softening $E(T)=E_0\phi(T)$ with discrete enthalpy residual + SPD majorant, scale-normalized `f32`-safe SNH $2\times 2$ determinant, and passive Archard wear telemetry.

---

## 1. Live Codebase Audit & 9 Integration Traps Caught

Audited live `src/nim_physics/fluid/{rheology,multiphysics_world}.nim`, `src/nim_physics/soft/{soft_body,constraints,xpbd,xpbd_simd,coupling}.nim`, and `src/nim_physics/dynamics/{solver,solver_simd,world}.nim`:

1. **Trap 1 — Rigid–Rigid Pair-Specific $\mu(T_{\text{int}})$ Cannot Mutate Per-Body `sim.friction`:**
   - `buildSolverContact` (`dynamics/solver.nim:115`) computes `sqrt(max(0, simA.friction * simB.friction))`. A body $A$ contacting two bodies $B, C$ at different temperatures has $T_{\text{int}}(A,B) \ne T_{\text{int}}(A,C)$, so overwriting `simA.friction` is wrong.
   - **Cure:** Add optional zero-overhead hook fields to `PhysicsWorld[T]`:
     `pairFrictionOverride*: proc(ia, ib: int32; muA, muB: T; userPtr: pointer): T {.nimcall, gcsafe.}` (default `nil`) and `pairFrictionUserPtr*: pointer` (default `nil`).
     Wired at all 3 `buildSolverContact` call sites in `dynamics/world.nim` (L2656, L2895, L3202, including parallel narrowphase). When `nil`, executes bit-identical `sqrt(max(T(0), simA.friction * simB.friction))`. In `stepMultiPhysicsImpl`, bind only when `c.hasAnyThermalFriction()` and restore via `defer:`.
2. **Trap 2 — `stepSoftWithWorldZeroAlloc` Lacks Both `invStiffScale` and Pair-Specific $\mu(T_{\text{int}})$:**
   - `soft/coupling.nim:326, 329, 371` calls `solveConstraintsOnce(sb, h, cfg.useDihedralBend)` without `invStiffScale` and uses `min(cfg.friction, rigid.friction)`.
   - **Cure:** Add optional backward-compatible params `invStiffScale: T = T(1)`, `pairFrictionOverride: proc(rigidDenseIdx: int32; softMu, rigidMu: T; userPtr: pointer): T {.nimcall, gcsafe.} = nil`, and `pairFrictionUserPtr: pointer = nil` to `stepSoftWithWorldZeroAlloc` (and `invStiffScale: T = T(1)` to `solveConstraintsOnce`, `stepSoftBody`, `stepSoftBodyParallel`).
3. **Trap 3 — `solveTetChunkWide4` (`xpbd_simd.nim`) Must Match Scalar `invStiffScale` & Thresholded `f32`-Safe Determinant:**
   - `xpbd_simd.nim:117-121` computes `det = a11 * a22 - a12 * a12` directly, which overflows `float32` under $1000\times$ softening on micro-tets AND would diverge from scalar if not updated alongside `constraints.nim`.
   - **Cure:** Add `invStiffScale: T = T(1)` to both `solveStableNeoHookeanCoupled` and `solveTetChunkWide4`. Activate scale-normalized determinant `s = max(a11, a22)` only when `maxDiag > ScaleThresh` (`1e15` for `float32`, `1e140` for `float64`) — guarantees **100% bitwise identity** on all normal-stiffness regression tests (`REG-1`) while completely curing `float32` overflow at extreme softening (`TS-2`).
4. **Trap 4 — Post-Picard Conservative Commit (`multiphysics_world.nim:3995–4025`) Would Overwrite Nonlinear Radiative & Enthalpy Updates:**
   - After the Picard loop, `applyCoupledThermalImplicitPcg` currently recomputes `thermSolidB[k]` from linear contact conduction + frictional heat only and overwrites `thermSolidTStar[k]`.
   - **Cure:** When `hasSolidRad` or `hasSoftEnthalpy` is active, include exact factored radiative fluxes `subDt * sigma * wRad * diffT4Factored(tA, tB)`, ambient radiation, and soft-body discrete enthalpy `(phi(T*) - phi(T0)) * W0` consistently in the residual/commit path, keeping `T*` from the converged nonlinear solve when `W0 > 0` and conserving total First-Law energy to machine precision; keep the linear path bit-identical when both are inactive.
5. **Trap 5 — Dry-Mode / Solid-Only `maxPicard` & Positivity Damping in `applyCoupledThermalImplicitPcg`:**
   - Currently `maxPicard > 1` is only entered for fluid latent heat or fluid surface BC (`L3485`), and dry-mode triggering (`L5365`) doesn't check radiative edges or soft-body softening.
   - **Cure:** Compute `hasSolidRad` and `hasSoftEnthalpy`; trigger `applyCoupledThermalImplicitPcg` whenever either is active (wet or dry); set `maxPicard = max(c.cfg.solidThermalPicardIters, f.cfg.thermalPicardIters)` (default `48` when active, `1` when inactive); use Note 101's $D_{ii}$-normalized per-node residual and conservative global positivity damping `damp <= 1` so $T_k^* > 0$ strictly even under $2500\text{ K} \to 300\text{ K}$ shocks.
6. **Trap 6 — O(1) Rigid Dense-Index Lookup for Thread-Safe `pairFrictionOverride`:**
   - `buildSolverContact` and `stepSoftWithWorldZeroAlloc` receive `denseIdx`, whereas `c.rigidThermal` is indexed by `rBindIdx`.
   - **Cure:** Maintain pre-allocated `c.denseToRigidBind: seq[int32]` populated in $O(N_{\text{rigids}})$ once per substep before `w.step(subDt)` — zero allocations, $O(1)$ lookup, thread-safe under parallel narrowphase.
7. **Trap 7 — Zero-Double-Count Passive Archard Wear via Pair-Aggregated `Q_fric / mu_eff`:**
   - On each canonical pair-aggregated `SolidThermalEdge`, Coulomb sliding satisfies $F_n \Delta s = Q_{\text{fric}} / \mu_{\text{eff}}(T_{\text{int}})$, which vanishes automatically on pure sticking ($Q_{\text{fric}} = 0$) and avoids double-counting across substeps/contact points across all 4 contact paths (Rigid–Rigid, Soft–Rigid, Rigid–Art, Soft–Art).
8. **Trap 8 — `SolidRadiativeEdge` Must Support Both Dynamic ($C > 0$) and Isothermal Dirichlet ($C \le 0$) Solid Nodes:**
   - Resolve `nodeA`/`nodeB` identically to `SolidThermalEdge`; apply Symmetric Max-Tangent Majorant $4\sigma W_{ij}\max(T_i^*, T_j^*)^3$ for dynamic–dynamic pairs and exact symmetric Newton diagonal $4\sigma W_{ij}(T_i^*)^3$ for dynamic–Dirichlet and ambient $w_{a,i}$ terms.
9. **Trap 9 — Nim Case-Insensitive Identifier Collision (`dt` vs `dT`):**
   - Caught live in prototype compilation: Nim treats `dt` and `dT` as identical identifiers. Freeze all temperature-width / increment identifiers as `deltaT` or `tempWidth` (never `dT` in any proc taking `dt`).

---

## 2. Frozen Module API Specification (Build Slice 26)

### 2.1 `src/nim_physics/fluid/rheology.nim` (`universal-rheology3d-nim v1.6.0 -> v1.7.0`)
- **Gray-Body Radiative Enclosure Primitives (Note 101):**
  - `diffT4Factored*[T: SomeFloat](ta, tb: T): T {.inline.}`
  - `viewFactorCoaxialDisks*[T: SomeFloat](r1, r2, h: T): T` (Howell C-41)
  - `viewFactorParallelRectangles*[T: SomeFloat](a, b, c: T): T` (Howell C-11)
  - `viewFactorPerpRectangles*[T: SomeFloat](h, w, l: T): T` (Howell C-14)
  - `projectSymmetricViewFactors*[T: SomeFloat](areas, rawF: openArray[T]; n: int; closedEnclosure: bool; outS: var seq[T]; maxIters = 200; tol = 1e-13): tuple[iters: int, maxClosureErr: float64]`
  - `buildGrayBodyExchangeMatrix*[T: SomeFloat](areas, emissivity, symS: openArray[T]; n: int; outW, outWa: var seq[T]): bool` (float64-promoted dense SPD Cholesky of $\mathbf{M} = \mathbf{A} - \mathbf{R}^{1/2}\mathbf{S}\mathbf{R}^{1/2}$)
- **Thermomechanical Friction, Softening & Wear Primitives (Note 102):**
  - `ThermalFrictionKind* = enum tfmNone, tfmSigmoidFade, tfmArrhenius, tfmJohnsonCook`
  - `ThermalFrictionModel*[T: SomeFloat] = object` (`kind*`, `muHigh*`, `tTrans*`, `tempWidth*`, `eaOverR*`, `tRef*`, `tMelt*`, `jcM*`, `muMax*`)
  - `defaultThermalFrictionModel*[T: SomeFloat](): ThermalFrictionModel[T]`
  - `evalInterfaceTemp*[T: SomeFloat](tA, tB, eA, eB, kA, kB: T): T {.inline.}`
  - `evalThermalFriction*[T: SomeFloat](m: ThermalFrictionModel[T]; mu0, temp: T): T`
  - `combineThermalFriction*[T: SomeFloat](mA: ThermalFrictionModel[T]; mu0A, tA, eA, kA: T; mB: ThermalFrictionModel[T]; mu0B, tB, eB, kB: T): T {.inline.}`
  - `ThermalSofteningKind* = enum tsmNone, tsmGlassLogSigmoid, tsmGlassLinSigmoid, tsmJohnsonCook, tsmLinearClamped`
  - `ThermalSofteningModel*[T: SomeFloat] = object` (`kind*`, `phiMin*`, `phiMax*`, `tGlass*`, `tempWidth*`, `tRef*`, `tMelt*`, `jcM*`, `alphaE*`)
  - `defaultThermalSofteningModel*[T: SomeFloat](): ThermalSofteningModel[T]`
  - `evalStiffnessScale*[T: SomeFloat](m: ThermalSofteningModel[T]; temp: T): T`
  - `evalStiffnessDeriv*[T: SomeFloat](m: ThermalSofteningModel[T]; temp: T): T`
  - `evalArchardWearVolume*[T: SomeFloat](wearCoeff, normalForceSlip, hardness0, phiT: T): T {.inline.}`

### 2.2 `src/nim_physics/soft/{constraints,xpbd_simd,xpbd,soft_body,coupling}.nim` (`universal-snh-xpbd-nim v1.0.0 -> v1.1.0`)
- `constraints.nim`: Add optional `invStiffScale: T = T(1)` to `solveStableNeoHookeanCoupled` + thresholded scale-normalized $2\times 2$ determinant (`ScaleThresh = 1e15` f32 / `1e140` f64).
- `xpbd_simd.nim`: Add optional `invStiffScale: T = T(1)` to `solveTetChunkWide4` + matching thresholded scale-normalized determinant.
- `soft_body.nim`: Add `evalSoftBodyRefStrainEnergy*[T: SomeFloat](sb: SoftBody[T]): T`.
- `xpbd.nim`: Propagate optional `invStiffScale: T = T(1)` through `solveConstraintsOnce`, `stepSoftBody`, `stepSoftBodyParallel`.
- `coupling.nim`: Add optional `invStiffScale: T = T(1)`, `pairFrictionOverride`, `pairFrictionUserPtr` to `stepSoftWithWorldZeroAlloc` and `stepSoftWithWorld`.

### 2.3 `src/nim_physics/dynamics/{solver,world}.nim`
- Add optional `pairFrictionOverride` / `pairFrictionUserPtr` fields on `PhysicsWorld[T]` (default `nil`) and pass effective friction into `buildSolverContact`. Zero overhead and bit-identical when `nil`.

### 2.4 `src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim v1.8.0 -> v1.9.0`)
- Extend `SolidThermalState[T]` with zero-defaulted backward-compatible fields:
  - `radAmbientExchange*: T` ($w_{a,i} \ge 0$, $\text{m}^2$)
  - `frictionModel*: ThermalFrictionModel[T]`
  - `softeningModel*: ThermalSofteningModel[T]`
  - `wearCoeff*: T`, `hardness0*: T`, `wearVolume*: T`
- Add `SolidRadiativeEdge*[T: SomeFloat] = object`: `kindA*, kindB*: uint8`, `ownA*, ownB*, subA*, subB*: int32`, `wRad*: T`, resolved `nodeA, nodeB: int32`, `tA, tB: T`.
- Extend `MultiPhysicsConfig[T]` with `radAmbientTemp*: T` (default `T(300)`), `solidThermalPicardIters*: int` (default `48`).
- Add `solidRadiativeEdges*: seq[SolidRadiativeEdge[T]]`, `setRadiativeEnclosure*[T](...)` helper, and pre-allocated scratch `denseToRigidBind: seq[int32]`, `thermSolidSoftW0: seq[T]`, `thermSolidPhi0: seq[T]`, `thermRadEdgeDtG: seq[T]`.
- Wire `combineThermalFriction` across all 4 contact paths (Rigid–Rigid via `pairFrictionOverride`, Soft–Rigid via `stepSoftWithWorldZeroAlloc`, Rigid–Art in `resolveRigidArtContacts`, Soft–Art in `resolveSoftArtContacts`), pass `invPhi = 1/evalStiffnessScale(...)` into soft-body steps, accumulate passive Archard wear on `solidThermalEdges`, and fold gray-body radiation + soft-body discrete enthalpy into `applyCoupledThermalImplicitPcg`.

---

## 3. Live Combined Pre-Flight Prototype Results (`vault/prototypes/cycle102_slice26_preflight_proto.nim`)

Compiled and run directly against live `src/nim_physics` under Nim 2.4.4 across all 6 configurations (`f64`/`f32` $\times$ `ARC SSE2` / `ARC AVX2` / `ORC SSE2`):

| Gate / Metric | `float64` (ARC SSE2 == AVX2 == ORC) | `float32` (ARC SSE2 == AVX2 == ORC) | Status |
|---|---|---|---|
| **COUP-1:** 4-surface closed cavity (w/ $\varepsilon=0$ mirror) + 30%-stretched live 5-tet `SoftBody` ($100\times$ softening) + brake-fade $\mu(T_{\text{int}})$ + conduction + Archard wear (120 steps) | `T=(579.192, 491.984, 446.002) K`, `phi1=0.010000`, `wear=6.1584e-07 m^3`, `maxPic=14`, **`relFirstLaw=3.859e-16`** | `T=(579.309, 491.940, 445.934) K`, `phi1=0.010000`, `wear=6.1585e-07 m^3`, `maxPic=10`, **`relFirstLaw=4.143e-07`** | PASS |
| **RAD-1/2:** Sinkhorn–Knopp closure & Howell C-41 reciprocity | `SK_clos=8.660e-14`, `C41_recip=1.665e-16` | `SK_clos=8.660e-14`, `C41_recip=7.490e-09` | PASS |
| **RAD-4:** 3-Plate Dirichlet Shield ($1000\text{ K}/400\text{ K}, \Delta t=10^6\text{ s}$) | `T3=889.221718 K` (`relErr=5.648e-08`, 7 iters) | `T3=889.221802 K` (`relErr=4.157e-08`, 6 iters) | PASS |
| **TS-2:** Live `SoftBody` micro-tet $1000\times$ softening & normal-stiffness bitwise identity | `microOk=true`, `normalBitwiseIdentical=true`, `W0=2222.2222 J` | `microOk=true`, `normalBitwiseIdentical=true`, `W0=2222.2202 J` | PASS |
| **DET-1:** Exact 64-bit `StateHasher` across `ARC SSE2 == ARC AVX2 == ORC SSE2` | **`0xa25b4077f8c76654`** (100% bitwise exact) | **`0x66f68ee6845221cb`** (100% bitwise exact) | PASS |

---

## 4. Frozen Build Slice 26 Verification Gates (`tests/test_slice26.nim`)

- **`RAD-1`:** Analytical Gebhart–Oppenheim verification (infinite parallel plates, concentric spheres, $\varepsilon=1$ blackbody, $\varepsilon=0$ perfect mirror, 6-face cube symmetry & closure $\le 10^{-13}$ f64 / $10^{-6}$ f32).
- **`RAD-2`:** Howell C-41 / C-11 / C-14 analytical view factors + Sinkhorn–Knopp zero-preserving reciprocity/closure projection + `diffT4Factored` cancellation test.
- **`RAD-3`:** Stiff hot-foil shock ($2500\text{ K}$ vs $300\text{ K}$) inside monolithic `applyCoupledThermalImplicitPcg` (dry & wet): Max-Tangent convergence, strict $T > 0$, exact First-Law conservation ($|\Delta E|/E_0 \le 10^{-13}$ f64 / $10^{-5}$ f32), Second-Law $S_{\text{gen}} \ge 0$.
- **`RAD-4`:** 3-Plate Dirichlet radiation shield steady-state accuracy ($|\Delta T_3|/T_3 \le 10^{-6}$ f64 / $10^{-4}$ f32) at $\Delta t = 10^6\text{ s}$.
- **`TF-1`:** All 3 `ThermalFrictionModel` laws finite, non-negative, monotone on $[1\text{ K}, 5000\text{ K}]$, plus effusivity-weighted $T_{\text{int}}$ steel-on-ice test.
- **`TF-2`:** Live `MultiPhysicsCoupler` coupled brake-fade & warm-grip First-Law conservation across Rigid–Rigid, Soft–Rigid, Rigid–Art, and Soft–Art contacts ($|\Delta E|/E_0 \le 10^{-12}$ f64 / $10^{-4}$ f32).
- **`TS-1`:** Live `SoftBody` cyclic heating/cooling enthalpy conservation inside `applyCoupledThermalImplicitPcg` ($|\Delta E|/E_0 \le 10^{-12}$ f64 / $10^{-4}$ f32), proving elimination of the $+42\text{ J}$ naive energy-creation trap.
- **`TS-2`:** Live `SoftBody` $1000\times$ softening stability (both scalar & `useSimdSnh = true`) and `f32` micro-tet determinant finiteness.
- **`TW-1`:** Passive Archard wear monotonicity (increases with thermal softening $1/\phi(T)$, zero during pure sticking, zero geometry mutation).
- **`COUP-1`:** Full simultaneous 4-feature coupled test (radiation + conduction + $\mu(T)$ + $E(T)$ enthalpy + Archard wear) conserving total energy to machine precision.
- **`REG-1` / `ALLOC-1` / `DET-1`:** Bitwise-identical disabled-path regression against Slice 25, `(0, 0)` steady-state heap allocations, and exact `S == T1 == T4 == T8` + `ARC SSE2 == ARC AVX2 == ORC SSE2` determinism across `float64` & `float32`.

---

## 5. Cartograph Audit & Build Slice 26 Execution Plan

Re-verified `.cartograph/departments/` (only `woodworking`; no physics department) and all 31 Nim widgets in `.cartograph/library/universal/`. No duplicate radiation, thermal-friction, thermal-softening, or Archard-wear widgets exist. Build Slice 26 (Cycle 103) will upgrade, validate (`cartograph validate`), and check in (`cartograph checkin`):
1. `universal-rheology3d-nim` (**v1.6.0 -> v1.7.0**): Note 101 radiative enclosure + view factor + Sinkhorn–Knopp kernels and Note 102 $\mu(T)$, $\phi(T)$, $T_{\text{int}}$, and Archard wear kernels.
2. `universal-snh-xpbd-nim` (**v1.0.0 -> v1.1.0**): `invStiffScale: T = T(1)`, thresholded scale-normalized `f32`-safe determinant, and `evalSnhRefEnergy`.
3. `universal-fluid-coupling3d-nim` (**v1.8.0 -> v1.9.0**): Monolithic SPD gray-body radiative PCG + soft-body discrete enthalpy majorant + $\mu(T_{\text{int}})$ / Archard wear helpers.
