# Cycle 94 (Slot 2) — Build Slice 24 Pre-Flight Spec Freeze

**Date:** 2026-12-20  
**Cycle:** 94 (Slot 2 — Pre-Flight for Build Slice 24, Cycle 95)  
**Builds on:** Note 093 (Dynamic Wetting Hysteresis, Cox–Voinov & Thermocapillary TL-CSS), Note 094 (Heterogeneous Dynamic Thermal Boundaries & Conjugate Solid–Solid Contact Conduction)  
**Live-Codebase Prototype:** `vault/prototypes/cycle94_slice24_preflight_proto.nim` (verified in `float64` & `float32` across ARC SSE2, ARC AVX2, and ORC SSE2)

---

## 1. Frozen Build Slice 24 Scope

Build Slice 24 delivers two tightly-coupled, 100% opt-in, zero-allocation multiphysics capabilities across `rheology.nim`, `pbf_solver.nim`, `soft/coupling.nim`, and `multiphysics_world.nim`:

1. **Dynamic Wetting (Hysteresis, Cox–Voinov & Thermocapillary TL-CSS):**
   - Velocity-regularized contact-angle hysteresis ($\theta_{\text{rec}} \le \theta_{\text{eq}} \le \theta_{\text{adv}}$) recovering exact Furmidge–Dussan–Kawasaki retention across $[10^\circ, 170^\circ]$.
   - Cox–Voinov capillary speed dependence ($\theta_d^3 = \theta_{\text{hys}}^3 + 9\Lambda\,\text{Ca}_{\text{cl}}$) with Landau–Levich–Derjaguin dewetting clamp and **unconditionally passive backward-Euler secant damping** (stable for arbitrary dimensionless stiffness $\gamma \in [0.1, 500]$).
   - Thermocapillary free-surface wetting ($\sigma(T) = \max(\sigma_{\min}, \sigma_0 + \sigma_T(T - T_{\text{ref}}))$, $\theta_{\text{eq/rec/adv}}(T)$) recovering Brzoska critical pinning/depinning thresholds.
   - Kernel-weighted dynamic wall velocity $\mathbf{v}_{w,i}$ accumulated inside `surfGrad1Worker` (zero extra neighbor pass) for exact Galilean invariance and machine-precision linear/angular momentum conservation.
2. **Heterogeneous Dynamic Thermal Walls & Conjugate Solid–Solid Contact Conduction:**
   - Optional per-sample heterogeneous dynamic thermal properties $(k_b, h_b, q''_b, \hat{\mathbf{n}}_b)$ on Rigid, Soft, and Articulation dynamic boundaries (with live rigid/articulation normal rotation and live deformed soft-body triangle normals) + internal volumetric heat source `heatSourceW` ($Q_s$ in W) on `SolidThermalState[T]`.
   - Three pure-kernel solid–solid thermal contact conductance models (`tccConstant`, Cooper–Mikic–Yovanovich 1969 plastic `tccCmyPlastic`, Holm/Batchelor–O'Brien Hertzian `tccHertzElastic`) solved monolithically inside `applyCoupledThermalImplicitPcg` in both **dry mode (`nf == 0`)** and **4-domain wet mode (`Fluid + Rigid + Soft + Articulation`)**.
   - Canonical pair-aggregated `solidThermalEdges` across all 4 solid–solid contact paths (`Rigid–Rigid`, `Rigid–Soft`, `Rigid–Art`, `Soft–Art`), eliminating manifold-point-count inflation and guaranteeing bitwise `S == T1 == T4 == T8` determinism.

---

## 2. Live-Codebase Audit: 9 Integration Traps Caught & Resolved

| # | Module | Trap Discovered in Live Source | Frozen Resolution |
| :--- | :--- | :--- | :--- |
| **1** | `dynamics/world.nim:1749` | `w.step(subDt)` calls `w.cache.endFrame()` at the end of every step, swapping `curr -> prev` and clearing `curr`. Reading `w.cache.curr` yields **zero** Rigid–Rigid contacts. | Read Rigid–Rigid contacts from **`w.cache.prev`**; unpack `(lo, hi)` dense body indices from `PairKey` (`int32(key shr 36)`, `int32((key shr 8) and 0x0FFF_FFFF'u64)`) and map via pre-allocated `denseToRigidBind`. |
| **2** | `dynamics/world.nim:2607` | `w.cache.prev` stores `normalImpulse` from the last rigid substep of length $h_{\text{rigid}} = \text{subDt} / \max(1, w.\text{cfg.substeps})$. Dividing by `subDt` under-reports $F_n$ by `w.cfg.substeps` (4× by default). | Compute Rigid–Rigid normal force as $F_n = (\sum_p J_{n,p}) / (\text{subDt} / \max(1, w.\text{cfg.substeps}))$. Verified to `1.811e-16` (f64) / `9.721e-08` (f32) on live `PhysicsWorld` (`wSub = 1, 4`). |
| **3** | `soft/coupling.nim:209` & `multiphysics_world.nim:4278` | `SoftRigidScratch[T]` has no `normalImpulse` field (and `dLinVel == 0` for static rigid bodies), AND `c.softRigidScratch` is overwritten across `for s in 0 ..< ns:`. | Add `normalImpulse*: seq[T]` to `SoftRigidScratch[T]` accumulating $m_i \cdot \text{penAccum}_i / h_{\text{soft}}$ across soft substeps (verified to `6.440e-13` f64 / `7.317e-05` f32 vs $Mg$ on static floor). Drain into zero-alloc `c.srContacts` inside the `for s in 0 ..< ns` loop. |
| **4** | `multiphysics_world.nim:4706` | `applyCoupledThermalImplicitPcg` is gated by `if nf > 0 and f.hasActiveThermal()` and `dbCount > 0`, skipping dry-mode (`nf == 0`) solid–solid conduction entirely. | Dispatch `applyCoupledThermalImplicitPcg` whenever fluid thermal is coupled OR `(c.cfg.enableSolidThermalCoupling and c.cfg.enableSolidContactConduction and c.hasAnyEnabledSolidThermal())`. Guard all fluid loops & `f.scratch` accesses with `if nf > 0:` (`mpDetDot1` already returns `0` when `nf == 0`). |
| **5** | `multiphysics_world.nim:3114` | `solidThermalLookup` checks `st.enabled and st.conductivity > T(0)`, dropping pure-Robin (`k_b == 0, h_b > 0`) and pure-flux (`k_b == 0, q''_b != 0`) dynamic boundary patches. | Pack optional per-sample `(dbCond, dbRobinH, dbFlux, dbNormal)` when `c.hasDynHetThermal` is active, and gate `solidThermalLookup` on `st.enabled and (kEff > T(0) or hEff > T(0) or qFlux != T(0))`. |
| **6** | `multiphysics_world.nim` | Solid–solid contact edges between a finite-capacity solid (`nodeA >= 0`) and an isothermal solid (`nodeB == -1`, $C_B \le 0$) need Dirichlet coupling rather than skipping `nodeB < 0`. | For `(nodeA >= 0, nodeB >= 0)`: symmetric SPD off-diagonal. For one finite-capacity & one isothermal: add `+dtG` to finite node's `diag`, `-dtG*(T_fin - T_iso)` to `b`, and `+dtG*p_fin` to `Ap`. |
| **7** | `pbf_solver.nim:3530` | `surfGrad1Worker` accumulates `wsum` over static + dynamic boundaries but does not receive `dbVel`. | Add optional `dbVel: ptr UncheckedArray[Vec3[T]] = nil` and `computeWallVel: bool = false` to `computeSurfaceUnityGrad`, accumulating `wvx/y/z += vb * W(r) * dbVel[b]` in the existing loop (zero extra pass) and dividing by `wsum` (static walls contribute velocity `0` automatically). |
| **8** | `pbf_solver.nim:3981` | Cox–Voinov viscosity $\mu_i$ and stiffness factor $A_i$ must stay 100% backward-compatible with Slice 23 when dynamic fields are unset. | Priority for $\mu_i$: `wModel.coxVoinovViscosity` if `> 0`, else fluid/phase `rheology.mu0` (if active), else `0`. Compute exact $A_i = \Delta t \cdot \text{invM}_i \cdot V_i \cdot \sigma_i \cdot \delta_{\text{surf}} \cdot \delta_w \cdot |\mathbf{t}_{\text{raw}}|$. When inactive, `evalDynamicWettingCosTheta` returns `cos(thetaEq)` bit-identically (`0.000e+00` diff). |
| **9** | `pbf_solver.nim:1405` | `collectMultiPhysicsCflBounds` should account for thermocapillary `abs(wModel.sigmaT)` in `sigmaTMax` when `multiPhysicsCfl` is enabled. | Fold `abs(ph.wetting.sigmaT)` and `abs(f.wetting.sigmaT)` into `sigmaTMax` inside `collectMultiPhysicsCflBounds`. |

---

## 3. Frozen Public API Specifications

### 3.1 `src/nim_physics/fluid/rheology.nim` (`universal-rheology3d-nim` v1.4.0 → v1.5.0)
- **Extend `WettingModel[T]`** (all new fields default to `0` / `contactAngleRad`):
  - `thetaRecRad*: T`, `thetaAdvRad*: T`, `hysteresisVelScale*: T`
  - `coxVoinovLogRatio*: T`, `coxVoinovViscosity*: T`
  - `sigmaT*: T`, `tRef*: T`, `sigmaMin*: T`, `thetaT*: T`
- **New pure wetting kernels:**
  - `func hasDynamicWetting*[T: SomeFloat](m: WettingModel[T]): bool {.inline.}`
  - `func evalWettingSigmaAndAngles*[T: SomeFloat](m: WettingModel[T]; temp: T; hasTemp: bool): tuple[sigma, thetaEq, thetaRec, thetaAdv: T] {.inline.}`
  - `func evalDynamicWettingCosTheta*[T: SomeFloat](m: WettingModel[T]; sigma, thetaEq, thetaRec, thetaAdv, uCl, muFluid, aStiff: T): T {.inline.}`
- **New solid–solid thermal contact types & kernel:**
  - `ThermalContactKind* = enum { tccNone, tccConstant, tccCmyPlastic, tccHertzElastic }`
  - `ThermalContactModel*[T: SomeFloat]` with `kind`, `constantConductance`, `roughnessRms`, `asperitySlope`, `microhardness`, `apparentArea`, `effectiveRadius`, `effectiveModulus`
  - `func defaultThermalContactModel*[T: SomeFloat](): ThermalContactModel[T] {.inline.}`
  - `func evalSolidContactConductance*[T: SomeFloat](m: ThermalContactModel[T]; kA, kB, normalForceN: T): T {.inline.}`

### 3.2 `src/nim_physics/fluid/pbf_solver.nim` (`universal-pbf-fluid3d-nim` v1.8.0 → v1.9.0)
- Add `wallVelX*, wallVelY*, wallVelZ*: seq[T]` to `PbfScratch[T]` (allocated lazily inside `ensureSurfaceScratch`).
- Extend `computeSurfaceUnityGrad[T]` with optional `dbVel: ptr UncheckedArray[Vec3[T]] = nil` and `computeWallVel: bool = false`.
- Update `tlWettingWorker[T]` & `applyTripleLineWetting[T]` to evaluate `evalWettingSigmaAndAngles` + `evalDynamicWettingCosTheta` using wall-relative $u_{\text{cl}} = (\mathbf{v}_i - \mathbf{v}_{w,i}) \cdot \hat{\mathbf{t}}_{\text{cl}}$ and exact secant stiffness $A_i$.
- Fold `abs(wetting.sigmaT)` into `collectMultiPhysicsCflBounds`.

### 3.3 `src/nim_physics/soft/coupling.nim` & `src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.6.0 → v1.7.0)
- `SoftRigidScratch[T]`: add `normalImpulse*: seq[T]`, zeroed per step and accumulated as $m_i \cdot \text{penAccum}_i / h_{\text{soft}}$ across substeps.
- `SolidThermalState[T]`: add `heatSourceW*: T` (default `0`).
- `MultiPhysicsConfig[T]`: add `enableSolidContactConduction*: bool` (default `false`) and `solidContactThermal*: ThermalContactModel[T]` (default `tccNone`).
- Per-sample heterogeneous dynamic thermal setters on `MultiPhysicsCoupler[T]`:
  - `setRigidBoundaryThermalSample*[T](c; rigidBindIdx, sampleIdx; conductivity, robinH, imposedFlux: T; localNormal: Vec3[T] = zeroVec3[T]())`
  - `setSoftBoundaryThermalSample*[T](c; softBindIdx, sampleIdx; conductivity, robinH, imposedFlux: T)` (uses live deformed triangle unit normal automatically)
  - `setArtLinkBoundaryThermalSample*[T](c; artBindIdx, linkIdx, sampleIdx; conductivity, robinH, imposedFlux: T; localNormal: Vec3[T] = zeroVec3[T]())`
- Canonical pair-aggregated `solidThermalEdges` gathered from `w.cache.prev` (Rigid–Rigid), `c.srContacts` (Rigid–Soft), `c.raContacts` (Rigid–Art), and `c.saContacts` (Soft–Art), sorted via zero-alloc insertion sort and merged by unique solid pair before `evalSolidContactConductance`.
- `applyCoupledThermalImplicitPcg` runs in both dry mode (`nf == 0`) and 4-domain wet mode (`Fluid + Rigid + Soft + Articulation`).

---

## 4. Verified Pre-Flight Prototype Results (`cycle94_slice24_preflight_proto.nim`)

Executed against live `src/nim_physics` under Nim 2.4.4 (`-d:release --passC:-ffp-contract=off`):

| Check | `float64` | `float32` | Determinism (`ARC SSE2 == ARC AVX2 == ORC SSE2`) |
| :--- | :---: | :---: | :---: |
| **Trap 1/8:** Live `w.cache.prev` Rigid–Rigid $F_n$ (`wSub=1`) | `19.6200 N` (`relErr = 2.778e-10`) | `19.6200 N` (`relErr = 0.000e+00`) | Exact |
| **Trap 1/8:** Live `w.cache.prev` Rigid–Rigid $F_n$ (`wSub=4`) | `19.6200 N` (`relErr = 1.811e-16`) | `19.6200 N` (`relErr = 9.721e-08`) | Exact |
| **Trap 2:** Live `SoftRigidScratch` static floor $F_n$ vs $Mg$ | `15.3281 N` (`relErr = 6.440e-13`) | `15.3270 N` (`relErr = 7.317e-05`) | Exact |
| **DWET:** `REG-1` diff & stiff secant passivity ($\gamma \approx 500$) | `0.000e+00`, `mono = true`, `u20 = 0` | `0.000e+00`, `mono = true`, `u20 = 0` | Exact |
| **SCC:** CMY/Hertz exponents & dry-mode `|dE - dt*Qs|/E0` | `0.950000 / 0.333333`, `0.000e+00` | `0.950000 / 0.333333`, `0.000e+00` | `0x7f9e385f90d4a4ba` (f64) / `0xf1b9957ab275c129` (f32) — **100% bitwise identical** |

---

## 5. Frozen Build Slice 24 Verification Gates (`tests/test_slice24.nim`)

All gates must pass in both `float64` and `float32` under ARC & ORC:
- **`DWET-1`:** Furmidge retention force across hydrophilic `[30°, 70°]`, mixed `[50°, 110°]`, and hydrophobic `[100°, 150°]` windows ($< 2\%$ error) + stick-slip inclined plane pinning/depinning.
- **`DWET-2`:** Cox–Voinov cubic law accuracy, Landau–Levich dewetting clamp, and extreme-stiffness secant passivity ($\gamma \in [0.1, 500]$).
- **`DWET-3`:** Thermocapillary wetting ($\sigma(T)$, $\theta(T)$, combined, and Brzoska critical pinning/depinning threshold).
- **`DWET-4`:** Dynamic wall Galilean invariance ($|F_{\text{rest}} - F_{\text{boosted}}| < 10^{-13}$ f64 / $10^{-5}$ f32) + exact linear/angular momentum conservation (`applyCoupledTripleLineWallReaction`).
- **`DTW-1`:** Heterogeneous dynamic boundary patches (conductive + adiabatic + pure-Robin + imposed flux) on rotated 3D rigid body & deformed soft body with exact energy conservation.
- **`DTW-2`:** Internal volumetric heat source `heatSourceW` ($Q_s$) on finite-capacity rigid/soft/articulation solids ($|\Delta E - \Delta t\sum Q_s|/E_0 < 10^{-12}$ f64 / $10^{-5}$ f32).
- **`SCC-1`:** Dry-mode (`nf == 0`) live Rigid–Rigid (`w.cache.prev`, `wSub = 1, 4`), Rigid–Soft (`c.srContacts`), Rigid–Art, and Soft–Art contact conduction + dynamic-to-isothermal contact.
- **`SCC-2`:** CMY ($F_n^{0.95}$) & Hertzian ($F_n^{1/3}$) scaling laws + manifold-point-count invariance ($N_c = 1, 4, 20$).
- **`SCC-3`:** Full 4-domain (`Fluid + Rigid + Soft + Articulation`) monolithic conjugate conduction with exact energy conservation.
- **`REG-1` / `ALLOC-1` / `DET-1`:** Exact bit-identity with Slice 23 when new flags are off, `0.00 allocs/step` steady state in ARC & ORC, and bitwise `S == T1 == T4 == T8` & `SSE2 == AVX2 == ORC` determinism.

---

## 6. Frozen Cartograph Widget Upgrade Plan (Slot 3)

Per `.cartograph/library/universal/` audit (zero duplicates; no production deploys/releases/merges):
1. `universal-rheology3d-nim` (**`v1.4.0 -> v1.5.0`**): Add dynamic wetting fields & pure kernels (`evalWettingSigmaAndAngles`, `evalDynamicWettingCosTheta`) + `ThermalContactModel` / `evalSolidContactConductance`. Validate & check in.
2. `universal-pbf-fluid3d-nim` (**`v1.8.0 -> v1.9.0`**): Sync `wallVelX/Y/Z`, `computeSurfaceUnityGrad(..., dbVel, computeWallVel)`, dynamic `tlWettingWorker`, and thermocapillary CFL bound. Validate & check in.
3. `universal-fluid-coupling3d-nim` (**`v1.6.0 -> v1.7.0`**): Sync `SoftRigidScratch.normalImpulse`, `SolidThermalState.heatSourceW`, heterogeneous dynamic thermal sample setters, pair-aggregated `solidThermalEdges`, and dry/wet 4-domain `applyCoupledThermalImplicitPcg`. Validate & check in.
