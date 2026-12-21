# Note 123 — Cycle 122 (Slot 2): Build Slice 31 Pre-Flight Spec Freeze & Combined Live Prototype

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 122 (Slot 2 — Build Slice 31 Pre-Flight Spec Freeze)  
**Target Build Slice:** Build Slice 31 (Cycle 123, Slot 3)  
**Synthesizes:** Note 121 (Cycle 120: Multi-Species NCG Condensation Suppression & Henry's Law Partition) + Note 122 (Cycle 121: Pressure-Driven Rayleigh–Plesset / Keller–Miksis Cavitation & Hydrofoil Coupling)  
**Live Prototype:** `vault/prototypes/cycle122_slice31_preflight.nim` (compiles directly against live `src/nim_physics`: `math/*`, `determinism`, `collision/shapes`, `dynamics/spatial`, `dynamics/arena`, `dynamics/world`, `dynamics/articulation`, `parallel/pool`, `fluid/rheology`, `fluid/pbf_solver`)

---

## 1. Executive Summary & Live Codebase Audit

This pre-flight freezes the exact module APIs, numerical invariant gates, Cartograph widget upgrade plan, and integration traps for **Build Slice 31**, unifying:
1. **Multi-Species Gas–Vapor Mixtures & NCG Condensation Suppression:** Generic Clausius–Clapeyron & NIST Antoine saturation curves, Dalton partial-pressure dew-point depression, analytical-Newton bracketed Colburn–Hougen (1934) interfacial balance, Sander (2023) van 't Hoff Henry's law dissolved/free gas partitioning, and conservative M-matrix SPD PBF species diffusion PCG.
2. **Pressure-Driven Cavitation & Hydrofoil Fluid–Rigid–Articulated Coupling:** Suction-clamped PBF + Bernoulli local pressure reconstruction (zero stagnation double-counting), adaptive-substep `float64` RK4 Rayleigh–Plesset (1917/1949) & Keller–Miksis (1980) bubble dynamics with polytropic NCG cushioning, exact $\Delta t$-invariant telescoping acoustic collapse impulse $\sum \max(0, \rho_l \Delta(R^2 \dot{R}))$, exact 4-substep logistic Schnerr–Sauer (2001) mass transfer (eliminating $\alpha_v = 1$ absorbing-boundary lockup), and resolution-independent, energy-budgeted central collapse impulse coupling onto dynamic rigid and articulated (`Articulation[T]`) hydrofoils.

### 10 Live-Code Integration Traps Caught & Resolved

| # | Trap Caught in Live Audit / Prototype | Resolution Frozen for Build Slice 31 |
| :-: | :--- | :--- |
| **1** | **Five Condensation-Edge Call Sites:** `pbf_solver.nim` calls `evalRanzMarshallCondConductance` in **3** places (L4590 diag/RHS, L4720 matvec, L4842 post-flux) and `multiphysics_world.nim` calls it in **2** places (L4760, L5078). Any mismatch breaks SPD and first-law conservation. | Route all 5 sites through one inline helper `evalPairCondConductance[T](vp, ncg, fvI, fvJ, fgI, fgJ, tI, tJ, volI, volJ, uRel)` that returns `evalRanzMarshallCondConductance` bit-identically when `not ncg.enabled`. Note also `VaporPlumeDef` exposes `kL, cpL, muL` (not `prandtlL`), so compute `prL = vp.muL * vp.cpL / max(vp.kL, T(1e-12))`. |
| **2** | **`f.scratch.lam` Substep Timing & 3 Entry Points:** `f.scratch.lam[i] <= 0` is valid immediately after PBF constraint iterations inside `stepSubstepSlab` (2 paths), `stepSubstepCsr`, and `stepMultiPhysicsImpl`. | Evaluate `P_pbf,i = max(0, -f.scratch.lam[i] / (V0 * subDt^2))` with the exact substep `subDt` inside shared helpers `applySpeciesDiffusionImplicitPcg` and `applyCavitationSubstep` hooked into all substep paths. |
| **3** | **Morton Z-Order Permutation of 6 New Lazy Arrays:** `sortParticlesMorton` (L1735) must permute active `gasFrac`, `bubbleR`, `bubbleRDot`, `bubbleR0`, `bubblePGas0`, `cavAcImpulse` alongside `pos/vel/vaporFrac`. | Keep all 6 arrays `len == 0` when disabled (zero bytes, zero instructions, bit-exact Slice 1–30 regression); when `len == n`, permute via pre-reserved `mortonTmp*` scratch buffers and keep `addParticle`/`addFluidBox` synchronized. |
| **4** | **Nim Style-Insensitivity Keyword Collision:** `shL` collides with Nim's built-in bit-shift keyword `shl`. | Name the Sherwood-over-length parameter `shOverL` everywhere across `rheology.nim` and Cartograph widgets. |
| **5** | **Cavitation `vaporFrac` vs Thermal `enthalpy` Sync:** When both `hasActiveBoiling()` and `hasActiveCavitation()` are active, `applyThermalImplicitPcg` derives `vaporFrac` from `enthalpy`. | When `f.hasActiveThermal()` and `hasBoilingPhase(tp)`, adjust `f.enthalpy[i]` by `tp.latentHeatVap * (fvNew - fvOld)` when Schnerr–Sauer updates `vaporFrac[i]`; when thermal is disabled (isothermal hydrofoil), `f.enthalpy` stays `len == 0`. |
| **6** | **Multi-Sample Hydrofoil Collapse Impulse Resolution Dependence:** Applying full `J_cav` to each of `nB` nearby boundary samples scales injected impulse/KE linearly with sampling density. | Two-pass zero-alloc per-particle weighting: Pass 1 sums `w_b = psi_b / r_eff` and finds `r_min_eff`; compute energy-capped `J_tot <= sqrt(2 * eta_ac * E_avail / invM_sys)`; Pass 2 distributes `(w_b / W_sum) * J_tot * dHat_ib` equally and oppositely to fluid particle `i` and rigid/soft/articulated sample `b` (pre-flushing `c.artLinkImp` per Trap 9). |
| **7** | **`f32` Precision Underflow in Newton & Bubble Collapse:** Finite-difference Newton and `float32` RK4 near $R_{\min} \sim 40\text{–}90\ \mu\text{m}$ suffer ULP loss. | Execute both `evalColburnHougenExact` (analytical $dP_{\text{sat}}/dT$) and `stepBubbleAdaptiveRk4` in internal `float64`, casting only at the generic `T` API boundary. |
| **8** | **Zero-Alloc & Parallel Determinism in Species Diffusion PCG:** Per-step scratch allocations or non-deterministic reductions would fail `ALLOC-1` / `DET-1`. | Pre-reserve lazy `specB, specDiag, specX, specR, specZ, specP, specAp, specChunkSums` in `PbfScratch[T]`; use fixed-chunk deterministic reductions matching `pcgChunkSums`. |
| **9** | **Gas-Side vs Liquid-Side Sherwood Number (Caught Live in Prototype!):** Using liquid-side $\text{Re}_l = \rho_l u_{\text{rel}} d_b / \mu_l$ inside `evalPairCondConductance` overstated gas-side mass transfer by $\sim 15\times$ (`ratio = 0.9048` at 7.4% air). | Compute gas-side $\text{Re}_g = \rho_v u_{\text{rel}} d_b / \mu_g$ ($\mu_g \approx 1.8\times 10^{-5}\text{ Pa}\cdot\text{s}$) for $\text{Sh}_g / d_b$, while keeping liquid-side $\text{Re}_l$ for $h_{\text{pure}}$; immediately restores physical suppression (`gBase = 1.4029e+03 -> gSup = 5.0391e+02`, ratio `0.3592`). |
| **10** | **Bubble RK4 CFL Calibration (Caught Live in Prototype!):** `cflBubble = 0.05` slightly exceeded the `1e-6` Hamiltonian drift gate at $R_{\min} = 79.8\ \mu\text{m}$. | Freeze default `cflBubble = T(0.02)` — cuts conservative RP Hamiltonian drift to `1.732e-07` (f64) / `5.439e-07` (f32) with ~200 scalar substeps. |

---

## 2. Cartograph Registry Audit & Upgrade Plan

Verified `.cartograph/` links (`departments` -> `Departments`, `library` -> `Widget_Library`; no physics department exists). Re-audited `.cartograph/library/` across all `widget.json` manifests: no standalone NCG-mixture, Colburn–Hougen, Henry's law, Rayleigh–Plesset, Keller–Miksis, or Schnerr–Sauer widgets exist. Build Slice 31 extends the three existing `nim-physics` Cartograph widgets (zero duplicates, strict backward compatibility):

| Widget | Version Bump | Additions |
| :--- | :---: | :--- |
| `universal-rheology3d-nim` | `v1.11.0 -> v1.12.0` | `SatCurveKind`, `NcgMixtureDef[T]`, `defaultNcgWaterAir[T]`, `evalPSat`, `evalTSat`, `evalNcgMoleFrac`, `evalDewPoint`, `evalColburnHougenExact`, `evalHenryPartition`, `evalPairCondConductance`, `BubbleModelKind`, `CavitationDef[T]`, `BubbleState[T]`, `BubbleStepResult[T]`, `defaultCavitationWater[T]`, `evalLocalFluidPressure`, `stepBubbleAdaptiveRk4`, `stepSchnerrSauerLogistic` |
| `universal-pbf-fluid3d-nim` | `v1.12.0 -> v1.13.0` | Lazy `gasFrac`, `bubbleR`, `bubbleRDot`, `bubbleR0`, `bubblePGas0`, `cavAcImpulse` + `mortonTmp*` scratch, `applySpeciesDiffusionImplicitPcg`, `applyCavitationSubstep`, unified `evalPairCondConductance` across thermal PCG workers |
| `universal-fluid-coupling3d-nim` | `v1.13.0 -> v1.14.0` | Two-pass resolution-independent, energy-budgeted central cavitation collapse impulse distribution onto dynamic rigid, soft, and articulated (`Articulation[T]`) boundary samples (with Trap 9 `artLinkImp` pre-flush) |

---

## 3. Frozen Build Slice 31 Module APIs

### 3.1 `src/nim_physics/fluid/rheology.nim` (+ `universal-rheology3d-nim` v1.12.0)
- `SatCurveKind* = enum sckClausiusClapeyron, sckAntoineWater`
- `NcgMixtureDef*[T: SomeFloat]` with `defaultNcgWaterAir*[T]()` (`enabled: false` by default)
- `evalPSat*[T](m: NcgMixtureDef[T]; tempK: T): T`
- `evalTSat*[T](m: NcgMixtureDef[T]; pPa: T): T`
- `evalNcgMoleFrac*[T](m: NcgMixtureDef[T]; wGas: T): T`
- `evalDewPoint*[T](m: NcgMixtureDef[T]; pTot, wGas: T): T`
- `evalColburnHougenExact*[T](m: NcgMixtureDef[T]; pTot, tWall, wGas, hPure, shOverL: T): tuple[hEff, tInt, tDew: T, iters: int]`
- `evalHenryPartition*[T](m: NcgMixtureDef[T]; pTot, tempK, fGasTot, fVapor: T): tuple[wEq, fDiss, fFree: T]`
- `evalPairCondConductance*[T](vp: VaporPlumeDef[T]; ncg: NcgMixtureDef[T]; fvI, fvJ, fgI, fgJ, tI, tJ, volI, volJ, uRelMag: T): T`
- `BubbleModelKind* = enum bmkRayleighPlesset, bmkKellerMiksis`
- `CavitationDef*[T: SomeFloat]`, `BubbleState*[T: SomeFloat]`, `BubbleStepResult*[T: SomeFloat]`, `defaultCavitationWater*[T]()` (`enabled: false`, `cflBubble: T(0.02)`)
- `evalLocalFluidPressure*[T](cav: CavitationDef[T]; lamI, vol0, subDt: T; velI, uFrame: Vec3[T]): T`
- `stepBubbleAdaptiveRk4*[T](cav: CavitationDef[T]; st: BubbleState[T]; pInf, pV, dt: T): BubbleStepResult[T]`
- `stepSchnerrSauerLogistic*[T](cav: CavitationDef[T]; fvIn, pLocal, pV, alphaNucSeed, dt: T): tuple[fv, alphaV: T]`

### 3.2 `src/nim_physics/fluid/pbf_solver.nim` (+ `universal-pbf-fluid3d-nim` v1.13.0)
- Add `ncg*: NcgMixtureDef[T]` and `cavitation*: CavitationDef[T]` to `PbfConfig[T]` and `FluidPhaseDef[T]` (default disabled).
- Lazy per-particle fields on `PbfFluidSystem[T]`: `gasFrac*`, `bubbleR*`, `bubbleRDot*`, `bubbleR0*`, `bubblePGas0*`, `cavAcImpulse*`, `cavEAvail*` (all `len == 0` when disabled) + `hasActiveNcg*`, `hasActiveCavitation*`, `setParticleGasFrac*`, `setParticleBubbleState*`.
- `applySpeciesDiffusionImplicitPcg*[T](f: var PbfFluidSystem[T]; dt: T; useSlab: bool; poolPtr: ptr ForkJoinPool = nil): int`
- `applyCavitationSubstep*[T](f: var PbfFluidSystem[T]; subDt: T; uFrame: Vec3[T] = zeroVec3[T](); poolPtr: ptr ForkJoinPool = nil)`

### 3.3 `src/nim_physics/fluid/multiphysics_world.nim` (+ `universal-fluid-coupling3d-nim` v1.14.0)
- Route both `applyCoupledThermalImplicitPcg` condensation loops through `evalPairCondConductance`.
- Add `applyCoupledCavitationImpulse*[T](c: var MultiPhysicsCoupler[T]; f: var PbfFluidSystem[T]; w: var PhysicsWorld[T]; softs: var seq[SoftBody[T]]; arts: var seq[Articulation[T]]; dbCount: int; useSlab: bool)` inside `stepMultiPhysicsImpl` when `nf > 0 and dbCount > 0 and f.hasActiveCavitation()`.

---

## 4. Live Pre-Flight Prototype Verification Results

Executed `vault/prototypes/cycle122_slice31_preflight.nim` on Nim 2.4.4 (`-d:release --threads:on --passC:-ffp-contract=off`) across `ARC SSE2`, `ARC AVX2` (`-mavx2 -mfma`), and `ORC SSE2`, with `S, T=1, T=4, T=8`:

| Gate | Description | Measured `float64` | Measured `float32` | Pass Threshold |
| :--- | :--- | :---: | :---: | :--- |
| `NCG-1` | Antoine saturation round-trip & dew-point depression | `rt = 0.000e+00 K` | `rt = 0.000e+00 K` | `< 1e-12` (f64) / `< 1e-4` (f32) |
| `NCG-2` | Analytical-Newton Colburn–Hougen + gas-side `Sh_g` suppression | `maxIters = 5`, `ratio = 0.3592` | `maxIters = 5`, `ratio = 0.3592` | `<= 5 iters`, monotone, bit-exact disabled |
| `NCG-3` | Sander (2023) Henry's law equilibrium, exsolution & 2-phase balance | `wEq = 22.35 ppm` | `wEq = 22.35 ppm` | mass balance `< 1e-13` / `< 1e-6` |
| `NCG-4` | M-matrix SPD species diffusion PCG on live `PbfFluidSystem` slab | `massErr = 0.000e+00` | `massErr = 1.656e-07` | `< 1e-13` / `< 1e-5`, discrete max principle |
| `CAV-1` | Pure Rayleigh $\tau_R$ & conservative RP Hamiltonian (`cfl = 0.02`) | `tauErr = 5.204e-04`, `dE = 1.732e-07` | `tauErr = 5.204e-04`, `dE = 5.439e-07` | `tauErr < 2e-3`, `dE < 1e-6` / `< 5e-6` |
| `CAV-2` | Keller–Miksis damping & $\Delta t$-invariant telescoping impulse | `dtInv = 2.117e-05` | `dtInv = 2.116e-05` | `< 1e-3` across $20\times$–$100\times$ $\Delta t$ |
| `CAV-3` | Logistic Schnerr–Sauer hydrofoil streamline ($\sigma = 0.6$) | `maxAv = 0.9996`, `teAv = 0.0000` | `maxAv = 0.9996`, `teAv = 0.0000` | `maxAv > 0.90`, `teAv < 1e-3`, $f_v \in [0,1]$ |
| `CAV-4` | Suction-clamped PBF + Bernoulli pressure reconstruction | `pHydro == pStag`, `pSuc < P_v` | `pHydro == pStag`, `pSuc < P_v` | zero stagnation double-count, suction drop |
| `CAV-5` | Live `PhysicsWorld` rigid & `Articulation` flap collapse impulse | Rig `(0.0, 6.166e-21)`, Art `(0.0, 0.0)` | Rig `(0.0, 1.508e-12)`, Art `(1.164e-10, 1.455e-11)` | `|dP|, |dL| < 1e-14` / `< 1e-6`, `KE <= eta*E` |
| `ALLOC-1` | Steady-state heap allocations (ARC & ORC) | `0 bytes` | `0 bytes` | `(0, 0)` steady-state allocations |
| `DET-1` | `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2` | `0x121832aff85d49f5` | `0xbceef4688ccb164e` | 100% bitwise identical across all builds |

---

## 5. Build Slice 31 Execution Checklist (Cycle 123, Slot 3)

1. Implement frozen APIs in `src/nim_physics/fluid/rheology.nim`, `pbf_solver.nim`, and `multiphysics_world.nim`.
2. Add comprehensive `tests/test_slice31_ncg_cavitation.nim` covering all 12 gates (`NCG-1..4`, `CAV-1..5`, `REG-1`, `ALLOC-1`, `DET-1`) in both `float64` and `float32`.
3. Run full `nimble test` (verify all 32/32 suites pass with 0 failures, ARC & ORC, SSE2 & AVX2, `S == T1 == T4 == T8`).
4. Upgrade, validate (`cartograph validate`), and check in (`cartograph checkin`) `universal-rheology3d-nim` v1.12.0, `universal-pbf-fluid3d-nim` v1.13.0, and `universal-fluid-coupling3d-nim` v1.14.0.
5. Record build results in `vault/124-slice31-build-results.md`, update `vault/CYCLE_STATE.json` (`cycle: 124, builds_completed: 31`), and commit locally on `main`.
