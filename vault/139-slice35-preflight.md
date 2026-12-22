# Note 139 — Cycle 138 (Slot 2): Build Slice 35 Pre-Flight Spec Freeze & Live Combined Prototype

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 138 (Slot 2 — Build Slice 35 Pre-Flight Spec Freeze)  
**Target Build Slice:** Build Slice 35 (Cycle 139, Slot 3)  
**Synthesizes:** Note 137 (Cycle 136: Coupled Soot-Fouling Conductive Thermal Resistance & Hot-Wall Oxidative Burn-Off) + Note 138 (Cycle 137: Bubble-Cloud Acoustic Dispersion, Attenuation & Multi-Bubble Secondary Bjerknes Coupling)  
**Live Prototype:** `vault/prototypes/cycle138_slice35_preflight.nim` (compiles & runs directly against live `src/nim_physics`: `math/{vec3,quat,transform}`, `determinism`, `parallel/pool`, `fluid/rheology`, `fluid/view_factors`, `fluid/acoustic_probes`)

---

## 1. Executive Summary & Live Codebase Audit

This pre-flight freezes the exact module APIs, numerical invariant test gates, Cartograph widget upgrade plan, and live-code integration traps for **Build Slice 35**, unifying:

1. **Part A — Coupled Soot-Fouling Conductive Thermal Resistance & Hot-Wall Oxidative Burn-Off:** Porous soot deposit conductivity (`sfkConstant` ORNL Lance et al. 2009 `0.041 W/(m·K)` + `sfkPorousEffective` Maxwell–Eucken / solid-bridge / Rosseland pore radiation), cancellation-free SPD M-matrix-preserving series fouling conductance (`evalFouledRobinWallConductance`) & self-limiting exposed cake surface temperature (`evalFouledWallSurfaceTemp`), hot-wall oxidative soot burn-off (Nagle & Strickland-Constable 1962 / Stanmore 2001 Arrhenius + Frank-Kamenetskii $\text{O}_2$ mass-transfer limiting + Arthur 1951 $\text{CO}/\text{CO}_2$ branching), deterministic 2-pass parallel SPH burn-off (`applyWallSootBurnOffSubstep`), and verified clean-optics restoration in live `DynamicRadiativeEnclosure`.
2. **Part B — Bubble-Cloud Acoustic Dispersion/Attenuation & Multi-Bubble Secondary Bjerknes Coupling:** 3-regime overflow- & cancellation-free Prosperetti (1977) complex polytropic index $\Phi(\omega)$, unified Commander & Prosperetti (1989) + Wood's Law (1930/1941) dispersion relation with Kahan passivity-preserving complex square root, dedicated zero-alloc 3D Amanatides–Woo DDA `AcousticVoxelGrid[T]` feeding `depositAttenuatedMonopoleEvent` on live `AcousticProbe3D[T]`, and momentum-conserving Secondary Bjerknes inter-bubble coupling (telescoping transient + Mettin et al. 1997 harmonic sign-reversal + $\beta_{\text{rad}}$-clamped radial acoustic pressure focusing).

### 8 Live-Code Integration Traps Caught & Resolved

| # | Trap Caught in Live Audit | Resolution Frozen for Build Slice 35 |
| :-: | :--- | :--- |
| **1** | **`aEff == T(0)` on Pure Cleary Dirichlet Walls at All 6 Static-Boundary Sites:** `pbf_solver.nim:4796, 4903, 5053` and `multiphysics_world.nim:4990, 5312, 5633` only compute `aEff` when `hb > T(0)` (or `qb != T(0)`). Passing `aEff = 0` to `evalFouledRobinWallConductance` silently bypasses fouling on pure Dirichlet walls. | Compute `aEff` whenever `hb > T(0) or qb != T(0) or (hasWallSootThermal and sbFoulVol[b] > T(0))` at all 6 static-boundary sites. Verified in `FOUL-2` (`ClearyDrop = 2.95%` on `hb = 0`). |
| **2** | **6 Static-Boundary Robin Sites (Not Just 4 in `multiphysics_world.nim`):** Note 137 listed 4 sites in `multiphysics_world.nim` (where line `4660` is actually dynamic rigid/soft `c.dbHet`), while `pbf_solver.nim` has 3 standalone static-boundary sites (`4803` diag/RHS, `4904` matvec, `5060` post-Picard) alongside `multiphysics_world.nim`'s 3 static-boundary sites (`4994` diag/RHS, `5314` matvec, `5635` post-Picard). | Route all **6** static-boundary sites (3 in `pbf_solver.nim`, 3 in `multiphysics_world.nim`) through the identical `evalFouledRobinWallConductance` helper so PCG diagonal, matvec, and post-Picard enthalpy match bit-for-bit. Leave `multiphysics_world.nim:4660` (dynamic `c.dbHet`) unchanged. |
| **3** | **`combHeatJ` Gating & Overwrite Hygiene in Both Solvers:** Both `pbf_solver.nim:5242` and `multiphysics_world.nim:4417` gate `combHeatJ` solely on `hasActiveSoot() or hasActiveTwoStepCombustion()`; and `applySootKineticsSubstep` / `applyTwoStepCombustionSubstep` overwrite `combHeatJ[i] = ...` each substep. | Add `hasActiveWallSootOxidation(f)` and include it in BOTH `pbf_solver.nim:5242` and `multiphysics_world.nim:4417`. Inside `applyWallSootBurnOffSubstep` (which runs after gas-phase combustion), zero `combHeatJ` first ONLY when `not (f.hasActiveSoot() or f.hasActiveTwoStepCombustion())`, then additively accumulate `combHeatJ[i] += T(qOxJ)`. |
| **4** | **Live Static-Boundary Neighbor Direction Is `i -> b` (`sbSlab`/`sbOff`), Not `b -> i`:** `pbf_solver.nim` stores fluid-to-static-boundary neighbors only. Building a reverse `b -> i` CSR would add heap churn and maintenance cost. | Invert Pass 1a cleanly with zero new neighbor lists: Pass 1a canonical `i = 0..<nf` gather into per-wall scratch (`burnWallWsum`, `burnWallYO2`, `burnWallRho`, `burnWallMO2Avail`); Pass 1b parallel over walls `0..<ns` (NSC/Arrhenius + Arthur + exp-Euler `burnDmReqBuf`); Pass 1c parallel over fluid `0..<nf` (gather $\text{O}_2$ draw $D_i \to \phi_i$); Pass 2a parallel fluid update + Pass 2b canonical `i -> b` `sbFoulVol` decrement. Verified in `BURN-2` (`S==T1==T4==T8`, `0 B` allocs). |
| **5** | **Optical Column vs Porous Cake Thickness & Clean-Optics Restoration:** `sbFoulVol[b]` stores dense *solid* carbon volume $V_{\text{solid}}$. Optical Beer–Lambert attenuation depends on solid column thickness $V_{\text{solid}}/A_{\text{patch}}$ (already in `syncWallSootFoulingToEnclosure`), whereas conductive insulation depends on porous cake thickness $\delta_{\text{cake}} = V_{\text{solid}} / ((1 - \phi_s) A_b)$. | Keep `syncWallSootFoulingToEnclosure` using dense $V_{\text{solid}}/A_{\text{patch}}$ for Beer–Lambert optical depth, and use `evalCakeThicknessFromSolidVol(sbFoulVol[b], aPatchB, porosity)` for conductive $R''_{\text{foul}} = \delta_{\text{cake}}/k_{\text{soot}}$. Verified in `OPT-REGEN-1` against live `view_factors.nim`: burning `sootFoulThickness` `0 -> 50 um -> 0` triggers `refreshDynamicRadiativeEnclosure` (`rebuilds: 1 -> 2 -> 3`) and restores `W01` bit-exactly (`0.03149 -> 0.09466 -> 0.03149`, `err = 0.00e+00`). |
| **6** | **`multiphysics_world.nim:7773` Zeros `cavAcImpulseSigned` After Probe Deposition:** Reading `cavAcImpulseSigned` on the next substep for radial acoustic pressure focusing $\Delta P_{\text{rad},i}$ would read all zeros in coupled runs. | Add dedicated lazy, Morton-permuted per-particle arrays `cavVdotMean: seq[T]` and `cavSMeanPrev: seq[T]` written inside `applyCavitationSubstep` (`cavSMeanPrev[i] = res.acImpulseSigned / subDt`, `cavVdotMean[i] = nBub * (4*PI/3) * (rEnd^3 - rStart^3) / subDt`) and **never** cleared by `multiphysics_world.nim:7773`. |
| **7** | **Carrier Frequency `fCenterHz` & Dedicated `AcousticVoxelGrid[T]`:** `AcousticProbe3D[T]` (v1.0.0) has no carrier-frequency field, and `VoxelMediaGrid[T]` in `view_factors.nim` carries radiative WSGGM/soot channels unrelated to acoustics. | Keep `AcousticProbe3D[T]` struct layout 100% unchanged (v1.1.0 only adds `depositAttenuatedMonopoleEvent`); store `fCenterHz*: T` (default `20000.0` Hz; `0.0` -> Wood's-law limit) on `BubbleCloudAcousticsDef[T]`; and add a lightweight, zero-alloc `AcousticVoxelGrid[T]` in `multiphysics_world.nim` (rasterized only when `hasActiveBubbleCloudAcoustics()` and `c.acousticProbes.len > 0`). |
| **8** | **Morton Permutation & `fluidStateHash` Completeness:** All new lazy per-particle arrays (`cavVdotMean`, `cavSMeanPrev`) must survive `addFluidParticle`, `reorderParticlesMorton`, and be included in `fluidStateHash`. | Wire `cavVdotMean` and `cavSMeanPrev` into `ensureSlice35BjerknesState`, `addFluidParticle`, `reorderParticlesMorton` (with scratch temp buffers), and `fluidStateHash`, and ensure `sbFoulVol` is hashed whenever `hasActiveSootThermophoresis() or hasActiveWallSootOxidation() or hasActiveWallSootThermal()`. |

---

## 2. Frozen Module Layout & Generic `T: SomeFloat` API Spec

### 2.1 `src/nim_physics/fluid/rheology.nim` (`universal-rheology3d-nim` v1.15.0 -> v1.16.0)

**Part A Types & Procs (all pure `func`, zero allocations):**
- `SootConductivityKind* = enum sfkConstant, sfkPorousEffective`
- `SootFoulingThermalDef*[T: SomeFloat]`: `enabled: bool` (default `false`), `kind: SootConductivityKind` (`sfkConstant`), `kConst: T` (`0.041`), `porosity: T` (`0.96`), `kSolidCarbon: T` (`1.6`), `kGasRef: T` (`0.0263`), `tRef: T` (`300.0`), `fBridge: T` (`0.175`), `betaPore: T` (`1.0e5`).
- `WallSootOxidationMode* = enum wsoNagleStricklandConstable, wsoArrhenius`
- `WallSootOxidationDef*[T: SomeFloat]`: `enabled: bool` (default `false`), `mode: WallSootOxidationMode` (`wsoNagleStricklandConstable`), `rhoCarbon: T` (`1800.0`), `aOx: T` (`1.2e3`), `taOx: T` (`18040.9`), `nO2: T` (`1.0`), `kMassTransfer: T` (`0.05`), `pGasPa: T` (`101325.0`), `molMassGas: T` (`0.02897`).
- `SootOxBranching*`: `fCo, fCo2, nuO2, nuCo, nuCo2, dhOx: float64`.
- `defaultSootFoulingThermal*[T](enabled = false)`, `defaultWallSootOxidation*[T](enabled = false)`
- `evalSootDepositConductivity*[T](cfg: SootFoulingThermalDef[T]; tCakeK: T): T`
- `evalCakeThicknessFromSolidVol*[T](solidVol, patchArea, porosity: T): T`
- `evalFouledRobinWallConductance*[T](gClean, aEff, rFoulAreal: T): T`
- `evalFouledWallSurfaceTemp*[T](tWall, tGas, gEff, aEff, rFoulAreal: T): T`
- `evalArthurCoCo2Branching*(tSurfK: float64): SootOxBranching`
- `evalWallSootOxidationRate*[T](cfg: WallSootOxidationDef[T]; tSurfK, yO2, rhoGas: T; branching: SootOxBranching): T`

**Part B Types & Procs (all pure `func`, zero allocations):**
- `BubbleCloudAcousticsDef*[T: SomeFloat]`: `enabled: bool` (default `false`), `rhoL: T` (`998.2`), `cL: T` (`1482.0`), `muL: T` (`1.002e-3`), `sigma: T` (`0.0728`), `pAmbient: T` (`101325.0`), `pVapor: T` (`2338.0`), `rhoGas: T` (`1.2`), `gammaGas: T` (`1.4`), `diffThermalG: T` (`2.1e-5`), `fCenterHz: T` (`20000.0`), `alphaMax: T` (`0.5`).
- `BubbleDispersionResult*[T: SomeFloat]`: `cPhase, alphaAtt, omega0, bTotal, kappaEff, zProbe: T`.
- `BjerknesDef*[T: SomeFloat]`: `enabled: bool` (default `false`), `radialCoupling: bool` (`true`), `rhoL: T` (`998.2`), `cSoft: T` (`1.5`), `dMin: T` (`1e-4`), `betaRadMax: T` (`0.5`), `rCutoff: T` (`0.05`).
- `defaultBubbleCloudWater*[T](enabled = false)`, `defaultBjerknesWater*[T](enabled = false)`
- `evalProsperettiPhi*(omega, r0, gammaGas, diffThermalG: float64): tuple[phiRe, phiImOverOmega: float64]`
- `evalBubbleCloudDispersion*[T](cfg: BubbleCloudAcousticsDef[T]; alphaV, r0, omega: T): BubbleDispersionResult[T]`
- `evalSecondaryBjerknesTransientPair*[T](cfg: BjerknesDef[T]; posI, posJ: Vec3[T]; rI, rJ, vDotI, vDotJ: T): Vec3[T]`
- `evalSecondaryBjerknesHarmonicPair*[T](cloudCfg: BubbleCloudAcousticsDef[T]; bjCfg: BjerknesDef[T]; posI, posJ: Vec3[T]; r0I, r0J, pDriveAmp, omegaDrive: T): Vec3[T]`

### 2.2 `src/nim_physics/fluid/acoustic_probes.nim` (`universal-acoustic-probe3d-nim` v1.0.0 -> v1.1.0)

- Add `depositAttenuatedMonopoleEvent*[T: SomeFloat](pr: var AcousticProbe3D[T]; srcPos: AcousticVec3[T]; tEmit, tauEff, ampTrans, zProbe, acImpulseSigned, eAcoustic, sPeakPos: float64)` in `cg/universal_acoustic_probe3d_nim/src/acoustic_probe3d_lib.nim` and re-export the `Vec3[T]` overload in `src/nim_physics/fluid/acoustic_probes.nim`.
- `AcousticProbe3D[T]` struct layout and `depositMonopoleEvent` remain 100% unchanged (backwards compatible with v1.0.0).

### 2.3 `src/nim_physics/fluid/pbf_solver.nim` (`universal-pbf-fluid3d-nim` v1.16.0 -> v1.17.0)

- Add default-disabled configs to `PbfConfig[T]` and `FluidPhaseDef[T]`:
  - `wallSootThermal*: SootFoulingThermalDef[T]`
  - `wallSootOxidation*: WallSootOxidationDef[T]`
  - `bubbleCloudAcoustics*: BubbleCloudAcousticsDef[T]`
  - `bjerknes*: BjerknesDef[T]`
- Add active-feature predicates: `hasActiveWallSootThermal`, `hasActiveWallSootOxidation`, `hasActiveBubbleCloudAcoustics`, `hasActiveBjerknes`.
- Add lazy SoA arrays on `PbfFluidSystem[T]` (Morton-permuted & hashed): `cavVdotMean*: seq[T]`, `cavSMeanPrev*: seq[T]`.
- Add pre-allocated scratch buffers on `PbfScratch[T]` for zero-alloc burn-off (`burnWallWsum`, `burnWallYO2`, `burnWallRho`, `burnWallMO2Avail`, `burnWallDmReq`, `burnWallNuO2`, `burnWallNuCo`, `burnWallNuCo2`, `burnWallDhOx`, `burnFluidPhi`) and Bjerknes (`bjForceBuf`, `bjDpRadBuf`, `mortonTmpCavVdotMean`, `mortonTmpCavSMeanPrev`).
- Update all 3 static-boundary thermal sites (`4803`, `4904`, `5060`) to compute `aEff` when fouled and call `evalFouledRobinWallConductance`; update `combHeatJ` gate (`5242`).
- Add `applyWallSootBurnOffSubstep(f, dt, useSlab, poolPtr)` called immediately after `applySootThermophoresisSubstep` in all 3 `stepFluid` paths.
- Add `applySecondaryBjerknesSubstep(f, dt, useSlab, poolPtr)` (read-only gather over Morton-sorted `ffSlab`/`ffOff` neighbors; writes `bjForceBuf` velocity impulse and clamped `bjDpRadBuf` fed into `applyCavitationSubstep`'s `pLoc`).

### 2.4 `src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.17.0 -> v1.18.0)

- Update all 3 static-boundary thermal sites (`4994`, `5314`, `5635`) to compute `aEff` when fouled and call `evalFouledRobinWallConductance`; update `hasCombHeat` gate (`4417`).
- Add `AcousticVoxelGrid[T]` + `initAcousticVoxelGrid` + `rasterizeBubbleCloudToAcousticGrid` + `ddaAcousticPath`, and route `depositCavitationAcousticProbes` through `ddaAcousticPath` + `depositAttenuatedMonopoleEvent` when `f.hasActiveBubbleCloudAcoustics()`.

---

## 3. Calibrated Numerical Invariant Test Matrix (Live Prototype Verified)

Executed `vault/prototypes/cycle138_slice35_preflight.nim` directly against live `src/nim_physics` with **Nim 2.4.4**, `-d:release --threads:on --passC:"-ffp-contract=off"` across **ARC SSE2**, **ARC AVX2 (`-march=native`)**, and **ORC SSE2**:

| Gate | Description | `float64` Measured | `float32` Measured | Frozen Slice 35 Gate (`f64` / `f32`) |
| :--- | :--- | :--- | :--- | :--- |
| **FOUL-1** | `sfkConstant` ORNL & `sfkPorousEffective` (300/900/1200 K) | `0.04100`, `0.04071 / 0.08452 / 0.10593` | `0.04100`, `0.04071 / 0.08452 / 0.10593` | `kConst == 0.041`, strict monotonic rise |
| **FOUL-2** | Live `evalRobinWallConductance` series fouling + Cleary Trap 1 | `zeroExact=true`, `relErrG=1.504e-16`, `relFlux=8.402e-16`, Cleary `-2.95%` | `zeroExact=true`, `relErrG=1.693e-08`, `relFlux=7.986e-08`, Cleary `-2.95%` | `< 1e-13` / `< 5e-6` & bit-exact `G(0)` |
| **BURN-1** | Arthur CO/CO₂ IUPAC balance & NSC/Arrhenius kinetics | `massBal=4.441e-16`, `fCO=0.0710/0.9327`, `NSC(1200)=5.996e-05` | identical | `massBal < 1e-14`, monotonic cold->hot |
| **BURN-2** | Stiff $100\times$ 2-pass parallel SPH burn-off (`i -> b`) | `relC/O/E = 1.18e-16 / 0.00 / 1.72e-16`, `S==T1==T4==T8` | `5.63e-08 / 1.89e-09 / 1.89e-09`, `S==T1==T4==T8` | `< 1e-13` / `< 1e-5`, positivity, bit-exact |
| **OPT-REGEN-1** | Live `DynamicRadiativeEnclosure` `0 -> 50 um -> 0` | `W01: 0.03149 -> 0.09466 -> 0.03149` (`err=0.00e+00`, rebuilds `1->2->3`) | `err=0.00e+00`, rebuilds `1->2->3` | `< 1e-12` / `< 1e-5` & rebuild count +2 |
| **DISP-1/2** | Prosperetti $\Phi(\omega)$, Wood's law, stop-band passivity | `bThErr=1.42e-13`, `woodErr=1.80e-14` (`100.35 m/s`), stop `9036.5 m/s`, `12276.5 dB/m` | `bThErr=1.42e-13`, `woodErr=8.39e-09` | `< 1e-10` / `< 1e-5`, $\alpha_{\text{att}} \ge 0$ |
| **ACOUSTIC-1** | Live `AcousticProbe3D` + 3D DDA 0.2 m bubbly slab | `cleanSel=0.0`, `tauErr=3.42e-16`, `trErr=1.70e-15`, `SEL=-41.7539 dB` | `cleanSel=0.0`, `tauErr=3.42e-16`, `trErr=8.49e-16`, `SEL=-41.7539 dB` | `< 1e-12` / `< 1e-4 dB` |
| **BJERK-1** | Mettin sign flip, 64-bubble parallel momentum, live RK4 focus | `flip=true`, `lin/ang=1.55e-15/2.60e-15`, `dp=42708.5 Pa`, `R_foc<R_free` | `lin/ang=1.86e-07/9.39e-08`, `S==T1==T4==T8` | `< 1e-14` / `< 1e-5`, bounded $\Delta P_{\text{rad}}$ |
| **ALLOC-1** | 500 steady-state combined Part A + Part B iters (ARC & ORC) | `0 B` (`92928->92928` ARC / `92944->92944` ORC) | `0 B` (`86576->86576` ARC & ORC) | Strictly `0 B` delta |
| **DET-1** | Bitwise hash `ARC SSE2 == ARC AVX2 == ORC SSE2` | `0xb37e8618616f7f46` | `0xa831cba644e0e4a9` | Bitwise identical across all 3 builds |

---

## 4. Cartograph Audit & Slice 35 Upgrade / Extraction Plan

- **Symlinks verified:** `.cartograph/departments` (contains only `woodworking`; no physics department playbook) and `.cartograph/library` (read-only audit; zero files edited in `.cartograph/library/`).
- **Widgets audited & frozen for Build Slice 35 (no production deployments, releases, or merges):**

| Widget ID | Current Version | Target Version | Action in Build Slice 35 (Cycle 139) |
| :--- | :---: | :---: | :--- |
| `universal-rheology3d-nim` | `v1.15.0` | **`v1.16.0`** | **Upgrade:** Add Part A porous soot conductivity, series fouling conductance/surface-temp, Arthur CO/CO₂ & NSC/Arrhenius burn-off + Part B Prosperetti $\Phi$, Commander–Prosperetti/Wood dispersion, transient & harmonic Secondary Bjerknes. |
| `universal-acoustic-probe3d-nim` | `v1.0.0` | **`v1.1.0`** | **Upgrade:** Add `depositAttenuatedMonopoleEvent` preserving 100% v1.0.0 struct/API compatibility. |
| `universal-pbf-fluid3d-nim` | `v1.16.0` | **`v1.17.0`** | **Upgrade:** Add default-disabled Slice 35 configs, fouled-wall Robin sites (3 sites), `combHeatJ` gate, 2-pass parallel `applyWallSootBurnOffSubstep`, Morton-permuted `cavVdotMean`/`cavSMeanPrev`, and parallel `applySecondaryBjerknesSubstep`. |
| `universal-fluid-coupling3d-nim` | `v1.17.0` | **`v1.18.0`** | **Upgrade:** Route 3 static-boundary Robin sites through `evalFouledRobinWallConductance`, extend `hasCombHeat` gate, add `AcousticVoxelGrid[T]` + `ddaAcousticPath` in `depositCavitationAcousticProbes`. |
| `universal-view-factor3d-nim` | `v1.5.0` | `v1.5.0` | **Reuse unchanged:** Live `OPT-REGEN-1` verified bit-exact clean-optics restoration on `sootFoulThickness -> 0`. |

---

## 5. Build Slice 35 (Cycle 139, Slot 3) Implementation Checklist

1. **`cg/universal_rheology3d_nim` & `src/nim_physics/fluid/rheology.nim`:** Implement Part A & Part B pure `func`s and types; run widget tests & upgrade to `v1.16.0`.
2. **`cg/universal_acoustic_probe3d_nim` & `src/nim_physics/fluid/acoustic_probes.nim`:** Add `depositAttenuatedMonopoleEvent` + `Vec3[T]` overload; run widget tests & upgrade to `v1.1.0`.
3. **`src/nim_physics/fluid/pbf_solver.nim` (`universal-pbf-fluid3d-nim` v1.17.0):**
   - Add `wallSootThermal`, `wallSootOxidation`, `bubbleCloudAcoustics`, `bjerknes` (all `enabled: false`) to `PbfConfig` & `FluidPhaseDef`.
   - Fix all 3 static-boundary Robin sites (`4803`, `4904`, `5060`) for Trap 1 (`aEff` when fouled) and `combHeatJ` gate (`5242`).
   - Wire `applyWallSootBurnOffSubstep` after `applySootThermophoresisSubstep` in all 3 `stepFluid` paths.
   - Wire Morton-permuted `cavVdotMean`/`cavSMeanPrev`, `applySecondaryBjerknesSubstep`, and `fluidStateHash`.
4. **`src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.18.0):**
   - Fix all 3 static-boundary Robin sites (`4994`, `5314`, `5635`) for Trap 1 and `hasCombHeat` gate (`4417`).
   - Add `AcousticVoxelGrid[T]`, `rasterizeBubbleCloudToAcousticGrid`, `ddaAcousticPath`, and route `depositCavitationAcousticProbes` through `depositAttenuatedMonopoleEvent` when `hasActiveBubbleCloudAcoustics()`.
5. **`tests/test_slice35_fouling_acoustics.nim`:** Implement all 10 gates (`FOUL-1..2`, `BURN-1..2`, `OPT-REGEN-1`, `DISP-1..2`, `ACOUSTIC-1`, `BJERK-1`, `ALLOC-1`, `DET-1`) in both `float64` and `float32`; verify `nimble test` 100% green across `ARC SSE2`, `ARC AVX2`, and `ORC SSE2`.
6. **Cartograph Check-In:** Run widget validation on all 4 upgraded `cg/` widgets and record results in `vault/140-slice35-build-results.md`.

---

## 6. References

1. **Lance, M. J., Sluder, C. S., Wang, H., & Storey, J. M. E. (2009).** *Direct Measurement of EGR Cooler Deposit Thermal Properties for Improved Understanding of Cooler Fouling.* SAE 2009-01-1461 (ORNL).
2. **Nagle, J., & Strickland-Constable, R. F. (1962).** *Oxidation of Carbon between 1000–2000°C.* Proc. Fifth Conf. on Carbon, Vol. 1, pp. 154–164.
3. **Stanmore, B. R., Brilhac, J. F., & Gilot, P. (2001).** *The oxidation of soot: a review of experiments, mechanisms and models.* Carbon, 39(15):2247–2268.
4. **Arthur, J. R. (1951).** *Reactions between carbon and oxygen.* Trans. Faraday Soc., 47:164–178.
5. **Commander, K. W., & Prosperetti, A. (1989).** *Linear pressure waves in bubbly liquids: Comparison between theory and experiments.* JASA, 85(2), 732–746.
6. **Prosperetti, A. (1977).** *Thermal effects and damping mechanisms in the forced radial oscillations of gas bubbles in liquids.* JASA, 61(1), 17–27.
7. **Wood, A. B. (1930 / 1941).** *A Textbook of Sound*, MacMillan; **Wilson, P. S. (2005).** ARLO, 6(3), 188–194.
8. **Mettin, R., Akhatov, I., Parlitz, U., Ohl, C. D., & Lauterborn, W. (1997).** *Bjerknes forces between small cavitation bubbles in a strong acoustic field.* Phys. Rev. E, 56(3), 2924–2931.
9. **Amanatides, J., & Woo, A. (1987).** *A Fast Voxel Traversal Algorithm for Ray Tracing.* Eurographics '87, 3–10.
