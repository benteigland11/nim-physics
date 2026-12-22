# Note 140 — Cycle 139 (Slot 3): Build Slice 35 Results (Coupled Soot-Fouling Thermal Resistance, Hot-Wall Burn-Off, Bubble-Cloud Acoustics & Secondary Bjerknes)

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 139 (Slot 3 — Build Slice 35 Implementation)  
**Spec Freeze:** `vault/139-slice35-preflight.md` (Note 139)  
**Test Suite:** `tests/test_slice35_fouling_acoustics.nim` + full `nimble test` (**36/36 suites, 590 `[OK]`, 0 `[FAILED]`**)

---

## 1. Summary of Changes

Implemented **Build Slice 35** cleanly across `src/nim_physics/fluid/` and all 4 upgraded Cartograph widgets in `cg/`, honoring all 8 live-code integration traps frozen in Note 139:

- **`src/nim_physics/fluid/rheology.nim` & `cg/universal_rheology3d_nim` (`v1.15.0 -> v1.16.0`):**
  - Part A: `SootConductivityKind` (`sfkConstant` ORNL Lance 2009 `0.041 W/(m·K)`, `sfkPorousEffective` Maxwell–Eucken + solid-bridge + Rosseland pore radiation), `SootFoulingThermalDef[T]`, `WallSootOxidationMode` (`wsoNagleStricklandConstable`, `wsoArrhenius`), `WallSootOxidationDef[T]`, `SootOxBranching`, `evalOneMinusExpNegOverX`, `evalSootDepositConductivity`, `evalCakeThicknessFromSolidVol`, `evalFouledRobinWallConductance`, `evalFouledWallSurfaceTemp`, `evalArthurCoCo2Branching`, and `evalWallSootOxidationRate`.
  - Part B: `BubbleCloudAcousticsDef[T]`, `BubbleDispersionResult[T]`, `BjerknesDef[T]`, `defaultBubbleCloudWater`, `defaultBjerknesWater`, 3-regime overflow-/cancellation-free `evalProsperettiPhi`, Kahan passivity-preserving `evalBubbleCloudDispersion`, `evalSecondaryBjerknesTransientPair`, and `evalSecondaryBjerknesHarmonicPair`.
- **`src/nim_physics/fluid/acoustic_probes.nim` & `cg/universal_acoustic_probe3d_nim` (`v1.0.0 -> v1.1.0`):**
  - Added `depositAttenuatedMonopoleEvent` (+ `Vec3[T]` overload) preserving 100% v1.0.0 `AcousticProbe3D[T]` struct layout and API compatibility.
- **`src/nim_physics/fluid/pbf_solver.nim` & `cg/universal_pbf_fluid3d_nim` (`v1.16.0 -> v1.17.0`):**
  - Added default-disabled `wallSootThermal`, `wallSootOxidation`, `bubbleCloudAcoustics`, and `bjerknes` configs to `PbfConfig[T]` and `FluidPhaseDef[T]` plus active predicates.
  - Fixed all 3 static-boundary thermal sites (`diag/RHS`, `matvec`, `post-Picard`) for Trap 1 (`aEff` computed on fouled pure Cleary Dirichlet walls) and `evalFouledRobinWallConductance`, and extended the `combHeatJ` gate (Trap 3).
  - Added zero-alloc deterministic 2-pass parallel `applyWallSootBurnOffSubstep` over existing `i -> b` neighbors (wired after `applySootThermophoresisSubstep` in all 3 `stepFluid` paths).
  - Added lazy Morton-permuted & state-hashed `cavVdotMean` / `cavSMeanPrev` (Trap 6 & Trap 8), parallel read-only gather `applySecondaryBjerknesSubstep`, and clamped `bjDpRadBuf` radial acoustic pressure focusing inside `applyCavitationSubstep`.
- **`src/nim_physics/fluid/multiphysics_world.nim` & `cg/universal_fluid_coupling3d_nim` (`v1.17.0 -> v1.18.0`):**
  - Fixed all 3 static-boundary Robin sites for Trap 1 & `evalFouledRobinWallConductance` and extended `hasCombHeat` for `hasActiveWallSootOxidation()`.
  - Added zero-alloc `AcousticVoxelGrid[T]`, `initAcousticVoxelGrid`, `rasterizeBubbleCloudToAcousticGrid`, and 3D Amanatides–Woo `ddaAcousticPath`, routing `depositCavitationAcousticProbes` through `depositAttenuatedMonopoleEvent` when `bubbleCloudAcoustics` is active.
  - Wired `applySecondaryBjerknesSubstep` before `applyCavitationSubstep` in `stepCoupled`.

---

## 2. Measured Verification & Invariant Gate Results

### Full Repository Test Suite
- **`nimble test`:** **36/36 test suites passed, 590 `[OK]`, 0 `[FAILED]`** (zero regressions across all Slices 1–35).

### Slice 35 10-Gate Suite (`tests/test_slice35_fouling_acoustics.nim`, Nim 2.4.4, `-d:release -d:nimAllocStats --threads:on --passC:"-ffp-contract=off"`)

| Gate | `float64` Measured | `float32` Measured | Status |
| :--- | :--- | :--- | :---: |
| **FOUL-1** | `kConst=0.04100`, `kPor(300/900/1200)=0.04071 / 0.08452 / 0.10593` | `kConst=0.04100`, `kPor=0.04071 / 0.08452 / 0.10593` | PASS |
| **FOUL-2** | `relErrG=1.930e-16`, `relFlux=3.294e-16`, live Cleary wall drop `34.90%` | `relErrG=1.526e-08`, `relFlux=3.658e-08`, live Cleary wall drop `34.88%` | PASS |
| **BURN-1** | `massBal=4.441e-16`, `fCO=0.0710/0.9327`, `NSC(1200)=6.508e-05` | identical | PASS |
| **BURN-2** | `relC/O/E=3.76e-16 / 0.00e+00 / 5.06e-15`, `S==T1==T4==T8=true` | `5.37e-08 / 3.69e-09 / 1.93e-06`, `S==T1==T4==T8=true` | PASS |
| **OPT-REGEN-1** | `W01: 0.03149 -> 0.09466 -> 0.03149` (`err=0.00e+00`, rebuilds `1->2->3`) | `err=0.00e+00`, rebuilds `1->2->3` | PASS |
| **DISP-1/2** | `woodErr=0.00e+00` (`100.35 m/s`), stop `1527.4 m/s`, `22811.3 dB/m` | `woodErr=2.50e-09` (`100.35 m/s`), stop `1527.4 m/s` | PASS |
| **ACOUSTIC-1** | `cleanSel=0.00e+00`, `tauErr=3.42e-16`, `trErr=1.70e-15`, `dSEL=-41.0285 dB` | `cleanSel=0.00e+00`, `tauErr=3.42e-16`, `trErr=8.49e-16`, `dSEL=-41.0285 dB` | PASS |
| **BJERK-1** | `flip=true`, `lin/ang=3.60e-17 / 4.27e-17`, `R_foc=6.812e-05 < R_free=1.294e-04` | `lin/ang=2.34e-09 / 2.26e-09`, `R_foc < R_free`, `S==T1==T4==T8=true` | PASS |
| **ALLOC-1** | 500 combined Part A + Part B iters: `0 B` delta, `(allocCount: 0, deallocCount: 0)` | `0 B` delta, `(allocCount: 0, deallocCount: 0)` | PASS |
| **DET-1** | `0xfb38a29effffb2a5` (ARC SSE2 == ARC AVX2 == ORC SSE2) | `0x4d9c3a115323df51` (ARC SSE2 == ARC AVX2 == ORC SSE2) | PASS |

### Cross-Configuration Bitwise Determinism (`DET-1`)
- **`ARC SSE2`:** `f64 = 0xfb38a29effffb2a5`, `f32 = 0x4d9c3a115323df51`
- **`ARC AVX2 (-march=native)`:** `f64 = 0xfb38a29effffb2a5`, `f32 = 0x4d9c3a115323df51`
- **`ORC SSE2`:** `f64 = 0xfb38a29effffb2a5`, `f32 = 0x4d9c3a115323df51`

---

## 3. Cartograph Registry Summary

- **Searched:** `.cartograph/library/` (38 widgets audited; confirmed zero standalone soot-fouling thermal/burn-off, bubble-cloud dispersion, or Secondary Bjerknes widgets exist outside the 4 planned upgrade targets).
- **Reused unchanged:** `universal-view-factor3d-nim` **v1.5.0** (live `OPT-REGEN-1` verified bit-exact clean-optics restoration), `universal-onb3d-nim`, `universal-morton3d-nim`, `universal-fork-join-pool-nim`.
- **Upgraded, Validated & Checked In (`--no-publish`):**
  - `universal-rheology3d-nim` **v1.15.0 -> v1.16.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated (overrode pre-existing SI constant warnings `StefanBoltzmannSigma`, `MinActiveRadiativePatchArea`).
  - `universal-acoustic-probe3d-nim` **v1.0.0 -> v1.1.0** — `cartograph validate` PASS (0 warnings), `cartograph checkin --no-publish` updated.
  - `universal-pbf-fluid3d-nim` **v1.16.0 -> v1.17.0** — `cartograph validate` PASS (0 warnings), `cartograph checkin --no-publish` updated.
  - `universal-fluid-coupling3d-nim` **v1.17.0 -> v1.18.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated (overrode pre-existing SI constant warnings `FcStefanBoltzmannSigma`, `FcMaxWsggBands`).

---

## 4. Newly Discovered Open Questions

- **Multi-frequency broadband acoustic attenuation & spectral hydrophone PSD:** `AcousticVoxelGrid[T]` currently ray-marches at a single carrier frequency `fCenterHz`. Extending `depositAttenuatedMonopoleEvent` to a multi-band octave/third-octave filter bank (reusing the same DDA voxel traversal) would capture broadband cavitation shock-wave dispersion across both sub-resonant Wood's-law and stop-band frequencies simultaneously.
- **Dynamic wall-cake spallation / mechanical shear erosion of soot deposits:** Currently fouled soot deposits thin only via thermal oxidative burn-off (`applyWallSootBurnOffSubstep`). Coupling high-wall-shear hydrodynamic spallation (re-entraining cake chunks back into `sootFv` or `partFv` above a critical shear stress $\tau_{\text{crit}}$) would model soot blow-off in high-velocity exhaust ducts and heat exchangers.
