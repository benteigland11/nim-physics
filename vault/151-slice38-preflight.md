# Note 151 — Cycle 150 (Slot 2): Build Slice 38 Pre-Flight Spec Freeze & Live Combined Prototype

**Date:** 2026-12-23  
**Cycle / Slot:** Cycle 150 (Slot 2 — Build Slice 38 Pre-Flight Spec Freeze)  
**Target Build Slice:** Build Slice 38 (Cycle 151, Slot 3)  
**Combined Live Prototype:** `vault/prototypes/cycle150_slice38_preflight.nim`  
**Inputs:** `149-vibro-acoustics-and-fluid-loaded-wall-radiation.md` (Slot 0), `150-flake-population-balance-and-shields-resuspension.md` (Slot 1), and live `src/nim_physics/fluid/{kernels,rheology,acoustic_probes,reverb_enclosure,pbf_solver,multiphysics_world}.nim`.

---

## 1. Live Codebase Audit & 7 Integration Traps Caught / Resolved

Auditing the live `src/nim_physics/fluid/` modules and `cg/universal_*` Cartograph widgets revealed **7 concrete live-code integration traps** that must be respected in Cycle 151 so all 38 existing test suites stay 100% green and Slice 38 hits `(0, 0)` steady-state allocations and bitwise determinism:

1. **Trap 1 (`rheoGdot` Naming & Unpopulated Under `rkNone`):** Note 150 referred to `rheoGammaDot`, but `PbfScratch[T]` in `pbf_solver.nim` actually stores `rheoGdot*: seq[T]` (line 156). Crucially, when `cfg.rheology.kind == rkNone` (standard Newtonian water/air — the default in `test_slice37`), `f.scratch.rheoGdot` is never allocated or populated (`len == 0`).  
   **Fix:** In `applyFlakePbeSubstep`, reuse `f.scratch.rheoGdot[i]` only when `f.cfg.rheology.kind != rkNone and f.scratch.rheoGdot.len >= nf`; otherwise compute local SPH velocity-gradient strain rate $G_i = \sqrt{2\,\mathbf{D}_i:\mathbf{D}_i}$ inline from `FluidKernel[T]` (`evalGradW`) inside the parallel worker (combined in quadrature with optional sub-grid turbulence floor $G_{\text{turb}}$).
2. **Trap 2 (Pre-Existing `sbFoulVol` vs. Lazy `sbBedVolBins` Initialization):** If a bed was seeded in `sbFoulVol[b]` before `bedResuspension` enabled (or deposited by thermophoresis/soot), an all-zero lazy `sbBedVolBins` would silently prevent Shields pickup despite non-zero `sbFoulVol`.  
   **Fix:** Mirror `partFvBins`'s lazy seeding pattern: when `sbBedVolBins.len != ns`, allocate `ns` entries and distribute each existing `sbFoulVol[b]` across `0 ..< nBins` via normalized `flCfg.bins[k].spallFrac`. Also update both `sbFoulVol[b]` and `sbBedVolBins[b][k]` during flake re-deposition.
3. **Trap 3 (`sbBedVolBins` Static-Boundary Morton Permutation & `fluidStateHash` Coverage):** `pbf_solver.nim` Morton-sorts static boundaries (`sbMortonTmpFoulVol`, lines 1967–1993) and hashes `sbFoulVol` in `fluidStateHash`.  
   **Fix:** Add lazy `sbMortonTmpBedVolBins: seq[array[MaxFlakeSizeBins, T]]` on `PbfScratch[T]`, permute `sbBedVolBins` alongside `sbFoulVol`, and hash `sbBedVolBins` in `fluidStateHash` whenever `hasActiveBedResuspension()` is true.
4. **Trap 4 (`elasticWalls` Stepping Decoupled from `hasActiveCavitation()` & Ordering Before Zeroing):** In `multiphysics_world.nim` (`stepMultiPhysicsImpl`, Step 8b), `depositCavitationAcousticProbes` only executes inside `if nf > 0 and f.hasActiveCavitation():`, and `cavAcImpulseSigned` / `cavSPeak` are zeroed immediately afterward (lines 8493–8506).  
   **Fix:** Project cavitation monopole pressures/impulses onto `c.elasticWalls` **before** zeroing `cavAcImpulseSigned`, and step `c.elasticWalls` unconditionally on every substep whenever `c.elasticWalls.len > 0` (so free ring-down, diffuse tank feedback, and external radiation continue even without active cavitation).
5. **Trap 5 (Single-Bin `useBins = nBins > 1` Guard):** `applyFlakeTransportSubstep` sets `useBins = nBins > 1` (`pbf_solver.nim` line 7521) and skips `partFvBins` when `nBins == 1`.  
   **Fix:** `applyFlakePbeSubstep` early-returns when `nBins < 2` (single-bin total volume is invariant under coagulation/breakup). `applyShieldsBedResuspensionSubstep` supports both `nBins == 1` (injecting directly into `partFv[i]` from `sbBedVolBins[b][0]` / `sbFoulVol[b]`) and `nBins >= 2` (updating `partFvBins[i][k]` and `partFv[i]`).
6. **Trap 6 (`multiPhysicsStateHash` Signature Preservation):** `multiPhysicsStateHash(f, w, softs, arts)` does not take `c: MultiPhysicsCoupler[T]`.  
   **Fix:** Keep `multiPhysicsStateHash` backward-compatible; expose `vibroPanelStateHash(panel)` in `universal-vibro-panel3d-nim` and `couplerVibroAcousticHash(c)` in `multiphysics_world.nim` to hash `elasticWalls`, `acousticProbes`, and `probeReverbTanks`.
7. **Trap 7 (`AcousticProbe3D` Ring-Buffer Fields & `float64` Internal Accumulation):** Live `AcousticProbe3D[T]` uses ring-buffered `pWave`, `eSel`, `pPeak` with `cap = pr.mask + 1` and `overflowCount`, plus `computeProbeMetrics(pr, nBins)`. Furthermore, `float32` Patankar $4\times 4$ Gaussian elimination and Newmark energy ledgers lose precision unless accumulated in `float64`.  
   **Fix:** `depositPanelRadiationEvent` writes directly into `pr.pWave[slot]`, `pr.eSel[slot]`, `pr.pPeak[slot]` with exact horizon-overflow protection; all modal energy ledgers and Patankar $4\times 4$ solves accumulate in `float64` and cast to `T` at state storage (`0 B` steady-state allocations via fixed-cap `MaxWallModes = 36`, `MaxFlakeSizeBins = 4`, and pre-allocated `PbfScratch[T]` buffers).

---

## 2. Frozen Cartograph Plan & Module APIs (Build Slice 38)

Re-verified `.cartograph/` symlinks (`departments -> Departments`, `library -> Widget_Library`; 40 library widgets, 10 woodworking department widgets). Confirmed **zero** existing vibro-acoustic plate, Smoluchowski PBE, or Shields bed-load widgets.

**Standalone Widget Decision (resolving Note 150 §5):** Keep `FlakePbeDef[T]` and `BedResuspensionDef[T]` inside `universal-rheology3d-nim` (`v1.18.0 -> v1.19.0`) alongside `MaxFlakeSizeBins`, `FlakeTransportDef[T]`, and `WallSootSpallationDef[T]` to avoid circular widget dependencies. Extract the entirely new elastic-plate vibro-acoustics domain into **NEW widget `universal-vibro-panel3d-nim` (v1.0.0)**.

### 2.1 NEW Widget: `universal-vibro-panel3d-nim` (v1.0.0) + `src/nim_physics/fluid/vibro_panel.nim`
- **Constants & Types:** `MaxWallModes* = 36`, `WallBcKind*` (`wbcSimplySupported`, `wbcClamped`), `ElasticWallSpec*[T]`, `WallMode*[T]`, `ElasticWallPanel*[T]`.
- **Core Procs:** `initElasticWallPanel[T]`, `evalWallaceRadiationEfficiency`, `evalWallaceLowFreqAsymptote`, `evalModalFluidAddedMassPerArea`, `solveWetEigenfreq`, `projectUniformPressure[T]`, `precomputeExactExpCoeffs[T]`, `stepPanelNewmarkTrapezoidal[T]`, `stepPanelExactExp[T]`, `panelMechanicalEnergy[T]`, `evalPanelFarFieldAccel[T]`, `evalCremerTransmissionLossDb`, `vibroPanelStateHash[T]`.
- Zero dependencies, generic `T: SomeFloat`, fixed-cap stack arrays, `0 B` steady-state allocations.

### 2.2 `universal-reverb-enclosure3d-nim` (v1.0.0 -> v1.1.0) + `src/nim_physics/fluid/reverb_enclosure.nim`
- Add optional effective vibro-acoustic wall absorption helper `evalEffectiveVibroWallAlpha(alphaBase, tauField)` so elastic wall transmission loss augments enclosure Eyring–Norris $RT_{60}$ without changing existing `computeShoeboxReverbMetrics` defaults.

### 2.3 `universal-acoustic-probe3d-nim` (v1.3.0 -> v1.4.0) + `src/nim_physics/fluid/acoustic_probes.nim`
- Add `depositPanelRadiationEvent[T](pr, panelCenter, tEmit, dtStep, cSound, rhoExt, qDdotVol, stepRadExt)` (with `Vec3[T]` wrapper in `acoustic_probes.nim`) for baffled half-space ($1/(2\pi r)$) far-field panel radiation pressure & SEL deposition with exact horizon-overflow tracking.

### 2.4 `universal-rheology3d-nim` (v1.18.0 -> v1.19.0) + `src/nim_physics/fluid/rheology.nim`
- Add `CoagShearModel`, `BreakupModel`, `DaughterMode`, `ResuspensionModel`, `FlakePbeDef[T]` (`defaultFlakePbe[T](enabled = false)`), `BedResuspensionDef[T]` (`defaultBedResuspension[T](enabled = false)`).
- Add `evalEffectiveDiameter`, `evalCoagKernel`, `evalBreakupRate`, `buildPbeRateMatrix`, `solvePatankar4x4`, `stepFlakePbe`, `evalDimensionlessGrainDia`, `evalCriticalShieldsSoulsby`, `evalCriticalBedShear`, `evalBedResuspensionFlux`, `evalMeyerPeterMullerPhi`.

### 2.5 `universal-pbf-fluid3d-nim` (v1.19.0 -> v1.20.0) + `src/nim_physics/fluid/pbf_solver.nim`
- Add default-disabled `flakePbe*: FlakePbeDef[T]` and `bedResuspension*: BedResuspensionDef[T]` on `PbfConfig[T]` & `FluidPhaseDef[T]` (with `hasActiveFlakePbe` / `hasActiveBedResuspension`).
- Add lazy `sbBedVolBins*: seq[array[MaxFlakeSizeBins, T]]` on `PbfFluidSystem[T]` + pre-allocated scratch buffers (`pbeNewBins`, `bedReqBins`, `bedFluidWsum`, `bedFluidReqSum`, `bedFluidScale`, `sbMortonTmpBedVolBins`) on `PbfScratch[T]`.
- Wire `applyFlakePbeSubstep` (parallel `ForkJoinPool`, Trap 1 inline SPH strain rate fallback) and `applyShieldsBedResuspensionSubstep` (2-pass packing-headroom-limited, canonical order for `S == T1 == T4 == T8`) immediately after `applyFlakeTransportSubstep` across all 3 substep paths (SIMD slab, scalar slab, CSR).

### 2.6 `universal-fluid-coupling3d-nim` (v1.20.0 -> v1.21.0) + `src/nim_physics/fluid/multiphysics_world.nim`
- Add `elasticWalls*: seq[ElasticWallPanel[T]]` and `elasticWallCenters*: seq[Vec3[T]]` (default empty) on `MultiPhysicsCoupler[T]`, plus `addElasticWallPanel`, `stepCouplerElasticWalls`, and `couplerVibroAcousticHash`.
- Wire cavitation impulse projection before zeroing in Step 8b, unconditional per-substep panel stepping, internal `stepRadInt` injection into `probeReverbTanks`, and external far-field `depositPanelRadiationEvent` to external `acousticProbes`.

---

## 3. Calibrated Numerical Invariant Test Matrix (Live Prototype Verified)

Verified in `vault/prototypes/cycle150_slice38_preflight.nim` importing live `src/nim_physics/fluid/{kernels,rheology,acoustic_probes,reverb_enclosure,pbf_solver,multiphysics_world}` across **6 configurations** (`float64` & `float32` $\times$ `--mm:arc` SSE2, `--mm:arc` AVX2 `-mavx2 -mfma`, `--mm:orc` SSE2, all `-d:release --passC:"-ffp-contract=off"`):

| Gate | Invariant | Measured `f64` | Measured `f32` | Pass Threshold (Cycle 151) |
| :--- | :--- | :---: | :---: | :--- |
| **VIBRO-1** | 6 mm steel $1\times 1\text{ m}$ water/air wet frequency shift | $28.79\to 11.97\text{ Hz}$ (`ratio=0.4158`, `relDiff=2.76e-05`) | $28.79\to 11.97\text{ Hz}$ (`ratio=0.4158`, `relDiff=2.77e-05`) | `ratio in [0.40, 0.43]`, `relDiff < 1e-4` |
| **VIBRO-2** | Wallace low-$k$ & peak + Cremer split-GL TL + SEA reciprocity | `WallaceErr=3.16e-04`, `peak=1.129`, `slope=6.020 dB/oct`, `dip=+11.03 dB`, `stiff=9.64 dB/oct`, `SEA=0.0e+00` | identical | `WallaceErr < 1e-3`, `peak > 1.05`, `|slope-6.021| < 0.05`, `dip in [9, 13]`, `stiff in [8.5, 11]`, `SEA < 1e-14` |
| **VIBRO-3** | Live coupled `ElasticWallPanel` + `MultiPhysicsCoupler` + `DiffuseReverbTank` + internal/external `AcousticProbe3D` + stiff ExactExp | `vibCons=1.73e-13`, `expErr=9.10e-11`, `probeInt=1.017e+09`, `probeExt=3.638e-01` | `vibCons=1.12e-06`, `expErr=3.38e-10`, `probeInt=1.017e+09`, `probeExt=3.638e-01` | `vibCons < 1e-11` (f64) / `< 1e-5` (f32), `expErr < 1e-9`, probes `> 0` |
| **PBE-1** | Constant-kernel Smoluchowski order (MPE vs MPRK22) & stiff $G=5000\,\text{s}^{-1}, \Delta t=1\,\text{s}$ positivity/conservation | `ordMPE=0.99`, `ordMPRK22=2.06`, `stiffMin=3.58e-26 > 0`, `stiffVolErr=3.07e-14` | `ordMPE=0.99`, `ordMPRK22=2.06`, `stiffMin=3.58e-26 > 0`, `stiffVolErr=3.09e-14` | `ordMPE in [0.90, 1.15]`, `ordMPRK22 in [1.90, 2.20]`, `min > 0`, `volErr < 1e-11` |
| **SHIELDS-1** | Soulsby–Whitehouse $\tau_c(25/80/250\,\mu\text{m})$ ordering & MPM $\Phi_b$ | `[0.0694, 0.1163, 0.1680] Pa`, MPM exact (`< 1e-14`) | identical | Strict $\tau_{c,0} < \tau_{c,1} < \tau_{c,2}$ & exact MPM |
| **PBE-2 / SHIELDS-2** | Live `PbfFluidSystem` 3-bin PBE + Shields winnowing, coarse armoring & solid-volume conservation | `bedFine=0.8998 cm^3 < 0.9000`, `bedCoarse=0.9000 cm^3`, `consErr=2.12e-16` | `bedFine=0.8998 cm^3 < 0.9000`, `bedCoarse=0.9000 cm^3`, `consErr=1.90e-07` | Fine erodes, coarse armors, `consErr < 1e-13` (f64) / `< 1e-5` (f32) |
| **REG-1** | Disabled Slice 38 == Baseline Slice 37 `fluidStateHash` | `0x32f75f6246b7ba87` (bit-exact) | `0x000fd60d03cc5c4f` (bit-exact) | Exact 64-bit FNV-1a match |
| **ALLOC-1** | Steady-state allocations (Vibro+Tank+Probes & PBE+Shields `S`/`T4`) | `(0 B, 0 B, 0 B)` in ARC & ORC | `(0 B, 0 B, 0 B)` in ARC & ORC | `0 B` across ARC & ORC |
| **DET-1** | Bit-exact `S == T1 == T4 == T8` & `ARC SSE2 == ARC AVX2 == ORC SSE2` | `par=0xa0c05d7bd9c5ffae`, `suite=0x7c8ff48a37582eb2` | `par=0xfdb83f1b5fc08208`, `suite=0xaed730c841662254` | Identical 64-bit FNV-1a across all 6 builds |

---

## 4. Build Slice 38 Execution Checklist (Cycle 151, Slot 3)

1. **Create & validate NEW widget** `universal-vibro-panel3d-nim` (v1.0.0) via `cartograph create` -> `cartograph validate` -> `cartograph checkin`; add `src/nim_physics/fluid/vibro_panel.nim`.
2. **Upgrade & validate** `universal-reverb-enclosure3d-nim` (v1.0.0 -> v1.1.0) & update `src/nim_physics/fluid/reverb_enclosure.nim`.
3. **Upgrade & validate** `universal-acoustic-probe3d-nim` (v1.3.0 -> v1.4.0) with `depositPanelRadiationEvent` & update `src/nim_physics/fluid/acoustic_probes.nim`.
4. **Upgrade & validate** `universal-rheology3d-nim` (v1.18.0 -> v1.19.0) with `FlakePbeDef`, `BedResuspensionDef`, Smoluchowski/MPRK22, and Soulsby–Whitehouse/van Rijn/Partheniades Shields resuspension; update `src/nim_physics/fluid/rheology.nim`.
5. **Upgrade & validate** `universal-pbf-fluid3d-nim` (v1.19.0 -> v1.20.0) & wire `applyFlakePbeSubstep` + `applyShieldsBedResuspensionSubstep` across all 3 substep paths, lazy `sbBedVolBins`, Morton permutation, and `fluidStateHash` in `src/nim_physics/fluid/pbf_solver.nim`.
6. **Upgrade & validate** `universal-fluid-coupling3d-nim` (v1.20.0 -> v1.21.0) & wire `elasticWalls` + `stepCouplerElasticWalls` + `couplerVibroAcousticHash` in `src/nim_physics/fluid/multiphysics_world.nim`.
7. **Add `tests/test_slice38_vibro_pbe_shields.nim`** covering all 9 gates (`VIBRO-1..3`, `PBE-1..2`, `SHIELDS-1..2`, `REG-1`, `ALLOC-1`, `DET-1`), run full `nimble test`, write `vault/152-slice38-build-results.md`, and bump `cycle -> 152`, `builds_completed -> 38`.
