# Note 152 — Cycle 151 (Slot 3): Build Slice 38 Results (Acoustic-Structural Vibro-Acoustics & Fluid-Loaded Wall Radiation, Flake Population Balance MPRK22 & Shields Bed-Load Resuspension)

**Date:** 2026-12-23  
**Cycle / Slot:** Cycle 151 (Slot 3 — Build Slice 38 Implementation)  
**Spec Freeze:** `vault/151-slice38-preflight.md` (Note 151)  
**Test Suite:** `tests/test_slice38_vibro_pbe_shields.nim` + full `nimble test` (**39/39 suites, 594 `[OK]` + Slice 38 f64/f32 PASS gates, 0 `[FAILED]`, exit code 0**)

---

## 1. Summary of Changes

Implemented **Build Slice 38** across `src/nim_physics/fluid/`, `src/nim_physics.nim`, and all 6 Cartograph widgets in `cg/`:

- **`src/nim_physics/fluid/vibro_panel.nim` & NEW `cg/universal_vibro_panel3d_nim` (`v1.0.0`):**
  - Pure-Nim zero-alloc Kirchhoff–Love / Warburton fluid-loaded elastic wall panel (`ElasticWallSpec[T]`, `ElasticWallPanel[T]`, `initElasticWallPanel`), heavy fluid-loading added-mass wet-frequency shift (`f0 = 28.79 Hz -> fw = 11.97 Hz`, ratio `0.4158`), Wallace (1972) exact 2D Rayleigh-integral radiation efficiency (`evalWallaceRadiationEfficiency`, `evalWallaceLowFreqAsymptote`), coincidence-split Cremer/Fahy transmission loss (`evalCremerTransmissionLossDb`), SEA reciprocity & effective vibro-acoustic wall absorption (`evalEffectiveVibroWallAlpha`), energy-conserving Newmark-$\beta$ trapezoidal modal stepper (`stepPanelNewmarkTrapezoidal`), exact ZOH exponential modal stepper (`precomputeExactExpCoeffs`, `stepPanelExactExp`), baffled far-field volume acceleration (`evalPanelFarFieldAccel`), and deterministic state hashing (`vibroPanelStateHash`).
  - `src/nim_physics/fluid/vibro_panel.nim` directly re-exports `cg/universal_vibro_panel3d_nim/src/vibro_panel3d_lib` with zero shadow duplication.
- **`src/nim_physics/fluid/acoustic_probes.nim` & `cg/universal_acoustic_probe3d_nim` (`v1.3.0 -> v1.4.0`):**
  - Added baffled half-space far-field panel radiation deposition (`depositPanelRadiationEvent`).
- **`src/nim_physics/fluid/reverb_enclosure.nim` & `cg/universal_reverb_enclosure3d_nim` (`v1.0.0 -> v1.1.0`):**
  - Added effective vibro-acoustic wall absorption helper (`evalEffectiveVibroWallAlpha`).
- **`src/nim_physics/fluid/rheology.nim` & `cg/universal_rheology3d_nim` (`v1.18.0 -> v1.19.0`):**
  - Added 4-bin fractal-diameter Smoluchowski coagulation (`evalCoagKernel`: Brownian, shear, differential settling) + turbulent shear breakup (`evalBreakupRate`) integrated via zero-$0/0$ Kumar–Ramkrishna fixed-pivot M-matrix MPRK22 (`FlakePbeDef[T]`, `defaultFlakePbe`, `buildPbeRateMatrix`, `stepFlakePbe`).
  - Added Soulsby–Whitehouse (1997) critical Shields shear (`evalCriticalShieldsSoulsby`, `evalCriticalBedShear`) with cohesive and bed-slope corrections, plus Partheniades & van Rijn volumetric pickup (`BedResuspensionDef[T]`, `defaultBedResuspension`, `evalBedResuspensionFlux`) and Meyer-Peter–Müller bed-load transport (`evalMeyerPeterMullerPhi`).
- **`src/nim_physics/fluid/pbf_solver.nim` & `cg/universal_pbf_fluid3d_nim` (`v1.19.0 -> v1.20.0`):**
  - Wired default-disabled `flakePbe` and `bedResuspension` on `PbfConfig[T]`, inline SPH strain-rate fallback when `cfg.rheology.kind == rkNone`, lazy per-bin bed storage `sbBedVolBins` synchronized with `sbFoulVol` (Morton-sorted and hashed deterministically), and parallel-deterministic `applyFlakePbeSubstep` + `applyShieldsBedResuspensionSubstep` into all 3 substep paths (`stepSubstepSlab` and `stepSubstepCsr`).
- **`src/nim_physics/fluid/multiphysics_world.nim` & `cg/universal_fluid_coupling3d_nim` (`v1.20.0 -> v1.21.0`):**
  - Added `elasticWalls`, `elasticWallCenters`, `addElasticWallPanel`, unconditional per-substep `stepCouplerElasticWalls`, and `couplerVibroAcousticHash`.
  - **End-to-End Bug Caught & Fixed (`E2E-1`):** Running the full `stepMultiPhysics()` loop with active diffuse reverb tank feedback exposed a dimensional unit mismatch in `stepCouplerElasticWalls`: `tank.energy[0]` is remaining SEL [$\text{Pa}^2\cdot\text{s}$], not mechanical energy density, so `sqrt(eDiff * rho * c^2)` and `(rho * c^2) * sRadI / vCav` created a positive-feedback blowup (`pExt = 7.315e+48`). Fixed to `p2Diff = eSel * (1 - decayFactor) / dtBin` [$\text{Pa}^2$] and `dSelInt = (rhoInt * cInt^2) * (sRadI / vCav) * dt` [$\text{Pa}^2\cdot\text{s}$], restoring passive, dimensionally exact coupling (`pExt = 1.492e-02 Pa^2*s`).

---

## 2. Verified Numerical Invariants

### Full Regression Suite
- **`nimble test`:** **39/39 suites passed**, **594 `[OK]`** + Slice 38 `f64`/`f32` PASS gates, **0 `[FAILED]`**, **0 errors** (exit code `0`).

### Build Slice 38 Gates (`tests/test_slice38_vibro_pbe_shields.nim`; identical output in debug default, `-d:release --mm:arc` SSE2, `-d:release --mm:arc --passC:-mavx2` AVX2, and `-d:release --mm:orc`)

| Gate | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|
| **VIBRO-1 (Wet Added Mass)** | `f0=28.79 Hz -> fw=11.97 Hz` (`ratio=0.4158`, `relDiff=2.76e-05`) | `f0=28.79 Hz -> fw=11.97 Hz` (`ratio=0.4158`, `relDiff=2.77e-05`) | PASS |
| **VIBRO-2 (Wallace / Cremer TL / SEA)** | `WallaceErr=3.16e-04`, `peak=1.129`, `TL slope=6.020 dB/oct`, `dipRecov=+11.03 dB`, `stiff=9.64 dB/oct`, `SEA=0.0e+00` | `WallaceErr=3.16e-04`, `peak=1.129`, `TL slope=6.020 dB/oct`, `dipRecov=+11.03 dB`, `stiff=9.64 dB/oct`, `SEA=0.0e+00` | PASS |
| **VIBRO-3 (Newmark Energy / ZOH Exp / Probes)** | `vibCons=1.73e-13`, `expErr=9.10e-11`, `probeInt=1.017e+09`, `probeExt=3.638e-01` | `vibCons=1.12e-06`, `expErr=3.38e-10`, `probeInt=1.017e+09`, `probeExt=3.638e-01` | PASS |
| **PBE-1 (MPE/MPRK22 Order & Stiff Positivity)** | `ordMPE=0.99`, `ordMPRK22=2.06`, `stiffMin=1.63e-05`, `stiffVolErr=2.57e-14` | `ordMPE=0.99`, `ordMPRK22=2.06`, `stiffMin=1.63e-05`, `stiffVolErr=3.00e-14` | PASS |
| **SHIELDS-1/2 (Soulsby / Winnowing / Cons)** | `tauC=[0.0694, 0.1163, 0.1680] Pa`, `bedFine=0.8998 cm3`, `bedCoarse=0.9000 cm3`, `consErr=2.12e-16` | `tauC=[0.0694, 0.1163, 0.1680] Pa`, `bedFine=0.8998 cm3`, `bedCoarse=0.9000 cm3`, `consErr=6.82e-07` | PASS |
| **E2E-1 (End-to-End `step()` & `stepMultiPhysics()`)** | `fluidStep(S==T4)=0x20b3fc1c35f9af7f` (`cons=4.24e-16`), `mpStep(S==T4)=0x3ac111f716b2164d` (`pExt=1.492e-02`) | `fluidStep(S==T4)=0xbbac470c5bfccdbb` (`cons=1.82e-07`), `mpStep(S==T4)=0x732a95f011631167` (`pExt=1.492e-02`) | PASS |
| **ADV-1 (Adversarial Parameter Sweeps)** | `vib=27` (air/water/Hg × 3 aspects × 3 thicknesses), `pbe=16` (`maxErr=2.88e-13`), `shields=40` (4 $d_p$ × 5 $\tau/\tau_c$ × 2 models) | `vib=27`, `pbe=16` (`maxErr=2.70e-13`), `shields=40` | PASS |
| **ALLOC-1 (Steady-State Allocations)** | `vib: 0 B`, `pbeS: 0 B`, `pbeT4: 0 B` (ARC & ORC) | `vib: 0 B`, `pbeS: 0 B`, `pbeT4: 0 B` (ARC & ORC) | PASS |
| **DET-1 & REG-1 (Determinism & Disabled Parity)** | `S==T1==T4==T8=0x4393f9b96d576dbb`, `REG-1=0x32f75f6246b7ba87`, `suiteHash=0x91004a3081493497` | `S==T1==T4==T8=0xa33ac9757de88793`, `REG-1=0x000fd60d03cc5c4f`, `suiteHash=0xa39941b40da629c2` | PASS |

### Cross-Configuration Bitwise Determinism Matrix
- **Debug default / `-d:release --mm:arc` (SSE2) / `-d:release --mm:arc --passC:-mavx2` (AVX2) / `-d:release --mm:orc` (SSE2):**
  - `f64 suiteHash = 0x91004a3081493497` (bitwise identical across all 4 builds)
  - `f32 suiteHash = 0xa39941b40da629c2` (bitwise identical across all 4 builds)

---

## 3. Cartograph Registry Summary

- **Searched:** `.cartograph/library/universal/` (confirmed zero pre-existing fluid-loaded Kirchhoff–Love vibro-acoustic wall panel widgets).
- **Extracted NEW (validated & checked in):**
  - `universal-vibro-panel3d-nim` `v1.0.0` (imported directly by `src/nim_physics/fluid/vibro_panel.nim`)
- **Upgraded (validated & checked in):**
  - `universal-acoustic-probe3d-nim` `v1.3.0 -> v1.4.0`
  - `universal-reverb-enclosure3d-nim` `v1.0.0 -> v1.1.0`
  - `universal-rheology3d-nim` `v1.18.0 -> v1.19.0`
  - `universal-pbf-fluid3d-nim` `v1.19.0 -> v1.20.0`
  - `universal-fluid-coupling3d-nim` `v1.20.0 -> v1.21.0`

---

## 4. Next Focus (Cycles 152–154 -> Build Slice 39, Odd = Hardening Track)

Starting with Build Slice 39, odd build slices target the **Hardening & Usability Backlog** in `vault/OPEN_QUESTIONS.md`:
1. **Fix `nimble install` packaging & Cartograph shadow copies** (top priority for Slice 39).
2. **Public API ergonomics, runnable `examples/`, and README quickstart.**
3. **Fix small-body CCD tunneling & 8-thread scaling regression.**
4. **External validation (published datasets / Jolt / Rapier / MuJoCo) & up-to-date `benchmarks/`.**
