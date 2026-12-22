# Note 144 — Cycle 143 (Slot 3): Build Slice 36 Results (Multi-Frequency Broadband Acoustics, ISO 18405 Welch PSD & Dynamic Wall-Cake Spallation)

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 143 (Slot 3 — Build Slice 36 Implementation)  
**Spec Freeze:** `vault/143-slice36-preflight.md` (Note 143)  
**Test Suite:** `tests/test_slice36_broadband_spallation.nim` + full `nimble test` (**37/37 suites, 592 `[OK]`, 0 `[FAILED]`**)

---

## 1. Summary of Changes

Implemented **Build Slice 36** across `src/nim_physics/fluid/` and all 5 Cartograph widgets in `cg/`, resolving all 11 live-code integration traps frozen in Note 143:

- **`src/nim_physics/fluid/spectral_psd.nim` & NEW `cg/universal_spectral_psd_nim` (`v1.0.0`):**
  - Pure-Nim zero-alloc radix-2 FFT, Welch Hann/Hamming/Blackman/Rectangular PSD estimator, exact Parseval & band-sum integration, and IEC 61260-1 / ISO 18405 decidecade/octave `AcousticBandBank[T]` + normalized Blake (1986) / Franc–Michel (2004) Minnaert-centered broadband cavitation spectral weights.
- **`src/nim_physics/fluid/acoustic_probes.nim` & `cg/universal_acoustic_probe3d_nim` (`v1.1.0 -> v1.2.0`):**
  - Extended `AcousticProbe3D[T]` with self-contained band accumulators (`nBands`, `eSelBand`, `pPeakBand`, `totalMultiBandDeposits`), `depositMultiBandMonopoleEvent`, `extractProbeWaveform`, `computeProbeBandSelDb`, and `resetProbeBandTotals` (zero widget-to-widget imports, 100% backward-compatible when `nBands == 0`).
- **`src/nim_physics/fluid/rheology.nim` & `cg/universal_rheology3d_nim` (`v1.16.0 -> v1.17.0`):**
  - Added `WallSootErosionMode` (Partheniades 1965, Kern–Seaton 1959, combined flake spallation), `WallSootSpallationDef[T]`, `WallSootSpallationStepResult`, `defaultWallSootSpallation`, Sluder/Lance mud-cracking effective critical shear `evalEffectiveCriticalShear`, Loo & Bridgwater (1985) thermal-shock ratio `evalThermalShockRatio`, and exact affine exponential-Euler `evalWallSootSpallationStep`.
- **`src/nim_physics/fluid/pbf_solver.nim` & `cg/universal_pbf_fluid3d_nim` (`v1.17.0 -> v1.18.0`):**
  - Added default-disabled `wallSootSpallation` on `PbfConfig[T]` and `FluidPhaseDef[T]`, lazy `PbfScratch` spallation buffers, `hasActiveWallSootSpallation`, and zero-alloc deterministic 2-pass parallel `applyWallSootSpallationSubstep` wired into all 3 substep execution paths (slab serial, slab parallel, non-slab CSR) immediately after `applyWallSootBurnOffSubstep` and before `applyThermalImplicitPcg`, with lazy clean-fluid `sootFv`/`partFv` initialization, live `aPatch`/`pMass`/`rheoMuEff` parity, and full pre-step inertial-mass entrainment drag.
- **`src/nim_physics/fluid/multiphysics_world.nim` & `cg/universal_fluid_coupling3d_nim` (`v1.18.0 -> v1.19.0`):**
  - Added flat-SoA causal `AcousticBandVoxelCache[T]` ($c_{\text{arr},b} = \min(c_{\text{ph},b}, c_L)$), `ensureAcousticBandVoxelCache`, `precomputeAcousticBandCache`, single-pass 3D Amanatides–Woo `ddaAcousticPathMultiBand`, and zero-alloc `MultiPhysicsCoupler[T]` broadband cavitation deposition wiring.
- **`tests/test_slice36_broadband_spallation.nim`:**
  - Verified all 11 numerical invariant gates (`G1..G11`) for both `float64` and `float32`.

---

## 2. Verified Numerical Invariants

### Full Regression Suite
- **`nimble test`:** **37/37 suites passed**, **592 `[OK]`**, **0 `[FAILED]`** (exit code `0`).

### Build Slice 36 Gates (`tests/test_slice36_broadband_spallation.nim`, `-d:release`)

| Gate | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|
| **G1 (Blake Weights)** | `sumErr = 1.110e-16` | `sumErr = 2.220e-16` | PASS |
| **G2/G3 (Multi-Band DDA)** | `pass(1kHz) = -8.31 dB`, `notch(15.85kHz) = -6155.06 dB`, `maxTransErr = 0.000e+00` | `pass(1kHz) = -8.31 dB`, `notch(15.85kHz) = -6155.05 dB`, `maxTransErr = 0.000e+00` | PASS |
| **G4 (FFT/Welch PSD)** | `Parseval = 4.034e-16`, `BandSum = 2.690e-16`, `band0SEL = 130.53 dB` | `Parseval = 4.034e-16`, `BandSum = 6.724e-16`, `band0SEL = 130.53 dB` | PASS |
| **G5/G6/G7 (Spallation Conservation & Drag)** | `vIso/v0 = 0.8334`, `vRheo/v0 = 0.7946`, `volErr = 1.471e-16`, `momErr = 0.000e+00` | `vIso/v0 = 0.8334`, `vRheo/v0 = 0.7946`, `volErr = 1.335e-09`, `momErr = 1.251e-08` | PASS |
| **G8 (Kern–Seaton & Thermal Shock)** | `KS odeErr = 0.000e+00`, `xiTh = 225.000`, `thShockDv = 1.500e-08` | `KS odeErr = 1.399e-08`, `xiTh = 225.000`, `thShockDv = 1.500e-08` | PASS |
| **G9 (Thermal & Optical Restoration)** | `G_eff ratio = 2.39x`, `refl = 0.1573 -> 0.6303 (dRefl = +0.4730)` | `G_eff ratio = 2.39x`, `refl = 0.1573 -> 0.6303 (dRefl = +0.4730)` | PASS |
| **G10 (Steady-State Allocs)** | `(allocCount: 0, deallocCount: 0)`, `memDelta = 0 B` (ARC & ORC) | `(allocCount: 0, deallocCount: 0)`, `memDelta = 0 B` (ARC & ORC) | PASS |
| **G11 (Parallel & Cross-Config Determinism)** | `S==T1==T4==T8 = 0x803d372ab9934e78`, `COMBINED_HASH = 0xef919809419e00ea` | `S==T1==T4==T8 = 0x28d6815604c612a6`, `COMBINED_HASH = 0xea5fe3e58271b120` | PASS |

### Cross-Configuration Bitwise Determinism Matrix
- **`-d:release -d:nimAllocStats --mm:arc` (SSE2):** `f64 = 0xef919809419e00ea`, `f32 = 0xea5fe3e58271b120`, `(0, 0)` allocs
- **`-d:release --mm:arc --passC:"-mavx2"` (AVX2):** `f64 = 0xef919809419e00ea`, `f32 = 0xea5fe3e58271b120`
- **`-d:release -d:nimAllocStats --mm:orc` (SSE2):** `f64 = 0xef919809419e00ea`, `f32 = 0xea5fe3e58271b120`, `(0, 0)` allocs

---

## 3. Cartograph Registry Summary

- **Searched:** `.cartograph/library/universal/` (confirmed zero pre-existing FFT/Welch/ISO-18405 spectral PSD widgets and zero standalone wall-cake spallation widgets).
- **Extracted NEW (validated & checked in):**
  - `universal-spectral-psd-nim` `v1.0.0`
- **Upgraded (validated & checked in):**
  - `universal-acoustic-probe3d-nim` `v1.1.0 -> v1.2.0`
  - `universal-rheology3d-nim` `v1.16.0 -> v1.17.0`
  - `universal-pbf-fluid3d-nim` `v1.17.0 -> v1.18.0`
  - `universal-fluid-coupling3d-nim` `v1.18.0 -> v1.19.0`
- **Reused unchanged:** `universal-view-factor3d-nim` (`v1.5.0`), `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`.

---

## 4. Next Open Research Directions (Cycles 144–146 -> Build Slice 37)

1. **Multi-Reflection Acoustic Boundary Echoes & Reverberant Enclosure Acoustics (Image-Source / Specular–Diffuse Acoustic Ray Tracing):** Extend `AcousticProbe3D` and `AcousticBandVoxelCache` from free-field / bubbly-slab direct-path attenuation to specular–diffuse wall reflections and reverberation time ($RT_{60}$) in bounded fluid tanks.
2. **Spalled Flake Transport, Gravitational Settling & Secondary Re-Deposition (Two-Way Dispersed Particulate Phase):** Promote spalled `partFv` flakes from passive scalar advection to size-resolved Stokes/Schiller–Naumann slip settling and secondary deposition onto downstream walls.
3. **Full Suite Test-Runtime Optimization:** `nimble test` now runs 37 suites in debug mode (~28 min wall time due to unoptimized `test_slice14_pbf_fluid` and `test_slice15`); investigate whether adding a fast-check flag or release-mode test task preserves full numerical coverage while cutting CI/nightly turnaround.
