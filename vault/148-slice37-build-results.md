# Note 148 — Cycle 147 (Slot 3): Build Slice 37 Results (Reverberant Enclosure Acoustics & Spalled Flake Transport, Slip Settling & Secondary Re-Deposition)

**Date:** 2026-12-23  
**Cycle / Slot:** Cycle 147 (Slot 3 — Build Slice 37 Implementation)  
**Spec Freeze:** `vault/147-slice37-preflight.md` (Note 147)  
**Test Suite:** `tests/test_slice37_reverb_flake_transport.nim` + full `nimble test` (**38/38 suites, 598 `[OK]`, 0 `[FAILED]`**)

---

## 1. Summary of Changes

Implemented **Build Slice 37** across `src/nim_physics/fluid/`, `src/nim_physics.nim`, and all 5 Cartograph widgets in `cg/`, resolving all 10 live-code integration traps frozen in Note 147:

- **`src/nim_physics/fluid/reverb_enclosure.nim` & NEW `cg/universal_reverb_enclosure3d_nim` (`v1.0.0`):**
  - Pure-Nim zero-alloc Allen & Berkley (1979) shoebox image-source method (`generateShoeboxImages`, order $K \le 4$, folded interior multi-segment path `segmentStarts`/`segmentEnds`), Borish (1984) planar-patch visibility & baffle occlusion (`rayIntersectsQuadPatch`), locally-reacting wall impedance $R_p(\theta)$ + closed-form Paris (1928) random-incidence absorption (`evalParisRandomAbsorption`), Eyring–Norris (1930) & Sabine $RT_{60}$ + fluid-general Schroeder frequency $f_S$ (`computeEnclosureAcoustics`), impulse-invariant 1-pole `DiffuseReverbTank[T]` with zero-double-counting monotonic `lastDrainedBin` (`injectDiffuseEnergy`, `drainDiffuseEnergyBin`), and ISO 3382-1 Schroeder backward-integration EDC (`computeSchroederEdc`).
- **`src/nim_physics/fluid/acoustic_probes.nim` & `cg/universal_acoustic_probe3d_nim` (`v1.2.0 -> v1.3.0`):**
  - Added signed-phase `depositReflectedMultiBandEvent` (explicit folded `pathDist`, preserving water–air phase inversion $R_p < 0$ without clamping) and zero-widget-import `depositDiffuseEnergyBin` for reverberant late-tail energy accumulation.
- **`src/nim_physics/fluid/rheology.nim` & `cg/universal_rheology3d_nim` (`v1.17.0 -> v1.18.0`):**
  - Added `FlakeDragModel` (Stokes, Schiller–Naumann 1933, Haider–Levenspiel 1989 non-spherical platelet drag), `FlakeSizeBin[T]`, `FlakeTransportDef[T]`, `defaultFlakeTransport`, exact Archimedes Newton–Raphson `evalFlakeTerminalVelocity`, smooth Rowe (1987) / Richardson–Zaki (1954) `evalRichardsonZakiExp` & `evalHinderedSettlingSpeed`, and Cleaver–Yates / Epstein / Wood quiescent cold-wall re-deposition `evalFlakeWallDepositionFlux`.
- **`src/nim_physics/fluid/pbf_solver.nim` & `cg/universal_pbf_fluid3d_nim` (`v1.18.0 -> v1.19.0`):**
  - Added default-disabled `flakeTransport` on `PbfConfig[T]`, lazy 4-bin `partFvBins` storage (allocated only when `nBins > 1`, zero overhead for 1-bin or disabled configs, Morton-sorted & hashed deterministically), deterministic 2-pass flux-limited upwind SPH drift-flux `applyFlakeTransportSubstep` with unified fluid+wall positivity flux limiter, stale `spallWallTau` guard (`hasFreshSpallTau`), and deterministic serial `sbFoulVol` scatter wired into all 3 substep paths.
- **`src/nim_physics/fluid/multiphysics_world.nim` & `cg/universal_fluid_coupling3d_nim` (`v1.19.0 -> v1.20.0`):**
  - Added folded multi-segment bubble-cloud DDA (`ddaAcousticPathMultiSegment`) and zero-alloc `MultiPhysicsCoupler[T]` reverberant enclosure + `DiffuseReverbTank` coupling (with single-carrier fallback when no band bank is attached).
- **`tests/test_slice37_reverb_flake_transport.nim`:**
  - Verified all 8 frozen numerical invariant gates (`REV-1..5`, `FLAKE-1..2`, `DET-1`) plus steady-state `0 B` allocations across `float64` and `float32`, `S == T1 == T4 == T8`, and `ARC SSE2 == ARC AVX2 == ORC SSE2`.

---

## 2. Verified Numerical Invariants

### Full Regression Suite
- **`nimble test`:** **38/38 suites passed**, **598 `[OK]`**, **0 `[FAILED]`** (exit code `0`).

### Build Slice 37 Gates (`tests/test_slice37_reverb_flake_transport.nim`, `-d:release`)

| Gate | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|
| **REV-1 (ISM / Borish / Paris)** | Rigid doubling, Borish baffle occlusion & Paris absorption exact | Rigid doubling, Borish baffle occlusion & Paris absorption exact | PASS |
| **REV-2 (Lloyd's Mirror + Welch PSD)** | `Lloyd = 20.75 dB` (exact `20.76 dB`), `Parseval = 1.43e-15` | `Lloyd = 20.75 dB` (exact `20.76 dB`), `Parseval = 1.59e-16` | PASS |
| **REV-3 (Folded Multi-Segment DDA)** | `opt12 = 2254.837` (folded bubble-cloud optical depth) | `opt12 = 2254.836` (folded bubble-cloud optical depth) | PASS |
| **REV-4/5 (Eyring $RT_{60}$, Tank & ISO 3382-1 EDC)** | `RT60 = 0.3671 s`, `T20 = 0.3671 s`, `R2 = 1.000000`, `tankErr = 2.98e-15` | `RT60 = 0.3671 s`, `T20 = 0.3671 s`, `R2 = 1.000000`, `tankErr = 2.42e-15` | PASS |
| **FLAKE-1 (Archimedes NR & Hindered Drag)** | `vFlk = 8.305 mm/s` (Haider–Levenspiel non-spherical platelet) | `vFlk = 8.305 mm/s` (Haider–Levenspiel non-spherical platelet) | PASS |
| **FLAKE-2 (Coupled 3-Bin Settling & Re-Deposition)** | `consErr = 2.64e-15`, `foul = 3.201e-08`, `bias = 2.490 mm` | `consErr = 6.25e-08`, `foul = 3.201e-08`, `bias = 2.490 mm` | PASS |
| **Steady-State Allocations** | `rev: 0 B`, `flk: 0 B` (ARC & ORC) | `rev: 0 B`, `flk: 0 B` (ARC & ORC) | PASS |
| **DET-1 (Parallel & Cross-Config Determinism)** | `S==T1==T4==T8 = 0x2ba0b69c849303ef`, `suite = 0x126a8a9fe554b592` | `S==T1==T4==T8 = 0xbd7571301b230cb3`, `suite = 0x2be5a0bb5a79c7f6` | PASS |

### Cross-Configuration Bitwise Determinism Matrix
- **`-d:release --mm:arc` (SSE2):** `f64 suite = 0x126a8a9fe554b592` (`DET-1 = 0x2ba0b69c849303ef`), `f32 suite = 0x2be5a0bb5a79c7f6` (`DET-1 = 0xbd7571301b230cb3`), `0 B` steady-state allocs
- **`-d:release --mm:arc --passC:"-mavx2 -mfma"` (AVX2):** `f64 suite = 0x126a8a9fe554b592` (`DET-1 = 0x2ba0b69c849303ef`), `f32 suite = 0x2be5a0bb5a79c7f6` (`DET-1 = 0xbd7571301b230cb3`), `0 B` steady-state allocs
- **`-d:release --mm:orc` (SSE2):** `f64 suite = 0x126a8a9fe554b592` (`DET-1 = 0x2ba0b69c849303ef`), `f32 suite = 0x2be5a0bb5a79c7f6` (`DET-1 = 0xbd7571301b230cb3`), `0 B` steady-state allocs

---

## 3. Cartograph Registry Summary

- **Searched:** `.cartograph/library/universal/` (confirmed zero pre-existing reverberant enclosure / ISM / Schroeder EDC widgets and zero standalone hindered-settling flake transport widgets).
- **Extracted NEW (validated & checked in):**
  - `universal-reverb-enclosure3d-nim` `v1.0.0`
- **Upgraded (validated & checked in):**
  - `universal-acoustic-probe3d-nim` `v1.2.0 -> v1.3.0`
  - `universal-rheology3d-nim` `v1.17.0 -> v1.18.0`
  - `universal-pbf-fluid3d-nim` `v1.18.0 -> v1.19.0`
  - `universal-fluid-coupling3d-nim` `v1.19.0 -> v1.20.0`
- **Reused unchanged:** `universal-spectral-psd-nim` (`v1.0.0`), `universal-view-factor3d-nim` (`v1.5.0`), `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`.

---

## 4. Next Open Research Directions (Cycles 148–150 -> Build Slice 38)

1. **Acoustic–Structural Vibro-Acoustics & Fluid-Loaded Wall Radiation:** Couple reverberant fluid enclosure pressures and bubble-cloud monopole loads to elastic/deformable container walls (Mindlin/Kirchhoff plate or soft-body surface velocity) for two-way fluid-structure-acoustic radiation and structural damping.
2. **Non-Equilibrium Flake Breakup, Flocculation & Bed Resuspension (Population Balance):** Extend the 4-bin polydisperse flake transport model with Smoluchowski shear coagulation / turbulent breakup kernel transfer between size bins and Shields-parameter bed-load resuspension from settled sediment layers.
3. **Full Suite Test-Runtime Optimization:** `nimble test` now runs 38 suites in debug mode (~28 min wall time); evaluate a release-mode or parallel test runner task (`nimble test_fast` or per-suite release builds) while keeping every numerical invariant gate intact.
