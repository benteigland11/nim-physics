# Note 132 — Cycle 131 (Slot 3): Build Slice 33 Results — Cavitation Erosion, Far-Field Monopole Acoustic Probes & Anisotropic Fresnel Microfacet Enclosures

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 131 (Slot 3 — Build Slice 33)  
**Spec Reference:** Note 131 (`vault/131-slice33-preflight.md`), synthesizing Note 129 & Note 130  
**Status:** **COMPLETE** — **34/34 `nimble test` suites passed (`586 [OK]`, `0 [FAILED]`)**; all 11 Slice 33 gates verified across `float64` & `float32`, `S == T1 == T4 == T8`, and `ARC SSE2 == ARC AVX2 (-march=native) == ORC SSE2`; all 5 Cartograph widgets validated & checked in.

---

## 1. Modules Implemented & Upgraded

1. **New Atomic Cartograph Widget & Re-Export Wrapper:**
   - `cg/universal_acoustic_probe3d_nim` (**v1.0.0**, new extraction) + `src/nim_physics/fluid/acoustic_probes.nim` (exported from `src/nim_physics.nim`):
     - Generic `T: SomeFloat` (`float32` & `float64`) power-of-two ring-buffered retarded-time ISO 18405 monopole hydrophone probe (`AcousticProbe3D[T]`, `AcousticProbeMetrics`, `initAcousticProbe3D`, `depositMonopoleEvent`, `computeProbeMetrics`, `advanceProbeWindow`, `resetAcousticProbe`) with linear hat-kernel deposition, horizon-overflow guard, and zero steady-state allocations.
2. **`src/nim_physics/fluid/rheology.nim` + `cg/universal_rheology3d_nim` (v1.13.0 -> v1.14.0):**
   - Extended `BubbleStepResult[T]` inside `stepBubbleAdaptiveRk4` with substep-resolved Keller–Miksis / Rayleigh–Plesset monopole telemetry (`rMax`, `acImpulseSigned`, `eAcousticRaw`, `eAcousticCapped`, `sPeakPos`, `tPeakRel`) using Trap 11's `rPeak = max(r0, rMax)` collapse reservoir.
   - Added Franc (2009) 2-stage work-conserving cavitation incubation & erosion kernels (`CavitationErosionDef[T]`, `CavitationErosionState[T]`, `defaultCavitationErosionSteel`, `accumulateCavitationErosion`).
3. **`src/nim_physics/fluid/view_factors.nim` + `cg/universal_view_factor3d_nim` (v1.3.0 -> v1.4.0):**
   - Added `FresnelModelKind` (`fmkConstant`, `fmkDielectric`, `fmkConductor`, `fmkSchlick`), `evalFresnelF64`, pole-safe anisotropic `(alphaX, alphaY)` GGX & Beckmann `smithLambdaAniso`, `sampleVndfAnisoLocal`, `sampleAnisoFresnelMicroWalkLocal` (Heitz 2016 exact height-CDF walk with Trap 10 downward-ray no-escape fix), and 4-kind rigid-body-covariant `patchAnchoredFrame`.
   - Wired Kirchhoff emission (`w0 = 1 - fWalk0`), `cEffBuf` post-pass normalization (Trap 6), mixed `fmkConstant`/Fresnel `epsBuf` semantics (Trap 7), and `enclosureHasSpecular` Fresnel guard (Trap 5) directly into unmodified `projectSpecularWeightedSinkhornZeroAlloc` and `buildSpecularHottelExchangeZeroAlloc`, preserving the untouched Slice 30/32 path when new fields are default.
4. **`src/nim_physics/fluid/pbf_solver.nim` + `cg/universal_pbf_fluid3d_nim` (v1.14.0 -> v1.15.0):**
   - Lazily allocated per-particle `cavAcImpulseSigned`, `cavEAcoustic`, `cavSPeak`, `cavTPeakRel` + matching `mortonTmp*` scratch buffers (Trap 1), wired through `addParticle`, `addParticles`, `initCavitation`, `sortParticlesMorton`, and `stepCavitation`.
5. **`src/nim_physics/fluid/multiphysics_world.nim` + `cg/universal_fluid_coupling3d_nim` (v1.15.0 -> v1.16.0):**
   - Added `cavErosionDef` / `cavErosion` to `SolidThermalState[T]`, monotonic `simTime: float64` + `acousticProbes` + `addAcousticProbe` to `MultiPhysicsCoupler[T]` (Trap 4).
   - Added `depositCavitationAcousticProbes` (Trap 2: runs before telemetry clearing, includes negative expansion/rebound phases) and `applyCavitationErosion` (Trap 3: Schenke-conservative solid-angle projection across dynamic **and** static/kinematic rigid, soft, and articulated boundaries with zero velocity imparted to static walls).

---

## 2. Verified Test Results & Numerical Invariants

### Full Regression Suite (`nimble test`)
- **Result:** **34/34 test files passed**, **`586 [OK]`**, **`0 [FAILED]`** (exit code `0`).

### Build Slice 33 Gates (`tests/test_slice33_cavitation_erosion_aniso_fresnel.nim`, `-d:release --threads:on`)

| Gate | Verified Measurement (`float64`; `float32` also PASS) | Status |
| :--- | :--- | :---: |
| **`CAV-AC-1`** | Keller–Miksis 8× $\Delta t$ sweep: `E_ac = 2.356872e-05 J` (`relErr = 1.285e-09`), `S_peak = 2.08529e+03 Pa*m` (`relErr = 6.615e-06`), `eAcousticCapped <= eAvail` (KM & RP) | **PASS** |
| **`CAV-AC-2`** | Multi-cycle signed monopole telescoping drift: `7.480e-16` (`< 1e-14` f64, `< 1e-5` f32) | **PASS** |
| **`ACO-1`** | Retarded-time hydrophone: `1/r ratio = 2.000000`, distance-doubling drop `6.0206 dB`, coherent `+6.0206 dB`, incoherent `+3.0103 dB`, ToF delay & horizon-overflow guard exact | **PASS** |
| **`EROS-1`** | Live `MultiPhysicsCoupler` static vs dynamic rigid wall parity: `eMat = 1.000000e-05 J`, `pits = 5`, `|v_stat| = 0`, `|v_dyn| = 9.026e-06 m/s`, Schenke `sum(phi_b) <= 1` | **PASS** |
| **`EROS-2`** | Franc 2-stage work conservation: elastic immunity below `pThreshold`; post-incubation `D = 1.0000`, `V_eroded = 1.500000e-13 m^3`, `workErr = 0.000e+00 J`, 10× substep-split invariant | **PASS** |
| **`FRES-1`** | Exact Walsh/Stern dielectric err `3.331e-16`, Schlick err `1.388e-17`, conductor `k=0` continuity `<= 1e-14`, grazing `mu=0` finite `1.0` | **PASS** |
| **`FRES-2`** | 16:1 anisotropic lobe stretching: GGX `Var(y)/Var(x) = 46.83x` (`sigma = 6.84x`), Beckmann `Var(y)/Var(x) = 140.10x` (`sigma = 11.84x`), `capHits = 0` | **PASS** |
| **`FRES-3`** | Steel cavity-trapping emissivity boost: `eps_hh(0) = 0.3809 -> eps_hh(1.0) = 0.5682 (+49.2%)` | **PASS** |
| **`FRES-4`** | Participating WSGGM + soot + mixed `fmkConstant`/`fmkConductor`/`fmkDielectric`/`fmkSchlick` enclosure: `maxWce = 4.057e-14`, `maxIsoQ = 8.898e-10 W` (at 800 K), `maxTele = 4.441e-16` | **PASS** |
| **`COV-1`** | Arbitrary 37° 3D rigid-body rotation invariance: `max|W_rot - W_id| = 1.544e-16` (f64) | **PASS** |
| **`REG-1 / ALLOC-1`** | Default-field Slice 30/32 path untouched (`cEffBuf.len == 0`); steady-state `deltaOccupiedMem = 0 B` | **PASS** |

### Cross-Backend & Multi-Thread Determinism (`DET-1`)
Verified bitwise-identical `S == T1 == T4 == T8` across all 3 compiler/MM/SIMD backends (`--passC:"-ffp-contract=off"`):
- **`ARC SSE2`:** `f64 = 0xb84fc37de8a21254`, `f32 = 0x240479dde9d8e254`, `combined = 0x66a68e7dc72534b5`
- **`ARC AVX2 (-march=native)`:** `f64 = 0xb84fc37de8a21254`, `f32 = 0x240479dde9d8e254`, `combined = 0x66a68e7dc72534b5`
- **`ORC SSE2`:** `f64 = 0xb84fc37de8a21254`, `f32 = 0x240479dde9d8e254`, `combined = 0x66a68e7dc72534b5`

---

## 3. Cartograph Registry Summary

- **Searched:** `.cartograph/library/` (confirmed zero pre-existing acoustic probe / hydrophone widgets).
- **Reused as-is:** `universal-onb3d-nim`, `universal-morton3d-nim`, `universal-fork-join-pool-nim`, and all existing `cg/` widgets.
- **Extracted (New):**
  - `universal-acoustic-probe3d-nim` **v1.0.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` registered.
- **Upgraded, Validated & Checked In:**
  - `universal-rheology3d-nim` **v1.13.0 -> v1.14.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated.
  - `universal-view-factor3d-nim` **v1.3.0 -> v1.4.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated.
  - `universal-pbf-fluid3d-nim` **v1.14.0 -> v1.15.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated.
  - `universal-fluid-coupling3d-nim` **v1.15.0 -> v1.16.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated.

---

## 4. Newly Discovered Open Questions

- **Spatial per-sample surface erosion field:** Currently `CavitationErosionState` aggregates per-body / per-link pit count, incubation damage, and eroded volume. Adding optional per-boundary-sample (or per-triangle) pit-depth maps would allow localized Venturi throat / impeller blade-tip erosion profiling without breaking zero-alloc steady-state budgets.
- **Spectral / polarized Fresnel bands:** `evalFresnelF64` currently evaluates a single gray complex refractive index `(eta, k)` per patch across all WSGGM bands. Extending `(eta, k)` to per-band arrays would capture wavelength-selective selective-absorber coatings (e.g., solar absorbers with high visible absorptivity and low IR emissivity).
