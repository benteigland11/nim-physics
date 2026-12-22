# Note 136 — Cycle 135 (Slot 3): Build Slice 34 Results — Multi-Step Combustion, Soot Thermophoresis & Spectral Fresnel Selective Coatings

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 135 (Slot 3 — Build Slice 34)  
**Spec Reference:** Note 135 (`vault/135-slice34-preflight.md`), synthesizing Note 133 & Note 134  
**Status:** **COMPLETE** — **35/35 test suites passed (`588 [OK]`, `0 [FAILED]`)**; all 11 Slice 34 gates (`S34-1..S34-11`) verified across `float64` & `float32`, `S == T1 == T4 == T8`, `(0, 0)` steady-state heap allocations (`-d:nimAllocStats`), and `ARC SSE2 == ARC AVX2 (-march=native) == ORC SSE2`; all 4 Cartograph widgets validated & checked in.

---

## 1. Modules Implemented & Upgraded

1. **`src/nim_physics/fluid/rheology.nim` + `cg/universal_rheology3d_nim` (v1.14.0 -> v1.15.0):**
   - **Part A — 2-Step Combustion & Talbot (1980) Thermophoresis:** Added `TwoStepCombustionDef[T]`, `defaultTwoStepCombustion`, `defaultMethaneTwoStep`, `TwoStepStoich`, `TwoStepStepResult[T]`, `evalTwoStepStoich`, `evalChemicalEnthalpyJ`, `evalElementalMassFractions`, and cancellation-free Citardauq Riccati `stepTwoStepCombustionRiccati` (capturing cold-wall CO quenching and endothermic high-temperature $\text{CO}_2$ dissociation). Added `SootThermophoresisDef[T]`, `defaultSootThermophoresis`, `evalTalbotKth`, `evalSootThermophoreticCoeff`, and Beer–Lambert `evalFouledEmissivity`.
   - **Part B — Planck Band Partition & Dirichlet Diagonal-Tangent Linearization (Traps 1 & 3):** Added `WsggWeightKind` (`wwkPolynomial`, `wwkPlanckBands`), extended `WsggModel[T]` with `weightKind`, `planckCutoffsUm`, and `repLambdaUm`, added 16-term/16-pt Gauss–Legendre `planckFraction` & `planckFractionDerivT`, `initPlanckBandModel`, dispatched `evalWsggWeights`/`evalWsggWeightDeriv` on `m.weightKind`, and added `evalMultiBandDirichletFluxAndDiagTan`.
2. **`src/nim_physics/fluid/view_factors.nim` + `cg/universal_view_factor3d_nim` (v1.4.0 -> v1.5.0):**
   - Added `SpectralBandOptics[T]`, `SootFoulingOptics[T]`, `defaultSootFoulingOptics`, `enclosureHasSpectral`, and extended `RadiativePatch[T]` & `DynamicRadiativeEnclosure[T]` with per-band spectral optics, fouling dirty threshold `foulDirtyEps` (Trap 6), and lazy per-band buffers `cEffBandsBuf`, `epsBandsBuf`, `rhoSBandsBuf` (Trap 4).
   - Added Kahan sign-branched + strictly positive-numerator cancellation-free `evalFresnelExact[T]` and upgraded `evalFresnelF64` (Trap 5).
   - Added Kirchhoff-preserving `evalSootFouledOptics` (Trap 10), shared-geometry single-pass multi-band `sampleAnisoSpectralMicroWalkLocal`, multi-band bounce termination on `max_b(rsBand[b]) <= 0` (Trap 9), and per-band `cEffBandsBuf` normalization feeding directly into unmodified `projectSpecularWeightedSinkhornZeroAlloc` and `buildSpecularHottelExchangeZeroAlloc`.
3. **`src/nim_physics/fluid/pbf_solver.nim` + `cg/universal_pbf_fluid3d_nim` (v1.15.0 -> v1.16.0):**
   - Added `twoStepComb` and `sootThermophoresis` (disabled by default) to `PbfConfig[T]` and `FluidPhaseDef[T]`.
   - Added lazy Morton-permuted species SoA (`coFrac`, `co2Frac`, `h2oFrac`, `sbFoulVol` + `mortonTmp*` / `sbMortonTmpFoulVol` / `thPhiBuf` / `thFvNextBuf`, Trap 7), `hasActiveTwoStepCombustion`, `hasActiveSootThermophoresis`, `applyTwoStepCombustionSubstep`, and deterministic 2-pass parallel flux-limited upwind `applySootThermophoresisSubstep` (Trap 8).
   - Gated `combHeatJ` in `applyThermalImplicitPcg` on `hasActiveSoot() or hasActiveTwoStepCombustion()` (Trap 2) and wired both substeps into all 3 `stepFluid` paths and `fluidStateHash`.
4. **`src/nim_physics/fluid/multiphysics_world.nim` + `cg/universal_fluid_coupling3d_nim` (v1.16.0 -> v1.17.0):**
   - Gated `hasCombHeat` on `(f.hasActiveSoot() or f.hasActiveTwoStepCombustion()) and f.combHeatJ.len == nfRaw` (Trap 2).
   - Routed `solidRadAmbBandW`, `fluidRadAmbBandW`, and one-sided static-patch (`nA < 0` / `nB < 0`) multi-band edges through `evalMultiBandDirichletFluxAndDiagTan` (Trap 1).
   - Added zero-alloc `syncWallSootFoulingToEnclosure` mapping deposited `f.sbFoulVol` onto nearest active `DynamicRadiativeEnclosure` patches to trigger fouling-dirty refresh (Trap 6).

---

## 2. Verified Test Results & Numerical Invariants

### Full Regression Suite (`tests/test_*.nim`, exact `nimble test` compiler flags)
- **Result:** **35/35 test files passed**, **`588 [OK]`**, **`0 [FAILED]`** (exit code `0`).

### Build Slice 34 Gates (`tests/test_slice34_combustion_spectral.nim`, `-d:release --threads:on -d:nimAllocStats`)

| Gate | Verified Measurement (`float64` / `float32`) | Status |
| :--- | :--- | :---: |
| **`S34-1`** | 2-Step IUPAC C/H/O & total mass conservation (200 steps + dissociation): `maxElemErr = 5.551e-17` (f64) / `2.235e-08` (f32) | **PASS** |
| **`S34-2`** | First-Law sensible + chemical enthalpy conservation (exo & endo) + Trap 2 `combHeatJ` PCG gating: `maxFlErr = 3.191e-16` (f64) / `4.737e-08` (f32) | **PASS** |
| **`S34-3`** | Endothermic $\text{CO}_2$ dissociation at $2600\text{ K}$ (`Q = -416,786.30 J` f64 / `-416,786.28 J` f32); cold-wall CO quench vs burnout: `yCO(950 K) = 0.04994 >> yCO(1800 K) = 0.00002` | **PASS** |
| **`S34-4`** | Talbot (1980) $K_{\text{th}}$ (`kCont = 0.19531`, `kFree = 0.55078`); stiff $50\times$-CFL SPH `applySootThermophoresisSubstep`: `relVolErr = 0.000e+00` (f64) / `7.936e-08` (f32), `minFv = 3.571e-05 >= 0` | **PASS** |
| **`S34-5`** | Cold-wall fouling (`foulCold = 1.939e-10 m^3 > 0`) vs hot-wall dust-free repulsion (`foulHot = 0.0`); `syncWallSootFoulingToEnclosure` increments `refreshCount` cleanly and caches thereafter | **PASS** |
| **`S34-6`** | Cancellation-free Fresnel far-IR metal ($n=0.05, k=80, \mu=0.7$): `relErr = 0.000e+00` (f64) / `1.060e-07` (f32), Brewster `1.804e-16` / `2.046e-08`, exact TIR & $k \to 0^+$ continuity | **PASS** |
| **`S34-7`** | 4-band Planck fraction partition ($300\text{–}5778\text{ K}$): `|sum(a_b) - 1| <= 1e-14`, `|sum(da_b)| <= 1e-14`, central FD derivative match `<= 1e-10` | **PASS** |
| **`S34-8`** | Live 3D 6-wall dissimilar spectral + soot-fouled anisotropic cavity (incl. $\rho_d = 0$ fouled Gold): `maxTele = 3.331e-16`, `maxRec = 0.0`, `maxIsoQ = 0.0 W` | **PASS** |
| **`S34-9`** | Gold $2\,\mu\text{m}$ soot-fouling spectral contrast: SW darkening `99.81%` vs FIR `34.08%` (`2.93x`), exact directional Kirchhoff `|eps + R - 1| = 0.0` | **PASS** |
| **`S34-10`** | Solar irradiation ($5778\text{ K}$) equilibrium via `evalMultiBandDirichletFluxAndDiagTan`: Gray `864.01 K` (13 it), Selective `1103.89 K` (22 it), Cooler `499.07 K` (8 it); 40-step closed-enclosure `radFlErr = 0.000e+00` | **PASS** |
| **`S34-11`** | Steady-state allocations: `(allocCount: 0, deallocCount: 0)` (ARC & ORC, `deltaOccupiedMem = 0 B`); bitwise determinism `S == T1 == T4 == T8` | **PASS** |

### Cross-Backend & Multi-Thread Determinism (`S34-11`)
Verified bitwise-identical `S == T1 == T4 == T8` across all 3 compiler/MM/SIMD backends (`--passC:"-ffp-contract=off"` + `-d:nimAllocStats`):
- **`ARC SSE2`:** `f64 = 0x3f279e3434ea6670`, `f32 = 0x68f69b187618f485`
- **`ARC AVX2 (-march=native)`:** `f64 = 0x3f279e3434ea6670`, `f32 = 0x68f69b187618f485`
- **`ORC SSE2`:** `f64 = 0x3f279e3434ea6670`, `f32 = 0x68f69b187618f485`

---

## 3. Cartograph Registry Summary

- **Searched:** `.cartograph/library/` & `.cartograph/departments/` (confirmed zero standalone multi-step combustion, thermophoresis, spectral Fresnel, or Planck-band widgets exist).
- **Reused as-is:** `universal-onb3d-nim`, `universal-morton3d-nim`, `universal-fork-join-pool-nim`, and all existing `cg/` widgets.
- **Upgraded, Validated & Checked In (`--no-publish`):**
  - `universal-rheology3d-nim` **v1.14.0 -> v1.15.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated.
  - `universal-view-factor3d-nim` **v1.4.0 -> v1.5.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated.
  - `universal-pbf-fluid3d-nim` **v1.15.0 -> v1.16.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated.
  - `universal-fluid-coupling3d-nim` **v1.16.0 -> v1.17.0** — `cartograph validate` PASS, `cartograph checkin --no-publish` updated.

---

## 4. Newly Discovered Open Questions

- **Coupled soot-fouling thermal resistance (conductive fouling layer):** Currently deposited soot thickness `sootFoulThickness` darkens spectral wall optics (`evalSootFouledOptics`) via Beer–Lambert attenuation. Adding an optional series conductive thermal resistance $R_{\text{foul}} = \delta_s / k_{\text{soot}}$ to wall Robin/conjugate heat-transfer boundaries would capture heat-exchanger fouling insulation alongside radiative darkening.
- **Dynamic soot re-entrainment / oxidative burn-off on hot fouled walls:** When a previously fouled wall heats above $\sim 850\text{ K}$ in an oxygen-rich boundary layer, deposited soot oxidizes and thins ($\dot{\delta}_s < 0$). Coupling wall soot oxidation kinetics to `sootFoulThickness` would enable regenerative fouling/burn-off cycles in combustors and diesel particulate filters.
