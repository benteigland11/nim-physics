# Note 120 — Cycle 119 (Slot 3): Build Slice 30 Results

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 119 (Slot 3 — Build Slice 30)  
**Spec Followed:** `vault/119-slice30-preflight.md` (synthesizing Note 117 WSGGM non-gray participating radiation + Note 118 anisotropic scattering & specular–diffuse enclosures)

---

## 1. What Was Built

All Slice 30 modules are generic over `T: SomeFloat` (`float32` and `float64`), 3D, zero steady-state allocations, and preserve bit-identical Slice 27/28/29 gray/diffuse execution whenever `wsgg.nAbsBands == 0`, `specularReflectivity == 0`, and `scatteringSigma == 0`:

- **`src/nim_physics/fluid/rheology.nim`:**
  - `MaxWsggBands* = 5`, `PerfectMirrorEps* = 1e-12`, `WsggPresetKind*`, `WsggModel*[T]`
  - Backward-compatible fields on `ParticipatingMediaDef[T]`: `scatteringSigma*: T`, `asymmetryG*: T`, `wsgg*: WsggModel[T]` (and `hasParticipatingP1` extended for transport-corrected / WSGGM P1)
  - Extended `HottelZoneScratch` (`c64`, `target64`, `rhoD64`, `solGas64`) for strictly zero-alloc specular solves
  - WSGGM procs: `initWsggPreset*` (verbatim Smith, Shen & Friedman 1982 Table 7 for all 5 compositions + `wpkGrayExact`), `initWsggSmithInterpolated*` (piecewise-linear in $RR = P_w/(P_w+P_c) \in [0, 1]$), `evalWsggWeights*`, `evalWsggWeightDeriv*`, `evalWsggTotalEmissivity*`, `evalWsggEdgeLinearization*` (Positive-Majorant Defect-Correction SPD split), `evalWsggFluxLimitedP1Edge*`
  - Anisotropic scattering & specular–diffuse exchange procs: `evalDeltaEddington*`, `evalTransportBeta*`, `projectSpecularWeightedSinkhornZeroAlloc*`, `buildSpecularHottelExchangeZeroAlloc*` (with perfect-mirror masking & `outSelf`)
- **`src/nim_physics/fluid/view_factors.nim`:**
  - Added `specularReflectivity*: T` to `RadiativePatch[T]`, `sigmaScat*: seq[T]` to `VoxelMediaGrid[T]`, and `wsgg*`, `specularWeightCut*`, `maxSpecularBounces*`, per-band flat buffers (`wMatBands*`, `wAmbBands*`, `outSGBands*`, `outGGBands*`, `outGABands*`, `selfAbsBands*`) plus zero-alloc internal work buffers to `DynamicRadiativeEnclosure[T]` (allocated lazily only when multi-band or specular is active)
  - Added `ddaAccumulateRayMultiBandScatter*`, `enclosureHasSpecular*`, `enclosureIsMultiBand*`, and deterministic parallel specular-chain + multi-band BVH refresh dispatched from `refreshDynamicRadiativeEnclosure`
  - Enforced closed-enclosure conservation: out-scattered direct energy (`rawScatBands`) enters `remRBuf` for Weighted Sinkhorn–Knopp closure but is **excluded** from `saIn` in `buildSpecularHottelExchangeZeroAlloc`, preventing closed-box scattering energy from leaking to ambient $T_{\text{amb}}$
- **`src/nim_physics/fluid/multiphysics_world.nim` & `src/nim_physics/fluid/pbf_solver.nim`:**
  - Added `wBand*: array[MaxWsggBands, T]` to `SolidRadiativeEdge[T]`
  - Added `radWsgg*`, per-band flat buffers (`fluidRadWallBandW*`, `fluidRadGGBand*`, `fluidRadAmbBandW*`, `solidRadAmbBandW*`, snapshot buffers), and `lastPicardNonMonoHits*: int` to `MultiPhysicsCoupler[T]`
  - Updated `p1BetaOf` (and `thermBetaOf` in `pbf_solver.nim`) to compute `evalTransportBeta(pm.absorptionKappa, pm.scatteringSigma, pm.asymmetryG)` when `pm.extinctionBeta <= 0`
  - Extended monolithic thermal PCG assembly, MatVec, and post-Picard conservative flux commit to collapse all $J+1$ WSGGM bands into ONE non-negative SPD conductance `dtG >= 0` and ONE exact antisymmetric flux per edge
- **`tests/test_slice30.nim`:** Full 8-group verification suite (`WSGG-1..4`, `SPEC-1..2`, `SCAT-1`, `COUPLED-1/ALLOC-1/DET-1`) across both `float64` and `float32`.

---

## 2. Measured Verification Results

### Full Regression Suite (`nimble test`)
- **31 / 31 test files passed** (`574 [OK]`, `0 [FAILED]`, exit code `0`), confirming 100% backward compatibility across Slices 1–29 plus Slice 30.

### `tests/test_slice30.nim` Measured Metrics (`-d:release -d:nimAllocStats --threads:on --passC:"-ffp-contract=off"`)

| Gate | `float64` | `float32` | Status |
|---|---|---|---|
| `WSGG-1` (5 Smith 1982 presets, sum-to-1 & RR endpoints) | `maxSumErr=2.220e-16`, `minWeight=0.000e+00` | `maxSumErr=2.220e-16`, `minWeight=0.000e+00` | PASS |
| `WSGG-2` (4-band 1D slab analytical & exact gray Hottel) | `slabMaxErr=1.110e-16`, `exactGrayHottelDiff=2.776e-17` | `slabMaxErr=4.265e-08`, `exactGrayHottelDiff=0.000e+00` | PASS |
| `WSGG-3` (Non-monotone band $k=3$ stress 2340–2390 K) | `slope3=-1.548e+01`, `nonMonoHits=1`, `relFL=0.000e+00`, `isoDrift=0.000e+00` | `slope3=-1.548e+01`, `nonMonoHits=1`, `relFL=0.000e+00`, `isoDrift=0.000e+00` | PASS |
| `WSGG-4` (Single-pass multi-band 3D DDA vs $J$ gray passes) | `maxTele=0.000e+00`, `vsGrayDiff=1.110e-16`, allocs `(0, 0)` | `maxTele=1.110e-16`, `vsGrayDiff=3.516e-08`, allocs `(0, 0)` | PASS |
| `SPEC-1` (Mirror-sidewall box $\rho_s=0.8$ vs image method) | `W01=0.710853` vs `0.710835` (`err=1.786e-05`) | `W01=0.710865` vs `0.710835` (`err=3.008e-05`) | PASS |
| `SPEC-2` (Weighted Sinkhorn & Hottel–Gebhart incl. $\rho_s=1$ mirror) | `maxIsoRes=5.630e-14`, `maxRecip=0.000e+00`, `maxTele=9.992e-16` | `maxIsoRes=4.191e-08`, `maxRecip=0.000e+00`, `maxTele=1.110e-15` | PASS |
| `SCAT-1` (Delta-Eddington, transport P1 & pure-scat DDA) | `deErr=0.000e+00`, `pureScatGasAbs=0.0` | `deErr=1.192e-07`, `pureScatGasAbs=0.0` | PASS |
| `COUPLED-1` (End-to-end WSGGM + Specular + Scattering PCG) | `relFL=0.000e+00`, `isoDrift=0.000e+00`, `nonMono=630` | `relFL=3.160e-08`, `isoDrift=0.000e+00`, `nonMono=252` | PASS |
| `ALLOC-1` (Steady-state heap allocs, ARC & ORC, S & T4) | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` | PASS |
| `DET-1` (`S == T1 == T4 == T8 == ARC == ORC == SSE2 == AVX2`) | `0xEAEC64A2F2856B21` (all 4 configs identical) | `0x85D1C893DC5FC1A2` (all 4 configs identical) | PASS |

---

## 3. Cartograph Search, Validation & Checkin Results

Zero Cartograph production deployments, releases, or merges were touched. All 3 upgraded local widgets validated and checked in cleanly:

| Widget | Version | Summary of Additions | Validation & Checkin |
|---|---|---|---|
| `universal-rheology3d-nim` | `1.10.0 -> 1.11.0` | Smith (1982) WSGGM presets & RR interpolation, Positive-Majorant multi-band & flux-limited P1 linearization, Delta-Eddington / transport $\beta_{\text{tr}}$, Weighted Sinkhorn–Knopp & perfect-mirror-masked specular Hottel–Gebhart | **Valid** & checked in (advisory override for pre-existing `StefanBoltzmannSigma` & `MinActiveRadiativePatchArea`) |
| `universal-view-factor3d-nim` | `1.1.0 -> 1.2.0` | `specularReflectivity`, `VoxelMediaGrid.sigmaScat`, `ddaAccumulateRayMultiBandScatter`, `enclosureHasSpecular`, `reflectSpecularDir`, cleaned placeholder tags in `widget.json` | **Valid** & checked in (**0 warnings**) |
| `universal-fluid-coupling3d-nim` | `1.12.0 -> 1.13.0` | `FcMultiBandRadEdge`, `evalFcMultiBandRadEdgeMajorant`, `assembleFcMultiBandRadEdgePcg` | **Valid** & checked in (advisory override for pre-existing `FcStefanBoltzmannSigma` & fixed stack capacity `FcMaxWsggBands = 5`) |

---

## 4. Newly Discovered Open Questions (Next Research Cycle: Cycles 120–123)

1. **Two-Fluid Eulerian–Lagrangian / Multi-Species Gas–Vapor Mixture & Pressure-Driven Cavitation (Rayleigh–Plesset):** Extend single-component `vaporFrac` boiling to dissolved non-condensable gases (partial-pressure condensation suppression) and pressure-driven cavitation around fast-moving rigid/articulated hydrofoils.
2. **Soot & Particle-Cloud Spectral Coupling (WSGGM + Gray Soot Volume Fraction $f_v$):** Extend Smith (1982) gas WSGGM with soot absorption $\kappa_{\text{soot}} = C_0 f_v T$ and coupled combustion heat release for luminous flame enclosures.
3. **Sub-Grid / Adaptive Rough-Specular (GGX / Beckmann Microfacet) Radiative Reflection:** Generalize pure mirror + Lambertian split ($\rho_s + \rho_d$) to lobe-weighted rough-metallic surface reflections while preserving Weighted Sinkhorn–Knopp reciprocity and zero-allocation BVH tracing.
