# Note 128 — Cycle 127 (Slot 3): Build Slice 32 Results

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 127 (Slot 3 — Build Slice 32)  
**Spec Followed:** `vault/127-slice32-preflight.md` (synthesizing Note 125 Soot & Particle-Cloud Spectral Coupling with WSGGM + Note 126 Rough-Specular GGX/Beckmann Microfacet Radiative Enclosures)

---

## 1. What Was Built

All Slice 32 modules are generic over `T: SomeFloat` (`float32` and `float64`), 3D from day 1, zero steady-state heap allocations, and preserve 100% bit-exact Slice 1–31 execution whenever Slice 32 features are inactive (all 5 lazy per-particle soot/cloud/combustion arrays remain `len == 0`, `kappaCont.len == 0`, and `specularRoughness <= 1e-4` takes the exact mirror fast-path):

- **`src/nim_physics/fluid/rheology.nim`:**
  - Exported constants: `PlanckC2*`, `SootPlanckFactor*`, `SootRosselandFactor*`, `SootFelskeTienFactor*`, `GpW1*`, `GpK1*`, `GpW2*`, `GpK2*`
  - Types & defaults: `SootOpticalDef*[T]`, `defaultSootOptical*[T]()`, `ParticleCloudOpticalDef*[T]`, `defaultParticleCloudOptical*[T]()`
  - Soot & continuum spectral functions: `evalSootC0*[T]`, `evalSootGrayKappa*[T]`, `evalPentagamma*` (internal `float64` shift + Euler–Maclaurin to `< 1e-14`), `evalSootTotalEmissivityExact*` (exact Felske–Tien pentagamma emissivity), `initWsggSootGaussPlanck2*[T]` (2-band Gauss–Planck non-gray soot preset), `evalWsggSuperposedEmissivity*[T]` (band-0-inclusive gas + continuum overlap)
  - Particle-cloud optics & kinetics: `evalParticleCloudOptics*[T]` ($C^infty$ Rayleigh $	o$ Mie $	o$ Geometric crossover returning `kappaA, sigmaS, sigmaTr, g, qAbs, qSca`), `stepSootAndCombustionKinetics*[T]` (unconditionally bounded exponential-Euler soot kinetics + 1-step exothermic fuel oxidation)
  - Backward-compatible `kContI: float64 = 0.0; kContJ: float64 = 0.0` parameters on `evalWsggFluxLimitedP1Edge*[T]` added into every band's `betaSum` (including band 0)
- **`src/nim_physics/fluid/view_factors.nim`:**
  - Added `MicrofacetNdfKind* = enum mnkGgx, mnkBeckmann`, `specularRoughness*: T` and `microfacetNdf*: MicrofacetNdfKind` on `RadiativePatch[T]`, `mediaKappaCont*: T` on `DynamicRadiativeEnclosure[T]`, and lazy `kappaCont*`, `prevKappaContBuf*`, `prevSigmaScatBuf*`, `sootSumBuf*`, `partSumBuf*`, `tempSumBuf*`, `prevContValid*` on `VoxelMediaGrid[T]`
  - Internal `float64` microfacet primitives: `smithLambdaGgx*`, `smithLambdaBeckmann*` (exact non-negative, `aParam >= 6.0` cutoff), `erfinvApprox*` (Winitzki + 2 Halley refinements to `< 1e-15`), `sampleGgxVndfLocal*` (Dupuy & Benyoub 2023 signed-$v_z$), `sampleBeckmannVndfLocal*` (horizon-safe signed-$v_z$, exact `sx = +t`), `sampleHeitzMicroWalkLocal*` (Heitz et al. 2016 exact Smith multiple-scattering micro-walk in uniform height CDF $c in (0, 1]$)
  - Band-0-inclusive `kCont` in `ddaAccumulateRayMultiBandScatter`, `ddaAccumulateRay`, `enclosureParticipating`, and uniform media paths (Trap 1); per-ray isolated `roughRng` + exact mirror fast-path for `specularRoughness <= 1e-4` in `vfTraceSpecMultiBandRange` (Trap 5)
- **`src/nim_physics/fluid/pbf_solver.nim`:**
  - Added `sootOptical*: SootOpticalDef[T]` and `particleCloud*: ParticleCloudOpticalDef[T]` to `PbfConfig[T]` and `FluidPhaseDef[T]` (default disabled)
  - Lazy per-particle fields on `PbfFluidSystem[T]`: `sootFv*`, `partFv*`, `fuelFrac*`, `oxFrac*`, `combHeatJ*` + Morton Z-order scratch permutation (Trap 6) + `hasActiveSoot*`, `hasActiveParticleCloud*`, `setParticleSootState*`, `setParticleCloudFv*`
  - `applySootKineticsAndDiffusionSubstep*[T]` (implicit SPD PCG soot scalar diffusion + parallel/serial exponential-Euler kinetics & combustion heat release) wired before thermal solves in `stepSubstepSlab` / `stepSubstepCsr`
  - SPD-safe `combHeatJ` dual-commit in `applyThermalImplicitPcg` (`bAcc += combHeatJ` and `qOut -= combHeatJ`) so standalone fluid combustion also conserves First-Law energy to machine precision
- **`src/nim_physics/fluid/multiphysics_world.nim`:**
  - `rasterizeSootAndCloudToVoxelGrid*[T]` with zero-alloc dual-channel dirty gating (`kappaCont` + `sigmaScat`, Trap 7)
  - Extended `p1WsggParamsOf` -> `(pWc, kCont, sigTr)` and `p1BetaOf` via shared `particleSootCloudOptics` helper across all 3 `evalWsggFluxLimitedP1Edge` call sites (Trap 2)
  - SPD-safe `combHeatJ` dual-commit in `applyCoupledThermalImplicitPcg` (Picard `bAcc` + post-Picard `qOut`, Trap 3) and substep invocation of `applySootKineticsAndDiffusionSubstep` before thermal solve
- **`tests/test_slice32_soot_rough_radiation.nim`:** Comprehensive 8-gate verification suite across both `float64` and `float32`, serial and `T = 1, 4, 8`, `ARC SSE2`, `ARC AVX2`, and `ORC SSE2`.

---

## 2. Measured Verification Results

### Full Regression Suite (All 33 Test Suites)
- **33 / 33 test suites passed** (`578 [OK]`, `0 [FAILED]`, exit code `0`), confirming 100% backward compatibility across Slices 1–31 plus Slice 32.

### `tests/test_slice32_soot_rough_radiation.nim` Measured Metrics (`-d:release -d:nimAllocStats --threads:on --passC:"-ffp-contract=off"`)

Verified across **ARC SSE2**, **ARC AVX2** (`-mavx2 -mfma -ffp-contract=off`), and **ORC SSE2**:

| Gate | Description | Measured `float64` | Measured `float32` | Status |
| :--- | :--- | :---: | :---: | :---: |
| `SOOT-1` | Pentagamma / Felske–Tien / 2-band Gauss–Planck (`201`-pt sweep) | `FT = 0.06380`, `GP2 = 0.02116 (2.26%)` | `FT = 0.06380`, `GP2 = 0.02116 (2.26%)` | **PASS** |
| `SOOT-2` | Gas + Soot band-0-inclusive superposition & pure-soot DDA cell | `supErr = 0.00e+00` | `supErr = 1.11e-16` | **PASS** |
| `PART-1` | $C^infty$ Rayleigh $	o$ Mie $	o$ Geometric particle-cloud crossover | `rayErr = 6.49e-03`, `QextGeo = 2.000000` | `rayErr = 6.49e-03`, `QextGeo = 2.000000` | **PASS** |
| `COMB-1` | Live PBF + coupled thermal dual-commit First-Law energy balance | `FL = 5.58e-16` | `FL = 8.50e-08` | **PASS** |
| `ROUGH-1` | Direct MC Helmholtz reciprocity ($N = 4 	imes 10^5$, $alpha = 0.80$) | GGX `1.425%`, Beckmann `1.441%` | GGX `1.425%`, Beckmann `1.441%` | **PASS** |
| `ROUGH-2` | Mirror fast-path bit-identity & mirror $	o$ rough channel transfer | `W01: 0.00423 -> 0.00326 (GGX) / 0.00353 (BKM)` | `W01: 0.00423 -> 0.00326 (GGX) / 0.00353 (BKM)` | **PASS** |
| `ROUGH-3` | Heitz multiple-scattering `maxTele` & Weighted Sinkhorn closure | `maxTele = 3.33e-16`, `sinkErr = 2.86e-14` | `maxTele = 2.22e-16`, `sinkErr = 2.11e-08` | **PASS** |
| `REG-1 / ALLOC-1` | Inactive lazy arrays `len == 0` & steady-state `-d:nimAllocStats` | `(0, 0)` (ARC SSE2, ARC AVX2, ORC SSE2) | `(0, 0)` (ARC SSE2, ARC AVX2, ORC SSE2) | **PASS** |
| `DET-1` | `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2` | `0x7d6ebe45de835f1d` (full `0x76a39fed003276e3`) | `0x048b317441181d01` (full `0xb6e63737bc4cf12f`) | **PASS** |

---

## 3. Cartograph Search, Validation & Checkin Results

Zero Cartograph production deployments, releases, or merges were touched. All 4 upgraded local widgets validated (`cartograph validate`) and checked in (`cartograph checkin`) cleanly:

| Widget | Version | Summary of Additions | Validation & Checkin |
| :--- | :---: | :--- | :--- |
| `universal-rheology3d-nim` | `1.12.0 -> 1.13.0` | Soot Planck/Rosseland/Felske–Tien optics, exact pentagamma emissivity, 2-band Gauss–Planck WSGGM preset, gas + continuum superposition, $C^infty$ Rayleigh–Mie–Geometric particle-cloud optics, SPD-safe soot/combustion kinetics, `kContI/kContJ` on `evalWsggFluxLimitedP1Edge` | **Valid** & checked in (advisory override for pre-existing `StefanBoltzmannSigma` & `MinActiveRadiativePatchArea`) |
| `universal-view-factor3d-nim` | `1.2.0 -> 1.3.0` | `MicrofacetNdfKind`, `specularRoughness` & `microfacetNdf` on `RadiativePatch[T]`, `kappaCont` & dual-channel dirty buffers on `VoxelMediaGrid[T]`, `smithLambdaGgx/Beckmann`, `erfinvApprox`, `sampleGgx/BeckmannVndfLocal`, `sampleHeitzMicroWalkLocal`, band-0-inclusive `kCont` in multi-band DDA | **Valid** & checked in (advisory override for Winitzki 2008 constant `aW = 0.147`) |
| `universal-pbf-fluid3d-nim` | `1.13.0 -> 1.14.0` | Unconditionally bounded exponential-Euler soot kinetics & 1-step exothermic combustion heat release (`PbfSootKineticsDef`, `defaultPbfSootKinetics`, `stepPbfSootAndCombustion`) | **Valid** & checked in (**0 warnings**) |
| `universal-fluid-coupling3d-nim` | `1.14.0 -> 1.15.0` | Dual-channel soot/particle-cloud voxel dirty gating (`checkFcDualChannelMediaDirty`) and SPD-safe exothermic combustion heat dual-commit (`commitFcCombustionHeatDual`) | **Valid** & checked in (advisory override for pre-existing `FcStefanBoltzmannSigma` & `FcMaxWsggBands`) |

---

## 4. Newly Discovered Open Questions (Next Research Cycle: Cycles 128–131)

1. **Anisotropic Rough-Specular Microfacets ($alpha_x 
eq alpha_y$) & Grazing Fresnel $F(	heta_i)$ Polarization-Averaged Reflectivity:** Extend isotropic GGX/Beckmann roughness to brushed/machined anisotropic surfaces with tangent frames and angle-dependent Fresnel $R(	heta_i)$ while preserving Weighted Sinkhorn–Knopp reciprocity.
2. **Multi-Step Flame Chemistry & Soot-Gas Temperature Non-Equilibrium:** Explore 2-step hydrocarbon/CO oxidation and thermophoretic soot drift relative to hot gas parcels inside luminous combustion enclosures.
3. **Cavitation Erosion Pit-Damage Accumulation & Acoustic Far-Field Pressure Probes:** Couple Slice 31's telescoping collapse impulse `cavAcImpulse` to a surface fatigue/erosion damage accumulator on rigid/articulated hydrofoils and far-field monopole acoustic pressure telemetry.
