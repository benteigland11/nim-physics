# Note 127 — Cycle 126 (Slot 2): Build Slice 32 Pre-Flight Spec Freeze & Combined Live Prototype

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 126 (Slot 2 — Build Slice 32 Pre-Flight Spec Freeze)  
**Target Build Slice:** Build Slice 32 (Cycle 127, Slot 3)  
**Synthesizes:** Note 125 (Cycle 124: Soot & Particle-Cloud Spectral Coupling with WSGGM) + Note 126 (Cycle 125: Rough-Specular GGX/Beckmann Microfacet Radiative Enclosures)  
**Live Prototype:** `vault/prototypes/cycle126_slice32_preflight.nim` (compiles directly against live `src/nim_physics`: `math/*`, `collision/broadphase`, `determinism`, `parallel/pool`, `fluid/rheology`, `fluid/view_factors`, and Cartograph `cg/universal_onb3d_nim/src/onb3d_lib`)

---

## 1. Executive Summary & Live Codebase Audit

This pre-flight freezes the exact module APIs, numerical invariant gates, Cartograph widget upgrade plan, and live-code integration traps for **Build Slice 32**, unifying:
1. **Luminous Soot & Particle-Cloud Spectral Coupling:** Modest Eq. 11.126–11.128 Planck/Rosseland/Felske–Tien gray soot absorption, exact pentagamma $\varepsilon_s(\xi) = 1 - \frac{15}{\pi^4}\psi^{(3)}(1+\xi)$, exact 2-band Gauss–Planck non-gray soot preset (`initWsggSootGaussPlanck2`, cutting max error $3\times$ vs. gray Felske–Tien inside `MaxWsggBands = 5`), band-0-inclusive continuum absorption `kappaCont` on `VoxelMediaGrid[T]` (preserving the exact Hottel–Sarofim overlap $\varepsilon_{\text{gas}} + \varepsilon_{\text{cont}} - \varepsilon_{\text{gas}}\varepsilon_{\text{cont}}$), $C^\infty$ Rayleigh–Mie–Geometric particle-cloud efficiencies ($Q_{\text{abs}}, Q_{\text{sca}}, g, \sigma_{\text{tr}}$), and SPD-safe exponential-Euler soot kinetics + exothermic combustion heat release.
2. **Rough-Specular GGX & Beckmann Microfacet Radiative Enclosures:** Per-patch `specularRoughness` ($\alpha \in [0, 1]$) and `microfacetNdf` (`mnkGgx`, `mnkBeckmann`) on `RadiativePatch[T]`, using zero-LUT, zero-alloc Heitz et al. (2016) exact Smith multiple-scattering micro-walk in uniform height CDF coordinate $c \in (0, 1]$ with signed-$v_z$ Dupuy & Benyoub (2023) spherical-cap GGX VNDF and horizon-safe Beckmann slope VNDF, feeding directly into Slice 30's unmodified Weighted Sinkhorn–Knopp & Hottel–Gebhart Cholesky solvers.

### 10 Live-Code & Prototype Integration Traps Caught & Resolved

| # | Trap Caught in Live Audit / Prototype | Resolution Frozen for Build Slice 32 |
| :-: | :--- | :--- |
| **1** | **`ddaAccumulateRayMultiBandScatter` & `ddaAccumulateRay` Cell Guards:** `view_factors.nim` L646 guards cells with `if pWc > 0.0 or sigTr > 0.0:`, which would skip pure-soot cells (`pWc == 0, sigTr == 0, kCont > 0`). Legacy gray `ddaAccumulateRay` (L518) also only reads `g.kappa[cIdx]`. | Add lazy `kappaCont: seq[T]` to `VoxelMediaGrid[T]` (`len == 0` when unused $\implies$ 100% bit-exact Slice 1–31 regression). Update L646 to `if pWc > 0.0 or kCont > 0.0 or sigTr > 0.0:` with `ka = kBands[b] * pWc + kCont` (including band 0!), add `kCont` to `ddaAccumulateRay`, and add `mediaKappaCont: T = T(0)` to `DynamicRadiativeEnclosure[T]` / `enclosureParticipating`. |
| **2** | **Three `evalWsggFluxLimitedP1Edge` Call Sites + `p1WsggParamsOf` / `p1BetaOf`:** `multiphysics_world.nim` calls `evalWsggFluxLimitedP1Edge` at 3 places (L4968 diag/RHS, L5273 matvec, L5587 post-flux). Any mismatch breaks SPD and First-Law conservation. | Extend `evalWsggFluxLimitedP1Edge` with backward-compatible default params `kContI: float64 = 0.0; kContJ: float64 = 0.0` added into every band's `betaSum`. Extend `p1WsggParamsOf` to return `(pWc, kCont, sigTr)` and route all 3 sites + `p1BetaOf` through the same particle soot/cloud optical helper. |
| **3** | **`applyCoupledThermalImplicitPcg` Dual Commit (Picard `bAcc` + Post-Picard `thermB`):** `multiphysics_world.nim` assembles `bAcc` at L4744 AND commits exact enthalpy at L5609 (`thermB[i] = thermH0[i] - qOut / mi`). Adding combustion heat only to `bAcc` would silently discard it at L5609! | Add `qCombI = f.combHeatJ[i]` ($\ge 0$, Joules for `subDt`) to BOTH `bAcc += qCombI` (Picard RHS) AND `qOut -= qCombI` at L5609, keeping the thermal matrix $A$ 100% SPD and conserving First-Law energy to `~1e-15` (f64). |
| **4** | **Beckmann `smithLambdaBeckmann` & Slope Sign Caught Live:** Prototype caught `erfc(a) - 1` (negative $\Lambda$!) instead of `0.5*(exp(-a^2)/(a*sqrt(pi)) - erfc(a))` AND `sx = -t` instead of `sx = +t` in `sampleBeckmannVndfLocal` (which caused `51.0%` reciprocity error, dropping immediately to `1.44%` MC noise at $N=4\times 10^5$ once fixed). | Freeze exact non-negative `smithLambdaBeckmann` (cutoff `a >= 6.0`, not `1.6`) and exact `sx = +t` in `sampleBeckmannVndfLocal`, both gated by direct MC reciprocity in `ROUGH-1`. |
| **5** | **Per-Ray Rough RNG Isolation & Mirror Fast-Path:** `vfTraceSpecMultiBandRange` (L823) must not mutate the QMC sampler's `rng` and must stay bit-identical to Slice 30 when `specularRoughness <= T(1e-4)`. | Keep `specularRoughness <= T(1e-4)` on the exact mirror branch (zero RNG consumption). For rough hits, use per-ray `roughRng = (uint64(i+1)*0x9e3779b97f4a7c15'u64) xor (uint64(r+1)*0xbf58476d1ce4e5b9'u64)`, macro-entry guard `wo.z = max(wo.z, 1e-12)`, and true signed `(-d).z` inside the micro-walk. |
| **6** | **Lazy Soot/Cloud/Combustion Arrays & Morton Permutation on `PbfFluidSystem[T]`:** `sortParticlesMorton` (L1684) must permute active Slice 32 arrays (`sootFv`, `partFv`, `fuelFrac`, `oxFrac`, `combHeatJ`) alongside `pos/vel/gasFrac`. | Keep all 5 arrays `len == 0` when disabled (zero bytes, zero instructions); when active, permute via pre-reserved `mortonTmp*` scratch buffers and keep `addParticle`/`addFluidBox` synchronized. |
| **7** | **Dual-Channel Dirty Gating in `rasterizeSootAndCloudToVoxelGrid`:** Unlike Slice 29's single-channel `rasterizeFluidVaporToVoxelGrid`, soot + particle-cloud rasterization writes both `g.kappaCont` and `g.sigmaScat`. | Lazily allocate `kappaCont`, `sigmaScat`, `prevKappaContBuf`, `prevSigmaScatBuf`, `sootSumBuf`, `partSumBuf`, `tempSumBuf` on `VoxelMediaGrid[T]`; flip `enc.mediaDirty = true` when `max |dKappaCont| > dirtyEps or max |dSigmaScat| > dirtyEps`. |
| **8** | **`evalWsggWeights` Band-0 Compatibility for `wpkSootGaussPlanck2`:** Verified live in `rheology.nim` L2905: `bPoly[1]=[GpW1,0,0,0]`, `bPoly[2]=[GpW2,0,0,0]` sums to `1.0`, giving `a[0] == 0.0` and `da == 0` with zero changes to `evalWsggWeights`. | Freeze `initWsggSootGaussPlanck2[T](c0, tRefK)` with `tRefK >= 1.0` (Kelvin) and add `evalWsggSuperposedEmissivity[T](m, tempK, pWcL, kContL)` summing bands `0..nAbsBands`. |
| **9** | **Dense-Grid `SOOT-1` Threshold Calibration & `float32` Sinkhorn Tolerance:** Dense 201-point sweep over $\xi \in [10^{-3}, 20]$ showed true peak error `0.06380` (Felske–Tien) and `0.02116` / `2.26%` (2-band Gauss–Planck); `float32` Weighted Sinkhorn closure floor is `2.68e-8`. | Freeze `SOOT-1` bounds at `<= 0.065` (FT) and `<= 0.022` abs / `<= 2.3%` rel (GP2), and precision-aware `ROUGH-3` Sinkhorn tolerance `when T is float32: 1e-6 else: 1e-11`. |
| **10** | **Internal `float64` Precision for Pentagamma & Heitz Micro-Walk:** Prevents `float32` catastrophic cancellation at $\xi \ll 1$ and preserves `maxTele <= 1e-14` even when `T is float32`. | Execute `evalPentagamma`, `evalSootTotalEmissivityExact`, `erfinvApprox`, `smithLambda*`, `sample*VndfLocal`, and `sampleHeitzMicroWalkLocal` internally in `float64`, casting cleanly to `T` at the API boundary. |

---

## 2. Cartograph Registry Audit & Upgrade Plan (4 Widgets, Zero Duplicates)

- **Departments (`.cartograph/departments/`):** Only `woodworking` exists; no physics/optics/combustion department.
- **Library Audit (`.cartograph/library/`):** Confirmed zero existing soot, Mie/Rayleigh, combustion, or microfacet VNDF widgets. Reuses `universal-onb3d-nim` (`duffOnb`) directly.
- **Slice 32 Upgrade Targets (all validated via `cartograph validate` before `cartograph checkin`):**
  1. `universal-rheology3d-nim` (`v1.12.0` $\to$ `v1.13.0`): `SootOpticalDef[T]`, `ParticleCloudOpticalDef[T]`, `evalSootC0`, `evalSootGrayKappa`, `evalPentagamma`, `evalSootTotalEmissivityExact`, `initWsggSootGaussPlanck2`, `evalWsggSuperposedEmissivity`, `evalParticleCloudOptics`, `stepSootAndCombustionKinetics`, and `kContI/kContJ` default params on `evalWsggFluxLimitedP1Edge`.
  2. `universal-view-factor3d-nim` (`v1.2.0` $\to$ `v1.3.0`): `MicrofacetNdfKind`, `specularRoughness` & `microfacetNdf` on `RadiativePatch[T]`, `kappaCont` & dirty-raster buffers on `VoxelMediaGrid[T]`, `mediaKappaCont` on `DynamicRadiativeEnclosure[T]`, `smithLambdaGgx`, `smithLambdaBeckmann`, `erfinvApprox`, `sampleGgxVndfLocal`, `sampleBeckmannVndfLocal`, `sampleHeitzMicroWalkLocal`, band-0-inclusive `kCont` in `ddaAccumulateRayMultiBandScatter` / `ddaAccumulateRay`, and rough bounce integration in `vfTraceSpecMultiBandRange`.
  3. `universal-pbf-fluid3d-nim` (`v1.13.0` $\to$ `v1.14.0`): Lazy `sootFv`, `partFv`, `fuelFrac`, `oxFrac`, `combHeatJ` arrays + Morton Z-order permutation + `applySootKineticsAndDiffusionSubstep`.
  4. `universal-fluid-coupling3d-nim` (`v1.14.0` $\to$ `v1.15.0`): `rasterizeSootAndCloudToVoxelGrid` (dual-channel dirty gating), extended `p1WsggParamsOf` / `p1BetaOf` across all 3 `evalWsggFluxLimitedP1Edge` call sites, and SPD-safe `combHeatJ` dual-commit in `applyCoupledThermalImplicitPcg`.

---

## 3. Frozen Build Slice 32 Module APIs

### 3.1 `src/nim_physics/fluid/rheology.nim` (+ `universal-rheology3d-nim` v1.13.0)
- `SootOpticalDef*[T]`, `defaultSootOptical*[T]()`
- `ParticleCloudOpticalDef*[T]`, `defaultParticleCloudOptical*[T]()`
- `evalSootC0*[T](nRefr, kRefr: T): T`
- `evalSootGrayKappa*[T](so: SootOpticalDef[T]; fv, tempK: T): T`
- `evalPentagamma*(zIn: float64): float64`, `evalSootTotalEmissivityExact*(xi: float64): float64`
- `initWsggSootGaussPlanck2*[T](c0, tRefK: T): WsggModel[T]`
- `evalWsggSuperposedEmissivity*[T](m: WsggModel[T]; tempK, pWcL, kContL: float64): float64`
- `evalParticleCloudOptics*[T](pc: ParticleCloudOpticalDef[T]; fv, tempK: T): tuple[kappaA, sigmaS, sigmaTr, g, qAbs, qSca: T]`
- `stepSootAndCombustionKinetics*[T](so: SootOpticalDef[T]; fv, yFuel, yOx, tempK, massKg, dt: T): tuple[fvNew, yFuelNew, yOxNew, qCombJ: T]`
- `evalWsggFluxLimitedP1Edge*[T](..., kContI: float64 = 0.0; kContJ: float64 = 0.0)`

### 3.2 `src/nim_physics/fluid/view_factors.nim` (+ `universal-view-factor3d-nim` v1.3.0)
- `MicrofacetNdfKind* = enum mnkGgx, mnkBeckmann`
- `RadiativePatch[T]`: add `specularRoughness*: T = T(0)`, `microfacetNdf*: MicrofacetNdfKind = mnkGgx`
- `VoxelMediaGrid[T]`: add lazy `kappaCont*, prevKappaContBuf*, prevSigmaScatBuf*, sootSumBuf*, partSumBuf*, tempSumBuf*: seq[T]`, `prevContValid*: bool`
- `DynamicRadiativeEnclosure[T]`: add `mediaKappaCont*: T = T(0)`
- Pure functions: `smithLambdaGgx*`, `smithLambdaBeckmann*`, `erfinvApprox*`, `sampleGgxVndfLocal*`, `sampleBeckmannVndfLocal*`, `sampleHeitzMicroWalkLocal*`
- Band-0-inclusive `kCont` in `ddaAccumulateRayMultiBandScatter` & `ddaAccumulateRay`; rough bounce with per-ray `roughRng` in `vfTraceSpecMultiBandRange`

### 3.3 `src/nim_physics/fluid/pbf_solver.nim` & `multiphysics_world.nim` (+ `universal-pbf-fluid3d-nim` v1.14.0 & `universal-fluid-coupling3d-nim` v1.15.0)
- `PbfConfig[T]` / `FluidPhaseDef[T]`: `sootOptical*: SootOpticalDef[T]`, `particleCloud*: ParticleCloudOpticalDef[T]`
- `PbfFluidSystem[T]`: lazy `sootFv*, partFv*, fuelFrac*, oxFrac*, combHeatJ*: seq[T]` (all `len == 0` when disabled) + matching `mortonTmp*` scratch buffers
- `applySootKineticsAndDiffusionSubstep*[T](f: var PbfFluidSystem[T]; dt: T; useSlab: bool; poolPtr: ptr ForkJoinPool = nil): int`
- `rasterizeSootAndCloudToVoxelGrid*[T](g: var VoxelMediaGrid[T]; enc: var DynamicRadiativeEnclosure[T]; f: PbfFluidSystem[T]; zoneAxis: int = 2; zoneSplit: T = T(0)): bool`
- `applyCoupledThermalImplicitPcg`: dual-commit `combHeatJ` (Picard RHS + post-Picard exact enthalpy) and pass `(pWc, kCont, sigTr)` to all 3 `evalWsggFluxLimitedP1Edge` sites + `p1BetaOf`.

---

## 4. Live Pre-Flight Prototype Verification Results

Compiled and executed `vault/prototypes/cycle126_slice32_preflight.nim` with `-d:release -d:nimAllocStats --threads:on` across **ARC SSE2**, **ARC AVX2**, and **ORC SSE2**, testing both `float64` and `float32` and thread counts `S (0), T1, T4, T8`:

| Gate / Metric | `float64` Measured | `float32` Measured | Status |
| :--- | :---: | :---: | :---: |
| `SOOT-1` (Pentagamma / FT / 2-pt GP2) | `FT=0.06380`, `GP2=0.02116 (2.26%)` | `FT=0.06380`, `GP2=0.02116 (2.26%)` | **PASS** |
| `SOOT-2` (Gas + Soot Superposition) | `supErr = 0.00e+00` | `supErr = 1.11e-16` | **PASS** |
| `PART-1` (Rayleigh $\to$ Geo Crossover) | `rayErr = 6.49e-03`, `QextGeo = 2.000000` | `rayErr = 6.49e-03`, `QextGeo = 2.000000` | **PASS** |
| `COMB-1` (Soot Kinetics + First Law) | `FL = 5.76e-16` | `FL = 1.35e-06` | **PASS** |
| `ROUGH-1` (Direct MC Reciprocity, $N=4\times 10^5$) | GGX `1.425%`, Beckmann `1.441%` | GGX `1.425%`, Beckmann `1.441%` | **PASS** |
| `ROUGH-2` (Mirror $\to$ Rough Channel) | `W01: 0.00418 -> 0.00325` | `W01: 0.00418 -> 0.00326` | **PASS** |
| `ROUGH-3` (Tele & Weighted Sinkhorn) | `maxTele = 2.22e-16`, `sinkErr = 2.96e-14` | `maxTele = 3.33e-16`, `sinkErr = 2.68e-08` | **PASS** |
| `ALLOC-1` (Steady-State `-d:nimAllocStats`) | `(0, 0)` (ARC & ORC) | `(0, 0)` (ARC & ORC) | **PASS** |
| `DET-1` (`S==T1==T4==T8==ARC==ORC==SSE2==AVX2`) | `0xee78ea5bd479c6e8` | `0xdce51d52e5b83eba` | **PASS** |

---

## 5. Build Slice 32 Execution Checklist (Cycle 127, Slot 3)

1. Implement Section 3.1 in `src/nim_physics/fluid/rheology.nim`.
2. Implement Section 3.2 in `src/nim_physics/fluid/view_factors.nim`.
3. Implement Section 3.3 in `src/nim_physics/fluid/pbf_solver.nim` and `src/nim_physics/fluid/multiphysics_world.nim` (honoring Traps 1–10).
4. Add `tests/test_slice32_soot_rough_radiation.nim` covering all 8 gates (`SOOT-1..2`, `PART-1`, `COMB-1`, `ROUGH-1..3`, `REG-1 / ALLOC-1 / DET-1`) in both `float64` and `float32`, and verify full `nimble test` (33/33 suites passing, 0 failures).
5. Upgrade, validate (`cartograph validate`), and check in (`cartograph checkin`) all 4 Cartograph widgets: `universal-rheology3d-nim` v1.13.0, `universal-view-factor3d-nim` v1.3.0, `universal-pbf-fluid3d-nim` v1.14.0, and `universal-fluid-coupling3d-nim` v1.15.0.
6. Record results in `vault/128-slice32-build-results.md`, update `INDEX.md`, `ARCHITECTURE.md`, `OPEN_QUESTIONS.md`, and bump `CYCLE_STATE.json` (`cycle: 128`, `builds_completed: 32`).
