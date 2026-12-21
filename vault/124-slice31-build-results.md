# Note 124 — Cycle 123 (Slot 3): Build Slice 31 Results

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 123 (Slot 3 — Build Slice 31)  
**Spec Followed:** `vault/123-slice31-preflight.md` (synthesizing Note 121 Multi-Species NCG Condensation Suppression & Henry's Law Partition + Note 122 Rayleigh–Plesset / Keller–Miksis Cavitation & Hydrofoil Coupling)

---

## 1. What Was Built

All Slice 31 modules are generic over `T: SomeFloat` (`float32` and `float64`), 3D, zero steady-state heap allocations, and preserve bit-identical Slice 1–30 execution whenever `ncg.enabled == false` and `cavitation.enabled == false` (all 7 lazy per-particle arrays remain `len == 0`):

- **`src/nim_physics/fluid/rheology.nim`:**
  - Physical constants: `RuGas*`, `TStdHenry*`, `TorrToPa*`, `RayleighCoeff*`
  - Multi-species NCG types & defaults: `SatCurveKind*` (`sckClausiusClapeyron`, `sckAntoineWater`), `NcgMixtureDef*[T]`, `defaultNcgWaterAir*[T]()` (`enabled: false`)
  - Saturation & dew-point primitives: `evalPSat*[T]`, `evalTSat*[T]`, `evalNcgMoleFrac*[T]`, `evalDewPoint*[T]`
  - Analytical-Newton bracketed Colburn–Hougen (1934) interfacial balance: `evalColburnHougenExact*[T]`
  - Sander (2023) van 't Hoff Henry's law dissolved/free gas partition: `evalHenryPartition*[T]`
  - Unified condensation-edge conductance helper: `evalPairCondConductance*[T]` (gas-side `Sh_g` using `Re_g`; returns `evalRanzMarshallCondConductance` bit-identically when `not ncg.enabled`)
  - Pressure-driven cavitation types & defaults: `BubbleModelKind*` (`bmkRayleighPlesset`, `bmkKellerMiksis`), `CavitationDef*[T]`, `BubbleState*[T]`, `BubbleStepResult*[T]`, `defaultCavitationWater*[T]()` (`enabled: false`, `cflBubble = 0.02`)
  - Suction-clamped PBF + Bernoulli local pressure reconstruction: `evalLocalFluidPressure*[T]` (zero stagnation double-counting)
  - Adaptive-substep `float64` RK4 bubble dynamics with exact $\Delta t$-invariant telescoping acoustic collapse impulse: `stepBubbleAdaptiveRk4*[T]`
  - Exact 4-substep logistic Schnerr–Sauer (2001) cavitation mass transfer: `stepSchnerrSauerLogistic*[T]` (eliminates $\alpha_v = 1$ lockup)
- **`src/nim_physics/fluid/pbf_solver.nim`:**
  - Added `ncg*: NcgMixtureDef[T]` and `cavitation*: CavitationDef[T]` to `PbfConfig[T]` and `FluidPhaseDef[T]` (default disabled)
  - Lazy per-particle fields on `PbfFluidSystem[T]`: `gasFrac*`, `bubbleR*`, `bubbleRDot*`, `bubbleR0*`, `bubblePGas0*`, `cavAcImpulse*`, `cavEAvail*` (all `len == 0` when disabled; Morton-permuted via pre-reserved scratch buffers when active) + `hasActiveNcg*`, `hasActiveCavitation*`, `setParticleGasFrac*`, `setParticleBubbleState*`
  - Conservative M-matrix SPD PBF species diffusion PCG: `applySpeciesDiffusionImplicitPcg*[T]` (serial + parallel `ForkJoinPool` slab/CSR workers, zero steady-state allocations)
  - Substep cavitation driver: `applyCavitationSubstep*[T]` (reads `f.scratch.lam[i]` with exact substep `subDt`, advances bubble RK4 + logistic Schnerr–Sauer, updates telescoping acoustic impulse & available collapse energy)
  - Routed all 3 `pbf_solver.nim` condensation-edge call sites through `evalPairCondConductance`
- **`src/nim_physics/fluid/multiphysics_world.nim`:**
  - Routed all 3 `applyCoupledThermalImplicitPcg` condensation-edge call sites (diag/RHS, MatVec, post-flux commit) through `evalPairCondConductance`
  - Added `applyCoupledCavitationImpulse*[T]` inside `stepMultiPhysicsImpl`: two-pass resolution-independent, energy-budgeted central collapse impulse coupling onto dynamic rigid bodies, soft bodies, and articulated (`Articulation[T]`) hydrofoils in canonical ascending-particle/neighbor order
- **`tests/test_slice31_ncg_cavitation.nim`:** Full 12-gate verification suite (`NCG-1..4`, `CAV-1..5`, `REG-1`, `ALLOC-1`, `DET-1`) across both `float64` and `float32`, serial and `T = 1, 4, 8`.

---

## 2. Measured Verification Results

### Full Regression Suite (All 32 Test Suites)
- **32 / 32 test suites passed** (`576 [OK]`, `0 [FAILED]`, exit code `0`), confirming 100% backward compatibility across Slices 1–30 plus Slice 31.

### `tests/test_slice31_ncg_cavitation.nim` Measured Metrics (`-d:release -d:nimAllocStats --threads:on --passC:"-ffp-contract=off"`)

Verified across **ARC SSE2**, **ARC AVX2** (`-mavx2 -mfma -ffp-contract=off`), and **ORC SSE2** (plus Debug ORC):

| Gate | Description | Measured `float64` | Measured `float32` | Status |
| :--- | :--- | :---: | :---: | :---: |
| `NCG-1` | Antoine saturation round-trip & dew-point depression | `rt = 0.000e+00 K` | `rt = 0.000e+00 K` | PASS |
| `NCG-2` | Analytical-Newton Colburn–Hougen + gas-side `Sh_g` suppression | `maxIters = 5`, `ratio = 0.3592` | `maxIters = 5`, `ratio = 0.3592` | PASS |
| `NCG-3` | Sander (2023) Henry's law equilibrium, exsolution & 2-phase balance | `wEq = 22.35 ppm` | `wEq = 22.35 ppm` | PASS |
| `NCG-4` | M-matrix SPD species diffusion PCG on live `PbfFluidSystem` slab | `massErr = 0.000e+00`, `alloc = 0` | `massErr = 1.656e-07`, `alloc = 0` | PASS |
| `CAV-1` | Pure Rayleigh $\tau_R$ & conservative RP Hamiltonian (`cfl = 0.02`) | `tauErr = 5.204e-04`, `dE = 1.732e-07` | `tauErr = 5.204e-04`, `dE = 5.439e-07` | PASS |
| `CAV-2` | Keller–Miksis damping & $\Delta t$-invariant telescoping impulse | `dtInv = 2.117e-05` | `dtInv = 2.116e-05` | PASS |
| `CAV-3` | Logistic Schnerr–Sauer hydrofoil streamline ($\sigma = 0.6$) | `maxAv = 0.9996`, `teAv = 0.0000` | `maxAv = 0.9996`, `teAv = 0.0000` | PASS |
| `CAV-4` | Suction-clamped PBF + Bernoulli pressure reconstruction | `SUCTION maxFv = 1.0000` | `SUCTION maxFv = 1.0000` | PASS |
| `CAV-5` | Live `PhysicsWorld` rigid & `Articulation` flap collapse impulse | Rig `(0.0, 6.166e-21)`, Art `(0.0, 0.0)` | Rig `(0.0, 1.508e-12)`, Art `(1.164e-10, 1.455e-11)` | PASS |
| `REG-1` | Disabled lazy arrays `sum(lens) == 0` & bit-exact `S == T4` hash | `0x38816C940FE0D58B` | `0x5FF370CB249142DC` | PASS |
| `ALLOC-1` | Steady-state heap allocs (`ARC SSE2`, `ARC AVX2`, `ORC SSE2`, S & T4) | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` | PASS |
| `DET-1` | `S == T1 == T4 == T8 == DBG == ARC SSE2 == ARC AVX2 == ORC SSE2` | Gate `0x121832AFF85D49F5`, Live Iso `0x7299795E4C139517`, Live Therm `0x286B292032D4480E` | Gate `0xBCEEF4688CCB164E`, Live Iso `0x4FC9885FC8BCD35F`, Live Therm `0xEF516961634564EF` | PASS |

---

## 3. Cartograph Search, Validation & Checkin Results

Zero Cartograph production deployments, releases, or merges were touched. All 3 upgraded local widgets validated (`cartograph validate`) and checked in (`cartograph checkin`) cleanly:

| Widget | Version | Summary of Additions | Validation & Checkin |
| :--- | :---: | :--- | :--- |
| `universal-rheology3d-nim` | `1.11.0 -> 1.12.0` | Multi-species NCG Clausius–Clapeyron/Antoine saturation, Dalton dew-point depression, analytical-Newton Colburn–Hougen, Sander (2023) Henry's law partition, `evalPairCondConductance`, adaptive `float64` RK4 Rayleigh–Plesset/Keller–Miksis bubble dynamics, suction-clamped Bernoulli pressure, 4-substep logistic Schnerr–Sauer | **Valid** & checked in (advisory override for pre-existing `StefanBoltzmannSigma` & `MinActiveRadiativePatchArea`) |
| `universal-pbf-fluid3d-nim` | `1.12.0 -> 1.13.0` | Conservative M-matrix SPD Wendland C2 species diffusion conductance (`evalPbfSpeciesWendlandGradOverR`, `evalPbfSpeciesPairConductance`), suction-clamped PBF + Bernoulli local cavitation pressure (`evalPbfLocalCavPressure`), 4-substep logistic Schnerr–Sauer (`evalPbfSchnerrSauerLogistic`) | **Valid** & checked in (**0 warnings**) |
| `universal-fluid-coupling3d-nim` | `1.13.0 -> 1.14.0` | Resolution-independent, energy-budgeted central cavitation collapse impulse budget (`evalFcCavitationImpulseBudget`) & exact momentum-conserving 2-pass distribution (`distributeFcCentralCavitationImpulse`) | **Valid** & checked in (advisory override for pre-existing `FcStefanBoltzmannSigma` & fixed stack capacity `FcMaxWsggBands = 5`) |

---

## 4. Newly Discovered Open Questions (Next Research Cycle: Cycles 124–127)

1. **Soot & Particle-Cloud Spectral Coupling (WSGGM + Gray Soot Volume Fraction $f_v$):** Extend Smith (1982) gas WSGGM with soot absorption $\kappa_{\text{soot}} = C_0 f_v T$ and coupled combustion heat release for luminous flame enclosures.
2. **Sub-Grid / Adaptive Rough-Specular (GGX / Beckmann Microfacet) Radiative Reflection:** Generalize pure mirror + Lambertian split ($\rho_s + \rho_d$) to lobe-weighted rough-metallic surface reflections while preserving Weighted Sinkhorn–Knopp reciprocity and zero-allocation BVH tracing.
3. **Cavitation Erosion Pit-Damage Accumulation & Acoustic Far-Field Pressure Monitoring:** Couple the telescoping collapse impulse `cavAcImpulse` to a surface fatigue/erosion accumulator on rigid/articulated hydrofoils (analogous to Archard wear) and optional monopole acoustic pressure probes.
