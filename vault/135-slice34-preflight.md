# Note 135 — Cycle 134 (Slot 2): Build Slice 34 Pre-Flight Spec Freeze & Live Combined Prototype

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 134 (Slot 2 — Build Slice 34 Pre-Flight Spec Freeze)  
**Target Build Slice:** Build Slice 34 (Cycle 135, Slot 3)  
**Synthesizes:** Note 133 (Cycle 132: Multi-Step Hydrocarbon–CO–CO₂ Combustion Kinetics & Talbot 1980 Soot Thermophoresis) + Note 134 (Cycle 133: Per-Band Spectral Complex Refractive Index $(\eta_b, k_b)$, Selective Coatings & Spectral Soot-Fouling Coupling)  
**Live Prototype:** `vault/prototypes/cycle134_slice34_preflight.nim` (compiles & runs directly against live `src/nim_physics`: `math/vec3`, `determinism`, `parallel/pool`, `fluid/rheology`, `fluid/view_factors`)

---

## 1. Executive Summary & Live Codebase Audit

This pre-flight freezes the exact module APIs, numerical invariant test gates, Cartograph widget upgrade plan, and live-code integration traps for **Build Slice 34**, unifying:
1. **Part A — Multi-Step Combustion Kinetics & Soot Thermophoresis:** IUPAC-exact 2-step $\text{C}_n\text{H}_m \to \text{CO} \rightleftharpoons \text{CO}_2$ kinetics with cancellation-free Citardauq Riccati integration (`stepTwoStepCombustionRiccati`, capturing both cold-wall CO quenching and endothermic high-$T$ $\text{CO}_2$ dissociation), Talbot (1980) full-Knudsen thermophoretic coefficient $K_{\text{th}}(\text{Kn})$, deterministic parallel 2-pass flux-limited upwind SPH soot thermophoresis (`applySootThermophoresisSubstep`, unconditional $f_v \ge 0$ and exact volume conservation), and cold-wall soot deposition ($T_w < T_g$) / hot-wall dust-free repulsion ($T_w \ge T_g \implies 0$).
2. **Part B — Per-Band Spectral Fresnel $(\eta_b, k_b)$, Selective Coatings & Spectral Soot Fouling:** Kahan sign-branched + strictly positive-numerator cancellation-free complex Fresnel (`evalFresnelExact`, curing `float32` far-IR metal error by $374{,}000\times$), exact 16-term/16-pt Gauss–Legendre Planck band partition integrated directly into `WsggModel[T]`, shared-geometry single-pass multi-band anisotropic GGX/Beckmann micro-walk, per-band `cEffBandsBuf` post-pass normalization feeding directly into live `projectSpecularWeightedSinkhornZeroAlloc` and `buildSpecularHottelExchangeZeroAlloc`, spectral $1/\lambda$ Beer–Lambert soot-fouling coupling with exact directional Kirchhoff preservation, and Dirichlet diagonal-tangent multi-band PCG linearization.

### 10 Live-Code & Combined Prototype Integration Traps Caught & Resolved

| # | Trap Caught in Live Audit / Prototype | Resolution Frozen for Build Slice 34 |
| :-: | :--- | :--- |
| **1** | **`multiphysics_world.nim:4780, 4805` — Dirichlet/Ambient Multi-Band Stalling ($300\times$ Over-Damping):** `solidRadAmbBandW`, `fluidRadAmbBandW`, and one-sided static-patch edges (`nA < 0` or `nB < 0`) currently call `evalWsggEdgeLinearization(tK, tRadAmb)`, whose secant inflates the diagonal by $(T_{\text{amb}}/T_k)^3 \approx 300\times$ under solar irradiation ($5778\text{ K}$ vs $867\text{ K}$). | Add `evalMultiBandDirichletFluxAndDiagTan` to `rheology.nim` and route ALL Dirichlet/ambient multi-band edges (`solidRadAmbBandW`, `fluidRadAmbBandW`, and static-patch `nA < 0`/`nB < 0` edges) through it. Preserves strict SPD and restores rapid Newton convergence. |
| **2** | **`multiphysics_world.nim:4417` — `hasCombHeat` Gated Only on `f.hasActiveSoot()`:** Enabling 2-step combustion (`twoStepComb.enabled`) without soot optics would silently drop `combHeatJ` from the thermal PCG solver. | Add `hasActiveTwoStepCombustion(f)` and gate `hasCombHeat` on `(f.hasActiveSoot() or f.hasActiveTwoStepCombustion()) and f.combHeatJ.len == nfRaw`. Verified live lines `4885` (`bAcc += f.combHeatJ[i]`) and `5754` (`qOut -= f.combHeatJ[i]`) are already sign-preserving for endothermic dissociation (`combHeatJ < 0`). |
| **3** | **`view_factors.nim:599` — Vacuum Planck Selective Coatings vs. `enclosureIsMultiBand`:** `enclosureIsMultiBand` checks `enc.wsgg.nAbsBands > 0`, which previously implied participating WSGGM gas bands. | Extend `WsggModel[T]` with `weightKind*: WsggWeightKind = wwkPolynomial` (`wwkPolynomial`, `wwkPlanckBands`) and `planckCutoffsUm*: array[MaxWsggBands, float64]` with `nAbsBands = nBands - 1`. Vacuum selective enclosures (`kBand = [0,..]`, `mediaKappa = 0`, `nAbsBands = 3`) enter the multi-band path cleanly with zero extra `MultiPhysicsCoupler` plumbing. |
| **4** | **`view_factors.nim:1580` — 1D `cEffBuf`/`epsBuf`/`rhoSBuf` Overwriting Per-Band Spectral Fresnel:** Slice 33 reused one scalar `cEffBuf[i]` across all bands `b`. | Add `enclosureHasSpectral(enc)` and per-band buffers `cEffBandsBuf`, `epsBandsBuf`, `rhoSBandsBuf` (`nB * n`). Accumulate per-band `cEffBandsBuf[b*n + i] += w0[b] * invN`, normalize `rawSsBands` per band, and pass each band's slice to live unmodified `projectSpecularWeightedSinkhornZeroAlloc` + `buildSpecularHottelExchangeZeroAlloc` (audited live: already $\sqrt{\rho_d}$-scaled and $\rho_d = 0$-safe!). |
| **5** | **`view_factors.nim:871` — `evalFresnelF64` Far-IR Metal Cancellation:** Live `a = sqrt(0.5*(a2pb2 + n2mk2))` loses `3.967%` relative accuracy on $\varepsilon$ in `float32` (and `2.817e-11` in `float64`) for $k \gg \eta$. | Upgrade `evalFresnelF64` and add generic `evalFresnelExact[T]` using Kahan sign-branched $p$ + strictly positive $\varepsilon_{s,p}$ numerators with $\max(1, m^2)$ overflow scaling. |
| **6** | **`view_factors.nim:1456` — Stale Pose Cache After Cold-Wall Soot Deposition:** `refreshDynamicRadiativeEnclosure` only checks pose, triangle area, and `mediaDirty`; wall soot fouling would hit the cache and serve clean-wall view factors. | Add `sootFoulThickness*`, `lastSootFoulThickness*` on `RadiativePatch[T]` and `foulDirtyEps*: T = T(1e-7)` on `DynamicRadiativeEnclosure[T]`; trigger dirty refresh when `abs(p.sootFoulThickness - p.lastSootFoulThickness) > enc.foulDirtyEps` and snapshot on refresh. |
| **7** | **`pbf_solver.nim:1485, 1542, 1839` — Lazy Species SoA Backfill & Morton Permutation:** New species arrays `coFrac`, `co2Frac`, `h2oFrac` would desync on late particle insertion or Morton re-sort. | Lazily allocate `coFrac`, `co2Frac`, `h2oFrac` only when `hasActiveTwoStepCombustion(f)`; backfill in `addFluidParticle`/`addFluidBox`; permute via `mortonTmpCoFrac`/`mortonTmpCo2Frac`/`mortonTmpH2oFrac` in `mortonSortParticles`. |
| **8** | **`pbf_solver.nim` — Parallel Determinism (`S == T1 == T4 == T8`) in 2-Pass Thermophoresis:** Updating both ends `(i, j)` in parallel causes data races and non-associative float sums. | Pass 1 computes `phi[i]` per particle $i$ in canonical neighbor order; Pass 2 gathers symmetric pairwise fluxes $\tilde{F}_{ij}$ exclusively into `fvOut[i]` (zero atomics, zero races); cold-wall `sbFoulVol[w]` reduces in canonical static-boundary order. Verified bit-exact `S == T1 == T4 == T8` live! |
| **9** | **`view_factors.nim:1278` — Multi-Band Micro-Walk Premature Bounce Termination:** Breaking on a single scalar `rsJ <= 0.0` would truncate high-reflectance IR bands whenever a shortwave band is absorbing. | Track `bandTrans: array[MaxWsggBands, float64]` and break only when `max_b(bandTrans[b]) <= weightCut` or `max_b(rsBand[b]) <= 0.0`. |
| **10** | **`view_factors.nim` — Spectral Soot-Fouling Kirchhoff Consistency:** Modifying only `eps` or only `R` breaks Kirchhoff's law and isothermal equilibrium. | Evaluate `evalSootFouledOptics(rSub_b, rSoot_b, mu, kappa_b, delta_s)` identically for both emission `w0_b = 1 - R_walk0_b` and bounce survival `rs_b`, guaranteeing `|eps + R - 1| == 0.0` and `maxIsoQ == 0.0 W`. |

---

## 2. Frozen Module API Spec for Build Slice 34

### 2.1 `src/nim_physics/fluid/rheology.nim` (`universal-rheology3d-nim` v1.14.0 -> v1.15.0)
- **Part A — 2-Step Combustion & Talbot Thermophoresis:**
  - `TwoStepCombustionDef*[T: SomeFloat]`, `defaultTwoStepCombustion*[T]()` (disabled default), `defaultMethaneTwoStep*[T]()`
  - `TwoStepStoich*`, `TwoStepStepResult*[T: SomeFloat]`
  - `evalTwoStepStoich*[T](d: TwoStepCombustionDef[T]): TwoStepStoich`
  - `evalChemicalEnthalpyJ*[T](d: TwoStepCombustionDef[T]; yFuel, yCO, mass: T): float64`
  - `evalElementalMassFractions*[T](d: TwoStepCombustionDef[T]; yFuel, yO2, yCO, yCO2, yH2O: T): tuple[yC, yH, yO, yTot: float64]`
  - `stepTwoStepCombustionRiccati*[T](d: TwoStepCombustionDef[T]; yFuel0, yO20, yCO0, yCO20, yH2O0, tempK, mass, dt: T): TwoStepStepResult[T]`
  - `SootThermophoresisDef*[T: SomeFloat]`, `defaultSootThermophoresis*[T]()` (disabled default)
  - `evalTalbotKth*(kn, kRatio: float64): float64`
  - `evalSootThermophoreticCoeff*[T](th: SootThermophoresisDef[T]; tempK, muGas: T): float64`
  - `evalFouledEmissivity*(epsClean, epsSoot, kappaFoul, deltaS: float64): float64`
- **Part B — Planck Band Partition & Dirichlet Diagonal-Tangent Linearization:**
  - `WsggWeightKind* = enum wwkPolynomial, wwkPlanckBands`
  - Extend `WsggModel[T]` with `weightKind*: WsggWeightKind = wwkPolynomial`, `planckCutoffsUm*: array[MaxWsggBands, float64]`, `repLambdaUm*: array[MaxWsggBands, float64]`
  - `initPlanckBandModel*[T](cutoffsUm, repLambdaUm: openArray[float64]; kBand: openArray[T] = `[]): WsggModel[T]`
  - `planckFraction*(lambdaUm, tempK: float64): float64`, `planckFractionDerivT*(lambdaUm, tempK: float64): float64`
  - Update `evalWsggWeights` & `evalWsggWeightDeriv` to dispatch cleanly on `m.weightKind`
  - `evalMultiBandDirichletFluxAndDiagTan*[T](m: WsggModel[T]; wBands: array[MaxWsggBands, float64]; tNode, tDir: float64): tuple[gDiag, flux: float64]`
  - Reuse unmodified `projectSpecularWeightedSinkhornZeroAlloc` and `buildSpecularHottelExchangeZeroAlloc` (audited live: already $\sqrt{\rho_d}$-scaled and $\rho_d = 0$-safe).

### 2.2 `src/nim_physics/fluid/view_factors.nim` (`universal-view-factor3d-nim` v1.4.0 -> v1.5.0)
- `SpectralBandOptics*[T: SomeFloat]` (`fresnelKind: FresnelModelKind`, `eta, k, rho0, epsBase: T`)
- `SootFoulingOptics*[T: SomeFloat]` (`kappaRef, lambdaRefUm, alphaDisp, sootEta, sootK: T`)
- Extend `RadiativePatch[T]` with `hasSpectralOptics*: bool`, `spectralBands*: array[MaxWsggBands, SpectralBandOptics[T]]`, `sootFoulThickness*, lastSootFoulThickness*: T`, `sootFoulOptics*: SootFoulingOptics[T]`
- Extend `DynamicRadiativeEnclosure[T]` with `foulDirtyEps*: T = T(1e-7)` and lazy per-band buffers `cEffBandsBuf*, epsBandsBuf*, rhoSBandsBuf*: seq[T]`
- `evalFresnelExact*[T: SomeFloat](kind: FresnelModelKind; mu, f0, eta, k: T): tuple[refl, eps: T]` (and upgrade `evalFresnelF64` to the same Kahan sign-branched + positive-numerator formula)
- `evalSootFouledOptics*(rSub, rSoot, mu, kappaFoul, deltaS: float64): tuple[refl, eps: float64]`
- `enclosureHasSpectral*[T](enc: DynamicRadiativeEnclosure[T]): bool`
- Shared-geometry multi-band micro-walk inside `vfTraceSpecMultiBandRange` + per-band `cEffBandsBuf` post-pass normalization.

### 2.3 `src/nim_physics/fluid/pbf_solver.nim` (`universal-pbf-fluid3d-nim` v1.15.0 -> v1.16.0)
- Add `twoStepComb*: TwoStepCombustionDef[T]` and `sootThermophoresis*: SootThermophoresisDef[T]` to `PbfConfig[T]` and `FluidPhaseDef[T]` (both disabled by default, zero overhead when off).
- Lazy species SoA on `PbfFluidSystem[T]`: `coFrac*, co2Frac*, h2oFrac*: seq[T]`, `sbFoulVol*: seq[T]`, plus Morton scratch `mortonTmpCoFrac*, mortonTmpCo2Frac*, mortonTmpH2oFrac*: seq[T]` and thermophoresis scratch `thPhiBuf*, thFvNextBuf*: seq[T]`.
- `hasActiveTwoStepCombustion*[T](f: PbfFluidSystem[T]): bool`, `hasActiveSootThermophoresis*[T](f: PbfFluidSystem[T]): bool`
- `applyTwoStepCombustionSubstep*[T](f: var PbfFluidSystem[T]; dt: T; poolPtr: ptr ForkJoinPool = nil)`
- `applySootThermophoresisSubstep*[T](f: var PbfFluidSystem[T]; dt: T; useSlab: bool; poolPtr: ptr ForkJoinPool = nil)` (deterministic 2-pass parallel gather + cold-wall `sbFoulVol` accumulation).

### 2.4 `src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.16.0 -> v1.17.0)
- Gate `hasCombHeat` on `(f.hasActiveSoot() or f.hasActiveTwoStepCombustion()) and f.combHeatJ.len == nfRaw`.
- Route `solidRadAmbBandW`, `fluidRadAmbBandW`, and static-patch (`nA < 0` or `nB < 0`) multi-band edges through `evalMultiBandDirichletFluxAndDiagTan`.
- Add `syncWallSootFoulingToEnclosure*[T](c: var MultiPhysicsCoupler[T]; f: PbfFluidSystem[T]; enc: var DynamicRadiativeEnclosure[T])` to map deposited `sbFoulVol` onto patch `sootFoulThickness` and trigger fouling-dirty enclosure refresh.

---

## 3. Cartograph Audit & Slice 34 Upgrade Plan

Verified `.cartograph/departments` (`-> /home/box/.local/share/cartograph/Departments`, only `woodworking`) and `.cartograph/library` (`-> /home/box/.local/share/cartograph/Widget_Library`). No standalone multi-step combustion, thermophoresis, spectral Fresnel, or Planck-band widget exists. During Build Slice 34 (Cycle 135, Slot 3), upgrade and validate+checkin the 4 existing widgets in `cg/` (zero edits to `.cartograph/library/` or production deployments):
1. `universal-rheology3d-nim` **v1.14.0 -> v1.15.0**
2. `universal-view-factor3d-nim` **v1.4.0 -> v1.5.0**
3. `universal-pbf-fluid3d-nim` **v1.15.0 -> v1.16.0**
4. `universal-fluid-coupling3d-nim` **v1.16.0 -> v1.17.0**

---

## 4. Frozen Build Slice 34 Numerical Invariant Test Gates (`tests/test_slice34_combustion_spectral.nim`)

| Gate | Invariant | Pass Criterion (`float64` / `float32`) |
| :--- | :--- | :--- |
| **S34-1** | 2-Step IUPAC elemental C/H/O & total mass conservation (200 steps + dissociation) | `<= 1e-14` / `<= 1e-6` |
| **S34-2** | First-Law sensible + chemical enthalpy conservation (exothermic & endothermic) | `<= 1e-14` / `<= 1e-6` |
| **S34-3** | Cold-wall CO quenching ($950\text{ K}$) vs hot-core burnout ($1800\text{ K}$) + endothermic $\text{CO}_2$ dissociation ($2600\text{ K}$, $Q < 0$) | `Y_CO(950) > 10 * Y_CO(1800)`, `Q(2600) < 0` |
| **S34-4** | Talbot (1980) $K_{\text{th}}(\text{Kn})$ continuum/free-molecular limits + stiff $50\times$-CFL positivity & discrete soot volume conservation | `relVolErr <= 1e-14` / `1e-6`, `minFv >= 0` |
| **S34-5** | Cold-wall fouling ($T_w < T_g \implies \delta_s > 0$) vs hot-wall dust-free repulsion ($T_w \ge T_g \implies 0.0$) + fouling-dirty enclosure refresh | `foulCold > 0`, `foulHot == 0.0`, `refreshCount` increments |
| **S34-6** | Cancellation-free Fresnel far-IR metal ($n=0.05, k=80, \mu=0.7$), Brewster zero, TIR, Walsh/Stern $\varepsilon_h$, $k \to 0^+$ continuity | `relErr <= 1e-14` / `<= 1e-6` (cures `3.967e-02` f32 naive error) |
| **S34-7** | 4-band Planck fraction partition $\sum a_b = 1$, $\sum a_b' = 0$, FD derivative agreement | `<= 1e-14` / `<= 1e-10` FD |
| **S34-8** | Dissimilar spectral + soot-fouled anisotropic cavity (incl. $\rho_d = 0$ conductor): live Sinkhorn `maxWCE`, `maxRec`, unified Cholesky `maxIsoQ` | `maxWCE <= 1e-13` / `1e-5`, `maxRec == 0.0`, `maxIsoQ == 0.0 W` |
| **S34-9** | Spectral soot fouling darkening SW vs FIR + exact directional Kirchhoff $\varepsilon + R = 1$ | `darkSW > 2.5 * darkFIR`, `|eps+R-1| <= 1e-14` / `1e-6` |
| **S34-10** | Solar irradiation ($5778\text{ K}$) Selective vs Gray vs Cooler $T_{\text{eq}}$ spread + Dirichlet diagonal-tangent convergence + 40-step closed-enclosure First Law | `T_sel > T_gray + 200 K`, `T_cool < T_gray - 300 K`, `radFL <= 1e-13` / `1e-5` |
| **S34-11** | Zero steady-state heap allocations (ARC & ORC) + bitwise determinism `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2` | `(0, 0)` allocs, identical 64-bit hashes |

---

## 5. Live Combined Prototype Verification (`vault/prototypes/cycle134_slice34_preflight.nim`)

Compiled and verified with Nim 2.4.4 directly against live `src/nim_physics` across `float64` & `float32`, `--mm:arc` (SSE2 & AVX2 `-march=native`), `--mm:orc` (SSE2), `--threads:on`, `-ffp-contract=off`, and `-d:nimAllocStats`:

| Metric | `float64` Result | `float32` Result |
| :--- | :--- | :--- |
| 2-Step `maxElemErr` / `maxCombFL` | `0.000e+00` / `1.153e-16` | `3.629e-09` / `1.330e-08` |
| Endothermic $\text{CO}_2$ dissoc ($2600\text{ K}$) / CO quench ($950$ vs $1800\text{ K}$) | `-416,786.30 J` / `0.04994` vs `0.00002` | `-416,786.28 J` / `0.04994` vs `0.00002` |
| Parallel 2-pass thermophoresis `thRelVolErr` / `foulL` / `foulR` / `S==T1==T4==T8` | `4.963e-16` / `2.297e-08` / `0.0` / **OK** | `1.654e-16` / `2.297e-08` / `0.0` / **OK** |
| Far-IR metal Fresnel `relErr` (vs live naive `2.817e-11` f64 / `3.967e-02` f32) | `0.000e+00` | `1.060e-07` |
| Planck `sumErr` / Kirchhoff `maxErr` / Gold $2\,\mu\text{m}$ SW vs FIR darkening | `0.0` / `0.0` / `99.81%` vs `34.08%` | `0.0` / `0.0` / `99.81%` vs `34.08%` |
| Live Sinkhorn + Unified Hottel Cholesky `maxWCE` / `maxRec` / `maxIsoQ` | `5.262e-14` / `0.0` / **`0.0 W`** | `2.419e-08` / `0.0` / **`0.0 W`** |
| Solar Eq ($5778\text{ K}$): Gray / Selective / Cooler $T_{\text{eq}}$ | `864.01 K` / `1103.89 K` / `499.07 K` | `864.01 K` / `1103.89 K` / `499.07 K` |
| 40-step closed-enclosure `radFirstLawErr` / steady-state allocs (ARC & ORC) | `0.000e+00` / `(0, 0)` | `0.000e+00` / `(0, 0)` |
| Cross-ISA & Cross-GC hash (`ARC SSE2 == ARC AVX2 == ORC SSE2`) | **`0x93b48600d25b57fc`** | **`0x8282cefca995eeb0`** |
