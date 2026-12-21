# Note 119 — Cycle 118 (Slot 2): Build Slice 30 Pre-Flight Spec Freeze & Combined Live Prototype

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 118 (Slot 2 — Build Slice 30 Pre-Flight Spec Freeze)  
**Target Build Slice:** Build Slice 30 (Cycle 119, Slot 3)  
**Synthesizes:** Note 117 (Cycle 116: WSGGM non-gray participating radiation) + Note 118 (Cycle 117: anisotropic scattering / Delta-Eddington & specular–diffuse surface reflection)  
**Live Prototype:** `vault/prototypes/cycle118_slice30_preflight.nim` (compiles directly against live `src/nim_physics`: `math/*`, `collision/*`, `parallel/pool`, `fluid/rheology`, `fluid/view_factors`, `cg/universal_onb3d_nim`)

---

## 1. Executive Summary & Key Pre-Flight Discovery

This pre-flight freezes the exact module APIs, numerical invariants, Cartograph widget upgrade plan, and test gates for **Build Slice 30**, unifying:
1. **Spectral / Multi-Band Non-Gray WSGGM Participating Radiation** (Smith, Shen & Friedman 1982 Table 7 verbatim 3+1 presets + piecewise-linear $RR = P_w/(P_w+P_c)$ interpolation + Positive-Majorant SPD Picard split).
2. **Specular–Diffuse Surface Reflection in Dynamic BVH Enclosures** ($arepsilon_i + ho_{d,i} + ho_{s,i} = 1$, deterministic weight-cutoff specular chains, incidence-weighted exchange factors $F^s_{ij}$, perfect-mirror column masking).
3. **Anisotropic Scattering** (Delta-Eddington scaling + transport-corrected flux-limited P1 diffusion $eta_{	ext{tr}} = kappa_a + (1-g)sigma_s$ + single-pass multi-band 3D DDA with exact absorption/out-scattering split).

### Major Pre-Flight Mathematical Breakthrough — Weighted Sinkhorn–Knopp for Specular–Diffuse Enclosures
In Note 118, unprojected QMC specular incidence factors left an isothermal balance residual of `1.543e-03` (band 0) to `3.122e-04` (band 3), and standard diffuse Sinkhorn–Knopp cannot be applied directly because specular incidence factors satisfy **weighted** closure $sum_j (1-ho_{s,j}) S^s_{ij} + R_i = A_i$ rather than $sum_j S_{ij} + R_i = A_i$.

In Cycle 118 we derived and verified the exact **Weighted Symmetric Sinkhorn–Knopp** transformation:
- Let $c_i = 1 - ho_{s,i}$ and mask out perfect mirrors ($c_i le 10^{-12}$, where $J_{d,i} = 0$ and mirror↔mirror incidence factors diverge logarithmically).
- On active non-mirror patches ($A_i > A_{min}$ and $c_i > 10^{-12}$), form the symmetric weighted matrix:
  $$	ilde{S}_{ij} = c_i c_j cdot 	frac{1}{2}ig(S^s_{ij} + S^s_{ji}ig)$$
  with target row/column sum $t_i = c_i max(0, A_i - R_i)$, where $R_i = sum_m overline{s_i g_m}^s + overline{s_i a}^s + overline{s_i s_{	ext{scat}}}^s$.
- Run standard symmetric Sinkhorn–Knopp diagonal scaling $	ilde{S}'_{ij} = d_i d_j 	ilde{S}_{ij}$ until $max_i |sum_j 	ilde{S}'_{ij} - t_i| / t_i le 10^{-13}$, then recover $S^{s,prime}_{ij} = 	ilde{S}'_{ij} / (c_i c_j)$.
- **Result:**
  - Exact symmetry $S^{s,prime}_{ij} = S^{s,prime}_{ji}$ (reciprocity to machine epsilon).
  - Exact weighted closure $max_i |sum_j (1-ho_{s,j}) S^{s,prime}_{ij} + R_i - A_i| / A_i = 4.108	imes 10^{-14}$ (f64) / $4.652	imes 10^{-14}$ (f32).
  - Isothermal Hottel–Gebhart balance residual drops **10+ orders of magnitude**, from `1.543e-03` down to **`3.822e-14`** (f64) / **`4.298e-14`** (f32), even with an active **perfect mirror wall** ($ho_s = 1.0, arepsilon = ho_d = 0.0$) inside the enclosure!
  - When $ho_{s,i} = 0$ ($c_i = 1$), reduces **bit-for-bit** to Slice 27/28 diffuse Sinkhorn–Knopp.

---

## 2. Live Codebase Audit & Integration Traps Resolved

1. **Perfect-Mirror Exclusion in Specular Hottel–Gebhart Cholesky (`rheology.nim`):**
   - *Trap:* Patch with $ho_{s,i} = 1, arepsilon_i = ho_{d,i} = 0$ has logarithmically diverging mirror↔mirror incidence factors; multiplying `0.0 * Inf` produces `NaN`.
   - *Fix:* Mark `active[i] = areas[i] > MinActiveRadiativePatchArea and (1.0 - rhoS[i]) > PerfectMirrorEps`. Pin inactive/mirror rows in $M$ to $M_{ii} = 1, M_{ij} = 0$ and skip them in all sums for $W^{(k)}$, $overline{SG}^{(k)}$, $overline{GG}^{(k),	ext{refl}}$, $overline{GA}^{(k),	ext{refl}}$, and $A_{	ext{self}}$.
2. **Negative Band-$k=3$ Emissive Slope inside $[600, 2400]	ext{ K}$ (`rheology.nim`, `multiphysics_world.nim`):**
   - *Trap:* All 5 Smith (1982) presets have $dE^{(3)}/dT < 0$ in $[1822, 2374]	ext{ K}$; naive secant linearization breaks SPD in the monolithic thermal PCG.
   - *Fix:* `evalWsggEdgeLinearization` checks $h^{(b)}_{pq} < 0$ per band and substitutes Positive Majorant $h^{(b),+}_{pq} = max(0, a_b(T_m) h_{	ext{gray}}(T_p, T_q)) ge 0$, collapsing all $J+1$ bands into ONE non-negative symmetric conductance $G^{	ext{eff}}_{pq} ge 0$ (LHS) and ONE exact antisymmetric flux $q_{pq}$ (RHS). Verified with `nonMono=1319` hits, `spd=true` on every Picard iterate, `fl=3.756e-16`, and `isoDrift=0.000e+00`.
3. **Out-Scattered Energy Closure vs Gas Heating (`view_factors.nim`):**
   - *Trap:* Dropping out-scattered direct-beam energy from the DDA breaks closure (`0.45–0.69` deficit); dumping it into gas zones falsely heats a pure-scattering medium ($kappa_a = 0$).
   - *Fix:* `ddaAccumulateRayMultiBandScatter` splits each voxel segment's extinction $kappa_e = kappa_{a,b} + sigma_{s,	ext{tr}}$ into absorbed ($rac{kappa_{a,b}}{kappa_e}Delta_{	ext{ext}} 	o 	ext{zone } z$) and out-scattered ($rac{sigma_{s,	ext{tr}}}{kappa_e}Delta_{	ext{ext}} 	o 	ext{bandScat}[b]$). Pure scattering ($kappa_a = 0$) deposits strictly `0.0` energy into gas zones; telescoping `surfTerm + sum(zoneAbs) + scat + amb + residual == 1.0` holds to `1.110e-15` (f64) / `9.992e-16` (f32). In the direct-exchange closure, out-scattered direct energy enters the non-surface balance term `saPlusScat` (leaving diffuse redistribution to transport-corrected flux-limited P1 diffusion with $eta_{	ext{tr}} = kappa_a + (1-g)sigma_s$).
4. **Zero-Overhead Gray/Diffuse Backward Compatibility (Slices 1–29 Bit-Identity):**
   - *Fix:* Default `wsgg.nAbsBands = 0`, `patch.specularReflectivity = T(0)`, `pm.scatteringSigma = T(0)`, `pm.asymmetryG = T(0)`. When all are zero, `refreshDynamicRadiativeEnclosure` and `applyMonolithicThermalPcg` execute the exact existing Slice 28/29 code paths with zero extra allocations and bit-identical hashes.
5. **Zero Steady-State Allocations & Parallel Determinism (`view_factors.nim`, `multiphysics_world.nim`):**
   - *Fix:* Pre-allocate per-band flat buffers on `DynamicRadiativeEnclosure[T]` and `MultiPhysicsCoupler[T]` only when `wsgg.nAbsBands > 0` or any `rhoS > 0`. Keep per-ray DDA state on stack (`array[MaxWsggBands, array[MaxParticipatingZones, float64]]`). Trace patches in parallel with `ForkJoinPool.parallelFor(n, 1, ...)` writing strictly to disjoint patch rows `i`.

---

## 3. Frozen Module-by-Module API Specification (Build Slice 30)

### 3.1 `src/nim_physics/fluid/rheology.nim` (Cartograph `universal-rheology3d-nim` `v1.10.0 -> v1.11.0`)
- **Constants & Types:**
  - `MaxWsggBands* = 5`, `PerfectMirrorEps* = 1e-12`
  - `WsggPresetKind* = enum wpkGrayExact, wpkSmithCO2, wpkSmithH2ODilute, wpkSmithH2O1Atm, wpkSmithRatio1, wpkSmithRatio2`
  - `WsggModel*[T: SomeFloat]` (`nAbsBands: int`, `kBand: array[MaxWsggBands, T]`, `bPoly: array[MaxWsggBands, array[4, float64]]`, `tMin, tMax: float64`, `pWcDefault: T`)
  - Backward-compatible defaulted fields on `ParticipatingMediaDef[T]`: `scatteringSigma*: T = T(0)`, `asymmetryG*: T = T(0)`, `wsgg*: WsggModel[T]`
- **WSGGM Procs:**
  - `initWsggPreset*[T: SomeFloat](kind: WsggPresetKind; pWc: T = T(0.3); grayKappa: T = T(1.0)): WsggModel[T]`
  - `initWsggSmithInterpolated*[T: SomeFloat](pH2O, pCO2: T): WsggModel[T]` (piecewise-linear in $RR = P_w / (P_w + P_c) in [0, 1]$ across CO2 / Ratio1 / Ratio2 / H2O)
  - `evalWsggWeights*[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggBands, float64]`
  - `evalWsggWeightDeriv*[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggBands, float64]`
  - `evalWsggTotalEmissivity*[T: SomeFloat](m: WsggModel[T]; tempK, pWcL: float64): float64`
  - `evalWsggEdgeLinearization*[T: SomeFloat](m: WsggModel[T]; wBands: array[MaxWsggBands, float64]; tA, tB: float64; nonMonoHits: var int): tuple[gEff, flux: float64]`
  - `evalWsggFluxLimitedP1Edge*[T: SomeFloat](m: WsggModel[T]; pWcI, pWcJ, sigTrI, sigTrJ, tI, tJ, vi, vj, wKernelGeom: float64; fluxLimited: bool; nonMonoHits: var int): tuple[gEff, flux: float64]`
- **Anisotropic Scattering & Specular–Diffuse Exchange Procs:**
  - `evalDeltaEddington*[T: SomeFloat](kappaA, sigmaS, g: T): tuple[kappaA, sigmaStar, gStar, betaTr: T]`
  - `evalTransportBeta*[T: SomeFloat](kappaA, sigmaS, g: T): T`
  - `projectSpecularWeightedSinkhornZeroAlloc*[T: SomeFloat](...)`
  - `buildSpecularHottelExchangeZeroAlloc*[T: SomeFloat](...)` (with perfect-mirror masking & `outSelf` self-absorption output)

### 3.2 `src/nim_physics/fluid/view_factors.nim` (Cartograph `universal-view-factor3d-nim` `v1.1.0 -> v1.2.0`)
- **Backward-Compatible Field Additions:**
  - `RadiativePatch[T]`: add `specularReflectivity*: T = T(0)` (diffuse reflectivity is $ho_d = max(0, 1 - arepsilon - ho_s)$).
  - `VoxelMediaGrid[T]`: add `sigmaScat*: seq[T]` (transport scattering $sigma_{s,	ext{tr}} = (1-g)sigma_s$; empty means 0).
  - `DynamicRadiativeEnclosure[T]`: add `wsgg*: WsggModel[T]`, `specularWeightCut*: float64 = 1e-13`, `maxSpecularBounces*: int = 10000`, per-band flat buffers `wMatBands*, wAmbBands*, outSGBands*, outGGBands*, outGABands*, selfAbsBands*: seq[T]` (allocated only when `wsgg.nAbsBands > 0` or any `specularReflectivity > 0`).
- **New Procs:**
  - `ddaAccumulateRayMultiBandScatter*[T: SomeFloat](...)` (zero-alloc single-pass multi-band 3D DDA with exact absorption/out-scattering split).
  - `enclosureHasSpecular*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool`
  - `enclosureIsMultiBand*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool`
  - Extend `refreshDynamicRadiativeEnclosure` to dispatch to the deterministic parallel specular/multi-band path when `enclosureIsMultiBand(enc) or enclosureHasSpecular(enc)`, keeping the Slice 27/28 gray-diffuse path bit-identical when both are false.

### 3.3 `src/nim_physics/fluid/fluid_coupling.nim` & `src/nim_physics/fluid/multiphysics_world.nim` (Cartograph `universal-fluid-coupling3d-nim` `v1.12.0 -> v1.13.0`)
- **`SolidRadiativeEdge[T]`:** add `wBand*: array[MaxWsggBands, T]` (used when `c.radWsgg.nAbsBands > 0`; `wRad` unchanged for gray fast path).
- **`MultiPhysicsCoupler[T]`:** add `radWsgg*: WsggModel[T]`, per-band flat buffers `fluidRadWallBandW*, fluidRadGGBand*, fluidRadAmbBandW*, solidRadAmbBandW*`, and telemetry `lastPicardNonMonoHits*: int`.
- **`p1BetaOf`:** when `pm.extinctionBeta <= T(0)` and `(pm.absorptionKappa > T(0) or pm.scatteringSigma > T(0))`, compute `evalTransportBeta(pm.absorptionKappa, pm.scatteringSigma, pm.asymmetryG)`.
- **Monolithic Thermal PCG:** when `c.radWsgg.nAbsBands > 0`, assemble solid–solid, fluid–wall, fluid–fluid (Hottel + flux-limited P1), and ambient radiative edges via `evalWsggEdgeLinearization` / `evalWsggFluxLimitedP1Edge` in `float64` accumulation, collapsing all $J+1$ bands into ONE `dtG >= 0` and ONE antisymmetric flux per edge.

---

## 4. Empirical Verification Results (`vault/prototypes/cycle118_slice30_preflight.nim`)

Compiled and executed across all 4 build configurations (`--mm:arc` SSE2, `--mm:arc -march=native` AVX2, `--mm:orc` SSE2, `--mm:orc -march=native` AVX2; all `-d:release -d:nimAllocStats --threads:on --passC:"-ffp-contract=off"`) on a 6-patch asymmetric specular–diffuse cube **containing a perfect mirror wall** ($ho_s = [0.2, 0.1, 0.8, 0.5, 1.0, 0.4]$), 2-zone participating voxel grid (`wpkSmithH2O1Atm`, $P_{wc} = 0.3	ext{ atm}$, anisotropic forward scattering $g = 0.8$), and 8-node coupled thermal PCG under forced non-monotone band-$k=3$ stress ($2340..2390	ext{ K}$):

| Metric | `float64` | `float32` | Gate / Status |
|---|---|---|---|
| Delta-Eddington identity $|kappa_a + (1-g^*)sigma_s^* - eta_{	ext{tr}}|$ | `0.000e+00` | `1.192e-07` | Exact |
| Multi-band DDA + specular chain telescoping error | `1.110e-15` | `9.992e-16` | `< 1e-14` |
| Weighted Sinkhorn–Knopp closure error (incl. perfect mirror) | `4.108e-14` | `4.652e-14` | `< 1e-12` |
| Isothermal Hottel–Gebhart balance residual (all 4 bands) | `3.822e-14` | `4.298e-14` | **10+ orders better than Note 118** |
| Cholesky SPD on all 4 bands (perfect mirror masked) | `true` | `true` | Exact |
| Coupled thermal PCG SPD on every Picard iterate | `true` (`nonMono=1319`) | `true` (`nonMono=1319`) | Exact |
| Max per-step `relFirstLaw` (10 steady-state steps) | `3.756e-16` | `3.756e-16` | `< 1e-14` |
| Isothermal `1500 K` max $|Delta T|$ | `0.000e+00` | `0.000e+00` | Exact |
| Steady-state heap allocations (`-d:nimAllocStats`, ARC & ORC) | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` | Zero-alloc |
| Parallel determinism (`S == T1 == T4 == T8`) | `0x3a5b2d568739d7ef` | `0xdcd5d38d0a32701e` | Bitwise-exact |
| Cross-MM / Cross-ISA MD5 (`ARC/ORC × SSE2/AVX2`) | `e5174a694983064f0a8b3f78460647b9` (all 4 identical) | same | Bitwise-exact |

---

## 5. Frozen Build Slice 30 Test Plan (`tests/test_slice30.nim`)

1. **`WSGG-1`:** All 5 Smith (1982) presets satisfy $a_k ge 0$, $|sum_{k=0}^3 a_k - 1| le 10^{-15}$ over $[300, 3000]	ext{ K}$; piecewise-linear $RR$ interpolation matches endpoints.
2. **`WSGG-2`:** 4-band 1D slab Hottel–Gebhart matches closed-form analytical to `< 1e-14` (f64) / `< 1e-6` (f32); `wpkGrayExact` reproduces Slice 28 gray enclosure to machine epsilon.
3. **`WSGG-3`:** Positive-Majorant SPD Picard under non-monotone band-$k=3$ stress (`wpkSmithH2O1Atm @ 2340..2390 K`) triggers `nonMonoHits > 0`, preserves strict SPD, achieves `relFirstLaw < 1e-14` (f64) / `< 1e-6` (f32), and `0.0` isothermal drift.
4. **`WSGG-4`:** Single-pass multi-band 3D DDA matches $J$ independent gray DDA passes with `maxTele < 1e-14` and `(0, 0)` steady-state allocs.
5. **`SPEC-1`:** $ho_s = 0$ reproduces diffuse view factors; mirror-sidewall box matches attenuated image method within QMC tolerance (`< 5e-4`).
6. **`SPEC-2`:** Weighted Sinkhorn–Knopp achieves exact reciprocity and weighted closure `< 1e-12`, and isothermal Hottel–Gebhart balance `< 1e-12` even with an active perfect mirror ($ho_s = 1, arepsilon = ho_d = 0$) cleanly masked out.
7. **`SCAT-1`:** Delta-Eddington identity `< 1e-15` (f64) / `< 1e-6` (f32); transport-corrected P1 slab matches closed form and $g 	o 1$ transparent limit; pure scattering ($kappa_a = 0, sigma_s > 0$) deposits strictly `0.0` gas heating in DDA.
8. **`COUPLED-1 / ALLOC-1 / DET-1 / REG-1`:** End-to-end coupled WSGGM + specular–diffuse + anisotropic scattering monolithic thermal PCG achieves `relFirstLaw < 1e-13`, exact `0.0` isothermal equilibrium, `(0, 0)` steady-state allocs (ARC & ORC), bitwise-exact `S == T1 == T4 == T8 == ARC == ORC == AVX2`, and 100% pass across all 30 existing `nimble test` suites.

---

## 6. Cartograph Audit & Upgrade Plan for Cycle 119

- **Searched `.cartograph/library/`** across all `widget.json` files for `radiat|spectral|wsggm|scatter|henyey|specular|bvh|view_factor|thermal|optic|phase|band|emissiv`: no standalone WSGGM, specular-exchange, or anisotropic-scattering Nim widget exists; `.cartograph/departments/` has only `woodworking`.
- **Upgrades to validate & check in during Build Slice 30 (Cycle 119) — zero production deploys/releases/merges:**
  1. `universal-rheology3d-nim` (`v1.10.0 -> v1.11.0`): WSGGM presets & interpolation, Positive-Majorant edge linearization & flux-limited multi-band P1, Delta-Eddington / transport $eta_{	ext{tr}}$, weighted Sinkhorn–Knopp & perfect-mirror-masked specular Hottel–Gebhart Cholesky.
  2. `universal-view-factor3d-nim` (`v1.1.0 -> v1.2.0`): per-patch `specularReflectivity`, `VoxelMediaGrid.sigmaScat`, `ddaAccumulateRayMultiBandScatter`, deterministic specular chain tracer + multi-band enclosure refresh.
  3. `universal-fluid-coupling3d-nim` (`v1.12.0 -> v1.13.0`): multi-band `SolidRadiativeEdge.wBand`, multi-band coupler buffers, and Positive-Majorant multi-band monolithic thermal PCG assembly.
  4. `universal-pbf-fluid3d-nim` (`v1.12.0`): confirmed no API change required (uses `ParticipatingMediaDef` fields from `rheology`).
