# Note 131 — Cycle 130 (Slot 2): Build Slice 33 Pre-Flight Spec Freeze & Combined Live Prototype

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 130 (Slot 2 — Build Slice 33 Pre-Flight Spec Freeze)  
**Target Build Slice:** Build Slice 33 (Cycle 131, Slot 3)  
**Synthesizes:** Note 129 (Cycle 128: Cavitation Erosion Pit-Damage Accumulation & Far-Field Monopole Acoustic Probes) + Note 130 (Cycle 129: Anisotropic Rough-Specular Microfacets & Grazing Fresnel Radiative Enclosures)  
**Live Prototype:** `vault/prototypes/cycle130_slice33_preflight.nim` (compiles & runs directly against live `src/nim_physics`: `math/{vec3,quat,transform}`, `determinism`, `parallel/pool`, `fluid/rheology`, `fluid/view_factors`, and Cartograph `cg/universal_onb3d_nim/src/onb3d_lib`)

---

## 1. Executive Summary & Live Codebase Audit

This pre-flight freezes the exact module APIs, numerical invariant test gates, Cartograph widget upgrade & extraction plan, and live-code integration traps for **Build Slice 33**, unifying:
1. **Part A — Cavitation Erosion & Far-Field Monopole Acoustic Probes:** Substep-resolved Keller–Miksis monopole telemetry inside `stepBubbleAdaptiveRk4` (`acImpulseSigned`, `eAcousticRaw`, `eAcousticCapped`, `sPeakPos`, `tPeakRel`, `rMax`), zero-alloc retarded-time linear-hat ISO 18405 hydrophone probes (`AcousticProbe3D[T]`), Schenke-conservative solid-angle projection across dynamic **and** static/kinematic rigid, soft, and articulated boundaries, and exact work-conserving Franc 2-stage incubation/erosion accumulation (`CavitationErosionDef[T]`, `CavitationErosionState[T]`).
2. **Part B — Anisotropic Rough-Specular Fresnel Microfacet Radiative Enclosures:** Pole-safe anisotropic $(\alpha_x, \alpha_y)$ GGX & Beckmann Heitz (2016) multiple-scattering micro-walk with Dupuy–Benyoub (2023) spherical-cap GGX VNDF, overflow-free unpolarized physical Fresnel (`fmkConstant`, `fmkDielectric`, `fmkConductor`, `fmkSchlick`), patch-anchored rigid-body-covariant tangent frames across all 4 `RadiativePatchKind` variants, and Kirchhoff-weighted emission feeding directly into Slice 30's unmodified `projectSpecularWeightedSinkhornZeroAlloc` and `buildSpecularHottelExchangeZeroAlloc` — now verified live with **participating WSGGM + soot media** and **mixed Constant/Fresnel enclosures**.

### 11 Live-Code & Combined Prototype Integration Traps Caught & Resolved

| # | Trap Caught in Live Audit / Prototype | Resolution Frozen for Build Slice 33 |
| :-: | :--- | :--- |
| **1** | **`pbf_solver.nim` Morton Z-Order Permutation & Lazy Allocation (L1823–1824):** `sortParticlesMorton` permutes `cavAcImpulse` and `cavEAvail` via `permuteSlice31` with pre-allocated `mortonTmp*` scratch buffers. New per-particle acoustic arrays would be scrambled by Morton sorting or trigger per-step allocations. | Lazily allocate `cavAcImpulseSigned`, `cavEAcoustic`, `cavSPeak`, `cavTPeakRel` (and matching `mortonTmp*` buffers) only when `hasActiveCavitation()` is true. Wire them into `addParticle`, `addParticles`, `initCavitation`, and `sortParticlesMorton`. Keep `len == 0` when cavitation is disabled for 100% Slice 1–32 bit-exact regression. |
| **2** | **`multiphysics_world.nim` Positive-Only Skip Causes Acoustic DC Ramp (L6584, L6689):** `applyCoupledCavitationImpulse` skips particles with `cavAcImpulse[i] <= 0` and zeroes `cavAcImpulse[i]` at the end. Skipping negative expansion/rebound phases (`cavAcImpulseSigned[i] < 0`) breaks telescoping and creates a spurious acoustic DC ramp. | Run `depositCavitationAcousticProbes` as a dedicated pass over all particles with `cavAcImpulseSigned[i] != 0 or cavEAcoustic[i] > 0 or cavSPeak[i] > 0` **before** clearing the per-substep cavitation telemetry arrays, then zero all 6 per-substep arrays cleanly. |
| **3** | **`multiphysics_world.nim` Static/Kinematic Rigid Wall Blind Spot & Missing `dbNormal` (L6601, L210):** `applyCoupledCavitationImpulse` skips `c.rViews[own].isDyn == false`, blinding erosion on stationary pump casings/Venturi throats. Moreover, `MultiPhysicsCoupler` stores `dbPos`/`dbPsi` without per-sample `dbNormal`. | Run `applyCavitationErosion` over **all** boundary samples (dynamic, static, and kinematic rigid bodies, soft bodies, articulated links) without applying velocity impulses to static walls. Use Schenke-conservative solid-angle weights $\omega_b = A_b / (4\pi r_{\text{eff}}^2)$ (with $A_b = \psi_b^{2/3}$, using exact triangle normal $\cos\theta^+$ for `MpKindSoft`) capped by `scale = min(1.0, 1.0 / omegaTot)` so $\sum \phi_b \le 1$ unconditionally. |
| **4** | **Monotonic Simulation Clock Across Multi-Substep `stepMultiPhysicsImpl`:** Acoustic probe arrival times $t_{\text{arr}} = t_n + \tau_{\text{peak},i} + r/c_l$ require a monotonic clock across internal fluid substeps and across successive `stepMultiPhysics` calls. | Add `simTime*: float64` to `MultiPhysicsCoupler[T]` (initialized to `0.0`, advanced by `float64(subDt)` after each substep) and pass `c.simTime + float64(f.cavTPeakRel[i])` as `tEmit` to `depositMonopoleEvent`. |
| **5** | **`view_factors.nim` `enclosureHasSpecular` Misses Fresnel Patches with `specularReflectivity == 0`:** Currently `enclosureHasSpecular` only checks `specularReflectivity > T(0)`, which would silently route a Fresnel enclosure (`fresnelKind != fmkConstant`, default `specularReflectivity == 0`) onto the Lambertian Slice 27 path. | Update `enclosureHasSpecular(enc)` to return `true` when any patch has `specularReflectivity > T(0)` **or** `fresnelKind != fmkConstant`. |
| **6** | **Participating WSGGM + Soot + Fresnel Kirchhoff Scaling (Caught & Verified Live):** With Kirchhoff emission weight $w_0 = 1 - f_{\text{walk},0}$, initial `bandTrans[b] = w0` yields $\sum_j \tilde{S}_{ij} + \tilde{S}_{g,i} + \tilde{S}_{\text{scat},i} + \tilde{S}_{a,i} = A_i \bar{c}_i$. Feeding unnormalized $\tilde{S}$ directly into `projectSpecularWeightedSinkhornZeroAlloc` breaks closure. | Accumulate $\bar{c}_i = \frac{1}{N}\sum_r w_{0,r}$ in pre-allocated `cEffBuf[i]` during parallel tracing. In a deterministic single-threaded post-pass (only when `hasFresnel` is true), divide `rawSsBands[b,i,j]` by `cEff[i] * cEff[j]` and divide `rawSgBands`, `rawScatBands`, `rawSaBands` by `cEff[i]`, then pass `rhoSBuf[i] = 1 - cEff[i]` directly into the **unmodified** Sinkhorn & Hottel–Gebhart solvers (`maxWce = 4.041e-14`, `maxIsoQ = 1.439e-09 W`, `maxTele = 5.551e-16`). When `hasFresnel == false`, run the untouched Slice 30/32 path for 100% bit-exact regression. |
| **7** | **Mixed `fmkConstant` + Fresnel Enclosure `epsBar` Semantics (Caught Live):** In Slice 30/32, `fmkConstant` `patch.emissivity` is already total hemispherical emissivity ($\varepsilon_i \le 1 - \rho_{s,i}$), whereas on Fresnel patches `patch.emissivity` is substrate emissivity $\varepsilon_{\text{sub},i} \in [0, 1]$ giving $\bar{\varepsilon}_i = \varepsilon_{\text{sub},i} \bar{c}_i$. Multiplying `eps * cEff` on a `fmkConstant` specular mirror in a mixed enclosure would under-emit. | Set `epsBuf[i] = if p.fresnelKind == fmkConstant: min(p.emissivity, cEff[i]) else: clamp(p.emissivity, T(0), T(1)) * cEff[i]`. Preserves exact isothermal zero-flux equilibrium in mixed enclosures. |
| **8** | **Patch-Anchored Tangent Frames Across All 4 `RadiativePatchKind` Variants:** `rpkQuad`/`rpkDisc`/`rpkSphere` rotate via `worldXform.rotation`, whereas deformable `rpkTriangle` patches move via world vertices `(v0, v1, v2)` without `worldXform.rotation`. | Define `patchAnchoredFrame(p, nrm)`: for `rpkQuad`/`rpkDisc`/`rpkSphere`, rotate `p.tangentLocal` (default `(1,0,0)`, pole fallback `(0,1,0)`) by `p.worldXform.rotation` + optional `anisoAngle`; for `rpkTriangle`, anchor to `v1 - v0` (fallback `v2 - v0`), projected orthogonal to `nrm` (Duff ONB fallback only if degenerate). Yields `rot37Diff = 1.665e-16`. |
| **9** | **`specularRoughnessY` Backward-Compatibility Sentinel:** Existing Slice 32 tests only set `specularRoughness`. | Default `specularRoughnessY*: T = T(0)` means isotropic (`alphaY = alphaX = specularRoughness`). When `specularRoughnessY > T(0)`, use `(max(1e-4, specularRoughness), max(1e-4, specularRoughnessY))`. |
| **10** | **Heitz Micro-Walk Downward-Ray Escape Bug (Caught Live in Prototype):** On bounce 1 (`wr.z < 0`, `c = 1.0`), checking downward escape `u < pow(c, lam)` evaluates `u < 1.0` (always true!), short-circuiting the walk with `fWeight = 1.0` (`cEff = 0.0`). | Downward rays inside the microsurface (`wr.z < 0`) **never** escape; they always advance to `c = c * pow(u, 1/lam)`. Only upward rays (`wr.z > 0`) test escape probability `G1 = pow(1 - c, lam)`. |
| **11** | **Multi-Step Collapse `eAvail` False Clipping (Caught Live in Prototype):** Defining per-macro-step `eAvail` with `rMax^3 - rMin^3` caused `3.908e-02` (3.9%) $\Delta t$-error when a macro-step boundary landed just before the microsecond rebound (where `rMax` of that sub-interval was smaller than $R_0$). | Use the collapse reservoir `rPeak = max(r0, rMax)`, `eAvail = (4*pi/3) * max(0, pInf - pV) * max(0, rPeak^3 - rMin^3)`. Immediately cut $8\times \Delta t$ `E_ac` relative error from `3.908e-02` to **`8.202e-10`** (10 significant digits)! |

---

## 2. Cartograph Registry Audit & Upgrade / Extraction Plan

Audited `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/universal/` via `rg -l -i "acoustic|hydrophone|cavitation|erosion|fresnel|microfacet|anisotropic"`:
- Existing matches: `universal-rheology3d-nim` (v1.13.0), `universal-view-factor3d-nim` (v1.3.0), `universal-pbf-fluid3d-nim` (v1.14.0), `universal-fluid-coupling3d-nim` (v1.15.0).
- **Zero existing acoustic probe / hydrophone widgets** in `.cartograph/library/` $\implies$ clean new atomic extraction!

| Widget ID | Action | Version Bump | Scope in Build Slice 33 |
| :--- | :---: | :---: | :--- |
| `universal-rheology3d-nim` | Upgrade | `v1.13.0 -> v1.14.0` | Extended `BubbleStepResult[T]` (`rMax`, `acImpulseSigned`, `eAcousticRaw`, `eAcousticCapped`, `sPeakPos`, `tPeakRel` with Trap 11 `max(r0, rMax)` reservoir) + `CavitationErosionDef[T]`, `CavitationErosionState[T]`, `accumulateCavitationErosion`. |
| `universal-acoustic-probe3d-nim` | **New Extract** | `v1.0.0` | Atomic, generic `T: SomeFloat` 3D retarded-time monopole acoustic probe (`AcousticProbe3D[T]`, `AcousticProbeMetrics`, `initAcousticProbe3D`, `depositMonopoleEvent`, `computeProbeMetrics`, `advanceProbeWindow`) with power-of-2 ring buffer, linear hat-kernel deposition, horizon-overflow guard, ISO 18405 SPL/SEL, zero steady-state allocations. |
| `universal-view-factor3d-nim` | Upgrade | `v1.3.0 -> v1.4.0` | `FresnelModelKind`, `evalFresnelF64`, pole-safe anisotropic `(alphaX, alphaY)` GGX & Beckmann Heitz micro-walk with multiplicative Fresnel survival, `patchAnchoredFrame`, Kirchhoff `w0 = 1 - fWalk0` + `cEff` normalization (Traps 5–10). |
| `universal-pbf-fluid3d-nim` | Upgrade | `v1.14.0 -> v1.15.0` | Lazy per-particle `cavAcImpulseSigned`, `cavEAcoustic`, `cavSPeak`, `cavTPeakRel` + Morton `mortonTmp*` permutation (Trap 1). |
| `universal-fluid-coupling3d-nim` | Upgrade | `v1.15.0 -> v1.16.0` | Schenke-conservative solid-angle erosion projection over dynamic + static/kinematic rigid, soft, and articulated boundaries + monotonic `simTime` + `depositCavitationAcousticProbes` (Traps 2–4). |

*(All existing `cg/` widgets including `universal_onb3d_nim` remain reused as-is; zero files inside `.cartograph/library/` are ever edited directly.)*

---

## 3. Frozen Build Slice 33 Module APIs

### 3.1 `src/nim_physics/fluid/rheology.nim` (+ `universal-rheology3d-nim` v1.14.0)
- **Additive fields on `BubbleStepResult[T]`:** `rMax*: T`, `acImpulseSigned*: T`, `eAcousticRaw*: T`, `eAcousticCapped*: T`, `sPeakPos*: T`, `tPeakRel*: T`.
- **New erosion types & proc:**
  - `CavitationErosionDef*[T: SomeFloat]`: `enabled*: bool`, `pThreshold*: T`, `eIncubation*: T`, `uErosion*: T`, `etaFocus*: T`, plus `defaultCavitationErosionSteel*[T]()`.
  - `CavitationErosionState*[T: SomeFloat]`: `eMatTotal*: T`, `incubationDamage*: T`, `erodedVolume*: T`, `pitCount*: int64`.
  - `func accumulateCavitationErosion*[T: SomeFloat](def: CavitationErosionDef[T]; st: var CavitationErosionState[T]; eFocused, pPeakLocal: T)`.

### 3.2 `src/nim_physics/fluid/acoustic_probes.nim` (re-exported / backed by `cg/universal_acoustic_probe3d_nim` v1.0.0)
- `AcousticProbe3D*[T: SomeFloat]`, `AcousticProbeMetrics*`
- `proc initAcousticProbe3D*[T: SomeFloat](pos: Vec3[T]; dtBin: float64; capPow2: int; rMin = 0.005; pRef = 1e-6): AcousticProbe3D[T]`
- `proc depositMonopoleEvent*[T: SomeFloat](pr: var AcousticProbe3D[T]; srcPos: Vec3[T]; tEmit, cSound, rhoL, acImpulseSigned, eAcoustic, sPeakPos: float64)`
- `func computeProbeMetrics*[T: SomeFloat](pr: AcousticProbe3D[T]; nBins: int): AcousticProbeMetrics`
- `proc resetAcousticProbe*[T: SomeFloat](pr: var AcousticProbe3D[T]; newBaseBin: int64 = 0)`

### 3.3 `src/nim_physics/fluid/pbf_solver.nim` & `multiphysics_world.nim`
- `PbfFluidSystem[T]`: lazy `cavAcImpulseSigned*`, `cavEAcoustic*`, `cavSPeak*`, `cavTPeakRel*` + matching `mortonTmp*` scratch arrays.
- `SolidThermalState[T]`: additive `cavErosionDef*: CavitationErosionDef[T]`, `cavErosion*: CavitationErosionState[T]`.
- `MultiPhysicsCoupler[T]`: additive `simTime*: float64`, `acousticProbes*: seq[AcousticProbe3D[T]]`, `addAcousticProbe*`, `depositCavitationAcousticProbes*`, `applyCavitationErosion*` (including static/kinematic rigid bodies!).

### 3.4 `src/nim_physics/fluid/view_factors.nim` (+ `universal-view-factor3d-nim` v1.4.0)
- `FresnelModelKind* = enum fmkConstant, fmkDielectric, fmkConductor, fmkSchlick`
- Additive fields on `RadiativePatch[T]`:
  - `specularRoughnessY*: T` (`<= 0` = isotropic fallback `alphaY = alphaX`)
  - `tangentLocal*: Vec3[T]` (zero vector = default `(1, 0, 0)`)
  - `anisoAngle*: T` (in-plane brush angle [rad], default `0`)
  - `fresnelKind*: FresnelModelKind = fmkConstant`
  - `fresnelEta*: T = T(1)` (real refractive index $n$)
  - `fresnelK*: T = T(0)` (extinction coefficient $k$ for `fmkConductor`)
- Additive buffer on `DynamicRadiativeEnclosure[T]`: `cEffBuf*: seq[T]` (pre-allocated once on first Fresnel refresh).
- Pure exports: `evalFresnelF64*`, `sampleAnisoFresnelMicroWalkLocal*`, `patchAnchoredFrame*`.

---

## 4. Live Pre-Flight Prototype Verification Results

Executed `vault/prototypes/cycle130_slice33_preflight.nim` under `nim 2.4.4` (`-d:release --threads:on --passC:"-ffp-contract=off"`) across `ARC SSE2`, `ARC AVX2 (-march=native)`, and `ORC SSE2`:

| Gate | Live Measured Result | Status |
| :--- | :--- | :---: |
| `CAV-AC-1` (8× $\Delta t$ sweep, Keller–Miksis First-Law bound) | `E_ac = 4.386184e-05 J` (`relErr = 8.202e-10`), `S_peak = 8.33141e+03 Pa*m` (`relErr = 7.600e-05`), `eAcousticCapped <= eAvail` | PASS |
| `ACO-1` (Retarded-time hydrophone $1/r$ & $-6.0206$ dB) | `pPeak ratio = 2.000000` (exact `2.0`), `dB drop = 6.0206 dB` (exact `6.0206 dB`) | PASS |
| `EROS-2` (Franc 2-stage work conservation & threshold immunity) | Below `pThreshold`: `pitCount = 0`; post-incubation: `D = 1.0000`, `V_eroded = 1.500000e-13 m^3`, `workErr = 8.674e-19 J` | PASS |
| `TRAP6/7 + COV-1` (Participating WSGGM + Soot + Mixed Constant/Fresnel Anisotropic Enclosure + $37^\circ$ 3D rotation) | `maxWce = 4.041e-14`, `maxIsoQ = 1.439e-09 W` (at 800 K, rel `~3e-14`), `maxTele = 5.551e-16`, `rot37Diff = 1.665e-16` | PASS |
| `DET-1` (Live `ForkJoinPool` `S == T4 == T8` & `ARC SSE2 == ARC AVX2 == ORC SSE2`) | Enclosure hash `0x8fc822ef2ee04a0a`; Combined f64+f32 hash **`0x0ba95df7ea8eaa2b`** identical across all 3 backends | PASS |
| `ALLOC-1` (Steady-state hot-loop allocations) | `deltaOccupiedMem = 0 B` | PASS |

---

## 5. Frozen Build Slice 33 Numerical Test Gates & Execution Checklist (Cycle 131, Slot 3)

Create `tests/test_slice33_cavitation_erosion_aniso_fresnel.nim` verifying both `float64` and `float32`:
1. **`CAV-AC-1`:** Keller–Miksis vs. Rayleigh–Plesset First-Law bound (`eAcousticCapped <= eAvail`) and $8\times \Delta t$-invariance (`relErr < 1e-4` f64 / `1e-3` f32).
2. **`CAV-AC-2`:** Signed monopole telescoping zero-DC-drift over multi-cycle oscillation (`< 1e-14` f64 / `< 1e-5` f32).
3. **`ACO-1`:** Retarded-time probe ToF delay ($\Delta r / c_l$), exact $1/r$ peak ratio, $-6.0206$ dB distance doubling, coherent $+6.0206$ dB vs. incoherent $+3.0103$ dB two-bubble gain, and horizon-overflow guard.
4. **`EROS-1`:** Schenke solid-angle conservation ($\sum \phi_b \le 1$ in closed cavity), static rigid wall erosion parity with dynamic walls, and zero velocity imparted to static walls.
5. **`EROS-2`:** Franc 2-stage incubation exact work conservation ($E_{\text{mat}} = D E_{\text{inc}} + U_{\text{eros}} V_{\text{eroded}}$), substep-split invariance, and elastic immunity below $p_{\text{th}}$.
6. **`FRES-1`:** Dielectric exact Walsh (1926)/Stern (1964) hemispherical reflectance (`<= 1e-12` f64), Schlick $(20 F_0 + 1)/21$, and conductor $k = 0$ exact continuity with dielectric (`<= 1e-14` f64) + grazing $\mu = 0$ finite `1.0`.
7. **`FRES-2`:** Anisotropic GGX & Beckmann 16:1 lobe stretching ($\sigma_y / \sigma_x > 10\times$) and zero cap hits.
8. **`FRES-3`:** Roughness cavity-trapping emissivity boost on steel ($\bar{\varepsilon}_{hh}(\alpha=0.5) > \bar{\varepsilon}_{hh}(0)$ by `> 35%`) and Kirchhoff reciprocity vs. naive Lambertian emission.
9. **`FRES-4`:** Participating WSGGM + soot + mixed `fmkConstant`/`fmkConductor`/`fmkDielectric`/`fmkSchlick` enclosure Weighted Sinkhorn–Knopp (`maxWce <= 1e-12` f64 / `1e-5` f32) and isothermal zero net flux (`maxIsoQ <= 1e-6 W` f64).
10. **`COV-1`:** Rigid-body $37^\circ$ 3D rotation invariance of anisotropic enclosure across all patch kinds (`max|W_rot - W_id| <= 1e-13` f64 / `1e-5` f32).
11. **`REG-1 / ALLOC-1 / DET-1`:** Full `nimble test` (all 34 suites) passing; bitwise Slice 30/32 regression when new fields are default; `(0, 0)` steady-state allocs; bitwise `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2`.

### Execution Order for Cycle 131 (Slot 3)
1. Re-verify Cartograph library (confirm no new duplicates), scaffold & validate `universal-acoustic-probe3d-nim` v1.0.0 (`cartograph create` -> implement -> `cartograph validate` -> `cartograph checkin`) and install into `cg/`.
2. Upgrade `src/nim_physics/fluid/rheology.nim` & `cg/universal_rheology3d_nim` (v1.14.0).
3. Upgrade `src/nim_physics/fluid/view_factors.nim` & `cg/universal_view_factor3d_nim` (v1.4.0).
4. Upgrade `src/nim_physics/fluid/pbf_solver.nim` & `cg/universal_pbf_fluid3d_nim` (v1.15.0).
5. Upgrade `src/nim_physics/fluid/multiphysics_world.nim` & `cg/universal_fluid_coupling3d_nim` (v1.16.0).
6. Implement `tests/test_slice33_cavitation_erosion_aniso_fresnel.nim`, run `nimble test` + cross-backend determinism check (`ARC SSE2 == ARC AVX2 == ORC SSE2`), validate & check in all 5 Cartograph widgets, write `vault/132-slice33-build-results.md`, and increment `cycle` & `builds_completed`.
