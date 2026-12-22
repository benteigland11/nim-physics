# Note 143 — Cycle 142 (Slot 2): Build Slice 36 Pre-Flight Spec Freeze & Live Combined Prototype

- **Cycle:** 142 (Slot 2 — Build Slice 36 Pre-Flight Spec Freeze)
- **Date:** 2026-12-22
- **Prototype:** `vault/prototypes/cycle142_slice36_preflight.nim` (imports live `src/nim_physics/{math/vec3,fluid/rheology,fluid/acoustic_probes,fluid/view_factors,parallel/pool,determinism}`)
- **Status:** Frozen and live-verified across `float64` & `float32`, `--mm:arc` (SSE2 & AVX2) & `--mm:orc` (SSE2), and parallel `S == T1 == T4 == T8`

---

## 1. Executive Summary & Live Codebase Audit

Build Slice 36 (Cycle 143, Slot 3) lands two coupled multiphysics vertical slices on top of Slice 35:
- **Part A — Multi-Frequency Broadband Acoustic Attenuation & ISO 18405 Spectral Hydrophone PSD** (Note 141): IEC 61260-1 / ISO 18405 decidecade/octave `AcousticBandBank[T]`, flat-SoA causal `AcousticBandVoxelCache[T]` ($c_{\text{arr},b} = \min(c_{\text{ph},b}, c_L)$), single-pass 3D Amanatides–Woo multi-band DDA, Blake (1986) broadband cavitation spectral weights, multi-band `AcousticProbe3D[T]` deposition, and zero-alloc radix-2 FFT + Welch Hann/Hamming/Blackman/Rect PSD & exact band-sum integration.
- **Part B — Dynamic Wall-Cake Spallation, Mechanical Shear Erosion & Thermal-Shock Delamination** (Note 142): zero-new-CSR local wall-shear estimator, 3-mode Partheniades (1965) / Kern–Seaton (1959) / combined flake spallation + Sluder/Lance mud-cracking + Loo & Bridgwater (1985) thermal-shock delamination ($\xi_{\text{th}} = G_{\text{th}}/G_c$) via exact affine exponential-Euler, and deterministic 2-pass parallel `applyWallSootSpallationSubstep` with `fvCap` capacity-limited `sootFv`/`partFv` re-entrainment, full-inertial-mass entrainment drag, and immediate thermal + radiative-optics restoration.

### 11 Live-Code Integration Traps Caught & Resolved

Auditing live `src/nim_physics/fluid/{rheology,acoustic_probes,pbf_solver,multiphysics_world,view_factors}.nim` and `cg/universal_acoustic_probe3d_nim/src/acoustic_probe3d_lib.nim` surfaced 11 real integration traps, all resolved and verified in `cycle142_slice36_preflight.nim`:

1. **Three `pbf_solver.nim` substep execution paths & thermal ordering:** `pbf_solver.nim` runs substeps along 3 separate paths (slab serial `7214..7220`, slab parallel `7397..7403`, and non-slab CSR `7648..7654`). `applyWallSootSpallationSubstep` MUST be wired into **all 3 paths** immediately after `applyWallSootBurnOffSubstep` and **before** `applyThermalImplicitPcg` so thinned `sbFoulVol` immediately restores fouled wall thermal conductance on the same substep.
2. **Pre-fouled walls + clean fluid lazy `sootFv`/`partFv` allocation:** In live `PbfFluidSystem[T]`, `sootFv` and `partFv` start at length `0`. If walls are pre-fouled (`sbFoulVol.len == ns`) with clean fluid, `applyWallSootSpallationSubstep` MUST lazily initialize `f.sootFv` (and `f.partFv` whenever `fineToPartFrac > 0` or `flakeToPartFrac > 0`) to `nf` zeros instead of silently returning early. Existing `mortonPermuteParticles` and `sbMortonPermute` already permute `sootFv`, `partFv`, and `sbFoulVol`.
3. **Live `pbf_solver.nim` `aPatch`, `pMass`, and `rheoMuEff` parity:** Patch area must match live `pbf_solver.nim:5668` (`aPatch = pow(max(sbPsi[b] / rho0, 1e-18), 2.0/3.0)`); fluid mass must use `pMass[i]` in multiphase vs `particleMass` in single-phase; and wall-shear $\tau_w = \mu_{\text{eff}} v_t / y_n$ must read `f.rheoMuEff[i]` when `f.rheoMuEff.len == nf` (capturing non-Newtonian & temperature-dependent viscosity), falling back to phase/config `rheology.viscosity`.
4. **Full pre-step inertial mass for multi-substep entrainment drag:** Using bare $m_i / (m_i + \Delta m_i)$ causes a `1.429e-02` multi-substep momentum error; using $m_{\text{old},i} = m_i + \rho_C V_i (f_{v,\text{soot},i} + f_{v,\text{part},i})$ drives `momConsErr` to `1.176e-16` (f64) / `1.786e-08` (f32).
5. **Optional `staticBoundaryTemp` when `enableThermalShock == false`:** Unlike `applyWallSootBurnOffSubstep` (which requires `staticBoundaryTemp.len == ns`), isothermal mechanical shear spallation must NOT gate on `staticBoundaryTemp` or `f.temp`. Only read temperatures when `spCfg.enableThermalShock and f.staticBoundaryTemp.len == ns and f.temp.len == nf`; otherwise `deltaTK = 0.0`.
6. **Self-contained `AcousticProbe3D[T]` v1.2.0 band fields & lifecycle:** Add `nBands`, `eSelBand: array[MaxAcousticBands, float64]`, `pPeakBand: array[MaxAcousticBands, float64]`, and `totalMultiBandDeposits: int64` directly onto `AcousticProbe3D[T]` (zero overhead when `nBands == 0`, 100% backward-compatible with Slice 33/35 callers), and clear all band fields inside `resetAcousticProbe` (plus expose `resetProbeBandTotals`).
7. **Deterministic Blake (1986) broadband cavitation spectral weights:** `depositCavitationAcousticProbes` distributes collapse energy across `c.acousticBandBank` via `c.acousticBandWeights` when user-supplied, otherwise via normalized Blake (1986) / Franc–Michel (2004) Minnaert-centered weights $w_b \propto \frac{(f_b/f_0)^2}{(1+(f_b/f_0)^2)^2}\Delta f_b$ with $\sum_b w_b = 1.0$ (`wSumErr = 1.110e-16` f64 / `0.000e+00` f32).
8. **Zero-alloc `MultiPhysicsCoupler` broadband scratch & multiphase `cloudCfg` resolution:** Store `acousticBandBank: AcousticBandBank[T]`, `acousticBandWeights: array[MaxAcousticBands, float64]`, and `acousticBandCache: AcousticBandVoxelCache[T]` on `MultiPhysicsCoupler[T]`. Resolve active `BubbleCloudAcousticsDef[T]` once per step (config or first enabled phase), call `precomputeAcousticBandCache` once after `rasterizeBubbleCloudToAcousticGrid`, and use stack-local `MultiBandPathResult` + `weights` per particle. Particles in phases with `bubbleCloudAcoustics.enabled == false` still deposit across all bands with unattenuated `ampTrans = 1.0, tauArr = r / cSound`.
9. **Cartograph widget isolation (zero widget-to-widget imports):** `universal-spectral-psd-nim` (NEW v1.0.0) and `universal-acoustic-probe3d-nim` (v1.2.0) must NEVER import each other. `universal-acoustic-probe3d-nim` exports zero-alloc `extractProbeWaveform(pr, startOffset, nSamples, dst)`, and `src/nim_physics/fluid/acoustic_probes.nim` composes both widgets cleanly.
10. **Exact `BubbleDispersionResult[T]` field names in live `rheology.nim:4531`:** Live fields are `cPhase: T`, `alphaAtt: T`, and `zProbe: T` (not `alphaNp` / `zAcoustic`). Always cast to `float64` before clamping `cArr = min(max(float64(d.cPhase), 1.0), cL)`.
11. **Solid column vs porous cake thickness in optical vs thermal coupling:** Thermal resistance (`evalFouledRobinWallConductance`) uses **porous cake thickness** $\delta_{\text{cake}} = V_{\text{solid}} / (A_{\text{patch}}(1 - \phi_s))$, whereas Beer–Lambert radiative optics (`syncWallSootFoulingToEnclosure` & `evalSootFouledOptics`) uses **solid carbon column thickness** $\delta_s = V_{\text{solid}} / A_{\text{patch}}$. Using $\delta_{\text{cake}}$ in optics inflates optical depth by $25\times$ at $\phi_s = 0.96$ and masks optical regeneration; using $\delta_s$ cleanly restores reflectance from `0.2207` to `0.5453` (`+147%`).

---

## 2. Frozen Module Layout & Generic `T: SomeFloat` API Spec

### 2.1 NEW Cartograph Widget: `universal-spectral-psd-nim` (v1.0.0) -> `src/nim_physics/fluid/spectral_psd.nim` (re-exported by `acoustic_probes.nim`)
- `const MaxAcousticBands* = 24`
- `AcousticBandKind* = enum abkDecidecade, abkOctave`
- `AcousticBandBank*[T: SomeFloat]` (`kind, nBands, fCenterHz, fLowHz, fHighHz, omegaRad, bwHz`)
- `WindowKind* = enum wkRect, wkHann, wkHamming, wkBlackman`
- `SpectralPsdScratch*` (`nFft, log2N, winKind, s1, s2, enbwBins, window, cosTbl, sinTbl, bitRev, reBuf, imBuf, psd, esd`)
- `BandSpectralSummary*` (`nBands, dfHz, enbwHz, msTimeWeighted, msPsdTotal, msInBands, msOutOfBand, bandMs, bandSplDb, bandPsdDb, bandBinCount`)
- `initAcousticBandBank*[T: SomeFloat](kind: AcousticBandKind; mStart, nBands: int; fRefHz = 1000.0): AcousticBandBank[T]`
- `evalCavitationBandWeights*[T: SomeFloat](bank: AcousticBandBank[T]; r0Bubble, p0Pa, rhoL, gammaG: float64; weights: var array[MaxAcousticBands, float64])`
- `initSpectralPsdScratch*(nFftPow2: int; winKind: WindowKind = wkHann): SpectralPsdScratch`
- `fftRadix2InPlace*(sc: var SpectralPsdScratch)`
- `computeWelchPsd*[T: SomeFloat](samples: openArray[float64]; dtBin, pRef: float64; bank: AcousticBandBank[T]; sc: var SpectralPsdScratch; summary: var BandSpectralSummary; hopSamples: int = 0)`

### 2.2 `universal-acoustic-probe3d-nim` (v1.1.0 -> v1.2.0) + `src/nim_physics/fluid/acoustic_probes.nim`
- Add `MaxAcousticProbeBands* = 24` and zero-alloc band fields on `AcousticProbe3D[T]`: `nBands*: int`, `eSelBand*: array[MaxAcousticProbeBands, float64]`, `pPeakBand*: array[MaxAcousticProbeBands, float64]`, `totalMultiBandDeposits*: int64`.
- `depositMultiBandMonopoleEvent*[T: SomeFloat](pr: var AcousticProbe3D[T]; srcPos: AcousticVec3[T]; tEmit: float64; nBands: int; tauArr, ampTrans, zProbe, bandWeights: openArray[float64]; acImpulseSigned, eAcoustic, sPeakPos: float64)` (+ `Vec3[T]` overload in `acoustic_probes.nim`).
- `extractProbeWaveform*[T: SomeFloat](pr: AcousticProbe3D[T]; startOffset, nSamples: int; dst: var openArray[float64])`
- `computeProbeBandSelDb*[T: SomeFloat](pr: AcousticProbe3D[T]; bandIdx: int): float64`
- `resetProbeBandTotals*[T: SomeFloat](pr: var AcousticProbe3D[T])` (also called by `resetAcousticProbe`).
- Glue in `src/nim_physics/fluid/acoustic_probes.nim`: re-export `spectral_psd_lib` + `computeProbeWelchPsd`.

### 2.3 `universal-rheology3d-nim` (v1.16.0 -> v1.17.0) + `src/nim_physics/fluid/rheology.nim`
- `WallSootErosionMode* = enum wsePartheniades, wseKernSeaton, wseCombinedSpallation`
- `WallSootSpallationDef*[T: SomeFloat]` (24 fields, default disabled via `defaultWallSootSpallation*[T: SomeFloat](enabled = false)`)
- `WallSootSpallationStepResult* = object dvSoot*, dvPart*, dvTotal*, tauCritEff*, xiThermal*, deltaCake*: float64`
- `evalThermalShockRatio*[T: SomeFloat](cfg: WallSootSpallationDef[T]; deltaCake, deltaTK: float64): float64`
- `evalEffectiveCriticalShear*[T: SomeFloat](cfg: WallSootSpallationDef[T]; deltaCake, xiTh: float64): float64`
- `evalWallSootSpallationStep*[T: SomeFloat](cfg: WallSootSpallationDef[T]; vSolid, aPatch, tauW, deltaTK, dt: float64): WallSootSpallationStepResult`

### 2.4 `universal-pbf-fluid3d-nim` (v1.17.0 -> v1.18.0) + `src/nim_physics/fluid/pbf_solver.nim`
- Add `wallSootSpallation*: WallSootSpallationDef[T]` to `PbfConfig[T]` & `FluidPhaseDef[T]` (default disabled).
- Add lazy `PbfScratch[T]` buffers: `spallWallWsum*, spallWallTau*, spallWallTg*, spallWallDvSoot*, spallWallDvPart*, spallFluidPhi*: seq[float64]`.
- `hasActiveWallSootSpallation*[T: SomeFloat](f: PbfFluidSystem[T]): bool`
- `applyWallSootSpallationSubstep*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T; useSlab: bool; poolPtr: ptr ForkJoinPool = nil)` — wired into all 3 substep paths after `applyWallSootBurnOffSubstep` and before `applyThermalImplicitPcg`.

### 2.5 `universal-fluid-coupling3d-nim` (v1.18.0 -> v1.19.0) + `src/nim_physics/fluid/multiphysics_world.nim`
- `MultiBandPathResult*` & `AcousticBandVoxelCache*[T: SomeFloat]`
- `ensureAcousticBandVoxelCache*`, `precomputeAcousticBandCache*`, `ddaAcousticPathMultiBand*`
- On `MultiPhysicsCoupler[T]`: `acousticBandBank*: AcousticBandBank[T]`, `acousticBandWeights*: array[MaxAcousticBands, float64]`, `acousticBandCache*: AcousticBandVoxelCache[T]`, plus `setAcousticBandBank*`.
- `depositCavitationAcousticProbes`: automatically uses broadband multi-band DDA + `depositMultiBandMonopoleEvent` when `c.acousticBandBank.nBands > 0`, preserving 100% existing single-carrier behavior when `nBands == 0`.

---

## 3. Calibrated Numerical Invariant Test Matrix (Live Prototype Verified)

Verified in `vault/prototypes/cycle142_slice36_preflight.nim` across `--mm:arc` (SSE2 & AVX2) and `--mm:orc` (SSE2):

| Gate | Invariant | Verified `float64` | Verified `float32` | Build Slice 36 Pass Threshold |
|---|---|---|---|---|
| **G1** | Blake (1986) broadband weight sum `\|sum(w) - 1\|` | `1.110e-16` | `0.000e+00` | `< 1e-14` (f64) / `< 1e-6` (f32) |
| **G2** | Causal multi-band 3D DDA Minnaert notch (1 kHz vs 15.85 kHz) | `-4.56 dB` vs `-3442.15 dB` | `-4.56 dB` vs `-3442.15 dB` | Notch `> 100 dB` deeper than passband; `c_arr <= c_L` |
| **G3** | Single-pass multi-band DDA vs `16x` single-band ref (Note 141) | `2.303e-16` (`37.7x–41.2x` speedup) | `1.132e-08` | `< 1e-13` (f64) / `< 1e-5` (f32) |
| **G4** | Welch Hann PSD Parseval & exact ISO 18405 band-sum conservation | `6.269e-16` / `0.000e+00` | `6.269e-16` / `0.000e+00` | Parseval `< 1e-13`, BandSum `< 1e-14` |
| **G5** | Local wall-shear Couette exactness & `2x rheoMuEff` sensitivity | `vWallIso/v0 = 0.5030` vs `0.3187` | `0.5030` vs `0.3187` | `vWallRheo < vWallIso < 0.7 v0`; Couette `< 1e-13` |
| **G6** | Isothermal clean-fluid lazy `sootFv`/`partFv` + discrete volume conservation | `0.000e+00` | `1.427e-07` | `< 1e-13` (f64) / `< 1e-5` (f32) |
| **G7** | Full-inertial-mass entrainment momentum conservation | `1.176e-16` | `1.786e-08` | `< 1e-13` (f64) / `< 1e-5` (f32) |
| **G8** | Thermal-shock Loo–Bridgwater delamination & Partheniades/Kern–Seaton modes | Verified in `S==T1==T4==T8` | Verified in `S==T1==T4==T8` | Exact affine exp-Euler vs analytical ODE `< 1e-13` |
| **G9** | Coupled fouled wall thermal conductance & solid-column optical restoration | `G_eff: 1.91x`, `refl: 0.2207 -> 0.5453` | `G_eff: 1.91x`, `refl: 0.2207 -> 0.5453` | `gRatio > 1.5x`, `dRefl > +0.25` |
| **G10** | Steady-state allocations (100 combined full-pipeline iterations) | `(0, 0)`, `0 B` (ARC & ORC) | `(0, 0)`, `0 B` (ARC & ORC) | Strictly `(0, 0)` & `0 B` |
| **G11** | Bitwise parallel & cross-config determinism (`S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2`) | `0xfa1579fb39086177` | `0xb13dafd23b6adf2b` | Exact 64-bit hash match across all 7 configs |

---

## 4. Cartograph Audit & Slice 36 Execution Checklist (Cycle 143)

Confirmed on disk (`.cartograph/library/`, `cg/`): zero existing FFT/Welch/PSD/ISO-18405 widgets and zero existing wall-cake spallation/Partheniades/Kern–Seaton widgets.

1. **Extract NEW `universal-spectral-psd-nim` (v1.0.0):** `cartograph create spectral-psd --domain universal --language nim`, implement pure-Nim FFT/Welch/ISO-18405 band bank + tests + example, `cartograph validate`, `cartograph checkin`.
2. **Upgrade `universal-acoustic-probe3d-nim` (v1.1.0 -> v1.2.0):** add `eSelBand`, `pPeakBand`, `depositMultiBandMonopoleEvent`, `extractProbeWaveform`, `computeProbeBandSelDb`, `resetProbeBandTotals` (zero widget imports); validate & checkin.
3. **Upgrade `universal-rheology3d-nim` (v1.16.0 -> v1.17.0):** add `WallSootErosionMode`, `WallSootSpallationDef[T]`, `WallSootSpallationStepResult`, `defaultWallSootSpallation`, `evalThermalShockRatio`, `evalEffectiveCriticalShear`, `evalWallSootSpallationStep`; validate & checkin.
4. **Upgrade `universal-pbf-fluid3d-nim` (v1.17.0 -> v1.18.0):** add `wallSootSpallation`, lazy `PbfScratch` buffers, `hasActiveWallSootSpallation`, `applyWallSootSpallationSubstep` wired into all 3 step paths; validate & checkin.
5. **Upgrade `universal-fluid-coupling3d-nim` (v1.18.0 -> v1.19.0):** add `MultiBandPathResult`, `AcousticBandVoxelCache[T]`, `ensureAcousticBandVoxelCache`, `precomputeAcousticBandCache`, `ddaAcousticPathMultiBand`, and `MultiPhysicsCoupler` broadband wiring; validate & checkin.
6. **Reuse unchanged:** `universal-view-factor3d-nim` (v1.5.0), `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`.
7. **Verification:** add `tests/test_slice36_broadband_spallation.nim`, run full `nimble test` (target: 37/37 suites passing, 0 failed), record Build Slice 36 results in `vault/144-slice36-build-results.md`.
