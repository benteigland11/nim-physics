# Note 147 — Cycle 146 (Slot 2): Build Slice 37 Pre-Flight Spec Freeze & Live Combined Prototype

- **Cycle:** 146 (Slot 2 — Build Slice 37 Pre-Flight Spec Freeze)
- **Date:** 2026-12-23
- **Prototype:** `vault/prototypes/cycle146_slice37_preflight.nim` (imports live `src/nim_physics/{math/vec3,fluid/rheology,fluid/acoustic_probes,fluid/spectral_psd,parallel/pool,determinism}`)
- **Status:** Frozen and live-verified across `float64` & `float32`, `--mm:arc` (SSE2 & AVX2) & `--mm:orc` (SSE2), and parallel `S == T1 == T4 == T8`

---

## 1. Executive Summary & Live Codebase Audit

Build Slice 37 (Cycle 147, Slot 3) lands two coupled multiphysics vertical slices on top of Slice 36:
- **Part A (Note 145):** Reverberant enclosure acoustics (locally reacting impedance & closed-form Paris 1928 absorption, Allen–Berkley 1979 shoebox ISM, Borish 1984 planar-patch visibility & baffle occlusion, signed-phase Lloyd's Mirror, folded multi-segment bubble-cloud DDA, Eyring–Norris $RT_{60}$ + impulse-invariant `DiffuseReverbTank`, and ISO 3382-1 Schroeder EDC).
- **Part B (Note 146):** Spalled flake transport, hindered slip settling & secondary wall re-deposition (Schiller–Naumann & Haider–Levenspiel non-spherical drag, exact Archimedes terminal speed, Rowe/Richardson–Zaki hindered settling & Wallis–Kynch drift-flux, 1-bin `partFv` / 4-bin `partFvBins` 2-pass parallel upwind SPH drift-flux, and Wood turbulent impaction + quiescent/cold-wall re-deposition into `sbFoulVol`).

### 10 Live-Code Integration Traps Caught & Resolved

1. **Signed Reflection Phase Clamping (`acoustic_probe3d_lib.nim:267`):** `depositMultiBandMonopoleEvent` clamps `ampTrans[b]` to `[0.0, 1.0]`, which silently zeroes negative specular reflections ($R_p < 0$, e.g. water–air free surface $R_p = -1$) and destroys Lloyd's Mirror phase inversion. **Fix:** Add `depositReflectedMultiBandEvent` in `universal-acoustic-probe3d-nim` v1.3.0 accepting signed `ampSigned` clamped to `[-1.0, 1.0]` (signed `tr` for `pWave`, `tr*tr` for `eSel`/`eSelBand`, `abs(tr)` for `pPeak`/`pPeakBand`); keep v1.2.0 `depositMultiBandMonopoleEvent` unchanged.
2. **Unfolded Image Distance vs. Real-Source Distance:** `depositMultiBandMonopoleEvent` computes `r = max(length(pr.pos - srcPos), pr.rMin)`, which is wrong for order-$k \ge 1$ image sources. **Fix:** `depositReflectedMultiBandEvent` takes explicit `pathDist: float64` (floored by `pr.rMin`), supporting both Allen–Berkley unfolded distance $\|R - S_{\mathbf{n}}\|$ and Borish multi-segment path length $\sum_j \|P_{j+1} - P_j\|$.
3. **Zero Widget-to-Widget Imports (Cartograph Rule):** Widgets cannot import each other. **Fix:** `universal-reverb-enclosure3d-nim` (v1.0.0) uses its own `ReverbVec3[T]`; `universal-acoustic-probe3d-nim` (v1.3.0) exposes pure `depositReflectedMultiBandEvent` and `depositDiffuseEnergyBin`; `universal-fluid-coupling3d-nim` (v1.20.0) adds `computeMeanCloudBandAttenuation` and `ddaAcousticPathMultiSegment`; `src/nim_physics/fluid/reverb_enclosure.nim` & `multiphysics_world.nim` provide `Vec3[T]` overloads and glue.
4. **Folded Interior Multi-Segment Bubble-Cloud DDA:** Virtual image coordinates $S_{\mathbf{n}}$ lie outside `AcousticBandVoxelCache` bounds `[bMin, bMax]`. **Fix:** When `useCloudForI == true`, fold/reconstruct interior wall-bounce legs $P_0 \to P_1 \to \dots \to P_{k+1}$ inside the real enclosure and march each leg with `ddaAcousticPathMultiSegment`, summing `tauArr[b]` and `optDepth[b]` and sampling `zProbe[b]` on the final leg at $R$.
5. **Single-Carrier vs. Broadband Enclosure Mode:** `depositCavitationAcousticProbes` must work when `c.acousticEnclosure.enabled` is true even if `c.acousticBandBank.nBands == 0`. **Fix:** Automatically synthesize a 1-band carrier (`nBands = 1`, `weights[0] = 1.0`, `cSound`, `z0 = rhoL * cSound`).
6. **Diffuse Tank Double-Counting & Monotonic Drain:** Draining `DiffuseReverbTank` across consecutive substeps must never double-count bins. **Fix:** Track `lastDrainedBin: int64` per probe tank and drain monotonically through `depositDiffuseEnergyBin`; inject only diffuse-scattered energy $(1-\alpha)s$ plus truncated $(K+1)$-th bounce energy.
7. **Stale/Empty `f.scratch.spallWallTau` When Spallation Is Disabled:** `spallWallTau` is only populated when `applyWallSootSpallationSubstep` ran on the current substep. **Fix:** Pass `hasFreshSpallTau: bool` into `applyFlakeTransportSubstep`; when false, evaluate local wall shear `flakeLocalWallShear(ctx, i, b)` on the fly with zero extra CSR.
8. **Unified Positivity-Preserving Flux Limiter (Fluid + Wall Outflow):** Limiting fluid-fluid drift outflow and fluid-wall deposition outflow separately allows combined outflow to exceed $V_i \alpha_i$ and drive $\alpha_i < 0$. **Fix:** Compute a single unified limiter `scale[i] = min(1.0, (V_i * alpha_i) / (dt * (outFluid + outWall)))` in Pass 1 and apply it identically to both fluid-fluid and fluid-wall edges.
9. **Race-Free Deterministic `sbFoulVol[b]` Scatter (`S == T1 == T4 == T8`):** `pbf_solver.nim` stores `i -> b` neighbor lists (`sbSlab`/`sbOff`), not `b -> i`. **Fix:** Parallelize Pass 0 (drift velocity), Pass 1 (outflow + unified limiter), and Pass 2a (fluid `alpha` update) over `0 ..< nf` via `ForkJoinPool`, then run Pass 2b deterministic serial scatter into `f.sbFoulVol[b]` in canonical `0 ..< nf` order.
10. **Lazy `partFvBins` Seeding, Spallation Routing, Morton Permutation & State Hashing:** Keep `f.partFvBins.len == 0` when `nBins <= 1`. When `nBins > 1`, lazily allocate `partFvBins` and seed any pre-existing `f.partFv[i]` by normalized `bins[k].spallFrac`; route newly spalled `dP / vi` in `applyWallSootSpallationSubstep` into `partFvBins[i][k]` while maintaining `partFv[i] == sum_k partFvBins[i][k]`; permute `partFvBins` in `permuteForMorton`, pad in `addParticle`/`addParticleWithPhase`, and hash `partFv`, `partFvBins`, and `sbFoulVol` in `fluidStateHash` whenever `hasActiveFlakeTransport()`.

---

## 2. Frozen Module Layout & Generic `T: SomeFloat` API Spec

### 2.1 NEW Cartograph Widget: `universal-reverb-enclosure3d-nim` (v1.0.0) -> `src/nim_physics/fluid/reverb_enclosure.nim`
- **Constants & Types:** `MaxReverbBands = 16`, `MaxIsmOrder = 8`, `ReverbVec3[T]`, `AcousticWallBoundaryKind` (`awbAbsorption`, `awbImpedance`), `AcousticWallMaterial[T]`, `AcousticWallPatch[T]`, `ShoeboxEnclosure[T]`, `EnclosureReverbMetrics`, `DiffuseReverbTank`, `SchroederMetrics`.
- **Procs/Funcs:** `makeUniformWallMat`, `makeImpedanceWallMat`, `evalParisStatAbsorption`, `evalWallPressureRefl`, `computeShoeboxReverbMetrics`, `initDiffuseReverbTank`, `injectDiffuseEnergy`, `stepDiffuseTankBin`, `mirrorCoord1D`, `countFaceBounces1D`, `foldCoord1D`, `rayIntersectsQuadPatch`, `computeSchroederMetrics`.
- **Glue in `src/nim_physics/fluid/reverb_enclosure.nim`:** Re-exports `reverb_enclosure3d_lib`, adds `Vec3[T]` overloads and `toAcousticWallPatch(RadiativePatch[T], AcousticWallMaterial[T])`.

### 2.2 `universal-acoustic-probe3d-nim` (v1.2.0 -> v1.3.0) + `src/nim_physics/fluid/acoustic_probes.nim`
- Add `depositReflectedMultiBandEvent[T: SomeFloat](pr, pathDist, tEmit, nBands, tauArr, ampSigned, zProbe, bandWeights, acImpulseSigned, eAcoustic, sPeakPos)` (signed `ampSigned` in `[-1, 1]`, explicit `pathDist`).
- Add `depositDiffuseEnergyBin[T: SomeFloat](pr, binIdx, bandIdx, dSelB)` (zero-alloc ring-buffer energy deposition for `DiffuseReverbTank` draining).

### 2.3 `universal-fluid-coupling3d-nim` (v1.19.0 -> v1.20.0) + `src/nim_physics/fluid/multiphysics_world.nim`
- Add `computeMeanCloudBandAttenuation` (volume-averaged $m_b = 2\bar{\alpha}_{\text{cloud},b}$ from `AcousticBandVoxelCache[T]`) and `ddaAcousticPathMultiSegment` (piecewise-linear interior bounce-leg DDA).
- Wire optional `acousticEnclosure*: AcousticEnclosure3D[T]` + per-probe `probeReverbTanks*: seq[DiffuseReverbTank]` on `MultiPhysicsCoupler[T]` in `depositCavitationAcousticProbes` (supporting both broadband and single-carrier modes).

### 2.4 `universal-rheology3d-nim` (v1.17.0 -> v1.18.0) + `src/nim_physics/fluid/rheology.nim`
- Add `MaxFlakeSizeBins = 4`, `FlakeDragModel` (`fdmSchillerNaumann`, `fdmHaiderLevenspiel`), `FlakeSizeBin[T]`, `FlakeTransportDef[T]`, `FlakeTerminalResult`, `defaultFlakeTransport`, `evalFlakeDragCoeff`, `evalFlakeTerminalSpeed`, `evalRichardsonZakiExp`, `evalFlakeDriftVelScalar`, `evalWoodTurbImpactionVel`, `evalFlakeWallStickingProb`.

### 2.5 `universal-pbf-fluid3d-nim` (v1.18.0 -> v1.19.0) + `src/nim_physics/fluid/pbf_solver.nim`
- Add `flakeTransport*: FlakeTransportDef[T]` on `PbfConfig[T]` and `FluidPhaseDef[T]`, lazy `partFvBins*: seq[array[MaxFlakeSizeBins, T]]` on `PbfFluidSystem[T]`, lazy scratch buffers on `PbfScratch[T]`, and `hasActiveFlakeTransport`.
- Wire deterministic 2-pass parallel `applyFlakeTransportSubstep(f, dt, gravity, useSlab, hasFreshSpallTau, poolPtr)` immediately after `applyWallSootSpallationSubstep` and before `applyThermalImplicitPcg` across all 3 solver entry points (SIMD slab, scalar slab, CSR).

---

## 3. Calibrated Numerical Invariant Test Matrix (Live Prototype Verified)

Verified in `vault/prototypes/cycle146_slice37_preflight.nim` across **6 configurations** (`float64` & `float32` $\times$ `--mm:arc` SSE2, `--mm:arc` AVX2, `--mm:orc` SSE2, `-ffp-contract=off`):

| Gate | Invariant | Measured `f64` | Measured `f32` | Pass Threshold |
| :--- | :--- | :---: | :---: | :---: |
| **REV-1** | Paris (1928) absorption rigid / free / matched peak | `< 2e-5` / `< 1e-15` / `< 1e-14` | `< 2e-5` / `< 1e-15` / `< 1e-14` | Exact limits & peak `0.909645` |
| **REV-2** | Signed-phase Lloyd's Mirror comb depth + live Welch PSD Parseval | `20.75 dB` (exact `20.76 dB`), Parseval `< 1e-12` | `20.75 dB` (exact `20.76 dB`), Parseval `< 1e-12` | `|err| < 0.15 dB`, Parseval `< 1e-12` |
| **REV-3** | Folded interior multi-segment bubble-cloud DDA optical depth | `4.250` | `4.250` | `> 1.0` (intersects interior cloud) |
| **REV-4** | Borish planar baffle occlusion hit / miss | `hit=true`, `miss=false` | `hit=true`, `miss=false` | Exact segment-quad classification |
| **REV-5** | Eyring–Norris $RT_{60}$ vs Schroeder `T20` + `DiffuseReverbTank` energy conservation | `RT60=0.3671 s`, `T20=0.3671 s`, `R2=1.000000`, `tankErr=7.11e-16` | `RT60=0.3671 s`, `T20=0.3671 s`, `R2=1.000000`, `tankErr=2.84e-16` | `|T20-RT60|/RT60 < 0.02`, `R2 > 0.99999`, `tankErr < 1e-14` |
| **FLAKE-1** | Haider–Levenspiel non-spherical drag (`d=200 um, psi=0.45`) & Kynch peak $\alpha^*$ | `vFlake=8.285 mm/s < vSph`, `jPeak > jLeft, jRight` | `vFlake=8.285 mm/s < vSph`, `jPeak > jLeft, jRight` | Strict monotonicity & exact peak |
| **FLAKE-2** | Coupled Spallation -> 3-bin Settling -> Wall Re-Deposition conservation & sorting | `consErr=1.96e-16`, `foulVol=5.042e-09`, `coarseBias=5.631 mm` | `consErr=8.32e-08`, `foulVol=5.042e-09`, `coarseBias=5.631 mm` | `< 1e-14` (f64) / `< 2e-6` (f32), `minAlpha >= 0` |
| **DET-1** | Bit-exact `S == T1 == T4 == T8` & `ARC SSE2 == ARC AVX2 == ORC SSE2` | `par=0xd7e76ad3319d8e07`, `suite=0x94af474b94abcee7` | `par=0xa743b2ead54d36fd`, `suite=0xd9273d8f6b689265` | Identical 64-bit FNV-1a across all 6 builds |

---

## 4. Cartograph Audit & Slice 37 Execution Checklist (Cycle 147)

Re-confirmed `.cartograph/` link (`departments` -> `woodworking` only; `library` -> 34 `universal/*-nim` widgets, no existing reverb/ISM/RT60 or flake-settling widget).

Execution order for Cycle 147 (Slot 3 — Build Slice 37):
1. **Create & validate NEW widget** `universal-reverb-enclosure3d-nim` (v1.0.0) via `cartograph create` -> `cartograph validate` -> `cartograph checkin`; add `src/nim_physics/fluid/reverb_enclosure.nim`.
2. **Upgrade & validate** `universal-acoustic-probe3d-nim` (v1.2.0 -> v1.3.0) with `depositReflectedMultiBandEvent` & `depositDiffuseEnergyBin`; update `src/nim_physics/fluid/acoustic_probes.nim`.
3. **Upgrade & validate** `universal-rheology3d-nim` (v1.17.0 -> v1.18.0) with non-spherical flake drag, Archimedes terminal speed, Richardson–Zaki/Rowe, Wood impaction, and wall sticking; update `src/nim_physics/fluid/rheology.nim`.
4. **Upgrade & validate** `universal-pbf-fluid3d-nim` (v1.18.0 -> v1.19.0) & wire `applyFlakeTransportSubstep` across all 3 substep paths, spallation bin routing, Morton permutation, and `fluidStateHash` in `src/nim_physics/fluid/pbf_solver.nim`.
5. **Upgrade & validate** `universal-fluid-coupling3d-nim` (v1.19.0 -> v1.20.0) & wire `AcousticEnclosure3D` + `DiffuseReverbTank` + multi-segment folded DDA into `src/nim_physics/fluid/multiphysics_world.nim`.
6. **Add `tests/test_slice37_reverb_flake_transport.nim`** covering all 8 gates (`REV-1..5`, `FLAKE-1..2`, `DET-1` + steady-state `0 B` allocs in ARC & ORC), run full `nimble test`, write `vault/148-slice37-build-results.md`, and bump `cycle -> 148`, `builds_completed -> 37`.
