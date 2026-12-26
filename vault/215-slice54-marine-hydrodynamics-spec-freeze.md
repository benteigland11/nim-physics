# Note 215 — Build Slice 54 Pre-Flight Spec Freeze (Cycle 214, Slot 2): 3D Marine Hydrodynamics, Multi-Directional Waves, 6×6 Added Mass & Cummins Radiation

- **Cycle:** 214 (Slot 2 — Pre-Flight Spec Freeze; Even Creative Physics Exploration Track -> Build Slice 54)
- **Date:** 2026-12-26
- **Status:** Spec frozen for Slot 3 (Cycle 215) build. No Slice 54 code added to `src/` in this cycle.
- **Planned Cartograph Widget:** NEW `universal-marine-hydro3d-nim` **v1.0.0** (live-imported via thin `src/nim_physics/fields/marine.nim` adapter; Gate 4 ledger **46/46 -> 47/47 = 100.0% live, 0 deferred**)
- **Live Pre-Flight Probe:** `vault/prototypes/cycle214_marine_preflight_probe.nim` (verified under Nim 2.4.4 `-d:release` across `f64`/`f32` × `--mm:arc`/`--mm:orc` × `S == T1 == T4 == T8`)

---

## 1. Inputs Carried Forward & Cycle 214 Pre-Flight Probe Findings

- **Note 213 (Cycle 212, Slot 0):** Selected 3D Marine Hydrodynamics (exact convex-polyhedron nonlinear hydrostatics, Airy waves + PM/JONSWAP spectra + Wheeler stretching, Froude–Krylov, added mass, Prony Cummins radiation, Morison drag/inertia). Confirmed zero existing marine/hydrostatic/wave widgets in `.cartograph/library/` and no marine department in `.cartograph/departments/`.
- **Note 214 (Cycle 213, Slot 1):** Audited all 7 `world.nim` substep sites + `substepTeamWorker` barrier + island-parallel guard + `worldStateHash` + `snapshot.nim` optional-subsystem predicates; caught & resolved **3 live integration traps** (Trap #1 bare-gravity vs added-mass mismatch, Trap #2 calm-water sleep wake check, Trap #3 multi-substep `emLivePose`); shrunk `HullMesh[T]` 32.9× via flat `uint16` CSR (`11,784 B` `f64` / `8,712 B` `f32`); added analytic spherical cap, Dunavant 7-pt Froude–Krylov (`rel = 1.790e-10`), 64-component directional sea + oblique finite-depth `du/dt`, and complex-pole Prony ZOH + `checkPronyPassivity`.
- **Cycle 214 (Slot 2) Pre-Flight Probe (`vault/prototypes/cycle214_marine_preflight_probe.nim`)** caught **Trap #4** and verified 4 remaining pre-flight items:
  1. **Trap #4 — `linDamping` / `angDamping` + Added-Mass Undo:** In `world.nim:1522–1550`, `integrateBodyForces` applies linear/angular damping *after* bare gravity and external forces (`v_1 = (v_0 + dv_bare) / (1 + h * c_lin)`). Undoing `dv_bare` without un-damping first leaves an `O(h^2)` residual. **Frozen fix:** recover pre-damping velocity `v_0 = v_1 * (1 + h * c_lin) - dv_bare` (and similarly `w_0` for `c_ang`), solve the body-frame 6×6 SPD Cholesky system `(M_b + A_eff) * dnu_b = rhs * h`, add `dnu_b`, and re-apply `1 / (1 + h * c_lin)` and `1 / (1 + h * c_ang)`. Verified over 240 substeps (`linDamping = 0.5`, `A = 0.5 m`, neutral buoyancy): **`dampedNeutralErr = 0.000e+00`** in both `f64` and `f32`.
  2. **Capsule Hull Builder (`makeCapsuleHull`):** 6 latitude rings (`±60°`, `±30°`, `±0°`) + 2 poles at `nSeg = 16` -> `98` vertices, `112` faces, `416` indices (well within `MaxHullVerts = 256, MaxHullFaces = 512, MaxFaceIndices = 2048`), verified outward CCW winding and `capRelErr = 4.1824e-02` (`f64`) / `4.1825e-02` (`f32`).
  3. **Compound Catamaran Parallel-Axis Waterplane Composition:** Verified `I_wp_tot = sum_p (I_wp_p + A_wp_p * d_p^2)` (**`catIwpErr = 0.000e+00`** in `f64` and `f32`).
  4. **Live `PhysicsWorld[T]` Barge + Deck Cargo Box Determinism (`substeps = 4`):** Verified bit-exact `S == T1 == T4 == T8 == ARC == ORC` hashes: `0xE1AE6C24696254AC` (`f64`) and `0xF3E9539D2D4C4D20` (`f32`).

---

## 2. Frozen Cartograph Widget Spec — `universal-marine-hydro3d-nim` v1.0.0

- **Path:** `cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib.nim` (plus `tests/test_marine_hydro3d.nim`, `examples/example_usage.nim`, `widget.json`).
- **Constraints:** Pure Nim, zero external dependencies (`std/math` only), generic `T: SomeFloat` (`float32` and `float64`), zero steady-state heap allocations (caller-owned `MarineScratch[T]`).
- **Constants:**
  - `MaxHullVerts* = 256`, `MaxHullFaces* = 512`, `MaxFaceIndices* = 2048`
  - `MaxWaveComps* = 64`, `MaxPronyTerms* = 8`
- **Core Exported Types:**
  - `MarVec3*[T: SomeFloat] = object { x*, y*, z*: T }` & `MarQuat*[T: SomeFloat] = object { x*, y*, z*, w*: T }`
  - `HullMesh*[T: SomeFloat]`: flat `uint16`/`uint8` CSR (`nv, nf, ni: uint16`, `verts`, `faceOff`, `faceLen`, `indices`; `11,784 B` `f64` / `8,712 B` `f32`).
  - `SubmergedProps*[T: SomeFloat]`: `volume, cb, wpArea, wpCentroid, wpIxx, wpIzz, wpIxz`.
  - `WaveComp*[T: SomeFloat]`: `amp, omega, k, phase, dirX, dirZ`.
  - `MarineEnv*[T: SomeFloat]`: `waterY, rho, g, depth: T`, `nWaves: int`, `waves: array[MaxWaveComps, WaveComp[T]]`.
  - `WaveKinematics*[T: SomeFloat]`: `eta: T`, `vel, accel: MarVec3[T]`, `pDyn: T`, `normal: MarVec3[T]`.
  - `AddedMass6*[T: SomeFloat]`: symmetric 6×6 matrix `m*: array[6, array[6, T]]` (body frame, surge/heave/sway + roll/yaw/pitch matching `x, y, z, rx, ry, rz`).
  - `PronyTerm*[T: SomeFloat]`: `alpha*, beta*, c*, s*: T` (pole `p = -alpha + i*beta`, `alpha > 0`).
  - `PronyState*[T: SomeFloat]`: `zr*, zi*: array[MaxPronyTerms, T]`.
  - `MorisonParams*[T: SomeFloat]`: `cdLin*, cdQuad*, cdAng*, areaRef*, lengthRef*: T`.
  - `MarineWrench*[T: SomeFloat]`: `force*, torque*: MarVec3[T]`.
  - `MarineScratch*[T: SomeFloat]`: pre-allocated clip/transform/edge/cap buffers (`worldHull`, `clipped`, `sd`, `vMap`, `edgeV0/V1/New`, `capPts/Ang`).
- **Core Exported Procedures:**
  - Hull geometry: `makeBoxHull`, `makeCapsuleHull`, `makeHullFromTris`, `hullVolumeAndCentroid`, `transformHullInto`.
  - Hydrostatics: `clipHullBelowPlane`, `computeSubmergedProps`, `computeAnalyticSphereSubmergedProps`, `combineSubmergedProps`.
  - Waves & spectra: `solveDispersionNewton`, `initMarineEnv`, `addAiryWave`, `addPiersonMoskowitzSpectrum`, `addJonswapSpectrum`, `addDirectionalJonswapSpectrum`, `evalWaveSurface`, `evalWaveKinematics` (with Wheeler stretching + exact finite-depth/deep-water `du/dt`).
  - Froude–Krylov & diffraction: `computeFroudeKrylovWrench` (Dunavant 7-pt degree-5 triangle quadrature over clipped submerged faces), `computeLongWaveDiffractionForce`.
  - Added mass & dynamics: `zeroAddedMass`, `sphereAddedMass`, `diagonalAddedMass`, `kirchhoffCoriolisWrench` (Fossen 2011 Eq. 6.43), `solveAddedMass6x6Cholesky`.
  - Radiation memory & viscous drag: `stepPronyZOH`, `checkPronyPassivity`, `evalMorisonWrench`.
- **Cartograph Lifecycle:** `cartograph create marine-hydro3d --domain universal --language nim` -> implement -> `cartograph validate` -> `cartograph checkin`. Gate 4 ledger advances **46/46 -> 47/47 live (100.0%, 0 deferred)**.

---

## 3. Frozen Engine Adapter Spec — `src/nim_physics/fields/marine.nim`

Matches `src/nim_physics/fields/orbital.nim` and `aerodynamics.nim`:
- Live-imports `cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib as mar_lib` and re-exports core types/procs.
- Compile-time `static:` layout guards asserting `sizeof` and `offsetOf` parity between `MarVec3[T]` <-> `Vec3[T]` and `MarQuat[T]` <-> `Quat[T]` for both `float32` and `float64`.
- **Adapter Types:**
  - `MarineHullKind* = enum mhConvexHull, mhAnalyticSphere`
  - `MarineHullPart*[T: SomeFloat]`: `kind`, `localPos: Vec3[T]`, `localRot: Quat[T]`, `radius: T`, `hull: HullMesh[T]`.
  - `MarineBody*[T: SomeFloat]`: `body: BodyHandle`, `active: bool`, `parts: seq[MarineHullPart[T]]`, `addedMass: AddedMass6[T]`, `hasAddedMass: bool`, `useKirchhoffCoriolis: bool`, `useFroudeKrylov: bool`, `useLongWaveDiffraction: bool`, `morison: MorisonParams[T]`, `pronyCounts: array[6, int]`, `pronyTerms: array[6, array[MaxPronyTerms, PronyTerm[T]]]`, `pronyStates: array[6, PronyState[T]]`, `wakeTol: T` (default `T(1e-3)`), and read-only telemetry (`lastSubmergedVol`, `lastBuoyancyForce`, `lastHydroTorque`, `lastRadiationForce`).
  - `MarineSystem*[T: SomeFloat]`: `env: MarineEnv[T]`, `bodies: seq[MarineBody[T]]`, `time: T`, `scratch: MarineScratch[T]`.
- **Adapter Helpers:**
  - `initMarineSystem*[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(1e6))`, `isActive*[T](sys)`
  - `hullPartFromShape*[T](shape: ConvexShape[T]; localPos = zeroVec3[T](); localRot = identityQuat[T]()): MarineHullPart[T]` (handles `skSphere` -> `mhAnalyticSphere`, `skBox` -> `makeBoxHull`, `skCapsule` -> `makeCapsuleHull`, `skConvexHull` -> `makeHullFromTris`)
  - `attachMarineBody*` (single or multi-part compound hulls), `addPronyTerm*`, `hashMarineSystem*`

---

## 4. Frozen `world.nim`, `snapshot.nim` & Packaging Integration

- **`src/nim_physics/dynamics/world.nim`:**
  - Add `marineSystem*: MarineSystem[T]` to `PhysicsWorld[T]`, initialized via `initMarineSystem[T]()` in `initWorld`.
  - Implement `stepMarineSubstep[T](w: var PhysicsWorld[T]; h: T)`:
    1. Early exit if `not w.marineSystem.isActive() or h <= T(0)`.
    2. For each active `MarineBody[T]` resolved to a live dynamic `denseIdx`:
       - Compute live pose `(posCur, rotCur) = w.emLivePose(idx)` (Trap #3) and `invIWorld = w.emLiveInvInertiaWorld(idx, rotCur)`.
       - Evaluate local wave surface `evalWaveSurface(env, posCur.x, posCur.z, time)` -> local tangent plane `(p0, nPlane)` (or exact calm plane `y = env.waterY`).
       - Loop over `parts`: clip each `mhConvexHull` in `w.marineSystem.scratch` or evaluate `mhAnalyticSphere`, accumulate total `SubmergedProps` via `combineSubmergedProps`, compute hydrostatics (`F_b = rho * g * V * up`, `tau_b = (cb - posCur) x F_b`), optional Dunavant 7-pt Froude–Krylov wrench, optional long-wave diffraction `A_eff * du/dt`, Morison viscous drag, and 6-DoF complex-pole Prony ZOH radiation forces.
       - **Sleeping body check (Trap #2):** compute net wrench `F_net = F_hydro + m * gravity * gravityScale + F_ext`, `tau_net = tau_hydro + tau_ext`. If sleeping and `length(F_net) <= m * wakeTol` and `length(tau_net) <= wakeTol`, leave sleeping; otherwise `w.wakeIslandOf(idx)`.
       - **Velocity update:**
         - If `hasAddedMass`: scale added mass by submerged fraction `subFrac = clamp(vol / max(totalVol, eps), 0, 1)` (or full `A` when `totalVol == 0`); if body was awake during `integrateBodyForces`, undo exact damping + bare impulse (Trap #1 + Trap #4); transform velocities and total wrench `(hydro + grav + ext)` to body frame; subtract Kirchhoff Coriolis `kirchhoffCoriolisWrench`; solve `(M_b + A_eff) * dnu_b = rhs * h` via `solveAddedMass6x6Cholesky`; transform back to world frame and re-apply linear/angular damping.
         - Else: `linVel += F_hydro * invMass * h`, `angVel += (invIWorld * tau_hydro) * h`.
    3. Advance `w.marineSystem.time += h`.
  - Hook `if w.marineSystem.isActive(): w.stepMarineSubstep(h)` at all **7 substep sites** (lines ~5940, 5978, 6019, 6059, 6312 `substepTeamWorker` barrier, 6669, 6725).
  - Add `and not w.marineSystem.isActive()` to the island-parallel guard (line ~6647).
  - Add `if w.marineSystem.isActive(): hashMarineSystem(h, w.marineSystem)` to `worldStateHash` (line ~6791).
- **`src/nim_physics/dynamics/snapshot.nim`:** Register `marineSystem` in `activeOptionalSubsystems` and `hasActiveOptionalSubsystem` (returns `seUnsupportedActiveSubsystem` unless `allowPartial = true`; dedicated `MRNE` chunk deferred).
- **`src/nim_physics.nim`:** Import and export `nim_physics/fields/marine`.
- **Packaging:** Verify `nimble verify_pkg` (local, git-URL, develop) includes `universal_marine_hydro3d_nim` and passes external `import nim_physics`.

---

## 5. Frozen 9-Gate Test, Example & Benchmark Plan (Slot 3)

1. **`tests/test_slice54_marine_hydro.nim` (`S54-1..S54-9`, `float64` & `float32`, `ARC` & `ORC`):**
   - `S54-1`: CSR convex-clip split identity, analytic spherical cap (20 drafts), box righting-arm `GZ(phi)` wall-sided formula, `makeCapsuleHull` volume/winding, catamaran 2-pontoon parallel-axis `I_wp` & roll natural period `T_phi`.
   - `S54-2`: Airy wave Newton dispersion (shallow/intermediate/deep), multi-directional PM & JONSWAP `H_s` variance conservation, oblique finite-depth `du/dt`, Wheeler stretching continuity.
   - `S54-3`: Dunavant 7-pt Froude–Krylov vs analytic submerged box (`< 1e-9` `f64` / `< 1e-5` `f32`), long-wave diffraction `A_eff * du/dt`, Morison drag/inertia scaling.
   - `S54-4`: 6×6 Cholesky SPD added mass + Trap #1 & Trap #4 damped neutral buoyancy (`< 1e-12` `f64` / `< 1e-5` `f32`) + Kirchhoff Munk yaw moment & workless power + ultra-light cork (`A/m = 50`).
   - `S54-5`: Complex-pole Prony Cummins radiation ZOH vs exact convolution + `checkPronyPassivity` (accepts passive kernel, rejects non-passive negative-damping kernel).
   - `S54-6`: End-to-end `PhysicsWorld[T].step()` floating barge + rigid deck cargo box (contacts + friction + hydrostatics + waves), Trap #2 calm-water sleep / wave-arrival wake, and `snapshot.nim` `seUnsupportedActiveSubsystem` guard.
   - `S54-7`: **Adversarial parameter sweep** — density ratios `[0.02, 0.25, 0.5, 1.0, 2.0]`, hull scales `[0.1, 1.0, 10.0, 20.0]`, wave steepness `kA in [0.01, 0.08, 0.14]`, added-mass ratios `A/m in [0, 0.5, 5, 50]`, substeps `[1, 4]`; zero NaN/Inf, bounded kinematics.
   - `S54-8`: Bitwise determinism `S == T1 == T4 == T8 == ARC == ORC` on live marine + rigid world.
   - `S54-9`: Zero steady-state heap allocations (`(0, 0)` under `-d:nimAllocStats`) over 100+ marine world steps.
2. **`examples/marine_hydro.nim`:** Runnable demo (floating barge + deck crate + catamaran + sphere buoy in a directional JONSWAP sea) wired into `nimble examples`.
3. **`benchmarks/bench_suite.nim`:** Add `marine_world` scene (4 hulls + 64-component directional sea + Prony radiation + 6×6 added mass) verifying `0.00` allocs/step in `nimble bench_allocs`.
4. **Full Verification Gates:** `nimble test` (55/55 suites, 0 failed), `nimble examples` (13/13), `nimble bench_allocs` (0.00 allocs/step), `nimble verify_pkg` (3/3 modes), and Gate 4 **47/47 = 100.0% live**.
