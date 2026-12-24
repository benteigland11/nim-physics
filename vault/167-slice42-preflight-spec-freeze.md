# 167 — Build Slice 42 Pre-Flight Spec Freeze: 3D MLS-MPM Elastoplasticity & Two-Way `PhysicsWorld[T]` Coupling (Cycle 166, Slot 2)

**Date:** 2026-12-24 (UTC) / 2026-12-24 (UTC-6)  
**Cycle:** 166 (Slot 2 — Build Slice 42 Pre-Flight Spec Freeze, Even Creative Physics Exploration Track)  
**Target Build Slice:** Build Slice 42 (Cycle 167, Slot 3)  
**Live Prototype:** `vault/prototypes/cycle166_slice42_preflight.nim`

---

## 1. Live Codebase Audit & 7 Integration Traps Caught

Direct audit of `src/nim_physics/dynamics/world.nim`, `src/nim_physics/dynamics/arena.nim`, `src/nim_physics/collision/{shapes,compound,heightfield}.nim`, `src/nim_physics/math/transform.nim`, and `src/nim_physics/determinism.nim` surfaced **7 concrete integration traps** that are resolved in this frozen spec:

1. **Island-Parallel Fast-Path Guard (`world.nim:4362`):**
   `stepParallel()` branches into `islandTaskWorker` whenever `w.articulations.len == 0 and w.cosseratRods.len == 0 and w.scratch.activeIslands.len >= pCfg.minParallelIslands and pool.threadCount() > 1`. We **must** add `and w.mpmSystems.len == 0` to that guard; otherwise multi-island worlds with MPM would silently skip MPM stepping and diverge from serial `step()`.
2. **All 7 Substep Hook Sites (`world.nim`):**
   `stepMlsMpmSubstep(h)` must be called right after `stepCosseratRodsSubstep(h)` at all **7** substep sites:
   - `step()`: `soCanonical` (~3753), `soColoredScalar` (~3780), `soColoredSimd` wide-4 (~3809), `soColoredSimd` fallback (~3837).
   - `stepParallel()`: `soCanonical` (~4394), `soColoredScalar`/`soColoredSimd` `canIntraPar` (~4417), serial fallback (~4447).
3. **Live Substep Pose Sync (`deltaPos` / `deltaRotVec`):**
   Because `integrateBodyPosition(w, i, h)` runs *before* `stepMlsMpmSubstep(h)`, dynamic rigid bodies already carry accumulated `states[ib].deltaPos` and `states[ib].deltaRotVec`. MPM coupling must snapshot live poses `pos = sim.pos + st.deltaPos`, `rot = normalize(quatFromRotationVector(st.deltaRotVec) * sim.rot)`, and `invIW = R * diag(sim.invInertiaBody) * R^T` into pre-allocated per-system scratch arrays (`snapPos`, `snapRot`, `snapInvIW`, `snapWoke`) for **zero steady-state allocations**, and apply symmetric velocity impulses `linVel -= J * invM`, `angVel -= invIW * cross(r, J)`.
4. **Sensor Exclusion & Layer Filtering (`arena.nim:45-64`):**
   `BodySim[T]` carries `isSensor: bool` and `collisionLayer: uint32`. MPM coupling must skip `sim.isSensor == true` and `(sim.collisionLayer and cfg.collisionMask) == 0'u32` so invisible trigger volumes never block continuum flow.
5. **`ckCompound` Union SDF & World-Transformed `ckHeightField` O(1) SDF:**
   - `ckCompound` stores its index in `sim.staticColliderIdx` into `w.compounds`, with each `CompoundChild[T]` using `localXf.translation` and `localXf.rotation` in the parent's principal-axis COM frame. Taking `min` signed distance across children gives the exact union SDF while applying impulses at lever arm `r = xNode - snapPos[ib]` to the parent COM.
   - `ckHeightField` (`createHeightFieldBody`) accepts arbitrary world `pos`/`rot`, so grid-node queries must transform `pLoc = rotate(conj(bRot), xNode - bPos)`, evaluate the exact `p00 -> p11` cell triangle (`upper = u > v`) and `cellTriNormal(hf, cx, cz, upper)` in $O(1)$ time, and rotate the outward normal back via `rotate(bRot, nLoc)`.
6. **Deferred Sleep Wake-on-Impulse:**
   When a sleeping dynamic rigid body receives a non-zero MPM impulse, record `snapWoke[ib] = 1'u8` during the Gauss-Seidel sweeps and call `w.wakeIslandOf(ib)` immediately afterward (which wakes the island and resets `sleepTrackers[ib]` so `finishStepPostSolve` step 7 will not re-sleep it on the same frame).
7. **Conditional `worldStateHash` & Gyroscopic Diagnostic:**
   - Append `hashMpmSystem(h, w.mpmSystems[i])` inside `worldStateHash` only when `w.mpmSystems.len > 0`, leaving all existing rigid/rod/articulation test hashes 100% unchanged.
   - Live probing proved MPM two-way coupling itself conserves angular momentum to `8.197e-16` (`f64`) per substep on rotated `ckConvex` + `ckCompound` bodies, while `world.nim`'s `integrateBodyPosition` uses first-order `deltaRotVec += angVel * h` (`maxStepWorldDL = 3.894e-4` on anisotropic spinning bodies). Test gates should assert exact machine-precision combined `|dP|` across full `w.step()` runs AND exact machine-precision `|dL|` on isotropic sphere coupling / per-MPM-substep coupling.

---

## 2. Live Pre-Flight Verification (`vault/prototypes/cycle166_slice42_preflight.nim`)

Compiled & run directly against `src/nim_physics.nim` with Nim 2.4.4 (`nim c -r -d:release -d:nimAllocStats --threads:on`) under both `--mm:arc` and `--mm:orc`:

| Probe | `float64` (ARC & ORC) | `float32` (ARC & ORC) | Verdict |
| :--- | :--- | :--- | :--- |
| **Probe 1: 1-SVD/step Post-G2P Yield Compliance** | `vmEx=5.412e-16`, `snowEx=0.000e+00`, `sandEx=1.554e-15` | `vmEx=2.440e-07`, `snowEx=0.000e+00`, `sandEx=8.041e-07` | **PASS** |
| **Probe 2: `ckConvex` + `ckCompound` + `isSensor`** | `|dP|=2.569e-15`, `maxStepMpmDL=8.197e-16`, `|dvBox|=1.449`, `|dvComp|=1.108` | `|dP|=9.592e-07`, `maxStepMpmDL=3.441e-07`, `|dvBox|=1.448`, `|dvComp|=1.107` | **PASS** |
| **Probe 3: Sleep Wake-on-Impulse** | `awake=true`, `dx=0.0627 m`, `vx=2.136 m/s` | `awake=true`, `dx=0.0627 m`, `vx=2.136 m/s` | **PASS** |
| **Probe 4: `ckHeightField` O(1) Sloped Ramp + Sand** | `meanX=0.3913 m` (from `0.238 m`), `minPhi=-0.0219 m` | `meanX=0.3913 m`, `minPhi=-0.0219 m` | **PASS** |
| **Probe 5: Bit-Exact `S==T1==T4==T8` & `ARC==ORC`** | `hash=0x95bdb7011e6498cb` | `hash=0x51f611e3746daa81` | **PASS** |
| **Steady-State Allocations (40 coupled steps)** | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` | **PASS** |

---

## 3. Frozen Cartograph & Module API Spec

### 3.1 NEW Cartograph Widget: `universal-mls-mpm3d-nim` v1.0.0
- **Registry audit (re-verified Cycle 166):** `rg -l -i "mpm|svd|elastoplastic|continuum|material.point" .cartograph/library --glob "widget.json"` returns 0 MPM/SVD widgets.
- **Location:** `cg/universal_mls_mpm3d_nim/src/mls_mpm3d_lib.nim` (zero external dependencies, generic `T: SomeFloat`, self-contained `MpmVec3[T]`, `MpmMat3[T]`, `MpmQuat[T]`).
- **Exported Types & Procs:**
  - `MpmMaterialKind* = enum mmkElastic, mmkSnow, mmkSand, mmkVonMises`
  - `MpmMaterial*[T]`, `mpmElastic*`, `mpmSnow*`, `mpmSand*`, `mpmVonMises*`
  - `MpmParticle*[T]`, `MpmConfig*[T]`, `MpmCore*[T]` (timestamped dense grid, pre-allocated `particleTau`, `tauDirty`, zero-alloc `activeNodes`)
  - `signedSvd3*[T](F: MpmMat3[T]): tuple[U: MpmMat3[T], S: MpmVec3[T], V: MpmMat3[T]]` (template helpers, zero heap allocs)
  - `projectAndComputeTau*[T](p: var MpmParticle[T]; mat: MpmMaterial[T]): MpmMat3[T]`
  - `initMpmCore*[T](cfg: MpmConfig[T]): MpmCore[T]`, `addMaterial*`, `addParticle*`, `addParticleBox*`, `addParticleSphere*`, `addParticleCylinder*`
  - `computeCflSubsteps*[T](core: MpmCore[T]; dt: T): int`
  - `p2gAndGridGravity*[T](core: var MpmCore[T]; dt: T)` (phase 1: fused P2G + gravity)
  - `applyDomainBoundaries*[T](core: var MpmCore[T])` (phase 3: box domain wall friction/restitution)
  - `g2pAndUpdateStress*[T](core: var MpmCore[T]; dt: T)` (phase 4: APIC G2P + 1-SVD/step post-G2P projection & `particleTau` cache)
  - `stepMpmCore*[T](core: var MpmCore[T]; dt: T)` (standalone full substep for widget tests/examples)
  - `totalMpmMomentum*[T](core: MpmCore[T]): tuple[linMom, angMom: MpmVec3[T]]`, `totalMpmKineticEnergy*[T](core: MpmCore[T]): T`
- **Gate 4 Cartograph Ledger Update (in `tests/test_slice39_packaging_and_dedup.nim`):** `39 total = 20 active src/ + 1 bench = 21 live-imported, 18 deferred`.

### 3.2 Thin Adapter: `src/nim_physics/soft/mls_mpm.nim`
- Live-imports `cg/universal_mls_mpm3d_nim/src/mls_mpm3d_lib` (zero shadow duplication) and re-exports core types/builders with `Vec3[T]`/`Mat3[T]`/`Quat[T]` conversions.
- Defines `MlsMpmSystem*[T]` wrapping `core*: MpmCore[T]` plus pre-allocated coupling snapshot buffers (`snapPos`, `snapRot`, `snapInvIW`, `snapWoke`).
- Provides `initMlsMpmSystem*`, `addMpmMaterial*`, `addMpmParticle*`, `addMpmBox*`, `addMpmSphere*`, `addMpmCylinder*`, `mpmParticleCount*`, `mpmMomentum*`, `mpmKineticEnergy*`, `hashMpmSystem*` (via `determinism.nim` / `universal-fp-state-hash-nim`), and `convexShapeSdfWorld*` / `heightFieldSdfWorld*`.
- Re-exported from `src/nim_physics.nim`.

### 3.3 `PhysicsWorld[T]` Integration (`src/nim_physics/dynamics/world.nim`)
- Field `mpmSystems*: seq[MlsMpmSystem[T]]` + `addMlsMpmSystem*[T](w: var PhysicsWorld[T]; sys: sink MlsMpmSystem[T]): int32`.
- `stepMlsMpmSubstep*[T](w: var PhysicsWorld[T]; h: T)`: runs CFL substepping (`nSub = computeCflSubsteps(core, h)`, `dtSub = h / T(nSub)`) executing `p2gAndGridGravity` -> two-way Gauss-Seidel coupling (`ckConvex` + `ckCompound` + `ckHeightField`, skipping `isSensor` and layer-masked bodies, deferred `wakeIslandOf`) -> `applyDomainBoundaries` -> `g2pAndUpdateStress`.
- Hooked at all 7 substep sites in `step()` and `stepParallel()`, guarded at `world.nim:4362` (`and w.mpmSystems.len == 0`), and hashed conditionally in `worldStateHash`.

### 3.4 Runnable Example: `examples/mls_mpm_granular_coupling.nim`
- Registered in `nimble examples`: 3D Drucker–Prager granular column collapsing onto a sloped terrain / knocking over a dynamic rigid box, printing initial/final runout, rigid displacement, and particle energy bounds.

---

## 4. Frozen 10-Gate Build Slice 42 Test Plan (`tests/test_slice42_mls_mpm3d.nim`)

All 10 gates run in both `float64` and `float32`:
- **S42-1 (Exact Signed 3×3 SVD Adversarial Suite):** 1,000+ cases (identity, reflections, zero/rank-1/rank-2, extreme `1e-7..1e+7` scales, near-degenerate singular values); verify reconstruction, orthogonality, `det(U) == det(V) == +1`, and `S.x >= S.y >= |S.z|`.
- **S42-2 (Free-Space APIC Momentum Conservation):** Off-center colliding elastic cubes; verify linear & total APIC angular momentum conserved to machine precision (`< 1e-12` f64, `< 1e-4` f32).
- **S42-3 (1-SVD/step Post-G2P Yield-Surface Invariant):** Impacting Von Mises, Snow, and Drucker–Prager blocks through `PhysicsWorld[T].step()`; verify `maxYieldExcess <= 1e-12` (f64) / `1e-5` (f32) immediately post-step.
- **S42-4 (Two-Way Rigid Coupling Conservation & Sensor Isolation):** End-to-end `PhysicsWorld[T].step()` zero-g impact with `skSphere`, rotated `skBox`, rotated `skCapsule`, rotated 2-child `ckCompound`, and overlapping `isSensor = true` body; verify combined `|dP|` to machine precision, isotropic `|dL|` to machine precision, non-zero rigid impulse, and zero sensor effect.
- **S42-5 (Adversarial Mass-Ratio Sweep):** `m_rigid / m_mpm in {0.1, 0.5, 1.0, 10.0, 100.0}` through `PhysicsWorld[T].step()`; verify finite velocities, `|dP|` conservation, and monotonic impulse response.
- **S42-6 (Sleep Wake-on-Impulse & Gravity Bed Support):** Sleeping dynamic sphere woken by MPM impact; 2 kg dynamic sphere dropped onto elastic MPM bed settles smoothly without tunneling.
- **S42-7 (`ckHeightField` O(1) Terrain SDF Coupling):** Drucker–Prager granular sand sliding down a sloped `HeightField[T]` ramp through `PhysicsWorld[T].step()`; verify down-slope displacement and zero tunneling (`minPhi >= -h`).
- **S42-8 (Snow Splat vs Elastic Rebound & Von Mises Ductile Flattening):** Verify Snow plastic hardening (`minJp < 0.7`, permanent flattening) vs Elastic recovery, and Von Mises ductile flattening (`> 35%`) with volume preservation (`|meanDetF - 1| < 0.05`).
- **S42-9 (3D Drucker–Prager Granular Column Collapse Sweep):** $\phi_f \in \{20^\circ, 30^\circ, 40^\circ\}$ through `PhysicsWorld[T].step()`; verify strictly monotonic decrease in normalized runout $(R_{95}-R_0)/R_0$ and strictly monotonic increase in apex height $H_{95}$ and effective slope $\theta_{\text{eff}}$.
- **S42-10 (Bit-Exact `step() == stepParallel(T1/T4/T8)`, `ARC == ORC`, Zero-Alloc & `nimble verify_pkg`):** Multi-island coupled world produces identical `worldStateHash()` across `step()`, `stepParallel(1/4/8)`, `--mm:arc`, and `--mm:orc`, with `0` steady-state allocations (`-d:nimAllocStats`), plus green `nimble test`, `nimble examples`, and `nimble verify_pkg`.
