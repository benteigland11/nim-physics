# 175 — Build Slice 44 Pre-Flight Spec Freeze: 3D Electromagnetics & Magneto-Mechanical World Coupling (Cycle 174, Slot 2)

**Date:** 2026-12-24 (UTC) / 2026-12-24 (UTC-6)  
**Cycle:** 174 (Slot 2 — Pre-Flight Spec Freeze, Even Creative Physics Exploration Track)  
**Target Build Slice:** Build Slice 44 (Cycle 175, Slot 3)  
**Live Pre-Flight Prototype:** `vault/prototypes/cycle174_slice44_preflight_proto.nim`

---

## 1. Live Codebase Audit & Integration Traps Resolved

Direct inspection of `src/nim_physics/dynamics/world.nim`, `src/nim_physics/soft/mls_mpm.nim`, `src/nim_physics.nim`, and `tests/test_slice39_packaging_and_dedup.nim` caught **5 concrete integration traps** before Build Slice 44 begins:

1. **Trap A — Live Substep Pose & Inertia (`deltaPos`, `deltaRotVec`):** Inside `PhysicsWorld.step`'s substep loop (`s in 0 ..< substeps`), `w.arena.sims[i].pos` and `rot` are NOT committed until `finishStepPostSolve`. Reading `sims[i].pos` directly would leave $1/r^4$ and $1/z^4$ EM forces stale across substeps `1..substeps-1`.  
   - **Resolution:** `stepEmSubstep(w, h)` computes live substep pose `posCur = sims[i].pos + states[i].deltaPos`, `rotCur = normalize(quatFromRotationVector(deltaRotVec) * sims[i].rot)` (fast-pathed when `lengthSq(deltaRotVec) == 0`), and live world inverse inertia `invInertiaWorldCur(rotCur, invInertiaBody)` — matching `integrateBodyForces` (lines 1511–1515).
2. **Trap B — All 7 Substep Sites + `substepTeamWorker` Barrier for `S == T1 == T4 == T8`:** In `stepParallel`, the `canIntraPar` path executes `integrateBodyForces -> warmStart -> solveBias -> integrateBodyPosition -> solveRelax` inside `substepTeamWorker[T]` (lines 4300–4320). Running `stepEmSubstep` after `parallelTeam` would desync `stepParallel` from serial `step`.  
   - **Resolution:** Insert `if w.emSystem.isActive(): w.stepEmSubstep(h)` immediately after `integrateBodyForces` and before `warmStartContacts` in all **4 serial substep loops** (`soCanonical`, `soColoredScalar`, `soColoredSimd` wide4, `soColoredSimd` scalar fallback) and **2 non-team parallel loops** (`soCanonical`, `else`), AND inside `substepTeamWorker[T]` right after the `integrateBodyForces` barrier (line 4319):
     ```nim
     if w[].emSystem.isActive():
       if tid == 0:
         w[].stepEmSubstep(h)
       bar[].wait(sense)
     ```
   - Guard island-parallel dispatch (line 4651) with `and not w.emSystem.isActive()` because long-range $1/r^3$ dipole–dipole and coil couplings span distinct contact islands.
3. **Trap C — Island Sleeping & Wake Semantics:** Unconditionally waking sleeping magnetic bodies whenever $|\mathbf{F}_{\text{EM}}|/m > \text{thresh}$ would prevent resting magnet stacks from ever sleeping (identical to gravity).  
   - **Resolution:** (i) Skip dipole–dipole pair if BOTH bodies are sleeping; (ii) when an **awake** dipole A interacts with a **sleeping** dipole B and `|F_B|*invMass_B > wakeAccelThreshold` or `|invI_B*tau_B| > wakeAngAccelThreshold`, call `w.wakeBody(hB)`; (iii) mutators (`setLoopCurrent`, `setUniformB`, `setDipoleMoment`, `addDipole`, `addCircularLoop`, `addCurrentSegment`, `addConductingSheet`) wake dynamic bodies carrying dipoles/conductors.
4. **Trap D — Exact Newton-III Linear & Angular Reactions on Dynamic Coils & Sheets:** When a circular loop, filament segment, or conducting sheet is attached to a dynamic body B (`body != InvalidBodyHandle`), applying force $\mathbf{F}_i$ and torque $\boldsymbol{	au}_i$ to dipole A at $\mathbf{r}_i$ without the reaction on B violates momentum conservation.  
   - **Resolution:** Apply `F_B = -F_i` and `tau_B = -tau_i - cross(r_i - r_B, F_i)` to body B, and evaluate thin-sheet relative velocity at the dipole projection point $\mathbf{r}_p = \mathbf{r}_i - z\hat{\mathbf{n}}$: $\mathbf{v}_{\text{rel}} = \mathbf{v}_i - (\mathbf{v}_B + \boldsymbol{\omega}_B \times (\mathbf{r}_p - \mathbf{r}_B))$.
5. **Trap E — Conditional `worldStateHash` & Gate 4 Cartograph Ledger:**  
   - `worldStateHash` hashes `w.emSystem` ONLY when `w.emSystem.isActive()` (preserving 100% bitwise compatibility with all Slice 1–43 hashes).  
   - `tests/test_slice39_packaging_and_dedup.nim` Gate 4 explicitly asserts `allWidgets.len == 39` and `20 active src/ + 1 bench = 21 live-imported`; Build Slice 44 must update Gate 4 to `40` total / `22` live-imported (`21 active src/ + 1 bench`, `18` deferred).

---

## 2. Frozen API Specification

### 2.1 New Cartograph Widget: `universal-electromagnetics3d-nim` v1.0.0
- **Location:** `cg/universal_electromagnetics3d_nim/src/electromagnetics3d_lib.nim` (zero external deps, `import std/math` only, generic `T: SomeFloat`, self-contained `EmVec3[T]` & column-major `EmMat3[T]`).
- **Frozen Exports:**
  - Constants: `EmMu0*`, `EmMu0Over4Pi*`, `EmSpeedOfLight*`
  - Types: `EmVec3*[T]`, `EmMat3*[T]`, `EmDipolePairResult*[T]`, `EmEddySheetResult*[T]`, `EmCoilLoopSpec*[T]`
  - Math/Elliptic: `ellipticKE*[T](m: T): tuple[K, E: T]`
  - Magnetostatics + Analytical Jacobians:
    - `dipoleFieldAndJacobian*[T](r, rSrc, mSrc: EmVec3[T]; softening = T(0)): tuple[B: EmVec3[T], J: EmMat3[T]]`
    - `dipolePairInteract*[T](rA, mA, rB, mB: EmVec3[T]; softening = T(0)): EmDipolePairResult[T]`
    - `biotSavartSegmentAndJacobian*[T](r, p0, p1: EmVec3[T]; current: T; coreRadius = T(0)): tuple[B: EmVec3[T], J: EmMat3[T]]`
    - `biotSavartCircularLoopAndJacobian*[T](r, center, axis: EmVec3[T]; radius, current: T): tuple[B: EmVec3[T], J: EmMat3[T]]`
    - `solenoidLoops*[T](center, axis: EmVec3[T]; radius, length, current: T; turns: int): seq[EmCoilLoopSpec[T]]`
    - `helmholtzPair*[T](center, axis: EmVec3[T]; radius, current: T): array[2, EmCoilLoopSpec[T]]`
    - `maxwellGradientPair*[T](center, axis: EmVec3[T]; radius, current: T): array[2, EmCoilLoopSpec[T]]`
  - Eddy Currents:
    - `eddyThinSheetClosedForm*[T](m: EmVec3[T]; z: T; v, nHat: EmVec3[T]; v0: T; softening = T(0)): EmEddySheetResult[T]`
    - `eddySphereExpEuler*[T](omega, B: EmVec3[T]; sigma, radius, inertia, dt: T): EmVec3[T]`
  - Charged-Particle Pushers:
    - `stepBoris*[T](x, v: var EmVec3[T]; qOverM: T; E, B: EmVec3[T]; dt: T)`
    - `stepHigueraCary*[T](x, u: var EmVec3[T]; qOverM: T; E, B: EmVec3[T]; dt: T; c = T(EmSpeedOfLight)): T`

### 2.2 Engine Thin Adapter: `src/nim_physics/fields/electromagnetics.nim`
- **Zero Shadow Duplication:** Live-imports `cg/universal_electromagnetics3d_nim/src/electromagnetics3d_lib as em_lib` and re-exports core types/constants; imports `../math/[scalar, vec3, mat3, quat]`, `../dynamics/arena` (`BodyHandle`, `InvalidBodyHandle`), and `../determinism` (`StateHasher`). Zero circular dependencies.
- **Types:**
  - `EmConfig*[T]`: `globalDipoleSoftening`, `enableDipoleDipole`, `enableCoilReactions`, `wakeAccelThreshold`, `wakeAngAccelThreshold`, `speedOfLight`
  - `EmRigidDipole*[T]`: `body: BodyHandle`, `momentLocal: Vec3[T]`, `softening: T`, `active: bool`
  - `EmConductingSphere*[T]`: `body: BodyHandle`, `sigma: T`, `radius: T`, `active: bool`
  - `EmConductingSheet*[T]`: `body: BodyHandle`, `localPoint, localNormal: Vec3[T]`, `v0: T`, `softening: T`, `active: bool`
  - `EmCircularLoop*[T]`: `body: BodyHandle`, `localCenter, localAxis: Vec3[T]`, `radius, current: T`, `active: bool`
  - `EmCurrentSegment*[T]`: `body: BodyHandle`, `localP0, localP1: Vec3[T]`, `current, coreRadius: T`, `active: bool`
  - `EmPusherKind*`: `epBoris`, `epHigueraCary`
  - `EmChargedParticle*[T]`: `pos, vel: Vec3[T]`, `qOverM: T`, `pusher: EmPusherKind`, `active: bool`
  - `EmSystem*[T]`: holds `cfg`, `uniformB`, `uniformE`, `dipoles`, `conductors`, `sheets`, `loops`, `segments`, `particles`, plus pre-allocated substep scratch buffers (`0 B` steady-state allocs).
- **World API (`src/nim_physics/dynamics/world.nim` + exported from `src/nim_physics.nim`):**
  - `addEmDipole*`, `setEmDipoleMoment*`, `addEmConductingSphere*`, `addEmConductingSheet*`, `addEmCircularLoop*`, `setEmLoopCurrent*`, `addEmHelmholtzPair*`, `addEmMaxwellGradientPair*`, `addEmSolenoid*`, `addEmCurrentSegment*`, `addEmChargedParticle*`, `setEmUniformFields*`, `evalEmFieldAndJacobian*`, `stepEmSubstep*`, `hashEmSystem*`.

---

## 3. Live Pre-Flight Prototype Verification (`cycle174_slice44_preflight_proto.nim`)

Compiled and run under `-d:release` across both `--mm:arc` and `--mm:orc` in `float64` and `float32` (exact bit-for-bit `ARC == ORC` match):

| Pre-Flight Sweep | `float64` (ARC == ORC) | `float32` (ARC == ORC) |
|---|---|---|
| **Sweep A:** Circular Loop Maxwell ($\nabla\cdot\mathbf{B}, \nabla\times\mathbf{B}$) + $\rho_{\text{thresh}}$ Taylor blend ($\rho/a \in [0, 5]$) | `maxDivB=4.036e-16`, `maxCurlB=0.000e+00`, `blendJump=2.494e-13` | `maxDivB=8.342e-08`, `maxCurlB=0.000e+00`, `blendJump=3.906e-06` |
| **Sweep B:** Reitz–Saslow 3D Thin Sheet ($v/v_0 \in [0, 500]$, oblique $\mathbf{m}$, `softening=0.005`) | `maxPower=0.000e+00 (<=0)`, `maxDragLiftErr=4.441e-16` | `maxPower=0.000e+00 (<=0)`, `maxDragLiftErr=1.526e-07` |
| **Sweep C:** Dipole–Dipole Newton-III Conservation ($m_B/m_A \in [0.1, 100]$) | `linErr=0.000e+00`, `angErr=1.757e-16` | `linErr=0.000e+00`, `angErr=8.903e-08` |
| **Sweep D:** Boris ($10^4$ steps) + Higuera–Cary ($\gamma \in \{1.01, 5, 50\}$) | `borisRelE=1.047e-14`, `hcRelGamma=6.040e-14` | `borisRelE=4.078e-06`, `hcRelGamma=3.357e-05` |
| **Sweep E:** Conducting Sphere Landau–Lifshitz §59 Stiff ($\Delta t/\tau \in [0.01, 100]$) | `maxPerpErr=1.776e-15` | `maxPerpErr=3.576e-07` |

---

## 4. Frozen Build Slice 44 Test, Example & Packaging Gate Plan (`Cycle 175, Slot 3`)

1. **Cartograph Widget Extraction & Check-In:** `cartograph create universal-electromagnetics3d-nim`, implement `src/`, `tests/`, `examples/`, run `cartograph validate`, `cartograph checkin`, and `cartograph install universal-electromagnetics3d-nim` into `cg/`. Update Gate 4 ledger in `tests/test_slice39_packaging_and_dedup.nim` (`39/21 -> 40/22`).
2. **10-Gate End-to-End & Adversarial Test Suite (`tests/test_slice44_electromagnetics3d.nim`)** across both `float64` and `float32`:
   - `S44-1`: AGM `ellipticKE` + circular loop off-axis/near-axis blend & Maxwell $\nabla\cdot\mathbf{B}=0, \nabla\times\mathbf{B}=0$ sweep ($\rho/a \in [0, 5]$) + Helmholtz/Maxwell coil analytical benchmarks.
   - `S44-2`: Hanson–Hirshman filament segment $\mathbf{B}, \mathbf{J}_B$ + closed square-loop curl cancellation & analytical center field.
   - `S44-3`: Plummer-softened dipole–dipole `dipolePairInteract` vs analytical $\mathbf{J}_B^T\mathbf{m}$, energy conservation, and free-space `PhysicsWorld[T].step()` momentum & angular-momentum sweep ($m_B/m_A \in \{0.1, 1, 10, 100\}$).
   - `S44-4`: End-to-end `PhysicsWorld[T].step()` Neodymium dipole spheres snapping onto GJK/EPA contact + resting stability & sleep waking on `setEmLoopCurrent`.
   - `S44-5`: Exact 3D Reitz–Saslow thin-sheet eddy braking/levitation across $v/v_0 \in [0, 500]$ + end-to-end `PhysicsWorld[T].step()` magnet flying over copper sheet (with `softening`) + dynamic movable plate Newton-III momentum conservation.
   - `S44-6`: Landau–Lifshitz §59 conducting sphere spin-down inside `PhysicsWorld[T].step()` ($2\tau..5\tau$ accuracy + stiff $\Delta t/\tau \in [20, 100]$ unconditional stability).
   - `S44-7`: Dynamic body-attached Maxwell anti-Helmholtz gradient coil Kelvin acceleration + exact Newton-III linear/angular recoil on the coil chassis inside `PhysicsWorld[T].step()`.
   - `S44-8`: Boris ($10^4$ steps energy conservation) & relativistic Higuera–Cary ($\gamma \in \{1.01, 5, 50\}$, $\mathbf{E}\times\mathbf{B}$ drift) inside `PhysicsWorld[T].step()`.
   - `S44-9`: Bitwise determinism `S == T1 == T4 == T8` across `soCanonical`, `soColoredScalar`, `soColoredSimd` + `ARC == ORC` + zero regression on Slice 1–43 hashes.
   - `S44-10`: Steady-state `0 B` heap allocations (`-d:nimAllocStats`) during coupled `PhysicsWorld[T].step()`.
3. **Runnable Example:** `examples/magneto_mechanics.nim` (Neodymium dipole snap + copper-sheet maglev braking + anti-Helmholtz coil launch) verified via `nimble examples`.
4. **Full Verification Gates:** `nimble test`, `nimble examples`, `nimble verify_pkg` (clean temp `nimble install` + external import), and `nimble bench_allocs` (`0.00` steady-state Allocs/step).
