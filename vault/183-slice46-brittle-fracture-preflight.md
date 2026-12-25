# Build Slice 46 Pre-Flight Spec Freeze: 3D Brittle Fracture & Convex Voronoi Fragmentation (Cycle 182, Slot 2)

- **Cycle:** 182 (Slot 2 — Pre-Flight API & Test-Plan Spec Freeze, Even Creative Physics Track)
- **Date:** 2026-12-24
- **Target Build Slice:** Build Slice 46 (Cycle 183, Slot 3)
- **Predecessors:** `vault/181-slice46-brittle-fracture-and-convex-voronoi.md` (Slot 0), `vault/182-slice46-fracture-world-coupling-and-failure-mechanics.md` (Slot 1)
- **Cartograph Plan:** Extract NEW zero-dependency pure-Nim widget `universal-convex-fracture3d-nim` v1.0.0 into `cg/universal_convex_fracture3d_nim/`, live-imported via thin adapter `src/nim_physics/fracture/brittle_fracture.nim` (zero shadow duplication; Gate 4 ledger advances `41 total / 23 active -> 42 total / 24 active`).

---

## 1. Live Codebase Audit & Resolution of the 3 Slot-1 Traps

### 1.1 Trap #1 (SOLVED WITH ZERO NEW FIELDS): TGS_Soft `substeps > 1` Speculative-Contact Impulse Wipe
Audited every occurrence of `normalImpulse`, `totalNormalImpulse`, and `resetContactImpulses` across `src/nim_physics/dynamics/solver.nim`, `solver_simd.nim`, and `world.nim`:
- **Key finding:** `SolverPoint[T].totalNormalImpulse` (scalar, `solver.nim:49`) and `WideContactPoint[T].totalNormalImpulse` (wide-4 SIMD, `solver_simd.nim:20`) **already exist**, are already updated on every solve iteration (`max(totalNormalImpulse, newN)` at `solver.nim:297` and `solver_simd.nim:321`), and are already unpacked back to `w.scratch.contacts` in `unpackColorBucketsWide4` (`solver_simd.nim:479`)!
- **Why `ContactEvent.totalNormalImpulse` was `0` on speculative impacts:** `warmStartOneContact` (`solver.nim:198`) resets `pt.normalImpulse = T(0)` on substeps `1..substeps-1` when `sep0 > 0`, and `collectContactEvents` (`world.nim:2467-2478`) read `pt.normalImpulse` instead of `max(pt.normalImpulse, pt.totalNormalImpulse)`. Meanwhile `applyRestitutionOneContact` (`solver.nim:385`) and `applyRestitutionWide4` (`solver_simd.nim:423`) applied `dLambda` without adding it to `totalNormalImpulse`.
- **Frozen Zero-Overhead Fix (no new struct fields, no touching 7 substep loops):**
  1. `solver.nim:399` (`applyRestitutionOneContact`): inside `if dLambda > T(0):`, add `c.points[pi].totalNormalImpulse += dLambda`.
  2. `solver_simd.nim:433` (`applyRestitutionWide4`): add `w.points[pi].totalNormalImpulse = w.points[pi].totalNormalImpulse + dL`.
  3. `world.nim:2467-2478` (`collectContactEvents`): compute `let ptImp = max(pt.normalImpulse, pt.totalNormalImpulse)` and use `ptImp` for `touchCount`, `totalImp`, and `weightedPt`.
- **Safety proof:** `totalNormalImpulse` is never read after `applyRestitution`, warm-start cache (`world.nim:2628`) still persists `pt.normalImpulse` unchanged, and existing `worldStateHash` trajectories across Slices 1–45 remain 100% bit-exact.

### 1.2 Trap #2 (EXACT ZERO-COPY SITE LIST): `skConvexHull` `BodySim` Value Copies Under `--mm:arc`/`--mm:orc`
Audited every `let sim = w.arena.sims[...]` and `let shapeA/B = ...` copy across `world.nim` and `solver.nim`. Under ARC/ORC, value-copying `BodySim[T]` or `ConvexShape[T]` deep-copies `vertices: seq[Vec3[T]]` and `hullTris: seq[array[3, int32]]` on every step for `skConvexHull` bodies:
- **Hot-path sites to refactor to `unsafeAddr` / direct indexing in Slice 46:**
  1. `world.nim:319` (`computeBodyAabb`)
  2. `world.nim:2002, 2006, 2029, 2074` (`evalCcdPair`)
  3. `world.nim:2272, 2350-2351, 2430-2431` (CCD pair filtering & `keepSleepingContactPair`)
  4. `solver.nim:109-110` (`prepareContact`)
- **Verification target:** `skConvexHull` rigid bodies achieve `0.00 Allocs/step` under `-d:nimAllocStats` and `nimble bench_allocs`.

### 1.3 Trap #3 & Exact Zero-Momentum Blast Projection + Anchored Static-to-Dynamic Wall Fracture
- **`skinInset = T(0)` default:** Exact watertight fragment hulls preserve angular momentum to `4.25e-16` (`f64`) / `5.91e-7` (`f32`).
- **Exact 6-DoF Zero-Momentum Blast Projection (verified live on Nim 2.4.4):**
  - Subtract CoM mean velocity `vMean = (sum m_k u_k) / M` so `sum m_k u_k = 0`.
  - Compute orbital inertia tensor `I_orb = sum m_k (|r_k|^2 I_3 - r_k r_k^T)` and residual `L_orb = sum m_k (r_k x u_k)`; solve `I_orb * wCorr = L_orb` via exact 3×3 cofactor inverse and subtract `wCorr x r_k`.
  - **Measured probe results (8 asymmetric fragments, off-center radial blast):**
    - `f64`: `|dP| = 3.886e-16`, `|dL| = 6.568e-16`, `KE_blast = 115.7754 J`
    - `f32`: `|dP| = 1.909e-06`, `|dL| = 4.466e-07`, `KE_blast = 115.7754 J`
- **Anchored Static-to-Dynamic Wall Fracture:**
  - `BrittleBodyDesc[T]` includes optional `anchorPlaneNormal: Vec3[T] = zeroVec3[T]()` and `anchorPlaneDist: T = T(0)`.
  - When `lengthSq(anchorPlaneNormal) > T(0)`, any fragment whose world CoM satisfies `dot(anchorPlaneNormal, worldCom) <= anchorPlaneDist` spawns as `btStatic` (foundation/frame anchored), while all unanchored fragments spawn as `btDynamic` with optional outward spall velocity `staticBlastSpeed`.
- **Conditional `worldStateHash`:**
  - In `world.nim:worldStateHash`, append:
    ```nim
    if w.fractureSystem.enabled and w.fractureSystem.bodies.len > 0:
      hashFractureSystem(h, w.fractureSystem)
    ```
  - Guarantees **100% bit-exact preservation** of all existing Slice 1–45 hashes when fracture is inactive, while hashing active fracture state (`generation`, `cooldown`, `nextSeed`, `totalEvents`) when active.

---

## 2. Frozen Cartograph Widget API: `universal-convex-fracture3d-nim` v1.0.0

- **Path:** `cg/universal_convex_fracture3d_nim/src/convex_fracture3d_lib.nim`
- **Dependencies:** Zero external dependencies (pure Nim `std/[math, algorithm, tables]`; self-contained `CfVec3[T]`, `CfQuat[T]`, Duff ONB, Kallay signed-tetrahedron mass/CoM/inertia + cyclic Jacobi 3×3 eigensolver with `det = +1`, SplitMix64 PRNG).
- **Generic precision:** `T: SomeFloat` (`float32` and `float64`).
- **Frozen Public Types & Procedures:**
  - `CfVec3*[T: SomeFloat]`, `CfQuat*[T: SomeFloat]`, `CfPolyFace*`, `CfConvexPolyhedron*[T: SomeFloat]`
  - `CfSeedMode* = enum cfsmUniform, cfsmImpactRadial, cfsmPlaneSlice`
  - `CfVoronoiConfig*[T: SomeFloat]`: `seedMode`, `fragmentCount`, `seed`, `impactLocal`, `radialPower` (default `2.0`), `radialFraction` (default `0.75`), `sliceNormal`, `density`, `minFragmentVolume`, `skinInset` (default `0.0`)
  - `CfFragment*[T: SomeFloat]`: `poly`, `hullTris`, `mass`, `volume`, `surfaceArea`, `localCom`, `principalInertia`, `principalRot`
  - `CfFractureResult*[T: SomeFloat]`: `fragments: seq[CfFragment[T]]`, `totalMass`, `totalVolume`, `crackArea`, `parentArea`
  - `makeBoxPolyhedron*[T]`, `makeConvexPolyFromHull*[T]`, `polyEulerCharacteristic*[T]`, `polyMassProperties*[T]`
  - `clipHalfSpace*[T](p, nRaw, dRaw): CfConvexPolyhedron[T]`
  - `generateVoronoiSeeds*[T](p, cfg): seq[CfVec3[T]]`
  - `voronoiFracturePolyhedron*[T](p, cfg): CfFractureResult[T]`
  - `griffithSurfaceEnergy*[T](gc, crackArea): T`
  - `availableImpactEnergy*[T](totalImpulse, approachSpeed, parentMass, restitution): T`
  - `projectZeroMomentumBlast*[T](masses, relPos, rawVel, maxBlastEnergy = T(-1)): seq[CfVec3[T]]`

---

## 3. Frozen Engine Integration & Public API

1. **Thin Zero-Duplication Adapter (`src/nim_physics/fracture/brittle_fracture.nim`):**
   - Live-imports `cg/universal_convex_fracture3d_nim/src/convex_fracture3d_lib`.
   - Provides engine-native `Vec3[T]`/`Quat[T]`/`ConvexShape[T]` conversions, `BrittleBodyDesc[T]`, `BrittleBodyEntry[T]`, `FractureEvent[T]`, `BrittleFractureSystem[T]`, `initBrittleFractureSystem[T]()`, `hashFractureSystem[T](h, sys)`.
   - Default `BrittleBodyDesc[T]`: `impulseThreshold`, `fractureToughnessGc` (default `0`), `density` (default `2500`), `fragmentCount` (default `12`), `seedMode` (default `cfsmImpactRadial`), `radialPower` (default `2.0`), `blastSpeed` (default `0`), `staticBlastSpeed` (default `0`), `maxGeneration` (default `2`), `minFragmentMass` (default `0.05`), `minFragmentVolume` (default `1e-5`), `cooldownSteps` (default `5`), `skinInset` (default `0`), `seed` (default `0x51C346'u64`), `anchorPlaneNormal` (default zero), `anchorPlaneDist` (default `0`), `poly` (auto-built from `skBox` or `skConvexHull` if empty).
2. **`PhysicsWorld[T]` Coupling (`src/nim_physics/dynamics/world.nim`):**
   - Field: `fractureSystem*: BrittleFractureSystem[T]`.
   - Public API: `registerBrittleBody`, `unregisterBrittleBody`, `clearBrittleFracture`, `fractureEvents` (lent accessor), `brittleBodyCount`.
   - Execution choke point: `w.stepBrittleFracture()` called inside `finishStepPostSolve(dt)` right after `collectContactEvents()` and breakable joints -> guarantees bit-exact `S == T1 == T4 == T8` across `step()` and `stepParallel()`, with `(0, 0)` steady-state allocs when idle or below threshold.
   - Re-exported from `src/nim_physics.nim`.
3. **Example & Benchmark:**
   - Runnable example: `examples/brittle_fracture.nim` (projectile shattering an anchored concrete wall + falling glass slab multi-generation shatter, verified via `nimble examples`).
   - Benchmark scene: add `brittle_fracture_world` (steady-state pre-threshold convex-hull brittle bodies + active fracture burst) to `benchmarks/bench_suite.nim`.

---

## 4. Frozen 10-Gate Verification & Adversarial Test Plan (`tests/test_slice46_brittle_fracture.nim`)

| Gate | Description | Pass Criteria (`f64` / `f32`) |
|---|---|---|
| **S46-1** | Exact half-space clipping, Euler $\chi = V - E + F = 2$, degenerate vertex/edge/coplanar cuts | 100% $\chi = 2$, exact clipped volumes `<= 1e-13` / `1e-5` |
| **S46-2** | Bounded 3D Voronoi tessellation ($K \in \{2, 8, 16, 32, 64\}$) | 100% $\chi = 2$; $\Delta V, \Delta\text{CoM}, \Delta\mathbf{I}_{\text{Steiner}} \le 10^{-13}$ / $10^{-5}$ |
| **S46-3** | Impact-radial seeding (`cfsmImpactRadial`) + plane-slice (`cfsmPlaneSlice`) | Near-impact 4 shards `>= 3×` smaller than distal 4 shards; plane-slice exact 2-half split |
| **S46-4** | Zero-momentum 6-DoF blast projection (`blastSpeed > 0`) | `|dP| <= 1e-13` / `1e-4`, `|dL| <= 1e-13` / `1e-4`, `KE_blast > 0` |
| **S46-5** | End-to-end `PhysicsWorld[T].step()` dynamic projectile vs brittle block (`substeps = 4`, `e = 0.3`) | Speculative impact triggers fracture via `totalNormalImpulse`; $\Delta M, \Delta\mathbf{P}, \Delta\mathbf{L} \le 10^{-13}$ / $10^{-4}$; stable settling |
| **S46-6** | End-to-end static-to-dynamic anchored wall fracture (`anchorPlaneNormal = (0,1,0)`) | Anchored base shards remain `btStatic`, unanchored upper shards become `btDynamic` and scatter cleanly |
| **S46-7** | Multi-generation recursive fracture (falling glass slab gen 0 -> gen 1 -> gen 2) | Respects `cooldownSteps = 5`, `maxGeneration = 2`, `minFragmentMass` cap; no runaway debris |
| **S46-8** | Sub-threshold & Griffith energy-gated non-fracture + `0.00 Allocs/step` (`skConvexHull` & `skBox`) | `E_avail < G_c A_crack` blocks fracture; `(0, 0)` steady-state allocs under `-d:nimAllocStats` |
| **S46-9** | Adversarial parameter sweep (scales `0.2..4.0 m`, speeds `2..60 m/s`, mass ratios `0.05..20×`, `K = 4..32`) | 0 NaN/Inf, 0 non-convex/degenerate hulls, bounded post-shatter energy across `f64` & `f32` |
| **S46-10** | Bitwise determinism `S == T1 == T4 == T8` & `ARC == ORC`, Gate 4 ledger (`42/24`), `nimble examples`, `nimble bench_allocs`, `nimble verify_pkg` | Exact hash match across serial/parallel/ARC/ORC; all 47+ test suites, 8 examples, `bench_allocs`, and 3/3 `verify_pkg` modes PASS |
