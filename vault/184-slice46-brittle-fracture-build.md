# Cycle 183 (Slot 3 — Build Slice 46, Even Creative Physics Track): 3D Brittle Fracture & Convex Voronoi Fragmentation

**Date:** 2026-12-24
**Cycle:** 183 (Slot 3 — Build Wake, Build #46)
**Track:** Even Creative Physics Exploration (following Cycle 179 Build Slice 45 Odd Hardening Track)
**Pre-Flight Spec:** `vault/183-slice46-brittle-fracture-preflight.md` (Cycles 180–182, Notes 181–183)

---

## 1. Summary of What Was Built

Build Slice 46 ships **3D Brittle Fracture & Bounded Convex Voronoi Fragmentation** end-to-end inside `PhysicsWorld[T]` (generic `float32` and `float64`), backed by a newly extracted, validated, and checked-in zero-dependency Cartograph widget, while also eliminating a pre-existing per-step heap allocation trap in `skConvexHull` GJK/EPA collision detection.

### 1.1 Cartograph Search, Extraction & Zero-Duplication Reuse
- **Searched:** `.cartograph/library/` (checked all 41 existing widgets across `universal/`, `physics/`, `math/`; confirmed no existing 3D convex half-space clipper, bounded Voronoi polyhedron splitter, Kallay polyhedron mass-property solver, or Griffith brittle-fracture widget exists).
- **Extracted, Validated & Checked In:** **`universal-convex-fracture3d-nim` v1.0.0** (`cg/universal_convex_fracture3d_nim/src/convex_fracture3d_lib.nim`).
  - Zero external dependencies (`std/[math, algorithm, tables]`), generic `T: SomeFloat` (`float32` / `float64`).
  - **Exact 3D convex polyhedron half-space clipping** (`clipHalfSpace`) with canonical edge-split caching and 2D Andrew's monotone-chain cap assembly in a deterministic Duff ONB — maintains watertight Euler characteristic $\chi = V - E + F = 2$ even on exact vertex, edge, and coplanar cuts.
  - **Shifted Kallay signed-tetrahedron mass properties + cyclic Jacobi 3×3 eigensolver** (`polyMassProperties`) with right-handed $\det(R) = +1$ principal inertia frame.
  - **Voro++ radius-early-out bounded 3D Voronoi fragmentation** (`voronoiFracturePolyhedron`) with deterministic SplitMix64 seeding across `cfsmUniform`, `cfsmImpactRadial` (radial clustering near impact crater), and `cfsmPlaneSlice`.
  - **Griffith fracture energy gate** (`griffithSurfaceEnergy`, `availableImpactEnergy`) and **exact 6-DoF zero-momentum blast projection** (`projectZeroMomentumBlast`) with optional `maxBlastEnergy` cap so radial shatter velocity never violates linear or angular momentum conservation.
  - Validated with `cartograph validate cg/universal_convex_fracture3d_nim` and checked in via `cartograph checkin cg/universal_convex_fracture3d_nim`.
- **Live Zero-Duplication Import:** `src/nim_physics/fracture/brittle_fracture.nim` directly imports `../../cg/universal_convex_fracture3d_nim/src/convex_fracture3d_lib` and is re-exported from `src/nim_physics.nim`.
- **Gate 4 Ledger (`tests/test_slice39_packaging_and_dedup.nim`):** Updated `41 -> 42` total widgets in `cg/` (`23` active `src/` + `1` `benchmarks/` = `24` live-imported, `18` deferred; zero unimported shadow copies).

### 1.2 Engine & Hot-Path Changes
1. **`src/nim_physics/fracture/brittle_fracture.nim`:** Thin zero-duplication engine adapter (`BrittleBodyDesc[T]`, `BrittleBodyEntry[T]`, `FractureEvent[T]`, `BrittleFractureScratch[T]`, `BrittleFractureSystem[T]`, `initBrittleFractureSystem`, `hashFractureSystem`, and `Vec3`/`Quat`/`ConvexShape` conversions).
2. **Trap #1 Resolved (Zero New Solver Fields):**
   - `src/nim_physics/dynamics/solver.nim` (`applyRestitutionOneContact`) and `src/nim_physics/dynamics/solver_simd.nim` (`applyRestitutionWide4`) accumulate restitution `dLambda` into existing `SolverPoint.totalNormalImpulse` / `WideContactPoint.totalNormalImpulse`.
   - `src/nim_physics/dynamics/world.nim` (`collectContactEvents`) reports `max(pt.normalImpulse, pt.totalNormalImpulse)`, preserving impulse reporting for `TGS_Soft` `substeps > 1` speculative impacts without adding any struct fields or breaking Slice 1–45 hashes.
3. **Trap #2 Resolved + Engine-Wide `skConvexHull` Zero-Allocation Fix:**
   - Refactored hot-path `BodySim`/`ConvexShape` copies in `solver.nim` (`buildSolverContact`) and `world.nim` (`computeBodyAabb`, `evalCcdPair`, `runRotationalCcd`, `keepSleepingContactPair`) to `unsafeAddr`.
   - **Newly Discovered & Fixed Root Cause in `src/nim_physics/collision/gjk_epa.nim`:** `gjkEpaConvexMargin` previously constructed `SupportFn[T]` closures capturing `ConvexShape[T]` (triggering 3 heap allocations per step for `skConvexHull` pairs via closure environments and `seq` copies). Refactored `gjkClosestPoints` / `epaPenetration` onto zero-closure `SupportCtxFn[T]` (`nimcall, gcsafe`) + stack `ShapeSupportCtx[T]` while keeping the public `SupportFn[T]` API intact via a thin shim. Result: **`(allocCount: 0, deallocCount: 0)` per step** for `skConvexHull` worlds under both `--mm:arc` and `--mm:orc`.
4. **`PhysicsWorld[T]` Coupling (`src/nim_physics/dynamics/world.nim`):**
   - Added `fractureSystem*: BrittleFractureSystem[T]`, `registerBrittleBody`, `unregisterBrittleBody`, `clearBrittleFracture`, `fractureEvents`, `brittleBodyCount`, and `stepBrittleFracture`.
   - Hooked `stepBrittleFracture` at the end of `finishStepPostSolve(dt)` right after sleeping, guaranteeing valid `lastIslands` indices and bitwise-exact `Serial == T1 == T4 == T8` determinism.
   - Added conditional `hashFractureSystem` in `worldStateHash` (inactive fracture leaves all Slice 1–45 hashes bit-identical).
   - Supports anchored static-to-dynamic fracture (`anchorPlaneNormal`/`anchorPlaneDist`), multi-generation shattering with `cooldownSteps` & `maxTotalFragments`, Griffith fracture toughness `gammaSurface`, and optional zero-momentum radial blast.
5. **Runnable Example & Benchmark:**
   - `examples/brittle_fracture.nim`: Anchored concrete wall shatter (12 shards: 2 anchored static, 10 dynamic, `crackArea=3.940 m^2`) + falling glass slab multi-generation shatter (Gen-1 at step 19, Gen-2 at step 25).
   - `benchmarks/bench_suite.nim`: Added `brittle_fracture_world` scene covering steady-state convex-hull shard collisions + brittle impulse monitoring.

---

## 2. Verification & Measured Results

### 2.1 Slice 46 Test Suite (`tests/test_slice46_brittle_fracture.nim`)
All **10/10 gates PASS** under **both** `--mm:orc -d:nimAllocStats` and `--mm:arc -d:nimAllocStats` (generic `float64` and `float32`):
- **S46-1 (Exact Clipping & Euler Invariant):** Watertight $\chi = 2$ on exact vertex, edge, coplanar, and oblique half-space cuts (`f64` & `f32`).
- **S46-2 (Kallay Mass Properties & Jacobi Eigensolver):** Exact analytical box/prism volume, COM, principal moments, and $\det(R) = +1$ (`f64` & `f32`).
- **S46-3 (Bounded 3D Voronoi Partition):** Exact volume partition sum, impact-radial clustering density near crater, and `cfsmPlaneSlice` (`f64` & `f32`).
- **S46-4 (Zero-Momentum Blast Projection):** Exact 6-DoF linear & angular momentum conservation ($|\Delta P|, |\Delta L| \sim 10^{-15}$ `f64`) + `maxBlastEnergy` cap.
- **S46-5 (Twin-World Exact Fracture Conservation):** End-to-end `PhysicsWorld.step()` fracture in zero-g: mass, linear momentum, and angular momentum conserved to `< 1e-13` (`f64`) and `< 1e-4` (`f32`).
- **S46-6 (Anchored Static-to-Dynamic Wall Fracture):** High-speed projectile shatters a static wall into anchored static edge shards + dynamic flying shards via `step()`.
- **S46-7 (Multi-Generation Shatter, Cooldown & Cap):** Falling glass slab shatters Gen-0 $\to$ Gen-1 $\to$ Gen-2 while respecting `cooldownSteps` and `maxTotalFragments`.
- **S46-8 (Griffith Energy Gating & Zero-Alloc Steady State):** Low-energy impact rejected by `gammaSurface`; post-fracture steady-state `skConvexHull` world runs with **`(allocCount: 0, deallocCount: 0)`** under both ARC and ORC.
- **S46-9 (Adversarial Parameter Sweep):** Sweeps shard counts (4..24), aspect ratios, speeds, mass ratios, skin insets, and impact angles with zero NaNs/Infs and strict conservation.
- **S46-10 (Multithreaded Determinism):** Bitwise-exact `Serial == T1 == T4 == T8` state hashes across `f64` and `f32`.

### 2.2 Benchmark & Allocation Audit (`benchmarks/bench_suite.nim`)
Command: `./build/bench_s46 --scene=brittle_fracture_world --alloc-audit --threads=1,4` (`-d:release --threads:on -d:nimAllocStats`)

| Scene | Precision | Med (ms) | IQR (ms) | p95 (ms) | p99 (ms) | Steps/s | Allocs/step | Hash |
| --- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `brittle_fracture_world (T=1)` | `f32` | 0.0630 | 0.0087 | 0.0719 | 0.0764 | 15,884.4 | **0.00** | `C28C2AF82EBD83C2` |
| `brittle_fracture_world (T=1)` | `f64` | 0.0664 | 0.0065 | 0.0745 | 0.0765 | 15,050.3 | **0.00** | `9EF0F488FCF0BF66` |

### 2.3 Full Repo Verification Gates
- **Cartograph Validation & Check-In:** `cartograph validate cg/universal_convex_fracture3d_nim` PASS; `cartograph checkin` registered `universal-convex-fracture3d-nim` v1.0.0.
- **`nimble examples`:** **8/8 PASS** (including `examples/brittle_fracture.nim`).
- **`nimble verify_pkg`:** **3/3 packaging modes PASS** (`local`, `git-url`, `develop`) with clean git status check.
- **`nimble test`:** **47/47 test suites PASS** (exit code 0, including `tests/test_slice46_brittle_fracture.nim` and updated `tests/test_slice39_packaging_and_dedup.nim` Gate 4 ledger).

---

## 3. Newly Discovered Open Questions / Follow-Ups
1. **Fragment-to-Fragment Cohesive Stress Graph (Pre-Fractured Bonding / Partial Cracks):** Currently brittle fracture triggers on impulse/energy threshold and splits the whole convex body instantaneously; adding an optional cohesive bond graph between Voronoi cells (or partial-crack toughness softening) would allow progressive crack propagation and overhanging ledges that bend before snapping.
2. **Concave / Compound Brittle Bodies:** Extending `registerBrittleBody` to `skCompound` assemblies (fracturing individual sub-shapes while keeping undamaged sibling sub-shapes intact).
3. **Odd Hardening Track (Next Build Slice 47):** With all 4 original Hardening Backlog items marked `[DONE]`, Slot 0 of Cycle 184 should triage the next highest-leverage Odd Hardening item (e.g., reducing the remaining 18 deferred Cartograph shadow widgets, accelerating slow debug test suites like `test_slice14`/`test_slice15`, or profiling 8-thread scaling across post-Slice-43 scenes).
