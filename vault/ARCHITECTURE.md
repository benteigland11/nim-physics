# Architecture Blueprint

*Status: Cycle 0 / Slot 0 research synthesis (2026-12-17). Supersedes the Day 0 bootstrap sketch; the bootstrap principles are kept.*

## Core Principles

1. **3D from day 1.** Right-handed, column-vector convention: a transformed point is `M * v` (the same convention Jolt documents: "column-major vectors and matrices … TransformedPoint = Matrix * Point"). Axes are not hard-wired to Y-up or Z-up; gravity is a vector the world owns.
2. **Generic scalar precision (`T: SomeFloat`).** `float32` for real-time games, `float64` for scientific/engineering workloads. SI units (m, s, kg, rad).
3. **Layered modularity.** Each layer depends only on layers below it; a user can import `math` alone.
4. **Invariant-first testing.** Every build slice ships unit tests plus quantitative invariants (orthogonality, conservation laws, convergence order, symmetry, determinism).

## Layer Map

| Layer | Module path (planned) | Contents | Depends on |
|---|---|---|---|
| 0 Math | `src/nim_physics/math/` | `Vec3[T]`, `Mat3[T]`, `Quat[T]`, `Transform[T]` (rotation + translation), `Aabb[T]`, inertia utilities (diagonal principal inertia, `I_world = R I_body R^T`) | stdlib only |
| 1 Integration | `src/nim_physics/integrators/` | Symplectic (semi-implicit) Euler, Velocity/Störmer–Verlet, RK4 (reference), Yoshida 4th-order symplectic composition; orientation update via exponential map | math |
| 2 Geometry & collision | `src/nim_physics/geometry/`, `src/nim_physics/collision/` | Primitives (sphere, box, capsule, convex hull); analytic pair tests first; GJK distance, EPA penetration; SAT / face clipping for manifolds; broadphase (dynamic AABB tree and/or sweep-and-prune); contact manifold generation and reduction | math |
| 3 Dynamics & solvers | `src/nim_physics/dynamics/`, `src/nim_physics/solvers/` | Rigid-body storage (handle + generation arenas), sequential impulses / PGS, XPBD variant, warm starting, islands, sleeping | math, integrators, collision |
| 4 World | `src/nim_physics/world.nim` | Step orchestration, deterministic ordering, queries (ray/shape casts), event callbacks | all above |
| 5 Fields / soft bodies | `src/nim_physics/soft/` (future) | Particles, springs, XPBD cloth/soft bodies, later FEM | math, integrators |

The existing `src/nim_physics/vec3.nim` stays importable; Build Slice 1 decides whether to move it to `math/vec3.nim` with a compatibility re-export (see `001-math-and-nim-precision.md`, §9).

## Reference Engines — What We Take From Each

Facts below are from each project's own documentation or source, read on 2026-12-17.

### Jolt Physics (J. Rouwe)
Source: `Docs/Architecture.md` in jrouwe/JoltPhysics.
- Right-handed, Y-up, column vectors; recommends SI units and dynamic objects roughly 0.1–10 m.
- Broadphase is a **quad tree** (`BroadPhaseQuadTree`) over AABBs; nodes are expanded lock-free when bodies move and a tight tree is rebuilt in the background.
- Narrowphase queries use **GJK and EPA**; contact manifolds come from clipping the faces of both shapes (`ManifoldBetweenTwoFaces`), and manifolds with similar normals are merged.
- Solver: **Sequential Impulse with warm starting**, citing Erin Catto, "Modeling and Solving Constraints", GDC 2009.
- Bodies are partitioned into **islands**; an island sleeps as a unit when all its bodies are at rest.
- Precision: default `float`; `JPH_DOUBLE_PRECISION` stores positions as doubles but drops back to float where possible; docs say the double mode is "5-10% slower". Broadphase stays in float, so at ~10,000 km from the origin its resolution drops to ~1 m.
- Determinism holds only if API calls that modify the simulation happen in the same order.

**Lesson for nim-physics:** `T: SomeFloat` gives the same float32/float64 choice at compile time, but unlike Jolt we keep broadphase and velocities in `T` too, so `float64` is uniformly accurate for scientific/large-world use. Determinism must be part of the world-layer test plan (fixed iteration order, no pointer-keyed iteration).

### Rapier (dimforge)
Source: Rapier user guide "Simulation structures"; repository crate listing.
- `PhysicsWorld` owns bodies, colliders, joints, pipelines; objects live in **generational arenas** addressed by handles (index + generation).
- Separate pipelines: physics pipeline (collision detection + solver + CCD stages, each timed by counters), collision pipeline, query pipeline that **reuses the broadphase BVH**.
- `IslandManager` tracks active vs. sleeping bodies.
- Ships dedicated f64 crates (`rapier3d-f64`, `rapier2d-f64`) — precision is a crate-level choice, analogous to our generic `T`.
- Rapier uses the `glam` math library; glam constructs quaternions with `from_xyzw` and `IDENTITY = (0, 0, 0, 1)` (vector-first storage).

**Lesson:** generational handles are the right storage model for the world layer; keep query structures derived from the broadphase.

### Bullet
- `btQuaternion` derives from `btQuadWord` and stores `w` at index 3 (`getW()` returns `m_floats[3]`), i.e. vector-first storage in memory.
- Broadphase options include a dynamic bounding volume tree (`btDbvt`) and axis sweep (`btAxisSweep3`) — the two candidates for our Slot 2 comparison.

### MuJoCo (DeepMind)
Source: MuJoCo documentation, "Computation" and "Overview".
- States that semi-implicit (symplectic) Euler "is strictly better" than explicit Euler and is "standard in physics simulation"; also offers implicit-in-velocity, implicit, discrete, and RK4 integrators.
- Notes that implicitfast keeps steady spins about principal axes "almost exactly" while tumbling motion is mildly damped, and recommends **RK4** for "long-horizon energy conservation of tumbling bodies".
- Free-joint orientation is a unit quaternion; the documentation notes the free-joint quaternion is in the global frame while its rotational velocity is in the local body frame. **We must state our angular-velocity frame explicitly** (see note 001 §5).
- Ball-joint identity quaternion is stored as `(1, 0, 0, 0)` — **scalar-first** ordering, opposite of Jolt/Bullet/glam storage.

**Lesson:** provide RK4 as the accuracy reference and symplectic methods as the default; test orientation integrators on torque-free tumbling (Dzhanibekov) where frame and drift errors show.

### Hairer, Lubich & Wanner — *Geometric Numerical Integration* (Springer, 2006)
- The standard reference for symplectic and symmetric methods, their conserved modified energy, and long-term error behaviour. Slot 1 will use it for convergence-order and energy-drift test design (symplectic Euler and Störmer–Verlet are order 1 and 2; Yoshida's 1990 composition raises order by symmetric composition of lower-order symplectic steps).

## Cross-Cutting Decisions (Cycle 0)

| Decision | Choice | Rationale |
|---|---|---|
| Handedness | Right-handed | Matches Jolt, Bullet conventions and standard mechanics texts |
| Vector convention | Column vectors, `M * v` | Matches Jolt |
| Quaternion algebra | Hamilton product | Standard in graphics/physics engines |
| Quaternion storage | `(x, y, z, w)`, `w` scalar | Matches Jolt, Bullet, glam/Rapier, glTF; conversion needed only for MuJoCo-style scalar-first data |
| Math types | Plain `object` value types, `{.inline.}` funcs | Zero allocation under ARC/ORC |
| Precision | Generic `T: SomeFloat`, tolerances derived from `epsilon(T)` | One code path for f32/f64 |
| Body storage | 64-bit generational handles (`index`, `gen`) + 3-tier hot/cold split (`BodySlot` / `BodyState` <= 64B f32 / `BodySim` / `BodyMeta`) | Note 005: Rapier + Jolt + Box2D v3 synthesis; Nim ARC benchmark confirmed Hot/Cold AoS beats both Fat AoS (up to 2.18x) and full SoA |
| Default integrator | Semi-implicit (symplectic) Euler for rigid bodies; Verlet / Yoshida4 for particle & scientific modes; RK4 only as test reference | Note 002 §2 |
| Gyroscopic term | Per-world `GyroMode`: `gmImplicitEuler` (game default, Catto 2015 / Bullet), `gmSplitting` (f64 scientific default, McLachlan 1993 Lie–Poisson), `gmNone` | Note 002 §3: implicit Euler is |L|-non-increasing but lost 27% of |L| in 100 s prototype; splitting conserved |L| to 7e-15 |
| ω storage | World frame (confirmed); gyro step converts to body frame internally | Note 002 §3 |
| Code reuse | Cartograph library searched each wake; no physics widgets yet; extract integrators/gyro solver as Nim widgets after Slice 2 | Note 002 §6 |
| Broadphase | Dynamic AABB Tree (binary BVH, SAH branch-and-bound insertion, fat AABBs, local rotations, sorted canonical pair output) | Note 003 §2 (Catto GDC 2019); single structure handles pairs + raycasts, portable generic `T: SomeFloat` |
| Narrowphase | Analytic fast-paths (sphere/capsule/OBB) + GJK with convex-radius margin step + convex-hull EPA fallback | Note 003 §3 (van den Bergen 2001/2003; Jolt `GJKClosestPoint`/`EPAPenetrationDepth`) |
| Contact manifolds | SAT with face-over-edge bias + Sutherland–Hodgman clipping + 4-point area/depth reduction + feature-ID warm-start cache | Note 003 §4 (Gregorius GDC 2015; Jolt `ManifoldBetweenTwoFaces`) |
| Constraint solver | `TGS_Soft` (Soft Step): 4 substeps, per-substep warm starting, Ross Nordby / Catto soft constraints, `deltaPos` precision, relaxation pass, 2D Coulomb disk friction; XPBD reserved for Layer 5 soft bodies | Note 006 §§2–4 (Catto 2024; Nim ARC benchmark: 60 Hz `TGS_Soft` hit 1.2 mm pen & 5.9e-29 J KE on 10-box stack and stayed stable at 100:1 mass ratio) |
| Anti-tunneling / CCD | Native speculative contacts inside `TGS_Soft` by default; opt-in per-body linear-cast CCD for extreme-speed bodies | Note 006 §4 (Jolt `LinearCast` + Box2D v3 speculative model) |
| Determinism | Tier 1 default: `-ffp-contract=off` in `config.nims`, ban `-ffast-math`, zero internal RNG, canonical ID ordering, FNV-1a 64-bit state hashing (`-0.0` normalized); Tier 2 future opt-in pure-Nim transcendentals | Note 007 §§2–3 (Box2D v3 / Jolt / Rapier; empirically verified bitwise identity across Debug, Release, Danger, and `-march=native` on Nim 2.4.4 + GCC 14.2.0) |
| Islands, sleeping & graph coloring | Serial Union-Find (upgradeable to Box2D v3 persistent islands); Jolt 3-point bounding-sphere per-island sleeping; Box2D v3 24-color greedy bitmask constraint graph (20 dyn + 3 static-last + 1 overflow), scalar-colored first + explicit SIMD later | Note 009 §§1–3 (Nim 2.4.4 ARC bench: 12 µs coloring, 17 µs UF on 1k bodies; scalar-colored 1.04–1.15x faster & bitwise identical to wide-4; naive `array[4, T]` auto-vec slower) |
| Layer 5 Soft bodies & fields | Small Steps XPBD in local-origin `deltaPos` coords; Coupled 2×2 Block Stable Neo-Hookean (`γ = 1 + μ/λ`, `ν ∈ [0.25, 0.499]`); isometric/signed-`atan2` cloth bending; two-way Müller 2020 / Jolt rigid–soft coupling + interleaved positional Coulomb friction; hybrid Flat Spatial Hash (vertex self-collision) + `DynamicBvh` (soft–rigid / tri); conservative vs dissipative force fields | Notes 010, 017, 018 (Nim 2.4.4 ARC: Coupled 2×2 rest drift `5.4e-17 m` f64 / `5.1e-8 m` f32; `Ψ(0)-Ψ(I)=(λ-μ)/2`; 20° ramp `μ=0.5` stuck `2.5 mm`; Flat Spatial Hash 2.28–3.09× faster than BVH at N=256..4096) |
| Contact cache, friction & restitution | Double-buffered sorted-merge `PairKey` cache with world-space tangent impulse re-projection onto Duff 2017 ONB; 2×2 block + 2D Coulomb disk friction; single-shot rigid-mass restitution (`vn0 < -1.0 m/s`) | Note 013 §§2–4 (Nim 2.4.4 ARC bench: 6.71× faster cache at `64.5 µs` / 5k pairs, `0.000°` friction isotropy, `h1/h0 = 0.985` at `e = 1.0`, `1.19e-27 J` stack settle) |

| Queries, CCD & Core Joints | Watertight Ize (2013) ray–AABB + ordered closest-first BVH raycast/sweep (Minkowski AABB inflation); analytic fast-paths + local-origin van den Bergen (2004) GJK-Raycast linear-cast CCD; `TGS_Soft` joints with per-substep `r` update & coupled 3×3/2×2 SPD blocks (Distance, Ball-Socket, 5-DOF Hinge + limits/motors) | Note 014 §§2–3 (Nim 2.4.4 ARC bench: 0/100 face misses, 2.27× fewer BVH nodes, 3×3 block 1.80× tighter & 1.40× faster on 50:1 chain, per-substep `r` prevents 688% pendulum blow-up, hinge motor exact to `1e-6 rad/s`) |

## Current Implemented Surface

- **Layer 0 Math (`src/nim_physics/math/`, Build Slice 1 — complete & verified):**
  - `scalar.nim`: `eps`, `isFinite`, `relTol`.
  - `vec3.nim` (re-exported at `src/nim_physics/vec3.nim`): `Vec3[T]`, arithmetic, `dot`, `cross`, `lengthSq`, `length`, scaled `tryNormalize`/`normalizeSafe`/`normalize`, `maxAbsDiff`, `approxEq`, `approxEqRel`.
  - `mat3.nim`: column-major `Mat3[T]`, `mat3FromColumns`, `zeroMat3`, `identity3`, `col`, `*`, `transpose`, `determinant`, `inverse`, `trace`, `rotationX/Y/Z`, `orthonormalize`, `maxAbsDiff`, `frobeniusNorm`.
  - `quat.nim`: Hamilton `(x, y, z, w)` `Quat[T]`, `identityQuat`, `*`, `conj`, `dot`, `norm`, scaled `normalize`, `inverse`, `rotate`, `quatFromAxisAngle`, `quatFromRotationVector`, `integrateWorldOmega`, `toMat3`, Shepperd `toQuat`, shortest-path `nlerp`/`slerp`.
  - `transform.nim`: rigid `Transform[T]`, `transformPoint`, `transformVector`, `*`, `inverse`.
  - `aabb.nim`: `Aabb[T]`, `aabbFromPoints`, `merge`, `expand`, `overlaps`, `contains`, `center`, `extent`, `surfaceArea`, exact `transformed`.
  - `inertia.nim`: `inertiaWorld`, `inertiaWorldInv`, `diagonalInertia`, `boxInertia`, `sphereInertia`.
- **Tests:** `tests/test_smoke.nim` (12 checks) + `tests/test_math_invariants.nim` (all M-V1..M-D1 invariants across float32 and float64; verified under `--mm:arc` and `--mm:orc`).
- **Cartograph widgets extracted:** `universal-quat3d-nim` v1.0.0, `universal-aabb3d-nim` v1.0.0.
- **Layer 1 Dynamics & Determinism (`src/nim_physics/`, Build Slice 2 — complete & verified):**
  - `config.nims` (`-ffp-contract=off`), `determinism.nim` (`StateHasher`, FNV-1a 64-bit with `-0.0` normalization), `integrators.nim` (Symplectic Euler, Velocity Verlet, Yoshida4, RK4), `rotation_dynamics.nim` (`gmImplicitEuler`, `gmSplitting`, `gmNone`).
  - Verified in `tests/test_integrators_and_rotation.nim` across float32/float64, ARC/ORC, and bitwise Debug/Release/`-march=native`.
  - Cartograph widgets extracted: `universal-fp-state-hash-nim`, `universal-symplectic-integrators-nim`, `universal-rigid-rotation-nim`.
- **Layer 2 Collision & Broadphase (`src/nim_physics/collision/`, Build Slice 3 — complete & verified):**
  - `shapes.nim`, `broadphase.nim` (Catto 2025 greedy SAH Dynamic AABB Tree + local rotations), `manifold.nim` (Sutherland–Hodgman clipping + 4-point reduction), `gjk_epa.nim` (local-origin GJK + `float64`-promoted EPA), `analytic.nim` (sphere/capsule/box fast-paths).
  - Verified in `tests/test_collision.nim` across float32/float64, ARC/ORC, and bitwise Debug/Release/`-march=native`.
  - Cartograph widgets extracted: `universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, `universal-contact-manifold3d-nim`.
- **Layer 2 Queries/CCD & Layer 3 Rigid-Body Dynamics (`src/nim_physics/collision/queries.nim`, `src/nim_physics/dynamics/`, Build Slice 4 — complete & verified, Cycle 15):** `queries.nim` (watertight ray–AABB, BVH raycast/sweep, GJK-Raycast CCD), `arena`, `islands`, `graph_color`, `sleeping`, `contact_cache`, `solver` (`TGS_Soft`), `joints`, `world`. Verified DYN-1..DYN-10 / Q-1..Q-3 / J-1..J-3 across f32/f64/ARC/ORC/Release/`-march=native` (Note 016). Cartograph widgets extracted: `universal-gen-arena-nim`, `universal-union-find-nim`, `universal-graph-coloring-nim`, `universal-onb3d-nim`.
- **Layer 5 Soft Bodies & Force Fields (`src/nim_physics/soft/`, `src/nim_physics/fields/`, Build Slice 5 — complete & verified, Cycle 19):** `mesh.nim` (5-tet Kuhn / 6-tet Freudenthal, cloth grids, validation), `spatial_hash.nim` (zero-`Table` prefix-sum + timestamp dedup), `constraints.nim` (Coupled 2×2 Block SNH with `nu >= 0.25` guard, signed-`atan2` dihedral & Bergou isometric bending, LRA), `soft_body.nim` (local-origin coordinates), `xpbd.nim` (Small-Steps XPBD + Müller 2020 positional Coulomb friction + self-collision), `coupling.nim` (analytic + GJK hull narrowphase, two-way impulse & `PhysicsWorld` coupling), `fields.nim` (compile-time split `ConservativeField` / `DissipativeField`). Verified S-1..S-9 across f32/f64/Debug/Release ARC/ORC (Note 020). Cartograph widgets extracted: `universal-spatial-hash3d-nim`, `universal-snh-xpbd-nim`, `universal-cloth-bending-nim`.
- **Next research window (Cycles 20–22 -> Build Slice 6):** Reproducible `benchmarks/` suite (f32 vs f64, ARC vs ORC), deterministic parallel island/hypergraph-colored stepping & SIMD wide-4 kernels, and thin-shell/cloth CCD.
- **Benchmarking & Allocation Telemetry (Cycle 20 research, target Build Slice 6):** Non-parametric timing (`median`, `IQR`, `p95`, `p99`, `steps/sec`) separated from `-d:nimAllocStats` allocation auditing, with `StateHasher` FNV-1a end-of-run hash verification on every scene. Steady-state hot loops (`PhysicsWorld.step`, `stepSoftBody`, `stepParticleYoshida4`) target zero per-step heap allocations.
- **Deterministic Parallelism & Hypergraph Coloring (Cycle 21 research, target Build Slice 6):** Pure-stdlib `ForkJoinPool` (zero external deps, `parkedWorkers == 0` spin-then-park fast-path, serial fallback when compiled without `--threads:on`) + LPT-sorted per-island `TGS_Soft` stepping (1 barrier/frame, shared single-constraint helpers for 100% bitwise equality with serial `step`) + CSR arbitrary-arity hypergraph colorer (`coLargestFirst`, multi-word `uint64` bitsets, `minParallelBucket = 128`) for bitwise-deterministic parallel Layer 5 XPBD. Cartograph extraction targets: `universal-fork-join-pool-nim`, `universal-hypergraph-coloring-nim`.
- **Build Slice 6 Pre-Flight Spec (Cycle 22, Note 023 — ready for Cycle 23 build):** Finalized `src/nim_physics/parallel/{pool,hypergraph_color}.nim`, zero-allocation steady-state refactoring (`WorldScratch[T]` + persistent `w.bvh` + zero-closure `gjkClosestShapes` + `SoftScratch[T]` + direct non-closure `fields` integrators), shared single-constraint helpers (`*OneContact` / `*OneJoint`) guaranteeing 100% bitwise equality between `step` and `stepParallel(T=1,2,4,8)`, `benchmarks/{bench_harness,bench_suite}.nim` (`nimble bench` & `nimble bench_allocs`), and 3 Cartograph extraction specs (`universal-bench-stats-nim`, `universal-fork-join-pool-nim`, `universal-hypergraph-coloring-nim`). Verified empirically that Nim 2.4.4 enables `--threads:on` by default, all 6 existing test suites pass under ARC & ORC, and `-d:nimAllocStats` atomically tracks cross-thread worker allocations.
- **Swept Thin-Shell / Cloth CCD (Cycle 24 research, Note 025, target Build Slice 7):** Capped-gap Additive CCD (`accdVertexFace`, `accdEdgeEdge`, Li et al. 2021 C-IPC Alg 1 with `g = min(s*gap0, gCap)` and stencil-local origin shift) + fixed-stack Tight Inclusion (`tiVertexFace`, `tiEdgeEdge`, Wang et al. 2021) as zero-thickness oracle. Empirically verified on Nim 2.4.4 ARC: 0 FN, 0 FP, 0 TOI overshoot, 0 heap allocs across 4,000 VF/EE queries (`308–548 ns/q`), reusing `universal-dynamic-bvh3d-nim` for swept triangle/edge broadphase and projecting end-of-substep cloth positions along the pre-impact normal. Cartograph extraction target: `universal-thin-shell-ccd-nim`.
- **Wide-4 SIMD Constraint Kernels & Intra-Island Graph-Colored Parallelism (Cycle 25 research, Note 026, target Build Slice 7):** Explicit SSE2/AVX2 (and NEON/scalar fallback) 4-wide AoSoA packing (`universal-simd4-nim`, `solver_simd.nim`, `xpbd_simd.nim`) over 24-color rigid contact buckets and hypergraph-colored SNH tet buckets under `-ffp-contract=off` with branchless safe-division masking. Empirically verified on Nim 2.4.4 + GCC 14.2.0: **3.31× solve / 3.00× total** (`f32` Wide-4 SSE2) and **2.38× solve / 2.10× total** (`f64` Wide-4 AVX2) on 2,800 rigid contacts; **1.51×** on 8,640 `f32` SNH tets; combined with `ForkJoinPool` per-color intra-island dispatch on a single 1,000-body / 2,800-contact giant island reaches **7.65×–7.70×** (`0.98 ms` at T=8) with **100% bitwise FNV-1a equality** across T=1..8, Debug/Release, ARC/ORC and **0.00 steady-state allocs/step**.
- **Build Slice 7 Pre-Flight Spec (Cycle 26, Note 027 — ready for Cycle 27 build):** Unified `math/simd4.nim`, `dynamics/solver_simd.nim`, `world.nim` (`SolveOrder`: `soCanonical` / `soColoredScalar` / `soColoredSimd` with hybrid multi-island + intra-island `ForkJoinPool` dispatch), `soft/xpbd_simd.nim` (`TetRestWide4[T]`), `soft/thin_shell_ccd.nim` (ACCD + fixed-stack TI), zero-alloc `broadphase.queryAabb` overload, `SIMD-1..5` & `CCD-1..4` gates, and 2 Cartograph widget extraction specs (`universal-simd4-nim`, `universal-thin-shell-ccd-nim`).
- **Build Slice 7 Landed (Cycle 27, Note 028):** Shipped `math/simd4.nim` (SSE2 f32 / opt-in AVX2 f64 / `universal-simd4-nim` portable fallback), `dynamics/solver_simd.nim` + `world.nim` (`SolveOrder`: `soCanonical`/`soColoredScalar`/`soColoredSimd` with hybrid multi-island + intra-island `ForkJoinPool` dispatch, 2.85× full-step speedup at T=8 on 10×10×10 single-island pile, 0.00 allocs/step), `soft/xpbd_simd.nim` (Wide-4 Coupled 2×2 SNH tets), `soft/thin_shell_ccd.nim` (`universal-thin-shell-ccd-nim` capped-gap ACCD + fixed-stack TI), zero-alloc `broadphase.queryAabb`, and swept VF/EE cloth CCD in `soft/xpbd.nim`. All 8 test suites pass with 100% bitwise-identical hashes across Debug, Release, ARC, ORC, and AVX2.
| Parallel broadphase & pair sorting | Read-only chunked `DynamicBvh` leaf pair queries + Box2D-v3 8-pass byte LSD radix sort on 64-bit `PairKey`s with constant-byte zero-pass skip; read-only binary-search warm-start + `buildSolverContact` fused into `narrowTaskWorker` | Note 029 §§2–4 (Nim 2.4.4 ARC bench: LSD radix 6.0× faster than heapsort; parallel BVH+radix 3.49× on 1k pile & 4.65× on 4k BVH, 100% exact; graph coloring 24 µs so persistent coloring rejected; `ForkJoinPool` caller spin-livelock at T=nproc flagged) |
| Substep color barrier, Stack EPA, Parallel Cloth CCD & f64 auto-dispatch | `ForkJoinPool` bounded caller spin-then-park (`callerParked`) + reusable `SenseBarrier` (1 dispatch/substep, static color partition); 15.6 KB fixed-stack `epaPenetration` with order-preserving dead-face compaction; parallel `edgeBvh.queryPairsParallel` + fixed-chunk VF/EE ACCD narrowphase; `useWide4Kernel(T)` auto-skip of AoSoA packing for `float64` without `-d:useAvx2` | Note 030 §§2–3 (Nim 2.4.4 ARC bench: `SubBarPark` 8.58 ms vs 34.32 ms UnbSpin on 9,524 contacts & 3.84× faster under +2 burn threads; stack EPA 1.25× faster & 0 heap allocs; cloth `edgeBvh.queryPairs` 47% of 128.5 ms -> 97.6% parallelizable; f64 AVX2 1.35× faster vs non-AVX2 1.20× slower, 0-bit hash match) |
| Build Slice 8 Pre-Flight (Cycle 30, ready for Cycle 31) | `universal-radix-sort64-nim` + `ForkJoinPool.parallelTeam` & `SenseBarrier` + `DynamicBvh.queryLeafRange` + 15.6 KB stack `epaPenetration` + two-phase parallel cloth CCD + `useWide4Kernel(T)` auto-dispatch across all call sites | Note 031 §§1–6 (5 integration traps caught before coding; `S8-1..S8-8` gates & 4 Cartograph widget specs frozen) |

### Build Slice 8 (Cycle 31 — Completed)
- **Zero-Alloc LSD Radix Sort (`parallel/radix_sort.nim` -> `universal-radix-sort64-nim` v1.0.0):** 8-pass byte LSD radix sort with constant-byte zero-pass skip used for broadphase `BodyPair`s and cloth CCD hit streams.
- **Persistent Substep Team & SenseBarrier (`parallel/pool.nim` -> `universal-fork-join-pool-nim` v1.2.0):** Livelock-free caller spin-then-park, 1:1 `parallelTeam` dispatch, and pool-owned zero-alloc `SenseBarrier` (`teamBarrier`) driving 1 dispatch per substep in `dynamics/world.nim` (3.51× f32 / 3.01× f64 on single giant island at T=8, 0.00 allocs/step).
- **Parallel Broadphase + Read-Only Narrowphase (`collision/broadphase.nim`, `dynamics/contact_cache.nim`, `dynamics/world.nim`):** Read-only `DynamicBvh.queryLeafRange` (`universal-dynamic-bvh3d-nim` v1.1.0) + LSD radix merge + read-only binary-search `ContactCache.lookupPrevIndex` fused into `narrowTaskWorker`.
- **Zero-Alloc Stack EPA (`collision/gjk_epa.nim` -> `universal-gjk-epa3d-nim` v1.1.0):** 15.6 KB fixed-stack `epaPenetration` (`72` verts, `256` faces with order-preserving compaction, `128` horizon edges, 0 heap allocs).
- **Two-Phase Parallel Cloth CCD & `f64` Auto-Dispatch (`soft/{soft_body,xpbd}.nim`, `math/simd4.nim`):** Deterministic detect-then-project `resolveSweptThinShellCcdParallel` (exact hash across T=1..8) and `useWide4Kernel(T)` gating Wide-4 AoSoA pack/unpack.

### Build Slice 9 (Cycle 35 — Completed)
- **Static Triangle-Mesh Midphase (Note 033):** Flat binned-SAH `StaticBvh[T]` (`32 B` f32 / `56 B` f64 nodes, 0-alloc stack traversal), Woop–Benthin–Wald (2013) watertight ray–triangle, and Jolt `ActiveEdges` + Terdiman face-priority internal-edge voiding (`universal-static-bvh3d-nim` & `universal-tri-mesh-active-edges-nim` Cartograph candidates).
- **HeightField Midphase, Convex–Triangle Narrowphase & Ragdoll Alloc Audit (Note 034):** `HeightField[T]` `O(1)` grid-cell AABB + Amanatides–Woo 2D DDA raycast + analytical `O(1)` active edges (`2.02 B/tri` f32, 0 allocs, 100% parity with `TriMesh`); analytic Sphere/Capsule (2-pt flat clip) + Box SAT+Clip (`334–353 ns`, reusing `universal-contact-manifold3d-nim`) + ConvexHull GJK+EPA (`universal-gjk-epa3d-nim`) + 15° normal-clustered 4-point manifold reduction; `rigid_ragdolls_8x6` `0.60 allocs/step` diagnosed as unreserved `WorldScratch`/`ContactCache` first-impact growths + monotonic high-water-mark fix for `seq[seq[int32]]`.
- **Build Slice 9 Pre-Flight Spec (Cycle 34, Note 035 — ready for Cycle 35 build):** Frozen Layer 2 static terrain APIs (`static_bvh.nim`, `heightfield.nim`, `tri_narrowphase.nim`), zero-bloat `BodySim` `ColliderKind` + world-owned terrain storage, 28-28-8 `PairKey(lo, hi, clusterId)` with deterministic normal-sorted clusters, stride-4 parallel narrowphase with 1-to-1 `colorEdges`, `reserveScratch` fixing `rigid_ragdolls_8x6` to `0.00 allocs/step`, `cloth_swept_ccd_par` benchmark, `S9-1..S9-8` gates, and Cartograph plan (upgrade `universal-contact-manifold3d-nim` to v1.1.0 + extract `universal-static-bvh3d-nim` & `universal-heightfield3d-nim`).
- **Completed in Cycle 35 (`036-slice9-build-results.md`):** Implemented `static_bvh.nim` (32B f32 / 56B f64 binned-SAH flat BVH, Woop 2013 watertight ray–triangle, Jolt `ActiveEdges`), `heightfield.nim` (`O(1)` cell query, Amanatides–Woo 2D DDA raycast, `O(1)` analytical active edges), `tri_narrowphase.nim` (reusing `cg/universal_contact_manifold3d_nim` v1.1.0, Terdiman face-priority suppression, zero-lever-arm internal-edge fixup, zero-closure stack EPA for `skConvexHull`, 15° normal-cone clustering), and multi-manifold `PhysicsWorld` integration (`ColliderKind`, 28-28-8 `PairKey`, stride-4 parallel narrowphase, `reserveScratch`). Verified 200/200 `nimble test`, 14/14 Release ARC/ORC, and 66/66 `nimble bench_allocs` rows at `0.00 allocs/step` (including `rigid_ragdolls_8x6`, `terrain_heightfield_16b`, and `cloth_swept_ccd_par_24x24`). Extracted `universal-static-bvh3d-nim` v1.0.0 and `universal-heightfield3d-nim` v1.0.0.

### Slice 10 Research Window (Cycles 36–38)
- **Cycle 36 (Slot 0, Note 037 — Extended Joint Suite in `TGS_Soft`):** Specified prismatic/slider (2×2 perpendicular linear block on `duffOnb` basis + 3×3 world-space angular lock + axial limits, velocity motor, position servo), weld (existing 3×3 point-to-point block + 3×3 angular block `I_A^-1 + I_B^-1` with exact `rotVec` error), swing-twist ragdoll limits (van den Bergen/Jolt decomposition, angle-space elliptical cone default, twist limits, correction axis `des × cur`), and breakable joints (per-substep peak `|λ|/h`, since end-of-frame `λ` misses impact spikes: `9.810 N` vs `489.810 N` for a `2 m/s` impact). Prototype findings: limit impulses must be warm-started each substep (cone overshoot `106.96° → 12.72°`), angular error must be computed in world space, swing-twist is ill-conditioned near 180° swing, and anchor separation transiently reaches `0.105 m` when limits engage under a violent kick (open). Cartograph: reuse `universal-quat3d-nim` & `universal-onb3d-nim`; extract `universal-swing-twist3d-nim` in Cycle 39.
