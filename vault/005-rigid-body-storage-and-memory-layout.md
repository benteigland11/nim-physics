# 005 — Rigid Body Storage, Generational Arenas & Memory Layout

*Cycle 4 / Slot 0 research note (2026-12-17). Answers Backlog Item 5 from `OPEN_QUESTIONS.md`.*

## 1. Question & Scope

How should `nim-physics` store rigid bodies so that:
1. External callers hold **safe, stable handles** that survive insertions, removals, sleeping, and waking without dangling pointers or ABA bugs.
2. Inner-loop physics passes (integration, broadphase sync, constraint solver) achieve high **cache locality** for both `float32` and `float64`.
3. Memory layout works **with** Nim 2.4.4's `--mm:arc` / `--mm:orc` memory management (zero hidden reference-counting overhead in hot loops) and leaves a clean path to future SIMD constraint solving.

---

## 2. Reference Engine Synthesis

### 2.1 Rapier (dimforge)
*Source: [Rapier User Guide — Simulation structures](https://rapier.rs/docs/user_guides/rust/simulation_structures).*
- `PhysicsWorld` owns `RigidBodySet`, `ColliderSet`, and joint sets stored in **generational arenas** indexed by `(index, generation)` handles.
- `IslandManager` maintains compact lists of active vs. sleeping body handles so sleeping islands are skipped in $O(1)$ per island.
- **Takeaway:** Generational handles are the cleanest external API for a safe, ergonomic engine without exposing raw pointers into resizable arrays.

### 2.2 JoltPhysics (Jorrit Rouwe)
*Source: `Jolt/Physics/Body/BodyID.h` and `Docs/Architecture.md`.*
- `BodyID` packs a 23-bit body index, an 8-bit sequence/generation number, and 1 broadphase bit into a single `uint32` (max 8,388,607 bodies; `0xffffffff` invalid sentinel).
- **Static vs. Moving split:** Static bodies do **not** allocate `MotionProperties`, saving memory when worlds contain tens of thousands of static environment pieces.
- **Batching:** `AddBodiesPrepare` / `AddBodiesFinalize` exist specifically so adding many bodies does not fragment the broadphase tree.
- **Caveat for us:** An 8-bit generation counter wraps after 256 reuses of the same slot. For a general-purpose engine (including long-running scientific or game servers), a **32-bit generation** inside a 64-bit `BodyHandle` eliminates practical ABA wraparound at negligible cost (8 bytes vs 4 bytes).

### 2.3 Box2D v3 (Erin Catto)
*Source: `erincatto/box2d/src/body.h` and Erin Catto, ["SIMD Matters"](https://box2d.org/posts/2024/08/simd-matters/) (Aug 2024).*
- Box2D v3 splits every body into **three tiers** by access frequency:
  1. `b2Body` (cold organizational record, stable slot): `userData`, `setIndex`, `localIndex`, shape/contact/joint linked-list heads, `islandId`, `mass`, `sleepTime`, `generation`, `name`. Never touched inside the constraint solver.
  2. `b2BodySim` (warm simulation/integration data, per solver set): `transform`, `center`, previous `center0`/`rotation0` (for TOI), `localCenter`, `force`, `torque`, `invMass`, `invInertia`, damping, `gravityScale`, back-index `bodyId`.
  3. `b2BodyState` (hot solver state, **32 bytes in 2D**, ONLY for awake dynamic/kinematic bodies): `linearVelocity`, `angularVelocity`, `flags`, `deltaPosition`, `deltaRotation`. Static bodies are **excluded** from `bodyStates` and represented by an immutable `b2_identityBodyState` sentinel so worker threads never write to shared static body cache lines.
- **Crucial SIMD lesson (Catto, 2024):**
  - The bottleneck in rigid-body physics is **random access** to bodies during contact constraint iterations (5,050 bodies / 14,950 contact pairs = 59,800 force evaluations per iteration).
  - Storing all bodies in global Structure-of-Arrays (SoA) *hurts* random-access solver loops because each body fetch touches multiple separate cache lines.
  - Instead, keep canonical body states in **compact cache-line-sized AoS** (`b2BodyState`), and when adding SIMD to the solver later, use **persistent greedy graph coloring** (bitsets per color, typically 6–8 colors) to group non-conflicting constraints and **gather 4 or 8 body states into wide SIMD registers (`Vec3W`), solve, and scatter back**.

---

## 3. Empirical Benchmark: AoS vs. Hot/Cold Split AoS vs. Full SoA in Nim 2.4.4

To test how Nim 2.4.4 (`--mm:arc`, GCC 14.2.0) behaves on x86-64 (Intel Xeon, L1d 48 KiB/core, L2 2 MiB/core, AVX2/AVX-512), we ran a standalone microbenchmark comparing three layouts for $N = 10{,}000$ bodies:
1. **Fat AoS** (`BodyAoS[T]`: 168 B in `float32`, 280 B in `float64`) — hot kinematics mixed with cold metadata (`userData`, `generation`, `broadphaseProxy`, `islandId`, `sleepTime`, `name`).
2. **Hot/Cold Split AoS** (`SolverState[T]`: 48 B in `float32`, 96 B in `float64`) — compact hot struct containing only solver/integrator fields.
3. **Full SoA** (`BodySoA[T]`) — separate `seq[T]` per scalar component (`px, py, pz, vx, vy, vz, wx, wy, wz, fx, fy, fz, invMass`).

Two workloads were timed:
- **Streaming integration:** 10,000 bodies x 1,000 symplectic Euler steps.
- **Random-access PGS sweep:** 30,000 random body pairs x 8 iterations x 50 steps (24M random pair touches).

### Measured Results (wall time in ms; speedup relative to Fat AoS)

| Precision & Flags | Workload | Fat AoS | Hot/Cold AoS | Full SoA |
|---|---|---:|---:|---:|
| `float32`, `-d:release --mm:arc` | Streaming integration | 37.78 ms | **28.89 ms (1.31x)** | 68.31 ms (0.55x) |
| `float32`, `-d:release --mm:arc` | Random PGS sweep | 61.87 ms | **53.49 ms (1.16x)** | 75.29 ms (0.82x) |
| `float32`, `+ --passC:-march=native` | Streaming integration | 26.28 ms | **23.84 ms (1.10x)** | 50.52 ms (0.52x) |
| `float32`, `+ --passC:-march=native` | Random PGS sweep | 57.93 ms | **51.33 ms (1.13x)** | 76.92 ms (0.75x) |
| `float64`, `-d:release --mm:arc` | Streaming integration | 61.60 ms | **33.61 ms (1.83x)** | 55.46 ms (1.11x) |
| `float64`, `-d:release --mm:arc` | Random PGS sweep | 65.71 ms | **56.83 ms (1.16x)** | 82.31 ms (0.80x) |
| `float64`, `+ --passC:-march=native` | Streaming integration | 61.55 ms | **28.29 ms (2.18x)** | 61.59 ms (1.00x) |
| `float64`, `+ --passC:-march=native` | Random PGS sweep | 59.17 ms | **53.99 ms (1.10x)** | 83.28 ms (0.71x) |

### Key Findings
1. **Hot/Cold Split AoS wins every single benchmark** — up to **2.18x faster** than Fat AoS on `float64` integration and **1.10x–1.16x faster** on random-access PGS sweeps.
2. **Full SoA loses badly on random PGS (0.71x–0.82x vs Fat AoS; 0.65x–0.70x vs Hot AoS)** because each random body touch in SoA hits 4 separate cache lines (`vx`, `vy`, `vz`, `invMass`) instead of 1.
3. **Full SoA also loses on Nim streaming integration** unless using raw `ptr UncheckedArray` + `restrict` hints, because indexing 10 distinct `seq[T]` fields inside an object prevents GCC from proving non-aliasing and stresses hardware stream prefetchers.
4. **ARC/ORC zero-overhead rule:** Keeping `BodyState[T]` and `BodySim[T]` strictly **POD value `object`s** (no `string`, `seq`, or `ref` fields) ensures Nim emits zero `=copy`/`=destroy` refcount hooks, and `seq` growth compiles down to plain `realloc`/`memcpy`.

---

## 4. Architecture Decision for `nim-physics` Layer 3 Storage

We adopt **Generational Handle Arena + Box2D-v3-style Three-Tier Hot/Cold Split** adapted to 3D generic `T: SomeFloat`:

### 4.1 Handle Representation
```nim
type
  BodyHandle* = object
    index*: uint32
    gen*: uint32

const InvalidBodyHandle* = BodyHandle(index: high(uint32), gen: 0'u32)
```
- Generations start at `1'u32` on first slot allocation and increment on every removal (skipping `0` on wraparound). Thus a zero-initialized `BodyHandle()` is **always invalid**.
- Free slots are recycled via a **FIFO queue** (or ring buffer) of freed indices so slot reuse is delayed as long as possible and remains deterministic.

### 4.2 Three-Tier Storage Layout
1. **Sparse Slot Table (`slots: seq[BodySlot]`, indexed by `handle.index`)**
   - `gen: uint32`, `alive: bool`, `bodyType: BodyType` (`btStatic`, `btKinematic`, `btDynamic`), `setKind: BodySetKind` (`bsStatic`, `bsAwake`, `bsSleeping`), `denseIdx: int32`.
   - O(1) validity check and O(1) indirection to the dense set array.
2. **Hot Solver State (`awakeStates: seq[BodyState[T]]`, ONLY awake dynamic & kinematic bodies)**
   ```nim
   type
     BodyState*[T: SomeFloat] = object
       linVel*: Vec3[T]     # 12 B (f32) / 24 B (f64)
       invMass*: T          #  4 B       /  8 B
       angVel*: Vec3[T]     # 12 B       / 24 B
       flags*: uint32       #  4 B       /  4 B (+ 4 B pad in f64)
       deltaPos*: Vec3[T]   # 12 B       / 24 B
       deltaRot*: Quat[T]   # 16 B       / 32 B
   # Total: 60 B (<= 1 cache line, 64 B) in float32; 120 B (<= 2 cache lines, 128 B) in float64
   ```
   - Static bodies **never** occupy `awakeStates`. Constraint rows encode a static body as `denseIdx = -1` and read a constant `IdentityBodyState[T]`.
   - Removals and sleep transitions use **O(1) swap-remove**, updating `slots[movedHandle.index].denseIdx` via a parallel `awakeHandles: seq[BodyHandle]` (or back-pointer in `BodySim`).
3. **Warm Simulation Data (`awakeSims: seq[BodySim[T]]`, `sleepingSims: seq[BodySim[T]]`, `staticTransforms: seq[Transform[T]]`)**
   - `BodySim[T]` holds `transform`, `prevTransform`, `localCom`, `force`, `torque`, `invMass`, `invInertiaBodyDiag`, cached `invInertiaWorld: Mat3[T]`, `linearDamping`, `angularDamping`, `gravityScale`, `handle: BodyHandle`.
   - Static bodies store only `Transform[T]` + `handle` (no `force`, `torque`, `invInertiaWorld`, or damping — Jolt's static-body memory savings).
4. **Cold Organizational Metadata (`meta: seq[BodyMeta]`, indexed by `handle.index`)**
   - `userData: uint64`, `broadphaseProxy: int32`, `islandId: int32`, `sleepTime: float32`, `sleepThreshold: float32`, `flags: uint32`, `colliderHead: int32`, `jointHead: int32`.
   - Kept completely out of integrator and solver loops.

### 4.3 Determinism Under Swap-Remove
- Swap-remove is deterministic under identical API call sequences (same contract as Jolt).
- To keep contact solving independent of dense-array permutation, the constraint builder sorts contact manifolds and islands by canonical `(handleA.index, handleA.gen, handleB.index, handleB.gen)` keys before mapping to `denseIdx`.

---

## 5. Cartograph Search & Widget Extraction Plan

- **Searched on 2026-12-17:**
  - `.cartograph/departments/`: only `woodworking` exists (no physics/simulation department).
  - `.cartograph/library/`: `universal/` contains only `universal-quat3d-nim` and `universal-aabb3d-nim`; `modeling/` contains woodworking/CAD Python & OpenSCAD widgets.
  - **Result:** No generational arena, handle table, or sparse-set widget exists in Cartograph yet.
- **Planned extraction (when Layer 3 storage is built):**
  - Extract a standalone, zero-dependency generic **`universal-gen-arena-nim`** widget providing `GenHandle`, `GenArena[T]` (generational slot table + FIFO free list + dense swap-remove backing + O(1) lookup/iteration).
  - Pure Nim (`std/` only), ARC/ORC-clean, domain-agnostic (reusable across physics, ECS, scene graphs, audio, networking).

---

## 6. Quantitative Invariant Test Plan (for Build Slice 4: Dynamics Storage)

| ID | Invariant | Check |
|---|---|---|
| `S-1` | Default handle invalid | `not store.isAlive(default(BodyHandle))` and `not store.isAlive(InvalidBodyHandle)` |
| `S-2` | ABA / stale-handle rejection | Insert -> remove -> reinsert same slot: old handle rejected, new handle valid with `gen_new == gen_old + 1` |
| `S-3` | Swap-remove bijection | After 10,000 randomized insert/remove/sleep/wake ops, `slots[denseHandle[i].index].denseIdx == i` for all dense entries across static/awake/sleeping sets, and total alive count matches sum of dense lengths |
| `S-4` | Static body isolation | Static bodies never enter `awakeStates`; `invMass == 0`, `invInertiaBodyDiag == zero` |
| `S-5` | Cache-line & POD bounds | `sizeof(BodyState[float32]) <= 64`, `sizeof(BodyState[float64]) <= 128`; passes cleanly under both `--mm:arc` and `--mm:orc` |
| `S-6` | Determinism | Two stores replaying identical op sequences produce bit-identical handles, dense arrays, and lookup results |
