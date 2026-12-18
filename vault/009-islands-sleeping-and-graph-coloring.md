# Note 009 — Islands, Sleeping, and Graph-Colored SIMD Constraint Batches

*Cycle 8 / Slot 0 research synthesis (2026-12-17). Grounded in Box2D v3 (Erin Catto 2023–2024), Jolt Physics (Jorrit Rouwe), and empirical Nim 2.4.4 ARC benchmarks.*

---

## 1. Executive Summary & Architectural Decisions

| Subsystem | Decision for `nim-physics` | Rationale |
|---|---|---|
| **Islands** | Start with **Deterministic Serial Union-Find** (path halving + union-by-rank) with canonical ID assignment; clean upgrade path to **Box2D v3 Persistent Islands** (immediate merge + deferred `maySplit` 1-per-step quota) at 10k+ bodies. | Empirically takes **16.7–18.7 µs** for 1,000 bodies / 2,800 contacts in Nim 2.4.4 ARC — <2% of a 1 ms step budget — with zero linked-list bookkeeping bugs. Static bodies are excluded so ground/walls never fuse disjoint islands. |
| **Sleeping** | **Jolt-style 3-Point Bounding-Sphere Motion Envelope** per body + **per-island sleeping & immediate cascade waking** (never per-body sleeping). | Velocity-only thresholds falsely sleep slowly creeping bodies and fail to sleep sub-pixel jittering stacks. Three non-collinear body points (COM + two largest-extent local axes) uniquely detect both translation and 3D rotation around any axis. |
| **Graph Coloring** | **Box2D v3 24-Color Greedy Bitmask Constraint Graph** (`0..19` dynamic-dynamic, `20..22` dynamic-static priority so ground/wall contacts solve LAST, `23` scalar overflow). | Colors a 10×10×10 3D cube stack (2,800 contacts) in **12.0 µs** with **7 colors, 0 overflow**, and a dense 500-body pile (avg deg 10) in **9.8 µs** with **0.04% overflow**. Static-last ordering reduces floor/wall push-through. |
| **SIMD Strategy** | Run **Scalar Graph-Colored** first (already 1.04×–1.15× faster than uncolored, bitwise deterministic, and lock-free parallel across cores per color). Defer SIMD to **explicit intrinsics** (SSE2/AVX2/NEON) on full 3D 4-point contact manifolds rather than naive `array[4, T]` auto-vectorization. | Empirically reproduced Erin Catto's compiler-vectorization finding: naive `array[4, T]` gather-solve-scatter in Nim/GCC 14.2.0 was **slower** than scalar (0.73×–0.84× f32; 0.22×–0.77× f64) while confirming **0.000e+00 bitwise equivalence** between scalar-colored and wide-4 batching. |

---

## 2. Primary-Source Synthesis

### 2.1 Simulation Islands — Box2D v3 (Erin Catto)
Sources: Erin Catto, *"Simulation Islands"* (`box2d.org/posts/2023/10/simulation-islands/`, Oct 8, 2023) and `erincatto/box2d/src/island.c`.

- **Graph model:** Dynamic rigid bodies are vertices; active contacts and joints are edges. **Static bodies are never part of the island graph** because they are shared by many disjoint islands (e.g., everything resting on the floor) and their velocities are never modified by the solver.
- **Per-island sleeping is mandatory:** Catto explicitly notes that sleeping per-body instead of per-island causes overlapping shapes and dislodged joints. An island sleeps only when *every* dynamic body in it has satisfied the rest criterion for `timeBeforeSleep`. Conversely, waking must propagate immediately across all constraints in an island.
- **Persistent islands (Box2D v3):**
  - Every dynamic body starts in a singleton island.
  - Adding a constraint between two dynamic bodies merges their islands immediately via deterministic serial Union-Find (waking both root islands).
  - Removing a constraint removes it from the island's intrusive linked list and sets `maySplit = true`.
  - Splitting is **deferred** with a per-step budget (e.g., 1 `maySplit` island split per step via DFS/BFS), avoiding O(V + E) full-world traversals every frame when most islands are asleep.
- **Implication for `nim-physics`:** For Layer 3 v1 (hundreds to a few thousand active bodies), per-step Union-Find over *awake* bodies + active constraints takes <20 µs and keeps data contiguous (zero intrusive linked lists). We design the `IslandManager` API so switching to Box2D v3 persistent islands later is an internal implementation swap.

### 2.2 Sleeping Detection — Jolt Physics (Jorrit Rouwe)
Sources: `jrouwe/JoltPhysics/Docs/Architecture.md` (`#sleeping-bodies`), `Jolt/Physics/Body/Body.cpp` (`Body::UpdateSleepStateInternal`), and `Jolt/Physics/Body/Body.inl` (`Body::GetSleepTestPoints`).

- **Why velocity-only sleep fails:**
  1. A body creeping down a shallow ramp at `v = 0.005 m/s` stays below a naive `0.01 m/s` velocity threshold and freezes mid-slope.
  2. A stacked box oscillating by `±0.1 mm` per substep may have instantaneous `|v|` spikes above threshold even though its actual spatial displacement is zero.
- **Jolt's 3-Point Bounding-Sphere Detector:**
  - `GetSleepTestPoints(outPoints[3])` picks 3 world-space points fixed to the rigid body:
    1. `outPoints[0] = position` (center of mass),
    2. `outPoints[1]` and `outPoints[2]` = `position + extent[axis] * R.col(axis)` along the **two largest local-bounds axes** (dropping the smallest extent component).
  - Why 3 non-collinear points? Any rigid-body displacement — including pure rotation around any principal axis — moves at least one of these 3 points.
  - Each step, `UpdateSleepStateInternal` expands 3 persistent bounding spheres `mSleepTestSpheres[0..2]` via `sphere.EncapsulatePoint(p)`.
  - If any sphere radius exceeds `inMaxMovement`, all 3 spheres reset to the current points and `sleepTime = 0` (`CannotSleep`). Otherwise `sleepTime += dt`; once `sleepTime >= timeBeforeSleep`, the body reports `CanSleep`.
  - **Double-precision detail:** Under `JPH_DOUBLE_PRECISION`, Jolt subtracts a `DVec3` anchor offset (`GetSleepTestOffset()`) so the sleep spheres remain accurate far from the world origin. In `nim-physics`, our generic `T: SomeFloat` handles `float64` natively, and storing sphere centers relative to the sleep-start anchor avoids catastrophic cancellation even in `float32` worlds!
  - **Sensors & overrides:** Sensors and bodies with `allowSleeping = false` never sleep. Removing a body from the world must wake touching/overlapping bodies (via AABB query or contact-destruction wake hook).

### 2.3 Graph Coloring & Wide SIMD — Box2D v3 (Erin Catto)
Sources: Erin Catto, *"SIMD Matters"* (`box2d.org/posts/2024/08/simd-matters/`, Aug 19, 2024), `erincatto/box2d/src/constraint_graph.h`, and `include/box2d/constants.h`.

- **Core property:** Partition contact/joint constraints into colors `0 .. C-1` such that within any non-overflow color, **each dynamic body appears at most once**. Static bodies are never marked in color sets.
- **Box2D v3 color layout (`B2_GRAPH_COLOR_COUNT = 24`):**
  - `0 .. 19` (`B2_DYNAMIC_COLOR_COUNT = 20`): Dynamic–dynamic constraints.
  - `20 .. 22` (3 colors): Dynamic–static constraints. Placing dynamic–static contacts in higher color indices means **ground and wall constraints solve LAST** in Gauss-Seidel order, giving them highest solver priority and sharply reducing floor/wall push-through under heavy stacks!
  - `23` (`B2_OVERFLOW_INDEX = 23`): Overflow bucket for extreme-degree bodies (solved scalar).
- **Greedy bitmask coloring:** Using a per-body `uint32` mask (suggested by Dirk Gregorius, noted in `constraint_graph.h`) or per-color bitset, finding the lowest free color for `(a, b)` is a single `countTrailingZeroBits(not (mask[a] or mask[b]))` instruction — O(1) per constraint.
- **Compiler auto-vectorization reality check:** Catto reported that even with a wide struct `struct b2FloatW { float x, y, z, w; }` and straight-line wide math, the C compiler failed to auto-vectorize competitively against hand-written SSE2 (2× speedup on AMD 7950X) and AVX2 (2.14×). Our Nim 2.4.4 + GCC 14.2.0 benchmark below independently reproduces this exact result.

---

## 3. Empirical Nim 2.4.4 ARC Benchmarks

Measured on this Linux x86-64 box with **Nim 2.4.4 + GCC 14.2.0**, `--mm:arc`, `-d:release`, `--passC:"-ffp-contract=off"` (and compared with `-O3 -march=native -ffp-contract=off`). 4 substeps per step (matching Note 006's `TGS_Soft` schedule).

### 3.1 Graph Coloring & Union-Find Overhead

| Workload | Bodies | Contacts | Colors Used | Overflow | Coloring Time | Union-Find Time |
|---|---:|---:|---:|---:|---:|---:|
| 10×10×10 3D Cube Stack (`f32`) | 1,000 | 2,800 | 7 (`c0..c5` + `c20`) | 0 (0.00%) | 12.0–12.9 µs | 16.7–18.7 µs |
| 10×10×10 3D Cube Stack (`f64`) | 1,000 | 2,800 | 7 (`c0..c5` + `c20`) | 0 (0.00%) | 11.8–12.1 µs | 17.2–17.5 µs |
| Dense 3D Pile, avg deg 10 (`f32`) | 500 | 2,580 | 22 | 1 (0.04%) | 9.8–10.2 µs | — |
| Dense 3D Pile, avg deg 10 (`f64`) | 500 | 2,580 | 22 | 1 (0.04%) | 10.7 µs | — |

Color bucket balance on the 10×10×10 stack: `c0:500, c1:500, c2:500, c3:496, c4:448, c5:256, c20:100`. Every floor contact landed cleanly in static-priority color `20`, and every bucket was divisible by 4 (700 wide-4 blocks, 0 remainder).

### 3.2 Solver Sweep Throughput (10×10×10 Stack, 2,800 Contacts, 4 Substeps)

| Build Flags | Precision | Scalar Uncolored | Scalar Colored | Wide-4 (`array[4, T]`) | Max `|v_scalarColored - v_wide4|` |
|---|---|---:|---:|---:|---:|
| `-d:release -ffp-contract=off` | `float32` | 183.0 µs/step | **159.4 µs/step (1.15×)** | 251.5 µs/step (0.73×) | **`0.000e+00`** |
| `-d:release -ffp-contract=off` | `float64` | **164.7 µs/step** | 183.9 µs/step (0.90×) | 749.2 µs/step (0.22×) | **`0.000e+00`** |
| `-d:release -O3 -march=native -ffp-contract=off` | `float32` | 162.7 µs/step | **155.8 µs/step (1.04×)** | 192.8 µs/step (0.84×) | **`0.000e+00`** |
| `-d:release -O3 -march=native -ffp-contract=off` | `float64` | 164.3 µs/step | **156.7 µs/step (1.05×)** | 214.5 µs/step (0.77×) | **`0.000e+00`** |

### 3.3 Key Takeaways From the Benchmark
1. **Bitwise determinism is preserved (`0.000e+00`):** Because graph coloring eliminates body hazards within every non-overflow color, solving a color in 4-wide SIMD blocks or parallel worker chunks yields **bitwise identical** velocities to scalar-colored execution.
2. **Do NOT rely on `array[4, T]` compiler auto-vectorization:** Without explicit SIMD intrinsics, gather/scatter overhead outweighs the scalar loop — especially for `float64` on baseline SSE2 (only 2 lanes wide, causing register spills and a 4.5× slowdown). Explicit SSE2/AVX2/NEON intrinsics (e.g., via thin `{.importc.}` wrappers or `nimsimd`) are only worthwhile once we have full 3D 4-point contact manifolds with anisotropic `I_world^-1` and 2D Coulomb friction (higher arithmetic intensity per gather/scatter).
3. **Scalar graph coloring pays for itself immediately:** Coloring takes ~12 µs and gives both static-last solver priority and a 1.04×–1.15× speedup in `float32` (plus deterministic multi-core parallelism later).

---

## 4. Proposed Layer 3 Module API Specs

All modules live under `src/nim_physics/dynamics/`, generic over `T: SomeFloat`, zero-allocation in hot loops (reusing caller/manager buffers via `setLen(0)`).

### 4.1 `src/nim_physics/dynamics/islands.nim`
```nim
type
  UnionFind* = object
    parent*: seq[int32]
    rank*: seq[uint8]

  Island* = object
    id*: int32                # canonical deterministic ID (0..numIslands-1)
    minBodyIdx*: int32        # smallest dynamic body index (canonical sort key)
    bodyStart*, bodyCount*: int32
    contactStart*, contactCount*: int32
    allCanSleep*: bool

  IslandBuilder* = object
    uf*: UnionFind
    bodyToIsland*: seq[int32] # -1 for static/sleeping bodies
    islandBodies*: seq[int32] # flat contiguous body indices grouped by island
    islands*: seq[Island]

func initUnionFind*(n: int): UnionFind
proc reset*(uf: var UnionFind, n: int)
proc find*(uf: var UnionFind, x: int32): int32 {.inline.}
proc unite*(uf: var UnionFind, a, b: int32) {.inline.}

# Deterministic build: given active dynamic body count and canonicalized edges (a, b) where b < 0 means static,
# assigns canonical island IDs sorted by each component's minimum body index.
proc buildIslands*(ib: var IslandBuilder, numDynamicBodies: int,
                   edges: openArray[(int32, int32)])
```

### 4.2 `src/nim_physics/dynamics/sleeping.nim`
```nim
type
  SleepConfig*[T: SomeFloat] = object
    maxMovement*: T           # max bounding-sphere radius (default ~0.01 m)
    timeBeforeSleep*: T       # seconds within envelope (default 0.5 s)

  SleepTracker*[T: SomeFloat] = object
    anchor*: Vec3[T]          # world-space reference point to prevent far-origin drift
    sphereCenter*: array[3, Vec3[T]] # relative to anchor
    sphereRadius*: array[3, T]
    sleepTime*: T
    initialized*: bool

func sleepTestPoints*[T: SomeFloat](pos: Vec3[T], q: Quat[T],
                                    localHalfExtents: Vec3[T]): array[3, Vec3[T]]
proc resetSleepTracker*[T: SomeFloat](st: var SleepTracker[T],
                                      pts: array[3, Vec3[T]])
# Returns true if body has stayed inside maxMovement envelope for >= timeBeforeSleep.
proc updateSleepTracker*[T: SomeFloat](st: var SleepTracker[T],
                                       pts: array[3, Vec3[T]],
                                       dt: T, cfg: SleepConfig[T]): bool
```

### 4.3 `src/nim_physics/dynamics/graph_color.nim`
```nim
const
  GraphColorCount* = 24
  DynamicColorCount* = 20
  StaticColorStart* = 20
  OverflowColorIndex* = 23

type
  ConstraintGraph* = object
    buckets*: array[GraphColorCount, seq[int32]]
    usedMasks: seq[uint32]

proc colorEdges*(cg: var ConstraintGraph, numBodies: int,
                 edges: openArray[(int32, int32)])
```

---

## 5. Numerical & Behavioral Invariant Test Plan

### Island Invariants
- **IS-1 (Connected components equivalence):** On random sparse/dense graphs (including disconnected components and singletons), `buildIslands` produces the exact same vertex partitions as a reference BFS.
- **IS-2 (Static body isolation):** Two dynamic bodies touching the same static floor (`b = -1`) with no mutual constraint remain in **2 separate islands**.
- **IS-3 (Canonical determinism):** Permuting the input edge list produces **identical** `Island.id` assignments and identical sorted `islandBodies` slices for every body.

### Sleeping Invariants
- **SL-1 (Pure rotation non-sleep):** A body with `v = 0` spinning purely around any principal axis `X`, `Y`, or `Z` at `ω = 0.2 rad/s` (extent `0.5 m`) resets its sleep spheres and **never sleeps** (verifying the 3-point test catches all 3 rotation axes).
- **SL-2 (Slow creep non-sleep):** A body drifting at `v = 0.005 m/s` (below typical velocity-only thresholds) exceeds `maxMovement = 0.01 m` within `2 s` and **never sleeps**.
- **SL-3 (Micro-jitter sleep):** A resting body oscillating by `±0.1 mm` around equilibrium stays inside `maxMovement = 0.01 m` and **sleeps cleanly** after `timeBeforeSleep = 0.5 s`.
- **SL-4 (Far-from-origin precision):** Repeat SL-1..SL-3 centered at `(1e6, -1e6, 1e6)` in `float64` (and `(1e4, 0, 0)` in `float32`): anchor-relative spheres match origin behavior to machine precision.

### Graph Coloring Invariants
- **GC-1 (Zero conflict guarantee):** For every non-overflow color `c in 0 ..< OverflowColorIndex`, no dynamic body index appears more than once across all edges in `buckets[c]`.
- **GC-2 (Partition completeness):** Every input edge index `0 ..< edges.len` appears in **exactly one** bucket.
- **GC-3 (Static-last priority):** On the 10×10×10 stack, 100% of dynamic–static floor contacts land in `StaticColorStart ..< OverflowColorIndex` (`20..22`).
- **GC-4 (Bitwise batch equivalence):** Solving each color sequentially vs in 4-wide chunks yields `0.000e+00` difference in final velocities across `float32` and `float64`.

---

## 6. Cartograph Registry Search & Extraction Plan

- **Departments checked:** `.cartograph/departments/` contains only `woodworking` (no physics/simulation department).
- **Library searched:** `rg -L -l -i "(graph|union|disjoint|island|sleep|color|bvh|aabb|gjk|epa|collision|physics|simd|spatial|xpbd|soft)" .cartograph/library --glob "widget.json"` returned only 2 matches (`modeling-sendcutsend-dfm-python` and our own `universal-aabb3d-nim`). Existing Nim widgets in `.cartograph/library/universal/` are the 5 we extracted in Cycles 3 & 7 (`aabb3d`, `quat3d`, `fp-state-hash`, `symplectic-integrators`, `rigid-rotation`).
- **Planned Cartograph widget extractions (when Layer 3 is built):**
  1. `universal-union-find-nim`: Pure, generic path-halving + union-by-rank Disjoint-Set Union with deterministic canonical component labeling (useful across graphs, meshes, image labeling, and physics islands).
  2. `universal-graph-coloring-nim`: Pure greedy bitmask edge-colorer for undirected graphs with configurable priority color ranges and overflow bucket (useful for parallel task scheduling, register/resource allocation, and physics constraint batching).
