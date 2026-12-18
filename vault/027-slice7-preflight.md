# Note 027: Build Slice 7 Pre-Flight — Wide-4 SIMD, Intra-Island Colored Parallelism & Swept Thin-Shell CCD

*Cycle 26 (Slot 2 Pre-Flight) — 2026-12-17*
*Unifies Cycle 24 (`025-swept-thin-shell-cloth-ccd.md`) and Cycle 25 (`026-wide-simd-and-intra-island-parallelism.md`) into an executable Build Slice 7 specification for Cycle 27.*

---

## 1. Scope & Architecture Overview

Build Slice 7 delivers two high-impact vertical slices across Layers 0, 2, 3, and 5 while preserving 100% backward compatibility with all 7 existing test suites and 0.00 steady-state heap allocations/step:

1. **Track A — Portable Wide-4 SIMD & Intra-Island Graph-Colored Parallelism:**
   - **Layer 0 (`src/nim_physics/math/simd4.nim`):** Re-exports Cartograph widget `universal-simd4-nim` providing `Float4[T]`, `Vec3x4[T]`, `Mat3x4[T]`, branchless `select4`, and AoSoA `pack4`/`unpack4` (SSE2 `__m128` baseline on x86-64 for `float32`, AVX2 `__m256d` opt-in via `-d:useAvx2` for `float64`, NEON on ARM64, and bitwise-equivalent `array[4, T]` scalar fallback).
   - **Layer 3 (`src/nim_physics/dynamics/solver_simd.nim` & `world.nim`):** Explicit `SolveOrder` selector (`soCanonical` default, `soColoredScalar`, `soColoredSimd`), 4-wide AoSoA packing of 24-color contact buckets, and hybrid multi-island / intra-island `ForkJoinPool` dispatch so single giant piles scale across threads with 100% bitwise FNV-1a determinism.
   - **Layer 5 (`src/nim_physics/soft/xpbd_simd.nim`):** Static AoSoA `TetRestWide4[T]` cache aligned to `sb.tetColors` buckets for `float32` Coupled 2×2 SNH tetrahedra (1.51× single-thread gain, stacking multiplicatively with hypergraph-colored multi-threading).

2. **Track B — Swept Thin-Shell / Cloth VF & EE Continuous Collision Detection:**
   - **Layer 5 (`src/nim_physics/soft/thin_shell_ccd.nim`):** Re-exports Cartograph widget `universal-thin-shell-ccd-nim` providing capped-gap Additive CCD (`accdVertexFace`, `accdEdgeEdge`), fixed-stack Tight Inclusion (`tiVertexFace`, `tiEdgeEdge`), and Ericson closest-point primitives (`closestPointOnTriangle`, `closestPointsSegmentSegment`).
   - **Layer 2 (`src/nim_physics/collision/broadphase.nim`):** Add zero-allocation `queryAabb(tree, bounds, outIds, scratchStack)` overload.
   - **Layer 5 (`src/nim_physics/soft/soft_body.nim` & `xpbd.nim`):** Store surface `tris` and canonical deduplicated `surfEdges` on `SoftBody[T]`; maintain reusable swept `triBvh` / `edgeBvh` in `SoftScratch[T]`; resolve swept VF/EE impacts via pre-impact normal XPBD projection + Müller (2020) §3.5 positional Coulomb friction.

3. **Track C — Verification & Benchmarks:**
   - New test suite `tests/test_simd_and_thin_shell_ccd.nim` enforcing `SIMD-1..SIMD-5` and `CCD-1..CCD-4`.
   - Extend `benchmarks/bench_suite.nim` with Scene 7 (`single_island_pile_simd`) and Scene 8 (`cloth_swept_ccd`).

---

## 2. Pre-Flight Codebase Audit — 5 Integration Traps Caught

Auditing the live codebase (`broadphase.nim`, `solver.nim`, `world.nim`, `graph_color.nim`, `soft_body.nim`, `xpbd.nim`) surfaced 5 concrete traps to prevent before writing code:

1. **`broadphase.nim` `queryAabb` allocates a stack `seq` per call (Lines 340–353):**
   - Live `queryAabb(tree, bounds, outIds)` executes `var stack = newSeqOfCap[int32](64)` on every invocation. Calling this per cloth vertex in `stepSoftBody` would cause `O(V)` heap allocations per substep.
   - **Fix:** Add `proc queryAabb*[T: SomeFloat](tree: DynamicBvh[T]; bounds: Aabb[T]; outIds: var seq[int32]; scratchStack: var seq[int32])` reusing `scratchStack` (matching existing `queryPairs`), and route the 3-arg overload to it.

2. **Nim ARC/ORC nested `seq` binding copies heap memory (Note 026 §3.3):**
   - Writing `let b = colors.buckets[c]` inside a solver loop triggers a full `seq[int32]` copy under ARC/ORC.
   - **Fix:** Always index `colors.buckets[c][i]` directly or pass `colors.buckets[c]` to an `openArray[int32]` helper. Verify `0.00 allocs/step` under `-d:nimAllocStats`.

3. **Global vs Per-Island Graph Coloring Bitwise Equivalence:**
   - Connected components (islands) have strictly disjoint body index sets, so running `colorConstraintsInto` globally over canonical contacts `0 ..< nContacts` assigns the *exact* same colors and bucket order as coloring each island independently.
   - **Dispatch invariant:** In `world.nim`:
     - `soCanonical` (default): unchanged serial & multi-island parallel paths (`step == stepParallel`).
     - `soColoredScalar` / `soColoredSimd`:
       - Single-island / few-island regime (`activeIslands.len < pCfg.minParallelIslands` and `nContacts >= pCfg.minIntraIslandContacts`): dispatch each non-overflow color bucket `c in 0 ..< overflowColor` via `pool.parallelFor` when `bucketLen >= pCfg.minColorBucketParallel`, then run overflow color `23` serially.
       - Multi-island regime (`activeIslands.len >= pCfg.minParallelIslands`): partition each island's contacts by their assigned color `0 ..< 24` into pre-allocated scratch slices and solve each island in color order `0 ..< 24` (scalar or Wide-4 SIMD).
     - Because islands are body-disjoint and color buckets within an island are body-disjoint, `step(soColoredScalar) == step(soColoredSimd) == stepParallel(soColoredScalar, T=1..8) == stepParallel(soColoredSimd, T=1..8)` to **100% bitwise FNV-1a equality** on both 1-island piles and multi-island scenes!

4. **Branchless SIMD Safe-Division & Portable Default Build Flags:**
   - Default `nimble test` compiles without `-mavx2` (keeping portability on any x86-64 CPU). `Float4[float32]` always uses baseline SSE2 `__m128` on `amd64`, while `Float4[float64]` uses AVX2 `__m256d` when `-d:useAvx2` is passed and falls back cleanly to `array[4, float64]` otherwise — with **identical bitwise results** under `-ffp-contract=off` (already set in `config.nims`).
   - All conditional denominators/radicands in Wide-4 contact and SNH kernels (`det`, `magSq`, `wSum`, `normalMass`) must be masked with `select4(mask, val, splat4(T(1)))` *before* `/` or `sqrt4` so inactive lanes never generate `NaN`/`Inf` or subnormal slowdowns.

5. **ACCD Entry-Side Normal & Canonical Determinism in `xpbd.nim`:**
   - Never compute the VF/EE projection normal at `t = 1` (after a high-speed vertex may have already crossed the triangle plane, inverting the normal). Always compute `nHat = normalize(pA(toi) - pB(toi))` at ACCD's conservative `toi` where `d(toi) > thickness`.
   - Filter out topologically adjacent primitives (VF: `v in tri`; EE: shared endpoint) and all-static stencils (`wSum <= 0`). Sort per-vertex VF candidate `triIdx` ascending with in-place insertion sort (0 allocs) before resolving so execution order is 100% deterministic.

---

## 3. Finalized Module API Specifications

### 3.1 `src/nim_physics/math/simd4.nim` (imports `cg/universal_simd4_nim`)
- `Float4*[T: SomeFloat]`: 4-lane SIMD vector (`__m128` for `f32` on x86-64 SSE2; `__m256d` for `f64` on x86-64 with `-d:useAvx2`; `float32x4_t` on ARM64 NEON; `array[4, T]` fallback).
- `Mask4*[T: SomeFloat]`: 4-lane comparison mask.
- `Vec3x4*[T: SomeFloat] = object x*, y*, z*: Float4[T]`
- `Mat3x4*[T: SomeFloat] = object c0*, c1*, c2*: Vec3x4[T]`
- Operations: `splat4`, `set4`, `pack4`, `unpack4`, `+`, `-`, `*`, `/`, `neg4`, `sqrt4`, `abs4`, `min4`, `max4`, `clamp4`, `cmpGt4`, `cmpGe4`, `cmpLt4`, `cmpLe4`, `and4`, `or4`, `not4`, `select4`, `dot4`, `lengthSq4`, `cross4`, `mulMatVec4`, `mulMatMat4`.

### 3.2 `src/nim_physics/dynamics/solver_simd.nim` & `world.nim`
- In `solver.nim`:
  ```nim
  type
    SolveOrder* = enum
      soCanonical     ## Default: canonical pair order (100% backward-compatible)
      soColoredScalar ## 24-color bucket order, scalar kernel (exact reference oracle)
      soColoredSimd   ## 24-color bucket order, Wide-4 SIMD AoSoA kernel + scalar tail
  ```
  Add `solveOrder*: SolveOrder` to `SolverConfig[T]` (default `soCanonical`).
- In `world.nim`:
  Add to `ParallelWorldConfig`:
  - `minIntraIslandContacts*: int = 128`
  - `minColorBucketParallel*: int = 32`
  Embed `simdScratch*: ColoredSimdScratch[T]` in `WorldScratch[T]` (pre-allocated AoSoA chunk buffers + per-color offset tables, 0 steady-state allocs).
- In `solver_simd.nim`:
  - `SolverPointWide4*[T]`, `SolverContactWide4*[T]`, `ColoredSimdScratch*[T]`
  - `packColorBucketsWide4*[T](arena, contacts, colors, scratch)`
  - `warmStartColorChunkWide4*[T](arena, chunk)`
  - `solveColorChunkWide4*[T](arena, chunk, soft, h, maxPenBias, useBias)`
  - `applyRestitutionColorChunkWide4*[T](arena, chunk)`
  - `unpackColorBucketsWide4*[T](contacts, scratch)` (writes updated impulses back to `contacts` for contact cache persistence)

### 3.3 `src/nim_physics/soft/thin_shell_ccd.nim` (imports `cg/universal_thin_shell_ccd_nim`)
- `ClosestTriResult*[T]`: `point: Vec3[T]`, `bary: array[3, T]`, `distSq: T`
- `ClosestSegResult*[T]`: `pointA, pointB: Vec3[T]`, `s, t, distSq: T`
- `CcdHit*[T]`: `hit: bool`, `toi: T`, `iters: int`, `normal: Vec3[T]`, `bary: array[3, T]`, `s, t: T`
- `closestPointOnTriangle*[T](p, a, b, c: Vec3[T]): ClosestTriResult[T]`
- `closestPointsSegmentSegment*[T](a0, a1, b0, b1: Vec3[T]): ClosestSegResult[T]`
- `accdVertexFace*[T](v0, a0, b0, c0, v1, a1, b1, c1: Vec3[T]; thickness: T; gapFactor: T = T(0.1); gapCap: T = T(1e-4); maxIters: int = 64): CcdHit[T]`
- `accdEdgeEdge*[T](a0, b0, c0, d0, a1, b1, c1, d1: Vec3[T]; thickness: T; gapFactor: T = T(0.1); gapCap: T = T(1e-4); maxIters: int = 64): CcdHit[T]`
- `tiVertexFace*[T](v0, a0, b0, c0, v1, a1, b1, c1: Vec3[T]; thickness: T = T(0); tol: T = T(1e-6); maxIters: int = 256): CcdHit[T]`
- `tiEdgeEdge*[T](a0, b0, c0, d0, a1, b1, c1, d1: Vec3[T]; thickness: T = T(0); tol: T = T(1e-6); maxIters: int = 256): CcdHit[T]`

### 3.4 `src/nim_physics/soft/soft_body.nim`, `xpbd.nim` & `xpbd_simd.nim`
- In `SoftBody[T]`:
  - `tris*: seq[array[3, int32]]` (populated by `initClothSoftBody`, optionally settable for tet boundary surfaces)
  - `surfEdges*: seq[array[2, int32]]` (deduplicated canonical `a < b` sorted lexicographically)
  - `tetWide4*: seq[TetRestWide4[T]]`, `tetWide4ColorOffsets*: seq[int32]`, `tetWide4TailStart*: seq[int32]`, `tetWide4Dirty*: bool`
- In `SoftScratch[T]`:
  - `triBvh*: DynamicBvh[T]`, `edgeBvh*: DynamicBvh[T]`, `triProxies*: seq[ProxyId]`, `edgeProxies*: seq[ProxyId]`
  - `ccdBvhReady*: bool`, `ccdBvhStack*: seq[int32]`, `ccdTriCandidates*: seq[int32]`, `ccdEdgePairs*: seq[BodyPair]`
- In `SoftSolverConfig[T]`:
  - `enableSweptCcd*: bool = false`
  - `ccdGapFactor*: T = T(0.1)`
  - `ccdMaxIters*: int = 64`
  - `useSimdSnh*: bool = false` (opt-in or enabled for `float32` colored SNH; bitwise-identical to colored scalar SNH)
- In `xpbd_simd.nim`:
  - `packTetColorsWide4*[T](sb: var SoftBody[T])` (packs 4-tet AoSoA chunks per hypergraph color bucket once when `tetWide4Dirty`)
  - `solveTetChunkWide4*[T](localPos: var seq[Vec3[T]]; invMass: seq[T]; chunk: TetRestWide4[T]; gamma, h: T)`

---

## 4. Verification Gate Matrix (Build Slice 7)

All gates must pass in **both `float32` and `float64`**, under **`--mm:arc` and `--mm:orc`**, and **Debug + Release**:

| Gate | Description | Pass Criterion |
|---|---|---|
| **SIMD-1** | Bitwise Contact Identity (6×6×10 & 10×10×10 piles, mixed 2/3/4-pt speculative + penetrating) | `soColoredScalar` vs `soColoredSimd`: `maxDiff == 0.0`, exact `worldStateHash` match (f32 & f64, Debug & Release, ARC & ORC) |
| **SIMD-2** | Bitwise SNH Identity (8,640-tet SNH cube) | Colored scalar SNH vs Wide-4 SIMD SNH: exact FNV-1a state hash match (f32 & f64) |
| **SIMD-3** | Intra-Island Thread Invariance (1 giant 1-island pile + multi-island scene) | `T=1 == T=2 == T=4 == T=8` exact `worldStateHash` match for both `soColoredScalar` and `soColoredSimd` |
| **SIMD-4** | Zero Steady-State Allocations (`-d:nimAllocStats`) | `0.00 allocs/step` on both intra-island Wide-4 SIMD rigid stepping and swept cloth CCD stepping |
| **SIMD-5** | Throughput Gate (Release, `float32`, 10×10×10 single-island pile) | Wide-4 SSE2 `T=1 >= 2.5×` vs Scalar `T=1`; Wide-4 SSE2 `T=8 >= 5.0×` vs Scalar `T=1` |
| **CCD-1** | Randomized 4,000-Query Oracle Audit (2k VF + 2k EE vs `float64` $L_2$ oracle) | `FN == 0`, `TOI overshoot == 0`, `allocCount == 0` in f32 & f64 |
| **CCD-2** | Analytical & Adversarial Thin-Shell Cases (T1 high-speed VF, T2 EE scissor, T3 coplanar `det===0` slide, T4 `1e5 m` shift) | All hit with safe conservative lower-bound TOI in f32 & f64 (ACCD + fixed-stack TI) |
| **CCD-3** | Cloth Anti-Tunneling & Momentum Conservation | High-speed vertex/sheet crossing: 0 triangle pass-throughs with `enableSweptCcd = true`, linear momentum conserved to `< 1e-5` (f32) / `< 1e-13` (f64), exact deterministic hash |
| **CCD-4** | Swept CCD Friction & Rest Stability | Sliding cloth over cloth with `friction > 0` decelerates tangentially without drift or explosion |
| **REG-1** | Full Backward-Compatibility Regression | All 7 existing `tests/test_*.nim` files pass unchanged under `nimble test` |

---

## 5. Cartograph Registry Audit, Reuse & Extraction Checklist

- **Departments checked:** `.cartograph/departments/` contains only `woodworking` (no physics, SIMD, or collision department).
- **Library searched:** Audited all 23 widgets in `.cartograph/library/` (18 Nim `universal-*` widgets from Slices 1–6 + 5 Python/OpenSCAD modeling widgets). Confirmed **no existing SIMD, AoSoA wide-math, or thin-shell VF/EE CCD widget exists**.
- **Existing Cartograph widgets reused in Build Slice 7:**
  - `universal-dynamic-bvh3d-nim` (swept triangle & edge broadphase in `SoftScratch[T]`)
  - `universal-fork-join-pool-nim` (intra-island per-color parallel dispatch)
  - `universal-graph-coloring-nim` (24-color rigid contact bucketing)
  - `universal-hypergraph-coloring-nim` (vertex-disjoint SNH tet bucketing)
  - `universal-fp-state-hash-nim` (bitwise determinism verification)
  - `universal-bench-stats-nim` (benchmark telemetry for Scenes 7 & 8)
- **New Cartograph widgets to extract, validate, and check in during Cycle 27:**
  1. **`universal-simd4-nim`** (`cartograph create simd4 --domain universal --language nim`):
     - Self-contained, zero external deps, generic `T: SomeFloat` 4-wide IEEE-754 SIMD primitives (`Float4[T]`, `Vec3x4[T]`, `Mat3x4[T]`, branchless `select4`, `pack4`/`unpack4`).
     - Tests verify bitwise scalar parity across `float32` (SSE2) and `float64` (AVX2 & scalar fallback), safe masked division (no NaN), and 0 heap allocations.
     - Offline runnable example demonstrating 4-wide batched 3D transforms & dot/cross products.
  2. **`universal-thin-shell-ccd-nim`** (`cartograph create thin-shell-ccd --domain universal --language nim`):
     - Self-contained, zero external deps, generic `T: SomeFloat` Ericson closest-point + capped-gap ACCD + fixed-stack Tight Inclusion VF/EE CCD.
     - Tests verify analytical T1–T4, randomized oracle audit (0 FN / 0 overshoot), and 0 heap allocations in `float32` & `float64`.
     - Offline runnable example demonstrating high-speed VF & EE scissor impact TOI detection.
  - Validate both with `cartograph validate cg/<dir>` before `cartograph checkin`.
