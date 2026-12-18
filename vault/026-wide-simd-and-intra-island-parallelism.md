# 026 — Wide-4 SIMD Constraint Kernels & Intra-Island Graph-Colored Parallelism

**Cycle:** 25 (Slot 1 — Research, Synthesis & Vault Building, targeting Build Slice 7 at Cycle 27)
**Date:** 2026-12-17
**Hardware / Toolchain:** Intel Xeon (8 cores, 384 KiB L1d / 16 MiB L2 / 320 MiB L3; ISA flags: `sse2`, `sse4_1`, `sse4_2`, `avx`, `avx2`, `fma`, `avx512f/dq/bw/vl`), Nim 2.4.4, GCC 14.2.0 (Debian 14.2.0-19), `--passC:"-ffp-contract=off"`.

---

## 1. Problem Statement & Motivation

Build Slice 6 (Note 024) delivered deterministic multi-island parallelism (`stepParallel`, 2.64–4.32× on independent islands) and zero-allocation steady-state stepping across Layers 2, 3, and 5. Two major performance gaps remain:

1. **Scalar `float32` is slower than scalar `float64` in the contact solver.** Cycle 8 (Note 009) showed that naive `array[4, T]` gather-solve-scatter does *not* auto-vectorize profitably under GCC 14.2.0 (0.73×–0.84× in `float32`). Explicit SIMD intrinsics over pre-packed AoSoA wide constraints are needed to unlock true `float32` throughput gains over both scalar `float32` and scalar `float64`.
2. **A single large connected pile forms 1 giant island.** Multi-island `stepParallel` dispatches islands across `ForkJoinPool`, which falls back to 1 thread when all dynamic bodies belong to a single connected component (e.g., a 6×6×10 or 10×10×10 stacked box pile with 984–2,800 contacts). Intra-island graph-colored parallelism is required to scale single-island scenes across 2–8 cores without sacrificing **100% bitwise determinism** or **0.00 allocs/step**.

---

## 2. Literature & Reference Engine Synthesis

### 2.1 Box2D v3 (`b2ContactConstraintSIMD`, Catto 2024)
- **Reference:** Erin Catto, *"SIMD Matters"*, Box2D Blog (Aug 19, 2024), `https://box2d.org/posts/2024/08/simd-matters/`.
- **Core architecture:**
  - Persistent greedy bitmask graph coloring assigns each contact edge to a color bucket such that no dynamic body appears more than once per non-overflow color (static bodies are excluded from bitsets so they never cause conflicts).
  - Within each color bucket, constraints are packed into AoSoA wide structs (`b2FloatW` = `__m128` for 4-wide SSE2 / `float32x4_t` for 4-wide NEON / `__m256` for 8-wide AVX2).
  - Inside the velocity solver loop, body velocities are gathered into `b2BodyW`, solved using branchless wide math (`b2DotW`, `b2MulW`, `b2MaxW`), and scattered back to scalar bodies.
  - **Catto's empirical finding (AMD 7950X, 5,050-body pyramid, 4 workers):** Scalar = 1.91 ms (524 fps), SSE2 = 1.02 ms (982 fps, **1.87×**), AVX2 = 0.90 ms (1117 fps, **2.12×**, +14% over SSE2), Apple M2 NEON = 0.95 ms vs 1.47 ms scalar (**1.55×**).
  - **Crucial confirmation of Cycle 8:** Catto explicitly notes that his scalar reference struct `struct b2FloatW { float x, y, z, w; };` did *not* auto-vectorize profitably even with data arranged for SIMD; hand-written intrinsics were required.

### 2.2 Jolt Physics (Rouwe 2022–2024)
- **Reference:** Jorrit Rouwe, *Jolt Physics Architecture Documentation* (`https://jrouwe.github.io/JoltPhysicsDocs/4.0.2`).
- Jolt runs multi-island parallelism for small islands and switches to **intra-island parallel batches** for large islands, synchronizing per batch via lock-free job barriers. For deterministic builds, Jolt sorts constraints canonically before batching and avoids cross-thread floating-point reduction order variance.

### 2.3 Nim 2.4.4 + GCC 14.2.0 C Backend SIMD Idioms
- **Explicit C intrinsics (`{.importc, header: "<xmmintrin.h>" / "<immintrin.h>", bycopy.}`):** Zero-overhead direct mapping to `__m128` (SSE2, baseline on all x86-64 CPUs), `__m256` / `__m256d` (AVX2, gated behind `-d:useAvx2` / `defined(amd64)`), and `float32x4_t` / `float64x2_t` on ARM64 NEON (`defined(arm64)`, `<arm_neon.h>`), with a pure-Nim `array[4, T]` scalar fallback for unknown targets.
- **Bitwise Determinism under `--passC:"-ffp-contract=off"`:**
  - Every IEEE-754 arithmetic operation (`add`, `sub`, `mul`, `div`, `sqrt`) in SSE2/AVX2 uses the exact same rounding rules as scalar SSE/AVX instructions when FMA contraction is disabled (`-ffp-contract=off`, already enforced in `config.nims`).
  - **Branchless masking discipline:** Conditional branches in `solveOneContact` (`if sep > 0`, `if det > eps^2`, `if magSq > maxF^2`, `if pi < c.count`, `if dynA`) must be converted to safe masked `select(mask, tVal, fVal)` *before* divisions and square roots (e.g., `safeDet = select(detMask, det, 1.0)`, `safeMagSq = select(clampMask, magSq, 1.0)`) so inactive lanes never trigger `0/0 = NaN` or `sqrt(<0)`.
  - **Static-body zero-masking:** During AoSoA packing, static/kinematic endpoints pack `invMass = 0` and `invInertiaWorld = 0` into the wide registers and set `dynA[k] = false` so scatter skips static bodies cleanly without branches in the inner math loop.
  - **Signed-zero safety:** Canonical FNV-1a `StateHasher` normalizes `-0.0 -> +0.0`, and masking `deltaN = and(activeMask, newN - oldN)` ensures inactive lanes contribute exact `0.0` updates.

---

## 3. Empirical Prototype Methodology & Measured Results

Two standalone Nim 2.4.4 prototypes were written and benchmarked in `vault/prototypes/`:
- `vault/prototypes/cycle25_simd_contact_proto.nim`: AoSoA Wide-4 SSE2 (`f32`), Wide-8 AVX2 (`f32`), and Wide-4 AVX2 (`f64`) kernels for both `TGS_Soft` rigid contacts (10×10×10 stack, 2,800 mixed 2/3/4-point speculative + penetrating contacts, 12 passes = 4 substeps × (2 bias + 1 relax)) and Coupled 2×2 Block Stable Neo-Hookean XPBD tetrahedra (8,640 tets, 8 substeps).
- `vault/prototypes/cycle25_intra_island_proto.nim`: Intra-island graph-colored parallelism over `ForkJoinPool` (both Scalar and Wide-4 SSE2) on single giant connected piles (6×6×10 = 360 dynamic bodies / 984 contacts, and 10×10×10 = 1,000 dynamic bodies / 2,800 contacts — verified 1 island, 7 active colors, 0 overflow), audited with `-d:nimAllocStats`.

### 3.1 Prototype 1 — Explicit SIMD Kernel Throughput & Bitwise Identity (Single-Threaded, 25-Trial Median)

#### Rigid Contacts (`TGS_Soft`, 10×10×10 stack, 2,800 contacts, 12 passes, 0 overflow)

| Mode & Build | Scalar Colored (ms) | SIMD Solve-Only (ms) | Solve Speedup | AoSoA Pack (ms) | Total Speedup (Pack+Solve) | FNV-1a Hash | Bitwise Exact? |
|---|---:|---:|---:|---:|---:|---|---|
| **f32 SSE2 Wide-4** (Rel, ARC, `-mavx2`) | 7.603 | **2.298** | **3.31×** | 0.238 | **3.00×** | `0xa49ab3b11860d2b6` | **EXACT** (`maxDiff=0.000e+00`) |
| **f32 AVX2 Wide-8** (Rel, ARC, `-mavx2`) | 7.603 | **1.985** | **3.83×** | 0.229 | **3.43×** | `0xa49ab3b11860d2b6` | **EXACT** |
| **f32 SSE2 Wide-4** (Rel, ARC, SSE2-only) | 7.674 | **2.312** | **3.32×** | 0.257 | **2.99×** | `0xa49ab3b11860d2b6` | **EXACT** (`maxDiff=0.000e+00`) |
| **f32 SSE2 Wide-4** (Rel, ORC, `-mavx2`) | 7.624 | **2.302** | **3.31×** | 0.322 | **2.91×** | `0xa49ab3b11860d2b6` | **EXACT** (`maxDiff=0.000e+00`) |
| **f32 AVX2 Wide-8** (Rel, ORC, `-mavx2`) | 7.624 | **1.991** | **3.83×** | 0.311 | **3.31×** | `0xa49ab3b11860d2b6` | **EXACT** |
| **f32 SSE2/AVX2** (Debug, ARC, `-mavx2`) | 117.431 | 97.912 / 54.019 | 1.20× / 2.17× | 1.219 / 1.059 | 1.18× / 2.13× | `0xa49ab3b11860d2b6` | **EXACT** |
| **f64 AVX2 Wide-4** (Rel, ARC, `-mavx2`) | 6.830 | **2.875** | **2.38×** | 0.371 | **2.10×** | `0xb0bda21516539e25` | **EXACT** |
| **f64 AVX2 Wide-4** (Rel, ORC, `-mavx2`) | 6.868 | **2.881** | **2.38×** | 0.423 | **2.08×** | `0xb0bda21516539e25` | **EXACT** |
| **f64 AVX2 Wide-4** (Debug, ARC, `-mavx2`) | 120.079 | 99.533 | 1.21× | 1.670 | 1.19× | `0xb0bda21516539e25` | **EXACT** |

**Key takeaways:**
- **`float32` now decisively beats `float64`:** Wide-4 SSE2 `f32` total time (**2.54 ms**) is **2.69× faster than scalar `f64` (6.83 ms)** and **1.28× faster than AVX2 `f64` (3.25 ms)** — without even requiring `-mavx2`!
- **Packing cost is amortized cleanly:** Packing 2,800 contacts into AoSoA wide-4 structs once per frame takes only **0.238 ms** (~9% of solve time) across 12 TGS_Soft passes.
- **Wide-8 AVX2 adds +14% over Wide-4 SSE2** (2.54 ms -> 2.21 ms total), matching Erin Catto's Box2D v3 finding (+14%) because 8-pair random body velocity gather/scatter saturates L1/L2 load ports. Thus **Wide-4 SSE2 (baseline x86-64)** captures ~88% of the total SIMD win with zero ISA portability risk, while **Wide-4 AVX2** unlocks **2.10×** for `float64` scientific workloads.

#### Coupled 2×2 Block Stable Neo-Hookean XPBD Tetrahedra (8,640 tets, 8 substeps, static AoSoA pack)

| Precision & Build | Scalar (ms) | Wide-4 SIMD (ms) | Speedup | FNV-1a Hash | Bitwise Exact? |
|---|---:|---:|---:|---|---|
| **f32 SSE2 Wide-4** (Rel, ARC, `-mavx2`) | 4.710 | **3.171** | **1.49×** | `0xd9c8c9cbeec11d1b` | **EXACT** |
| **f32 SSE2 Wide-4** (Rel, ORC, `-mavx2`) | 4.690 | **3.100** | **1.51×** | `0xd9c8c9cbeec11d1b` | **EXACT** |
| **f32 SSE2 Wide-4** (Rel, ARC, SSE2-only) | 4.953 | **3.282** | **1.51×** | `0xd9c8c9cbeec11d1b` | **EXACT** |
| **f64 AVX2 Wide-4** (Rel, ARC, `-mavx2`) | 3.694 | 3.712 | 0.99× | `0x362c7c6c843a90ba` | **EXACT** |
| **f64 AVX2 Wide-4** (Rel, ORC, `-mavx2`) | 3.618 | 3.545 | 1.02× | `0x362c7c6c843a90ba` | **EXACT** |

**Why `f64` SNH Wide-4 AVX2 is break-even (~1.0×) while `f32` SSE2 is 1.51×:**
Each `TetRestWide4_f64` stores two packed 3×3 `Mat3x4_f64` matrices (`dmInv` and `qT` = 576 B) plus 16 vertex position gather/scatters (384 B) = ~1 KB working set per 4-tet chunk, causing YMM register spills (only 16 YMM registers on x86-64) and L1d bandwidth pressure. In `f32` SSE2, working-set size halves and Wide-4 beats scalar `f64` (**3.10 ms vs 3.62 ms**). **Design decision:** Enable Wide-4 SIMD SNH by default for `float32` (1.51× gain), and keep scalar (or opt-in AVX2) for `float64` SNH (since hypergraph-colored multi-threading already delivers 3.64× on `f64` SNH).

### 3.2 Prototype 2 — Intra-Island Graph-Colored Parallelism + Wide-4 SIMD on a Single Giant Island

Measured in `-d:release --threads:on --mm:arc` (and verified identically under `--mm:orc`), 25-trial median, including per-frame AoSoA packing + 12 TGS_Soft passes + impulse unpack, audited with `-d:nimAllocStats`:

#### Scene A: Single-Island 6×6×10 Pile (360 dynamic bodies, 984 contacts, 1 island, 7 active colors, 0 overflow)

| Mode | T=1 (ms) | T=2 (ms) | T=4 (ms) | T=8 (ms) | Max Speedup vs Scalar T=1 | Hash (All T=1..8) | Steady-State Allocs |
|---|---:|---:|---:|---:|---:|---|---:|
| **Scalar Colored** | 2.644 (1.00×) | 1.648 (1.60×) | 1.083 (2.44×) | 0.664 (3.98×) | **3.98×** | `0xf41a5a01eb10d190` | **0** |
| **Wide-4 SSE2 Colored** | 0.912 (2.90×) | 0.692 (3.82×) | 0.542 (4.87×) | **0.477 (5.55×)** | **5.55×** | `0xf41a5a01eb10d190` | **0** |

#### Scene B: Single-Island 10×10×10 Pile (1,000 dynamic bodies, 2,800 contacts, 1 island, 7 active colors, 0 overflow)

| Mode | T=1 (ms) | T=2 (ms) | T=4 (ms) | T=8 (ms) | Max Speedup vs Scalar T=1 | Hash (All T=1..8) | Steady-State Allocs |
|---|---:|---:|---:|---:|---:|---|---:|
| **Scalar Colored** | 7.562 (1.00×) | 4.232 (1.79×) | 2.555 (2.96×) | 1.520 (4.97×) | **4.97×** | `0xd71b7c67072ebb27` | **0** |
| **Wide-4 SSE2 Colored** | 2.620 (2.89×) | 1.787 (4.23×) | 1.222 (6.19×) | **0.989 (7.65×)** | **7.65×** | `0xd71b7c67072ebb27` | **0** |

*(Under `--mm:orc`, 10×10×10 Wide-4 SSE2 T=8 achieved **0.982 ms (7.67×)** with identical hash `0xd71b7c67072ebb27`.)*

### 3.3 Critical Nim ARC Zero-Alloc Trap Caught by `-d:nimAllocStats`
In the first run of Prototype 2, `Wide-4 SSE2` reported 1 heap allocation per step (`allocs=25` over 25 trials) while `Scalar` reported `0`. The culprit was a single line:
```nim
let b = colors.buckets[c]   # <-- COPIES seq[int32] under Nim ARC/ORC!
```
Replacing `let b = colors.buckets[c]` with direct indexing `colors.buckets[c][i]` (or passing `colors.buckets[c]` to an `openArray[int32]` helper) eliminated every single allocation (**`allocs=0`** across all 25 trials × 8 thread/SIMD configs). **Rule for Build Slice 7:** Never bind a nested `seq` to a local `let` variable inside a hot loop; index directly or pass as `openArray`.

---

## 4. Architectural Recommendation & Draft API Spec for Build Slice 7

### 4.1 Determinism Contract: Canonical vs Colored-SIMD Modes
- Existing `step(w, dt)` and multi-island `stepParallel(w, dt, pool)` solve contacts in canonical pair order `0 ..< nContacts` (exact match between serial and multi-island parallel).
- Graph-colored solving reorders contacts by color `0 ..< 23` (dynamic–static contacts last in `20..22`, overflow in `23`). Because Gauss-Seidel is order-dependent, **colored order** produces a distinct (and physically *better* for stacks, because floor contacts solve last) deterministic trajectory from canonical uncolored order.
- **Invariant:** Within colored mode (`enableColoredSimd = true` or `useIntraIslandColoring = true`), **Scalar Colored T=1 == Scalar Colored T=2/4/8 == Wide-4 SIMD Colored T=1/2/4/8 == Debug == Release == ARC == ORC (100% bitwise FNV-1a equality)**.

### 4.2 Module Layout (Layer 0 / Layer 3 / Layer 5)
1. **`src/nim_physics/math/simd4.nim`** (re-export of Cartograph widget `universal-simd4-nim`):
   - Portable 4-wide SIMD abstraction parameterized over `T: SomeFloat`:
     - `Float4[float32]`: `__m128` (SSE2 on x86-64), `float32x4_t` (NEON on ARM64), or `array[4, float32]` fallback.
     - `Float4[float64]`: `__m256d` (AVX2 when `-d:useAvx2` on x86-64), or `array[4, float64]` fallback (100% bitwise-identical semantics).
     - `Vec3x4[T]`, `Mat3x4[T]`: `+`, `-`, `*`, `/`, `sqrt4`, `max4`, `min4`, `cmpGt4`, `select4`, `and4`, `dot4`, `lengthSq4`, `cross4`, `mulMatVec4`, `mulMatMat4`, `pack4`, `unpack4`.
2. **`src/nim_physics/dynamics/solver_simd.nim`**:
   - `SolverPointWide4[T]`, `SolverContactWide4[T]`, `ColoredSimdScratch[T]` (embedded in `WorldScratch[T]`, zero steady-state allocs).
   - `packColorBucketsWide4[T](arena, contacts, colors, scratch)` — packs each non-overflow color bucket `0 ..< overflowColor` into 4-wide AoSoA chunks + scalar tail.
   - `warmStartColoredWide4[T]`, `solveColoredWide4[T]`, `applyRestitutionColoredWide4[T]`, `unpackImpulsesWide4[T]`.
   - Hybrid intra-island dispatch inside `world.nim`:
     - When an island has `nContacts >= pCfg.minIntraIslandContacts` (default `128`) and `activeIslands < pool.threadCount()`, dispatch that large island's color buckets across `pool` with per-color `parallelFor` (when `bucketLen >= pCfg.minColorBucketParallel`, default `32`) and Wide-4 SIMD chunks.
     - Small independent islands continue to run in parallel across islands via LPT scheduling (and can still use single-threaded Wide-4 SIMD inside each island!).
3. **`src/nim_physics/soft/xpbd_simd.nim`** (optional extension for `float32` SNH):
   - `TetRestWide4[T]` cached lazily inside `SoftBody[T]` alongside `tetColors` (static pack once at mesh creation, 0 per-frame pack cost).
   - Used automatically for `float32` SNH buckets in `stepSoftBody` and `stepSoftBodyParallel` (1.51× single-thread speedup, stacks multiplicatively with hypergraph-colored multi-threading).

### 4.3 Verification Invariants for Build Slice 7
- **SIMD-1 (Bitwise Contact Identity):** On 6×6×10 and 10×10×10 stacks (mixed 2/3/4-point speculative + penetrating contacts), `Scalar Colored == Wide-4 SIMD Colored` with `maxDiff == 0.0` and exact FNV-1a `worldStateHash` match across `float32`/`float64`, Debug/Release, ARC/ORC.
- **SIMD-2 (Bitwise SNH Identity):** On 8,640-tet SNH cube, `Scalar SNH == Wide-4 SIMD SNH` with exact FNV-1a hash match across `float32`/`float64`, ARC/ORC.
- **SIMD-3 (Intra-Island Thread Invariance):** On a single giant 1-island pile, `T=1 == T=2 == T=4 == T=8` FNV-1a `worldStateHash` exact match for both Scalar Colored and Wide-4 SIMD Colored.
- **SIMD-4 (Zero Steady-State Allocations):** `-d:nimAllocStats` reports `0.00 allocs/step` for intra-island colored parallel + Wide-4 SIMD stepping under ARC and ORC.
- **SIMD-5 (Throughput Gate):** Release `float32` Wide-4 SSE2 contact solver achieves `>= 2.5×` speedup over scalar `float32` (T=1) and `>= 5.0×` combined speedup at T=8 on the 10×10×10 single-island pile.

---

## 5. Cartograph Registry Search & Widget Extraction Plan

- **Departments checked:** `.cartograph/departments/` contains only `woodworking` (no physics/SIMD department).
- **Library searched:** Inspected all 23 active widgets in `.cartograph/library/` (18 Nim universal widgets from our prior slices + 5 Python/OpenSCAD modeling widgets). **No existing SIMD, wide-vector, or AoSoA packing widget exists** in any language.
- **Existing widgets reused directly:**
  - `universal-fork-join-pool-nim` (spin-then-park zero-syscall barrier for per-color intra-island dispatch)
  - `universal-graph-coloring-nim` (24-color bitmask rigid contact coloring with static-last priority)
  - `universal-hypergraph-coloring-nim` (arbitrary-arity SNH tet coloring)
  - `universal-fp-state-hash-nim` (canonical FNV-1a bitwise verification)
- **New Cartograph widget extraction candidate for Build Slice 7:**
  - **`universal-simd4-nim`**: Portable, zero-allocation 4-wide IEEE-754 SIMD math primitives (`Float4[T]`, `Vec3x4[T]`, `Mat3x4[T]`) for Nim `float32` (SSE2 `__m128` / NEON `float32x4_t` / scalar fallback) and `float64` (AVX2 `__m256d` / scalar fallback), enforcing `-ffp-contract=off` bitwise equivalence with scalar math, branchless masked `select4` / safe division, and AoSoA `pack4`/`unpack4` helpers. Reusable across physics solvers, ray tracers, particle systems, and numerical kernels.
