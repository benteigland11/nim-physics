# 057 — 3D Morton Z-Order Spatial Re-Sorting & Cache-Locality Scaling for XPBD-PBF Fluids

*Cycle 56 (Slot 0 — Research, synthesis, and vault building) | Date: 2026-12-18*

## 1. Research Question & Motivation

Build Slice 14 shipped Layer 6 (`src/nim_physics/fluid/`) with a deterministic 2-pass parallel CSR spatial-hash neighbor search (`FluidHashGrid[T]`) and Jacobi XPBD-PBF solver (`PbfFluidSystem[T]`). Particles remain in spawn order across steps. In long-running turbulent scenes (dam breaks, splashes, wave breaking) at `N >= 8,000`, spatial locality degrades: neighboring particles scatter across memory, causing L1/L2 cache misses during CSR queries, Jacobi density iterations, vorticity confinement, and XSPH passes.

This note answers four architectural questions empirically on Nim 2.4.4 (`-d:release --mm:arc --threads:on --passC:"-ffp-contract=off"`) against the live `PbfFluidSystem[T]`:

1. **Morton 3D encoding strategy:** Magic-bit 64-bit interleave vs 8-bit/10-bit LUT, unsigned 21-bit & signed biased `[-1048576, 1048575]` exactness, and relative min-cell offsetting for `universal-radix-sort64-nim` constant-byte skip.
2. **Neighbor-search architecture:** Periodic Morton Z-sort + $O(1)$ power-of-two spatial hash grid (Ihmsen et al., 2011; Bender `CompactNSearch`) vs hash-free Morton-sorted cell-range binary-search CSR.
3. **Scaling crossover & cadence:** At what `N` (`1,728`, `8,000`, `16,896`, `32,768`) and re-sort cadence `K` (`1, 8, 16`) does periodic Morton Z-sorting pay off in `float32` and `float64`, `T = 1` and `T = 8`, and does static boundary pre-sorting help?
4. **Determinism, zero-allocation steady state & Cartograph plan:** Bitwise equality across `T = 1, 2, 4, 8`, `0.00 allocs/step` under `-d:nimAllocStats`, particle-ID tracking options, and extraction of `universal-morton3d-nim`.

---

## 2. Literature & Reference Engine Grounding

- **Ihmsen, Akinci, Becker & Teschner (2011), *"A Parallel SPH Implementation on Multi-Core CPUs"*, Computer Graphics Forum 30(1):99–112:** Introduced periodic **Z-index (Morton) particle sorting** combined with spatial hashing on multi-core CPUs. Sorting particles along the 3D Z-order space-filling curve every `K` steps preserves cache locality in both neighbor search and SPH density/force loops while keeping $O(1)$ hash-table cell lookup.
- **Bender et al., *SPlisHSPlasH* / *CompactNSearch* (InteractiveComputerGraphics/CompactNSearch):** Implements `z_sort()` using 3D Morton keys over grid cells, recommending periodic re-sorting (e.g., every 10–100 steps) rather than every substep because particle displacement per substep is bounded by CFL ($v \Delta t < H$) so locality decays slowly.
- **Koschier, Bender, Solenthaler & Teschner (2022), *"A Survey on SPH Methods in Computer Graphics"*, Computer Graphics Forum 41(2):** Confirms that spatial hashing + periodic Z-curve sorting outperforms pure sort-and-binary-search on CPUs because 27 $O(1)$ hash probes beat 27 $O(\log C)$ binary searches over occupied cells.

---

## 3. Cartograph Audit & Widget Candidates

Searched `.cartograph/library/` (`rg -i "morton|z-order|zorder|hilbert|radix|spatial|pbf|fluid" .cartograph/library --glob "widget.json"`):

| Need | Existing Cartograph Widget | Status / Decision |
|---|---|---|
| Deterministic zero-alloc 64-bit radix sort | `universal-radix-sort64-nim` (installed in `cg/universal_radix_sort64_nim`) | **REUSE** directly via `radixSortByKey` (automatic constant-byte pass skip) |
| 3D Morton Z-order encode/decode & spatial permutation | **None exists** | **EXTRACT** in Build Slice 15 as `universal-morton3d-nim` v1.0.0 (pure Nim, zero deps, 21-bit unsigned + signed biased + 8-bit LUT fast path + zero-alloc relative-min Morton sort helper) |
| PBF fluid solver | `universal-pbf-fluid3d-nim` v1.0.0 | **UPGRADE** to v1.1.0 in Build Slice 15 with optional periodic Morton Z-sort + static boundary Z-sort |

---

## 4. Empirical Benchmarks & Verification (Nim 2.4.4, Release ARC, `-ffp-contract=off`)

All prototypes live in `vault/prototypes/`:
- `morton_pbf_scaling_proto.nim`
- `morton_pbf_32k_profile.nim`
- `morton_pbf_alloc_det_check.nim`

### 4.1 3D Morton Encode/Decode Exactness & Throughput (1,000,000 ops)

- **Bit-packing:** 21 bits per axis $\rightarrow$ 63-bit Morton code in `uint64` (`MortonMaxCoord = 0x1FFFFF'u32`, signed bias `MortonBias = 1048576'i32` covering `[-1,048,576, +1,048,575]` cells per axis — $\pm 104.8\text{ km}$ at $H = 0.1\text{ m}$).
- **Round-trip exactness:** Verified `decodeMorton3D(encodeMorton3D(x, y, z)) == (x, y, z)` across all corner combinations in `[0, 0x1FFFFF]^3` and `decodeMorton3DSigned(encodeMorton3DSigned(ix, iy, iz)) == (ix, iy, iz)` across `[-1048576, 1048575]^3`: **PASS**.
- **Throughput comparison:**

| Encoder | Table Size | Coverage | Measured Throughput | Speedup vs Magic-Bit |
|---|---:|---|---:|---:|
| Magic-bit 64-bit `splitBy3` | 0 B | Full 21-bit | `4.56 ns/op` | 1.00× |
| 10-bit LUT (`array[1024, uint32]`) | 4 KB | 10-bit only (`< 1024`) | `1.07 ns/op` | 4.26× |
| **8-bit LUT + tiered fast path (`Lut8`)** | **1 KB** (16 cache lines) | **Full 21-bit** (`<256` 1-lookup, `<65536` 2-lookup, full 3-lookup) | **`0.94 ns/op`** | **4.85×** |

**Decision:** Use the 1 KB `Lut8` encoder with tiered fast path for `encodeMorton3D` (exact bit-for-bit match to magic-bit across full 21-bit range, verified on all boundary triples), and magic-bit `compactBy3` for `decodeMorton3D`.

### 4.2 Relative Min-Cell vs Fixed-Bias `radixSortByKey`

Because `universal-radix-sort64-nim` automatically skips any byte that is constant across all keys:
- At `N = 16,896`, relative min-cell encoding (`ux = ix - minX`) runs in **`0.722 ms`** vs `0.812 ms` for fixed-bias (**1.13× faster**) because cell spans `< 256` fit in 3 bytes (3 radix passes instead of 6–8).
- At `N = 1,728` and `N = 8,000`, fixed-bias was slightly faster (`0.085 ms` vs `0.114 ms`, `0.247 ms` vs `0.337 ms`) because all particles were in the positive octant (so fixed-bias also had constant high bytes) without the extra `minX/minY/minZ` scan.
- **Architectural insight:** Relative min-cell is strictly safer for arbitrary-origin worlds (particles straddling `x = 0` flip bit 20 in fixed-bias, disabling high-byte skip across the entire domain), and costs only ~0.03–0.09 ms even on small scenes while winning at `N >= 16,896`. Use **relative min-cell** as the default.

### 4.3 Neighbor-Search Architecture: Hash Grid vs Morton Binary-Search Cell-Range CSR

Verified identical neighbor edge counts (`hashEdges == mortonEdges`) on all scenes:

| Scene (`float32`, serial CSR) | Edges | Power-of-Two `FluidHashGrid` | Morton Binary-Search CSR | `FluidHashGrid` Speedup |
|---|---:|---:|---:|---:|
| `N = 1,728` (`12×12×12`) | 44,308 | `3.743 ms` | `4.986 ms` | **1.33×** |
| `N = 8,000` (`20×20×20`) | 246,502 | `20.185 ms` | `27.561 ms` | **1.37×** |
| `N = 16,896` (`32×24×22`) | 537,946 | `45.583 ms` | `64.772 ms` | **1.42×** |
| `N = 8,000` (`float64`) | 247,856 | `20.344 ms` | `28.109 ms` | **1.38×** |

**Decision:** Keep `FluidHashGrid[T]`'s $O(1)$ power-of-two spatial hash table for 27-cell lookup and pair it with periodic Morton Z-order particle re-sorting (matching Ihmsen et al. 2011 and `CompactNSearch`). Do **not** replace the hash grid with binary-search Morton ranges.

### 4.4 Full-Step Scaling Benchmark: Turbulent Dam-Break (`N = 1,728 .. 32,768`)

Measured on `PbfFluidSystem[T]` (2 substeps, 6 Jacobi iterations, Wendland C2, Akinci 2-layer walls, vorticity + XSPH):

| Scene | Precision | Threads | Shuffled (No Z-Sort) | Morton Z-Sorted (`K = 8`) | Speedup | Saved / Step |
|---|---|---:|---:|---:|---:|---:|
| `1,728` (`12³`) | `float32` | `T = 1` | `22.392 ms` | `21.178 ms` | 1.06× | `1.21 ms` |
| `1,728` (`12³`) | `float32` | `T = 8` | `4.260 ms` | `3.471 ms` *(+StaticZ)* | 1.23× | `0.79 ms` |
| `8,000` (`20³`) | `float32` | `T = 1` | `118.869 ms` | `105.026 ms` *(+StaticZ)* | **1.13×** | `13.84 ms` |
| `8,000` (`20³`) | `float32` | `T = 8` | `16.931 ms` | `15.082 ms` | **1.12×** | `1.85 ms` |
| `16,896` (`32×24×22`) | `float32` | `T = 1` | `261.619 ms` | `217.307 ms` *(+StaticZ)* | **1.20×** | `44.31 ms` |
| `16,896` (`32×24×22`) | `float32` | `T = 8` | `35.390 ms` | `31.697 ms` *(+StaticZ)* | **1.12×** | `3.69 ms` |
| `32,768` (`32³`) | `float32` | `T = 1` | `496.66 ms` | `418.61 ms` | **1.19×** | `78.05 ms` |
| `32,768` (`32³`) | `float32` | `T = 8` | `65.86 ms` | `53.15 ms` | **1.24×** | **`12.71 ms`** |
| `32,768` (`32³`) | `float64` | `T = 1` | `513.07 ms` | `406.18 ms` | **1.26×** | `106.89 ms` |
| `32,768` (`32³`) | `float64` | `T = 8` | `68.48 ms` | `55.40 ms` | **1.24×** | **`13.08 ms`** |

**32K Phase Breakdown (`N = 32,768`, `1,032,562` CSR edges, `T = 8`):**
- `rebuildFluidGrid` (serial): `0.37–0.38 ms` (<0.7% of frame time — parallelizing it is unnecessary).
- `ffCSR` (parallel `T = 8`): drops from `12.67 ms` $\rightarrow$ **`9.87 ms`** in `float32` (**1.28× faster**) and `12.75 ms` $\rightarrow$ **`10.63 ms`** in `float64` (**1.20× faster**).
- `sbCSR` (parallel `T = 8`): `3.39–3.93 ms`.
- **Amortized ROI:** At `K = 8`, Morton sort + permute costs `~0.09 ms/step` (`N = 16,896`) to `~0.18 ms/step` (`N = 32,768`) while saving **`3.69–13.08 ms/step`** at `T = 8` (**40×–70× ROI**).
- **Optimal cadence:** `K = 8` steps (`mortonSortInterval = 8`, `0` to disable). `K = 1` pays sort overhead every step with no additional locality gain; `K = 16` begins losing locality on turbulent splashes.
- **Static boundary Z-sort:** Sorting `staticBoundaryPos` / `staticBoundaryPsi` once inside `refreshStaticGridIfDirty()` is a one-time O(B) setup cost that eliminates boundary-array scatter and improves large-scene `T = 8` step time by ~0.5–0.6 ms for free.

### 4.5 Bitwise Determinism & Zero-Allocation Verification

Verified in `vault/prototypes/morton_pbf_alloc_det_check.nim` with `-d:release --mm:arc --threads:on -d:nimAllocStats --passC:"-ffp-contract=off"`:
- **Determinism (`Z-sort K = 4`, `T = 1, 2, 4, 8`):**
  - `float32`: **100% bitwise exact** across `T = 1, 2, 4, 8` (`0xde27724f5ad1a674`)
  - `float64`: **100% bitwise exact** across `T = 1, 2, 4, 8` (`0xe5b64064bfe40b97`)
- **Steady-state heap allocations (10 steps + 3 Morton sorts):**
  - `float32`: `(allocCount: 0, deallocCount: 0)` (**`0.00 allocs/step`**)
  - `float64`: `(allocCount: 0, deallocCount: 0)` (**`0.00 allocs/step`**)

---

## 5. Proposed Architecture for Build Slice 15 (Part 1: Morton Z-Order Locality)

1. **New Cartograph widget `universal-morton3d-nim` v1.0.0** (re-exported via `src/nim_physics/math/morton3d.nim`):
   - `encodeMorton3D*(x, y, z: uint32): uint64` (1 KB `Lut8` full-21-bit fast path, `0.94 ns/op`)
   - `decodeMorton3D*(code: uint64): tuple[x, y, z: uint32]` (magic-bit `compactBy3`)
   - `encodeMorton3DSigned*(ix, iy, iz: int32): uint64` & `decodeMorton3DSigned*(code: uint64): tuple[x, y, z: int32]`
   - `mortonCellKeyRelative*(ix, iy, iz, minX, minY, minZ: int32): uint64`
2. **`PbfConfig[T]` & `PbfFluidSystem[T]` integration:**
   - Add `mortonSortInterval*: int` to `PbfConfig[T]` (default `0` for backward compatibility with existing Slice 14 hashes, or opt-in `8` for `N >= 4,096` large fluid scenes; plus explicit `sortParticlesMorton*[T](f: var PbfFluidSystem[T])`).
   - Add optional `particleIds*: seq[int32]` (permuted alongside `pos` and `vel` whenever `particleIds.len == pos.len`, so callers tracking tracers/foam keep stable particle identity at zero cost when unused).
   - Pre-allocate `mortonEntries`, `mortonRadixScratch`, `mortonTmpPos`, `mortonTmpVel`, `mortonTmpIds` inside `PbfScratch[T]` for guaranteed `0.00 allocs/step`.
   - Morton-sort `staticBoundaryPos` / `staticBoundaryPsi` once in `refreshStaticGridIfDirty()` when `mortonSortInterval > 0` (or via `sortStaticBoundariesMorton`).

---

## 6. Next Research Step (Cycle 57, Slot 1)

Research **Multi-Physics Two-Way Fluid–Soft Body (`SoftBody[T]`) & Fluid–Articulation (`Articulation[T]`) Coupling** so Build Slice 15 delivers both high-scale Morton Z-order fluid locality and full 4-paradigm multi-physics coupling (Rigid ↔ Fluid ↔ Soft ↔ Articulation).
