# 068 — Build Slice 17 Results: ContigSlab + Simd4 PBF Acceleration, Persistent Rigid–Articulation Warm-Starting & 6/6 Soft–Articulation Coupling

**Cycle:** 67 (Slot 3 — Build Slice 17)  
**Date:** 2026-12-19  
**Pre-Flight Spec:** `vault/067-slice17-preflight.md` (Cycle 66)  
**Research Foundation:** `vault/065-pbf-single-pass-neighbor-search-and-simd4-vectorization.md` (Cycle 64), `vault/066-solid-articulation-warmstart-soft-art-coupling-and-pbf-vort-simd4.md` (Cycle 65)

---

## 1. Summary of Shipped Changes

1. **`src/nim_physics/fluid/pbf_solver.nim` (ContigSlab + Fused $r$-Cancelled Wendland C2 `Simd4` Fast Path):**
   - Added `useSlabSimd*: bool = true` and `slabMaxPerParticle*: int32 = 96'i32` to `PbfConfig[T]`.
   - Added bucket-contiguous SoA coordinates (`posX*, posY*, posZ*: seq[T]`) to `FluidHashGrid[T]` and `rebuildFluidGridSoa`, keeping `rebuildFluidGrid` and `queryFluidNeighbors[Parallel]` 100% backward-compatible for `fluid_coupling.nim`, `fluid_multiphysics.nim`, and `multiphysics_world.nim`.
   - Added `FluidSlabNeighbors`, `reserveSlab`, `queryFluidNeighborsSlab`, and `queryFluidNeighborsSlabParallel` with Morton cell-cache, empty-bucket skip, 4-wide `Simd4` distance filtering, deterministic 2nd-pass CSR overflow fallback, and geometric `ovIdx` growth (`max(int(totalOv), max(256, s.ovIdx.len * 2))`) for `0.00 allocs/step` even under forced overflow.
   - Exported unified `iterator fluidNeighbors*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): int32` and updated `FLD-5` in `tests/test_slice14_pbf_fluid.nim` to iterate via `f.fluidNeighbors(i)`.
   - Added SoA scratch (`predX/Y/Z`, `velX/Y/Z`, `dpX/Y/Z`, `vortX/Y/Z`, `sbPosX/Y/Z`) and `ffSlab*`/`sbSlab*` to `PbfScratch[T]`, packing static boundaries once inside `refreshStaticGridIfDirty` and pre-allocating in `reserveFluidScratch`.
   - Implemented fused $r$-cancelled Wendland C2 `Simd4` workers (`simdPassAWorker`, `simdPassBWorker`, `simdApplyDpWorker`, `simdVortCurlWorker`, `simdVortXsphWorker`) covering both `ffSlab` and `sbSlab` with canonical binary-tree `hsum4` reduction (`((a[0] + a[1]) + (a[2] + a[3]))`), wired in `stepImpl` when `useSlabSimd and kernelKind == fkWendlandC2 and solverMode == psmJacobi`.

2. **`src/nim_physics/fluid/multiphysics_world.nim` (Persistent Rigid–Art Warm-Starting & 6/6 Soft–Art Contact):**
   - Added backward-compatible `MultiPhysicsConfig[T]` fields: `enableRigidArtWarmStart` (`true`), `rigidArtWarmStartScale` (`0.95`), `rigidArtRestitutionThresh` (`0.25`), `enableSoftArtContact` (`true`), `softArtPgsIters` (`6`), `softArtBaumgarte` (`0.2`), `softArtSlop` (`0.0005`), `softArtPosPushFrac` (`0.8`), `softArtFriction` (`0.5`), `softArtRestitution` (`0.1`).
   - Added double-buffered zero-alloc `RaWarmEntry[T]` cache (`raWarmPrev*`, `raWarmCurr*`, `raWarmHits*`) with `uint64 featureId` matching + 2 cm local-point fallback, Duff ONB tangent impulse reprojection via `reprojectTangentImpulse`, Coulomb cone clamping, and bounce guard (`vn0 < -rigidArtRestitutionThresh`).
   - Implemented `resolveSoftArtContacts*` completing **6/6 pairwise couplings** (`Fluid–Rigid`, `Fluid–Soft`, `Fluid–Art`, `Rigid–Soft`, `Rigid–Art`, `Soft–Art`) using `testVertexVsShape` + Featherstone `K_L` + Duff ONB Coulomb friction + mass-weighted positional pushback, applying equal-and-opposite impulses at the vertex world point `pWorld` for exact linear & angular momentum conservation and reusing fresh `computeAba` + `precomputeSpatialInvInertia` (`artKFresh`) across both rigid–art and soft–art contacts in the same substep.
   - Added AABB broadphase pre-filtering (`computeAabb` + `overlaps`) in both `resolveRigidArtContacts` and `resolveSoftArtContacts`, with pre-allocated `softAabbs` and `saContacts`.

3. **`src/nim_physics/soft/coupling.nim` (Zero-Alloc Fix Discovered by `-d:nimAllocStats`):**
   - Replaced `scratch.candIds.sort()` (which allocates a merge buffer via `std/algorithm.sort` whenever `candIds.len >= 2`) with an in-place insertion sort, bringing multi-body `stepSoftWithWorldZeroAlloc` and unified 6/6 `MultiPhysicsCoupler` to strictly `(allocCount: 0, deallocCount: 0)` on ARC & ORC.

---

## 2. Verification & Measured Invariant Results

### 2.1 Full Test Suite & Build Matrix
- **`nimble test`:** **18/18 test files PASS** (exit code 0, including updated `test_slice14_pbf_fluid.nim`, `test_slice15_multiphysics_morton.nim`, `test_slice16_multiphysics_world.nim`, and new `test_slice17_slab_simd_and_6way_coupling.nim`).
- **Build Slice 17 Matrix (`tests/test_slice17_slab_simd_and_6way_coupling.nim` — 14/14 tests across `f32` & `f64`):**
  - Release ARC SSE2 (`-d:release --mm:arc --threads:on --passC:"-ffp-contract=off"`): **PASS (14/14)**
  - Release ORC SSE2 (`-d:release --mm:orc --threads:on --passC:"-ffp-contract=off"`): **PASS (14/14)**
  - Release ARC AVX2 (`--passC:"-mavx2"`): **PASS (14/14)** — **100% bitwise-identical hashes vs SSE2 & ORC**
  - Release ARC + `-d:nimAllocStats`: **PASS (14/14)** — **`(allocCount: 0, deallocCount: 0)`** on normal PBF, forced-overflow PBF, and unified 6/6 `MultiPhysicsCoupler` (serial & `T=4`)
  - Release ORC + `-d:nimAllocStats`: **PASS (14/14)** — **`(allocCount: 0, deallocCount: 0)`**

### 2.2 Exact Gate Measurements (`tests/test_slice17_slab_simd_and_6way_coupling.nim`)

| Gate | `float32` Measured | `float64` Measured | Status |
|---|---|---|---|
| **`PBF-SLAB-1`** (Normal `96` & Overflow `16`) | `ffMis=0, sbMis=0, setMis=0`; overflow active at `16`, `0` steady allocs | `ffMis=0, sbMis=0, setMis=0`; overflow active at `16`, `0` steady allocs | **PASS** |
| **`PBF-SLAB-2`** (Equiv, Det, Zero-Alloc) | `maxPosDiff = 6.664e-08`, hash `10E116CD9CEA18EB` (`serial==T1,2,4,8`, `SSE2==AVX2==ORC`), `0` allocs | `maxPosDiff = 1.241e-16`, hash `7C392198B08016E4` (`serial==T1,2,4,8`, `SSE2==AVX2==ORC`), `0` allocs | **PASS** |
| **`RA-WS-1`** (Quadruped Standing) | Cold4 `0.0560°`, Cold16 `0.0000°`, Warm4 `0.0000°`, `wsHits = 3756` | Cold4 `0.0550°`, Cold16 `0.0051°`, Warm4 `0.0028°` (**19.6×** tilt reduction), `wsHits = 3756` | **PASS** |
| **`RA-WS-2`** (Bounce Guard & Cons.) | `wsHits = 0`, `e = 0.7500000000`, `|dP| = 0.000e+00`, `|dL| = 4.839e-09` | `wsHits = 0`, `e = 0.7500000000`, `|dP| = 8.882e-16`, `|dL| = 2.260e-17` | **PASS** |
| **`SA-1`** (Zero-G Soft–Art Cons.) | `|dP_tr| = 2.4662`, `|dP| = 1.066e-06`, `|dL| = 1.192e-07` | `|dP_tr| = 2.4509`, `|dP| = 2.035e-15`, `|dL| = 9.155e-16` | **PASS** |
| **`SA-2`** (Gravity Soft–Art Arm) | `q = -0.02731 rad` vs `-0.02738` (**0.27%** err), `maxPen = 0.00296 m` | `q = -0.02731 rad` vs `-0.02738` (**0.27%** err), `maxPen = 0.00296 m` | **PASS** |
| **`SA-3`** (Unified 6/6 Det & 0-Alloc) | hash `882E3207526456C3` (`serial==T1,2,4,8`, `SSE2==AVX2==ORC`), `0` allocs | hash `E356EF77E3DDAA34` (`serial==T1,2,4,8`, `SSE2==AVX2==ORC`), `0` allocs | **PASS** |

---

## 3. Live `PbfFluidSystem` Release Benchmark (`T = 8`, ARC, `-ffp-contract=off`)

8-step mean after 2 warmup steps, `substeps = 2, iterations = 4, mortonSortInterval = 8`, `maxSlab = 96`:

| Scene | `N` | Legacy CSR (`useSlabSimd=false`) | `ContigSlab + Simd4` (`useSlabSimd=true`) | Speedup | Final Hash |
|---|---:|---:|---:|---:|---|
| `f32 16k` | 16,384 | `27.23 ms` | **`10.84 ms`** | **`2.51×`** | `062B943D07F92943` |
| `f32 32k` | 32,768 | `53.46 ms` | **`22.26 ms`** | **`2.40×`** | `A9AA5F3848E87D71` |
| `f64 16k` | 16,384 | `26.76 ms` | **`15.91 ms`** | **`1.68×`** | `EAAA32C76BFB7086` |

---

## 4. Cartograph Reuse & Widget Upgrade

- **Linked & Searched:** Confirmed `.cartograph/departments` and `.cartograph/library` symlinks; reused `universal-simd4-nim`, `universal-onb3d-nim`, `universal-contact-manifold3d-nim`, `universal-featherstone-aba-nim`, `universal-fork-join-pool-nim`, `universal-morton3d-nim`, `universal-aabb3d-nim`, and `universal-fp-state-hash-nim`.
- **Upgraded & Checked In:** `universal-pbf-fluid3d-nim` (`cg/universal_pbf_fluid3d_nim`) upgraded `v1.1.0 -> v1.2.0` with `FluidSlabNeighbors` (`ContigSlab` + deterministic CSR overflow fallback + geometric `ovIdx` growth), `rebuildFluidGridSoa`, `fluidNeighbors`, and self-contained portable 4-wide $r$-cancelled Wendland C2 fast path (zero cross-widget imports).
  - `cartograph validate cg/universal_pbf_fluid3d_nim`: **PASS** (`"Widget is valid"`)
  - `cartograph checkin cg/universal_pbf_fluid3d_nim`: **PASS** (`"Bumped universal-pbf-fluid3d-nim to v1.2.0 in local library."`)

---

## 5. Newly Discovered Open Questions (Feeding Cycle 68+)

1. **`ContigSlab + Simd4` inside `MultiPhysicsCoupler[T]`:** Pure `PbfFluidSystem` now runs the `ContigSlab + Simd4` fast path (`2.40–2.51×` `f32`, `1.68×` `f64`), while `MultiPhysicsCoupler[T]` still uses legacy 2-pass CSR for `ffOff/sbOff/dbOff`. Extending `ContigSlab + Simd4` to unified 4-paradigm fluid–solid Pass A/B could bring the same `2.4×+` speedup to coupled fluid scenes.
2. **Multiphase / Variable-Density Fluids & CFL Adaptive Substepping (Slice 18+):** Extending `PbfFluidSystem` with per-particle rest density/viscosity (multi-fluid mixing, immiscible phases) and deterministic CFL-bounded adaptive substepping.
3. **Persistent Soft–Articulation Contact Warm-Starting:** `resolveSoftArtContacts` currently cold-starts each substep; adding a lightweight `(softIdx, vertIdx, artIdx, linkIdx)` warm-start cache could further accelerate heavy soft-on-robot manipulation.
