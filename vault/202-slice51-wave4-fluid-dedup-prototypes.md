# Cycle 201 (Slot 1 — Build Slice 51 Research, Odd Hardening Track): Wave 4 Fluid Shadow-Widget Live Prototypes, Traps & End-to-End Parity

*Date:* 2026-12-25 (UTC-6) / 2026-12-25 UTC  
*Cycle:* 201 (Slot 1 of 4)  
*Track:* Odd Hardening, Usability, Performance & External Validation (Build Slice 51)  
*Predecessor:* Note 201 (Cycle 200 Slot 0 Wave 4 audit)

---

## 1. Objective & Hygiene

Validate all three Wave 4 fluid deduplication strategies end-to-end in an isolated overlay (`/tmp/c201/overlay/`, leaving `/workspace/nim-physics` completely untouched) across `float64`/`float32` and `--mm:arc`/`--mm:orc`:
1. `universal-rheology3d-nim` v1.20.0 candidate + `src/nim_physics/fluid/rheology.nim` re-export shim.
2. `universal-pbf-fluid3d-nim` v1.20.0 (unchanged) leaf pointer-cast views in `src/nim_physics/fluid/pbf_solver.nim`.
3. `universal-fluid-coupling3d-nim` v1.22.0 candidate (array-based `computeMeanFcCloudBandAttenuationArrays`) + acoustic rasterization & key packing in `src/nim_physics/fluid/multiphysics_world.nim`.

---

## 2. Prototype 1: `universal-rheology3d-nim` v1.20.0 + `rheology.nim` Shim

### 2.1 Widget v1.20.0 candidate changes (`/tmp/c201/rheology3d_lib_v120.nim`, 5,142 LOC)
1. **`ParticipatingMediaDef[T]` parity:** Hoisted `MaxWsggBands`, `WsggPresetKind`, `WsggWeightKind`, and `WsggModel[T]` above `ParticipatingMediaDef[T]`; appended `scatteringSigma*: T`, `asymmetryG*: T`, `wsgg*: WsggModel[T]`; updated `defaultParticipatingMedia` and 4-way `hasParticipatingP1`.
2. **Quaternion / principal-tensor parity:** Replaced `quatToColsF64` with `rheoQuatNormalize[T]` (matching `universal-quat3d-nim` scaled normalization in `T`, avoiding overflow/underflow) and aligned `symMat3FromPrincipal` (identity for `q2 <= T(1e-24)`, `T`-precision `toMat3` arithmetic) and `solveAnisoDarcyForchheimerPrincipal` (`float64` pre-normalization of `qWorld` before calling `symMat3FromPrincipal[float64]`).

### 2.2 Live bit-exact sweeps (`/tmp/c201/p_rheo.nim`, `p_rheo2.nim`, `-d:release`)
| Probe | `f64` ARC | `f32` ARC | `f64` ORC | `f32` ORC |
|---|---:|---:|---:|---:|
| `symMat3FromPrincipal` non-unit `q` (3,000) | **0/3000** | **0/3000** | **0/3000** | **0/3000** |
| `symMat3FromPrincipal` unit `q` (3,000) | **0/3000** | **0/3000** | **0/3000** | **0/3000** |
| `hasParticipatingP1` (3,000) | **0/3000** | **0/3000** | **0/3000** | **0/3000** |
| `solveAnisoDarcyForchheimerPrincipal` (4,000; was 2,930/4,000 f64) | **0/4000** | **0/4000** | **0/4000** | **0/4000** |
| `evalBoussinesqAccel`, `evalMarangoniStressTensor`, `accumInterfacialCssTensor`, `evalTripleLineYoungForce`, `solveImplicitDarcyForchheimer`, `solveAnisoDarcyForchheimerCoupled`, `evalVaporBuoyancyAccel` (4,000 each) | **0/4000** | **0/4000** | **0/4000** | **0/4000** |
| `buildGrayBodyExchangeMatrixZeroAlloc` (200 enclosures incl. zero/neg area) | **0/200** | **0/200** | **0/200** | **0/200** |

### 2.3 Three real integration traps caught during shim compilation
1. **Trap W4-T1 (`export rheology3d_lib` ignores `import ... except`):** Nim 2.4.4's `export rheology3d_lib` re-exports *all* public symbols of `rheology3d_lib`, causing `ambiguous identifier: 'DarcyPorousDef'` in `pbf_solver.nim:44` even when `DarcyPorousDef` was excluded on `import`. **Fix:** Use `export rheology3d_lib except ...` directly on the `export` statement — verified 0 errors and 0 ambiguities across the entire engine (`nim check src/nim_physics.nim`, `test_slice14`, `test_slice37`, `bench_suite`).
2. **Trap W4-T2 (`DarcyPorousDef[T]` contains `RheoVec3`/`RheoQuat` fields):** `rheology3d_lib.nim:532–533` declares `permPrincipal*: RheoVec3[T]` and `permOrientation*: RheoQuat[T]`, whereas `src` callers use `Vec3[T]` and `Quat[T]`. **Fix:** Keep `DarcyPorousDef[T]` (no `seq`/`string` fields, layout-identical) in `rheology.nim` with compile-time `sizeof`/`offsetOf` guards, and wrap its 3 routines (`defaultDarcyPorous`, `evalCarmanKozenyAlpha`, `evalConstantPorousCoeffs`) via `cast[cgRh.DarcyPorousDef[T]]`.
3. **Trap W4-T3 (Tuple field names on scalar-signature returns):** `cgRh.evalBoussinesqAccel` returns `tuple[x, y, z: T]` (not `ax, ay, az`). **Fix:** Index tuple returns positionally (`r[0], r[1], r[2]`) in the 5 scalar-vs-`Vec3` inline wrappers.

### 2.4 Hot-kernel microbenchmark (`/tmp/c201/p_e2e_bench.nim`, `N=100,000`, `-d:release`)
Each iteration calls `solveAnisoDarcyForchheimerPrincipal`, `evalMarangoniStressTensor`, and `evalBoussinesqAccel`:
- **Baseline `src/` ARC:** `49.32 ms` (`493.2 ns/iter`) `f64` | `48.84 ms` (`488.4 ns/iter`) `f32` | `memDelta=0B` | `acc=14987.935406` / `14987.936821`
- **Overlay shim ARC:** `48.30 ms` (`483.0 ns/iter`, **−2.1%**) `f64` | `49.02 ms` (`490.2 ns/iter`, **+0.4%**) `f32` | `memDelta=0B` | `acc` exact
- **Overlay shim ORC:** `48.08 ms` (`480.8 ns/iter`, **−2.5%**) `f64` | `48.98 ms` (`489.8 ns/iter`, **+0.3%**) `f32` | `memDelta=0B` | `acc` exact

**Result:** `src/nim_physics/fluid/rheology.nim` shrinks from **5,416 LOC → 160 LOC (−5,256 LOC, −97.0%)** with zero overhead and zero heap allocations.

---

## 3. Prototype 2: `universal-pbf-fluid3d-nim` v1.20.0 → `pbf_solver.nim`

### 3.1 Findings
- `hashCellPow2` (widget L322) is **unexported** (no `*`). `rebuildFluidGrid*`, `rebuildFluidGridSoa*`, and `reserveSlab*` **are exported**.
- Pointer-cast views (`cast[ptr cgPbf.FluidHashGrid[T]](addr g)[]`, `cast[ptr cgPbf.FluidSlabNeighbors](addr s)[]`, and `toOpenArray` over `cast[ptr UncheckedArray[cgPbf.PbfVec3[T]]](unsafeAddr pts[0])` for `pts.len > 0`) guarded by compile-time `sizeof`/`offsetOf` assertions work directly against **v1.20.0 unchanged** — no widget upgrade is required.
- `hashCellPow2` remains a 5-line inline helper in `pbf_solver.nim` (called by parallel neighbor-query kernels).

### 3.2 Adversarial grid/slab sweep (`/tmp/c201/p_pbf_grid.nim`)
Tested empty (`N=0`), degenerate collocated (`N=500` at identical point), random (`N=2,000` in `[-10,10]^3`), far-origin (`N=2,000` near `1e4 m`), and 20× steady-state rebuilds:
- **`f64` ARC & ORC:** `diffsGrid=0`, `diffsSoa=0`, `slabOk=true`, `gridMemDelta=0B`, `slabMemDelta=0B`.
- **`f32` ARC & ORC:** `diffsGrid=0`, `diffsSoa=0`, `slabOk=true`, `gridMemDelta=0B`, `slabMemDelta=0B`.

**Result:** `src/nim_physics/fluid/pbf_solver.nim` shrinks from **9,330 LOC → 9,250 LOC (−80 LOC)** using `universal-pbf-fluid3d-nim` **v1.20.0 unchanged**.

---

## 4. Prototype 3: `universal-fluid-coupling3d-nim` v1.22.0 → `multiphysics_world.nim`

### 4.1 Findings & Trap W4-T4 (`f32` DDA subtraction precision)
1. **`packSaWarmKey` (v1.21.0 directly):** **0/10,000** diffs across `f64`/`f32` × ARC/ORC.
2. **`rasterizeBubbleCloudToAcousticGrid` (v1.21.0 directly via pointer-cast view of `AcousticVoxelGrid[T]` → `FcAcousticVoxelGrid[T]`):** Layouts are byte-identical (compile-time `sizeof`/`offsetOf` verified). Wrapper preserves the `nf == 0 or f.vaporFrac.len != nf` early-zeroing guard and delegates the full rasterization loop. **0 diffs** across `f64`/`f32` × ARC/ORC, **`0B`** steady-state allocs across 50 calls.
3. **`computeMeanCloudBandAttenuation` (needs v1.22.0):** Adding `computeMeanFcCloudBandAttenuationArrays(nx, ny, nz, nBands, cellActive, alphaBand, mAttenOut)` to `fluid_coupling3d_lib.nim` cleanly bypasses the `AcousticBandVoxelCache` `invDx` layout mismatch (168 B vs 144 B) with zero casts and zero allocations.
4. **Trap W4-T4 (`ddaAcousticPath` `f32` drift — DO NOT delegate as-is):** Probed 500 random rays through a rasterized 8³ bubble cloud (`/tmp/c201/p_fc_helpers.nim`):
   - `f64`: **0/500** diffs (`maxRel=0.0`).
   - `f32`: **442/500** diffs (`maxRel=2.16e-6`)! Cause: `multiphysics_world.nim:6697` computes `let diff = probePos - srcPos` in `T` (`float32`) before casting to `float64`, whereas `fluid_coupling3d_lib.nim:1948` computes `float64(probePos.x) - float64(srcPos.x)` in `float64`.
   - **Decision:** Keep `ddaAcousticPath`, `ddaAcousticPathMultiBand`, and `ddaAcousticPathMultiSegment` in `multiphysics_world.nim` to guarantee 100% bit-exact `f32` determinism hashes.

**Result:** `src/nim_physics/fluid/multiphysics_world.nim` shrinks from **8,884 LOC → 8,854 LOC (−30 LOC)** via `universal-fluid-coupling3d-nim` **v1.22.0**.

---

## 5. Combined End-to-End Parity & Allocation Verification (All 3 Prototypes Active)

All tests ran against `/tmp/c201/overlay/` (total measured `src/` reduction: **−5,366 LOC**, `23,630 → 18,264 LOC`):

| Suite / Benchmark | Precision / MM | Result | Hash / Parity | Allocs |
|---|---|---|---|---|
| `nim check src/nim_physics.nim` | — | **PASS** (0 errors) | — | — |
| `tests/test_slice14_pbf_fluid.nim` | `f32` & `f64` ARC | **PASS** (`FLD-1..FLD-10`) | `T=1,2,4,8` bit-exact | `0 B` |
| `tests/test_slice37_reverb_flake_transport.nim` | `f64` ARC & ORC | **PASS** (8/8 gates) | `0x126a8a9fe554b592` (**bit-exact** vs Note 148) | `(rev:0B, flk:0B)` |
| `tests/test_slice37_reverb_flake_transport.nim` | `f32` ARC & ORC | **PASS** (8/8 gates) | `0x2be5a0bb5a79c7f6` (**bit-exact** vs Note 148) | `(rev:0B, flk:0B)` |
| `p_e2e_bench.nim` `damBreak` (512 ptcl, 8 steps) | `f64` ARC & ORC | **PASS** | `2C95F050892CEC7D` (`S==T1==T4==T8`, **bit-exact** vs baseline) | `(S:0B, T4:0B)` |
| `p_e2e_bench.nim` `damBreak` (512 ptcl, 8 steps) | `f32` ARC & ORC | **PASS** | `E5A1E3AE6DF2044D` (`S==T1==T4==T8`, **bit-exact** vs baseline) | `(S:0B, T4:0B)` |
| `bench_suite` `pbf_dam_break_1728` + `_par` (T=1,2,4,8) | `f32` ARC | **PASS** (`8.77 → 1.62 ms`, 5.4×) | `56D60ACAE5BE047E` (`S==T1==T2==T4==T8`) | `0.00` |
| `bench_suite` `pbf_dam_break_1728` + `_par` (T=1,2,4,8) | `f64` ARC | **PASS** (`13.83 → 2.58 ms`, 5.4×) | `EE9A1B5CD1FDE4BF` (`S==T1==T2==T4==T8`) | `0.00` |
| `bench_suite` `multiphysics_world_6way` (default) | `f32` ARC | **PASS** (`0.3627 ms`) | `6B711DF2C3531030` (**bit-exact** vs Note 196) | `0.00` |
| `bench_suite` `multiphysics_world_6way` (default) | `f64` ARC | **PASS** (`0.4795 ms`) | `7A2F648FC28F32A4` (**bit-exact** vs Note 196) | `0.00` |

---

## 6. Slot 2 Pre-Flight Spec Freeze Plan (Cycle 202)

1. Audit widget test suites (`cg/universal_rheology3d_nim/tests/`, `cg/universal_fluid_coupling3d_nim/tests/`) to verify v1.20.0 (`symMat3FromPrincipal`/`ParticipatingMediaDef`) and v1.22.0 (`computeMeanFcCloudBandAttenuationArrays`) tests and `cartograph validate` readiness.
2. Freeze the Gate 4 update in `tests/test_slice39_packaging_and_dedup.nim` (**44/44 live = 100%, 0 deferred**) and the Slice 51 verification suite `tests/test_slice51_shadow_dedup_wave4.nim` (including static anti-token-import assertions confirming `rheology.nim <= 220 LOC` and shadow bodies removed from `pbf_solver.nim` and `multiphysics_world.nim`, plus adversarial sweeps and end-to-end `step()`/`stepParallel()` determinism).
3. Verify `nimble verify_pkg` compatibility before Slot 3 execution.
