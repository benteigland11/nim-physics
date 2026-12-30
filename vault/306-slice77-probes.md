# 306 — Slice 77 Probes: Fluid Kernels, Runner Hashing, Compiler Options and Scheduling

*Cycle 305 (Slot 1) — Build Slice 77, Odd Hardening Track. Base: main at 5db82e2, following Note 305 §9. Nim 2.4.4. All times below were measured on 2026-12-30, except marked projections and the recorded Slice 76 baseline.*

## Summary

- The combined exact fluid prototype reduced execution time by **18.2 %** (Slice 75 f64), **27.4 %** (Slice 75 f32) and **17.8 %** (Slice 68), with byte-identical logs.
- Accelerated SHA-256 reduced nested runner time, most clearly for cached binary reuse: median **0.284 → 0.107 s** for a small fixture.
- Incremental compilation was much slower on the probed test. Compiler-option changes did not show a reliable net gain across compilation and execution.
- Alternative shard priorities changed simulated wall time by about 1 s or made it worse.
- **Projected full-suite wall time: 723.7 s central, 740.0 s conservative**, including 60 worker-s reserved for new Slice 77 tests. This does **not** meet 600 s or 660 s. Cycle 306 should freeze with additional sources of savings before the Cycle 307 build.

## Setup and commands

Commands ran from `/workspace/nim-physics` with `PATH=/home/box/.local/nim/bin:$PATH`. Probes used tracked files copied into `/workspace/nim-physics-s77probe/proj`:

```bash
mkdir -p /workspace/nim-physics-s77probe/proj
git ls-files -z | tar --null -T - -cf - | tar -xf - -C /workspace/nim-physics-s77probe/proj
cp -a .cartograph /workspace/nim-physics-s77probe/proj/
L=/workspace/nim-physics-publish/publish.sh
```

Every measured sequence below ran sequentially under `$L run-locked -- ...`, so it did not overlap another locked run. The machine is shared; other light processes were present. No full suite was run. Raw measurements are in `vault/prototypes/cycle305_logs/`.

## 1. Fluid profiles

```bash
$L run-locked -- python3 vault/prototypes/cycle305_probe.py profile test_slice75_resting test_slice75_resting32 test_slice68_two_way_stability
# Stopped the first driver after the f64 profile, because its cold build took 98.566 s.
$L run-locked -- python3 vault/prototypes/cycle305_cached_profile.py test_slice75_resting32 test_slice68_two_way_stability
```

The f64 profile used a binary compiled in the isolated copy. The other two used copies of the recorded Slice 76 binaries, read from the shared build directory under the lock. Sampling was 99 Hz userspace CPU sampling through the Cycle 281 profiler. Each run executed the complete test file.

| Full test file | Wall s | Samples | Tests OK |
|---|---:|---:|---:|
| `test_slice75_resting` (f64) | 62.656 | 6184 | 3/3 |
| `test_slice75_resting32` (f32) | 42.638 | 4213 | 3/3 |
| `test_slice68_two_way_stability` (f64) | 57.589 | 5691 | 1/1 |

| Function (self samples) | Slice 75 f64 | Slice 75 f32 | Slice 68 f64 |
|---|---:|---:|---:|
| `applyPoissonPrepared` | 34.3 % | 23.9 % | 23.4 % |
| `sampleComp` | 14.5 % | 19.0 % | 48.1 % |
| `cgSolveOp` | 8.4 % | 6.4 % | 5.2 % |
| `fsFaceNeighbor` | 6.9 % | 8.5 % | — |
| `fsExtrapolate` | 4.8 % | 7.0 % | — |
| `dotFluid` | 4.4 % | 3.3 % | 2.5 % |
| `buildFaceMasks` | 4.1 % | 5.9 % | < 0.5 % |

A dash means the function was not in the recorded top list. All `fsCopy` samples together were 15/6184 (0.24 %) for f64 and 9/6184 (0.21 %) for f32 free-surface runs. `fsBodyWet` had one sample in each. No separate `fsSaveBackup` or `fsRasterize` samples were recorded; inlined copies can appear under these or other symbols. Rollback backup and wetness scanning are therefore low-value optimization targets for these tests. The generated assembly of `applyPoissonPrepared` also shows line-trace writes inside the cell loop.

## 2. Nested runner

```bash
$L run-locked -- python3 vault/prototypes/cycle305_runner.py build base fast trace
$L run-locked -- python3 vault/prototypes/cycle305_runner.py measure
$L run-locked -- python3 vault/prototypes/cycle305_runner.py pairs
```

These are the commands for reproducing the sequence. The first build without arguments stopped after successfully building the baseline runner; the remaining variants were built with the same script after fixing the probes, and the last successful invocation chained `build trace`, `measure` and `pairs` under one lock. Failed intermediate probe builds remain in `runner.jsonl` and are excluded from the measurements.

```text```text
cold build: 24.621 s
unchanged warm builds: 1.802 s (base), 1.843 s (fast), 1.992 s (trace)
runner --help startup: 0.0017, 0.0012, 0.0007, 0.0009, 0.0008 s
```

Executable startup itself is negligible.

The instrumented runner measured two isolated fixtures: a small project and a project containing copies of all `src/` and `cg/` files. Both ran one trivial test through the real runner at `-j:2`. Timers are inclusive and overlap: `streamHash` is inside `dependencyIdentity`, which is inside snapshots and other checks.

| Fixture | Phase | Wall s | Runner compile s | Toolchain s | Snapshots s | Stream hashing s |
|---|---|---:|---:|---:|---:|---:|
| small | first compile | 2.069 | 1.619 | 0.232 (3) | 0.278 (3) | 0.280 |
| small | binary reuse | 0.274 | 0.004 | 0.165 (2) | 0.079 (2) | 0.070 |
| small | rebuild | 1.566 | 1.313 | 0.234 (3) | 0.076 (3) | 0.085 |
| engine copy | first compile | 2.386 | 1.586 | 0.245 (3) | 0.571 (3) | 0.149 |
| engine copy | binary reuse | 0.825 | 0.004 | 0.165 (2) | 0.566 (2) | 0.136 |
| engine copy | rebuild | 2.248 | 1.292 | 0.253 (3) | 0.685 (3) | 0.175 |

Parentheses are call counts. The fixture test itself took about 0.001 s. In the engine copy, cached reuse still spent 0.566 s taking snapshots, while streaming hashes took 0.136 s; source analysis and other snapshot work account for much of the remainder. These are fixture measurements, not a complete breakdown of the three actual self-test files; those complete self-tests were not run in this cycle.

## 3. Exact paired optimizations

### 3.1 Fluid runtime

```bash
$L run-locked -- python3 vault/prototypes/cycle305_runtime.py build test_slice75_resting32 test_slice75_resting test_slice68_two_way_stability
$L run-locked -- bash -c 'C305_PAIRS=2 python3 vault/prototypes/cycle305_runtime.py pairs test_slice75_resting32 && C305_PAIRS=1 python3 vault/prototypes/cycle305_runtime.py pairs test_slice75_resting && C305_PAIRS=1 C305_REVERSE=1 python3 vault/prototypes/cycle305_runtime.py pairs test_slice68_two_way_stability'
```

The prototype makes two exact changes, saved as `cycle305_logs/poisson.patch` and `cycle305_logs/sampling.patch`:

1. In `cg/universal_mac_grid_poisson3d_nim`, boundary Poisson cells use the already-cached stencil bits and diagonal, and coordinates advance incrementally instead of using division and modulo for every boundary cell.
2. In `src/nim_physics/fluid/eulerian_grid.nim`, velocity-only traceback sampling skips computation of extrema that the caller discards. Interpolation and summation order are unchanged. The reference build retains the original function.

Runtime checks remained enabled. The sampling prototype duplicates a function; integrate it with a static parameter to avoid duplicate implementations.

| Test | Order | Baseline runs s | Optimized runs s | Median reduction | Logs |
|---|---|---|---|---:|---|
| Slice 75 f32 | AB, BA | 44.607, 47.507 | 33.260, 33.655 | 27.4 % | identical |
| Slice 75 f64 | AB | 60.285 | 49.342 | 18.2 % | identical |
| Slice 68 f64 | BA | 59.217 | 48.699 | 17.8 % | identical |

All eight runs executed every test in their file, with zero failures and zero skips. Each pair's entire stdout/stderr was compared by SHA-256. Only f32 had a repeated alternating pair; f64 and Slice 68 had one pair each, in opposite orders, to limit probe time. The two changes were measured together, so their separate contributions are unknown.

### 3.2 Hashing

The hashing prototype dynamically loads Linux `libcrypto.so.3` EVP SHA-256 and falls back to the existing pure-Nim implementation. File streaming now reads the current file content and hashes it with the same replacement. Every verification point still reads current content; no modification-time shortcut was used.

Each pair restored the same fixture directory before running the two variants, alternating AB and BA. The changed case replaced the source content and restored the original modification time.

| Fixture and case | Pairs | Baseline median s | Fast median s | Reduction | Baseline → fast stream-hash median s |
|---|---:|---:|---:|---:|---:|
| small, reuse | 5 | 0.2840 | 0.1067 | 62.4 % | 0.0745 → 0.0137 |
| small, same-mtime change | 5 | 1.8280 | 1.4134 | 22.7 % | 0.0822 → 0.0160 |
| engine copy, reuse | 3 | 0.8451 | 0.6484 | 23.3 % | 0.1363 → 0.0291 |
| engine copy, same-mtime change | 3 | 2.1801 | 1.9362 | 11.2 % | 0.1528 → 0.0366 |

In **16/16** pairs, exit code, cache decision, compile key and test output matched. All reuse cases were `rdHit`; all changed cases were `rdInputsChanged` and printed the changed value.

```bash
# Generate fast variant, copy cycle305_hashcheck.nim into the isolated copy, then:
cd /workspace/nim-physics-s77probe/proj
/home/box/.local/nim/bin/nim c -d:release --hints:off --warnings:off --path:src --nimcache:/workspace/nim-physics-s77probe/hashcheck -o:/workspace/nim-physics-s77probe/hashcheck.bin vault/prototypes/cycle305_hashcheck.nim
/workspace/nim-physics-s77probe/hashcheck.bin
# Restore the original hashing implementation afterwards.
```

The digest check found **0 mismatches** across 23 boundary lengths, 278 project source files and the Nim compiler executable. Hashing the 13,527,352-byte compiler took 58.99–61.75 ms with reference SHA-256 and 9.00–9.14 ms with the fast version.

## 4. Compiler options

```bash
$L run-locked -- bash -c 'set -e
python3 vault/prototypes/cycle305_compiler.py seed base O1 O2 noline ic
python3 vault/prototypes/cycle305_compiler.py edit base O1 O2 noline ic
'
# That broader sequence was interrupted; then the reduced sequence reused completed preparations:
$L run-locked -- bash vault/prototypes/cycle305_compiler_run.sh
# Stopped during preparation of the world-test noline variant; then:
$L run-locked -- python3 vault/prototypes/cycle305_compiler_effective.py
```

Each variant had its own cache. The first edit added an unused constant to `world.nim` and regenerated no C files. The second edit added a volatile module-level variable and initialized it, regenerating two C files and two object files in each case. Measured edits used `--parallelBuild:1`; preparation builds used four parallel C compilations and are not comparable timings. All runtime checks were retained.

| Test | Variant | No-code-change edit compile s | Effective edit compile s | Effective edit run s | Output vs baseline |
|---|---|---:|---:|---:|---|
| `test_slice22` | baseline | 23.229 | 28.068 | 4.369 | — |
| `test_slice22` | `--passC:-O1` | 21.430 | 45.080 | 1.287 | identical |
| `test_slice22` | `--lineTrace:off` | 20.169 | 26.852 | 4.184 | identical |
| `test_slice22` | `--ic:on` | 137.217 | — | 4.506 (first edit) | identical |
| `test_slice72_variable_mass_world` (speed) | baseline | — | 67.588 | 0.584 | — |
| `test_slice72_variable_mass_world` (speed) | `--passC:-O1` | — | 69.172 | 0.584 | identical |

All executed compiler-probe tests passed: 20/20 for `test_slice22`, 4/4 for the world test. Dashes mean not measured. Incremental compilation used 2287.8 MB peak memory on the first edit.

The recorded compiler commands explain part of the result. Default `test_slice22` compilation had no `-O` flag; adding `-O1` made execution much faster but made the effective-edit compilation slower. The optimized world test recorded `-O1 -O3`: its per-file configuration puts `-O3` last, so the command-line `-O1` did not take effect. Disabling line tracing produced only a small compilation reduction and loses diagnostic line information. Keep the default compiler settings for now. Separating included world modules and grouped builds were not probed.

## 5. Schedule replay

```bash
python3 vault/prototypes/cycle305_schedule.py
python3 vault/prototypes/cycle305_projection.py
/home/box/.local/nim/bin/nim c -d:release --hints:off --warnings:off --nimcache:/workspace/nim-physics-s77probe/stats -o:/workspace/nim-physics-s77probe/stats.bin /workspace/nim-physics/vault/prototypes/cycle305_stats.nim
/workspace/nim-physics-s77probe/stats.bin
```

The replay uses the 120 compile phases and 129 run phases from Note 305. The compiling worker continues with its primary run; other shards become available after compilation. Initial priorities use recorded file totals because the exact timings present before that run were not archived. Every replay checks that each run executes once and that no more than eight workers are active. Recorded wall time was 789.374 s; the recorded phase span was 785.867 s.

| Policy | Existing shards: end s | Existing: loss vs work/8 s | Plus 3 new 3-way splits: end s |
|---|---:|---:|---:|
| current | 781.252 | 7.633 | 788.016 |
| refreshed secondary estimates | 783.264 | 9.645 | 786.044 |
| initial compile + longest shard; secondary compile + manifest estimate | 781.672 | 8.053 | 789.302 |
| critical: compile + longest for initial; compile + own run for secondary | 780.602 | 6.983 | 787.829 |
| secondary ranked by whole file | 781.905 | 8.286 | 785.802 |
| secondary ranked by whole file + own shard | 783.152 | 9.533 | 785.837 |

The additional split scenario divides `test_slice56_mooring_cables`, `test_slice71_test_throughput` and `test_slice69_test_budget` into three shards without adding setup cost. None of these policies reduces total work.

## 6. Combined projection

Assumptions:

- Fluid: the conservative case applies the smallest measured runtime reduction, 17.8 %, to all 2224.6 worker-s of Slices 66, 68, 70, 73 and 75. The central case uses each measured file's own ratio and the geometric mean of the three ratios for the other fluid files.
- Runner: the central case applies the less favorable small-fixture ratio, 0.7732, to the 458.4 worker-s of runner self-test execution. The conservative case counts half that saving. No additional shared-runner saving is counted, avoiding double counting.
- Compiler: keep baseline settings. On the effective edit, extrapolating `-O1` to default files would add more compilation work than it saves in their execution.
- Both combined cases add 60 worker-s for new tests. Non-fluid runtime outside these groups is unchanged.
- Projected wall is the larger of the replayed schedule plus recorded 3.507 s overhead and the baseline wall time scaled by total work.

| Scenario | Fluid runtime saved | Runner runtime saved | Total worker-s | Projected wall s |
|---|---:|---:|---:|---:|
| baseline | 0 | 0 | 6189.0 | 789.4 |
| fluid only, lowest measured saving, no new-test reserve | 395.1 | 0 | 5793.8 | 739.0 |
| conservative combined, +60 reserve | 395.1 | 52.0 | 5801.8 | **740.0** |
| central combined, +60 reserve | 471.0 | 104.0 | 5674.0 | **723.7** |

These values assume the sampled reductions carry over to unmeasured files; they are extrapolations. The central projection is **874.0 worker-s above** the 4800 worker-s S77-3 gate. A shared nested runner could save roughly two additional cold runner builds across the three self-tests (24.621 s measured for one cold build), but only to the extent that those files currently build it from cold caches.

Recommendation for the Cycle 306 freeze: adopt the fluid and hashing changes, but before freezing, define more savings: fuse Poisson and ordered CG dot products, reduce snapshot/source-analysis work, share verified runner and immutable fixture builds, and probe compilation of other large families. Keep all tests and the 600/660 s limits.

## 7. Cartograph fit

- `universal-parallel-test-runner-nim` **1.2.0**: good fit for the hashing change. Its `parallel_test_shards.nim` owns SHA-256, and the library source is identical to `cg/universal_parallel_test_runner_nim/src`. Upgrade this widget locally in `cg/`, keeping the pure-Nim fallback and the function's purity contract. `lptOrder`, `lptPartition` and `simulateMakespan` exist; `simulateMakespan` only models a fixed list of independent jobs, so it cannot itself represent shards released after compilation. A scheduling extension is optional because replay showed little benefit.
- `universal-bench-stats-nim` **1.0.0**: exact fit for timing summaries; library and `cg/` sources are identical. `cycle305_stats.nim` used `computeBenchStats` to write `cycle305_logs/bench_stats.json` (median, IQR, MAD). No change needed.
- The fluid prototype belongs in the existing `universal-mac-grid-poisson3d-nim` widget and the project's sampling module.
- Cartograph library was read only. No deployment, release or merge.
