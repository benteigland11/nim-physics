# 275 — Slice 69 Spec Freeze: Test-Suite Wall-Time Budget

*Cycle 274 (Slot 2) — Build Slice 69, odd Hardening/Usability/Performance/External Validation track. Base: main at 8fbafe6. Follows Notes 273 and 274. Nim 2.4.4, 8 cores. This wake changed only vault/; the build is Cycle 275 (Slot 3).*

**Frozen summary.** Add checked plain `--opt:speed` to 27 previously debug files, retain the 18 already optimized files, shard five files after compiling each once, replace the resume key, add a warning-by-default budget gate, and add exact memoization for DEM restitution. Target remains **≤ 600 s** for a fresh incremental full run at 8 workers. Because Note 274 does not establish 600 s reliably, **≤ 660 s is the predeclared maximum acceptance limit**; 600–660 s lands only as a partial timing result with follow-up work. No test, assertion, tolerance, seed, grid, step count, or precision is removed or reduced.

## 1. Cartograph

Both `.cartograph/departments` and `.cartograph/library` are linked. The only department is woodworking, which does not apply. The library was searched again for test runners, sharding, unittest, memoization, hashes, and time budgets. Installed `src/` of the three widgets below matches the library.

| Widget | Frozen use |
|---|---|
| `universal-parallel-test-runner-nim` **1.0.0 → 1.1.0** | Extend with pure shard-manifest parsing, LPT partition, selector matching, shard-log verification and merging, timing normalization, SHA-256 canonical resume keys, and budget evaluation. Add modules `src/parallel_test_shards.nim` and `src/parallel_test_budget.nim`; `parallel_test_runner_lib.nim` imports and exports them. Keep every existing exported function and TSV format compatible. All paths, thresholds, and normalization rules are arguments. No physics or nim-physics names inside the widget; no imports of other widgets. |
| `universal-bench-stats-nim` **1.0.0, unchanged** | Import from `tools/run_tests.nim`. Compute median, IQR, and MAD over comparable run history and write them into the budget report. |
| `universal-hertz-mindlin-contact-nim` **1.0.0 → 1.1.0** | Add the bounded exact restitution cache in D4. Leave pure `alphaForRestitution` and `restitutionForAlpha` unchanged. `src/nim_physics/granular/dem.nim` imports the new API from `cg/`. |

Not reused: `universal-fork-join-pool-nim` (in-process parallelism; the runner needs separate processes) and `universal-fp-state-hash-nim` (normalizes signed zero, which is wrong for exact cache identity). Do not create a new widget: `tests/test_slice39_packaging_and_dedup.nim` expects 55 installed widgets, and extending the existing ones covers this work.

**Required check-in flow for each changed widget:**
1. Reload cg-dept and cg-widget. Confirm links. Compare installed and library copies; if the library has moved ahead, reconcile by installing the library version into `cg/` before editing.
2. Edit only `cg/<widget>/`. **Never edit `.cartograph/library/` directly.** Update widget tests and the runnable offline example.
3. Run the widget's own `nimble test`, then `cartograph validate cg/<widget>`. Fix failures; do not use `--override-warnings`.
4. `cartograph checkin cg/<widget> --bump minor --no-publish --reason "..."`. Confirm `widget.json` meta.version is **1.1.0** and the validation stamp is fresh. Then confirm installed `src/` equals library `src/` with a read-only `diff -rq`.
5. Commit the installed widget files with the build. No Cartograph publish, production deployment, release, or merge.

## 2. Confirming analysis in this wake

Recomputed from the recorded Note 273/274 data, without rerunning the full suite. Note 274's 1.5× and 2× compile scenarios **reselected** the optimized files for each scenario: its analysis takes the minimum of the baseline time and the optimized estimate. A fixed list cannot do that. The same calculation with a fixed list gives:

| Fixed list | Main LPT s | Compile ×1.5 s | Compile ×2 s | Half gain on unmeasured files s | Worst ratio on unmeasured files s |
|---|---:|---:|---:|---:|---:|
| Note 274 main list: 56 newly optimized | 576.8 | 639.7 | 705.6 | 641.7 | 585.6 |
| **Frozen: 27 newly optimized** | **585.1** | **615.7** | **646.6** | **646.6** | **594.2** |

The frozen 27 are the files whose projected optimized time is still lower than baseline when their recorded compile time is multiplied by 1.5. This costs 8.3 s in the main projection and leaves 29 files on debug that would become slower under that compile penalty. Cold compilation remains expensive. All values in this table are simulations, not full-run measurements.

A small temporary Nim probe confirmed that command-line `--opt:none` overrides a per-test `.nims` setting of `--opt:speed`, while preserving `nimAllocStats`, and that the selector `P::a*` ran both `P::a*` and `P::ab`.

**Found defect:** `.gitignore` contains `tests/test_*` and un-ignores only `tests/test_*.nim`. All **18 existing `tests/test_*.nims` files are ignored and none is tracked by git**. A clean checkout therefore loses their optimization and the 16 `nimAllocStats` settings. The build must track all per-test `.nims` files.

## 3. Decisions D1–D7

### D1. Instrumentation

Keep the existing six-column `results.tsv` with **one row per original file**, compatible `summary.json` fields, and canonical log `<build>/test_runs/current/<name>.log`.

Add:
- `<name>.compile.log`: compilation output.
- `<name>.run.log`: execution output only; for sharded files, the canonical merge from D3.
- Shard logs `<name>__shard<k>.log`, k starting at 0.
- `phases.tsv`: header plus one row per executed compile or run phase:
  `file  job  phase  start_s  seconds  exit_code  mode  effective_flags  cache_state  reused` (tab-separated). `phase` is `compile` or `run`. For an unsharded file record compile and run separately too. Reused phases are marked `reused=1`.
- `per_test.tsv`: `file  job  suite::test  seconds`, measured from process start or the previous test marker to the next marker as output arrives. This must not alter log bytes.
- Add to `summary.json`: `mode`, `cache_class`, `cold_files`, `compile_s`, `run_s`, `load_start`, `load_end`, `resumed`, `budget_status`, `budget_wall_s`. Load is read from `/proc/loadavg`; unavailable means JSON null.
- `<build>/test_runs/history.jsonl`: append one summary per successful fresh full default run; keep all, and use the latest 10 comparable entries for statistics.

Measure phases with monotonic time. Define each original file's recorded total as the sum of its compile and run phases plus file-level bookkeeping; attribute that bookkeeping to the compile phase. Require `abs(total - compile - run) <= 0.2 s` for every original file, and write phase times with three decimals.

**Caches.** Default mode keeps `<build>/nimcache/<name>`, preserving the 18 already optimized caches. `--debug`, `--fast`, and custom `--flags` use `<build>/nimcache_alt/<name>/<mode>-<first 16 hex of flags hash>`. Do not create a shared writable cache or delete existing caches. The current main cache is 2.9 GB.

Always write the final binary to stable `<build>/tests/<name>` (S59-6 depends on this path). Compile to `<build>/tests/<name>.compile<ExeExt>` and atomically rename it into place before any shard starts. Before compiling, remove that file's binary metadata `<build>/tests/<name>.build.json`; after successful placement, write metadata containing the compile key and SHA-256 of the binary.

Wall time used by the budget gate is measured from the start of runner work **after argument parsing**, including key computation and scheduling, through completion of all jobs. Preserve the existing `wall_s` field but set it to this same value for Slice 69 onward, and report it consistently.

### D2. Per-file compiler flags

Each of the **27 newly optimized files** below gets a new `tests/<name>.nims` containing exactly:

```nim
# Build Slice 69 (vault Note 275): checked optimization; default Nim checks and traces remain.
switch("opt", "speed")
```

Do not add `nimAllocStats` to newly optimized files.

| New `tests/<name>.nims` | Baseline total s |
|---|---:|
| `test_slice15_multiphysics_morton.nims` | 513.7 |
| `test_slice65_snapshot_wave4.nims` | 481.9 |
| `test_slice14_pbf_fluid.nims` | 427.7 |
| `test_slice28.nims` | 361.2 |
| `test_slice40_cosserat_rods.nims` | 256.0 |
| `test_slice62_stream_function_waves.nims` | 196.4 |
| `test_slice24.nims` | 184.8 |
| `test_slice63_snapshot_wave3.nims` | 183.5 |
| `test_slice45_external_validation.nims` | 166.7 |
| `test_slice48_aerodynamics.nims` | 100.8 |
| `test_slice20.nims` | 99.6 |
| `test_slice55_world_substep_unification.nims` | 83.4 |
| `test_slice58_marine_propulsion.nims` | 74.7 |
| `test_slice59_test_runner.nims` | 65.9 |
| `test_slice42_mls_mpm3d.nims` | 64.4 |
| `test_slice19_rheology_sawarm_mpxsph.nims` | 60.6 |
| `test_slice18_multiphase_cfl_slab.nims` | 50.8 |
| `test_simd_and_thin_shell_ccd.nims` | 50.6 |
| `test_slice47_shadow_dedup_wave2.nims` | 48.0 |
| `test_slice25_aniso_porous_friction_heat.nims` | 41.6 |
| `test_slice21.nims` | 41.1 |
| `test_slice30.nims` | 40.6 |
| `test_parallel_and_bench.nims` | 40.2 |
| `test_slice61_snapshot_wave2.nims` | 39.8 |
| `test_slice27.nims` | 28.2 |
| `test_slice8_parallel_and_stack_epa.nims` | 26.5 |
| `test_slice32_soot_rough_radiation.nims` | 15.7 |

**Existing 18, unchanged contents:** these retain `switch("opt", "speed")`; the 16 Slice 66–68 files also retain `switch("define", "nimAllocStats")`. Slices 56 and 57 do not use that define.

`test_slice56_mooring_cables`, `test_slice57_snapshot_subsystems`, `test_slice66_eulerian_flows`, `test_slice66_eulerian_grid`, `test_slice66_eulerian_sweep32`, `test_slice66_eulerian_sweep64`, `test_slice67_nonfinite_sweep32`, `test_slice67_nonfinite_sweep64`, `test_slice67_nonfinite_validation`, `test_slice67_nonfinite_validation32`, `test_slice68_two_way_coupling`, `test_slice68_two_way_coupling32`, `test_slice68_two_way_stability`, `test_slice68_two_way_stability32`, `test_slice68_two_way_sweep`, `test_slice68_two_way_sweep32`, `test_slice68_two_way_world`, `test_slice68_two_way_world32`.

**Remaining 37 existing files stay on default debug**, with no new `.nims`:

`test_collision`, `test_compound_and_inertia`, `test_dynamics`, `test_integrators_and_rotation`, `test_math_invariants`, `test_slice10_extended_joints`, `test_slice12_articulations`, `test_slice13_rotational_ccd`, `test_slice16_multiphysics_world`, `test_slice17_slab_simd_and_6way_coupling`, `test_slice22`, `test_slice23`, `test_slice26`, `test_slice29`, `test_slice31_ncg_cavitation`, `test_slice33_cavitation_erosion_aniso_fresnel`, `test_slice34_combustion_spectral`, `test_slice35_fouling_acoustics`, `test_slice36_broadband_spallation`, `test_slice37_reverb_flake_transport`, `test_slice38_vibro_pbe_shields`, `test_slice39_packaging_and_dedup`, `test_slice41_public_api_events_overlaps`, `test_slice43_ccd_and_scaling`, `test_slice44_electromagnetics3d`, `test_slice46_brittle_fracture`, `test_slice49_shadow_dedup_wave3`, `test_slice50_vehicle_dynamics`, `test_slice51_shadow_dedup_wave4`, `test_slice52_orbital_nbody`, `test_slice53_snapshot_rollback`, `test_slice54_marine_hydro`, `test_slice60_steep_waves`, `test_slice64_granular_dem`, `test_slice9_terrain_and_narrowphase`, `test_smoke`, `test_soft_and_fields`.

`tests/test_slice69_test_budget.nim` stays on default debug because it mostly compiles small runner fixtures. Future files also default to debug until measured.

**Explicit prohibitions:** no blanket `--checks:on`, no `-d:release`, no `-d:danger`, no `--checks:off`, no `--assertions:off`, no disabled bounds/overflow/range/field/object checks, no `-ffast-math`, no `-O1`, and no `--opt:size`. Root `config.nims` keeps `-ffp-contract=off`. Stack traces and line traces stay enabled (answers OQ-S69-5 for the default; further line-trace work is deferred). Default NaN/Inf behavior is unchanged. Blanket `--checks:on` previously caused four f32 failures in `test_slice30`.

**Git tracking:** add `!tests/test_*.nims` immediately after `!tests/test_*.nim` in `.gitignore`, and stage all 45 `.nims` files explicitly. Verify `git ls-files 'tests/test_*.nims'` lists 45.

**CLI** (existing options remain):

| Option | Behavior |
|---|---|
| default | Per-file configuration above; shard manifested files when jobs > 1. |
| `--debug` | Append `--opt:none` to every file, preserving per-file defines. Reference/debugging mode. |
| `--fast` | Keep existing meaning: append `--opt:speed` to every file. |
| `--flags:"..."` | Append user flags last, as now. Reject flags that change output (`-o`, `--out`), cache (`--nimcache`), or use `--compileOnly`, with exit 2. |
| `--no-shards` | Run every selected file once without selectors, at any worker count. |
| `-j:1`, `nimble test_serial` | Unsharded, alphabetical original-file order, live output; same default per-file flags unless `--debug` or `--fast` is given. |
| `--only:SUBSTR` | Repeatable substring selection as now; selects every shard of each matching file. |
| `--budget:warn` / `--budget:strict` | Default warn; strict defined in D6. |
| `--update-time-budget` | Explicitly write the tracked time budget after a successful eligible run. |
| `--update-shards` | Maintenance mode: run selected manifested files unsharded and update only their manifest entries after success (D3). |

`--debug` together with `--fast`, an unknown budget mode, or combining `--update-shards` with `--resume` exits 2 before running tests. Update the Nimble task description to mention the new options; forwarding already passes arguments through.

### D3. Compile-once shard manifest

Tracked file: `<tests-dir>/shards.json`, i.e. `tests/shards.json`. An absent manifest means every file runs unsharded, preserving temporary-project behavior. A present but malformed manifest exits 2 before any job starts.

Schema (UTF-8 JSON; unknown fields are errors):

```json
{
  "schema": 1,
  "files": {
    "test_example": {
      "source_sha256": "<64 lowercase hex>",
      "inventory": [
        {"suite": "Suite A", "test": "first", "seconds": 1.25},
        {"suite": "Suite A", "test": "second", "seconds": 0.75}
      ],
      "shards": [[0], [1]]
    }
  }
}
```

- `inventory` is the complete ordered list of tests from a successful **unsharded** run. `suite` and `test` are separate fields to avoid delimiter ambiguity. The selector passed as one process argument is `suite & "::" & test`. All 75 tests in the five selected files belong to a suite.
- `shards[k]` contains zero-based indices into `inventory`, in ascending index order.
- Reject: duplicate inventory pairs; empty suite or test names; control characters; a suite containing `::`; any reference outside the inventory; duplicate assignments; unassigned inventory entries; fewer than two shards; an empty shard; a manifest filename that is not a plain basename; an entry for a missing file in a full run. **An empty selector list must never launch a process**, because unittest would run everything.
- Implement Nim 2.4.4 selector matching in the widget: exact bare test-name match, or suite glob and test glob, where a single `*` is a glob. Reject a manifest if any selector matches any inventory test other than its intended test. Runtime verification below still rejects unexpected output, including a newly appearing test matched by a glob.

**Frozen files and partitions.** Five files, 12 shards. Indices refer to Appendix A, which contains the complete manifest.

| File | Shards | Tests per shard (inventory indices) |
|---|---:|---|
| `test_slice57_snapshot_subsystems` | 4 | shard 0: 2, 3, 8, 11; shard 1: 0, 1, 4, 5, 9, 12; shard 2: 6, 13; shard 3: 7, 10 |
| `test_slice65_snapshot_wave4` | 2 | shard 0: 0, 1, 6, 13, 14, 15, 16, 17, 18, 19; shard 1: 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 |
| `test_slice15_multiphysics_morton` | 2 | shard 0: 4; shard 1: 0, 1, 2, 3, 5, 6, 7, 8, 9, 10 |
| `test_slice14_pbf_fluid` | 2 | shard 0: 6; shard 1: 0, 1, 2, 3, 4, 5, 7, 8, 9 |
| `test_slice28` | 2 | shard 0: 8, 17; shard 1: 0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15, 16, 18, 19 |

These partitions use weighted LPT: sort by descending recorded seconds, ties by inventory index; place each test in the shard with the smallest current sum, ties by lowest shard index. Slice 57's last f32 test uses its separately measured 34.40 s. Partition weights are scheduling hints only and are stored statically, so changing timing history never changes a partition.

All other files remain unsharded, including single-test files such as `test_slice66_eulerian_sweep64`, `test_slice56`, and non-unittest files. Do not split individual tests internally in this slice (answers OQ-S69-2).

**Inventory checks.**
1. Before execution, verify that the flattened shard indices are exactly each index `0 .. inventory.len-1` once, and that every selector is unambiguous.
2. Compare the current test file's SHA-256 with `source_sha256`. The five files contain their own test declarations and do not include shared gate modules. If the hash differs, **run that file once unsharded** and print `WARN <file>: stale shard manifest; running unsharded`. This guarantees that newly added tests run. Report names seen only in the new output or only in the old inventory. The stale manifest is not rewritten automatically. The Slice 69 repository test fails on a stale hash in the project's own `tests/`, so the build that edits a sharded file must update its manifest.
3. After each shard, parse its log. The ordered sequence of result markers must equal that shard's assigned pairs, and every marker must be `[OK]`. Missing, extra, duplicate, skipped, failed, crashed, or timed-out shards fail the original file. This applies even if the process exits 0.
4. After all shards, including resumed ones, verify there is exactly one result for every shard and that the union is exactly the inventory, with no duplicates. Duplicate shard results are detected before aggregation; the existing `verdict` table would otherwise overwrite them.
5. Check the aggregated OK count against `tests/expected_ok.tsv`, as today.

Parsing follows the Cycle 273 prototype: a line starting at column 0 with `[Suite] ` begins a suite; a stripped line beginning `[OK]`, `[FAILED]`, or `[SKIPPED]` ends a test block; preceding lines since the previous marker or suite header belong to that block. For these five files, any nonblank output outside test blocks fails the sharded verification. Merge by emitting compile output, then each suite header once in inventory order, followed by each test block in inventory order. Compare sharded and unsharded output per test block; suite headers are repeated by unittest in each shard.

**`--update-shards`:** run each selected manifested file unsharded. If it succeeds, extract its inventory, keep the previous number of shards, preserve the shard of every test that still exists, append each new test in output order to the shard with the fewest currently assigned tests (tie: lowest index), drop removed tests, and record the new source hash. Use the previous seconds for retained tests and 0 for new tests. Sort indices within each shard. If a shard becomes empty, run the deterministic LPT partition over all tests with the same shard count; if fewer than two tests remain, fail without writing. Write atomically only if all selected updates succeed. This maintenance run is exempt from the full-suite budget.

**Scheduling.** Use one dynamic pool of the requested worker count. Each worker chooses, under the existing lock, the available job with the largest estimated duration; ties break by job name. Initial estimates for sharded files are the previous total file time. An unsharded job compiles and runs as today. A sharded file's first job compiles it once and then executes shard 0 (or the first shard still needed); immediately after a successful compile, enqueue the other needed shards. If all shards were reused, do not compile. If some shards remain on resume and the binary metadata and binary hash match, skip compilation and enqueue remaining shards. A failed compile fails that file and launches no shards. Workers exit only when no job is active or pending; there must be no deadlock. Timeout applies separately to each compile and each execution phase. Ctrl-C kills every active child and exits 130. Keep spawning under the existing lock.

Retain scheduling timings for default and alternate modes separately: default uses existing `<build>/test_runs/timings.tsv`; other modes use `timings_<mode>.tsv`. Unknown or invalid timings schedule first. Keep `--parallelBuild:max(1, cores div jobs)` and default to 8 workers.

### D4. Exact hotspot caching

Add to `universal-hertz-mindlin-contact-nim`:

```nim
type AlphaCache* = object
  # fixed capacity 64; no serialized state

proc cachedAlphaForRestitution*(cache: var AlphaCache; e: float;
                                iterations = 60): float
```

- Key: exact `cast[uint64](e)` bits and the `iterations` value. Do not round or normalize keys.
- If the key is absent, call original `alphaForRestitution(e, iterations)` and store only a successful result. Invalid inputs (0, negative, >1, NaN) therefore raise the same assertion as before and are never cached. `e = 1` returns 0.
- Capacity is 64. When full, overwrite the oldest inserted entry (FIFO ring). Clear-on-start memory only; no disk persistence.
- Add read-only accessors `alphaCacheLen`, `alphaCacheHits`, and `alphaCacheMisses`, each taking the cache.
- In `addGranularMaterial`, replace only the coefficient call with a thread-local `AlphaCache`. Keep the loop, validation, pair ordering, and conversion to `T`. Do **not** copy old matrix entries: `GranularSystem.materials` is public and callers can change a material before adding another; the exact input key handles that case.
- The cache is not part of snapshots or world hashes. Snapshot restore continues to call `addGranularMaterial`. Steady-state stepping does not touch the cache.
- If any identity test fails, revert D4 rather than relaxing the test.

No caching in Slice 57 in this slice: reusing prepared worlds needs a separate proof of independence, and Slice 57 is already optimized. Shard it instead. Keep all serial/T1/T4/T8 and both precision cases.

### D5. Resume key

Freeze schema `s69-v2`. Use SHA-256 (FIPS 180-4), implemented as a pure function in the runner widget with no third-party dependency; Nim's standard library has no SHA-256. Canonical encoding: concatenate UTF-8 fields as `<byte length>:<field>;`, with the first field naming the hash domain. Prefix keys with `s69-v2:`. Verify SHA-256 against the empty input `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` and `abc` `ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad`.

1. **Shared source key:** sorted, deduplicated content hashes of all files under `src/`, `tests/`, `cg/`, and `tools/`, plus custom `--src-path` and `--tests-dir`, and root `nim_physics.nimble`, `config.nims`, `nim.cfg`, and `.gitignore`. Include untracked files and do not require git. Skip compiled test binaries directly under a tests directory (names starting with `test_` whose extension is not `.nim`, `.nims`, `.cfg`, or `.nimcfg`), widget `.validation_stamp.json` and `changelog.json`, and nested widget `nimcache` directories. Record symlink targets without recursing through directory symlinks (`src/cg`). Exclude `timings_seed.tsv` and `time_budget.tsv`, which affect scheduling and reporting only. Exclude from the shared key the per-test configuration files, `shards.json`, and `expected_ok.tsv`, which are included below at per-file granularity.
2. **Per-file compile key:** shared source key; original file name and `tests/<name>.nim` content SHA-256; runner mode (`default`, `debug`, `fast`, plus whether custom flags exist); ordered effective Nim argument vector including defines and custom flags, excluding only `--nimcache`, `-o`, and `--parallelBuild` (the last changes only C compilation concurrency); per-file `<name>.nims`, `<name>.cfg`, and `<name>.nimcfg` contents; every `nim.cfg` and `config.nims` in the tests directory and all its ancestors, and in the current working directory; Nim system `config/nim.cfg`, `config/config.nims`, and user config directory `nim/nim.cfg` and `nim/config.nims`. Include each path and an explicit absent marker when missing. These configuration files contain the C and linker settings, including `-ffp-contract=off`.
3. **Toolchain:** resolved Nim executable path and SHA-256, full `nim --version` output (version, compile date, git hash); for each available C compiler among `gcc`, `cc`, and `clang`, and any `CC` executable, resolved path, first line of `--version`, size and modification time; host OS and CPU architecture. Allowlisted environment, recording present/absent: `NIMCACHE`, `NIMBLE_DIR`, `NIMFLAGS`, `CC`, `CFLAGS`, `CPPFLAGS`, `LDFLAGS`, `CXX`, `CXXFLAGS`, `LIBRARY_PATH`, `C_INCLUDE_PATH`, `CPLUS_INCLUDE_PATH`, `GCC_EXEC_PREFIX`, `COMPILER_PATH`, `NIMTEST_OUTPUT_LVL`, `NIMTEST_ABORT_ON_ERROR`. Never dump or store the whole environment.
4. **Per-job key:** compile key; expected OK count for that original file (or absent); and either the literal `unsharded`, or shard index, shard count, ordered exact selectors, and SHA-256 of that file's manifest entry (inventory, assignments, source hash), plus whether the run is a stale-manifest unsharded fallback.

Excluded: git HEAD, vault contents, worker count itself, `--resume`, `--only`, timeout value, budget mode, and scheduling timings. Documentation-only commits therefore preserve resume. Changing one file's per-test flags or partition invalidates only that file. Changing shared engine source invalidates all files.

Storage: atomic JSON sidecar `<build>/test_runs/current/resume/<job>.json`, with job id `<name>` for an unsharded file and `<name>__shard<k>` for a shard. Write each job's own execution output to `<build>/test_runs/current/jobs/<job>.log`, then build canonical file logs from those job logs. Sidecar fields: schema, job, file, key, result, and SHA-256 of the job log. Write the log before the sidecar. Invalidate a job's old sidecar before starting that job.

Reuse only if `--resume`, sidecar schema and key match exactly, exit code is 0, failed count is 0, not timed out, logs exist with matching hashes, and shard coverage checks pass again. Legacy `runkey.txt` FNV keys, unknown schemas, truncated JSON, and missing logs cause reruns, never reuse. If any required key input cannot be read or a compiler identity command fails, disable reuse for the affected jobs and print a warning; a normal compile may still proceed and report its own error. Write `runkey.txt` with a diagnostic `s69-v2` value for compatibility, but do not trust it as the sole reuse decision.

On a fresh run without `--resume`, discard previous resume sidecars for the selected files before starting. On `--only`, preserve sidecars of unselected files, but do not include those files in the current selected verdict. Thus S59-5 still works: `--only` two files, then `--resume` the full set reuses those two.

Preserve the startup text `(N reused by --resume), M to run`, where N is the number of **fully** reused original files and M is the number of original files with work remaining. A partially reused file prints an additional `NOTE` with the reused shard count. Do not rewrite the canonical log of a fully reused file; S59-5 checks its modification time.

### D6. Budget gate and noise policy (OQ-S69-3)

**Default is `--budget:warn`.** Timing violations print lines starting with `BUDGET`, write `<build>/test_runs/current/budget.json`, and do not change a successful exit code. This keeps shared-box contention from blocking a correct nightly push. Every build slice's acceptance run uses `--budget:strict`.

Tracked `tests/time_budget.tsv`:
```text
# schema=1
@target_s	600
@limit_s	660
@baseline_wall_s	<number or none>
<original test file>	<compile seconds + sum of run seconds>
```
The rendered file uses actual tab characters. File rows are sorted. Commit the initial file with the two limits, an `@baseline_wall_s` row whose value is `none`, and no file rows; populate measured values after the acceptance run.

Rules:
- Per-file violation when `current > max(1.5 * baseline, baseline + 20)`; equality passes. Sum compile and all shard times for the original file.
- A new file with no baseline row warns only if its current time is > 120 s.
- Full-suite warning when wall > 600 s, or when a recorded baseline exists and wall > `1.2 * baseline_wall_s`.
- **Strict failure only when full-suite wall > 660 s**, or when the real project's budget file is missing. Per-file, new-file, 600 s target, and relative-baseline violations remain warnings even in strict mode. This avoids failing a build because one file landed on a noisy core.
- Strict budget failure exits **3**. Correctness failure always exits **1**, taking precedence.
- Enforce full-suite evaluation only for a fresh, complete run with no `--only`, default mode, no `--fast`, `--debug`, custom flags, or `--no-shards`, and exactly 8 workers. Serial, partial, alternate-mode, maintenance, and any run that reused results print timings and mark the full-suite budget `exempt`.
- **Cold classification:** a file is cold if its selected cache lacks `runner_cache.json` or that marker's compiler-options hash differs from the current one. Write this marker after every successful compile; its hash covers mode, effective compiler options, per-file configuration, and Nim version, but not source contents. The existing debug caches have no marker, so the first Slice 69 migration run is classified as cold. If at least half of the selected files are cold, classify the whole run as cold, warn, and exempt the strict full-suite limit. If fewer are cold, still evaluate the full suite and report the cold count. The Slice 69 acceptance run must have zero cold original files.
- A temporary `--tests-dir` uses its own `time_budget.tsv` if present; if absent, budget reporting is disabled there without failing. This keeps S59 fixtures working.
- Invalid budget data (negative, zero per-file baseline, NaN, infinity, duplicate rows, malformed columns, limit below target) exits 2 before execution. Invalid scheduling timings are only scheduling hints and must not abort the run.
- Noise reporting: `tools/run_tests.nim` passes the last 10 successful comparable incremental full-run wall times, converted to milliseconds, to `computeBenchStats`, and records count, median, IQR, and MAD in `budget.json`. Record start and end load. Neither high load nor statistics automatically suppresses a violation.
- If an acceptance run exceeds a threshold, the operator may perform **one** fresh confirmation run of the same source after checking for contention. Report both runs. No automatic retries and no selective merging of timings.
- Only explicit `--update-time-budget` writes the tracked file, atomically, after a successful fresh full incremental default run at 8 workers. Refuse the update otherwise and exit nonzero if correctness passed (exit 3). Never update automatically. Updating a baseline after a confirmed regression requires recording the reason in the build note.

### D7. Target wall time (OQ-S69-1 and OQ-S69-9)

**Frozen:** ≤ **600 s** remains the target for a fresh, full, default incremental run at 8 workers with retained optimized caches. The predeclared **maximum acceptance limit is 660 s**.
- wall ≤ 600 s: S69-2 pass.
- 600 s < wall ≤ 660 s: S69-2 **partial**; the slice may land, but the build note must say the 600 s target was missed and leave a follow-up open. Do not describe this as reaching 600 s.
- wall > 660 s: S69-2 fail after the single allowed confirmation run.

Why: Note 274 projected 576.8 s, only 23.2 s under 600, and the recorded baseline itself ran 33.5 s above its simulation (928.7 vs 895.2). Its compile-penalty scenarios were 615.7–640.1 s with reselected files; fixed-list results are in §2. Therefore 600 s is plausible but unproven. 660 s still requires at least a 28.9 % reduction from 928.7 s. Do not change this threshold after seeing the build result.

The 480 s stretch goal is withdrawn for Slice 69 because the data do not support it; retain 480 s only as a future aspiration. The first cold migration run is reported separately and is not subject to the incremental limit. An incremental run after a small source edit is still an incremental run. If a future broad engine change causes recompilation, report its compile/run split; it is not automatically exempt.

## 4. Timing-field normalization

Apply only to the named files, line by line, preserving every other byte including line endings. Replace each numeric timing capture with `<TIME>`. `N` below means the decimal pattern `[0-9]+(?:\.[0-9]+)?`. Regex engines are not required in the widget; implement equivalent exact scanning or pass rules, but the accepted syntax must be these rules.

| Rule | File(s) | Exact line pattern after the leading two spaces |
|---|---|---|
| N1 | `test_slice57_snapshot_subsystems` | `[S57-A float32/float64] cases=<digits>, all immediate+60-step hashes equal: <true/false>, elapsed N s` |
| N2 | `test_slice65_snapshot_wave4` | `[S65-7 f32/f64] ... mismatches=0 (N s) -> PASS`; only the final parenthesized duration |
| N3 | `test_slice65_snapshot_wave4` | `[S65-7 f32/f64] sweep wall time N s` |
| N4 | `test_slice43_ccd_and_scaling` | `[SCALE-2] <benchmark>: T4=Nus T8=Nus ratio=Nx`, or the same with `ms`, optionally followed by ` hash=0x...`. Normalize T4, T8, and ratio. |
| N5 | `test_slice61_snapshot_wave2`, `test_slice63_snapshot_wave3` | `[S61-8 float32/float64]` or `[S63-8 float32/float64]`, respectively: `<scene>: bytes=<digits> step_median_us=N save_median_us=N (N% of step) restore_median_us=N (N% of step)`. Normalize the five timing/percentage values, not bytes. |
| N6 | `test_slice66_eulerian_flows` | `[S66-3 float32/float64] ... (Ghia -0.21090) Ns`; only the final CPU duration. |
| N7 | `test_slice68_two_way_coupling`, `test_slice68_two_way_coupling32` | `[S68-10 ...]`; normalize both `ms/step` values only. |
| N8 | `test_slice68_two_way_sweep`, `test_slice68_two_way_sweep32` | `[S68-sweep ...]`; normalize only the duration in `<cases> cases in N s:`. |
| N9 | `test_slice68_two_way_world`, `test_slice68_two_way_world32` | `[S68-7 ...]`; normalize only the duration in `2 x <steps> steps in N s;`. |

N1–N3 are the differences observed in Note 274. N4 was observed historically. N5–N9 are declared in advance from existing source that prints measured clocks. The stored baseline logs remain raw.

No normalization of simulation time (for example `slept at step 31 (0.52 s)`), hashes, allocation counts, byte counts, solver values, test names, or status lines. Compare execution-only logs for sharded files; compiler warnings remain part of comparison and must be reported if they differ. If another difference appears, S69-3 fails until it is investigated. The builder may add a rule only for a field proven by its source to be a measured wall/CPU clock, must document the exact rule in the build note, and must add a test; any physics difference requires reverting that file's flag change.

Add `tools/compare_test_logs.nim` as a small command using the widget normalizer:
`compare_test_logs <before-dir> <after-dir>`. For each baseline file, read `<after>/<name>.run.log` and compare with the baseline `<name>.log` (or baseline `<name>.run.log` if present). For sharded files compare per-test blocks in inventory order and allow only the repeated suite-header formatting difference. Exit 1 on any other difference or missing file; print each file as `identical`, `timing-only`, or `DIFF`.

## 5. New test file

Create `tests/test_slice69_test_budget.nim`. Exactly **10 tests**, named T69-0 through T69-9 below. Use a unique temporary directory, build the real runner once, and point end-to-end cases at temporary test projects. Keep fixtures small and compile them with default debug unless the test checks flags. Clean up only that test's own temporary directory.

- **T69-0 — repository configuration:** enumerate all 27 new files and assert each `.nims` contains `switch("opt", "speed")` and no `nimAllocStats`; assert the 18 existing configurations retain speed and the 16 allocation defines remain; assert the 37 debug files and this new file have no speed configuration; scan all test `.nims` files and root config for forbidden flags. Assert root config contains `-ffp-contract=off`. If git is available and this is the project checkout, assert every test `.nims` is tracked.
- **T69-1 — manifest inventory:** load the project's `tests/shards.json`; assert the five files have 4, 2, 2, 2, and 2 shards and 14, 20, 11, 10, and 20 tests respectively (75 total); assert every file hash matches; assert the union equals the inventory exactly. Synthetic equal-weight ties produce the same partition on repeated calls.
- **T69-2 — invalid manifests:** separately reject empty shard, missing assignment, duplicate assignment, out-of-range index, duplicate inventory entry, unknown schema, and ambiguous glob `P::a*` together with `P::ab`. A fixture with identical bare test names in f64 and f32 suites is valid and runs each exactly once.
- **T69-3 — end-to-end sharding across workers:** a temporary project contains a two-shard file with three tests and a non-unittest passing file. For each `-j` in **1, 2, 4, 8**, assert exit 0, exact test names, 3 OK, one result row per original file, and one compile per original file (count compile phases). At `-j:1`, assert no shard logs and that serial output contains the test markers. Run `--only` and assert both shards run. Assert phase totals match within D1 tolerance.
- **T69-4 — injected failures:** with `-j:4`, run separate cases for: a failing `check`; a crashing shard (`quit(7)`); duplicate output (a fixture test prints an extra result marker); a manifest naming a test that the program never emits; and a compile failure. For an entirely missing shard result, call the widget aggregator with one shard result removed and assert failure. Assert every end-to-end case exits 1 and names the original file as failed. Add a new test to a sharded source without updating its manifest: assert the runner warns, runs unsharded, and executes the new test once.
- **T69-5 — resume invalidation:** run a temporary sharded project and an independent unsharded file. Resume unchanged and assert all are reused. Then, one change at a time and restoring the original state between cases, change: one file's `.nims`; shared source content while preserving file size; `--debug`; `--fast`; `--flags:--opt:none`; shard partition; the temporary tests directory's `config.nims`; and a wrapper `--nim` script whose reported `--version` changes because it reads a control file outside the hashed inputs (the wrapper itself stays unchanged). Assert affected jobs rerun. For the one-file `.nims` change, assert the other file is reused. Delete a shard log, truncate a sidecar, and remove all v2 sidecars while leaving a legacy `runkey.txt`: assert reruns.
- **T69-6 — interrupted run:** start a temporary two-shard project with `-j:2`. Shard 0 finishes quickly. Shard 1 waits for a control file in a separate temporary directory outside all hashed inputs; embed that control path in the fixture source. Wait up to 30 s until shard 0's resume sidecar exists and shard 1 has started; send SIGINT only to that runner; assert exit 130 and no surviving child. Create the control file, then run `--resume`. Assert shard 0 is reused with an unchanged log and only shard 1 runs.
- **T69-7 — checks remain enabled:** compile temporary programs through the runner with a per-test speed `.nims`: out-of-bounds access, integer overflow, failed `check`, failed `assert`, and failed `doAssert`; each exits nonzero. A sixth program prints whether `release`/`danger` are defined and whether NaN arithmetic completes under default floating-point behavior; assert success and default behavior. Run the same passing program with `--debug` and assert the phase record shows `--opt:none`.
- **T69-8 — budget and normalization:** synthetic budget cases: baseline 100, current 150 passes, 150.1 warns; baseline 4, current 24 passes, 24.1 warns; new file 120 passes and 120.1 warns; wall 600 passes target, 600.1 warns; wall 660 does not strict-fail, 660.1 strict-fails; relative baseline 400 and wall 481 warns. Check exempt modes, cold classification, invalid budget values, and that default evaluation leaves budget bytes unchanged. Normalize one sample of every N1–N9 rule and assert changed simulated time, hash, or bytes still compare unequal.
- **T69-9 — exact granular cache and world step:** initialize a cache; for inputs 0.01, 0.1, 0.3, 0.6, 0.9, 1.0 and the adjacent representable values around 0.6, assert cached and uncached results have identical `cast[uint64]` bits; assert different iteration counts are cached separately; assert invalid inputs raise the same assertion; insert 65 distinct values with `iterations=1` to force eviction, assert the cache length is 64, and assert the evicted first value recomputes to identical bits. Add a read-only accessor `granularPairAlpha*[T](sys: GranularSystem[T]; i, j: int): T` to `dem.nim`. For both f32 and f64, create a granular system, add materials, mutate a public material's restitution, and add another material; assert every pair equals `T(alphaForRestitution(...))` bit for bit. Add the system to `PhysicsWorld`, call `step()`, save and restore the snapshot, and assert matching snapshot bytes and state hashes on a repeated run. Full Slice 64 and Slice 65 output is additionally checked by gate S69-3.

The builder should keep this new file under roughly 120 s; if it is slower, reduce fixture overhead by combining independent fixtures into one temporary project, without removing assertions. Add `test_slice69_test_budget<TAB>10` to `tests/expected_ok.tsv` manually; do not run a broad baseline update.

## 6. Acceptance gates and end-to-end verification

**Prepare first:** copy `build/test_runs/current/` to `build/s69_before/current/` and verify it still has 82 files, 1053 OK, 0 failures. This directory is ignored by git. If the current baseline is gone, generate a pre-change reference from commit 8fbafe6 in a separate worktree or saved build before changing code.

- **S69-1 — Coverage:** fresh full default `nimble test`: 8 workers, **83 files** (all original 82 plus Slice 69), **≥ 1063 OK**, each original file at or above its original `expected_ok.tsv` count, **0 failures**, exit 0. Union of every sharded file equals its unsharded inventory.
- **S69-2 — Wall time:** first full run populates optimized caches and is reported as migration. Then run a fresh full `nimble test --budget:strict` without `--resume`, with retained caches and no source changes between the runs. Apply D7. Record load, cache state, and compile/run sums. If another workload is heavily using the box, wait or report it; do not kill it.
- **S69-3 — Numeric identity:** compare every original file from the acceptance run with `build/s69_before/current/` using `tools/compare_test_logs.nim`. All 82 must match after only §4 normalization, including f32 and f64. Also run Slice 57 fully sharded as part of this full run; that completes the previously partial Slice 57 sharding check.
- **S69-4 — Runtime checks:** T69-7 test passes; diff review confirms §D2 prohibitions.
- **S69-5 — Shards:** T69-1 through T69-4 tests pass, including missing, duplicate, failing, and crashing shards.
- **S69-6 — Budget:** T69-8 passes; full acceptance writes `budget.json`; tracked budget changes only through explicit update.
- **S69-7 — Serial:** `nimble test_serial --only:test_slice28` and `nimble test_serial --only:test_smoke` succeed with live output and no shards; Slice 28 reports 20 OK and matches baseline. Use the normal build directory only after saving acceptance artifacts, or compare against saved artifacts afterward.
- **S69-8 — Resume:** T69-5 and T69-6 pass, and existing S59-5 and S59-6 remain passing. Real check after acceptance: `nimble test --resume --only:test_slice28 --only:test_smoke` reuses both files; then the same command with `--debug` reuses neither and reruns both; record the results. Restore default binaries on the next normal run automatically.
- **S69-9 — No weakened tests and packaging:** review diff; `nimble install -y` succeeds locally, and `nimble verify_pkg` passes local, git-URL, and develop installs with the external consumer calling `step()`. Run packaging after committing the build locally if its git-URL mode needs tracked content; the task can also snapshot a dirty tree. No push.
- **S69-10 — Adversarial sweep:** run the new test and `tests/test_slice59_test_runner.nim`. The sweep covers worker counts 1/2/4/8, injected assertion failure, crash, compile failure, missing shard, duplicate output, newly added test, interrupted-run resume, flag/compiler/partition invalidation, and invalid timing values. Existing S59 tests must all remain green.

## 7. Exact files and order of work

**Files to touch in Cycle 275:**
1. `.gitignore`
2. 18 existing `tests/test_*.nims` (tracking only, contents unchanged) and 27 new `tests/test_*.nims` listed in D2.
3. `tests/shards.json` (new, Appendix A)
4. `tools/run_tests.nim`
5. `cg/universal_parallel_test_runner_nim/`: `src/parallel_test_runner_lib.nim`, new `src/parallel_test_shards.nim`, new `src/parallel_test_budget.nim`, `tests/test_parallel_test_runner.nim`, `examples/example_usage.nim`, widget metadata generated by check-in.
6. `cg/universal_hertz_mindlin_contact_nim/`: main source, tests, example, and check-in metadata.
7. `src/nim_physics/granular/dem.nim`
8. `tools/compare_test_logs.nim` (new)
9. `tests/test_slice69_test_budget.nim` (new), `tests/expected_ok.tsv`, `tests/time_budget.tsv` (new)
10. `nim_physics.nimble`: task description only.
11. Build documentation: new `vault/276-slice69-wall-time-build.md`, index, architecture, open questions, cycle state, following the next wake's instructions.

Do not change existing physics test files, root `config.nims`, or Slice 57 engine code.

**Order:**
1. Save baseline logs and confirm a clean worktree. Recheck Cartograph.
2. Apply D2 flag files and gitignore fix. Implement widget sharding and the runner's compile-once sharding, plus minimal safe resume keys covering at least effective flags, compiler version, source/file hashes, and shard partition. Run targeted tests on Slice 28 and a synthetic fixture.
3. Complete D5 resume keys and D1 instrumentation.
4. Add D6 budget gate and D4 granular cache.
5. Add comparison tool and Slice 69 tests; run targeted tests and adversarial sweep.
6. Validate and check in both widgets.
7. Run migration full suite, then fresh incremental acceptance suite; run serial, resume, identity, and packaging gates.
8. Write measured budget with `--update-time-budget` only after an eligible successful run, document results, and commit locally. Do not push.

**Fallback if the ~30-minute wake runs out:** land **D2 flag changes (including tracking all `.nims`) and D3 sharding first**, if those are working. Include enough resume invalidation that a changed flag, compiler, source, or partition cannot reuse an old result; if the full D5 implementation is unfinished, disable reuse across any difference by including those fields, or make `--resume` rerun everything with a warning until D5 is complete. Never leave the old flag-unaware resume behavior active with the new flags. Do not check in unfinished widgets. Defer D6, D4, and extra reporting to the continuation wake, document exactly what remains, and do not claim Slice 69 acceptance without S69-1..10. A cold full run can be started in the first build wake and its artifacts preserved for the continuation.

## Appendix A — complete `tests/shards.json`

```json
{"schema": 1, "files": {
"test_slice57_snapshot_subsystems": {"source_sha256": "4d8d85cf8d4dfe1dad560cd75b09b56ad127fc65c3cda995fcca386e474e513c",
 "inventory": [
  {"suite": "Slice 57 snapshot subsystems (float64)", "test": "S57-1: round-trip bit-exactness (scenes A, B; step and stepParallel T1/T4/T8; Tier 1 and 2)", "seconds": 66.364},
  {"suite": "Slice 57 snapshot subsystems (float64)", "test": "S57-2: rollback loop and steady-state allocations", "seconds": 17.457},
  {"suite": "Slice 57 snapshot subsystems (float64)", "test": "S57-3: compatibility (v1 byte identity, versions, masks, layout, Trap T3, peek)", "seconds": 1.068},
  {"suite": "Slice 57 snapshot subsystems (float64)", "test": "S57-4: adversarial corruption sweep (truncate / bit-flip in ROD1, MARN, MOOR)", "seconds": 67.938},
  {"suite": "Slice 57 snapshot subsystems (float64)", "test": "S57-5: handle validation (stale generations)", "seconds": 0.942},
  {"suite": "Slice 57 snapshot subsystems (float64)", "test": "S57-6: honest coverage and partial snapshots", "seconds": 0.487},
  {"suite": "Slice 57 snapshot subsystems (float64)", "test": "S57-A: adversarial parameter sweep", "seconds": 63.084},
  {"suite": "Slice 57 snapshot subsystems (float32)", "test": "S57-1: round-trip bit-exactness (scenes A, B; step and stepParallel T1/T4/T8; Tier 1 and 2)", "seconds": 62.701},
  {"suite": "Slice 57 snapshot subsystems (float32)", "test": "S57-2: rollback loop and steady-state allocations", "seconds": 16.606},
  {"suite": "Slice 57 snapshot subsystems (float32)", "test": "S57-3: compatibility (v1 byte identity, versions, masks, layout, Trap T3, peek)", "seconds": 1.215},
  {"suite": "Slice 57 snapshot subsystems (float32)", "test": "S57-4: adversarial corruption sweep (truncate / bit-flip in ROD1, MARN, MOOR)", "seconds": 61.495},
  {"suite": "Slice 57 snapshot subsystems (float32)", "test": "S57-5: handle validation (stale generations)", "seconds": 0.888},
  {"suite": "Slice 57 snapshot subsystems (float32)", "test": "S57-6: honest coverage and partial snapshots", "seconds": 0.444},
  {"suite": "Slice 57 snapshot subsystems (float32)", "test": "S57-A: adversarial parameter sweep", "seconds": 34.4}
 ],
 "shards": [[2, 3, 8, 11], [0, 1, 4, 5, 9, 12], [6, 13], [7, 10]]},
"test_slice65_snapshot_wave4": {"source_sha256": "3b8e3b947d346742302f394a4b74a744b90bb9f5d3f0b136caf0dab9b19b5c3b",
 "inventory": [
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-1: round trip (4 MPM materials, GRAN, mixed, empty systems)", "seconds": 2.497},
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-2: end-to-end replay through step() (fresh world and in place)", "seconds": 17.127},
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-3: divergent in-place rollback", "seconds": 9.514},
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-4: plastic tau restored into a fresh world", "seconds": 4.8},
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-5: hash gap closed (particleTau, stepStamp)", "seconds": 0.516},
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-6: GRAN cadence, stats and pair list", "seconds": 2.354},
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-7: adversarial sweep", "seconds": 10.277},
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-8: corruption fuzz (MPMS / GRAN)", "seconds": 15.936},
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-9: coverage and mask bits", "seconds": 0.142},
  {"suite": "Slice 65 snapshot wave 4 f64", "test": "S65-10: topology-change history fix", "seconds": 3.018},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-1: round trip (4 MPM materials, GRAN, mixed, empty systems)", "seconds": 2.525},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-2: end-to-end replay through step() (fresh world and in place)", "seconds": 17.0},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-3: divergent in-place rollback", "seconds": 9.797},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-4: plastic tau restored into a fresh world", "seconds": 4.833},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-5: hash gap closed (particleTau, stepStamp)", "seconds": 0.502},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-6: GRAN cadence, stats and pair list", "seconds": 2.63},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-7: adversarial sweep", "seconds": 9.681},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-8: corruption fuzz (MPMS / GRAN)", "seconds": 15.157},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-9: coverage and mask bits", "seconds": 0.131},
  {"suite": "Slice 65 snapshot wave 4 f32", "test": "S65-10: topology-change history fix", "seconds": 2.762}
 ],
 "shards": [[0, 1, 6, 13, 14, 15, 16, 17, 18, 19], [2, 3, 4, 5, 7, 8, 9, 10, 11, 12]]},
"test_slice15_multiphysics_morton": {"source_sha256": "ae2ea637ea2b49a02f8ddba8fa1c2d4351ac582944adae10f1390cf6595b4947",
 "inventory": [
  {"suite": "Slice 15 — Part A: 3D Morton Z-Order Locality", "test": "MRT-1: 21-bit unsigned/signed round-trip & LUT8 == Magic", "seconds": 0.004},
  {"suite": "Slice 15 — Part A: 3D Morton Z-Order Locality", "test": "MRT-2: sortParticlesMorton preserves mass, momentum, and particleIds bijection (f64 & f32)", "seconds": 0.004},
  {"suite": "Slice 15 — Part A: 3D Morton Z-Order Locality", "test": "MRT-3: periodic Morton Z-sort bitwise-exact T=1,2,4,8 + serial & 0.00 allocs/step (f64 & f32)", "seconds": 1.395},
  {"suite": "Slice 15 — Part C1: Two-Way Fluid-Soft Coupling (FSC-1..5)", "test": "FSC-1 & FSC-2: Zero-G tet-cube impact linear & angular momentum (f64 & f32)", "seconds": 0.292},
  {"suite": "Slice 15 — Part C1: Two-Way Fluid-Soft Coupling (FSC-1..5)", "test": "FSC-3: Soft-body Archimedes buoyancy equilibrium (f64 & f32)", "seconds": 70.895},
  {"suite": "Slice 15 — Part C1: Two-Way Fluid-Soft Coupling (FSC-1..5)", "test": "FSC-4: Free cloth curtain struck by 3 m/s fluid jet (f64 & f32)", "seconds": 0.237},
  {"suite": "Slice 15 — Part C1: Two-Way Fluid-Soft Coupling (FSC-1..5)", "test": "FSC-5: Fluid-Soft bitwise-exact serial/T1/T2/T4/T8 & 0.00 allocs/step (f64 & f32)", "seconds": 1.424},
  {"suite": "Slice 15 — Part B & C2: Spatial Inv Inertia & Fluid-Articulation Coupling (FAC-1..4)", "test": "FAC-1: Exact 6x6 K_L & LxL K_{b,a} symmetry & impulse exactness (f64 & f32)", "seconds": 0.001},
  {"suite": "Slice 15 — Part B & C2: Spatial Inv Inertia & Fluid-Articulation Coupling (FAC-1..4)", "test": "FAC-2: Zero-G 3-link floating articulation fluid impact momentum (f64 & f32)", "seconds": 0.438},
  {"suite": "Slice 15 — Part B & C2: Spatial Inv Inertia & Fluid-Articulation Coupling (FAC-1..4)", "test": "FAC-3: Articulated chain Archimedes buoyancy equilibrium (f64 & f32)", "seconds": 23.1},
  {"suite": "Slice 15 — Part B & C2: Spatial Inv Inertia & Fluid-Articulation Coupling (FAC-1..4)", "test": "FAC-4: Fluid-Articulation bitwise-exact serial/T1/T2/T4/T8 & 0.00 allocs/step (f64 & f32)", "seconds": 2.635}
 ],
 "shards": [[4], [0, 1, 2, 3, 5, 6, 7, 8, 9, 10]]},
"test_slice14_pbf_fluid": {"source_sha256": "ac699510ea1a4c8f1929c27cb60079ce64876b840966411c6fa01fd783e5865a",
 "inventory": [
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-1: 3D Kernel Normalization & Analytic-vs-FD Gradient (f32 & f64)", "seconds": 0.002},
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-2: Akinci Psi_b Partition of Unity & Zero Pairing Instability (f32 & f64)", "seconds": 3.73},
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-3: Hydrostatic Stevin's Law (f32 & f64)", "seconds": 28.43},
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-4: 3D Martin & Moyce Dam-Break Surge Front (f32 & f64)", "seconds": 0.768},
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-5: XSPH Viscosity & Vorticity Confinement Stability (f32 & f64)", "seconds": 3.851},
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-6: Zero-G Two-Way Fluid-Rigid Momentum Conservation (f32 & f64)", "seconds": 0.074},
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-7: Archimedes Buoyancy Equilibrium (f32 & f64)", "seconds": 53.052},
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-8: PhysicsWorld Integration (Wake-up, btKinematic, destroyBody, Zero Double-Gravity)", "seconds": 0.052},
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-9: Bitwise Determinism Across T=1,2,4,8 (Pure Fluid & Two-Way Coupled)", "seconds": 1.993},
  {"suite": "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)", "test": "FLD-10: Steady-State Zero Heap Allocations (f32 & f64)", "seconds": 0.328}
 ],
 "shards": [[6], [0, 1, 2, 3, 4, 5, 7, 8, 9]]},
"test_slice28": {"source_sha256": "a11e37bd9037a3819af3dc5089ec9e2094e851ca7ca520919f0f4e8f29fc1124",
 "inventory": [
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "PMR-1: Parallel gray plates, 20-zone P1 vs analytical Psi_P1 & asymmetric optically-thin equilibrium", "seconds": 0.003},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "PMR-2: absorptanceSafe cancellation guard", "seconds": 0.0},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "PMR-3: 3D QMC BVH + heterogeneous DDA telescoping, reciprocity, closure, sphere ratio", "seconds": 0.247},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "DMR-1: Woop-Benthin-Wald watertightness & 12-tri cube QMC RMS", "seconds": 0.112},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "DMR-2: Degenerate zero-area triangle masking in Sinkhorn-Knopp & Hottel-Gebhart", "seconds": 0.012},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "DMR-3: Concave V-groove hohlraum eps_eff & double-sided reflective cloth baffle", "seconds": 0.056},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "PMR-4: Monolithic SPD PCG multi-scale (C_g/C_w = 1e-4, 100 steps) First & Second Law", "seconds": 0.341},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "DMR-4: Live SoftBody thermal expansion + participating fluid DDA enclosure", "seconds": 26.248},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "PMR-5 / PMR-6 / DMR-5: steady-state allocations & bitwise determinism (S == T1 == T4 == T8)", "seconds": 6.011},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f64)", "test": "REG-1: vacuum path (pmkNone, no rpkTriangle) bit-identical to Slice 27", "seconds": 0.009},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "PMR-1: Parallel gray plates, 20-zone P1 vs analytical Psi_P1 & asymmetric optically-thin equilibrium", "seconds": 0.0},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "PMR-2: absorptanceSafe cancellation guard", "seconds": 0.0},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "PMR-3: 3D QMC BVH + heterogeneous DDA telescoping, reciprocity, closure, sphere ratio", "seconds": 0.251},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "DMR-1: Woop-Benthin-Wald watertightness & 12-tri cube QMC RMS", "seconds": 0.104},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "DMR-2: Degenerate zero-area triangle masking in Sinkhorn-Knopp & Hottel-Gebhart", "seconds": 0.009},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "DMR-3: Concave V-groove hohlraum eps_eff & double-sided reflective cloth baffle", "seconds": 0.051},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "PMR-4: Monolithic SPD PCG multi-scale (C_g/C_w = 1e-4, 100 steps) First & Second Law", "seconds": 0.082},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "DMR-4: Live SoftBody thermal expansion + participating fluid DDA enclosure", "seconds": 30.375},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "PMR-5 / PMR-6 / DMR-5: steady-state allocations & bitwise determinism (S == T1 == T4 == T8)", "seconds": 6.253},
  {"suite": "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (f32)", "test": "REG-1: vacuum path (pmkNone, no rpkTriangle) bit-identical to Slice 27", "seconds": 0.008}
 ],
 "shards": [[8, 17], [0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15, 16, 18, 19]]}
}}
```
