# 333 — Build Slice 83 SPEC FROZEN (Cycle 330, Slot 2, Odd Hardening Track): zero-allocation tires, fail-closed allocation gate, and six-car convoy

Date: 2026-12-31 (America/New_York). Base: main at de72747. Publisher status supplied at wake start: stage clean, remote main 756745c, no live run, last nightly push 2026-12-31 01:47 EST. Nothing was pushed and no full suite was run. This note builds on Notes 331 and 332 and supersedes their draft specifications.

## 1. Frozen scope
Build on cycle 331 as a single wake:
1. Remove the tire closure through Cartograph: `universal-vehicle-tire3d-nim` **1.1.0 → 1.1.1**.
2. Make `nimble bench_allocs` fail closed against a whole-engine manifest, and add a GitHub CI job.
3. Add **one** consolidated instrumented ORC test to the default suite.
4. Add the 90 s six-car convoy example and a reduced default-suite regression.

No public vehicle API, arithmetic or snapshot-format change. All existing benchmark hashes, snapshot bytes and stored references remain bit-identical. Leave root `config.nims` and publisher scripts unchanged. Never edit `.cartograph/library` directly. No deploys, releases, merges or pushes. Deferred work is in section 10. The scope is deliberately bounded: the previous full suite took 658.1 s against a 660 s limit (Note 330).

## 2. Verification performed in this wake
Isolated copies, probes and logs: `/workspace/nim-physics-cycle330/` (Nim 2.4.4, instrumented release builds). The fixed copy uses the direct inline calls in section 5.1.

Two initial convoy layouts exposed scene-design problems. A free dynamic platform overlapping the terrain became unstable, and dry sand slowed or overturned some cars. A dynamic platform over a terrain trench was also unstable. A kinematic platform over that trench was stable with sandy loam, but giving it only a velocity did not move it. The frozen scene therefore moves the kinematic platform explicitly with `setBodyPos`, as `examples/hydroelastic_grasp.nim` does. Dynamic-ground reaction remains covered separately by S83-4.

Final 90 s convoy, 10,800 steps per run:

| Build | Precision | Runs | Warmup alloc/dealloc, 120 steps | Measured alloc/dealloc, 10,680 steps | Final hash | Stream hash |
|---|---|---:|---:|---:|---|---|
| baseline ARC | f64 | 1 serial | 3,904 / 3,904 | 515,612 / 515,612 | 920A731166A053C8 | 868FC27B4F39F626 |
| baseline ARC | f32 | 1 serial | 3,968 / 3,968 | 515,760 / 515,760 | E4C71F7CCD828693 | A48A4E8F104AD75B |
| fixed ARC | f64 | 5: serial, 1, 4, 8 workers, serial rerun | 0 / 0 | 0 / 0 | 920A731166A053C8 | 868FC27B4F39F626 |
| fixed ARC | f32 | 5: serial, 1, 4, 8 workers, serial rerun | 0 / 0 | 0 / 0 | E4C71F7CCD828693 | A48A4E8F104AD75B |
| fixed ORC | f64 | 1 serial | 0 / 0 | 0 / 0 | 920A731166A053C8 | 868FC27B4F39F626 |
| fixed ORC | f32 | 1 serial | 0 / 0 | 0 / 0 | E4C71F7CCD828693 | A48A4E8F104AD75B |

Within each precision, every run had the same final and stream hash. Baseline had 8,276 (f64) and 8,280 (f32) violating measured steps, first at step 121, maximum 64 allocations in one step. Control and platform updates after warmup recorded 0/0. The platform moved from x = 460.000 to 464.500 m.

f64 results across the six cars: final x 952.85–956.97 m; all final speeds 0.0000 m/s; maximum pitch 10.05–10.49°; maximum roll ≤ 0.26°; maximum lateral deviation 0.58 m; no nonfinite samples. Each car touched soil, crossed the platform, lost contact at one or more wheels, reduced its total load at the crest, climbed and descended. Each automatic car made two upshifts. Fixed ARC wall time was 1.71–1.76 s per f64 run and 0.81–0.84 s per f32 run, with concurrent work on the machine.

Committed reference material:
- `vault/prototypes/cycle330_convoy.nim` — exact measured prototype and controller.
- `vault/prototypes/cycle330_alloc_manifest.tsv` — prepared benchmark manifest.
These are starting points for the build, not runtime dependencies.

## 3. Cartograph widgets
Scanned 66 canonical `.cartograph/library/<domain>/<widget>/widget.json` files this wake. `.cartograph/departments` contains only `woodworking`. The only canonical widget source implementing allocation statistics is `universal-bench-stats-nim`. No new widget is needed.

| Widget | Canonical version | Decision and checked signatures |
|---|---|---|
| `universal-vehicle-tire3d-nim` | 1.1.0 | **Patch to 1.1.1.** `func stepRelaxationAndWheelSpin*[T: SomeFloat](state: var TireTransientState[T]; omega: var T; p: PacejkaParams[T]; fz, vx, vz, rEff, wheelInertia, camber, driveTorque, brakeTorque, h: T; gravityMag: T = T(9.81); clampEllipse: bool = true): TireOutput[T]` |
| `universal-bench-stats-nim` | 1.0.0 | **Minor to 1.1.0**, additive. Existing `parseAllocStatsText*(txt: string): AllocDelta` and `measureAllocDelta*(body: untyped): AllocDelta` remain compatible. |
| `universal-drivetrain-nim` | 1.0.2 | Reuse unchanged; `evalEngineTorque*[T: SomeFloat](p: EngineParams[T]; omega, throttle: T): T`. Engine preset `defaultHatchbackDrivetrain[T]()`. |
| `universal-aerodynamics3d-nim` | 1.0.0 library; local 1.1.0 | Reuse unchanged through `setVehicleAeroDrag*[T: SomeFloat](w: var PhysicsWorld[T]; vIdx: int32; cdA: T; airDensity: T = T(1.225)): bool`. Local widget: `quadraticDragStepFactor*[T: SomeFloat](speed, cdA, airDensity, invMass, h: T): T`. Leave the paused check-in under OQ-S82-10 untouched. |
| `universal-fork-join-pool-nim` | 1.3.0 | Reuse `initForkJoinPool*(numThreads: int = 0; ...)` and `shutdown*(pool: var ForkJoinPool)`; pool creation and shutdown outside measurement. |
| `universal-fp-state-hash-nim` | 1.0.0 | Reuse `initFpStateHasher*(seed: uint64 = FnvOffsetBasis64): FpStateHasher`, `updateUint64*(h: var FpStateHasher; value: uint64)`, `finish*(h: FpStateHasher): uint64`. |
| `universal-heightfield3d-nim` | 1.0.0 | Reuse `initHeightField*[T: SomeFloat](nx, nz: int; cellSizeX, cellSizeZ: T; heights: openArray[T]; origin: Vec3[T] = zeroVec3[T]()): HeightField[T]` through the engine. |

Both changed widgets currently have identical library and local sources. Check-in, serially and with no other Nim build running (OQ-S82-9):
```sh
cartograph validate cg/universal_vehicle_tire3d_nim
cartograph checkin cg/universal_vehicle_tire3d_nim --bump patch --no-publish --reason "Remove per-step tire closure allocation without changing results"
cartograph validate cg/universal_bench_stats_nim
cartograph checkin cg/universal_bench_stats_nim --bump minor --no-publish --reason "Add instrumentation-aware numeric allocation audit"
```
Recheck library versions first. If a version changed, rebase onto it and use the next patch or minor version. Let Cartograph update `widget.json` and `.validation_stamp.json`. Never pass `--override-warnings` or `--publish`. If check-in is blocked, record the warning and stop; do not create a shadow implementation. `src/cg` is a symlink to `../cg`. Complete all check-ins before the full suite.

## 4. Files
### Create
| File | Purpose |
|---|---|
| `benchmarks/alloc_manifest.tsv` | Copy the prepared manifest: 83 rows, 44 selectors. |
| `benchmarks/bench_alloc_gate.nim` | Manifest parsing, strict CLI parsing and shared evaluator. |
| `tests/test_slice83_allocs.nim` | Only new default test; both precisions. |
| `tests/test_slice83_allocs.nims` | `switch("opt", "speed")`, `switch("define", "nimAllocStats")`, `switch("threads", "on")`, `switch("mm", "orc")`. |
| `tests/slice83_alloc_probe.nim` | Subprocess probe using the same strict parser and evaluator. Name does not match `tests/test_*.nim`. |
| `examples/vehicle_alloc_convoy.nim` | Importable full convoy scene. |
| `tests/fixtures/slice83_reference.tsv` | Pre-change kernel bits, sweep hashes, invalid-input outcomes, convoy streams and smoke hashes; columns `kind, precision, case, step, value`. |

### Change
| File | Change |
|---|---|
| `cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib.nim` | Hoist the nested function at current lines 229–231. |
| `cg/universal_vehicle_tire3d_nim/tests/test_vehicle_tire3d.nim` | Add f32/f64 clamping on/off regression checks. |
| `cg/universal_bench_stats_nim/src/bench_stats_lib.nim`, `cg/universal_bench_stats_nim/tests/test_bench_stats.nim`, `cg/universal_bench_stats_nim/examples/example_usage.nim` | Add audit API, widget tests and example usage. |
| Both widgets' `widget.json` and `.validation_stamp.json` | Updated only by Cartograph. |
| `benchmarks/bench_harness.nim` | Add strict-mode option fields; preserve legacy timing defaults. |
| `benchmarks/bench_suite.nim` | Capture exact counts, add aero scene, instrument subsystem steps, enforce gate. |
| `nim_physics.nimble` | Strict `bench_allocs` with argument forwarding and exact exit codes. |
| `.github/workflows/ci.yml` | Add allocation-audit job. |
| `tests/expected_ok.tsv` | Add `test_slice83_allocs` = 20. |
| `tests/test_slice69_test_budget.nim` | T69-0 tracked `.nims` files: 100 → 101. Existing test configuration groups unchanged. |
| `tests/time_budget.tsv` | Add measured new-test time; keep 600 s target and 660 s limit. Update `tests/compile_groups.json` only if the existing runner requires the new entry. |
| `README.md` | Document strict audit, CI subset, diagnostic mode and reallocation limitation. |

No engine source change is required. `src/nim_physics/dynamics/vehicle.nim` continues to import the tire widget, and both drivetrain prediction and final wheel updates use it.

## 5. API
### 5.1 Tire widget
Insert immediately before `stepRelaxationAndWheelSpin`:
```nim
func frictionEllipseOverload[T: SomeFloat](fx, fy, dx, dy: T; clampEllipse: bool): T {.inline.} =
  if clampEllipse: max(T(1.0), hypot(fx / max(dx, T(1e-6)), fy / max(dy, T(1e-6))))
  else: T(1.0)
```
Delete the nested `func overload` and use:
```nim
let overCur = frictionEllipseOverload(fxWant, outCur.fy + fyDamp, dx, dy, clampEllipse)
let over = frictionEllipseOverload(fxSum, fySum, dx, dy, clampEllipse)
```
Keep early returns for `fz <= 0` or `h <= 0`.

### 5.2 Bench-stats widget
```nim
const AllocStatsEnabled* = defined(nimAllocStats)

type
  AllocAudit* = object
    steps*, allocs*, deallocs*: int64
    violatingSteps*, firstViolatingStep*, maxStepAllocs*: int64
    warmupSteps*, warmupAllocs*, warmupDeallocs*: int64
    instrumented*, invalid*, aggregateOnly*: bool

func initAllocAudit*(): AllocAudit
func decodeAllocStats*(txt: string): tuple[ok: bool; delta: AllocDelta]
template countAllocs*(body: untyped): AllocDelta
template auditStep*(audit: var AllocAudit; body: untyped)
template auditWindow*(audit: var AllocAudit; iterations: int; body: untyped)
template auditWarmup*(audit: var AllocAudit; iterations: int; body: untyped)
func auditPassed*(a: AllocAudit): bool
```
- Constructor sets `instrumented = AllocStatsEnabled` and `firstViolatingStep = -1`. Default-initialized audits fail.
- Run each body inside an inner `block`, within `try/finally`, so local destructors are counted. On exception, record the delta, mark the audit invalid and re-raise.
- If `(s1 - s0) == AllocStats()`, record numeric zero without allocating. Otherwise format and decode after the window.
- `decodeAllocStats` supports both formats accepted by the legacy parser, requires exactly one allocation field and one deallocation field, and rejects missing, duplicate, negative, malformed or overflowing values.
- `countAllocs` raises `ValueError` before execution if uninstrumented, or after execution if decoding fails; the message names `-d:nimAllocStats` for missing instrumentation.
- `auditStep` stores the 1-based index of the first step with any allocation or deallocation.
- `auditWindow` measures a benchmark loop as a whole and sets `aggregateOnly`. Monotonic counters mean an aggregate of 0 allocations and 0 deallocations proves every iteration was zero. A nonzero aggregate sets `violatingSteps = 1` as a window flag and leaves `firstViolatingStep = -1`; output labels this as an aggregate.
- `auditWarmup` stores separate warmup counts and never changes measured-step counts.
- In uninstrumented builds, audit templates execute the body and leave the audit failing. `auditPassed` requires instrumentation, valid data, ≥ 1 step, and zero allocations and deallocations.
- Do not use experimental `privateAccess`, layout casts or generated-C patching. Keep legacy `measureAllocDelta` unchanged.

### 5.3 Benchmark manifest and evaluator
Add `requireZeroAlloc*, reportOnly*, warmupGiven*, framesGiven*: bool` to `BenchCliOptions`.

`benchmarks/bench_alloc_gate.nim`:
```nim
type
  BenchUsageError* = object of ValueError
  AllocClass* = enum acUnclassified, acSteady, acCheckpoint, acCheckpointWave2, acTiming

  AllocManifestEntry* = object
    selector*, record*, precision*, threads*: string
    cls*: AllocClass
    ci*: bool
    defaultWarmup*, minWarmup*, defaultFrames*: int
    exception*: string

  AllocKey* = object
    record*, precision*: string
    threads*: int

  AllocExpected* = object
    entry*: AllocManifestEntry
    key*: AllocKey

  AllocGateRecord* = object
    key*: AllocKey
    measured*: bool
    audit*: AllocAudit

  AllocGateResult* = object
    code*: int
    messages*: seq[string]

proc parseAllocManifest*(text: string): seq[AllocManifestEntry]
proc expandAllocManifest*(m: openArray[AllocManifestEntry]; scene, prec, threads: string): seq[AllocExpected]
proc parseStrictBenchCli*(args: openArray[string]; m: openArray[AllocManifestEntry]): BenchCliOptions
proc applySceneDefaults*(opt: BenchCliOptions; selector: string; m: openArray[AllocManifestEntry]): BenchCliOptions
proc evaluateAllocGate*(expected: openArray[AllocExpected]; actual: openArray[AllocGateRecord];
                        hashOk: bool; reportOnly = false): AllocGateResult
```
Embed the manifest using `staticRead("alloc_manifest.tsv")`. Define `BenchSelectors*` once and use it both for dispatch and for a consistency check against the manifest.

TSV columns, in order:
`selector, record, precision, threads, class, ci, default_warmup, min_warmup, default_frames, exception`.
- Identity: `(record, precision, threads)`.
- `precision`: `both`, `f32` or `f64`.
- `threads`: `fixed:1`; `fixed:1,2,4,8` for parallel cloth; `selected` gives 1, 2, 4, 8 when `--threads=all`, otherwise the requested count; `tendon` retains existing behavior, emitting 4 plus the requested count when different.
- Reject duplicate identities, unknown classes, malformed rows, empty manifests and inconsistent settings among rows of one selector.
- Classification comes exclusively from this manifest. An emitted record not in the manifest is unclassified and fails.

### 5.4 Benchmark behavior
Counts follow Note 332's cycle 329 CSV data:
- Existing recorded CSV: 168. Include 2 `eulerian_free_surface_32` records (f32 and f64; its previous process timed out before writing CSV), remove 3 duplicate stream-function records, add 2 `vehicle_aero` records.
- **Full audit, both precisions, threads 4: 44 selectors / 169 records.**
- **CI audit, both precisions, threads 4: 36 selectors / 124 records.**
- Full classes: 132 steady, 20 zero-allocation checkpoint, 4 wave-2 checkpoint rows, 13 timing-only.
- CI exclusions: `single_island_pile_simd`, `cloth_swept_ccd_par`, `pbf_morton_mixed_16k`, `pbf_morton_mixed_32k`, `steep_waves_eval`, `eulerian_smoke_32`, `eulerian_two_way_32`, `eulerian_free_surface_32`. Print the exclusion list in CI mode.

Implementation requirements:
1. Add `audit: AllocAudit` and `measured: bool` to `BenchRecord`. In strict mode, capture each existing measured window with `auditWindow` and attach the exact audit explicitly to every corresponding record. Do not decide from rounded averages. Existing timing mode remains unchanged.
2. Add `vehicle_aero` by factoring the existing four-car, two-substep drivetrain benchmark with an aero flag; enable `setVehicleAeroDrag(vi, T(0.8), T(1.225))` on each car. Record name `vehicle_aero`.
3. Instrument `snapshot_subsystems_ocean_step` and `snapshot_subsystems_rod1000_step` as steady records in both precisions.
4. Add the existing extra `saveWorldBytesInto` counts to `snapshot_save_restore_100_save` and `snapshot_save_restore_1000_save`, so that operation is also gated.
5. In strict mode emit each f64-only `streamfn_solve_N*_ms` record once, in the first selected precision pass.
6. Policies:
   - `steady` and `checkpoint`: 0 allocations and 0 deallocations, with valid instrumentation and ≥ 1 measured iteration.
   - `checkpoint_wave2`: only `snapshot_wave2_save_restore_save` and `snapshot_wave2_save_restore_restore`, f32 and f64. Keep them as labeled **combined** save/restore measurements. In strict mode count each combined iteration with `auditStep` and require `maxStepAllocs` **≤ 340 allocations per iteration**. Print `EXCEPTION` with OQ-S83-6. No other exception is permitted.
   - `timing`: only the 13 manifest rows for propulsion and steep waves. Never treat them as zero-allocation evidence.
   - `brittle_fracture_world` is pre-threshold and remains a zero steady record.

Warmup and frames:
- Defaults and minimum warmups: **60** normally; **180** for `cfd_dem_bed`; **10** for the three Eulerian 32 scenes and two PBF Morton scenes excluded from CI, limiting local runtime.
- Default measured frames **20**, minimum **1**.
- Strict mode removes upper caps at current `bench_suite.nim` lines 347–348, 501–502, 573–574, 611–612, 1047–1048 and 1138–1139. Preserve legacy timing caps and existing additional checkpoint pre-runs.
- An explicit warmup below any selected scene's minimum exits 2 before execution. Larger explicit warmups are honored.
- Count warmup loops separately in strict mode and print effective warmup, frames, exact measured allocations/deallocations and warmup counts for every measured record. Verification reruns are outside these windows.

CLI:
- `--require-zero-alloc` or direct `--alloc-audit` enables strict mode, allocation auditing and hash validation.
- Direct-binary `--alloc-report-only` prints a warning and ignores only allocation violations; invalid input, instrumentation, manifest errors and hash mismatches still fail. Combining it with `--require-zero-alloc` exits 2.
- Only accepted options: `--scene=`, `--prec=`, `--threads=`, `--warmup=`, `--frames=`, `--csv=`, `--alloc-audit`, `--require-zero-alloc`, `--alloc-report-only`, `--validate-hashes`.
- Strict defaults: `--scene=all --prec=both --threads=4`.
- Scene accepts `all`, `ci`, one exact selector, or comma-separated distinct exact selectors. `all` and `ci` cannot be list members.
- Precision: `f32`, `f64`, `both`. Threads: `all` or 1–256. Warmup: 0–1,000,000. Frames: 1–1,000,000. Numeric values must be ASCII decimal digits without overflow.
- Reject unknown or duplicate options, positional arguments, empty values and whitespace in values.
- Legacy `nimble bench` and direct timing invocations retain their existing behavior.

Exit codes:
- **0**: complete manifest and all checks pass.
- **1**: allocation/deallocation violation or hash mismatch.
- **2**: invalid CLI, missing instrumentation, invalid manifest, missing/duplicate/unexpected/unclassified record, unmeasured required record, zero measured steps, or CSV write failure.
- Code 2 takes precedence if both runtime violation and structural error occur. Empty output fails.
- Runtime failures still print all emitted records and write requested CSV before exiting. Invalid CLI and uninstrumented binaries exit before running scenes; the latter error names `-d:nimAllocStats`.
- Strict CSV keeps the existing 17 columns and appends `class,effective_warmup,measured_steps,allocs,deallocs,warmup_allocs,warmup_deallocs,status`.
- Print once per audit: ordinary reallocations are not counted by `nimAllocStats` (OQ-S83-5).

Nimble and CI:
- `nimble bench_allocs` compiles separately with `-d:release -d:nimAllocStats --mm:arc --threads:on --hints:off --path:src` into `build/benchmarks/bench_suite_allocs`, then runs it with `--require-zero-alloc --validate-hashes` and forwarded arguments.
- Forward arguments after `bench_allocs` with shell quoting, as `bench_validation` does. Also support whitespace-separated `NIM_PHYSICS_BENCH_ARGS` if Nimble consumes options; if both sources are nonempty, exit 2.
- Run with `execCmd` and propagate exit codes 0, 1 and 2 exactly; other nonzero child codes become 2. Compilation failure exits nonzero. The Nimble task rejects `--alloc-report-only` with exit 2.
- Add CI job `allocation-audit`, `runs-on: ubuntu-latest`, `timeout-minutes: 15`, same checkout and Nim 2.4.4 installation as the existing job, running:
```sh
nimble bench_allocs --scene=ci --prec=both --threads=4 --csv=build/benchmarks/alloc_ci.csv
```
No `continue-on-error` and no diagnostic mode.

### 5.5 Test and convoy APIs
`tests/test_slice83_allocs.nim` starts with compile-time errors unless both `nimAllocStats` and `gcOrc` are defined. Import `../cg/universal_bench_stats_nim/src/bench_stats_lib`, the same engine-package widget used by benchmarks.

Exactly **20 tests**: for each of f32 and f64, S83-1, S83-2, S83-3, S83-4, S83-5, S83-6, S83-7, S83-10 and S83-15 smoke (18), plus S83-8 and S83-12 (2).

`examples/vehicle_alloc_convoy.nim`:
```nim
const
  ConvoyHz* = 120
  ConvoySteps* = 10800
  ConvoyWarmup* = 120

type
  ConvoyReport* = object
    steps*, nonfinite*: int
    finalHash*, streamHash*: uint64
    hashes*: seq[uint64]
    warmup*, measured*, controls*: AllocAudit
    maxPitch*, maxRoll*, maxLateral*, finalX*, finalSpeed*: array[6, float]
    sand*, platform*, airborne*, crestUnload*, climb*, descent*, engineBrake*: array[6, int]
    upshifts*, sleeps*, wakes*: array[6, int]
    sleptBeforeWake*, wokeAtInput*: array[6, bool]
    wallSeconds*: float

proc runConvoy*[T: SomeFloat](workers = 0; steps = ConvoySteps): ConvoyReport
proc convoyPasses*(r: ConvoyReport): bool
```
`workers = 0` calls `world.step()`; positive values call `world.stepParallel()`. Hash with `worldStateHash(w)`, which includes bodies, wheels and drivetrains. Record every 600 completed steps and once at the final step if it is not a multiple of 600. Stream: initialize `14695981039346656037'u64`, then `stream = (stream xor hash) * 1099511628211'u64` for each recorded hash.

Example CLI:
- `--full`: complete landing matrix; requires instrumentation.
- `--smoke`: both precisions, 360 steps, serial and 4 workers; requires instrumentation.
- `--baseline-record=PATH`: pre-change serial run in both precisions, writes reference stream without requiring zero allocations.
- `--timing`: uninstrumented serial runs in both precisions, reports median and p99 step times.
- No arguments: run `--full` if instrumented; if uninstrumented, run the smoke trajectory for physics and determinism and print that allocations were not audited, preserving `nimble examples` compatibility.
- Unknown arguments exit 2; failed gates exit 1.

## 6. Gates
Simulation gates run in **f32 and f64**. Default: 120 Hz, 2 substeps, **60 warmup steps**, then **120 measured steps**. Every measured step must have **0 allocations and 0 deallocations**. Count engine control calls separately and require the same. Setup, hashing and logging stay outside measurement. Only predeclared warmups are allowed. Each gate asserts that its intended physical events occurred at least once, and that state remains finite unless the case is an expected numerical error.

| Gate | Requirement |
|---|---|
| **S83-1 Kernel** | Run matrix K (section 7): **336 calls per precision**. Zero allocations/deallocations over the repeated kernel calls; every output field and mutated `state.u`, `state.v`, `omega` is bit-identical to the pre-change fixture. |
| **S83-2 Legacy world** | 1 and 4 legacy cars on static ground through `world.step()`: 120 launch steps at throttle 0.6, 120 steering steps at ±0.05 rad, up to 240 braking steps. Each car advances > 1 m before braking and ends below 0.5 m/s. This restores the uninstrumented Slice 50 vehicle allocation check. |
| **S83-3 Drivetrain** | Four cases: automatic/manual × aero off/on. Automatic uses shift-up 3200 rpm and shift-down 1600 rpm. Launch at throttle 1 for 960 steps, brake until stopped (maximum 600), then reverse at throttle −0.5 for 120 steps. Manual: start in gear 1 with clutch pedal 1, release over 30 steps, request gear 2 at step 360 and gear 3 at step 660, brake and request gear 2 during braking, then stop and reverse in gear −1. Require clutch slip, clutch lock, ≥ 1 upshift, ≥ 1 downshift, reverse displacement ≥ 0.1 m, and aero heat > 0 when enabled. Warmup is the initial 60 steps at rest; measure the whole script. |
| **S83-4 Surfaces** | Rigid heightfield; sandy-loam heightfield; dry-sand heightfield; dynamic bridge using S50-7 Part A (3,000 kg bridge, zero gravity); car dropped from chassis height 2.0 m; mixed world with 2-, 4- and 8-wheel vehicles. Require the corresponding soil contact, bridge contact plus nonzero bridge velocity, landing contact, and contact for every mixed vehicle at least once. |
| **S83-5 Sleep and lifecycle** | Park two legacy cars; both must sleep within 600 steps. Wake car 0 with throttle 0.25; car 1 remains asleep. In a separate two-car world, add an 8-wheel car outside measurement, run exactly 60 rewarmup steps and measure 120. Destroy the first chassis outside measurement, run exactly 60 rewarmup steps and measure 120; remaining cars continue finitely. |
| **S83-6 Snapshot** | Four mixed cars (legacy, drivetrain, aero). Save `saveWorldBytes` after 120 steps outside measurement and continue 180 steps. Restore into the same world and `loadWorldBytes` into a fresh world. Immediate and all 180 continuation hashes equal uninterrupted execution. Report save/restore allocations separately. Declare the first 60 post-restore steps as rewarmup; the following 120 require zero. |
| **S83-7 Sweep and parallel** | All 24 cases A00–A23 serially. Run A00, A10, A15 and A23 also with 1, 4 and 8 workers and a serial rerun. All final hashes equal stored pre-change hashes of the same precision. Zero allocations includes worker threads. |
| **S83-8 Self-test** | Empty block passes. A transient sequence created by a `noinline` procedure fails. A deallocation-only step fails with ≥ 1 deallocation. One allocating step among 100 fails at the exact index. Default-initialized audit, zero-step audit and malformed diagnostic text fail. An outer audit around 100 empty `auditStep` calls records **0/0**. Record growth of an existing sequence as diagnostic only. |
| **S83-9 Integration** | Full suite only through `/workspace/nim-physics-publish/publish.sh run-locked -- nimble test`: **0 failures**, expected **1260 + 20 = 1280 OK**, wall time ≤ **660 s** (target 600 s). New test ≤ **60 s** including compilation and subprocesses. Run `nimble bench`, full and CI `nimble bench_allocs`, `nimble verify_pkg` (3 installation modes). Existing hashes unchanged; widget versions agree across library, `cg` and `src/cg`. |
| **S83-10 Whole-engine** | Full benchmark exits 0 with **169** records; CI benchmark exits 0 with **124**. Default test also runs a stack of three 1 kg boxes (half-extent 0.25 m), sleeping enabled, serial and 4 workers: 60 warmup steps; measure steps 1–180; before step 181 apply impulse (0, 2, 0) N·s to the top box; steps 181–182 are a predeclared transition; measure steps 183–240. Require contact, sleep before the impulse, wake afterward, and identical serial/parallel final hashes. |
| **S83-11** | **Deferred** to OQ-S83-8 and OQ-S83-9; not a landing gate. |
| **S83-12 Manifest and CLI** | Matrix B below, exact exit codes. Runtime failures print every record and produce CSV. |
| **S83-13** | **Deferred** to OQ-S83-5; not a landing gate. |
| **S83-14 Checkpoint ratchet** | Wave-2 combined save/restore ≤ **340** allocations on each iteration in both precisions. All other measured checkpoint records **0/0**. Synthetic 340 passes; 341 fails. No optimization required in this slice. |
| **S83-15 Convoy** | Default test: 360-step smoke, both precisions, serial and 4 workers; every step 121–360 is zero; final smoke hash equals the separate pre-change 360-step fixture. Before landing: full convoy matrix in section 8. Run existing hill-climb example unchanged: f64 **2DB0761F4D822114**, f32 **A7F9ACEDD2F080CC**. |

Existing benchmark hashes at the original 10-step warmup and 20 frames remain: `vehicle_world` f32 **091580EFF91663D3**, f64 **E580C2EE320DB4A1**; `vehicle_drivetrain` f32 **EE3D784A602B9CB3**, f64 **965248E0D108DC93**. Check these through `nimble bench` with the original counts on a compiled benchmark binary, or compare recorded baseline and final benchmark runs at the same strict counts. Strict mode itself rejects a warmup of 10 because its minimum is 60.

CI benchmark execution ≤ **120 s**, excluding compilation; entire CI job ≤ 15 min. If a gate fails, record it and fix the implementation. Do not drop manifest records, add exceptions or raise suite limits without a new spec note.

## 7. Adversarial sweep matrix
### K — direct tire kernel
For each precision, product:
- `clampEllipse`: false, true (**2**)
- `fz`: −1, 0, 1, 4000, 40000 N (**5**)
- `vx`: −10, 0, 0.5, 30 m/s (**4**)
- `vz`: 0, 3 m/s (**2**)
- `h`: 0, 1/240, 1/60, 1/30 s (**4**)

**320 calls**. Initial state `(u, v) = (0.01, −0.02)`, `omega = 3`, `rEff = 0.32`, wheel inertia 1.2, camber 0, drive torque 300; brake torque 0 on even flattened indices and 500 on odd indices; default passenger tire. Add **16** boundary calls: `vx` ∈ {−0.499, 0.499, 2.499, 2.5} × clamp false/true × `fz` ∈ {1, 4000}, with `vz = 3`, `h = 1/120`. Total **336 per precision**. Store lossless hexadecimal bit patterns. Measure kernel calls after allocating all fixture and output storage.

### A — world sweep
24 cases per precision; vehicles 10 m apart. Scale suspension and tires by `s = mass/1300`: spring `28000*s*4/W`, damping `3500*s*4/W`, tire `fz0 = 4000*s*4/W`, wheel inertia `1.2*s`, wheel width `0.22*s`. Scale drivetrain engine torque and clutch capacity by `s`. Mixed wheel counts use the formula per vehicle.

Construct custom vehicles before the first step from a standard vehicle: copy its `Vehicle`, build the desired wheel and axle arrays, replace the entry in `w.vehicleSystem.vehicles`, and reset its wheel states.
- **0 vehicles:** empty world on static ground.
- **2 wheels:** standard left-front and left-rear wheels moved to z = 0; axles (0, 0) and (1, 1).
- **3 wheels:** standard front pair plus rear-left moved to z = 0; axles (0, 1) and (2, 2).
- **4 wheels:** standard.
- **6 wheels:** three pairs at local x = +1.35, 0, −1.35 m.
- **8 wheels:** four pairs at local x = +1.8, +0.6, −0.6, −1.8 m.
Assign drive and brake weights equally across axles (1/number of axles), with steering on the first axle only. Drivetrain cases use four wheels and the default first-axle drive split.

During measured steps, reset a 32-bit LCG per case to **83 + case index**, using `x = 1664525*x + 1013904223 mod 2^32`. Every 30 measured steps draw throttle from {−0.3, 0, 0.3, 1.0}, then steering from {−0.12, 0, 0.12}, using the updated state modulo 4 and modulo 3 respectively. Warmup uses throttle 0.3 and zero steering.

| Case | Vehicles | Wheels per vehicle | Substeps | Hz | Mass kg | Drive | Differential | Clamp |
|---|---:|---|---:|---:|---|---|---|---|
| A00 | 0 | — | 2 | 120 | — | — | — | — |
| A01 | 1 | 2 | 1 | 30 | 150 | legacy | open | on |
| A02 | 1 | 3 | 2 | 60 | 1300 | legacy | limited-slip | off |
| A03 | 1 | 4 | 2 | 120 | 1300 | legacy | open | on |
| A04 | 1 | 4 | 2 | 120 | 1300 | auto + aero | open | off |
| A05 | 1 | 6 | 3 | 240 | 20000 | legacy | Torsen | on |
| A06 | 1 | 8 | 4 | 240 | 20000 | legacy | limited-slip | off |
| A07 | 2 | 2, 8 | 1 | 60 | 150, 20000 | legacy | open | on |
| A08 | 2 | 8, 2 | 2 | 60 | 20000, 150 | legacy | Torsen | off |
| A09 | 2 | 4, 4 | 3 | 120 | 1300 | auto, manual | open | on |
| A10 | 4 | 4, 4, 4, 4 | 2 | 60 | 1300 | legacy | open | on |
| A11 | 4 | 4, 4, 4, 4 | 2 | 60 | 1300 | auto + aero | open | on |
| A12 | 4 | 2, 3, 6, 8 | 1 | 30 | 150 | legacy | limited-slip | off |
| A13 | 4 | 8, 6, 3, 2 | 4 | 240 | 20000 | legacy | open | on |
| A14 | 4 | 4, 4, 4, 4 | 1 | 30 | 150 | manual | open | off |
| A15 | 4 | 3, 4, 6, 4 | 3 | 120 | 1300 | legacy, auto, legacy, auto | open | on |
| A16 | 8 | all 4 | 1 | 60 | 1300 | alternate legacy / auto + aero, starting legacy | open | on |
| A17 | 8 | 2, 3, 4, 6, 8, 2, 4, 8 | 2 | 120 | 150 | legacy | Torsen | off |
| A18 | 8 | all 8 | 1 | 30 | 20000 | legacy | limited-slip | on |
| A19 | 1 | 4 | 1 | 120 | 1300 | legacy, low friction | open | on |
| A20 | 1 | 4 | 2 | 120 | 1300 | auto, high friction | open | off |
| A21 | 1 | 4 | 2 | 120 | 1300 | auto, sandy loam | open | on |
| A22 | 2 | 4, 4 | 3 | 60 | 1300 | legacy, dry sand | limited-slip | off |
| A23 | 4 | all 4 | 4 | 240 | 1300 | alternate auto + aero / legacy, starting auto | open | on |

**48 world runs** serially across both precisions. A19 scales tire `pDx1` and `pDy1` by 0.01; A20 scales both by 2.0. If a two- or three-wheel vehicle tips in the baseline, retain that case and require the same hashes and finite state. Two- and three-wheel cases are exempt only from an uprightness requirement; no other sweep case may produce nonfinite state.

### T — transitions and invalid inputs
Include these in the corresponding per-precision tests:
- **T1, S83-3:** one four-wheel car; run 60 warmup + 60 measured steps as legacy; outside measurement attach automatic drivetrain; 60 rewarmup + 60 measured; enable aero outside measurement; 60 + 60; detach drivetrain outside measurement; 60 + 60. Then apply abrupt handbrake 1.0 and continue measuring 60 steps without rewarmup.
- **T2, S83-7:** for each initial speed {0, 0.01, 0.49, 0.5, 0.51, 2.49, 2.5, 2.51} m/s and both legacy and automatic drive, settle a four-wheel car for 60 steps, set chassis linear velocity outside measurement, and measure 30 steps with brake 0.1 and steer 0.02. All 30 steps require zero allocations; record and compare final hashes. **16 runs per precision.**
- **T3, S83-7:** invalid controls ∈ {NaN, +Inf, −Inf} × fields {throttle, brake, handbrake, steerAngle} × policies {`npStrict`, `npSkipReported`} × {legacy, automatic}. **48 runs per precision.** Warm up 60 steps, save a snapshot, set the invalid control and call `tryStep`. Require the diagnostic success/failure, phase and fault, plus the resulting world hash, to match the recorded pre-change fixture. Restore the snapshot, set valid controls, run 60 declared rewarmup steps and measure 60 zero-allocation steps. Invalid control injection itself is outside measurement. Do not add `npLegacyOff` cases, which intentionally disable these checks.

### B — benchmark subprocess matrix
The default test compiles `tests/slice83_alloc_probe.nim` twice into a unique temporary directory, with and without `nimAllocStats`, serially, and removes the directory afterward. The probe imports the shared parser and evaluator. During the build, additionally run B1–B3 against the actual compiled benchmark binary and record results.

| ID | Input | Expected exit |
|---|---|---:|
| B1 | Valid instrumented zero-allocation vehicle selection; also valid `--scene=ci` manifest expansion | 0 |
| B2 | Unknown scene; empty scene; `--scene=vehicle_world,`; duplicate selector in list; `--scene=all,vehicle_world` | 2 |
| B3 | `--prec=bad`; unknown option; `--frames=0`; `--frames=-1`; `--frames=2x`; numeric overflow; `--warmup=-1`; `--warmup=10` for vehicles; `--threads=0`; `--threads=257`; empty `--csv=`; duplicate option | 2 |
| B4 | Synthetic missing record; duplicate record; unexpected record; no records; empty or malformed manifest | 2 |
| B5 | Uninstrumented binary; required record marked unmeasured; record with zero measured steps; invalid audit | 2 |
| B6 | One record with 1 allocation and 1 deallocation among otherwise zero records; one deallocation-only record | 1 |
| B7 | Hash mismatch with zero allocations | 1 |
| B8 | Allocation violation plus missing record | 2 |
| B9 | Wave-2 max-per-iteration 340; wave-2 341; non-wave-2 record with 340 | 0; 1; 1 |
| B10 | Allowlisted timing-only record unmeasured | 0 |
| B11 | Diagnostic report-only with allocation violation; same with missing record; report-only combined with require-zero-alloc | 0 with warning; 2; 2 |
| B12 | Actual baseline benchmark rebuilt with the new gate against the original tire widget, or actual new benchmark with a temporary planted allocation in an isolated copy | 1; record during build |

For B2–B3 through the actual benchmark, require zero emitted benchmark records.

## 8. Proof-of-viability scene
`examples/vehicle_alloc_convoy.nim`: **six vehicles, 90 simulated seconds, 120 Hz, 2 substeps = 10,800 world steps and 21,600 substeps per run**. Steps 1–120 (0–1 s) are warmup; steps 121–10,800 (**10,680**) are measured.

World: Y up, travel +X, gravity −9.81 m/s², normal sleeping enabled with default sleep settings. Heightfield: 1301 × 17 samples, cells 1 m in X and 4 m in Z, origin (−20, 0, −32).
- Lanes: `z_i = (i − 2.5) × 10` m, i = 0…5.
- Cars 0–3: automatic drivetrains and aero drag (CdA 0.8 m², density 1.225 kg/m³), masses 1300, 1500, 1200 and 2600 kg.
- Cars 4–5: legacy drive, masses 1400 and 1600 kg.
- For `s = mass/1300`: spring 28000s, damping 3500s, anti-roll 12000, wheel width 0.22s, engine torque 150s, clutch capacity 300s, legacy drive torque limit 4000s, brake torque limit 4500s. Initial chassis height `1.02 − mass*9.81/(4*28000*s)`.
- Automatic thresholds: shift up 3200 rpm, shift down 1600 rpm. Other drivetrain settings remain the hatchback preset.

Course:
| X range (m) | Geometry |
|---|---|
| −20 to 267 | Flat start |
| 267–273, 287–293 | Two raised-cosine bumps centered at 270 and 290; height `0.02*(1+cos(π*(x−c)/3))` m, peak 0.04 m |
| 320–380 | Static soil box across z ∈ [−31, 31], top y = 0.01 m, registered with `sandyLoamSoil` |
| 405–515 initially | Shared kinematic platform across all lanes, center (460, −0.48, 0), half-extents (55, 0.5, 31), velocity +0.05 m/s in X. Terrain beneath drops linearly from y=0 at x=412 to y=−3 at x=413, remains −3 through x=518, and returns to y=0 at x=519 |
| 540–548, 548–552 | Crest: linear rise from 0 to 0.50 m, then linear fall to 0 |
| 660–780 | 8 % climb, ending at 9.6 m |
| 780–800 | Smooth hilltop: `u=x−780`, `y=9.6+0.08u−0.004u²` |
| 800–920 | 8 % descent |
| 920–1280 | Flat run-out |

Controls, evaluated at time before each step:
- Reference trajectory: stationary until 1 s; from 1 to 5 s, `u=t−1`, speed `3.5u`, position `1.75u²`; from 5 to 70 s, speed 14 m/s and position `28+14(t−5)`.
- 0–1 s: brake 1, zero steering.
- 1–70 s: tracking error `e = v_ref − v_x + 0.35(x_ref − x)`; feed-forward `0.04 + 0.0022*v_x²/4`, plus 0.35 while 660 ≤ x < 790. Command = feed-forward + 0.35e + integral. If command is strictly between 0 and 1, integrate `0.08*e/120`, clamped to [−0.2, 0.5]. Throttle = clamp(command, 0, 1); brake = clamp(−0.3*command, 0, 0.5) when command < −0.1.
- On the descent, 800 ≤ x < 920: throttle 0; service brake only above 16 m/s, `brake=clamp(0.1*(v_x−16),0,0.5)`.
- Weaving: from 8 to 20 s, target lane offset `0.6*sin(2π(t−8)/12)`. Steering = clamp(`0.06*(z−z_target)+0.8*forward.z`, −0.12, 0.12).
- 70–82 s: brake 1 and retain previous steering.
- 82–82.5 s: throttle 0.25, brake 0, retain steering.
- 82.5–90 s: brake 1, throttle 0, retain steering.
- After each step, set platform position to `(460+0.05*t_after, −0.48, 0)` outside the physics measurement, inside the control measurement.

Approximate timeline observed in the prototype: flat launch and weaving 0–20 s; bumps, soil, platform and crest 20–50 s; climb and descent 50–70 s; stopping, sleeping and waking 70–90 s.

**Frozen run matrix, 16 full runs:**
| Memory manager | Precision | Execution |
|---|---|---|
| ARC | f32 and f64 | serial `step()`; `stepParallel()` with 1, 4 and 8 workers; independent serial rerun |
| ORC | f32 and f64 | serial `step()`; `stepParallel()` with 4 workers; independent serial rerun |

Acceptance for every run:
- Exactly 10,800 steps; **0** nonfinite samples.
- **0 allocations and 0 deallocations on every measured step**, and 0/0 for post-warmup control and platform updates.
- Every car: absolute pitch **< 30°**, absolute roll **< 30°**, lateral deviation from its lane **< 3 m**.
- Every car finishes with x **> 920 m** and final speed **< 0.01 m/s**.
- Every car records ≥ 1 step of each: soil contact, platform contact, at least one wheel airborne, crest unloading (total normal load < half the car's weight between x=535 and 575), climb, and descent with zero throttle.
- Each automatic car makes ≥ **2** upshifts.
- Both legacy cars are asleep at 82 s and wake during the 82–82.5 s throttle pulse.
- Platform final x = **464.5 m ± 0.001 m**.
- All **18** checkpoints (every 600 steps, including the end) and the stream hash are **bit-identical** across the 8 runs of the same precision and equal to the pre-change reference. Do not require f32 and f64 to equal each other.

Record in the build note: precision, memory manager, worker mode, warmup and measured allocation/deallocation totals, number of violating steps, first violating step, maximum allocations per step, control-update counts, all 18 hashes or a reproducible path to them, stream and final hashes; per car, positions at 20/50/70/90 s, maximum speed, pitch, roll and lateral deviation, soil sinkage, all coverage counters, upshifts, sleep/wake transitions and final speed; platform displacement. Timing is informational: three alternating uninstrumented baseline/final serial runs per precision, reporting median and p99 step time. Timing does not affect pass/fail.

## 9. Order of work
1. Create the convoy example from the committed prototype and write the initial test fixtures. Before changing the tire widget, record K, A, T, invalid-input, smoke and full convoy references on the current main source into `tests/fixtures/slice83_reference.tsv`. Save an uninstrumented baseline benchmark binary outside the repository if timing comparison is desired.
2. Implement the tire fix and widget tests; validate and check in tire widget 1.1.1 serially with `--no-publish`. Confirm vehicle benchmark hashes and zero allocations quickly before broader work.
3. Implement bench-stats audit API and widget tests; validate and check in bench-stats **1.1.0**.
4. Copy the manifest, implement the benchmark gate, aero scene and subsystem-step instrumentation; update the Nimble task and CI workflow.
5. Complete the consolidated ORC test and its subprocess probe; update test metadata.
6. Run targeted tests, the full convoy matrix, hill climb, full and CI allocation audits. If the tire fix exposes another allocation, record the trace; only a small fix within the same tire path is in scope. Otherwise stop and record a WIP rather than widening the slice.
7. Run the full suite through `/workspace/nim-physics-publish/publish.sh run-locked -- nimble test`, followed by `nimble bench` and `nimble verify_pkg`. Do not run widget validation concurrently.
8. Update vault notes, INDEX, ARCHITECTURE and OPEN_QUESTIONS; close OQ-S82-8 only if the tire fix and gates pass. Commit locally on main after all landing gates pass.

If time runs out or a landing gate fails, commit recoverable WIP to `slice83-wip` with a vault note listing completed and failing gates, following the previous build convention. Do not push.

## 10. Deferred work
| Priority | Open question | Deferred item |
|---|---|---|
| P1 | **OQ-S83-6** | Remove 340 allocations per wave-2 checkpoint save/restore, mainly fracture encoding/decoding; split combined checkpoint measurements if useful. Slice 83 only enforces the 340 ratchet. |
| P1 | **OQ-S83-5** | Hidden reallocations missed by `nimAllocStats`; supplemental Linux realloc diagnostic and cloth CCD, granular and CFD-DEM coverage (former S83-13). |
| P1 | **OQ-S83-8** | Reduce allocations during actual fracture events: previously 2,479 in the anchored wall and 1,614 in falling glass; add a topology-event benchmark. |
| P2 | **OQ-S83-9** | Investigate and eliminate delayed growth during granular hopper and hydroelastic grasp warmups (allocations at steps 14 and 29); define longer-run guarantees. |
| P2 | **OQ-S83-7** | Migrate the 41 legacy tests whose allocation checks are not enabled, by whole compile groups; add a repository-wide inventory guard. Slice 83 restores the Slice 50 vehicle check only. |
| P3 | **OQ-S83-10** | Companion 30 s mixed-physics viability scene proposed in Note 332, and expansion of the CI subset to heavy scenes. |
| existing | **OQ-S82-9, OQ-S82-10** | Cartograph validation race and paused aero check-in remain unchanged; this slice serializes validation and leaves aero untouched. |
