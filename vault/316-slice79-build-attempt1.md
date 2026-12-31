# Note 316 — Build Slice 79 attempt 1: deterministic float64 libm, NOT landed (Cycle 315, Slot 3, Odd Hardening Track)

The 20:39 CST wake started the build. Its gates pass in isolation, but the full suite is not green, so nothing went onto `main` except the merge of `origin/main`. The work is saved on the local branch **`slice79-wip` (940abab)**, which is never pushed. `cycle` stays at 315, so the next wake is again a build wake and continues from that branch.

## Done
- **Merged `origin/main`** (PR #1 tire fix, 2f7cf96) into local `main` as 6e0d282. The merge was clean. `test_slice50_vehicle_dynamics` passed in the full run below (with det libm, on the WIP branch). The merge has not yet been verified on its own with the default libm; the next full suite on `main` does that.
- **Cartograph: no widget is possible in this form.** `cartograph create det-libm --language nim` scaffolded one, but Cartograph's Nim rules say *"No {.importc.} or {.compile.} pragmas — C FFI makes widgets platform-dependent and unvalidatable."* I removed the scaffold (it was never checked in). Getting a widget needs a pure-Nim port of the fdlibm functions (new OQ-S79-6). The vendored C therefore lives in `src/nim_physics/detlibm/`; that is not reuse of an existing widget.
- **On `slice79-wip`:**
  - `src/nim_physics/detlibm/`: 30 unmodified OpenLibm v0.8.5 C files plus headers and `LICENSE.openlibm.md`. `detlibm.nim` holds the `{.compile.}` pragmas, `detLibmEnabled` and `detLibmVersion`, with opt-out `-d:nimPhysicsSystemLibm`. It is imported from `math/scalar.nim`, so every engine binary links it.
  - `tests/test_slice79_detlibm.nim` with `.nims`, and `tests/slice79_ulp_ref.nim` (432 mpmath references, from `vault/prototypes/s79_gen_ulp_ref.py`, seed 79).

## Measured (WIP branch, this box)
- `test_slice79_detlibm`, all 4 OK in 2.7 s:
  - S79-1: 17/17 stored f64 probe digests match.
  - S79-2: max ULP distance to the correctly rounded value is ≤ 1 for all 18 functions checked (sin, cos, tan, exp, ln, pow, atan, atan2, tanh, sinh, cosh, acos, asin, erf, cbrt, hypot, log10, asinh).
  - S79-3: `nm -D` shows no float64 libm imports.
  - S79-4: 67/67 lines identical (48 world digests from 8 scenes × 3 time steps × f32/f64, through `tryStep` and `step`) when the binary reruns under `GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F,-AVX`.
- **Planted control:** the same test built with `-d:nimPhysicsSystemLibm` gives 1/17 probe digests, 19 float64 libm imports, and only **39/67** identical lines under the tunable. So S79-4 detects the libm problem it was written for.
- **Full `publish.sh run-locked -- nimble test`:** wall 1020.0 s, 123 files, **1226 OK, 8 failures**. Log kept at `/workspace/s79-probe/s79_full_run1.log`. Failures:
  1. **Stored float64 references moved, as expected:**
     - S67-9: 42/60 matched.
     - S68-8: vehicle, combined, mpm and others.
     - T71-2: mooring traces.
     - S74-14: ARC vs ORC reference digests.
     - S74-15: 96/144 traces; closed_4x5x3 and mooring.
     - T77-2: fault-sweep row 14, eulerian_two_way.
     These need the S79-5 proof (old value still passes with `-d:nimPhysicsSystemLibm`) before any update.
  2. **The test runner's binary cache rejects `{.compile.}`:** `cg/universal_parallel_test_runner_nim/src/parallel_test_binary_cache.nim:365` marks any file with a `compile` pragma "foreign pragma" and never caches it. That disables caching for every engine test and fails T71-3 (`calls(p) == beforeCalls`) and T77-3. Fix: treat `{.compile.}` C files, and the headers they include, as hashed dependencies (OQ-S79-7). This is a change to the widget, so it needs validate and checkin, both paused-safe.
  3. **Behaviour changes to investigate. These are not hash-only, so no reference edits:**
     - **slice19 MP-XSPH-3 (f64):** the strict-check run expected a `NumericalError` (non-finite `angVel.x` on body 0, post-step), and with det libm it is no longer raised. That test's expected blow-up appears to depend on a chaotic trajectory (OQ-S79-8).
     - **slice62 S62-8:** for the period-input and Stokes-current variants of a non-converged case, the solver returns `sfBadInput` instead of `sfNoConvergence` or `sfMultiCrest`. That likely means `w.period` from a failed length solve is not a valid input (OQ-S79-9).
- Not run yet: S79-6 (suite under the tunable), S79-7 (bench), S79-8 (`verify_pkg` with det libm).

## Next build wake (continue from `slice79-wip`)
1. Fix OQ-S79-7: make the runner cache hash `{.compile.}` C sources and the headers they include, in the widget plus the `tools/` copy it is imported from. Restores T71-3 and T77-3.
2. Diagnose OQ-S79-8 and OQ-S79-9 under both libms. Fix the cause (for example, the slice62 solver should report `sfNoConvergence` rather than pass on an invalid period). Never loosen the checks.
3. For each moved reference: show it still passes with `-d:nimPhysicsSystemLibm`, then regenerate under det libm. List old → new in this note's sequel.
4. Run the full suite, S79-6, S79-7 and S79-8, then merge `slice79-wip` into `main`, then move to cycle 316 with builds_completed 79.
