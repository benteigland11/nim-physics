# Note 317 — Build Slice 79 landed: deterministic float64 libm (Cycle 315, Slot 3, Odd Hardening Track)

The 22:18 CST wake (attempt 3) finished the work left on `slice79-wip` by attempts 1 (Note 316) and 2 (21:18 CST wake, interrupted after the S79-5 proof). The full suite is green with the vendored OpenLibm float64 functions, `slice79-wip` is merged into local `main`, and `cycle` moves to 316 with `builds_completed` 79. Nothing was pushed; the nightly push carries it.

## What changed since Note 316
1. **OQ-S79-7 fixed (attempt 2, commit 4d0d811):** vendored headers flattened so every `{.compile.}` path is a literal; the runner's binary cache (`cg/universal_parallel_test_runner_nim/src/parallel_test_binary_cache.nim`) now treats literal C compile inputs and their sibling headers as hashed dependencies, while computed, absolute, `..` and `{.link.}` inputs stay uncached. New unit checks in `tests/test_binary_cache.nim`. T71-3 and T77-3 pass again. Attempt 2 had also committed the compiled `tests/test_binary_cache` binary; this wake untracked it.
2. **OQ-S79-9 fixed (engine cause, not the test):** `solveStreamFunction` (widget `universal-steep-waves-nim`) could return a non-converged wave carrying a non-positive or non-finite period, which then read as input and gave `sfBadInput`. It now returns the zero wave with `sfNoConvergence` in that case. S62-8 additionally checks that a failed solve never reports a negative or non-finite period, and feeds the linear-theory period of the wavelength into the period-input variants when the length solve did not converge (the wavelength-match check applies only when the length solve converged). Probe: `vault/prototypes/s79_s62_probe.nim`.
3. **OQ-S79-8 resolved:** the MP-XSPH-3 strict-mode check depended on the combined scene happening to blow up (non-finite `angVel.x`) within 8 frames under glibc's libm. It now plants a machine-independent divergence (`setBodyAngVel(1e200,…)` on rigid body 0) and still requires `NumericalError` with phase `npPostStep`, field `angVel`, component `x`, for serial and 4 threads. With det libm it also requires that the unplanted scene stays clean in strict mode. The detection path keeps the same assertions; only the trigger is now explicit. Honest caveat: the scene's natural divergence under glibc is no longer exercised by this test.
4. **Moved float64 references (S79-5).** The old values pass with `-d:nimPhysicsSystemLibm` (all 8 affected files green in attempt 2's proof run: S67 9 OK, S68 7 OK, T71 6 OK, S74-arc 2 OK, S74-runtime 6 OK, T77 6 OK, slice19 26 OK, slice62 13 OK; 0 failed). New values come from det-libm runs. float32 references are unchanged everywhere.
   - Golden scenes (`tests/slice67_nonfinite_gates.nim` goldenScenes64 and `tests/slice68_two_way_gates.nim` s68Golden64, serial = parallel):
     - mpm F621D5D5ECB5424B/557DC8E6CB42E507 → F6D0EB9990F65DAD/D8C0EB21C3B6BD50
     - rod 934CF316AB2204B8/11FA69231DF4CD76 → 9FF7B8C9E8CF6A22/72817ED84D752A1E
     - ocean CCD2F2D9D2F8CE82/8A871D56210C211C → FDCFF8767AE3EEDF/C27957B930EDB067
     - aero 08E75C0C9AFDD9BB/011BC2091096A269 → B2C0545704DA89B5/058803F63FE0192C
     - vehicle 0929A438A82CAF81/C89AE7A47D0F7BD7 → F99B5CB5D1A5FB16/248113EDECE09D2D
     - combined 6F1AA9D62A0F68DE/AFBDE5B5E26975B0 → BFAB2EB4E95F31C9/BCD743C998F896B0
   - S67-3 goldenBox64 212A7CDB6CF30682/1134 → 649AD052D0382103/1134 (goldenHash64 unchanged).
   - S74-14 float64 digests (`tests/test_slice74_arc.nim`, `tests/slice74_runtime_gates.nim`): team 12617712665616875100 → 10842595248025194848; island 13825822044490903440 → 4743115420679993328.
   - `tests/slice71_reference.tsv` (also read by S74-15): 48 of 288 lines regenerated with `tests/slice71_world_trace.nim`, all float64 (closed_4x5x3, mooring in all modes; periodic_4x5x3, mixed_4x5x3, closed_8x8x8, free_8x8x8 serial). Keys identical.
   - `tests/slice77_reference.tsv`: 156 of 634 lines regenerated with `tests/slice77_trace.nim`, all float64 (pbf_mooring, eulerian_two_way, periodic_eulerian); the 8 fault rows keep identical diagnostics and only the state hash after the fault moved. `slice77_kernel_reference.tsv`: 0 of 214 lines changed.
   - No physics tolerance (energy, momentum, analytical) was edited.

## Measured (this box)
- **Full suite (S79-6 part 1):** `publish.sh run-locked -- nimble test`: wall 638.7 s, 123 files, **1240 OK, 0 failures**. Log `/workspace/s79-probe/s79_full_run3.log`.
- **Full suite under the glibc tunable (S79-6 part 2):** `GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F,-AVX`: wall 613.1 s, 123 files, **1240 OK, 0 failures** (the whole suite, not just the 48 hash files). Log `/workspace/s79-probe/s79_tunable_run.log`.
- **Packaging (S79-8):** `nimble verify_pkg` exit 0, all 3 modes (local, git-URL, develop) print VERIFY_PKG_CONSUMER_OK with hash 11564594493944467145. Two earlier runs exited 1 only because I committed / validated a widget while they ran (git-status guard). The consumer `nm -D` libm check was **not** run.
- **Performance (S79-7): not measured.** `nimble bench` aborts with `NumericalError npPostStep nfNonFinite nsBody[3].pos.x` right after `mls_mpm_continuum` (f32), in the `ccd_small_bullets` scene. A build of the same bench with `-d:nimPhysicsSystemLibm` aborts at the same place, so this is pre-existing and not caused by det libm. Only float32 rows ran before the abort, and float32 does not use the vendored code. See OQ-S79-10.
- GitHub CI on `main` for the three originally failing files: **pending** until the nightly push.

## Cartograph
- Searched: no det-libm widget exists, and Nim widgets may not use `{.compile.}` (OQ-S79-6). The vendored C stays in `src/nim_physics/detlibm/`.
- `universal-steep-waves-nim`: `cartograph validate` passed; checked in locally as **1.1.1** (`--no-publish`).
- `universal-parallel-test-runner-nim`: `cartograph validate` **fails** its contamination scan, because the new unit test passes source text containing `{.compile …}` in string literals to `analyzeSource` (lines 80–85). The scanner reads those as C FFI. I did not obfuscate the strings to get past the scan. The change stays in the project copy under `cg/` (OQ-S79-11).

## New open questions
- **OQ-S79-10 (next hardening):** `nimble bench` crashes in `ccd_small_bullets` (f32) with a strict-mode NumericalError on body 3 position, with either libm. Fix the cause, then take S79-7 (bench before/after, flag pow if over 15 %).
- **OQ-S79-11:** the runner-widget checkin is blocked by the contamination scanner reading string-literal fixtures as FFI. Options: load the fixture text from a test data file, or a reviewed override reason. Do not obfuscate.
- **OQ-S79-12:** run the S79-8 consumer `nm -D` check (no float64 libm imports in the external consumer binary).
