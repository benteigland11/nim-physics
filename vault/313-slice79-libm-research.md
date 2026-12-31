# Note 313 — Slice 79 research: why float64 hashes differ on GitHub CI (Cycle 312, Slot 0, Odd Hardening Track)

Question (OQ-S79-1): `test_slice67_nonfinite_validation` S67-9, `test_slice68_two_way_coupling` S68-8 and `test_slice71_test_throughput` T71-1/T71-2 pass here and fail on GitHub's runner. Only float64 digests differ.

## Evidence gathered this wake
1. **CI log, run 52809874601, job 163468575198** (fetched through the GitHub API):
   - Runner image `ubuntu-26.04`, version 20261214.36.1. Nim 2.4.4 from `jiro4989/setup-nim-action@v2`. `ci.yml` runs plain `nimble test` on `ubuntu-latest`.
   - Mismatches: S67-9 `vehicle` and `combined` (serial = parallel on CI, so threading is not the cause); S68-8 `mpm`, `vehicle` and `combined`, with the same CI digests as S67-9 for `vehicle` and `combined`; T71 float64 `mooring` traces (parallel4 and try). No float32 mismatches.
2. **Toolchains.** This box: Debian glibc 2.41-12+deb13u6, gcc 14.2.0, Intel Xeon with FMA, AVX2 and AVX-512F. Ubuntu 26.04 ("resolute") ships glibc 2.43 (Launchpad lists 2.43-2ubuntu2.x).
3. **glibc picks a code path per CPU.** glibc's `sysdeps/x86_64/fpu/multiarch` contains FMA builds of exp, log, pow, sin, cos, sincos, tan, atan, asin/acos, sinh, cosh, tanh and atanh (`e_exp-fma.c`, `s_sin-fma.c`, ...). At load time an ifunc chooses one of them from the CPU's features. Source: sourceware glibc git tree, `sysdeps/x86_64/fpu/multiarch`.
4. **Probe A, measured here** (`vault/prototypes/s79_libm_probe.nim`): 200,000 fixed pseudo-random inputs per function, outputs hashed, with glibc's default selection vs `GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F,-AVX`.
   - **float64 bits differ** for sin, cos, exp, ln, pow, arctan, arctan2, tanh, sinh, cosh, arccos, erf and log10. Turning off `-FMA` alone is enough to change them.
   - **float64 identical:** tan, cbrt, hypot, sqrt.
   - **float32 identical for all 17 functions.** This matches CI, where only float64 failed.
5. **Probe B, measured here:** `test_slice68_two_way_coupling` S68-8 on this one machine. Default: 20/20 golden digests, OK. Under the same tunable: **15/20**, FAILED (rod, ocean, aero, vehicle, combined). Serial and parallel stay bit-identical to each other in both runs.

## Conclusion
The root cause is confirmed as a class, not yet per scene. The float64 references depend on which libm implementation runs. That changes with the CPU's features (ifunc) on a single machine, and almost certainly with the glibc version (2.41 here, 2.43 on CI). The failing scenes differ between CI (mpm, vehicle, combined, mooring) and the local no-FMA run (rod, ocean, aero, vehicle, combined). That fits "different libm" rather than one buggy kernel. The engine's `-ffp-contract=off` (Note 007) pins only our own arithmetic, not libm's.

So the earlier hypothesis is now partly verified: libm rounding is the mechanism. Which glibc 2.43 functions differ from 2.41 is still unmeasured, because the box has no Docker. It is not needed for the fix.

## Fix direction for Build Slice 79 (to probe in cycle 313)
Make the engine produce the same float64 bits everywhere by owning its transcendental functions. Changing references to CI's values would just move the problem to another machine.
- **Option 1 — vendored deterministic libm, linked by symbol interposition.** Compile MIT/BSD fdlibm-family C sources (musl or OpenLibm style: basic operations and sqrt only, no FMA, built with `-ffp-contract=off`) into every binary through `{.compile.}`. They define `exp`, `sin`, ... so ELF interposition sends every `std/math` call in `src/` and `cg/` to them, with no call-site changes. Risks: gcc builtins and constant folding (gcc folds constants with MPFR, which is correctly rounded and therefore deterministic), symbol clashes with `-static`, and macOS/Windows linkers, where interposition differs.
- **Option 2 — explicit `det_math` Nim module** (`detSin` and so on, in pure Nim or ported from CORE-MATH, which is MIT and correctly rounded) plus `import std/math except ...` in every file that uses them. That is about 1,000 call sites across `src/` and `cg/`. Explicit and portable, but invasive.
- **Option 3 — CORE-MATH correctly rounded binary64.** Any correct implementation gives the same bits, so references would survive later glibc moves to CORE-MATH. But the code relies on FMA and 128-bit integers, and binary64 coverage is still partial (several functions are "glibc patch" only).
- Keep float32 on libm for now; it is identical across code paths here and on CI. Cover it with a gate so a future change is caught.

## Test plan seed (S79 gates, to finalise in cycle 314)
- **S79-1:** the libm probe's float64 digests are identical with the default and the `-AVX2,-FMA,-AVX512F,-AVX` tunable, for every routed function.
- **S79-2:** the three files pass with the default and under the tunable on this box (a local stand-in for "another libm").
- **S79-3:** accuracy of the routed functions against an independent high-precision reference (≤ 1 ULP; report the maximum). Check Python `mpmath` or `decimal` availability.
- **S79-4:** references updated only where the math changed, with the reason recorded, in f32 and f64. Full suite green. Next CI run on `main` green for these files (pending until seen).
- **S79-5:** performance — `nimble bench` deltas reported.

## Cartograph
`.cartograph/` is linked. I searched `.cartograph/library` (universal, modeling) and the departments (modeling, woodworking) for deterministic libm, transcendental or correctly rounded widgets: none. `universal-fp-state-hash-nim` covers hashing only. Candidate new widget: **universal-det-libm-nim** (deterministic float64 elementary functions plus the probe as its test), if Option 1 or 2 is chosen.

## Also noted
`test_slice43_ccd_and_scaling` SCALE-2 (timing-sensitive on CI) is still open; not touched this wake.
