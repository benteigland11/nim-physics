# Note 314 — Slice 79 probes: deterministic float64 libm by symbol interposition (Cycle 313, Slot 1, Odd Hardening Track)

Follows Note 313. Goal: test Option 1 (vendored fdlibm-family libm that overrides glibc's float64 functions in our binaries) for bit-invariance, accuracy and speed before the spec freeze.

## Setup (scratch, outside the repo)
- OpenLibm v0.8.5 (JuliaMath; FreeBSD msun / Sun fdlibm lineage) downloaded to `/workspace/s79-probe/openlibm-0.8.5`. The box has no `make`, so each `src/*.c` was compiled with `gcc -O2 -fPIC -ffp-contract=off -fno-builtin -std=c99 -I. -Iinclude -Isrc -Iamd64 -Ild80`: 219 files compiled, 20 did not (mostly float32/long double: s_sinf, s_cosf, s_tanf, s_sincosf, lgamma, jn, complex). This matches the CI constraint that the build cannot rely on `make` either.
- **Linking the whole archive fails** (duplicate complex symbols, e.g. ccos/csin/cabs). **A curated float64 archive works:** e_exp, e_log, e_log10, e_log2, e_pow, e_atan2, s_atan, e_acos, e_asin, s_sin, s_cos, s_tan, k_sin, k_cos, k_tan, e_rem_pio2, k_rem_pio2, s_tanh, e_sinh, e_cosh, s_expm1, s_log1p, s_erf, s_cbrt, e_hypot, k_exp, s_sincos, s_asinh, e_atanh, e_acosh. Linked with `-Wl,--whole-archive libdet64.a -Wl,--no-whole-archive`.
- A plain `--passL:libdet64.a` (no whole-archive) did **not** interpose: the binary still imported exp, pow and sin from glibc, because Nim's link order puts `-lm` first. The build must link object files directly (Nim `{.compile.}` does this) or use whole-archive.

## Measured
1. **Probe A (Note 313's 17-function digest) with det libm:** float64 output is identical with glibc's default selection and under `GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F,-AVX`. float32 still comes from glibc and matches it.
2. **Hidden libm calls found:** the first end-to-end try still varied (rod, ocean, vehicle, combined) because gcc fuses sin+cos into **`sincos`**, and the engine also calls **`asinh`**. Both were still coming from glibc. After adding s_sincos, s_asinh, e_atanh and e_acosh, the remaining glibc math imports are fabs, floor, ceil, round, scalbn, sqrt, creal and cimag. Their results are fully specified by IEEE 754, so they are deterministic everywhere. **Lesson for the build:** gate on `nm -D` showing no non-exact libm import in test binaries.
3. **End to end: `test_slice68_two_way_coupling` S68-8** compiled directly with det libm. Digests are **identical** with and without the tunable (all 6 printed golden mismatches, mpm, rod, ocean, aero, vehicle and combined, are the same bits in both runs). 5/5 serial and parallel scenes remain bit-identical. 14/20 stored golden digests still match; the other 6 differ only because the reference math changed, so those references will need regenerating, with the reason recorded.
4. **Accuracy against mpmath at 200 bits** (3,000 inputs per function; `vault/prototypes/s79_ulp_dump.nim` and `s79_ulp_check.py`): max ULP, glibc then det.
   - sin 0.503 / 0.697; cos 0.505 / 0.705; tan 0.518 / 0.708; exp 0.501 / 0.784; log 0.500 / 0.569; pow(x, 1.7) 0.501 / 0.748; atan 0.501 / 0.705; atan2 0.500 / 0.960; tanh 1.973 / 1.973; sinh 1.468 / 1.468; cosh 0.980 / 1.173; acos 0.501 / 0.753; erf 0.761 / 0.735; cbrt 2.626 / 0.647; hypot 0.513 / 0.827; log10 0.730 / 0.503.
   - **All under 2 ULP.** glibc is closer to correctly rounded for exp, log and pow; det is better for cbrt and log10.
5. **Speed** (ns per call, glibc → det, same inputs, `-d:release`): sin 8.9 → 16.1; cos 10.9 → 16.6; tan 9.6 → 14.8; exp 4.7 → 8.7; log 5.0 → 9.7; **pow 11.6 → 54.6**; atan 6.2 → 10.8; atan2 18.7 → 19.4; tanh 14.9 → 21.5; sinh 15.1 → 19.0; cosh 6.0 → 10.6; acos 7.7 → 7.2; erf 12.4 → 19.9; cbrt 12.4 → 7.3; hypot 5.7 → 12.2; log10 8.7 → 12.5. Typically 1.5–2× slower; pow 4.7× slower. Whole-scene cost is unmeasured and must go into the bench gate.

## Decision input for the spec freeze (cycle 314)
- **Option 1 works** on Linux/ELF with no call-site changes and is invariant across glibc code paths. Recommend it as the Slice 79 default for float64.
- **Ship it portably:** vendor the curated C files plus the msun license notices under `src/nim_physics/detlibm/`. Have `determinism.nim` (imported by every engine path) compile them with `{.compile: ..., "-ffp-contract=off -fno-builtin".}`, so they are linked as objects, which also works for `nimble install` consumers. Open: confirm macOS and MinGW resolve calls to the local definitions (static linker prefers object definitions; unverified there; OQ-S79-3).
- **Keep float32 on glibc for now** (identical across paths and CI); a gate catches drift. Optional `-d:nimPhysicsSystemLibm` to opt out.
- **pow cost:** consider routing the engine's integer and simple exponents (`pow(x, 2.0)`, `^`) to multiplications in hot kernels later. Measure first.
- **Cartograph:** still no widget covers this. Extract the vendored libm plus probe and ULP tests as **universal-det-libm-nim** in the build. Widgets that call std/math directly get the det functions automatically when linked into the engine.

## Proposed gates (finalise next wake)
- S79-1 probe digests identical under both tunable settings.
- S79-2 the three CI-failing files pass with default and tunable.
- S79-3 `nm -D` on every test binary shows no non-exact libm import.
- S79-4 max ULP ≤ 2 on the probe set vs mpmath.
- S79-5 references regenerated only for the scenes the libm change moved, listed with old and new digests, f32 references unchanged.
- S79-6 full suite green under both tunable settings.
- S79-7 `nimble bench` deltas reported.
- S79-8 `verify_pkg` and `nimble install` green.
- CI result on `main` is pending until seen.
