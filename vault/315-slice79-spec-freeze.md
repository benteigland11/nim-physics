# Note 315 — Build Slice 79 SPEC FREEZE: deterministic float64 libm (Cycle 314, Slot 2, Odd Hardening Track)

Inputs: Notes 313 (cause) and 314 (probes). Goal: fix OQ-S79-1 by making float64 results identical across libm implementations, then pass the three CI-failing files here, under a second libm path, and on GitHub CI.

## Verified this wake (prototype in /tmp/detproto, measured)
- A Nim module that `{.compile.}`s the 30 curated OpenLibm C files, with flags `-O2 -ffp-contract=off -fno-builtin -std=c99 -I<c> -I<c>/include`, links them as objects. The probe binary no longer imports any float64 transcendental function from glibc; only the float32 ones (sinf, expf, ...) remain. Its digests are identical under the default and `GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F,-AVX`, and byte-identical to the Note 314 whole-archive build.
- Vendored size: 280 KB. The 30 `.c` files plus headers: amd64_fpmath.h, cdefs-compat.h, fpmath.h, k_log.h, math_private.h, math_private_openbsd.h, types-compat.h, include/openlibm_{complex,defs,math}.h, and amd64/*.h.
- Packaging: `nim_physics.nimble` already has `installDirs = @["nim_physics", "cg"]`, so anything under `src/nim_physics/` installs, including C sources.
- Reference exposure: 48 test files or reference tables contain stored hash literals (16-hex, 16/16-hex, 0x…'u64 or 64-hex). Any float64 one that depends on a transcendental may move.

## Module spec
- **`src/nim_physics/detlibm/`**
  - `c/` holds the 30 files listed in Note 314 plus the headers, each with its original Sun/FreeBSD notice.
  - `LICENSE.openlibm.md` is copied from OpenLibm v0.8.5.
  - `detlibm.nim` holds the `{.compile.}` pragmas (paths from `currentSourcePath`), `const detLibmEnabled* = not defined(nimPhysicsSystemLibm)`, and `proc detLibmVersion*(): string = "openlibm-0.8.5-curated30"`.
- **`src/nim_physics/determinism.nim`** does `import ./detlibm/detlibm` and re-exports `detLibmEnabled` and `detLibmVersion`. It is already imported by world, vehicle, mooring, mls_mpm, articulation, fields, fluid, soft and fracture (18 files), and by `nim_physics.nim`. Also import it from any module that uses `std/math` transcendentals but not determinism, so a partial import still links the objects.
- **Opt-out:** `-d:nimPhysicsSystemLibm` skips the `{.compile.}` (same API, glibc math). It exists for comparisons and S79-5, not for normal use.
- **float32 is out of scope.** It stays on the platform libm (identical across paths and on CI today); S79-1 also hashes float32 so drift gets caught.
- **Cartograph:** create **universal-det-libm-nim** with `cartograph create`. Contents: vendored C, `detlibm` module, the Note 313 probe as a test (digests stored), and an example. Run `cartograph validate`, then `cartograph checkin --no-publish`, and do not override warnings. `src/nim_physics/detlibm/detlibm.nim` must then import the widget from `cg/` (no duplicate copy), keeping the path inside `installDirs`.

## Gates S79-1..9 (float32 and float64 where applicable)
| Gate | Requirement |
| --- | --- |
| S79-1 libm invariance | New test `tests/test_slice79_detlibm.nim`: 17-function digest (sin, cos, tan, exp, ln, pow, arctan, arctan2, tanh, sinh, cosh, arccos, erf, cbrt, hypot, log10, sqrt, plus sincos-pattern code and asinh) equals stored constants in f64. The same binary rerun as a child process under the tunable gives identical digests. f32 digests are stored too. |
| S79-2 accuracy | Stored dumps vs mpmath at 200 bits. Run `vault/prototypes/s79_ulp_check.py` in the build wake and record the results. In-test check: max error against a stored float128/hex reference table of 200 points per function ≤ 2 ULP. |
| S79-3 no hidden glibc math | Test runs `nm -D` (when available) on its own binary. No float64 imports among exp, log, log10, log2, pow, sin, cos, tan, sincos, atan, atan2, asin, acos, sinh, cosh, tanh, asinh, acosh, atanh, erf, erfc, expm1, log1p, cbrt or hypot. Allowed: fabs, floor, ceil, round, trunc, scalbn, sqrt, fmod, copysign, creal, cimag, and all float32 names. Skip with a reported reason when `nm` is missing. |
| S79-4 end to end through step() | S68-8, S67-9 and T71-1/2 pass in the default build and when the whole binary reruns under the tunable. Plus an adversarial sweep: the vehicle (Pacejka), mooring and mpm scenes at 3 time steps (1/60, 1/240, 1/1000) and 2 scales give bit-identical f64 world hashes with and without the tunable. |
| S79-5 reference changes only from libm | For each stored reference that changes, show the old value still passes with `-d:nimPhysicsSystemLibm` (default tunables) and the new value with det libm. List every changed reference (file, scene, old → new) in Note 316. Physics tolerance gates (energy, momentum, analytical) must pass unchanged, with no threshold edits. |
| S79-6 full suite, two libm paths | `publish.sh run-locked -- nimble test` green. Then the files that hold float64 reference hashes (the 48 found above) rerun under the tunable and are green. |
| S79-7 performance | `nimble bench` before and after (same quiet box). Report deltas. No gate, but anything over 15 % gets a recorded follow-up (OQ-S79-4, pow strength reduction). |
| S79-8 packaging | `nimble verify_pkg` (3 modes) green. The external consumer's binary also has no float64 libm imports (`nm -D`). |
| S79-9 CI | After the next push, the GitHub CI run on `main` is green for the three files. Until seen, report it as **pending**, never as passed. |

## Build order (cycle 315)
1. Merge `origin/main` (PR #1 tire fix, 2f7cf96) into local `main` first: it touches vehicle code and S68/S67 vehicle references. Run the vehicle tests.
2. Run `cartograph create universal-det-libm-nim`, vendor the files, validate, and install to `cg/`.
3. Wire up `detlibm` and `determinism`.
4. Write S79-1/2/3 tests.
5. Run the full suite and collect the moved references. Verify each with S79-5 before updating.
6. Run S79-4 under the tunable, S79-6 and S79-7.
7. Run `verify_pkg`.
8. Write Note 316; move to cycle 316 with builds_completed 79.

If time runs out: commit nothing broken. Steps 1–4 can land behind `-d:nimPhysicsDetLibm` (opt-in) only if the suite stays green with references unchanged. Record that as a partial slice.

## Risks and open questions
- **OQ-S79-3:** macOS and MinGW symbol resolution is unverified. Interposition through object definitions is expected to work under static link rules but has not been tested there.
- **OQ-S79-4:** pow is 4.7× slower per call.
- **OQ-S79-5 (new):** `-fno-builtin` must apply to the C files only; the engine's own C keeps builtins so gcc can still constant-fold (MPFR, correctly rounded and therefore deterministic).
- `test_slice43` SCALE-2 timing flake: not in this slice.
