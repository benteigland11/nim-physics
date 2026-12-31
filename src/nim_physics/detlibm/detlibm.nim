## Deterministic float64 elementary functions (Build Slice 79, Notes 313-316).
##
## glibc picks FMA or non-FMA builds of exp/log/pow/sin/cos/atan/... per CPU (ifunc) and changes them
## between versions, so float64 results (and stored world hashes) differ between machines. This module
## compiles a curated, unmodified subset of OpenLibm v0.8.5 (FreeBSD msun / Sun fdlibm; see
## LICENSE.openlibm.md and the notice in each file) into every binary that imports the engine. The object
## definitions take precedence over the shared libm, so every std/math float64 call in src/ and cg/ uses
## the same IEEE basic-operation code on every machine. float32 functions stay on the platform libm.
## Opt out (comparisons only) with -d:nimPhysicsSystemLibm.
import std/os

const detLibmEnabled* = not defined(nimPhysicsSystemLibm)

func detLibmVersion*(): string =
  ## Identifies the vendored float64 libm (or the opt-out) for reports and snapshots of test runs.
  when detLibmEnabled: "openlibm-0.8.5-curated30" else: "system-libm"

when detLibmEnabled:
  const cdir = currentSourcePath.parentDir / "c"
  const cflags = "-O2 -ffp-contract=off -fno-builtin -std=c99 -I" & cdir & " -I" & cdir / "include"
  {.compile(cdir / "e_exp.c", cflags).}
  {.compile(cdir / "e_log.c", cflags).}
  {.compile(cdir / "e_log10.c", cflags).}
  {.compile(cdir / "e_log2.c", cflags).}
  {.compile(cdir / "e_pow.c", cflags).}
  {.compile(cdir / "e_atan2.c", cflags).}
  {.compile(cdir / "s_atan.c", cflags).}
  {.compile(cdir / "e_acos.c", cflags).}
  {.compile(cdir / "e_asin.c", cflags).}
  {.compile(cdir / "s_sin.c", cflags).}
  {.compile(cdir / "s_cos.c", cflags).}
  {.compile(cdir / "s_tan.c", cflags).}
  {.compile(cdir / "k_sin.c", cflags).}
  {.compile(cdir / "k_cos.c", cflags).}
  {.compile(cdir / "k_tan.c", cflags).}
  {.compile(cdir / "e_rem_pio2.c", cflags).}
  {.compile(cdir / "k_rem_pio2.c", cflags).}
  {.compile(cdir / "s_tanh.c", cflags).}
  {.compile(cdir / "e_sinh.c", cflags).}
  {.compile(cdir / "e_cosh.c", cflags).}
  {.compile(cdir / "s_expm1.c", cflags).}
  {.compile(cdir / "s_log1p.c", cflags).}
  {.compile(cdir / "s_erf.c", cflags).}
  {.compile(cdir / "s_cbrt.c", cflags).}
  {.compile(cdir / "e_hypot.c", cflags).}
  {.compile(cdir / "k_exp.c", cflags).}
  {.compile(cdir / "s_sincos.c", cflags).}
  {.compile(cdir / "s_asinh.c", cflags).}
  {.compile(cdir / "e_atanh.c", cflags).}
  {.compile(cdir / "e_acosh.c", cflags).}
