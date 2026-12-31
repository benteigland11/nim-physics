## Deterministic float64 elementary functions (Build Slice 79, Notes 313-316).
##
## glibc picks FMA or non-FMA builds of exp/log/pow/sin/cos/atan/... per CPU (ifunc) and changes them
## between versions, so float64 results (and stored world hashes) differ between machines. This module
## compiles a curated, unmodified subset of OpenLibm v0.8.5 (FreeBSD msun / Sun fdlibm; see
## LICENSE.openlibm.md and the notice in each file) into every binary that imports the engine. The object
## definitions take precedence over the shared libm, so every std/math float64 call in src/ and cg/ uses
## the same IEEE basic-operation code on every machine. float32 functions stay on the platform libm.
## Opt out (comparisons only) with -d:nimPhysicsSystemLibm.
const detLibmEnabled* = not defined(nimPhysicsSystemLibm)

func detLibmVersion*(): string =
  ## Identifies the vendored float64 libm (or the opt-out) for reports and snapshots of test runs.
  when detLibmEnabled: "openlibm-0.8.5-curated30" else: "system-libm"

when detLibmEnabled:
  # Literal paths (relative to this module) and flags, so the test runner's binary cache can hash every C
  # input exactly. The vendored sources include their headers with quotes from this same directory.
  {.compile("c/e_exp.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_log.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_log10.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_log2.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_pow.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_atan2.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_atan.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_acos.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_asin.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_sin.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_cos.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_tan.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/k_sin.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/k_cos.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/k_tan.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_rem_pio2.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/k_rem_pio2.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_tanh.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_sinh.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_cosh.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_expm1.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_log1p.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_erf.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_cbrt.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_hypot.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/k_exp.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_sincos.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/s_asinh.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_atanh.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
  {.compile("c/e_acosh.c", "-O2 -ffp-contract=off -fno-builtin -std=c99").}
