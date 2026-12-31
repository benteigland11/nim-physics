import std/os
const cdir = currentSourcePath.parentDir / "c"
const flags = "-O2 -ffp-contract=off -fno-builtin -std=c99 -I" & cdir & " -I" & cdir / "include"
{.compile(cdir / "e_exp.c", flags).}
{.compile(cdir / "e_log.c", flags).}
{.compile(cdir / "e_log10.c", flags).}
{.compile(cdir / "e_log2.c", flags).}
{.compile(cdir / "e_pow.c", flags).}
{.compile(cdir / "e_atan2.c", flags).}
{.compile(cdir / "s_atan.c", flags).}
{.compile(cdir / "e_acos.c", flags).}
{.compile(cdir / "e_asin.c", flags).}
{.compile(cdir / "s_sin.c", flags).}
{.compile(cdir / "s_cos.c", flags).}
{.compile(cdir / "s_tan.c", flags).}
{.compile(cdir / "k_sin.c", flags).}
{.compile(cdir / "k_cos.c", flags).}
{.compile(cdir / "k_tan.c", flags).}
{.compile(cdir / "e_rem_pio2.c", flags).}
{.compile(cdir / "k_rem_pio2.c", flags).}
{.compile(cdir / "s_tanh.c", flags).}
{.compile(cdir / "e_sinh.c", flags).}
{.compile(cdir / "e_cosh.c", flags).}
{.compile(cdir / "s_expm1.c", flags).}
{.compile(cdir / "s_log1p.c", flags).}
{.compile(cdir / "s_erf.c", flags).}
{.compile(cdir / "s_cbrt.c", flags).}
{.compile(cdir / "e_hypot.c", flags).}
{.compile(cdir / "k_exp.c", flags).}
{.compile(cdir / "s_sincos.c", flags).}
{.compile(cdir / "s_asinh.c", flags).}
{.compile(cdir / "e_atanh.c", flags).}
{.compile(cdir / "e_acosh.c", flags).}
