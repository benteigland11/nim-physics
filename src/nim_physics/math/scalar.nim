## Generic floating-point scalar utilities parameterized over `T: SomeFloat`.

import std/[fenv, math]
import ../detlibm/detlibm   # deterministic float64 libm linked into every engine binary (Slice 79)
export detLibmEnabled, detLibmVersion
from cg/universal_finite_check_nim/src/finite_check_lib as cgFinite import nil

func eps*[T: SomeFloat](): T {.inline.} =
  ## Machine epsilon for floating-point type `T`.
  epsilon(T)

func isFinite*[T: SomeFloat](x: T): bool {.inline.} =
  ## Returns true if `x` is neither NaN nor infinite.
  cgFinite.isFiniteBits(x)

func relTol*[T: SomeFloat](k: T): T {.inline.} =
  ## Returns `k * epsilon(T)`, a precision-scaled tolerance.
  k * epsilon(T)
