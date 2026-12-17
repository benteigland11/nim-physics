## Generic floating-point scalar utilities parameterized over `T: SomeFloat`.

import std/[fenv, math]

func eps*[T: SomeFloat](): T {.inline.} =
  ## Machine epsilon for floating-point type `T`.
  epsilon(T)

func isFinite*[T: SomeFloat](x: T): bool {.inline.} =
  ## Returns true if `x` is neither NaN nor infinite.
  classify(x) notin {fcNan, fcInf, fcNegInf}

func relTol*[T: SomeFloat](k: T): T {.inline.} =
  ## Returns `k * epsilon(T)`, a precision-scaled tolerance.
  k * epsilon(T)
