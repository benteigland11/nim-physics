## Cycle 265 prototype candidate for Cartograph widget universal-finite-check-nim.
## Scalar and open-array helpers only; no engine dependencies.

func isFiniteBits*[T: SomeFloat](x: T): bool {.inline.} =
  when sizeof(T) == 4:
    (cast[uint32](x) and 0x7F800000'u32) != 0x7F800000'u32
  else:
    (cast[uint64](x) and 0x7FF0000000000000'u64) != 0x7FF0000000000000'u64

func firstBad*[T: SomeFloat](xs: openArray[T]): int =
  ## Index of the first non-finite element, or -1. The branch-reduced block test
  ## lets the C compiler vectorize the common all-finite case.
  var i = 0
  while i + 8 <= xs.len:
    var bad = 0'u32
    for k in 0 ..< 8:
      when sizeof(T) == 4:
        let b = cast[uint32](xs[i + k])
        bad = bad or uint32((b and 0x7F800000'u32) == 0x7F800000'u32)
      else:
        let b = cast[uint64](xs[i + k])
        bad = bad or uint32((b and 0x7FF0000000000000'u64) == 0x7FF0000000000000'u64)
    if bad != 0:
      for k in 0 ..< 8:
        if not isFiniteBits(xs[i + k]): return i + k
    i += 8
  while i < xs.len:
    if not isFiniteBits(xs[i]): return i
    inc i
  -1

func withinBound*[T: SomeFloat](x, bound: T): bool {.inline.} =
  isFiniteBits(x) and abs(x) <= bound
