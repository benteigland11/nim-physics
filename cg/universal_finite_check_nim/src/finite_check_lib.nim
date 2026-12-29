## Finite Check: pure IEEE-754 checks for float32 and float64 scalars and arrays.

template requireIeee(T: typedesc) =
  when T is not float32 and T is not float64:
    {.error: "finite checks support only float32 and float64".}

func isFiniteBits*[T: SomeFloat](x: T): bool {.inline.} =
  ## True for all finite values, including ±0 and subnormals.
  requireIeee(T)
  when sizeof(T) == 4:
    (cast[uint32](x) and 0x7F800000'u32) != 0x7F800000'u32
  else:
    (cast[uint64](x) and 0x7FF0000000000000'u64) != 0x7FF0000000000000'u64

func allFinite3*[T: SomeFloat](x, y, z: T): bool {.inline.} =
  isFiniteBits(x) and isFiniteBits(y) and isFiniteBits(z)

func allFinite4*[T: SomeFloat](x, y, z, w: T): bool {.inline.} =
  isFiniteBits(x) and isFiniteBits(y) and isFiniteBits(z) and isFiniteBits(w)

func firstBad*[T: SomeFloat](xs: openArray[T]): int =
  ## Zero-based offset of the first non-finite element; -1 if none or empty.
  requireIeee(T)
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
    if bad != 0'u32:
      for k in 0 ..< 8:
        if not isFiniteBits(xs[i + k]): return i + k
    i += 8
  while i < xs.len:
    if not isFiniteBits(xs[i]): return i
    inc i
  -1

func allFinite*[T: SomeFloat](xs: openArray[T]): bool {.inline.} =
  firstBad(xs) < 0

func withinBound*[T: SomeFloat](x: T; bound: T): bool {.inline.} =
  ## x finite, bound finite and non-negative, and abs(x) <= bound.
  isFiniteBits(x) and isFiniteBits(bound) and bound >= T(0) and abs(x) <= bound

func firstOutside*[T: SomeFloat](xs: openArray[T]; bound: T): int =
  ## First zero-based offset failing withinBound; -1 if none or empty.
  requireIeee(T)
  for i in 0 ..< xs.len:
    if not withinBound(xs[i], bound): return i
  -1
