## One- and two-dimensional interpolation on nonuniform, strictly increasing axes.
## Valid tables have at least two values on each axis. Exact nodes return stored values.
template requireIeee(T: typedesc) =
  when T is not float32 and T is not float64:
    {.error: "table interpolation supports only float32 and float64".}

func isFiniteBits[T: SomeFloat](x: T): bool {.inline.} =
  requireIeee(T)
  when sizeof(T) == 4:
    (cast[uint32](x) and 0x7F800000'u32) != 0x7F800000'u32
  else:
    (cast[uint64](x) and 0x7FF0000000000000'u64) != 0x7FF0000000000000'u64

type
  TableError* = object of ValueError
  GridBoundary* = enum gbClamp, gbStrict

proc failTable[E](message: string) {.noreturn, noinline.} =
  raise newException(E, message)

template checkTable(E: typedesc; ok: bool; message: string) =
  if not ok: failTable[E](message)

type
  GridStatus* = enum tsOk, tsClamped, tsOutOfRange
  GridTable*[T: SomeFloat] = object
    x*, y*: seq[T]                  ## y empty for 1-D
    values*: seq[T]                 ## 2-D: values[i*y.len + j]
  GridValue*[T: SomeFloat] = object
    value*: T
    status*: GridStatus

func validateGridAs*[T: SomeFloat, E](t: GridTable[T]) =
  func axisOk(a: seq[T]): bool =
    if a.len < 2: return false
    for i in 0 ..< a.len:
      if not isFiniteBits(a[i]): return false
      if i > 0 and not (a[i] > a[i - 1]): return false
    true
  checkTable(E, axisOk(t.x), "table x axis must be finite and strictly increasing")
  if t.y.len > 0:
    checkTable(E, axisOk(t.y), "table y axis must be finite and strictly increasing")
  let ny = max(1, t.y.len)
  checkTable(E, t.values.len == t.x.len * ny, "table value count does not match axes")
  for v in t.values:
    checkTable(E, isFiniteBits(v), "table contains a non-finite value")

func initGridTable1As*[T: SomeFloat, E](x, values: openArray[T]): GridTable[T] =
  result = GridTable[T](x: @x, values: @values)
  validateGridAs[T, E](result)

func initGridTable2As*[T: SomeFloat, E](x, y, values: openArray[T]): GridTable[T] =
  checkTable(E, y.len >= 2, "two-dimensional table needs at least two y values")
  result = GridTable[T](x: @x, y: @y, values: @values)
  validateGridAs[T, E](result)

func locate[T: SomeFloat](axis: seq[T]; v, clipped: T): tuple[i: int, u: T, exact: bool] {.inline.} =
  let n = axis.len
  if clipped >= axis[n - 1]: return (n - 1, T(0), true)
  var lo = 0
  var hi = n - 1
  while lo < hi:
    let mid = (lo + hi + 1) shr 1
    if axis[mid] <= clipped: lo = mid
    else: hi = mid - 1
  if axis[lo] == clipped: return (lo, T(0), true)
  (lo, (clipped - axis[lo]) / (axis[lo + 1] - axis[lo]), false)

func blend[T: SomeFloat](a, b, u: T): T {.inline.} = (T(1) - u) * a + u * b

func outside(policy: GridBoundary): GridStatus {.inline.} =
  if policy == gbStrict: tsOutOfRange else: tsClamped

func lookupGridAs*[T: SomeFloat, E](t: GridTable[T]; x: T;
    policy: GridBoundary = gbClamp): GridValue[T] =
  checkTable(E, t.x.len >= 2 and t.y.len == 0, "one-dimensional lookup on an invalid or two-dimensional table")
  checkTable(E, isFiniteBits(x), "table lookup input is not finite")
  let cx = clamp(x, t.x[0], t.x[^1])
  if cx != x: result.status = outside(policy)
  let b = locate(t.x, x, cx)
  if b.exact: result.value = t.values[b.i]
  else: result.value = blend(t.values[b.i], t.values[b.i + 1], b.u)

func lookupGridAs*[T: SomeFloat, E](t: GridTable[T]; x, y: T;
    policy: GridBoundary = gbClamp): GridValue[T] =
  checkTable(E, t.x.len >= 2 and t.y.len >= 2, "two-dimensional lookup on an invalid or one-dimensional table")
  checkTable(E, isFiniteBits(x) and isFiniteBits(y), "table lookup input is not finite")
  let cx = clamp(x, t.x[0], t.x[^1])
  let cy = clamp(y, t.y[0], t.y[^1])
  if cx != x or cy != y: result.status = outside(policy)
  let a = locate(t.x, x, cx)
  let b = locate(t.y, y, cy)
  let n = t.y.len
  let k = a.i * n + b.i
  if a.exact:
    if b.exact: result.value = t.values[k]
    else: result.value = blend(t.values[k], t.values[k + 1], b.u)
  else:
    if b.exact:
      result.value = blend(t.values[k], t.values[k + n], a.u)
    else:
      let r0 = blend(t.values[k], t.values[k + 1], b.u)
      let r1 = blend(t.values[k + n], t.values[k + n + 1], b.u)
      result.value = blend(r0, r1, a.u)

func validateGridTable*[T: SomeFloat](t: GridTable[T]) {.inline.} = validateGridAs[T, TableError](t)
func initGridTable1*[T: SomeFloat](x, values: openArray[T]): GridTable[T] {.inline.} =
  initGridTable1As[T, TableError](x, values)
func initGridTable2*[T: SomeFloat](x, y, values: openArray[T]): GridTable[T] {.inline.} =
  initGridTable2As[T, TableError](x, y, values)
func lookupGrid*[T: SomeFloat](t: GridTable[T]; x: T;
    policy: GridBoundary = gbClamp): GridValue[T] {.inline.} =
  lookupGridAs[T, TableError](t, x, policy)
func lookupGrid*[T: SomeFloat](t: GridTable[T]; x, y: T;
    policy: GridBoundary = gbClamp): GridValue[T] {.inline.} =
  lookupGridAs[T, TableError](t, x, y, policy)
