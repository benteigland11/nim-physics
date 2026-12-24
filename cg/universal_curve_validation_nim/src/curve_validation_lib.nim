## Pure-Nim, zero-dependency generic curve validation and Richardson convergence library.
##
## Parameterized over `T: SomeFloat` (`float32` and `float64`).
## All hot-path evaluation and validation routines (`evalCurve`, `validateAgainstCurve`,
## `estimateConvergenceOrder`) perform zero heap allocations.

import std/math

type
  DataPoint*[T: SomeFloat] = object
    x*, y*: T

  ReferenceCurve*[T: SomeFloat] = object
    points*: seq[DataPoint[T]]

  CurveErrorMetrics*[T: SomeFloat] = object
    count*: int
    l1*, l2*, linf*: T
    maxRelErr*: T
    meanSignedBias*: T
    minSignedRelErr*, maxSignedRelErr*: T
    inBandCount*: int
    allInBand*: bool

  ConvergenceFit*[T: SomeFloat] = object
    order*, rSquared*: T
    validPoints*: int

func isFiniteVal[T: SomeFloat](v: T): bool {.inline.} =
  classify(v) notin {fcNan, fcInf, fcNegInf}

func initReferenceCurve*[T: SomeFloat](pts: openArray[DataPoint[T]]): ReferenceCurve[T] =
  ## Builds a sorted `ReferenceCurve[T]` from `pts` using insertion sort on `x`.
  ## Raises `ValueError` if `pts` is empty, contains non-finite coordinates, or has duplicate `x` values.
  if pts.len == 0:
    raise newException(ValueError, "ReferenceCurve requires at least one data point")

  var sorted = newSeq[DataPoint[T]](pts.len)
  for i in 0 ..< pts.len:
    let p = pts[i]
    if not isFiniteVal(p.x) or not isFiniteVal(p.y):
      raise newException(ValueError, "ReferenceCurve coordinates must be finite")
    var j = i
    while j > 0 and sorted[j - 1].x > p.x:
      sorted[j] = sorted[j - 1]
      dec j
    sorted[j] = p

  for i in 1 ..< sorted.len:
    if sorted[i].x <= sorted[i - 1].x:
      raise newException(ValueError, "ReferenceCurve requires strictly increasing unique x values")

  ReferenceCurve[T](points: sorted)

func evalCurve*[T: SomeFloat](curve: ReferenceCurve[T]; x: T): T =
  ## O(log M) binary-search piecewise-linear interpolation with endpoint clamping.
  ## Zero heap allocations.
  let n = curve.points.len
  if n == 0:
    raise newException(ValueError, "Cannot evaluate an empty ReferenceCurve")
  if n == 1 or x <= curve.points[0].x:
    return curve.points[0].y
  if x >= curve.points[n - 1].x:
    return curve.points[n - 1].y

  var lo = 0
  var hi = n - 1
  while hi - lo > 1:
    let mid = lo + ((hi - lo) shr 1)
    if curve.points[mid].x <= x:
      lo = mid
    else:
      hi = mid

  let p0 = curve.points[lo]
  let p1 = curve.points[hi]
  let dx = p1.x - p0.x
  if dx <= T(0):
    return p0.y
  let t = (x - p0.x) / dx
  p0.y + t * (p1.y - p0.y)

func validateAgainstCurve*[T: SomeFloat](
  samples: openArray[DataPoint[T]];
  curve: ReferenceCurve[T];
  minRelTol: T = T(-0.05);
  maxRelTol: T = T(0.05);
  relDenomFloor: T = T(1e-6);
): CurveErrorMetrics[T] =
  ## Evaluates sample points against `curve` using an asymmetric relative tolerance band
  ## `[minRelTol, maxRelTol]` and a safe denominator floor `relDenomFloor`.
  ## Zero heap allocations.
  let n = samples.len
  if n == 0:
    return CurveErrorMetrics[T](
      count: 0,
      l1: T(0),
      l2: T(0),
      linf: T(0),
      maxRelErr: T(0),
      meanSignedBias: T(0),
      minSignedRelErr: T(0),
      maxSignedRelErr: T(0),
      inBandCount: 0,
      allInBand: false,
    )

  let floorVal = if relDenomFloor > T(0): relDenomFloor else: T(1e-6)
  var sumAbs = T(0)
  var sumSq = T(0)
  var sumSigned = T(0)
  var maxAbs = T(0)
  var maxRel = T(0)
  var minSignedRel = T(0)
  var maxSignedRel = T(0)
  var inBand = 0

  for i in 0 ..< n:
    let s = samples[i]
    let yRef = evalCurve(curve, s.x)
    let diff = s.y - yRef
    let absDiff = abs(diff)
    let denom = max(abs(yRef), floorVal)
    let signedRel = diff / denom
    let absRel = abs(signedRel)

    sumAbs += absDiff
    sumSq += diff * diff
    sumSigned += diff
    if absDiff > maxAbs:
      maxAbs = absDiff
    if absRel > maxRel:
      maxRel = absRel
    if i == 0:
      minSignedRel = signedRel
      maxSignedRel = signedRel
    else:
      if signedRel < minSignedRel:
        minSignedRel = signedRel
      if signedRel > maxSignedRel:
        maxSignedRel = signedRel

    if signedRel >= minRelTol and signedRel <= maxRelTol:
      inc inBand

  let invN = T(1) / T(n)
  CurveErrorMetrics[T](
    count: n,
    l1: sumAbs * invN,
    l2: sqrt(sumSq * invN),
    linf: maxAbs,
    maxRelErr: maxRel,
    meanSignedBias: sumSigned * invN,
    minSignedRelErr: minSignedRel,
    maxSignedRelErr: maxSignedRel,
    inBandCount: inBand,
    allInBand: inBand == n,
  )

func estimateConvergenceOrder*[T: SomeFloat](
  stepSizes, errors: openArray[T];
): ConvergenceFit[T] =
  ## Estimates empirical convergence order `p` and `R^2` via two-pass OLS on
  ## `ln(errors) = p * ln(stepSizes) + c` over all finite positive `(h, err)` pairs.
  ## Zero heap allocations.
  let m = min(stepSizes.len, errors.len)
  var validCount = 0
  var sumX = T(0)
  var sumY = T(0)

  for i in 0 ..< m:
    let h = stepSizes[i]
    let e = errors[i]
    if isFiniteVal(h) and isFiniteVal(e) and h > T(0) and e > T(0):
      sumX += ln(h)
      sumY += ln(e)
      inc validCount

  if validCount < 2:
    return ConvergenceFit[T](order: T(0), rSquared: T(0), validPoints: validCount)

  let invN = T(1) / T(validCount)
  let meanX = sumX * invN
  let meanY = sumY * invN

  var sxx = T(0)
  var sxy = T(0)
  var syy = T(0)

  for i in 0 ..< m:
    let h = stepSizes[i]
    let e = errors[i]
    if isFiniteVal(h) and isFiniteVal(e) and h > T(0) and e > T(0):
      let dx = ln(h) - meanX
      let dy = ln(e) - meanY
      sxx += dx * dx
      sxy += dx * dy
      syy += dy * dy

  if sxx <= T(0):
    return ConvergenceFit[T](order: T(0), rSquared: T(0), validPoints: validCount)

  let slope = sxy / sxx
  var r2: T
  if syy <= T(0):
    r2 = T(1)
  else:
    r2 = (sxy * sxy) / (sxx * syy)
    if r2 < T(0):
      r2 = T(0)
    elif r2 > T(1):
      r2 = T(1)

  ConvergenceFit[T](order: slope, rSquared: r2, validPoints: validCount)
