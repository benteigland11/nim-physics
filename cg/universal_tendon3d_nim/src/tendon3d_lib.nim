## Generic 3D routing, wrench accumulation and projected impulses for massless tendons.
## Vectors are length-3 arrays. The muscle model is intended for control and animation.

import std/math

type
  PathVec*[T: SomeFloat] = array[3, T]

  PathStatus* = enum
    psOk, psInsideObstacle, psNonFinite

  WrapHistory*[T: SomeFloat] = object
    wrapped*: bool
    opposite*: bool
    midpoint*: PathVec[T] ## Unit midpoint direction; callers may store it in a local frame.

  WrapInput*[T: SomeFloat] = object
    a*, b*: PathVec[T]       ## Endpoints relative to the obstacle center.
    axis*: PathVec[T]        ## Unit cylinder axis.
    radius*: T
    cylinder*: bool
    hasSide*: bool
    side*: PathVec[T]        ## Side point relative to the obstacle center.
    previous*: WrapHistory[T] ## Previous midpoint expressed in the input frame.

  SegmentResult*[T: SomeFloat] = object
    status*: PathStatus
    length*: T
    gradA*, gradB*: PathVec[T]
    wrapped*, fallback*, opposite*, switched*: bool
    arc*: T
    midpoint*: PathVec[T]
    e1*, e2*: PathVec[T]
    startAngle*, direction*: T
    tangentA*, tangentB*, planar*: T
    axial*: T
    radius*: T
    a*, b*: PathVec[T]
    axis*: PathVec[T]
    cylinder*: bool

  Wrench*[T: SomeFloat] = object
    key*: int32
    linear*, angular*: PathVec[T]

  DefaultPlaneBasis* = object

func pv*[T: SomeFloat](x, y, z: T): PathVec[T] {.inline.} = [x, y, z]
func zeroPv*[T: SomeFloat](): PathVec[T] {.inline.} = [T(0), T(0), T(0)]
func `+`*[T: SomeFloat](a, b: PathVec[T]): PathVec[T] {.inline.} = [a[0]+b[0], a[1]+b[1], a[2]+b[2]]
func `-`*[T: SomeFloat](a, b: PathVec[T]): PathVec[T] {.inline.} = [a[0]-b[0], a[1]-b[1], a[2]-b[2]]
func `-`*[T: SomeFloat](a: PathVec[T]): PathVec[T] {.inline.} = [-a[0], -a[1], -a[2]]
func `*`*[T: SomeFloat](a: PathVec[T]; s: T): PathVec[T] {.inline.} = [a[0]*s, a[1]*s, a[2]*s]
func pdot*[T: SomeFloat](a, b: PathVec[T]): T {.inline.} = a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
func pcross*[T: SomeFloat](a, b: PathVec[T]): PathVec[T] {.inline.} =
  [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
func pnorm*[T: SomeFloat](a: PathVec[T]): T {.inline.} = sqrt(pdot(a, a))
func scalarFinite*[T: SomeFloat](x: T): bool {.inline.} = x == x and x <= T.high and x >= -T.high
func pfinite*[T: SomeFloat](a: PathVec[T]): bool {.inline.} =
  scalarFinite(a[0]) and scalarFinite(a[1]) and scalarFinite(a[2])

func degeneracyTolerance*[T: SomeFloat](): T {.inline.} =
  when T is float32: T(1e-5) else: T(0.0000000001)

func straightSegment*[T: SomeFloat](a, b: PathVec[T]): SegmentResult[T] =
  ## Straight transmission. Only exactly coincident endpoints give a zero gradient.
  let d = b - a
  let l = pnorm(d)
  result.a = a
  result.b = b
  if l > T(0):
    result.length = l
    let u = [d[0] / l, d[1] / l, d[2] / l]
    result.gradA = -u
    result.gradB = u
  if not pfinite(d) or not scalarFinite(l):
    result.status = psNonFinite

func defaultPlaneDirection*[T: SomeFloat](p: DefaultPlaneBasis; e1: PathVec[T]): PathVec[T] =
  ## Deterministic sphere basis used when the caller supplies no obstacle frame.
  var axis = pv(T(1), T(0), T(0))
  if abs(e1[0]) > T(0.5): axis = pv(T(0), T(1), T(0))
  pcross(e1, axis)

func planeDirection[T: SomeFloat](e1, e2: PathVec[T]; theta: T): PathVec[T] {.inline.} =
  e1 * cos(theta) + e2 * sin(theta)

func clearHistory*[T: SomeFloat](h: var WrapHistory[T]) =
  h.wrapped = false
  h.opposite = false
  h.midpoint = zeroPv[T]()

func wrappedSegmentWith*[T: SomeFloat; P](input: WrapInput[T]; provider: P): SegmentResult[T] =
  ## Routes between two points around a sphere or an infinite cylinder.
  ## provider defines defaultPlaneDirection(provider, e1) for degenerate spheres.
  mixin defaultPlaneDirection
  if not pfinite(input.a) or not pfinite(input.b) or not scalarFinite(input.radius) or
      (input.hasSide and not pfinite(input.side)) or
      (input.cylinder and not pfinite(input.axis)):
    result.status = psNonFinite
    return
  let r = input.radius
  var p = input.a
  var q = input.b
  var dz = T(0)
  var s0 = input.side
  if input.cylinder:
    dz = pdot(input.b - input.a, input.axis)
    p = p - input.axis * pdot(p, input.axis)
    q = q - input.axis * pdot(q, input.axis)
    if input.hasSide:
      s0 = s0 - input.axis * pdot(s0, input.axis)
  let ra = pnorm(p)
  let rb = pnorm(q)
  if ra <= r or rb <= r or (input.hasSide and pnorm(s0) <= r):
    result.status = psInsideObstacle
    return
  if input.a == input.b:
    result = straightSegment(input.a, input.b)
    result.switched = input.previous.wrapped and input.previous.opposite
    return

  let d = q - p
  let dd = pdot(d, d)
  var t = T(0)
  if dd > T(0):
    t = clamp(-pdot(p, d) / dd, T(0), T(1))
  let clear = pnorm(p + d * t) >= r
  if not input.hasSide and clear:
    result = straightSegment(input.a, input.b)
    result.switched = input.previous.wrapped and input.previous.opposite
    return

  let ep = degeneracyTolerance[T]()
  let e1 = [p[0] / ra, p[1] / ra, p[2] / ra]
  let eb = [q[0] / rb, q[1] / rb, q[2] / rb]
  let phi = arctan2(pnorm(pcross(p, q)), pdot(p, q))
  let cr = pcross(e1, eb)
  let crLen = pnorm(cr)
  var n, e2: PathVec[T]
  var fallback = false
  if crLen > ep:
    n = [cr[0] / crLen, cr[1] / crLen, cr[2] / crLen]
    e2 = pcross(n, e1)
  else:
    fallback = true
    var found = false
    for candidateIndex in 0 .. 1:
      var c: PathVec[T]
      if candidateIndex == 0:
        if not input.previous.wrapped: continue
        c = input.previous.midpoint
      else:
        if not input.hasSide: continue
        c = s0
      var v = c
      if input.cylinder:
        v = v - input.axis * pdot(v, input.axis)
      v = v - e1 * pdot(v, e1)
      let vl = pnorm(v)
      if vl > ep * pnorm(c):
        e2 = [v[0] / vl, v[1] / vl, v[2] / vl]
        found = true
        break
    if not found:
      var v: PathVec[T]
      if input.cylinder:
        v = pcross(input.axis, e1)
      else:
        v = defaultPlaneDirection(provider, e1)
        v = v - e1 * pdot(v, e1)
      let vl = pnorm(v)
      e2 = [v[0] / vl, v[1] / vl, v[2] / vl]
    n = pcross(e1, e2)

  var sigma = T(1)
  if input.hasSide:
    let s = e1 * pdot(s0, e1) + e2 * pdot(s0, e2)
    if pnorm(s) > ep * pnorm(s0):
      var a1 = arctan2(pdot(pcross(e1, s), n), pdot(e1, s))
      var a2 = arctan2(pdot(pcross(s, eb), n), pdot(s, eb))
      if a1 <= -T(PI): a1 = T(PI)
      if a2 <= -T(PI): a2 = T(PI)
      if abs(a1 + a2 - phi) >= T(PI):
        sigma = T(-1)

  let ta = sqrt((ra - r) * (ra + r))
  let tb = sqrt((rb - r) * (rb + r))
  let betaA = arctan2(ta, r)
  let betaB = arctan2(tb, r)
  let alpha = if sigma > T(0): phi - betaA - betaB else: T(2) * T(PI) - phi - betaA - betaB
  if (sigma > T(0) and clear) or alpha <= T(0):
    result = straightSegment(input.a, input.b)
    result.fallback = fallback
    result.switched = input.previous.wrapped and input.previous.opposite
    return

  let startA = sigma * betaA
  let endA = startA + sigma * alpha
  let mid = planeDirection(e1, e2, (startA + endA) / T(2))
  let opposite = sigma < T(0)
  var alternative = zeroPv[T]()
  if input.previous.wrapped:
    let other = -sigma
    let otherArc = if other > T(0): phi - betaA - betaB else: T(2) * T(PI) - phi - betaA - betaB
    alternative = planeDirection(e1, e2, other * betaA + other * otherArc / T(2))

  if input.previous.wrapped:
    result.switched = pdot(input.previous.midpoint, alternative) > pdot(input.previous.midpoint, mid)
  else:
    result.switched = opposite
  result.wrapped = true
  result.fallback = fallback
  result.opposite = opposite
  result.arc = alpha
  result.midpoint = mid
  result.e1 = e1
  result.e2 = e2
  result.startAngle = startA
  result.direction = sigma
  result.tangentA = ta
  result.tangentB = tb
  result.axial = dz
  result.radius = r
  result.a = input.a
  result.b = input.b
  result.axis = input.axis
  result.cylinder = input.cylinder

  let planar = ta + tb + r * alpha
  result.planar = planar
  let travelA = (e1 * (-sin(startA)) + e2 * cos(startA)) * sigma
  let travelB = (e1 * (-sin(endA)) + e2 * cos(endA)) * sigma
  result.gradA = -travelA
  result.gradB = travelB
  result.length = planar
  if input.cylinder:
    let l = sqrt(planar * planar + dz * dz)
    result.length = l
    if l > T(0):
      let ratio = planar / l
      result.gradA = result.gradA * ratio - input.axis * (dz / l)
      result.gradB = result.gradB * ratio + input.axis * (dz / l)

func wrappedSegment*[T: SomeFloat](input: WrapInput[T]): SegmentResult[T] =
  wrappedSegmentWith(input, DefaultPlaneBasis())

func arcPoint*[T: SomeFloat](s: SegmentResult[T]; k, segments: int): PathVec[T] =
  ## Point k of segments along a wrapped arc, relative to the obstacle center.
  let f = T(k) / T(segments)
  let theta = s.startAngle + s.direction * s.arc * f
  result = planeDirection(s.e1, s.e2, theta) * s.radius
  if s.cylinder:
    var distance = T(0)
    if s.planar > T(0):
      distance = (s.tangentA + s.radius * s.arc * f) / s.planar
    result = result + s.axis * (pdot(s.a, s.axis) + s.axial * distance)

func obstacleWrench*[T: SomeFloat](s: SegmentResult[T]): tuple[linear, angular: PathVec[T]] =
  ## Reaction at the obstacle center from translational and rotational invariance.
  let g = -(s.gradA + s.gradB)
  let torque = -(pcross(s.a, s.gradA) + pcross(s.b, s.gradB))
  (g, torque)

func addWrench*[T: SomeFloat](entries: var seq[Wrench[T]]; key: int32;
                              linear, angular: PathVec[T]) =
  ## Merge by key, keeping entries in ascending key order.
  var i = 0
  while i < entries.len and entries[i].key < key:
    inc i
  if i < entries.len and entries[i].key == key:
    entries[i].linear = entries[i].linear + linear
    entries[i].angular = entries[i].angular + angular
  else:
    entries.insert(Wrench[T](key: key, linear: linear, angular: angular), i)

func elasticEnergy*[T: SomeFloat](length, rest, stiffness: T; bilateral = false): T {.inline.} =
  let c = length - rest
  if bilateral or c > T(0): T(0.5) * stiffness * c * c else: T(0)

func elasticImpulse*[T: SomeFloat](c, k, damping, rate, inverseMass, accumulated, h: T;
                                   bilateral = false): T =
  ## Implicit spring-damper impulse. Unilateral damping uses end-state slack gating.
  if k == T(0) and damping == T(0):
    return T(0)
  let d = h * (h * k + damping)
  let n = (h * k * c + d * (rate + inverseMass * accumulated)) / (T(1) + d * inverseMass)
  if bilateral: return n
  result = max(T(0), n)
  if c <= T(0) and result > T(0):
    let nextRate = rate - inverseMass * (result - accumulated)
    if c + h * nextRate <= T(0):
      result = T(0)

func hardBiased*[T: SomeFloat](length, oldLimit, newLimit, correction, maxCorrection, h: T): T =
  let velocity = (newLimit - oldLimit) / h
  let cNew = length - newLimit
  let cOld = length - oldLimit
  if cNew < T(0): cNew / h
  elif cOld <= T(0): cNew / h
  else: max(T(0), min(correction * cOld / h, maxCorrection) - velocity)

func hardRelaxed*[T: SomeFloat](endLength, oldLimit, newLimit, h: T): T {.inline.} =
  let velocity = (newLimit - oldLimit) / h
  let cEnd = endLength - newLimit
  -velocity + min(cEnd, T(0)) / h

func hardImpulse*[T: SomeFloat](rate, bias, inverseMass, accumulated: T): T {.inline.} =
  max(T(0), accumulated + (rate + bias) / inverseMass)

func advanceActivation*[T: SomeFloat](activation, excitation, activationTime, deactivationTime, h: T): T {.inline.} =
  let tau = if excitation > activation: activationTime else: deactivationTime
  excitation + (activation - excitation) * exp(-h / tau)

type
  MuscleLinearization*[T: SomeFloat] = object
    amplitude*: T
    force*: T
    slope*: T
    baseRate*: T
    maxShortening*: T
    eccentricRatio*: T

func muscleCurve*[T: SomeFloat](rate, maxShortening, eccentricRatio: T): tuple[factor, slope: T] =
  let s = -rate
  if rate <= -maxShortening:
    (T(0), T(0))
  elif s >= T(0):
    let den = maxShortening + s / T(0.25)
    ((maxShortening - s) / den, T(5) * maxShortening / (den * den))
  else:
    let q = maxShortening / T(4)
    (T(1) + (eccentricRatio - T(1)) * rate / (rate + q),
     (eccentricRatio - T(1)) * q / ((rate + q) * (rate + q)))

func linearizeMuscle*[T: SomeFloat](length, rate, maxForce, activation, optimalLength,
                                    slackLength, width, maxShortening, eccentricRatio: T): MuscleLinearization[T] =
  let normalized = (length - slackLength) / optimalLength
  let z = (normalized - T(1)) / width
  let fl = exp(-(z * z))
  let amplitude = maxForce * activation * fl
  let curve = muscleCurve(rate, maxShortening, eccentricRatio)
  MuscleLinearization[T](amplitude: amplitude, force: amplitude * curve.factor,
    slope: amplitude * curve.slope, baseRate: rate, maxShortening: maxShortening,
    eccentricRatio: eccentricRatio)

func muscleImpulse*[T: SomeFloat](m: MuscleLinearization[T]; rate, inverseMass, accumulated, h: T): T =
  if m.amplitude == T(0): return T(0)
  let u = rate + inverseMass * accumulated
  let n = (h * (m.force - m.slope * m.baseRate) + h * m.slope * u) /
          (T(1) + h * m.slope * inverseMass)
  result = clamp(n, T(0), h * m.amplitude * m.eccentricRatio)
  result = min(result, max(T(0), (u + m.maxShortening) / inverseMass))
