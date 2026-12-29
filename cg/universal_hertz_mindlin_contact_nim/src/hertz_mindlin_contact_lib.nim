## Generic Hertz-Mindlin granular contact law for discrete element simulations of spheres.
##
## Pure, allocation-free functions over `T: SomeFloat`:
## - effective pair properties (E*, G*, R*, m*), with "rigid / infinite" partners
## - Hertz normal force with Tsuji-style delta^(1/4) viscous damping (speed-independent restitution)
## - damping coefficient for a target restitution (bisection on the dimensionless ODE)
## - closed-form Hertz contact duration and a time-step advisor
## - 3-D Mindlin tangential spring with tangent-plane rotation and Coulomb cap
## - elastic-plastic rolling resistance spring (torque) with a moment cap
import std/math

type
  HmVec3*[T: SomeFloat] = object
    x*, y*, z*: T

func hmVec3*[T: SomeFloat](x, y, z: T): HmVec3[T] {.inline.} = HmVec3[T](x: x, y: y, z: z)
func `+`*[T](a, b: HmVec3[T]): HmVec3[T] {.inline.} = hmVec3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`*[T](a, b: HmVec3[T]): HmVec3[T] {.inline.} = hmVec3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`*[T](a: HmVec3[T]; s: T): HmVec3[T] {.inline.} = hmVec3(a.x * s, a.y * s, a.z * s)
func dot*[T](a, b: HmVec3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func norm*[T](a: HmVec3[T]): T {.inline.} = sqrt(dot(a, a))

func effectiveModulus*[T: SomeFloat](e1, nu1, e2, nu2: T): T =
  ## 1/E* = (1-nu1^2)/E1 + (1-nu2^2)/E2. Pass e2 <= 0 for a rigid partner.
  var inv = (T(1) - nu1 * nu1) / e1
  if e2 > T(0): inv += (T(1) - nu2 * nu2) / e2
  T(1) / inv

func effectiveShearModulus*[T: SomeFloat](e1, nu1, e2, nu2: T): T =
  ## 1/G* = (2-nu1)/G1 + (2-nu2)/G2 with G = E / (2(1+nu)). Pass e2 <= 0 for a rigid partner.
  let g1 = e1 / (T(2) * (T(1) + nu1))
  var inv = (T(2) - nu1) / g1
  if e2 > T(0):
    let g2 = e2 / (T(2) * (T(1) + nu2))
    inv += (T(2) - nu2) / g2
  T(1) / inv

func effectiveRadius*[T: SomeFloat](r1, r2: T): T =
  ## 1/R* = 1/R1 + 1/R2. Pass r2 <= 0 for a flat partner.
  if r2 <= T(0): r1 else: r1 * r2 / (r1 + r2)

func effectiveMass*[T: SomeFloat](m1, m2: T): T =
  ## m* = m1 m2 / (m1 + m2). Pass m2 <= 0 for an immovable partner.
  if m2 <= T(0): m1 else: m1 * m2 / (m1 + m2)

func hertzStiffness*[T: SomeFloat](eStar, rStar: T): T {.inline.} =
  ## k_h = 4/3 E* sqrt(R*), so that F = k_h * delta^(3/2).
  T(4) / T(3) * eStar * sqrt(rStar)

func normalForce*[T: SomeFloat](kh, alpha, mStar, delta, closingSpeed: T): T {.inline.} =
  ## Hertz + Tsuji damping, clamped to be non-negative (no attraction).
  ## closingSpeed > 0 when the surfaces approach.
  if delta <= T(0): return T(0)
  let f = kh * delta * sqrt(delta) + alpha * sqrt(mStar * kh) * sqrt(sqrt(delta)) * closingSpeed
  max(f, T(0))

func tangentialStiffness*[T: SomeFloat](gStar, rStar, delta: T): T {.inline.} =
  ## Mindlin: k_t = 8 G* sqrt(R* delta).
  if delta <= T(0): T(0) else: T(8) * gStar * sqrt(rStar * delta)

func hertzImpactIntegral*(): float =
  ## I = integral_0^1 (1 - x^(5/2))^(-1/2) dx = (2/5) B(2/5, 1/2).
  0.4 * gamma(0.4) * gamma(0.5) / gamma(0.9)

func maxOverlap*[T: SomeFloat](eStar, rStar, mStar, speed: T): T =
  ## Peak elastic overlap for a head-on impact: (15 m* v^2 / (16 E* sqrt(R*)))^(2/5).
  pow(T(15) * mStar * speed * speed / (T(16) * eStar * sqrt(rStar)), T(0.4))

func contactDuration*[T: SomeFloat](eStar, rStar, mStar, speed: T): T =
  ## Undamped Hertz contact duration t_c = 2 (delta_max / v) I.
  T(2) * maxOverlap(eStar, rStar, mStar, speed) / speed * T(hertzImpactIntegral())

func demTimestep*[T: SomeFloat](tContact: T; stepsPerContact: int): T {.inline.} =
  ## Time step that resolves one contact with stepsPerContact steps.
  tContact / T(max(1, stepsPerContact))

func restitutionForAlpha*(alpha: float; steps = 4000): float =
  ## Coefficient of restitution of the damped Hertz ODE in dimensionless form
  ## d'' = -(d^(3/2) + alpha d^(1/4) d'), d(0)=0, d'(0)=1 (independent of material and speed).
  let dmax = pow(15.0 / 16.0 * 0.75, 0.4)
  let h = 3.0 * dmax / steps.float
  var d = 0.0
  var v = 1.0
  var t = 0.0
  template acc(d, v: float): float =
    (if d <= 0.0: 0.0 else: -max(d * sqrt(d) + alpha * sqrt(sqrt(d)) * v, 0.0))
  var a = acc(d, v)
  while true:
    v += 0.5 * h * a
    d += h * v
    a = acc(d, v)
    v += 0.5 * h * a
    t += h
    if (d <= 0.0 and t > h) or t > 1e3:
      break
  -v

func alphaForRestitution*(e: float; iterations = 60): float =
  ## Damping coefficient alpha that gives restitution e in (0, 1]. e = 1 gives 0.
  doAssert e > 0.0 and e <= 1.0, "restitution must be in (0, 1]"
  if e >= 1.0: return 0.0
  var lo = 0.0
  var hi = 1.0
  while restitutionForAlpha(hi) > e and hi < 1e3: hi *= 2.0
  for _ in 0 ..< iterations:
    let mid = 0.5 * (lo + hi)
    if restitutionForAlpha(mid) > e: lo = mid else: hi = mid
  0.5 * (lo + hi)

type
  AlphaCacheEntry = object
    bits: uint64
    iterations: int
    alpha: float
  AlphaCache* = object
    ## Bounded in-memory FIFO cache of exact damping coefficients. Zero value is empty.
    entries: array[64, AlphaCacheEntry]
    len, next, hits, misses: int

func alphaCacheLen*(cache: AlphaCache): int = cache.len
func alphaCacheHits*(cache: AlphaCache): int = cache.hits
func alphaCacheMisses*(cache: AlphaCache): int = cache.misses

proc cachedAlphaForRestitution*(cache: var AlphaCache; e: float;
                                iterations = 60): float =
  ## Bit-identical memoization of `alphaForRestitution`. Keys use the exact bits
  ## of `e` and the iteration count. Failed computations are not stored.
  let bits = cast[uint64](e)
  for i in 0 ..< cache.len:
    if cache.entries[i].bits == bits and cache.entries[i].iterations == iterations:
      inc cache.hits
      return cache.entries[i].alpha
  inc cache.misses
  result = alphaForRestitution(e, iterations)
  cache.entries[cache.next] = AlphaCacheEntry(bits: bits, iterations: iterations, alpha: result)
  cache.next = (cache.next + 1) mod 64
  if cache.len < 64: inc cache.len

func projectToPlane[T](v, n: HmVec3[T]): HmVec3[T] {.inline.} = v - n * dot(v, n)

func mindlinTangentialStep*[T: SomeFloat](
  spring: var HmVec3[T]; normal, slipVelocity: HmVec3[T]; h, kt, maxForce: T
): HmVec3[T] =
  ## Advances the tangential spring by one step and returns the tangential force.
  ## 1. rotate the stored spring into the current tangent plane, keeping its length;
  ## 2. add slip * h (tangential part only);
  ## 3. force = -kt * spring, capped at maxForce (the spring is rescaled to the cap).
  let oldLen = norm(spring)
  var s = projectToPlane(spring, normal)
  let newLen = norm(s)
  if newLen > T(0) and oldLen > T(0):
    s = s * (oldLen / newLen)
  s = s + projectToPlane(slipVelocity, normal) * h
  var f = s * (-kt)
  let fm = norm(f)
  if fm > maxForce:
    if fm > T(0):
      f = f * (maxForce / fm)
    s = if kt > T(0): f * (T(-1) / kt) else: hmVec3(T(0), T(0), T(0))
  spring = s
  f

func rollingResistanceStep*[T: SomeFloat](
  moment: var HmVec3[T]; normal, relAngVel: HmVec3[T]; h, kr, maxMoment: T
): HmVec3[T] =
  ## Elastic-plastic rolling spring: the rolling moment is incremented by
  ## -kr * (tangential relative angular velocity) * h and capped at maxMoment.
  ## Returns the moment acting on the first body (the second receives the negative).
  var m = projectToPlane(moment, normal)
  m = m - projectToPlane(relAngVel, normal) * (kr * h)
  let mm = norm(m)
  if mm > maxMoment:
    m = if mm > T(0): m * (maxMoment / mm) else: m
  moment = m
  m
