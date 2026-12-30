## Equivalent mechanical model (EMM) of first-order liquid slosh in an upright
## circular cylindrical tank, generic over T: SomeFloat.
##
## * dodgeCylinderMode: pendulum parameters of slosh mode n from Dodge (2000),
##   "The New Dynamic Behavior of Liquids in Moving Containers", Table 3.2
##   (after Bauer 1964): mass fraction, pendulum length, hinge height above the
##   liquid centre of mass and the natural frequency ratio omega^2 / g.
## * rigidPartOffset: location of the non-sloshing (rigid) mass from the moment
##   balance m0*H0 + m1*(H1 - L1) = 0 (model CoM = liquid CoM).
## * mikishevDamping: viscous damping ratio of the first mode from Mikishev &
##   Dorozhkin (1961), Dodge Eq. 2.6a (square-root form).
## * sloshBobStep: one momentum-conserving substep of a point-mass pendulum bob
##   attached to a moving hinge (symplectic Euler, velocity-level length
##   projection, tangential viscous damping). The impulse given to the bob is
##   returned so the caller can apply the opposite impulse to the carrier at the
##   returned application point (exact linear and angular momentum exchange).
##
## Vectors are plain array[3, T]. No allocation, no global state.

import std/math

type
  SVec3*[T: SomeFloat] = array[3, T]

  SloshMode*[T: SomeFloat] = object
    massRatio*: T     ## mn / m_liquid
    length*: T        ## pendulum length Ln
    hingeHeight*: T   ## Hn: hinge height above the liquid centre of mass
    omega2OverG*: T   ## omega_n^2 / g (= 1 / Ln)

  BobStepResult*[T: SomeFloat] = object
    impulse*: SVec3[T]   ## total impulse given to the bob this substep
    appliedAt*: SVec3[T] ## bob position at which the impulse acts (before the drift)
    lengthError*: T      ## predicted |x_bob - x_hinge| - L before the projection

func sloshRoot*[T: SomeFloat](n: int): T =
  ## Roots xi_n of J1'(xi) = 0 as tabulated by Dodge (2000): 1.841, 5.329, 8.531,
  ## then xi_n = xi_(n-1) + pi. n is 1-based; n < 1 is treated as 1.
  if n <= 1: T(1.841)
  elif n == 2: T(5.329)
  elif n == 3: T(8.531)
  else: T(8.531) + T(n - 3) * T(PI)

func dodgeCylinderMode*[T: SomeFloat](radius, depth: T; n = 1): SloshMode[T] =
  ## Dodge (2000) Table 3.2 parameters of mode n for liquid depth "depth" in a
  ## cylinder of radius "radius" (d = 2 r). Returns zeros for non-positive input.
  if not (radius > T(0)) or not (depth > T(0)):
    return SloshMode[T]()
  let xi = sloshRoot[T](n)
  let d = T(2) * radius
  let a = T(2) * xi * depth / d
  let th = tanh(a)
  result.massRatio = d * th / (xi * (xi * xi - T(1)) * depth)
  result.length = d / (T(2) * xi * th)
  result.hingeHeight = depth / T(2) - (d / (T(2) * xi)) * (tanh(xi * depth / d) - T(1) / sinh(a))
  result.omega2OverG = T(1) / result.length

func rigidPartOffset*[T: SomeFloat](liquidMass: T; mode: SloshMode[T]): T =
  ## H0 of the rigid (non-sloshing) mass m0 = m_liq - m1 above the liquid CoM so
  ## that m0*H0 + m1*(H1 - L1) = 0. Returns 0 when m0 <= 0.
  let m1 = liquidMass * mode.massRatio
  let m0 = liquidMass - m1
  if not (m0 > T(0)): return T(0)
  -(m1 * (mode.hingeHeight - mode.length)) / m0

func mikishevDamping*[T: SomeFloat](radius, depth, kinViscosity, gravity: T): T =
  ## First-mode damping ratio gamma = 0.79 sqrt(Re1) [1 + 0.318/sinh(1.84 h/R)
  ## (1 + (1 - h/R)/cosh(1.84 h/R))], Re1 = nu / sqrt(g R^3) (Dodge Eq. 2.6a).
  ## Valid for wall amplitudes <= 0.1 R. Returns 0 for non-positive input.
  if not (radius > T(0)) or not (depth > T(0)) or not (kinViscosity > T(0)) or not (gravity > T(0)):
    return T(0)
  let re1 = kinViscosity / sqrt(gravity * radius * radius * radius)
  let hr = depth / radius
  let s = sinh(T(1.84) * hr)
  let c = cosh(T(1.84) * hr)
  T(0.79) * sqrt(re1) * (T(1) + T(0.318) / s * (T(1) + (T(1) - hr) / c))

func naturalFrequencyHz*[T: SomeFloat](radius, depth, gravity: T; n = 1): T =
  ## f_n = (1 / 2 pi) sqrt(g xi_n / R tanh(xi_n h / R)).
  if not (radius > T(0)) or not (depth > T(0)) or not (gravity > T(0)): return T(0)
  let xi = sloshRoot[T](n)
  sqrt(gravity * xi / radius * tanh(xi * depth / radius)) / T(2 * PI)

func add3[T](a, b: SVec3[T]): SVec3[T] {.inline.} = [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
func sub3[T](a, b: SVec3[T]): SVec3[T] {.inline.} = [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
func scale3[T](a: SVec3[T]; s: T): SVec3[T] {.inline.} = [a[0] * s, a[1] * s, a[2] * s]
func dot3[T](a, b: SVec3[T]): T {.inline.} = a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

func sloshBobStep*[T: SomeFloat](xBob, vBob: var SVec3[T]; bobMass: T;
                                 xHinge, vHinge: SVec3[T]; carrierMass: T;
                                 gravity: SVec3[T]; length, dampCoef, h: T): BobStepResult[T] =
  ## One substep of a point-mass pendulum on a moving hinge (symplectic Euler + SHAKE).
  ## 1. Kick under gravity: v += g*h.
  ## 2. Tangential relative-velocity damping impulse -min(dampCoef*h, 1)*mu*v_t about
  ##    the current bob-hinge direction (dampCoef = 2*gamma*omega gives amplitude
  ##    decay exp(-gamma*omega*t)).
  ## 3. SHAKE impulse along the current bob-hinge direction, solved exactly so that the
  ##    predicted distance after the drift equals length (reduced mass mu of bob and
  ##    carrier; carrierMass <= 0 means an immovable carrier; the carrier's predicted
  ##    motion is translational).
  ## 4. Drift x += h*v.
  ## The carrier must receive -impulse at appliedAt (the pre-drift bob position).
  if not (bobMass > T(0)) or not (h > T(0)):
    return BobStepResult[T](appliedAt: xBob)
  vBob = add3(vBob, scale3(gravity, h))
  let mu = if carrierMass > T(0): bobMass * carrierMass / (bobMass + carrierMass) else: bobMass
  let invCarrier = if carrierMass > T(0): T(1) / carrierMass else: T(0)
  let d0 = sub3(xBob, xHinge)
  let len0 = sqrt(dot3(d0, d0))
  var jTot: SVec3[T] = [T(0), T(0), T(0)]
  if len0 > T(0):
    let n = scale3(d0, T(1) / len0)
    var vh = vHinge
    let c = min(max(dampCoef, T(0)) * h, T(1))
    if c > T(0):
      let vrel = sub3(vBob, vh)
      let vt = sub3(vrel, scale3(n, dot3(vrel, n)))
      let jd = scale3(vt, -c * mu)
      vBob = add3(vBob, scale3(jd, T(1) / bobMass))
      vh = sub3(vh, scale3(jd, invCarrier))
      jTot = jd
    let dp = sub3(add3(xBob, scale3(vBob, h)), add3(xHinge, scale3(vh, h)))
    let b = dot3(dp, n)
    let dpl2 = dot3(dp, dp)
    result.lengthError = sqrt(dpl2) - length
    let disc = b * b - dpl2 + length * length
    let s = if disc >= T(0): (if b >= T(0): -b + sqrt(disc) else: -b - sqrt(disc)) else: -b
    let jv = scale3(n, s * mu / h)
    vBob = add3(vBob, scale3(jv, T(1) / bobMass))
    jTot = add3(jTot, jv)
  result.impulse = jTot
  result.appliedAt = xBob
  xBob = add3(xBob, scale3(vBob, h))
