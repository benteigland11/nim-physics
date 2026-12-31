## Pure-Nim, zero-dependency generic 3D vehicle tire and terramechanics kernels.
##
## Coordinate convention (right-handed Y-up contact-patch frame):
##   +X : wheel forward tangent
##   +Y : ground outward normal
##   +Z : wheel right tangent (eX x eY)
##
## All procedures are pure `func`s generic over `T: SomeFloat` (`float32` and `float64`)
## with zero heap allocations and zero external dependencies.

import std/math

type
  PacejkaParams*[T: SomeFloat] = object
    fz0*: T        ## Nominal vertical load [N]
    r0*: T         ## Unloaded tire radius [m]
    pCx1*, pDx1*, pDx2*, pEx1*: T
    pKx1*, pKx2*, pKx3*: T
    pCy1*, pDy1*, pDy2*, pEy1*: T
    pKy1*, pKy2*, kYgamma*: T
    rBx1*, rBx2*, cXa*: T
    rBy1*, rBy2*, rBy3*, cYk*: T
    qBz1*, qCz1*, qDz1*, qEz1*: T
    qBr1*, qDr1*: T
    sigmaKappa*, sigmaAlpha*: T
    vLow*, vDamp*: T
    cLowX*, cLowY*: T
    cRoll*: T

  TireTransientState*[T: SomeFloat] = object
    u*, v*: T

  TireOutput*[T: SomeFloat] = object
    fx*, fy*, mz*: T
    kappaEff*, alphaEff*: T
    gxAlpha*, gyKappa*, trail*: T
    spinCompliance*: T ## d(omega)/d(driveTorque) before the brake clamp [rad/(s*N*m)]; zero for force-only evaluations

  SoilParams*[T: SomeFloat] = object
    kc*, kPhi*, n*: T
    c*, phi*, kShear*: T
    c1*, c2*, kappaExit*: T

  TerramechOutput*[T: SomeFloat] = object
    sinkage*, theta1*, theta2*, thetaM*: T
    verticalLoad*, drawbarPull*, compactionRes*, driveTorque*, lateralForce*: T
    iters*: int
    saturated*: bool

  DifferentialKind* = enum
    dkOpen
    dkLimitedSlip
    dkTorsen

func defaultPassengerTire*[T: SomeFloat](): PacejkaParams[T] =
  ## Standard passenger car radial tire (nominal load 4000 N, radius 0.32 m).
  PacejkaParams[T](
    fz0: T(4000.0), r0: T(0.32),
    pCx1: T(1.65), pDx1: T(1.05), pDx2: T(-0.08), pEx1: T(-0.5),
    pKx1: T(21.5), pKx2: T(-0.15), pKx3: T(0.0),
    pCy1: T(1.30), pDy1: T(1.00), pDy2: T(-0.08), pEy1: T(-0.5),
    pKy1: T(15.0), pKy2: T(1.6), kYgamma: T(0.15),
    rBx1: T(12.35), rBx2: T(-10.77), cXa: T(1.09),
    rBy1: T(6.46), rBy2: T(4.20), rBy3: T(0.0), cYk: T(1.08),
    qBz1: T(8.96), qCz1: T(1.18), qDz1: T(0.11), qEz1: T(-1.60),
    qBr1: T(10.0), qDr1: T(0.008),
    sigmaKappa: T(0.18), sigmaAlpha: T(0.30),
    vLow: T(0.5), vDamp: T(2.5),
    cLowX: T(400.0), cLowY: T(400.0),
    cRoll: T(0.012),
  )

func sportTire*[T: SomeFloat](): PacejkaParams[T] =
  ## High-grip performance tire with stiffer cornering and shorter relaxation lengths.
  PacejkaParams[T](
    fz0: T(4200.0), r0: T(0.33),
    pCx1: T(1.70), pDx1: T(1.25), pDx2: T(-0.10), pEx1: T(-0.35),
    pKx1: T(26.0), pKx2: T(-0.18), pKx3: T(0.0),
    pCy1: T(1.35), pDy1: T(1.20), pDy2: T(-0.10), pEy1: T(-0.35),
    pKy1: T(19.0), pKy2: T(1.5), kYgamma: T(0.18),
    rBx1: T(13.0), rBx2: T(-11.0), cXa: T(1.09),
    rBy1: T(7.2), rBy2: T(4.5), rBy3: T(0.0), cYk: T(1.08),
    qBz1: T(9.5), qCz1: T(1.18), qDz1: T(0.12), qEz1: T(-1.40),
    qBr1: T(10.0), qDr1: T(0.010),
    sigmaKappa: T(0.14), sigmaAlpha: T(0.22),
    vLow: T(0.5), vDamp: T(2.5),
    cLowX: T(450.0), cLowY: T(450.0),
    cRoll: T(0.010),
  )

func apolloLunarSoil*[T: SomeFloat](): SoilParams[T] =
  ## Apollo lunar regolith Bekker-Wong-Reece parameters (Carrier et al. / Wong).
  SoilParams[T](
    kc: T(1400.0), kPhi: T(820_000.0), n: T(1.0),
    c: T(170.0), phi: T(35.0 * PI / 180.0), kShear: T(0.018),
    c1: T(0.18), c2: T(0.32), kappaExit: T(0.0),
  )

func drySandSoil*[T: SomeFloat](): SoilParams[T] =
  ## Dry sand terrain parameters (Wong 2001).
  SoilParams[T](
    kc: T(990.0), kPhi: T(1_528_000.0), n: T(1.1),
    c: T(1040.0), phi: T(28.0 * PI / 180.0), kShear: T(0.025),
    c1: T(0.18), c2: T(0.32), kappaExit: T(0.0),
  )

func sandyLoamSoil*[T: SomeFloat](): SoilParams[T] =
  ## Sandy loam terrain parameters (Wong 2001).
  SoilParams[T](
    kc: T(5270.0), kPhi: T(1_515_000.0), n: T(0.7),
    c: T(1720.0), phi: T(29.0 * PI / 180.0), kShear: T(0.025),
    c1: T(0.18), c2: T(0.32), kappaExit: T(0.0),
  )

func phi1Neg[T: SomeFloat](x: T): T {.inline.} =
  ## Exact exponential integrator kernel (1 - exp(-x)) / x with Taylor branch near 0.
  if x < T(1e-5):
    T(1.0) - x * (T(0.5) - x * (T(1.0 / 6.0) - x * T(1.0 / 24.0)))
  else:
    (T(1.0) - exp(-x)) / x

func magicFormula[T: SomeFloat](x, B, C, D, E: T): T {.inline.} =
  let bx = B * x
  D * sin(C * arctan(bx - E * (bx - arctan(bx))))

func evalPacejkaLinearStiffness*[T: SomeFloat](
  p: PacejkaParams[T];
  fz: T;
): tuple[kx, ky: T] {.inline.} =
  ## Linear longitudinal (Kx) and cornering (Ky) tire stiffnesses [N/rad] at load fz.
  if fz <= T(0.0):
    return (T(0.0), T(0.0))
  let dfz = clamp((fz - p.fz0) / max(p.fz0, T(1.0)), T(-0.95), T(3.0))
  let kx = fz * (p.pKx1 + p.pKx2 * dfz) * exp(p.pKx3 * dfz)
  let ky = p.pKy1 * p.fz0 * sin(T(2.0) * arctan(fz / max(p.pKy2 * p.fz0, T(1.0))))
  (kx, ky)

func peakForces[T: SomeFloat](p: PacejkaParams[T]; fz: T): tuple[dx, dy: T] {.inline.} =
  ## Most the contact patch can push at load fz: the half-axes of the friction ellipse [N].
  let dfz = clamp((fz - p.fz0) / max(p.fz0, T(1.0)), T(-0.95), T(3.0))
  (max(T(0.05), p.pDx1 + p.pDx2 * dfz) * fz, max(T(0.05), p.pDy1 + p.pDy2 * dfz) * fz)

func evalPacejkaCombined*[T: SomeFloat](
  p: PacejkaParams[T];
  fz, kappa, alpha, gamma: T;
  clampEllipse: bool = true;
): TireOutput[T] =
  ## Pacejka MF5.2/6.1 combined-slip tire evaluation in right-handed Y-up contact frame.
  ## Returns longitudinal force fx, lateral force fy, and restoring aligning torque mz = +trail * fy + mzr.
  if fz <= T(0.0):
    return TireOutput[T]()
  let (dx, dy) = peakForces(p, fz)
  let cx = max(p.pCx1, T(0.1))
  let cy = max(p.pCy1, T(0.1))

  let (kx, ky) = evalPacejkaLinearStiffness(p, fz)
  let bx = kx / max(cx * dx, T(1e-6))
  let by = ky / max(cy * dy, T(1e-6))

  let fx0 = magicFormula(kappa, bx, cx, dx, p.pEx1)
  let fy0 = -magicFormula(alpha, by, cy, dy, p.pEy1) + p.kYgamma * fz * gamma

  let bXa = p.rBx1 * cos(arctan(p.rBx2 * kappa))
  let gXa = max(T(0.0), cos(p.cXa * arctan(bXa * alpha)))
  let bYk = p.rBy1 * cos(arctan(p.rBy2 * (alpha - p.rBy3)))
  let gYk = max(T(0.0), cos(p.cYk * arctan(bYk * kappa)))

  var fx = gXa * fx0
  var fy = gYk * fy0

  if clampEllipse:
    let e = hypot(fx / max(dx, T(1e-6)), fy / max(dy, T(1e-6)))
    if e > T(1.0):
      let invE = T(1.0) / e
      fx *= invE
      fy *= invE

  let dt = p.qDz1 * fz * p.r0 / max(p.fz0, T(1.0))
  let btAlpha = p.qBz1 * alpha
  let trail = dt * cos(p.qCz1 * arctan(btAlpha - p.qEz1 * (btAlpha - arctan(btAlpha)))) * cos(alpha)
  let mzr = p.qDr1 * fz * p.r0 * gamma * cos(arctan(p.qBr1 * alpha))
  let mz = trail * fy + mzr

  TireOutput[T](
    fx: fx, fy: fy, mz: mz,
    kappaEff: kappa, alphaEff: alpha,
    gxAlpha: gXa, gyKappa: gYk, trail: trail,
  )

func frictionEllipseOverload[T: SomeFloat](fx, fy, dx, dy: T; clampEllipse: bool): T {.inline.} =
  if clampEllipse: max(T(1.0), hypot(fx / max(dx, T(1e-6)), fy / max(dy, T(1e-6))))
  else: T(1.0)

func stepRelaxationAndWheelSpin*[T: SomeFloat](
  state: var TireTransientState[T];
  omega: var T;
  p: PacejkaParams[T];
  fz, vx, vz, rEff, wheelInertia, camber, driveTorque, brakeTorque, h: T;
  gravityMag: T = T(9.81);
  clampEllipse: bool = true;
): TireOutput[T] =
  ## Coupled exponential relaxation-length carcass solver + linearized implicit wheel-spin update,
  ## exact Coulomb brake clamp, and gravity-agnostic Pacejka Ch. 7 low-speed carcass damping.
  ## With clampEllipse the damping shares the tire's friction ellipse: it settles a parked
  ## car but never gives a spinning or sliding tire more grip than it has.
  if fz <= T(0.0) or h <= T(0.0):
    return TireOutput[T]()

  let iW = max(wheelInertia, T(1e-4))
  let absVx = abs(vx)
  let sigK = max(p.sigmaKappa, T(1e-3))
  let sigA = max(p.sigmaAlpha, T(1e-3))
  let ax = absVx / sigK
  let ay = absVx / sigA
  let alphaU = h * phi1Neg(ax * h)
  let alphaV = h * phi1Neg(ay * h)
  let expAx = exp(-ax * h)
  let expAy = exp(-ay * h)

  # Lateral carcass deflection (independent of wheel spin omega)
  let vNext = state.v * expAy + vz * alphaV
  let alphaEff = arctan(vNext / sigA)

  # Cosine-faded low-speed carcass damping weight
  let wDamp =
    if absVx < p.vDamp:
      T(0.5) * (T(1.0) + cos(T(PI) * absVx / max(p.vDamp, T(1e-6))))
    else:
      T(0.0)

  # The friction ellipse holds for slip and damping together
  let (dx, dy) = peakForces(p, fz)
  # Gravity-agnostic Pacejka Ch. 7 load-scaled implicit carcass damping
  let (kxLin, kyLin) = evalPacejkaLinearStiffness(p, fz)
  let gMag = max(gravityMag, T(0.1))
  let mWheelEff = max(fz / gMag, T(0.5))
  let cCritX = T(1.2) * sqrt(mWheelEff * kxLin / sigK)
  let cCritY = T(1.2) * sqrt(mWheelEff * kyLin / sigA)
  let cEffX = max(p.cLowX, cCritX) * wDamp
  let cEffY = max(p.cLowY, cCritY) * wDamp
  let cStepX = cEffX / (T(1.0) + cEffX * h / mWheelEff)
  let fyDamp = -(cEffY * vz) / (T(1.0) + cEffY * h / mWheelEff)

  # Linearized implicit coupled (omega, u) update. The wheel feels the force the road gets.
  let uFree = state.u * expAx - vx * alphaU
  let uCur = uFree + alphaU * rEff * omega
  let kCur = uCur / sigK
  let outCur = evalPacejkaCombined(p, fz, kCur, alphaEff, camber, clampEllipse)
  let fxWant = outCur.fx + cStepX * (omega * rEff - vx)
  let overCur = frictionEllipseOverload(fxWant, outCur.fy + fyDamp, dx, dy, clampEllipse)
  let fxCur = fxWant / overCur

  let dkTest = T(1e-3)
  let outPlus = evalPacejkaCombined(p, fz, kCur + dkTest, alphaEff, camber, clampEllipse)
  let dFxDk = max(T(0.0), (outPlus.fx - outCur.fx) / dkTest)
  let kTan = max(dFxDk, T(0.15) * kxLin * outCur.gxAlpha)
  let dFxDw = (kTan / sigK) * alphaU * rEff + (if overCur > T(1.0): T(0.0) else: cStepX * rEff)

  let tauRR = p.cRoll * fz * rEff * (
    if abs(omega) > T(1e-4):
      (if omega > T(0.0): T(1.0) else: T(-1.0))
    else:
      omega / T(1e-4)
  )

  let denomW = iW + h * rEff * dFxDw
  var wNext = omega + h * (driveTorque - fxCur * rEff - tauRR) / denomW

  # Exact Coulomb brake impulse clamp (prevents brake chatter / sign reversal)
  let dBrake = (h / iW) * max(brakeTorque, T(0.0))
  if abs(wNext) <= dBrake:
    wNext = T(0.0)
  else:
    wNext -= (if wNext > T(0.0): dBrake else: -dBrake)

  let uNext = uFree + alphaU * rEff * wNext
  state.u = uNext
  state.v = vNext
  omega = wNext

  let kFinal = uNext / sigK
  let outFinal = evalPacejkaCombined(p, fz, kFinal, alphaEff, camber, clampEllipse)

  let fxSum = outFinal.fx + cStepX * (wNext * rEff - vx)
  let fySum = outFinal.fy + fyDamp
  let over = frictionEllipseOverload(fxSum, fySum, dx, dy, clampEllipse)

  TireOutput[T](
    fx: fxSum / over,
    fy: fySum / over,
    mz: outFinal.mz,
    kappaEff: kFinal,
    alphaEff: alphaEff,
    gxAlpha: outFinal.gxAlpha,
    gyKappa: outFinal.gyKappa,
    trail: outFinal.trail,
    spinCompliance: h / denomW,
  )

# 8-point Gauss-Legendre nodes and weights on [-1, 1]
const
  Gl8X = [
    -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
     0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623
  ]
  Gl8W = [
     0.10122853629037626,  0.22238103445337447,  0.31370664587788729,  0.36268378337836198,
     0.36268378337836198,  0.31370664587788729,  0.22238103445337447,  0.10122853629037626
  ]

func bekkerSmallSinkage*[T: SomeFloat](
  soil: SoilParams[T];
  radius, width, load: T;
): tuple[z0, rc: T] =
  ## Classical Bekker closed-form small-sinkage estimate (z0) and compaction resistance (rc).
  if load <= T(0.0) or radius <= T(0.0) or width <= T(0.0):
    return (T(0.0), T(0.0))
  let keq = soil.kc / max(width, T(1e-6)) + soil.kPhi
  let denom = (T(3.0) - soil.n) * (soil.kc + width * soil.kPhi) * sqrt(T(2.0) * radius)
  let z0 = pow(T(3.0) * load / max(denom, T(1e-9)), T(2.0) / (T(2.0) * soil.n + T(1.0)))
  let rc = width * keq / (soil.n + T(1.0)) * pow(z0, soil.n + T(1.0))
  (z0, rc)

func evalWongReeceAtSinkage[T: SomeFloat](
  soil: SoilParams[T];
  radius, width, z, slip, alpha: T;
  includeShear: bool = true;
): TerramechOutput[T] =
  if z <= T(0.0):
    return TerramechOutput[T]()
  let zClamp = min(z, radius * T(0.95))
  let theta1 = arccos(clamp(T(1.0) - zClamp / radius, T(-0.9999), T(1.0)))
  let theta2 = -soil.kappaExit * theta1
  let sAbs = clamp(abs(slip), T(0.0), T(1.0))
  let thetaM = clamp((soil.c1 + soil.c2 * sAbs) * theta1, theta2 + T(1e-5), theta1 - T(1e-5))

  let keq = soil.kc / max(width, T(1e-6)) + soil.kPhi
  let rn = pow(radius, soil.n)
  let cosT1 = cos(theta1)
  let tanPhi = tan(soil.phi)
  let tanAlpha = tan(clamp(alpha, T(-1.2), T(1.2)))
  let invK = T(1.0) / max(soil.kShear, T(1e-6))
  let sClamped = clamp(slip, T(-1.0), T(1.0))

  var wSum = T(0.0)
  var dpSum = T(0.0)
  var rcSum = T(0.0)
  var twSum = T(0.0)
  var fySum = T(0.0)

  template evalArc(a, b: T; isFront: bool) =
    let mid = T(0.5) * (a + b)
    let half = T(0.5) * (b - a)
    if half > T(1e-9):
      for gi in 0 ..< 8:
        let th = mid + half * T(Gl8X[gi])
        let wt = half * T(Gl8W[gi])
        let thEff =
          if isFront:
            th
          else:
            theta1 - (th - theta2) / max(thetaM - theta2, T(1e-6)) * (theta1 - thetaM)
        let dCos = max(T(0.0), cos(thEff) - cosT1)
        let sigma = keq * rn * pow(dCos, soil.n)
        var tauX = T(0.0)
        var tauY = T(0.0)
        if includeShear:
          let jx = radius * ((theta1 - th) - (T(1.0) - sClamped) * (sin(theta1) - sin(th)))
          let jy = radius * (T(1.0) - sClamped) * (theta1 - th) * tanAlpha
          let jNorm = hypot(jx, jy)
          let tauMag = (soil.c + sigma * tanPhi) * (T(1.0) - exp(-jNorm * invK))
          if jNorm > T(1e-12):
            tauX = tauMag * (jx / jNorm)
            tauY = tauMag * (jy / jNorm)
        let sTh = sin(th)
        let cTh = cos(th)
        wSum += wt * (sigma * cTh + tauX * sTh)
        dpSum += wt * (tauX * cTh - sigma * sTh)
        rcSum += wt * (sigma * sTh)
        twSum += wt * tauX
        fySum += wt * (-tauY)

  evalArc(thetaM, theta1, true)
  evalArc(theta2, thetaM, false)

  let rb = radius * width
  TerramechOutput[T](
    sinkage: zClamp,
    theta1: theta1, theta2: theta2, thetaM: thetaM,
    verticalLoad: rb * wSum,
    drawbarPull: rb * dpSum,
    compactionRes: rb * rcSum,
    driveTorque: rb * radius * twSum,
    lateralForce: rb * fySum,
    iters: 0,
    saturated: false,
  )

func evalBekkerWongReece*[T: SomeFloat](
  soil: SoilParams[T];
  radius, width, targetLoad, slip, alpha: T;
  includeShear: bool = true;
): TerramechOutput[T] =
  ## Bekker-Wong-Reece rigid-wheel deformable-soil solver using 8-point Gauss-Legendre
  ## contact-arc quadrature, bracketed Newton sinkage root finding, and early saturation guard.
  if targetLoad <= T(0.0) or radius <= T(0.0) or width <= T(0.0):
    return TerramechOutput[T]()

  let zHi = radius * T(0.95)
  let (z0, _) = bekkerSmallSinkage(soil, radius, width, targetLoad)

  # Early saturation guard: avoid burning 16 Newton iterations on bottomed-out loads
  if z0 >= radius * T(0.85):
    var resMax = evalWongReeceAtSinkage(soil, radius, width, zHi, slip, alpha, includeShear)
    if resMax.verticalLoad <= targetLoad:
      resMax.iters = 1
      resMax.saturated = true
      return resMax

  var z = clamp(z0, radius * T(1e-5), radius * T(0.85))
  var zLo = T(0.0)
  var zUpper = zHi
  let tol = when T is float64: T(1e-11) else: T(1e-5)
  let relStep = when T is float64: T(1e-6) else: T(1e-3)

  var res = evalWongReeceAtSinkage(soil, radius, width, z, slip, alpha, includeShear)
  for it in 1 .. 16:
    res.iters = it
    let err = res.verticalLoad - targetLoad
    if abs(err) <= tol * max(targetLoad, T(1.0)):
      return res
    if err < T(0.0):
      zLo = z
    else:
      zUpper = z
    let dz = max(z * relStep, radius * T(1e-7))
    let wP = evalWongReeceAtSinkage(soil, radius, width, min(z + dz, zUpper), slip, alpha, includeShear).verticalLoad
    let wM = evalWongReeceAtSinkage(soil, radius, width, max(z - dz, zLo), slip, alpha, includeShear).verticalLoad
    let dw = (wP - wM) / max(min(z + dz, zUpper) - max(z - dz, zLo), T(1e-12))
    var zNext: T
    if dw > T(1e-9):
      zNext = z - err / dw
      if zNext <= zLo or zNext >= zUpper:
        zNext = T(0.5) * (zLo + zUpper)
    else:
      zNext = T(0.5) * (zLo + zUpper)
    z = zNext
    res = evalWongReeceAtSinkage(soil, radius, width, z, slip, alpha, includeShear)

  # Post-loop saturation check for borderline cases where shear reduced max capacity below targetLoad
  if res.verticalLoad < targetLoad * (T(1.0) - tol):
    var resMax = evalWongReeceAtSinkage(soil, radius, width, zHi, slip, alpha, includeShear)
    if resMax.verticalLoad <= targetLoad:
      resMax.iters = res.iters
      resMax.saturated = true
      return resMax
  res

func evalAckermann*[T: SomeFloat](
  steerAngle, wheelbase, trackWidth, ackermannFactor: T;
): tuple[left, right: T] {.inline.} =
  ## Ackermann steering angles (left, right) for +X forward, +Y up, +Z right (+steerAngle turns left).
  if abs(steerAngle) < T(1e-9):
    return (T(0.0), T(0.0))
  let sgn = if steerAngle > T(0.0): T(1.0) else: T(-1.0)
  let td = tan(abs(steerAngle))
  let halfT = T(0.5) * ackermannFactor * trackWidth * td
  let dIn = arctan(wheelbase * td / max(wheelbase - halfT, T(1e-3)))
  let dOut = arctan(wheelbase * td / (wheelbase + halfT))
  if sgn > T(0.0):
    (dIn, dOut)
  else:
    (-dOut, -dIn)

func evalDifferential*[T: SomeFloat](
  kind: DifferentialKind;
  totalTorque, omegaL, omegaR, lockFactor, torsenBias: T;
): tuple[tauL, tauR: T] {.inline.} =
  ## Axle torque split for Open, viscous Limited-Slip, and Torsen differentials.
  case kind
  of dkOpen:
    (T(0.5) * totalTorque, T(0.5) * totalTorque)
  of dkLimitedSlip:
    let dTau = clamp(lockFactor * (omegaL - omegaR), -T(0.5) * abs(totalTorque), T(0.5) * abs(totalTorque))
    (T(0.5) * totalTorque - dTau, T(0.5) * totalTorque + dTau)
  of dkTorsen:
    let bias = max(torsenBias, T(1.0))
    let dW = omegaL - omegaR
    let blend = tanh(dW * T(2.0))
    let fracSlow = bias / (bias + T(1.0))
    let fracL = T(0.5) + (T(0.5) - fracSlow) * blend
    (totalTorque * fracL, totalTorque * (T(1.0) - fracL))
