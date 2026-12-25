## Cycle 197 (Slot 1) Live World-Coupling Prototype:
## End-to-End 3D PhysicsWorld[T] Multi-Axle Vehicle Coupling, Zero-Alloc wheelRaycastNoAlloc,
## Coupled Implicit Wheel-Spin + Relaxation-Length Carcass Solver, Asymmetric Suspension + ARB,
## Pacejka MF5.2/6.1 + Bekker-Wong-Reece HeightField Rover & Newton-III Dynamic Bridge Verification.

import std/[math, strformat]
import nim_physics
import nim_physics/collision/queries as qmod

# =============================================================================
# 1. Core Tire & Terramechanics Math (from Slot 0 / upcoming universal-vehicle-tire3d-nim)
# =============================================================================

type
  PacejkaParams*[T: SomeFloat] = object
    fz0*, r0*: T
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

  SoilParams*[T: SomeFloat] = object
    kc*, kPhi*, n*: T
    c*, phi*, kShear*: T
    c1*, c2*, kappaExit*: T

  TerramechOutput*[T: SomeFloat] = object
    sinkage*, theta1*, theta2*, thetaM*: T
    verticalLoad*, drawbarPull*, compactionRes*, driveTorque*, lateralForce*: T
    iters*: int

  DifferentialKind* = enum
    dkOpen
    dkLimitedSlip
    dkTorsen

func defaultPassengerTire*[T: SomeFloat](): PacejkaParams[T] =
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

func apolloLunarSoil*[T: SomeFloat](): SoilParams[T] =
  SoilParams[T](
    kc: T(1400.0), kPhi: T(820_000.0), n: T(1.0),
    c: T(170.0), phi: T(35.0 * PI / 180.0), kShear: T(0.018),
    c1: T(0.18), c2: T(0.32), kappaExit: T(0.0),
  )

func phi1Neg[T: SomeFloat](x: T): T {.inline.} =
  if x < T(1e-5):
    T(1.0) - x * (T(0.5) - x * (T(1.0 / 6.0) - x * T(1.0 / 24.0)))
  else:
    (T(1.0) - exp(-x)) / x

func magicFormula[T: SomeFloat](x, B, C, D, E: T): T {.inline.} =
  let bx = B * x
  D * sin(C * arctan(bx - E * (bx - arctan(bx))))

func evalPacejkaCombined*[T: SomeFloat](
  p: PacejkaParams[T];
  fz, kappa, alpha, gamma: T;
  clampEllipse: bool = false;
): TireOutput[T] =
  if fz <= T(0.0):
    return TireOutput[T]()
  let dfz = clamp((fz - p.fz0) / max(p.fz0, T(1.0)), T(-0.95), T(3.0))
  let muX = max(T(0.05), p.pDx1 + p.pDx2 * dfz)
  let muY = max(T(0.05), p.pDy1 + p.pDy2 * dfz)
  let dx = muX * fz
  let dy = muY * fz
  let cx = max(p.pCx1, T(0.1))
  let cy = max(p.pCy1, T(0.1))

  let kx = fz * (p.pKx1 + p.pKx2 * dfz) * exp(p.pKx3 * dfz)
  let ky = p.pKy1 * p.fz0 * sin(T(2.0) * arctan(fz / max(p.pKy2 * p.fz0, T(1.0))))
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
  let mz = trail * fy + mzr  # Y-up right-handed (+X fwd, +Y up, +Z right): (-t*eX) x (fy*eZ) = +t*fy*eY (restoring!)

  TireOutput[T](
    fx: fx, fy: fy, mz: mz,
    kappaEff: kappa, alphaEff: alpha,
    gxAlpha: gXa, gyKappa: gYk, trail: trail,
  )

func evalPacejkaLinearStiffness[T: SomeFloat](
  p: PacejkaParams[T];
  fz: T;
): tuple[kx, ky: T] {.inline.} =
  if fz <= T(0.0):
    return (T(0.0), T(0.0))
  let dfz = clamp((fz - p.fz0) / max(p.fz0, T(1.0)), T(-0.95), T(3.0))
  let kx = fz * (p.pKx1 + p.pKx2 * dfz) * exp(p.pKx3 * dfz)
  let ky = p.pKy1 * p.fz0 * sin(T(2.0) * arctan(fz / max(p.pKy2 * p.fz0, T(1.0))))
  (kx, ky)

# 8-point Gauss-Legendre nodes/weights on [-1, 1]
const
  GL8_X = [
    -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
     0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623
  ]
  GL8_W = [
     0.10122853629037626,  0.22238103445337447,  0.31370664587788729,  0.36268378337836198,
     0.36268378337836198,  0.31370664587788729,  0.22238103445337447,  0.10122853629037626
  ]

func bekkerSmallSinkage[T: SomeFloat](soil: SoilParams[T]; radius, width, load: T): tuple[z0, rc: T] =
  if load <= T(0.0):
    return (T(0.0), T(0.0))
  let keq = soil.kc / max(width, T(1e-6)) + soil.kPhi
  let denom = (T(3.0) - soil.n) * (soil.kc + width * soil.kPhi) * sqrt(T(2.0) * radius)
  let z0 = pow(T(3.0) * load / max(denom, T(1e-9)), T(2.0) / (T(2.0) * soil.n + T(1.0)))
  let rc = width * keq / (soil.n + T(1.0)) * pow(z0, soil.n + T(1.0))
  (z0, rc)

func evalWongReeceAtSinkage[T: SomeFloat](
  soil: SoilParams[T];
  radius, width, z, slip, alpha: T;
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
        let th = mid + half * T(GL8_X[gi])
        let wt = half * T(GL8_W[gi])
        let thEff =
          if isFront:
            th
          else:
            theta1 - (th - theta2) / max(thetaM - theta2, T(1e-6)) * (theta1 - thetaM)
        let dCos = max(T(0.0), cos(thEff) - cosT1)
        let sigma = keq * rn * pow(dCos, soil.n)
        let jx = radius * ((theta1 - th) - (T(1.0) - sClamped) * (sin(theta1) - sin(th)))
        let jy = radius * (T(1.0) - sClamped) * (theta1 - th) * tanAlpha
        let jNorm = hypot(jx, jy)
        let tauMag = (soil.c + sigma * tanPhi) * (T(1.0) - exp(-jNorm * invK))
        var tauX = T(0.0)
        var tauY = T(0.0)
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
  )

func evalBekkerWongReece*[T: SomeFloat](
  soil: SoilParams[T];
  radius, width, targetLoad, slip, alpha: T;
): TerramechOutput[T] =
  if targetLoad <= T(0.0):
    return TerramechOutput[T]()
  let (z0, _) = bekkerSmallSinkage(soil, radius, width, targetLoad)
  var z = clamp(z0, radius * T(1e-5), radius * T(0.85))
  var zLo = T(0.0)
  var zHi = radius * T(0.95)
  let tol = when T is float64: T(1e-11) else: T(1e-5)
  let relStep = when T is float64: T(1e-6) else: T(1e-3)

  var res = evalWongReeceAtSinkage(soil, radius, width, z, slip, alpha)
  for it in 1 .. 16:
    res.iters = it
    let err = res.verticalLoad - targetLoad
    if abs(err) <= tol * max(targetLoad, T(1.0)):
      return res
    if err < T(0.0):
      zLo = z
    else:
      zHi = z
    let dz = max(z * relStep, radius * T(1e-7))
    let wP = evalWongReeceAtSinkage(soil, radius, width, min(z + dz, zHi), slip, alpha).verticalLoad
    let wM = evalWongReeceAtSinkage(soil, radius, width, max(z - dz, zLo), slip, alpha).verticalLoad
    let dw = (wP - wM) / max(min(z + dz, zHi) - max(z - dz, zLo), T(1e-12))
    var zNext: T
    if dw > T(1e-9):
      zNext = z - err / dw
      if zNext <= zLo or zNext >= zHi:
        zNext = T(0.5) * (zLo + zHi)
    else:
      zNext = T(0.5) * (zLo + zHi)
    z = zNext
    res = evalWongReeceAtSinkage(soil, radius, width, z, slip, alpha)
  res

func evalAckermann*[T: SomeFloat](
  steerAngle, wheelbase, trackWidth, ackermannFactor: T;
): tuple[left, right: T] {.inline.} =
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

# =============================================================================
# 2. Zero-Allocation World Wheel Raycast (using queries.raycastNoAlloc)
# =============================================================================

type
  WheelRayHit*[T: SomeFloat] = object
    hit*: bool
    body*: BodyHandle
    denseIdx*: int32
    fraction*: T
    point*: Vec3[T]
    normal*: Vec3[T]

  WheelRayCtx[T: SomeFloat] = object
    worldPtr: ptr PhysicsWorld[T]
    origin: Vec3[T]
    dir: Vec3[T]
    ignoreBody: BodyHandle
    best: WheelRayHit[T]

func liveBodyPose[T: SomeFloat](w: PhysicsWorld[T]; idx: int): tuple[pos: Vec3[T], rot: Quat[T]] {.inline.} =
  let posCur = w.arena.sims[idx].pos + w.arena.states[idx].deltaPos
  let dRot = w.arena.states[idx].deltaRotVec
  let rotCur =
    if lengthSq(dRot) > T(0.0):
      normalize(quatFromRotationVector(dRot) * w.arena.sims[idx].rot)
    else:
      w.arena.sims[idx].rot
  (posCur, rotCur)

func liveInvInertiaWorld[T: SomeFloat](w: PhysicsWorld[T]; idx: int; rot: Quat[T]): Mat3[T] {.inline.} =
  let d = w.arena.sims[idx].invInertiaBody
  inertiaWorldInv(diagonalInertia(d.x, d.y, d.z), toMat3(rot))

proc wheelRayCb[T: SomeFloat](userId: int32; curMax: T; ctxPtr: pointer): T {.nimcall, gcsafe.} =
  let ctx = cast[ptr WheelRayCtx[T]](ctxPtr)
  let w = ctx.worldPtr
  let idx = int(userId)
  let sim = unsafeAddr w[].arena.sims[idx]
  if sim[].handle == ctx.ignoreBody:
    return curMax
  let xf =
    if sim[].kind == btDynamic:
      let p = liveBodyPose(w[], idx)
      transform(p.rot, p.pos)
    else:
      transform(sim[].rot, sim[].pos)
  case sim[].colliderKind
  of ckConvex:
    let h = raycastShape(ctx.origin, ctx.dir, sim[].shape, xf, curMax)
    if h.hit and h.fraction < ctx.best.fraction:
      ctx.best = WheelRayHit[T](
        hit: true, body: sim[].handle, denseIdx: userId,
        fraction: h.fraction, point: h.point, normal: h.normal,
      )
      return h.fraction
  of ckTriMesh:
    let invXf = inverse(xf)
    let lOrig = transformPoint(invXf, ctx.origin)
    let lDir = transformVector(invXf, ctx.dir)
    let h = raycastTriMesh(w[].staticMeshes[int(sim[].staticColliderIdx)], lOrig, lDir, curMax)
    if h.hit and h.fraction < ctx.best.fraction:
      ctx.best = WheelRayHit[T](
        hit: true, body: sim[].handle, denseIdx: userId,
        fraction: h.fraction,
        point: transformPoint(xf, h.point),
        normal: normalizeSafe(transformVector(xf, h.normal)),
      )
      return h.fraction
  of ckHeightField:
    let invXf = inverse(xf)
    let lOrig = transformPoint(invXf, ctx.origin)
    let lDir = transformVector(invXf, ctx.dir)
    let h = raycastHeightField(w[].heightFields[int(sim[].staticColliderIdx)], lOrig, lDir, curMax)
    if h.hit and h.fraction < ctx.best.fraction:
      ctx.best = WheelRayHit[T](
        hit: true, body: sim[].handle, denseIdx: userId,
        fraction: h.fraction,
        point: transformPoint(xf, h.point),
        normal: normalizeSafe(transformVector(xf, h.normal)),
      )
      return h.fraction
  of ckCompound:
    let h = raycastCompound(w[].compounds[int(sim[].staticColliderIdx)], xf, ctx.origin, ctx.dir, curMax)
    if h.hit and h.fraction < ctx.best.fraction:
      ctx.best = WheelRayHit[T](
        hit: true, body: sim[].handle, denseIdx: userId,
        fraction: h.fraction, point: h.point, normal: h.normal,
      )
      return h.fraction
  curMax

proc wheelRaycastNoAlloc*[T: SomeFloat](
  w: PhysicsWorld[T];
  origin, dir: Vec3[T];
  maxFraction: T;
  ignoreBody: BodyHandle;
): WheelRayHit[T] =
  var ctx = WheelRayCtx[T](
    worldPtr: unsafeAddr w,
    origin: origin,
    dir: dir,
    ignoreBody: ignoreBody,
    best: WheelRayHit[T](hit: false, body: InvalidBodyHandle, denseIdx: -1'i32, fraction: maxFraction),
  )
  qmod.raycastNoAlloc(w.bvh, origin, dir, maxFraction, wheelRayCb[T], addr ctx)
  ctx.best

# =============================================================================
# 3. Multi-Axle 3D Vehicle Coupling & Coupled Implicit Wheel-Spin Solver
# =============================================================================

type
  WheelConfig*[T: SomeFloat] = object
    hardpointLocal*: Vec3[T]   ## Mount point in chassis frame [m]
    suspDirLocal*: Vec3[T]     ## Downward suspension axis (default (0,-1,0))
    restLength*: T             ## Uncompressed suspension length [m]
    minLength*: T              ## Bump-stop engagement length [m]
    radius*: T                 ## Wheel radius [m]
    width*: T                  ## Wheel width [m] (for terramechanics)
    inertia*: T                ## Rotational inertia I_w [kg*m^2]
    springK*: T                ## Linear suspension stiffness [N/m]
    bumpDamp*: T               ## Compression damping [N*s/m]
    reboundDamp*: T            ## Extension damping [N*s/m]
    bumpStopK*: T              ## Progressive bump-stop linear stiffness [N/m]
    camberAngle*: T            ## Static camber [rad]
    tire*: PacejkaParams[T]
    clampEllipse*: bool

  WheelState*[T: SomeFloat] = object
    inContact*: bool
    groundBody*: BodyHandle
    groundDenseIdx*: int32
    contactPoint*: Vec3[T]
    contactNormal*: Vec3[T]
    compression*: T
    compressionVel*: T
    suspForce*: T
    normalLoad*: T
    steerAngle*: T
    omega*: T                  ## Spin angular velocity [rad/s]
    spinAngle*: T              ## Integrated wheel angle [rad]
    transient*: TireTransientState[T]
    fx*, fy*, mz*: T
    sinkage*: T

  AxleConfig*[T: SomeFloat] = object
    leftWheel*, rightWheel*: int
    antiRollK*: T              ## Anti-roll bar stiffness [N/m]
    diffKind*: DifferentialKind
    diffLockFactor*: T
    torsenBias*: T
    steerEnabled*: bool
    ackermannFactor*: T
    driveRatio*: T             ## Fraction of total drive torque
    brakeRatio*: T             ## Fraction of total brake torque
    handbrakeRatio*: T         ## Fraction of handbrake torque

  VehicleControls*[T: SomeFloat] = object
    throttle*: T               ## [-1, 1]
    brake*: T                  ## [0, 1]
    handbrake*: T              ## [0, 1]
    steerAngle*: T             ## [rad] (+left in Y-up right-handed frame with +X forward)
    maxDriveTorque*: T         ## [N*m]
    maxBrakeTorque*: T         ## [N*m]
    maxHandbrakeTorque*: T     ## [N*m]

  BodySoilEntry*[T: SomeFloat] = object
    body*: BodyHandle
    soil*: SoilParams[T]

  Vehicle*[T: SomeFloat] = object
    chassis*: BodyHandle
    wheelbase*: T
    wheels*: seq[WheelConfig[T]]
    states*: seq[WheelState[T]]
    axles*: seq[AxleConfig[T]]
    controls*: VehicleControls[T]

proc stepVehicleSubstep*[T: SomeFloat](
  w: var PhysicsWorld[T];
  v: var Vehicle[T];
  soils: openArray[BodySoilEntry[T]];
  h: T;
) =
  let dIdx = int(w.arena.denseIndex(v.chassis))
  if dIdx < 0 or w.arena.sims[dIdx].kind != btDynamic:
    return

  let pose = liveBodyPose(w, dIdx)
  let pos = pose.pos
  let rot = pose.rot
  let linVel = w.arena.states[dIdx].linVel
  let angVel = w.arena.states[dIdx].angVel

  let nW = v.wheels.len
  # --- Pass 1: Raycast & Suspension Compression ---
  for i in 0 ..< nW:
    let wc = addr v.wheels[i]
    let ws = addr v.states[i]
    let wasContact = ws[].inContact
    let hpWorld = pos + rotate(rot, wc[].hardpointLocal)
    let dirWorld = normalizeSafe(rotate(rot, wc[].suspDirLocal))
    let rayLen = wc[].restLength + wc[].radius
    let hit = wheelRaycastNoAlloc(w, hpWorld, dirWorld * rayLen, T(1.0), v.chassis)
    if hit.hit:
      let hitDist = hit.fraction * rayLen
      let curLen = hitDist - wc[].radius
      let comp = max(T(0.0), wc[].restLength - curLen)
      # Relative velocity at hardpoint along downward suspension axis (-dirWorld is upward)
      let rHp = hpWorld - pos
      let vHp = linVel + cross(angVel, rHp)
      var vGnd = zeroVec3[T]()
      if hit.denseIdx >= 0 and w.arena.sims[int(hit.denseIdx)].kind == btDynamic:
        let gIdx = int(hit.denseIdx)
        let gPose = liveBodyPose(w, gIdx)
        vGnd = w.arena.states[gIdx].linVel + cross(w.arena.states[gIdx].angVel, hit.point - gPose.pos)
      let vRel = vHp - vGnd
      # Positive compVel means compressing (moving in dirWorld direction)
      let compVel = if wasContact: dot(vRel, dirWorld) else: T(0.0)
      let dampC = if compVel >= T(0.0): wc[].bumpDamp else: wc[].reboundDamp
      var fSusp = wc[].springK * comp + dampC * compVel
      if curLen < wc[].minLength:
        let xBs = wc[].minLength - curLen
        fSusp += wc[].bumpStopK * xBs
      ws[].inContact = true
      ws[].groundBody = hit.body
      ws[].groundDenseIdx = hit.denseIdx
      ws[].contactPoint = hit.point
      ws[].contactNormal = hit.normal
      ws[].compression = comp
      ws[].compressionVel = compVel
      ws[].suspForce = max(T(0.0), fSusp)
    else:
      ws[].inContact = false
      ws[].groundBody = InvalidBodyHandle
      ws[].groundDenseIdx = -1'i32
      ws[].compression = T(0.0)
      ws[].compressionVel = T(0.0)
      ws[].suspForce = T(0.0)
      ws[].normalLoad = T(0.0)
      ws[].fx = T(0.0)
      ws[].fy = T(0.0)
      ws[].mz = T(0.0)
      ws[].sinkage = T(0.0)
      # Decay carcass deflections when airborne
      let decay = exp(-h * T(10.0))
      ws[].transient.u *= decay
      ws[].transient.v *= decay

  # --- Pass 2: Axle Anti-Roll Bars, Ackermann Steering & Differential Torques ---
  for i in 0 ..< nW:
    v.states[i].steerAngle = T(0.0)

  # Compute per-wheel drive & brake torques on stack (up to 16 wheels, zero alloc!)
  var driveTau: array[16, T]
  var brakeTau: array[16, T]
  for ai in 0 ..< v.axles.len:
    let ax = addr v.axles[ai]
    let li = ax[].leftWheel
    let ri = ax[].rightWheel
    if li < 0 or ri < 0 or li >= nW or ri >= nW:
      continue
    # Anti-roll bar
    if ax[].antiRollK > T(0.0) and (v.states[li].inContact or v.states[ri].inContact):
      let fArb = ax[].antiRollK * (v.states[li].compression - v.states[ri].compression)
      if v.states[li].inContact:
        v.states[li].suspForce = max(T(0.0), v.states[li].suspForce + fArb)
      if v.states[ri].inContact:
        v.states[ri].suspForce = max(T(0.0), v.states[ri].suspForce - fArb)
    # Ackermann steering (+X forward, +Y up, +Z right -> +steerAngle turns LEFT, i.e. +Y yaw)
    if ax[].steerEnabled:
      let track = abs(v.wheels[ri].hardpointLocal.z - v.wheels[li].hardpointLocal.z)
      let (dL, dR) = evalAckermann(v.controls.steerAngle, max(v.wheelbase, T(0.5)), track, ax[].ackermannFactor)
      v.states[li].steerAngle = dL
      v.states[ri].steerAngle = dR
    # Differential torque split
    let totalDrive = v.controls.throttle * v.controls.maxDriveTorque * ax[].driveRatio
    let (tL, tR) = evalDifferential(
      ax[].diffKind, totalDrive, v.states[li].omega, v.states[ri].omega,
      ax[].diffLockFactor, ax[].torsenBias,
    )
    driveTau[li] += tL
    driveTau[ri] += tR
    let bAxle = v.controls.brake * v.controls.maxBrakeTorque * ax[].brakeRatio +
                v.controls.handbrake * v.controls.maxHandbrakeTorque * ax[].handbrakeRatio
    brakeTau[li] += T(0.5) * bAxle
    brakeTau[ri] += T(0.5) * bAxle

  # --- Pass 3: Tire / Terramechanics Force Evaluation & Coupled Implicit Wheel-Spin ---
  var fChassis = zeroVec3[T]()
  var tChassis = zeroVec3[T]()
  let chassisFwd = normalizeSafe(rotate(rot, vec3(T(1.0), T(0.0), T(0.0))))

  for i in 0 ..< nW:
    let wc = addr v.wheels[i]
    let ws = addr v.states[i]
    if not ws[].inContact:
      # Free-spinning wheel update with brake clamp
      let iW = max(wc[].inertia, T(1e-4))
      var wStar = ws[].omega + (h / iW) * driveTau[i]
      let dBrake = (h / iW) * brakeTau[i]
      if abs(wStar) <= dBrake:
        wStar = T(0.0)
      else:
        wStar -= (if wStar > T(0.0): dBrake else: -dBrake)
      ws[].omega = wStar
      ws[].spinAngle += wStar * h
      continue

    let n = ws[].contactNormal
    let dirWorld = normalizeSafe(rotate(rot, wc[].suspDirLocal))
    let cosSlope = max(T(0.0), dot(-dirWorld, n))
    let fz = ws[].suspForce * cosSlope
    ws[].normalLoad = fz
    if fz <= T(1e-9):
      continue

    # Wheel contact-patch orthonormal basis:
    # eX = steered wheel forward projected onto ground tangent plane
    # eY = n (ground normal)
    # eZ = eX x n (wheel right in right-handed Y-up frame)
    let qSteer = quatFromAxisAngle(n, ws[].steerAngle)
    let rawFwd = rotate(qSteer, chassisFwd)
    var eX = rawFwd - n * dot(rawFwd, n)
    let eXLen = length(eX)
    if eXLen > T(1e-6):
      eX = eX * (T(1.0) / eXLen)
    else:
      eX = vec3(T(1.0), T(0.0), T(0.0))
    let eZ = normalizeSafe(cross(eX, n))

    let rPatch = ws[].contactPoint - pos
    let vPatch = linVel + cross(angVel, rPatch)
    var vGnd = zeroVec3[T]()
    if ws[].groundDenseIdx >= 0 and w.arena.sims[int(ws[].groundDenseIdx)].kind == btDynamic:
      let gIdx = int(ws[].groundDenseIdx)
      let gPose = liveBodyPose(w, gIdx)
      vGnd = w.arena.states[gIdx].linVel + cross(w.arena.states[gIdx].angVel, ws[].contactPoint - gPose.pos)
    let vRel = vPatch - vGnd
    let vx = dot(vRel, eX)
    let vz = dot(vRel, eZ)

    # Check if ground body has registered Bekker-Wong-Reece soil
    var soilIdx = -1
    for si in 0 ..< soils.len:
      if soils[si].body == ws[].groundBody:
        soilIdx = si
        break

    let iW = max(wc[].inertia, T(1e-4))
    let rE = wc[].radius

    if soilIdx >= 0:
      # --- Bekker-Wong-Reece Terramechanics Mode ---
      let soil = soils[soilIdx].soil
      let vWheel = ws[].omega * rE
      let vDenom = max(max(abs(vWheel), abs(vx)), T(0.05))
      let slip = clamp((vWheel - vx) / vDenom, T(-0.99), T(0.99))
      let alpha = arctan2(vz, max(abs(vx), T(0.05)))
      let tm = evalBekkerWongReece(soil, rE, wc[].width, fz, slip, alpha)
      ws[].sinkage = tm.sinkage
      ws[].fx = tm.drawbarPull
      ws[].fy = tm.lateralForce
      ws[].mz = T(0.0)
      # Implicitly damped wheel spin against soil drive torque
      let dSlipDw = rE / vDenom
      let dTwDw = max(T(0.0), (evalBekkerWongReece(soil, rE, wc[].width, fz, min(slip + T(0.02), T(0.99)), alpha).driveTorque - tm.driveTorque) / T(0.02)) * dSlipDw
      let denomW = iW + h * dTwDw
      var wStar = ws[].omega + h * (driveTau[i] - tm.driveTorque) / denomW
      let dBrake = (h / iW) * brakeTau[i]
      if abs(wStar) <= dBrake:
        wStar = T(0.0)
      else:
        wStar -= (if wStar > T(0.0): dBrake else: -dBrake)
      ws[].omega = wStar
      ws[].spinAngle += wStar * h
    else:
      # --- Pacejka MF5.2/6.1 + Coupled Implicit Wheel-Spin & Relaxation-Length Carcass ---
      let tp = wc[].tire
      let absVx = abs(vx)
      let ax = absVx / max(tp.sigmaKappa, T(1e-3))
      let ay = absVx / max(tp.sigmaAlpha, T(1e-3))
      let alphaU = h * phi1Neg(ax * h)
      let alphaV = h * phi1Neg(ay * h)
      let expAx = exp(-ax * h)
      let expAy = exp(-ay * h)

      # Advance lateral carcass deflection v (independent of omega)
      let vNext = ws[].transient.v * expAy + vz * alphaV
      let alphaEff = arctan(vNext / max(tp.sigmaAlpha, T(1e-3)))

      # Cosine-faded low-speed carcass damping weight
      let wDamp =
        if absVx < tp.vDamp:
          T(0.5) * (T(1.0) + cos(T(PI) * absVx / max(tp.vDamp, T(1e-6))))
        else:
          T(0.0)

      # Linearized implicit coupled (omega, u) update:
      # u(omega) = uFree + alphaU * rE * omega
      let uFree = ws[].transient.u * expAx - vx * alphaU
      let uCur = uFree + alphaU * rE * ws[].omega
      let kCur = uCur / max(tp.sigmaKappa, T(1e-3))
      let outCur = evalPacejkaCombined(tp, fz, kCur, alphaEff, wc[].camberAngle, wc[].clampEllipse)
      let fDampXCur = tp.cLowX * wDamp * (ws[].omega * rE - vx)
      let fxCur = outCur.fx + fDampXCur

      # Tangent stiffness dFx/dOmega (non-negative for unconditional stability!)
      let (kxLin, _) = evalPacejkaLinearStiffness(tp, fz)
      # Use local finite-difference tangent clamped to [0, kxLin/sigmaKappa] for robustness at peak slip
      let dkTest = T(1e-3)
      let outPlus = evalPacejkaCombined(tp, fz, kCur + dkTest, alphaEff, wc[].camberAngle, wc[].clampEllipse)
      let dFxDk = max(T(0.0), (outPlus.fx - outCur.fx) / dkTest)
      let kTan = max(dFxDk, T(0.15) * kxLin * outCur.gxAlpha) # slight positive floor prevents oscillation past peak
      let dFxDw = (kTan / max(tp.sigmaKappa, T(1e-3))) * alphaU * rE + tp.cLowX * wDamp * rE

      # Rolling resistance opposing wheel spin
      let tauRR = tp.cRoll * fz * rE * (if abs(ws[].omega) > T(1e-4): (if ws[].omega > T(0.0): T(1.0) else: T(-1.0)) else: ws[].omega / T(1e-4))

      let denomW = iW + h * rE * dFxDw
      var wNext = ws[].omega + h * (driveTau[i] - fxCur * rE - tauRR) / denomW

      # Exact Coulomb brake impulse clamp (prevents brake chatter / sign reversal!)
      let dBrake = (h / iW) * brakeTau[i]
      if abs(wNext) <= dBrake:
        wNext = T(0.0)
      else:
        wNext -= (if wNext > T(0.0): dBrake else: -dBrake)

      # Re-evaluate final u, fx, fy, mz at wNext
      let uNext = uFree + alphaU * rE * wNext
      ws[].transient.u = uNext
      ws[].transient.v = vNext
      ws[].omega = wNext
      ws[].spinAngle += wNext * h

      let kFinal = uNext / max(tp.sigmaKappa, T(1e-3))
      let outFinal = evalPacejkaCombined(tp, fz, kFinal, alphaEff, wc[].camberAngle, wc[].clampEllipse)
      # Pacejka Ch. 7 load-scaled low-speed carcass damping (scale-invariant & unconditionally stable at any dt)
      let (_, kyLin) = evalPacejkaLinearStiffness(tp, fz)
      let mWheelEff = max(fz / T(9.81), T(1.0))
      let cCritX = T(1.2) * sqrt(mWheelEff * kxLin / max(tp.sigmaKappa, T(1e-3)))
      let cCritY = T(1.2) * sqrt(mWheelEff * kyLin / max(tp.sigmaAlpha, T(1e-3)))
      let cEffX = max(tp.cLowX, cCritX) * wDamp
      let cEffY = max(tp.cLowY, cCritY) * wDamp
      # Implicit velocity-damping factor prevents overshoot for large dt (e.g. 1/60s)
      let vSlipX = wNext * rE - vx
      let fxDamp = (cEffX * vSlipX) / (T(1.0) + cEffX * h / mWheelEff)
      let fyDamp = -(cEffY * vz) / (T(1.0) + cEffY * h / mWheelEff)
      let fxFinal = outFinal.fx + fxDamp
      let fyFinal = outFinal.fy + fyDamp

      ws[].fx = fxFinal
      ws[].fy = fyFinal
      ws[].mz = outFinal.mz
      ws[].sinkage = T(0.0)

    # Assemble total contact force and torque on chassis
    let fWheel = n * fz + eX * ws[].fx + eZ * ws[].fy
    fChassis = fChassis + fWheel
    tChassis = tChassis + cross(rPatch, fWheel) + n * ws[].mz

    # Exact Newton's 3rd law equal-and-opposite impulse on dynamic ground body!
    if ws[].groundDenseIdx >= 0 and w.arena.sims[int(ws[].groundDenseIdx)].kind == btDynamic:
      let gIdx = int(ws[].groundDenseIdx)
      let gPose = liveBodyPose(w, gIdx)
      let rGnd = ws[].contactPoint - gPose.pos
      let fReact = -fWheel
      let tReact = cross(rGnd, fReact) - n * ws[].mz
      w.arena.states[gIdx].linVel = w.arena.states[gIdx].linVel + fReact * (w.arena.states[gIdx].invMass * h)
      let iIg = liveInvInertiaWorld(w, gIdx, gPose.rot)
      w.arena.states[gIdx].angVel = w.arena.states[gIdx].angVel + (iIg * tReact) * h

  # Apply chassis velocity impulse directly (substep-accurate)
  if lengthSq(fChassis) > T(0.0):
    w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + fChassis * (w.arena.states[dIdx].invMass * h)
  if lengthSq(tChassis) > T(0.0):
    let iI = liveInvInertiaWorld(w, dIdx, rot)
    w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + (iI * tChassis) * h

# =============================================================================
# 4. Helper: Build Standard 4-Wheel Passenger Vehicle
# =============================================================================

proc makePassengerVehicle[T: SomeFloat](
  w: var PhysicsWorld[T];
  pos: Vec3[T];
  mass: T = T(1500.0);
  kSusp: T = T(28000.0);
  cSusp: T = T(3200.0);
  arbK: T = T(0.0);
  tireF: PacejkaParams[T] = defaultPassengerTire[T]();
  tireR: PacejkaParams[T] = defaultPassengerTire[T]();
  wheelInertia: T = T(1.2);
): Vehicle[T] =
  let chassisShape = boxShape(vec3(T(2.1), T(0.4), T(0.85)))
  var def = defaultBodyDef[T](chassisShape, btDynamic, pos = pos, mass = mass)
  def.linDamping = T(0.0)
  def.angDamping = T(0.0)
  let hChassis = w.createBody(def)

  let halfL = T(1.35)  # L = 2.7 m
  let halfT = T(0.80)  # track = 1.6 m
  let hpY = T(-0.15)
  var wheels: seq[WheelConfig[T]]
  let hps = [
    vec3( halfL, hpY, -halfT), # 0: FL
    vec3( halfL, hpY,  halfT), # 1: FR
    vec3(-halfL, hpY, -halfT), # 2: RL
    vec3(-halfL, hpY,  halfT), # 3: RR
  ]
  for i in 0 ..< 4:
    let tp = if i < 2: tireF else: tireR
    wheels.add(WheelConfig[T](
      hardpointLocal: hps[i],
      suspDirLocal: vec3(T(0.0), T(-1.0), T(0.0)),
      restLength: T(0.55),
      minLength: T(0.10),
      radius: T(0.32),
      width: T(0.22),
      inertia: wheelInertia,
      springK: kSusp,
      bumpDamp: cSusp,
      reboundDamp: cSusp,
      bumpStopK: T(200_000.0),
      camberAngle: T(0.0),
      tire: tp,
      clampEllipse: true,
    ))
  let axles = @[
    AxleConfig[T](
      leftWheel: 0, rightWheel: 1, antiRollK: arbK,
      diffKind: dkOpen, steerEnabled: true, ackermannFactor: T(1.0),
      driveRatio: T(0.0), brakeRatio: T(0.6), handbrakeRatio: T(0.0),
    ),
    AxleConfig[T](
      leftWheel: 2, rightWheel: 3, antiRollK: arbK,
      diffKind: dkLimitedSlip, diffLockFactor: T(50.0),
      steerEnabled: false, ackermannFactor: T(0.0),
      driveRatio: T(1.0), brakeRatio: T(0.4), handbrakeRatio: T(1.0),
    ),
  ]
  Vehicle[T](
    chassis: hChassis,
    wheelbase: T(2.70),
    wheels: wheels,
    states: newSeq[WheelState[T]](4),
    axles: axles,
    controls: VehicleControls[T](
      maxDriveTorque: T(1600.0),
      maxBrakeTorque: T(4500.0),
      maxHandbrakeTorque: T(3500.0),
    ),
  )

# =============================================================================
# 5. Verification Suite (Generic T: float64 & float32)
# =============================================================================

proc runSuite[T: SomeFloat](label: string) =
  echo "============================================================"
  echo "Cycle 197 World-Coupling Verification [" & label & "]"
  echo "============================================================"
  let emptySoils: seq[BodySoilEntry[T]] = @[]

  # ---------------------------------------------------------------------------
  # Test 1: Quarter-Car / 4-Wheel Heave Analytical Damped Harmonic Oscillator
  # ---------------------------------------------------------------------------
  block testHeave:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
    cfg.substeps = 1
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    var w = initWorld[T](cfg, sc)
    # Static flat ground top at y = 0 (box center at y = -1.0, halfY = 1.0)
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(200.0), T(1.0), T(200.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))

    let mass = T(1500.0)
    let kW = T(25000.0)
    let kTot = T(4.0) * kW
    let wn = sqrt(kTot / mass)
    let zeta = T(0.25)
    let cTot = T(2.0) * zeta * sqrt(kTot * mass)
    let cW = cTot / T(4.0)
    let xEq = mass * T(9.81) / kTot
    # Hardpoint at y_local = -0.15, restLength = 0.55, radius = 0.32 -> uncompressed ground touch at chassis y = 0.15 + 0.55 + 0.32 = 1.02
    let yEq = T(1.02) - xEq
    let y0 = yEq + T(0.06)  # +6 cm initial heave perturbation (stays within linear travel)
    var veh = makePassengerVehicle[T](w, vec3(T(0.0), y0, T(0.0)), mass = mass, kSusp = kW, cSusp = cW)

    let dt = T(1.0 / 240.0)
    let wd = wn * sqrt(T(1.0) - zeta * zeta)
    var maxErr = T(0.0)
    # Step 2.0 seconds (skip first step contact init)
    for step in 1 .. 960:
      stepVehicleSubstep(w, veh, emptySoils, dt)
      w.step(dt)
      let t = T(step) * dt
      let ySim = w.arena.sims[int(w.arena.denseIndex(veh.chassis))].pos.y
      let yExact = yEq + T(0.06) * exp(-zeta * wn * t) * (cos(wd * t) + (zeta / sqrt(T(1.0) - zeta * zeta)) * sin(wd * t))
      maxErr = max(maxErr, abs(ySim - yExact))
    let yEnd = w.arena.sims[int(w.arena.denseIndex(veh.chassis))].pos.y
    let sagErr = abs(yEnd - yEq)
    echo fmt"  [T1 Heave Oscillator]  yEq={yEq:.5f}m, yEnd={yEnd:.5f}m, sagErr={sagErr:.3e}m, maxTrackErr={maxErr:.3e}m"
    doAssert sagErr < T(2e-4), "Static sag mismatch!"
    doAssert maxErr < T(2e-3), "Harmonic oscillation trajectory mismatch!"

  # ---------------------------------------------------------------------------
  # Test 2: Anti-Roll Bar (ARB) Pure Roll Stiffness & Heave Invariance
  # ---------------------------------------------------------------------------
  block testARB:
    proc measureRollAndHeave(arbK: T): tuple[rollRad, heaveY: T] =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
      cfg.substeps = 1
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      var w = initWorld[T](cfg, sc)
      discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(200.0), T(1.0), T(200.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
      let kW = T(25000.0)
      var veh = makePassengerVehicle[T](w, vec3(T(0.0), T(0.87), T(0.0)), mass = T(1500.0), kSusp = kW, cSusp = T(5000.0), arbK = arbK)
      let dt = T(1.0 / 240.0)
      let tauRoll = T(3000.0) # Pure roll torque about +X axis [N*m]
      for _ in 1 .. 960:
        stepVehicleSubstep(w, veh, emptySoils, dt)
        w.applyTorque(veh.chassis, vec3(tauRoll, T(0.0), T(0.0)))
        w.step(dt)
      let dIdx = int(w.arena.denseIndex(veh.chassis))
      let rot = w.arena.sims[dIdx].rot
      let yAxis = rotate(rot, vec3(T(0.0), T(1.0), T(0.0)))
      let rollRad = arctan2(yAxis.z, yAxis.y)
      (rollRad, w.arena.sims[dIdx].pos.y)

    let (roll0, heave0) = measureRollAndHeave(T(0.0))
    let (rollA, heaveA) = measureRollAndHeave(T(15000.0))
    # Analytical roll stiffness:
    # Spring: 4 wheels at z = +/-0.8 -> each wheel dz = 0.8*phi, F = k*0.8*phi, torque = 4 * k * 0.8^2 * phi = k * track^2 * phi
    # Wait: track = 1.6, halfT = 0.8. 4 * 25000 * 0.64 = 64000 N*m/rad!
    # ARB: 2 axles, each dx = xL - xR = 2 * halfT * phi = track * phi -> fArb = arbK * track * phi applied on L and -fArb on R -> torque per axle = 2 * halfT * fArb = arbK * track^2 * phi
    # For 2 axles: K_phi_arb = 2 * arbK * track^2 = 2 * 15000 * 2.56 = 76800 N*m/rad!
    let kPhiSpring = T(4.0) * T(25000.0) * T(0.64)
    let kPhiArb = T(2.0) * T(15000.0) * T(2.56)
    let mghRoll = T(1500.0) * T(9.81) * heave0
    let roll0Exact = T(3000.0) / (kPhiSpring - mghRoll)
    let rollAExact = T(3000.0) / (kPhiSpring + kPhiArb - mghRoll)
    let relErr0 = abs(roll0 - roll0Exact) / roll0Exact
    let relErrA = abs(rollA - rollAExact) / rollAExact
    let heaveDiff = abs(heaveA - heave0)
    echo fmt"  [T2 Anti-Roll Bar]     roll0={roll0:.5f} (exact {roll0Exact:.5f}, err={relErr0:.2e}), rollARB={rollA:.5f} (exact {rollAExact:.5f}, err={relErrA:.2e}), heaveDiff={heaveDiff:.2e}m"
    doAssert relErr0 < T(0.03), "Roll stiffness without ARB mismatch!"
    doAssert relErrA < T(0.03), "Roll stiffness with ARB mismatch!"
    doAssert heaveDiff < T(2e-3), "ARB should not alter vertical heave!"

  # ---------------------------------------------------------------------------
  # Test 3: 3D 4-Wheel Steady-State Skidpad vs Segel/Milliken Analytical r_ss
  # ---------------------------------------------------------------------------
  block testSkidpad:
    proc runSkidpad(pKy1F, pKy1R: T; regime: string) =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
      cfg.substeps = 1
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      var w = initWorld[T](cfg, sc)
      discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(1000.0), T(1.0), T(1000.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
      var tF = defaultPassengerTire[T]()
      var tR = defaultPassengerTire[T]()
      tF.pKy1 = pKy1F
      tR.pKy1 = pKy1R
      tF.cRoll = T(0.0) # Zero rolling resistance for clean constant-vx comparison
      tR.cRoll = T(0.0)
      let mass = T(1500.0)
      let xEq = mass * T(9.81) / (T(4.0) * T(28000.0))
      var veh = makePassengerVehicle[T](w, vec3(T(0.0), T(1.02) - xEq, T(0.0)), mass = mass, kSusp = T(28000.0), cSusp = T(4500.0), arbK = T(25000.0), tireF = tF, tireR = tR)
      let vxTarget = T(15.0)
      let delta = T(0.006)
      discard w.setBodyLinVel(veh.chassis, vec3(vxTarget, T(0.0), T(0.0)))
      for i in 0 ..< 4:
        veh.states[i].omega = vxTarget / veh.wheels[i].radius
      veh.controls.steerAngle = delta
      let dt = T(1.0 / 240.0)
      # Cruise control to maintain exact forward body speed vxTarget while allowing full 6-DoF yaw/lateral/roll
      for _ in 1 .. 960:
        stepVehicleSubstep(w, veh, emptySoils, dt)
        w.step(dt)
        let dIdx = int(w.arena.denseIndex(veh.chassis))
        let rot = w.arena.sims[dIdx].rot
        let fwd = rotate(rot, vec3(T(1.0), T(0.0), T(0.0)))
        let vCur = w.arena.states[dIdx].linVel
        let vxCur = dot(vCur, fwd)
        w.arena.states[dIdx].linVel = vCur + fwd * (vxTarget - vxCur)

      let dIdx = int(w.arena.denseIndex(veh.chassis))
      let yawRateSim = w.arena.states[dIdx].angVel.y
      # Analytical Segel/Milliken yaw rate using actual static axle loads and linearized tire cornering stiffness
      let fzF = T(0.5) * mass * T(9.81) * T(0.5) # per wheel (50/50 weight dist)
      let fzR = fzF
      let (_, kyF) = evalPacejkaLinearStiffness(tF, fzF)
      let (_, kyR) = evalPacejkaLinearStiffness(tR, fzR)
      let cAlphaF = T(2.0) * kyF
      let cAlphaR = T(2.0) * kyR
      let wf = T(0.5) * mass * T(9.81)
      let wr = T(0.5) * mass * T(9.81)
      let kUs = wf / cAlphaF - wr / cAlphaR
      let rExact = vxTarget * delta / (veh.wheelbase * (T(1.0) + kUs * vxTarget * vxTarget / (veh.wheelbase * T(9.81))))
      let relErr = abs(yawRateSim - rExact) / abs(rExact)
      echo fmt"  [T3 Skidpad {regime:<10}] rSim={yawRateSim:.6f}, rExact={rExact:.6f}, relErr={relErr:.3e}"
      doAssert relErr < T(0.04), "Skidpad steady-state yaw rate mismatch for " & regime

    runSkidpad(T(12.0), T(18.0), "Understeer")
    runSkidpad(T(15.0), T(15.0), "Neutral")
    runSkidpad(T(18.0), T(12.0), "Oversteer")

  # ---------------------------------------------------------------------------
  # Test 4: Adversarial Locked-Brake Sweep & 15-deg Hill Hold Stability
  # ---------------------------------------------------------------------------
  block testBrakeAndHill:
    for iW in [T(0.3), T(1.2), T(4.0)]:
      for dt in [T(1.0 / 60.0), T(1.0 / 240.0)]:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
        cfg.substeps = 1
        var sc = defaultSleepConfig[T]()
        sc.timeBeforeSleep = T(1e9)
        var w = initWorld[T](cfg, sc)
        discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(500.0), T(1.0), T(500.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
        var veh = makePassengerVehicle[T](w, vec3(T(0.0), T(0.89), T(0.0)), wheelInertia = iW)
        let v0 = T(30.0)
        discard w.setBodyLinVel(veh.chassis, vec3(v0, T(0.0), T(0.0)))
        for i in 0 ..< 4:
          veh.states[i].omega = v0 / veh.wheels[i].radius
        veh.controls.brake = T(1.0)
        veh.controls.maxBrakeTorque = T(12000.0) # Full lockup
        let nSteps = int(T(6.0) / dt)
        var maxOmega = T(0.0)
        var anyNaN = false
        for _ in 1 .. nSteps:
          stepVehicleSubstep(w, veh, emptySoils, dt)
          w.step(dt)
          for i in 0 ..< 4:
            if classify(veh.states[i].omega) in {fcNan, fcInf, fcNegInf}:
              anyNaN = true
            maxOmega = max(maxOmega, abs(veh.states[i].omega))
        let dIdx = int(w.arena.denseIndex(veh.chassis))
        let vEnd = length(w.arena.states[dIdx].linVel)
        let stopDist = w.arena.sims[dIdx].pos.x
        doAssert not anyNaN, "NaN in locked-brake sweep!"
        doAssert vEnd < T(0.05), fmt"Vehicle failed to stop: vEnd={vEnd}"
        doAssert stopDist > T(45.0) and stopDist < T(90.0), fmt"Unphysical stopping distance: {stopDist}"
    echo "  [T4a Locked-Brake]     PASS across Iw in {0.3, 1.2, 4.0} x dt in {1/60, 1/240} (zero NaN, full stop)"

    # 15-degree hill hold with handbrake
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
    cfg.substeps = 1
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    var w = initWorld[T](cfg, sc)
    let slopeAngle = T(15.0 * PI / 180.0)
    let qRamp = quatFromAxisAngle(vec3(T(0.0), T(0.0), T(1.0)), slopeAngle)
    # Place static ramp so surface passes through origin
    let rampNormal = rotate(qRamp, vec3(T(0.0), T(1.0), T(0.0)))
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(100.0), T(1.0), T(100.0))), btStatic, pos = -rampNormal, rot = qRamp))
    var veh = makePassengerVehicle[T](w, rampNormal * T(0.89))
    discard w.setBodyRot(veh.chassis, qRamp)
    veh.controls.handbrake = T(1.0)
    veh.controls.brake = T(1.0)
    let dt = T(1.0 / 240.0)
    for _ in 1 .. 480:
      stepVehicleSubstep(w, veh, emptySoils, dt)
      w.step(dt)
    let dIdx = int(w.arena.denseIndex(veh.chassis))
    let vHold = length(w.arena.states[dIdx].linVel)
    let dispHold = length(w.arena.sims[dIdx].pos - rampNormal * T(0.89))
    echo fmt"  [T4b 15-deg Hill Hold] vEnd={vHold:.3e} m/s, disp={dispHold:.3e} m"
    doAssert vHold < T(0.05) and dispHold < T(0.10), "Hill hold slipped or blew up!"

  # ---------------------------------------------------------------------------
  # Test 5: 4-Wheel Apollo LRV Climbing a 10-deg Sloped HeightField on Lunar Soil
  # ---------------------------------------------------------------------------
  block testLunarRover:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(-1.62), T(0.0)) # Lunar gravity
    cfg.substeps = 1
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    var w = initWorld[T](cfg, sc)

    # Build a 10-degree uphill HeightField (height increases with +X)
    let nx = 41
    let nz = 21
    let cell = T(1.0)
    let slopeRad = T(10.0 * PI / 180.0)
    let tanSlope = tan(slopeRad)
    var heights = newSeq[T](nx * nz)
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        let xCoord = T(ix) * cell - T(10.0)
        heights[iz * nx + ix] = xCoord * tanSlope
    let hf = initHeightField[T](nx, nz, cell, cell, heights, origin = vec3(T(-10.0), T(0.0), T(-10.0)))
    let hTerrain = w.createHeightFieldBody(hf)
    let soils = @[BodySoilEntry[T](body: hTerrain, soil: apolloLunarSoil[T]())]

    # Apollo LRV parameters: mass = 690 kg -> W = 690*1.62 = 1117.8 N (~280 N/wheel), R = 0.406 m, b = 0.23 m
    let qSlope = quatFromAxisAngle(vec3(T(0.0), T(0.0), T(1.0)), slopeRad)
    let nSlope = rotate(qSlope, vec3(T(0.0), T(1.0), T(0.0)))
    let roverShape = boxShape(vec3(T(1.4), T(0.3), T(0.9)))
    let hRover = w.createBody(defaultBodyDef[T](roverShape, btDynamic, pos = nSlope * T(0.85), rot = qSlope, mass = T(690.0)))
    var rWheels: seq[WheelConfig[T]]
    let rHps = [
      vec3( T(1.15), T(-0.15), T(-0.90)),
      vec3( T(1.15), T(-0.15), T( 0.90)),
      vec3(T(-1.15), T(-0.15), T(-0.90)),
      vec3(T(-1.15), T(-0.15), T( 0.90)),
    ]
    for i in 0 ..< 4:
      rWheels.add(WheelConfig[T](
        hardpointLocal: rHps[i],
        suspDirLocal: vec3(T(0.0), T(-1.0), T(0.0)),
        restLength: T(0.45),
        minLength: T(0.08),
        radius: T(0.406),
        width: T(0.23),
        inertia: T(0.8),
        springK: T(4000.0),
        bumpDamp: T(600.0),
        reboundDamp: T(600.0),
        bumpStopK: T(40000.0),
      ))
    var rover = Vehicle[T](
      chassis: hRover,
      wheelbase: T(2.30),
      wheels: rWheels,
      states: newSeq[WheelState[T]](4),
      axles: @[
        AxleConfig[T](leftWheel: 0, rightWheel: 1, diffKind: dkOpen, driveRatio: T(0.5), brakeRatio: T(0.5)),
        AxleConfig[T](leftWheel: 2, rightWheel: 3, diffKind: dkOpen, driveRatio: T(0.5), brakeRatio: T(0.5)),
      ],
      controls: VehicleControls[T](
        throttle: T(0.65),
        maxDriveTorque: T(320.0), # 4WD electric hub motors (~80 Nm/wheel max)
        maxBrakeTorque: T(400.0),
      ),
    )

    let dt = T(1.0 / 120.0)
    for _ in 1 .. 720: # 6.0 seconds
      stepVehicleSubstep(w, rover, soils, dt)
      w.step(dt)
    let dIdx = int(w.arena.denseIndex(rover.chassis))
    let pEnd = w.arena.sims[dIdx].pos
    let vEnd = w.arena.states[dIdx].linVel
    var avgSink = T(0.0)
    for i in 0 ..< 4:
      avgSink += rover.states[i].sinkage * T(0.25)
    echo fmt"  [T5 Apollo LRV 10-deg] pos=({pEnd.x:.3f}, {pEnd.y:.3f})m, vx={vEnd.x:.3f}m/s, avgSink={avgSink*T(1000.0):.2f}mm"
    doAssert pEnd.x > T(1.0) and pEnd.y > T(0.8), "Lunar rover failed to climb 10-deg HeightField!"
    doAssert avgSink > T(0.010) and avgSink < T(0.030), "Lunar regolith sinkage out of physical range!"

  # ---------------------------------------------------------------------------
  # Test 6: Newton's 3rd Law on Dynamic Bridge Plank + Zero Steady-State Allocs
  # ---------------------------------------------------------------------------
  block testNewton3AndAllocs:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(0.0), T(0.0)) # Zero-G to check exact vehicle+plank momentum conservation!
    cfg.substeps = 1
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    var w = initWorld[T](cfg, sc)
    # Dynamic floating bridge plank (mass = 3000 kg)
    let hPlank = w.createBody(defaultBodyDef[T](
      boxShape(vec3(T(20.0), T(0.5), T(5.0))), btDynamic,
      pos = vec3(T(0.0), T(-0.5), T(0.0)), mass = T(3000.0),
    ))
    var veh = makePassengerVehicle[T](w, vec3(T(0.0), T(0.85), T(0.0)), mass = T(1500.0))
    veh.controls.throttle = T(0.8)

    let dt = T(1.0 / 240.0)
    # Warmup 10 steps
    for _ in 1 .. 10:
      stepVehicleSubstep(w, veh, emptySoils, dt)
      w.step(dt)

    let cIdx = int(w.arena.denseIndex(veh.chassis))
    let pIdx = int(w.arena.denseIndex(hPlank))
    let p0 = w.arena.states[cIdx].linVel * T(1500.0) + w.arena.states[pIdx].linVel * T(3000.0)

    when defined(nimAllocStats):
      let statsBefore = getAllocStats()
    for _ in 1 .. 240:
      stepVehicleSubstep(w, veh, emptySoils, dt)
      w.step(dt)
    when defined(nimAllocStats):
      let statsAfter = getAllocStats()
      let dStats = statsAfter - statsBefore
      let allocStr = $dStats
      let zeroAllocs = (dStats == AllocStats())
    else:
      let allocStr = "(n/a)"
      let zeroAllocs = true

    let p1 = w.arena.states[cIdx].linVel * T(1500.0) + w.arena.states[pIdx].linVel * T(3000.0)
    let dpErr = length(p1 - p0)
    let vVehX = w.arena.states[cIdx].linVel.x
    let vPlankX = w.arena.states[pIdx].linVel.x
    echo fmt"  [T6 Newton-III/Allocs] vVehX={vVehX:.4f}, vPlankX={vPlankX:.4f}, |dP|={dpErr:.3e}, allocs={allocStr}"
    doAssert vVehX > T(0.5) and vPlankX < T(-0.25), "Vehicle and plank did not recoil oppositely!"
    let pTol = when T is float64: T(1e-9) else: T(1e-3)
    doAssert dpErr < pTol, "Total momentum not conserved on dynamic bridge!"
    doAssert zeroAllocs, "Steady-state heap allocation detected!"

runSuite[float64]("float64")
runSuite[float32]("float32")
echo "ALL CYCLE 197 WORLD-COUPLING CHECKS PASSED!"
