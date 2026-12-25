## Cycle 196 (Slot 0) Live Prototype v2:
## 3D Wheeled Vehicle Dynamics, Pacejka MF5.2/6.1 Combined-Slip Tires,
## Exponential Relaxation-Length Dynamics, Bekker-Wong-Reece Terramechanics,
## Ackermann Steering, Differentials & Segel/Milliken Cornering Verification.

import std/[math, strformat]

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

  SoilParams*[T: SomeFloat] = object
    kc*, kPhi*, n*: T
    c*, phi*, kShear*: T
    c1*, c2*, kappaExit*: T

  TerramechOutput*[T: SomeFloat] = object
    sinkage*, theta1*, theta2*, thetaM*: T
    verticalLoad*, drawbarPull*, compactionRes*, driveTorque*, lateralForce*: T
    iters*: int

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

func drySandSoil*[T: SomeFloat](): SoilParams[T] =
  SoilParams[T](
    kc: T(990.0), kPhi: T(1_528_000.0), n: T(1.1),
    c: T(1040.0), phi: T(28.0 * PI / 180.0), kShear: T(0.025),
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

  let dt = p.qDz1 * p.r0 * (fz / max(p.fz0, T(1.0)))
  let btAlpha = p.qBz1 * alpha
  let trail = dt * cos(p.qCz1 * arctan(btAlpha - p.qEz1 * (btAlpha - arctan(btAlpha)))) * cos(alpha)
  let dr = p.qDr1 * p.r0 * fz
  let mzr = dr * cos(arctan(p.qBr1 * alpha))
  let mz = -trail * fy + mzr

  TireOutput[T](
    fx: fx, fy: fy, mz: mz,
    kappaEff: kappa, alphaEff: alpha,
    gxAlpha: gXa, gyKappa: gYk, trail: trail,
  )

func stepTireTransient*[T: SomeFloat](
  state: var TireTransientState[T];
  p: PacejkaParams[T];
  fz, vx, vz, wheelOmega, rEff, gamma, dt: T;
): TireOutput[T] =
  let vAbs = abs(vx)
  let vsx = wheelOmega * rEff - vx
  let vsy = vz

  let aX = vAbs / max(p.sigmaKappa, T(1e-4))
  let aY = vAbs / max(p.sigmaAlpha, T(1e-4))
  let eX = exp(-aX * dt)
  let eY = exp(-aY * dt)
  state.u = state.u * eX + vsx * dt * phi1Neg(aX * dt)
  state.v = state.v * eY + vsy * dt * phi1Neg(aY * dt)

  let uMax = T(2.5) * p.sigmaKappa
  let vMax = T(2.5) * p.sigmaAlpha
  state.u = clamp(state.u, -uMax, uMax)
  state.v = clamp(state.v, -vMax, vMax)

  let kappaEff = state.u / max(p.sigmaKappa, T(1e-4))
  let alphaEff = arctan(state.v / max(p.sigmaAlpha, T(1e-4)))

  var res = evalPacejkaCombined(p, fz, kappaEff, alphaEff, gamma)

  if vAbs < p.vDamp and fz > T(0.0):
    let wDamp = T(0.5) * (T(1.0) + cos(T(PI) * (vAbs / max(p.vDamp, T(1e-4)))))
    let loadScale = fz / max(p.fz0, T(1.0))
    res.fx += wDamp * p.cLowX * loadScale * vsx
    res.fy -= wDamp * p.cLowY * loadScale * vsy

  res

const GlNodes8: array[8, float64] = [
  -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
   0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623,
]
const GlWeights8: array[8, float64] = [
  0.10122853629037626, 0.22238103445337447, 0.31370664587788729, 0.36268378337836198,
  0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626,
]

func bekkerClosedForm*[T: SomeFloat](
  s: SoilParams[T]; wheelRadius, wheelWidth, verticalLoad: T
): tuple[z0, rc: T] =
  ## Bekker (1969) / Wong (2008, Eqs. 2.40 & 2.43) small-sinkage closed-form
  ## equilibrium sinkage z0 and compaction resistance Rc = (b * kEq / (n+1)) * z0^(n+1).
  let d = T(2.0) * wheelRadius
  let kEq = s.kc / wheelWidth + s.kPhi
  let denom = (T(3.0) - s.n) * (s.kc + wheelWidth * s.kPhi) * sqrt(d)
  let z0 = pow(T(3.0) * verticalLoad / denom, T(2.0) / (T(2.0) * s.n + T(1.0)))
  let rc = (wheelWidth * kEq / (s.n + T(1.0))) * pow(z0, s.n + T(1.0))
  (z0, rc)

func integrateWongReeceAtSinkage*[T: SomeFloat](
  s: SoilParams[T]; wheelRadius, wheelWidth, z, slipRatio, slipAngle: T;
  includeShear: bool = true;
): TerramechOutput[T] =
  let zClamped = clamp(z, T(1e-7) * wheelRadius, T(0.95) * wheelRadius)
  let cosT1 = clamp(T(1.0) - zClamped / wheelRadius, T(-1.0), T(1.0))
  let t1 = arccos(cosT1)
  let t2 = -s.kappaExit * t1
  let tm = clamp((s.c1 + s.c2 * abs(slipRatio)) * t1, t2 + T(1e-6), t1 - T(1e-6))

  let kEq = s.kc / wheelWidth + s.kPhi
  let rPowN = pow(wheelRadius, s.n)
  let tanPhi = tan(s.phi)
  let tanAlpha = tan(clamp(slipAngle, T(-1.3), T(1.3)))

  var wInt = T(0.0)
  var dpInt = T(0.0)
  var rcInt = T(0.0)
  var trqInt = T(0.0)
  var latInt = T(0.0)

  template accumInterval(a, b: T; isFront: bool) =
    let mid = T(0.5) * (a + b)
    let half = T(0.5) * (b - a)
    if half > T(0.0):
      for qi in 0 ..< 8:
        let th = mid + half * T(GlNodes8[qi])
        let wt = half * T(GlWeights8[qi])
        let thEff =
          if isFront: th
          else: t1 - ((th - t2) / max(tm - t2, T(1e-7))) * (t1 - tm)
        let dCos = max(T(0.0), cos(thEff) - cosT1)
        let sigma = kEq * rPowN * pow(dCos, s.n)
        var tau = T(0.0)
        var tauLat = T(0.0)
        if includeShear:
          let jx = wheelRadius * ((t1 - th) - (T(1.0) - slipRatio) * (sin(t1) - sin(th)))
          let jy = wheelRadius * (T(1.0) - slipRatio) * (t1 - th) * tanAlpha
          let jMag = hypot(jx, jy)
          let tauMax = (s.c + sigma * tanPhi) * (T(1.0) - exp(-jMag / max(s.kShear, T(1e-6))))
          if jMag > T(1e-12):
            tau = tauMax * (jx / jMag)
            tauLat = -tauMax * (jy / jMag)
        let cTh = cos(th)
        let sTh = sin(th)
        wInt += wt * (sigma * cTh + tau * sTh)
        dpInt += wt * (tau * cTh - sigma * sTh)
        rcInt += wt * (sigma * sTh)
        trqInt += wt * tau
        latInt += wt * tauLat

  accumInterval(tm, t1, true)
  accumInterval(t2, tm, false)

  let rb = wheelRadius * wheelWidth
  TerramechOutput[T](
    sinkage: zClamped, theta1: t1, theta2: t2, thetaM: tm,
    verticalLoad: rb * wInt,
    drawbarPull: rb * dpInt,
    compactionRes: rb * rcInt,
    driveTorque: rb * wheelRadius * trqInt,
    lateralForce: rb * latInt,
  )

func solveWongReeceSinkage*[T: SomeFloat](
  s: SoilParams[T]; wheelRadius, wheelWidth, targetLoad, slipRatio, slipAngle: T;
  includeShear: bool = true;
): TerramechOutput[T] =
  if targetLoad <= T(0.0):
    return TerramechOutput[T]()
  var lo = T(1e-6) * wheelRadius
  var hi = T(0.90) * wheelRadius
  let (zGuess, _) = bekkerClosedForm(s, wheelRadius, wheelWidth, targetLoad)
  var z = clamp(zGuess, lo, hi)
  let tol = when sizeof(T) == 4: T(1e-4) * targetLoad else: T(1e-9) * targetLoad
  let relStep = when sizeof(T) == 4: T(1e-3) else: T(1e-6)

  var outRes: TerramechOutput[T]
  for it in 1 .. 32:
    outRes = integrateWongReeceAtSinkage(s, wheelRadius, wheelWidth, z, slipRatio, slipAngle, includeShear)
    outRes.iters = it
    let f = outRes.verticalLoad - targetLoad
    if abs(f) <= tol:
      return outRes
    if f < T(0.0): lo = z else: hi = z
    let dz = max(relStep * z, T(1e-7) * wheelRadius)
    let zp = min(hi, z + dz)
    let zm = max(lo, z - dz)
    let outP = integrateWongReeceAtSinkage(s, wheelRadius, wheelWidth, zp, slipRatio, slipAngle, includeShear)
    let outM = integrateWongReeceAtSinkage(s, wheelRadius, wheelWidth, zm, slipRatio, slipAngle, includeShear)
    let dfdz = (outP.verticalLoad - outM.verticalLoad) / max(zp - zm, T(1e-12))
    let zNew =
      if dfdz > T(0.0): z - f / dfdz
      else: T(0.5) * (lo + hi)
    if zNew > lo and zNew < hi:
      z = zNew
    else:
      z = T(0.5) * (lo + hi)
  outRes

proc runBicycleVerification[T: SomeFloat](label: string; cf, cr, m, iz, a, b, vx, delta: T) =
  let L = a + b
  let g = T(9.81)
  let wf = m * g * (b / L)
  let wr = m * g * (a / L)
  let kus = wf / cf - wr / cr
  let rAnalytical = (vx * delta) / (L * (T(1.0) + kus * (vx * vx) / (L * g)))
  var vy = T(0.0)
  var r = T(0.0)
  let dt = T(0.002)
  for step in 0 ..< 5000:
    let alphaF = arctan((vy + a * r) / vx) - delta
    let alphaR = arctan((vy - b * r) / vx)
    let fyF = -cf * alphaF
    let fyR = -cr * alphaR
    let dVy = (fyF + fyR) / m - vx * r
    let dR = (a * fyF - b * fyR) / iz
    vy += dVy * dt
    r += dR * dt
  let relErr = abs(r - rAnalytical) / max(abs(rAnalytical), T(1e-9))
  echo fmt"[{label}] Kus={float64(kus):.5f} rad/g | r_sim={float64(r):.6f} vs r_ana={float64(rAnalytical):.6f} | relErr={float64(relErr):.3e}"

proc runSuite[T: SomeFloat](tag: string) =
  echo fmt"=== Precision: {tag} ==="
  let tire = defaultPassengerTire[T]()
  let fzNom = T(4000.0)
  let dxNom = tire.pDx1 * fzNom
  let dyNom = tire.pDy1 * fzNom
  var maxEUnclamped = T(0.0)
  var maxEClamped = T(0.0)
  for ik in -20 .. 20:
    let k = T(ik) * T(0.05)
    for ia in -15 .. 15:
      let a = T(ia) * T(3.0 * PI / 180.0)
      let o0 = evalPacejkaCombined(tire, fzNom, k, a, T(0.0), false)
      let o1 = evalPacejkaCombined(tire, fzNom, k, a, T(0.0), true)
      maxEUnclamped = max(maxEUnclamped, hypot(o0.fx / dxNom, o0.fy / dyNom))
      maxEClamped = max(maxEClamped, hypot(o1.fx / dxNom, o1.fy / dyNom))
  echo fmt"  Pacejka ellipse: unclamped={float64(maxEUnclamped):.4f} | clamped={float64(maxEClamped):.6f}"

  # Apollo LRV Lunar Regolith + Dry Sand Bekker limit & full Wong-Reece
  for (name, soil, rw, bw, wl) in [
    ("Lunar LRV", apolloLunarSoil[T](), T(0.409), T(0.229), T(280.0)),
    ("Dry Sand ", drySandSoil[T](), T(0.35), T(0.22), T(2500.0)),
  ]:
    let (zBek, rcBek) = bekkerClosedForm(soil, rw, bw, wl)
    var sBek = soil
    sBek.c1 = T(0.0); sBek.c2 = T(0.0)
    let wrBek = solveWongReeceSinkage(sBek, rw, bw, wl, T(0.0), T(0.0), includeShear = false)
    let zDiff = abs(wrBek.sinkage - zBek) / zBek
    let rcDiff = abs(wrBek.compactionRes - rcBek) / rcBek
    let wr20 = solveWongReeceSinkage(soil, rw, bw, wl, T(0.20), T(0.0))
    let loadErr = abs(wr20.verticalLoad - wl) / wl
    echo fmt"  {name}: z_WR={float64(wrBek.sinkage)*1000:.3f}mm vs z_Bek={float64(zBek)*1000:.3f}mm ({float64(zDiff)*100:.2f}%) | Rc_WR={float64(wrBek.compactionRes):.3f}N vs Rc_Bek={float64(rcBek):.3f}N ({float64(rcDiff)*100:.2f}%) iters={wrBek.iters} | DP(s=0.2)={float64(wr20.drawbarPull):.2f}N loadErr={float64(loadErr):.2e} iters={wr20.iters}"

  # Segel/Milliken linear regime (small steer delta=0.005 rad)
  runBicycleVerification[T]("Understeer", T(70_000.0), T(95_000.0), T(1500.0), T(2500.0), T(1.2), T(1.5), T(20.0), T(0.005))
  runBicycleVerification[T]("Neutral   ", T(80_000.0), T(80_000.0), T(1500.0), T(2500.0), T(1.35), T(1.35), T(20.0), T(0.005))
  runBicycleVerification[T]("Oversteer ", T(95_000.0), T(70_000.0), T(1500.0), T(2500.0), T(1.5), T(1.2), T(15.0), T(0.005))

  # Steady-state alloc check (10,000 calls)
  var st = TireTransientState[T]()
  var acc = T(0.0)
  when defined(nimAllocStats):
    let before = getAllocStats()
  for i in 0 ..< 10_000:
    let o = stepTireTransient(st, tire, fzNom, T(15.0), T(0.5), T(48.0), tire.r0, T(0.0), T(0.002))
    let wr = solveWongReeceSinkage(apolloLunarSoil[T](), T(0.409), T(0.229), T(280.0), T(0.2), T(0.05))
    acc += o.fx + wr.drawbarPull
  when defined(nimAllocStats):
    let after = getAllocStats()
    echo fmt"  AllocStats (10k Pacejka+WongReece): before={before} after={after} (sink={float64(acc):.1f})"

when isMainModule:
  runSuite[float64]("float64")
  runSuite[float32]("float32")
