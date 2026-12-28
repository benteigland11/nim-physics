## Pure generic marine propulsion and manoeuvring kernels.
##
## Four-quadrant propeller thrust/torque (Fourier series in the advance angle
## beta), first-quadrant quadratic KT curves, effective propeller wake, a
## singularity-free blended rudder slipstream inflow valid at bollard and in
## reverse, MMG-type rudder and hull manoeuvring forces, and cross-flow drag
## strips. All routines are allocation-free and generic over T: SomeFloat.
##
## Conventions (horizontal body plane): x forward, lateral axis to starboard is
## NOT assumed; the drift angle is beta = atan2(-v, u) with v the sway velocity
## in the caller's lateral axis, and the rudder outputs use the MMG signs
## X_R = -(1 - t_R) F_N sin(delta), Y_R = -(1 + a_H) F_N cos(delta),
## N_R = -(x_R' + a_H x_H') F_N cos(delta) (per unit length for N_R).

import std/math

type
  PropellerCoeffs4Q*[T] = object
    aT*, bT*, aQ*, bQ*: array[21, T]          ## CT/CQ Fourier in beta

  PropellerCurveKind* = enum
    pcFourier4Q
    pcQuadraticKT

  PropellerCurve*[T] = object
    case kind*: PropellerCurveKind
    of pcFourier4Q: fourier*: PropellerCoeffs4Q[T]
    of pcQuadraticKT: k0*, k1*, k2*: T        ## KT = k0 + k1 J + k2 J^2 (Q1 only; torque 0)

  PropellerEval*[T] = object
    thrust*, torque*, beta*, ct*: T

  HullMmgCoeffs*[T] = object
    lpp*, draft*, xG*: T
    r0*, xvv*, xvr*, xrr*, xvvvv*: T
    yv*, yr*, yvvv*, yvvr*, yvrr*, yrrr*: T
    nv*, nr*, nvvv*, nvvr*, nvrr*, nrrr*: T

  RudderMmgCoeffs*[T] = object
    area*, fAlpha*, tR*, aH*, xHdash*, xRdash*, lRdash*, gammaMinus*, gammaPlus*: T
    eps*, kappa*, etaRatio*, blendCosBeta*: T  ## etaRatio = Dp/H_R; blend default 0.1

const B470Table = [
  [2.5350E-02, 0.0000E-00, 2.4645E-03, 0.0000E-00],
  [1.7820E-01, -7.4777E-01, 2.6718E-02, -1.1081E-01],
  [1.4674E-02, -1.3822E-02, 1.6056E-03, 1.5909E-04],
  [2.8054E-02, 1.0077E-01, 6.5822E-03, 1.6455E-02],
  [-1.6328E-02, -1.1318E-02, -2.2497E-03, -2.0601E-03],
  [-5.3041E-02, 4.7186E-02, -7.8062E-03, 8.5343E-03],
  [6.0605E-04, 1.0666E-02, 2.4126E-04, 8.7856E-04],
  [3.6823E-02, -9.0239E-03, 6.1475E-03, -3.1327E-03],
  [-2.5429E-03, -7.8452E-03, -1.6065E-03, -9.6650E-04],
  [-1.7680E-02, 2.3941E-02, -3.3291E-03, 4.3190E-03],
  [2.7331E-03, 8.0787E-03, 1.2311E-03, 1.2453E-03],
  [2.1436E-02, -1.4942E-04, 3.1123E-03, 9.5986E-05],
  [-2.4782E-03, -3.1925E-03, -1.2559E-03, -7.9986E-04],
  [1.2317E-03, 9.2620E-03, 1.3948E-03, 1.5073E-03],
  [5.0980E-03, 1.5527E-03, 8.8397E-04, 2.4595E-04],
  [7.8076E-03, -6.5683E-03, 5.0358E-05, -1.6918E-03],
  [-3.7816E-03, -6.1655E-04, -7.9990E-04, 5.1603E-04],
  [3.5353E-03, 5.1033E-03, 1.3345E-03, 1.1504E-03],
  [5.3014E-03, -6.0263E-04, 1.1928E-03, -4.7976E-04],
  [2.1940E-03, -8.2244E-03, -1.3556E-04, -1.4566E-03],
  [-2.8306E-03, -6.3789E-04, -7.0825E-04, 2.3280E-04]]

func b4_70Coeffs*[T](): PropellerCoeffs4Q[T] =
  ## Wageningen B4-70 four-quadrant Fourier coefficients (Smogeli 2006 Table A.3).
  for k in 0 .. 20:
    result.aT[k] = T(B470Table[k][0])
    result.bT[k] = T(B470Table[k][1])
    result.aQ[k] = T(B470Table[k][2])
    result.bQ[k] = T(B470Table[k][3])

func fourierCurve*[T](c: PropellerCoeffs4Q[T]): PropellerCurve[T] {.inline.} =
  PropellerCurve[T](kind: pcFourier4Q, fourier: c)

func quadraticKtCurve*[T](k0, k1, k2: T): PropellerCurve[T] {.inline.} =
  PropellerCurve[T](kind: pcQuadraticKT, k0: k0, k1: k1, k2: k2)

func evalPropeller*[T](c: PropellerCurve[T]; va, n, d, rho: T): PropellerEval[T] =
  ## Propeller thrust and torque for signed advance speed va and signed shaft
  ## speed n (rev/s). Fourier curves are valid in all four quadrants with
  ## beta = atan2(va, 0.7 pi n d); quadratic KT curves use J = va/(n d) and
  ## return zero thrust at n = 0.
  case c.kind
  of pcFourier4Q:
    let om = T(0.7) * T(PI) * n * d
    let beta = arctan2(va, om)
    var ct, cq: T
    for k in 0 .. 20:
      let cs = cos(T(k) * beta)
      let sn = sin(T(k) * beta)
      ct += c.fourier.aT[k] * cs + c.fourier.bT[k] * sn
      cq += c.fourier.aQ[k] * cs + c.fourier.bQ[k] * sn
    let q = T(0.5) * rho * (va * va + om * om)
    let area = T(PI) / T(4) * d * d
    result.thrust = ct * q * area
    result.torque = cq * q * area * d
    result.beta = beta
    result.ct = ct
  of pcQuadraticKT:
    if n == T(0) or d == T(0):
      return PropellerEval[T]()
    let j = va / (n * d)
    let kt = c.k0 + c.k1 * j + c.k2 * j * j
    result.thrust = rho * n * n * d * d * d * d * kt
    result.torque = T(0)
    result.beta = arctan2(va, T(0.7) * T(PI) * n * d)
    result.ct = T(0)

func effectiveWake*[T](wP0, beta, xPdash, rDash: T): T {.inline.} =
  ## MMG effective wake fraction w_P = w_P0 exp(-4 (beta - x_P' r')^2).
  wP0 * exp(-T(4) * (beta - xPdash * rDash) * (beta - xPdash * rDash))

func rudderSlipstreamUR*[T](va, uR0, n, thrust, d, rho, kappa, etaRatio, eps,
                            blendCosBeta: T): T =
  ## Longitudinal rudder inflow u_R from a blended, singularity-free actuator
  ## disk model. Ahead branch (rudder downstream): u_RP = u_R0 + kappa s_A with
  ## s_A = sqrt(max(va^2 + q, 0)) - |va|; astern branch: u_RP = u_R0 - (1-kappa) s_R
  ## with s_R = sqrt(va^2 + |q|) - |va|; q = 8 T / (rho pi d^2). The branches are
  ## blended with a smoothstep on cos(beta) = 0.7 pi n d / sqrt(va^2 + (0.7 pi n d)^2)
  ## over +/- blendCosBeta, then combined as a signed square with the hull-wake
  ## inflow u_R0 and scaled by eps.
  if d <= T(0) or rho <= T(0):
    return T(0)
  let q = T(8) * thrust / (rho * T(PI) * d * d)
  let absVa = abs(va)
  let sA = sqrt(max(va * va + q, T(0))) - absVa
  let sR = sqrt(va * va + abs(q)) - absVa
  let uA = uR0 + kappa * sA
  let uRv = uR0 - (T(1) - kappa) * sR
  let om = T(0.7) * T(PI) * n * d
  let den = sqrt(va * va + om * om)
  let cb = if den > T(0): om / den else: T(0)
  var uRP: T
  if blendCosBeta > T(0):
    let t = clamp((cb + blendCosBeta) / (T(2) * blendCosBeta), T(0), T(1))
    let sg = t * t * (T(3) - T(2) * t)
    uRP = sg * uA + (T(1) - sg) * uRv
  else:
    uRP = if n >= T(0): uA else: uRv
  let p = etaRatio * uRP * abs(uRP) + (T(1) - etaRatio) * uR0 * abs(uR0)
  if p == T(0): T(0) else: eps * copySign(sqrt(abs(p)), p)

func evalRudderMmg*[T](c: RudderMmgCoeffs[T]; rho, uR, U, beta, rDash,
                       delta: T): tuple[x, y, nPerL, fN, alphaR: T] =
  ## MMG rudder forces. beta is the drift angle atan2(-v, u); the rudder inflow
  ## angle is beta_R = beta - l_R' r'. Returns surge force x, lateral force y and
  ## the yaw moment about midship divided by L (nPerL), plus F_N and alpha_R.
  let betaR = beta - c.lRdash * rDash
  let gR = if betaR < T(0): c.gammaMinus else: c.gammaPlus
  let vR = U * gR * betaR
  let ur2 = uR * uR + vR * vR
  let alphaR = delta - arctan2(vR, uR)
  let fN = T(0.5) * rho * c.area * ur2 * c.fAlpha * sin(alphaR)
  let cd = cos(delta)
  (x: -(T(1) - c.tR) * fN * sin(delta),
   y: -(T(1) + c.aH) * fN * cd,
   nPerL: -(c.xRdash + c.aH * c.xHdash) * fN * cd,
   fN: fN,
   alphaR: alphaR)

func evalHullMmg*[T](c: HullMmgCoeffs[T]; rho, u, vm, r: T): tuple[x, y, nMid: T] =
  ## MMG hull manoeuvring forces from nondimensional derivatives, with u the
  ## surge and vm the sway velocity at midship. Moment about midship.
  let uu = sqrt(u * u + vm * vm)
  if uu <= T(0):
    return (T(0), T(0), T(0))
  let vd = vm / uu
  let rd = r * c.lpp / uu
  let qd = T(0.5) * rho * c.lpp * c.draft * uu * uu
  let x = qd * (-c.r0 + c.xvv * vd * vd + c.xvr * vd * rd + c.xrr * rd * rd +
                c.xvvvv * vd * vd * vd * vd)
  let y = qd * (c.yv * vd + c.yr * rd + c.yvvv * vd * vd * vd +
                c.yvvr * vd * vd * rd + c.yvrr * vd * rd * rd + c.yrrr * rd * rd * rd)
  let n = qd * c.lpp * (c.nv * vd + c.nr * rd + c.nvvv * vd * vd * vd +
                c.nvvr * vd * vd * rd + c.nvrr * vd * rd * rd + c.nrrr * rd * rd * rd)
  (x, y, n)

func evalCrossFlowStrips*[T](rho, cd, draft, lpp: T; nStrips: int; v,
                             r: T): tuple[y, n: T] =
  ## Cross-flow drag integrated over nStrips equal strips along the hull
  ## (midpoint rule), v and r at midship; moment about midship.
  if nStrips <= 0 or lpp <= T(0):
    return (T(0), T(0))
  let dx = lpp / T(nStrips)
  var y, n: T
  for i in 0 ..< nStrips:
    let xi = -lpp / T(2) + (T(i) + T(0.5)) * dx
    let vl = v + xi * r
    let f = -T(0.5) * rho * cd * draft * dx * abs(vl) * vl
    y += f
    n += xi * f
  (y, n)

func kvlcc2L7Hull*[T](): HullMmgCoeffs[T] =
  ## KVLCC2 L7 model hull derivatives (MMG standard method fixture).
  HullMmgCoeffs[T](
    lpp: T(7.0), draft: T(0.46), xG: T(0.25),
    r0: T(0.022), xvv: T(-0.040), xvr: T(0.002), xrr: T(0.011), xvvvv: T(0.771),
    yv: T(-0.315), yr: T(0.083), yvvv: T(-1.607), yvvr: T(0.379), yvrr: T(-0.391), yrrr: T(0.008),
    nv: T(-0.137), nr: T(-0.049), nvvv: T(-0.030), nvvr: T(-0.294), nvrr: T(0.055), nrrr: T(-0.013))

func kvlcc2L7Rudder*[T](): RudderMmgCoeffs[T] =
  ## KVLCC2 L7 model rudder / interaction coefficients (MMG standard method fixture).
  RudderMmgCoeffs[T](
    area: T(0.0539), fAlpha: T(2.747), tR: T(0.387), aH: T(0.312), xHdash: T(-0.464),
    xRdash: T(-0.500), lRdash: T(-0.710), gammaMinus: T(0.395), gammaPlus: T(0.640),
    eps: T(1.09), kappa: T(0.50), etaRatio: T(0.216 / 0.345), blendCosBeta: T(0.1))

func kvlcc2L7PropellerCurve*[T](): PropellerCurve[T] =
  ## KVLCC2 L7 quadratic open-water curve KT = 0.2931 - 0.2753 J - 0.1385 J^2.
  quadraticKtCurve(T(0.2931), T(-0.2753), T(-0.1385))
