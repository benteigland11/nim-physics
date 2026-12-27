## Cycle 230 (Slot 2): KVLCC2 L7 MMG 3-DOF reference prototype for Slice 58 external validation.
## Parameters: ShipMMG tests/test_mmg_3dof.py fixture ship_KVLCC2_L7_model (MMG standard method,
## Yasukawa & Yoshimura 2015). Compares the original MMG rudder inflow with the note-230 blended
## unified slipstream (same KT quadratic), f64/f32. Prototype only (vault), not src.
import std/[math, strformat]

type P[T] = object
  rho, L, B, d, nabla, xG, Dp, HR, AR, tP, wP0, mxd, myd, jzd, tR, xRd, aH, xHd, gm, gp, lRd, xPd, eps, kappa, fa: T
  k0, k1, k2, R0, Xvv, Xvr, Xrr, Xvvvv, Yv, Yr, Yvvv, Yvvr, Yvrr, Yrrr, Nv, Nr, Nvvv, Nvvr, Nvrr, Nrrr: T

proc kv[T](): P[T] =
  P[T](rho: T(1025), L: T(7.0), B: T(1.27), d: T(0.46), nabla: T(3.27), xG: T(0.25), Dp: T(0.216), HR: T(0.345), AR: T(0.0539),
    tP: T(0.220), wP0: T(0.40), mxd: T(0.022), myd: T(0.223), jzd: T(0.011), tR: T(0.387), xRd: T(-0.5), aH: T(0.312), xHd: T(-0.464),
    gm: T(0.395), gp: T(0.640), lRd: T(-0.710), xPd: T(-0.690), eps: T(1.09), kappa: T(0.50), fa: T(2.747),
    k0: T(0.2931), k1: T(-0.2753), k2: T(-0.1385), R0: T(0.022), Xvv: T(-0.040), Xvr: T(0.002), Xrr: T(0.011), Xvvvv: T(0.771),
    Yv: T(-0.315), Yr: T(0.083), Yvvv: T(-1.607), Yvvr: T(0.379), Yvrr: T(-0.391), Yrrr: T(0.008),
    Nv: T(-0.137), Nr: T(-0.049), Nvvv: T(-0.030), Nvvr: T(-0.294), Nvrr: T(0.055), Nrrr: T(-0.013))

proc slipUnified[T](va, n, thrust, d, rho, km, eta, eps: T): T =
  ## note 230 unified form, uR0 = va (wR = wP), blend b = 0.1
  let q = T(8) * thrust / (rho * T(PI) * d * d)
  let uA = va + km * (sqrt(max(va*va + q, T(0))) - abs(va))
  let uRv = va - (T(1) - km) * (sqrt(va*va + abs(q)) - abs(va))
  let om = T(0.7) * T(PI) * n * d
  let den = sqrt(va*va + om*om)
  let cb = if den > T(0): om / den else: T(0)
  let t = clamp((cb + T(0.1)) / T(0.2), T(0), T(1))
  let sg = t * t * (T(3) - T(2) * t)
  let uRP = sg * uA + (T(1) - sg) * uRv
  let p = eta * uRP * abs(uRP) + (T(1) - eta) * va * abs(va)
  if p == T(0): T(0) else: eps * copySign(sqrt(abs(p)), p)

proc deriv[T](p: P[T]; u, v, r, delta, n: T; unified: bool): tuple[du, dv, dr: T] =
  let m = p.rho * p.nabla
  let izg = m * (T(0.25) * p.L)^2
  let mx = T(0.5) * p.rho * p.L * p.L * p.d * p.mxd
  let my = T(0.5) * p.rho * p.L * p.L * p.d * p.myd
  let jz = T(0.5) * p.rho * p.L^4 * p.d * p.jzd
  let U = sqrt(u*u + v*v)
  let beta = if U > T(0): arctan2(-v, u) else: T(0)
  let vd = if U > T(0): v / U else: T(0)
  let rd = if U > T(0): r * p.L / U else: T(0)
  let wP = p.wP0 * exp(-T(4) * (beta - p.xPd * rd)^2)
  let va = (T(1) - wP) * u
  let J = if n != T(0): va / (n * p.Dp) else: T(0)
  let KT = p.k0 + p.k1 * J + p.k2 * J * J
  let thrust = p.rho * n * n * p.Dp^4 * KT
  let XP = (T(1) - p.tP) * thrust
  let eta = p.Dp / p.HR
  var uR: T
  if unified:
    uR = slipUnified(va, n, thrust, p.Dp, p.rho, p.kappa, eta, p.eps)
  else:
    uR = p.eps * va * sqrt(eta * (T(1) + p.kappa * (sqrt(T(1) + T(8) * KT / (T(PI) * J * J)) - T(1)))^2 + (T(1) - eta))
  let betaR = beta - p.lRd * rd
  let gR = if betaR < T(0): p.gm else: p.gp
  let vR = U * gR * betaR
  let UR2 = uR*uR + vR*vR
  let alphaR = delta - arctan2(vR, uR)
  let FN = T(0.5) * p.rho * p.AR * UR2 * p.fa * sin(alphaR)
  let XR = -(T(1) - p.tR) * FN * sin(delta)
  let YR = -(T(1) + p.aH) * FN * cos(delta)
  let NR = -(p.xRd * p.L + p.aH * p.xHd * p.L) * FN * cos(delta)
  let qd = T(0.5) * p.rho * p.L * p.d * U * U
  let XH = qd * (-p.R0 + p.Xvv*vd*vd + p.Xvr*vd*rd + p.Xrr*rd*rd + p.Xvvvv*vd^4)
  let YH = qd * (p.Yv*vd + p.Yr*rd + p.Yvvv*vd^3 + p.Yvvr*vd*vd*rd + p.Yvrr*vd*rd*rd + p.Yrrr*rd^3)
  let NH = qd * p.L * (p.Nv*vd + p.Nr*rd + p.Nvvv*vd^3 + p.Nvvr*vd*vd*rd + p.Nvrr*vd*rd*rd + p.Nrrr*rd^3)
  let X = XH + XR + XP
  let Y = YH + YR
  let N = NH + NR
  # solve [[m+my, xG m],[xG m, IzG + xG^2 m + Jz]] [dv, dr] = [Y - (m+mx) u r, N - xG m u r]
  let du = (X + (m + my) * v * r + p.xG * m * r * r) / (m + mx)
  let a11 = m + my; let a12 = p.xG * m; let a22 = izg + p.xG * p.xG * m + jz
  let b1 = Y - (m + mx) * u * r; let b2 = N - p.xG * m * u * r
  let det = a11 * a22 - a12 * a12
  ((du), (b1 * a22 - a12 * b2) / det, (a11 * b2 - a12 * b1) / det)

proc rk4[T](p: P[T]; s: var array[6, T]; delta, n, h: T; unified: bool) =
  proc f(x: array[6, T]): array[6, T] =
    let d = deriv(p, x[0], x[1], x[2], delta, n, unified)
    [d.du, d.dv, d.dr, x[0]*cos(x[5]) - x[1]*sin(x[5]), x[0]*sin(x[5]) + x[1]*cos(x[5]), x[2]]
  let k1 = f(s)
  var t: array[6, T]
  for i in 0..5: t[i] = s[i] + h/T(2)*k1[i]
  let k2 = f(t)
  for i in 0..5: t[i] = s[i] + h/T(2)*k2[i]
  let k3 = f(t)
  for i in 0..5: t[i] = s[i] + h*k3[i]
  let k4 = f(t)
  for i in 0..5: s[i] += h/T(6)*(k1[i] + T(2)*k2[i] + T(2)*k3[i] + k4[i])

proc turning[T](p: P[T]; sgn: T; unified: bool; rate: T; h: T): tuple[ad, tr, td, drift, uRatio: T] =
  let n = T(17.95)
  var s: array[6, T] = [T(1.179), T(0), T(0), T(0), T(0), T(0)]
  var delta = T(0)
  let target = sgn * T(35) * T(PI) / T(180)
  var got90, got180 = false
  var t = T(0)
  while t < T(400):
    if rate > T(0): delta += clamp(target - delta, -rate*h, rate*h) else: delta = target
    rk4(p, s, delta, n, h, unified)
    t += h
    if not got90 and abs(s[5]) >= T(PI)/T(2): got90 = true; result.ad = s[3] / p.L; result.tr = abs(s[4]) / p.L
    if not got180 and abs(s[5]) >= T(PI): got180 = true; result.td = abs(s[4]) / p.L
  result.drift = radToDeg(arctan2(-s[1], s[0]))
  result.uRatio = sqrt(s[0]*s[0] + s[1]*s[1]) / T(1.179)

proc zigzag[T](p: P[T]; unified: bool; rate: T; h: T): seq[T] =
  let n = T(17.95)
  var s: array[6, T] = [T(1.179), T(0), T(0), T(0), T(0), T(0)]
  var cmd = T(10) * T(PI) / T(180); var delta = T(0)
  var phase = 0; var peak = T(0)
  var t = T(0)
  # with this convention +delta gives +r (check printed)
  while t < T(400) and result.len < 2:
    delta += clamp(cmd - delta, -rate*h, rate*h)
    rk4(p, s, delta, n, h, unified)
    t += h
    let psi = radToDeg(s[5])
    if cmd > 0 and psi >= T(10): cmd = -cmd; phase = 1; peak = psi
    elif cmd < 0 and psi <= T(-10): cmd = -cmd; phase = 2; peak = psi
    if phase == 1:
      peak = max(peak, psi)
      if s[2] < 0: result.add(peak - T(10)); phase = 0
    elif phase == 2:
      peak = min(peak, psi)
      if s[2] > 0: result.add(-T(10) - peak); phase = 0

proc go[T](label: string) =
  let p = kv[T]()
  let rate = T(15.8) * T(PI) / T(180)   # 2.32 deg/s full scale * sqrt(320/7) (Froude scaling)
  echo "== ", label
  for unified in [false, true]:
    for sgn in [T(1), T(-1)]:
      for rr in [T(0), rate]:
        let r = turning(p, sgn, unified, rr, T(0.01))
        echo &"  turning 35deg sgn={sgn:+.0f} rate={radToDeg(rr):.1f}deg/s unified={unified}: AD/L={r.ad:.4f} TR/L={r.tr:.4f} TD/L={r.td:.4f} drift={r.drift:+.3f}deg U/U0={r.uRatio:.4f}"
    let z = zigzag(p, unified, rate, T(0.01))
    echo &"  zigzag 10/10 unified={unified}: overshoots(deg)={z}"
  let r1 = turning(p, T(1), true, rate, T(0.005))
  echo &"  h-halving check unified sgn=+1 h=0.005: AD/L={r1.ad:.4f} TD/L={r1.td:.4f}"
  var k = deriv(p, T(1.179), T(0), T(0), T(0), T(17.95), false)
  echo &"  straight-run du/dt at u=1.179, n=17.95 (orig MMG): {k.du:+.5f} m/s^2"

go[float64]("float64")
go[float32]("float32")
