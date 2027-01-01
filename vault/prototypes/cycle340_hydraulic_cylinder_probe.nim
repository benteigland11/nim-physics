## Cycle 340 (Slot 0) probe: hydraulic cylinder coupling schemes on the Naya et al. (2011)
## rod + cylinder benchmark (Arch. Mech. Eng. 58(2), doi 10.2478/v10180-011-0016-4).
## Reduced to one coordinate theta. Constant bulk modulus (beta is a probe assumption:
## the paper's beta(p) constants a, b are not given in the text).
## nim c -r -d:release --hints:off vault/prototypes/cycle340_hydraulic_cylinder_probe.nim
import std/[math, strformat, os, strutils]

type Par = object
  L, m, M, A, l, c, cd, rho, pP, pT, so, g, beta, aMax, pLam, v0, pVap: float

var P = Par(L: 1, m: 200, M: 250, A: 0.0065, l: 0.442, c: 1e5, cd: 0.67, rho: 850,
            pP: 7.6e6, pT: 0.1e6, so: 0.5, g: 9.81, beta: 1.2e9, aMax: 0.0005, pLam: 1e4, v0: 0.0, pVap: 0.0)
let Bx = sqrt(3.0) / 2

proc inertia(): float = P.m * P.L * P.L / 3 + P.M * P.L * P.L
proc geo(th: float): tuple[s, J: float] =
  let x = 0.5 * cos(th); let y = 0.5 * sin(th)
  let dx = x - Bx; let dy = y
  let s = hypot(dx, dy)
  (s, (dx * (-0.5 * sin(th)) + dy * (0.5 * cos(th))) / s)
proc tauG(th: float): float = -P.g * cos(th) * (P.m * P.L / 2 + P.M * P.L)

## Regularized turbulent orifice: q = cd*A*sqrt(2/rho) * dp / (dp^2 + pLam^2)^(1/4)
## (finite slope at dp = 0, -> sqrt law for |dp| >> pLam).
proc orif(a, dp: float): float = P.cd * a * sqrt(2 / P.rho) * dp / pow(dp*dp + P.pLam*P.pLam, 0.25)
proc dorif(a, dp: float): float =
  let r = dp*dp + P.pLam*P.pLam
  P.cd * a * sqrt(2 / P.rho) * (pow(r, -0.25) - 0.5 * dp * dp * pow(r, -1.25))

var kappa0 = 0.0
var stepMode = 0
proc kap(t: float): float =
  case stepMode
  of 0: (if t <= 2: kappa0 elif t <= 6: kappa0 - 0.01 else: kappa0 + 0.01)
  else: (if t <= 1: kappa0 elif t <= 3: kappa0 - 0.05 else: kappa0 + 0.05)   # adversarial 5x spool step

proc flows(p1, p2, k: float): (float, float) =
  let ai = P.aMax * k; let ao = P.aMax * (1 - k)
  (orif(ai, P.pP - p1) - orif(ao, p1 - P.pT), orif(ao, P.pP - p2) - orif(ai, p2 - P.pT))

type St = array[4, float]   # theta, omega, p1, p2
proc deriv(x: St; t: float): St =
  let (s, J) = geo(x[0]); let sd = J * x[1]
  let l1 = 0.5 * P.l + P.so - s; let l2 = 0.5 * P.l + s - P.so
  let (q1, q2) = flows(x[2], x[3], kap(t))
  let F = (x[3] - x[2]) * P.A - P.c * sd
  var d1 = P.beta / (P.A * l1 + P.v0) * (P.A * sd + q1)
  var d2 = P.beta / (P.A * l2 + P.v0) * (-P.A * sd + q2)
  if x[2] <= P.pVap and d1 < 0: d1 = 0   # cavitation floor (vapour pressure)
  if x[3] <= P.pVap and d2 < 0: d2 = 0
  [x[1], (tauG(x[0]) + J * F) / inertia(), d1, d2]

proc equilibrium(): St =
  let th0 = PI / 6
  let (_, J) = geo(th0)
  let dp = -tauG(th0) / (J * P.A)
  # Solve kappa so that both chambers have zero net flow and p2 - p1 = dp (bisection on p1).
  var lo = P.pT + 1.0; var hi = P.pP - dp - 1.0
  for _ in 0 ..< 200:
    let p1 = 0.5 * (lo + hi); let p2 = p1 + dp
    # chamber 1 balance gives r = Ai/Ao; check chamber 2 with the same r
    let r = sqrt((p1 - P.pT) / (P.pP - p1))
    let f2 = sqrt(P.pP - p2) - r * sqrt(p2 - P.pT)
    if f2 > 0: lo = p1 else: hi = p1
  let p1 = 0.5 * (lo + hi)
  let r = sqrt((p1 - P.pT) / (P.pP - p1))
  kappa0 = r / (1 + r)
  [th0, 0.0, p1, p1 + dp]

type Rec = seq[array[5, float]]

proc runRef(T, h, recDt: float): Rec =
  var x = equilibrium(); var t = 0.0
  let n = int(round(T / h)); let every = int(round(recDt / h))
  for i in 0 ..< n:
    let k1 = deriv(x, t)
    var y: St
    for j in 0..3: y[j] = x[j] + h/2*k1[j]
    let k2 = deriv(y, t + h/2)
    for j in 0..3: y[j] = x[j] + h/2*k2[j]
    let k3 = deriv(y, t + h/2)
    for j in 0..3: y[j] = x[j] + h*k3[j]
    let k4 = deriv(y, t + h)
    for j in 0..3: x[j] += h/6*(k1[j] + 2*k2[j] + 2*k3[j] + k4[j])
    t += h
    if (i + 1) mod every == 0: result.add [t, x[0], x[1], x[2], x[3]]

## scheme 0: explicit (symplectic Euler mechanics, forward-Euler pressures)
## scheme 1: linearly implicit coupled (backward Euler in omega, p1, p2; orifice linearized
##           about p_n; geometry frozen at theta_n) == one soft velocity row on the actuator.
proc runScheme(scheme: int; T, h, recDt: float): tuple[rec: Rec; blew: bool; maxP: float] =
  var x = equilibrium(); var t = 0.0
  let n = int(round(T / h)); let every = max(1, int(round(recDt / h)))
  let Iz = inertia()
  for i in 0 ..< n:
    let k = kap(t + h)
    let (s, J) = geo(x[0])
    let l1 = 0.5 * P.l + P.so - s; let l2 = 0.5 * P.l + s - P.so
    let (q1, q2) = flows(x[2], x[3], k)
    if scheme == 0:
      let F = (x[3] - x[2]) * P.A - P.c * J * x[1]
      let om = x[1] + h * (tauG(x[0]) + J * F) / Iz
      let sd = J * om
      x[2] = max(P.pVap, x[2] + h * P.beta / (P.A * l1 + P.v0) * (P.A * sd + q1))
      x[3] = max(P.pVap, x[3] + h * P.beta / (P.A * l2 + P.v0) * (-P.A * sd + q2))
      x[1] = om
    else:
      let ai = P.aMax * k; let ao = P.aMax * (1 - k)
      let g1 = -(dorif(ai, P.pP - x[2]) + dorif(ao, x[2] - P.pT))
      let g2 = -(dorif(ao, P.pP - x[3]) + dorif(ai, x[3] - P.pT))
      let a1 = h * P.beta / (P.A * l1 + P.v0); let a2 = h * P.beta / (P.A * l2 + P.v0)
      let e1 = 1 - a1 * g1; let e2 = 1 - a2 * g2
      # p1+ = b1 + d1*sd+,  p2+ = b2 - d2*sd+
      let b1 = x[2] + a1 * q1 / e1; let d1 = a1 * P.A / e1
      let b2 = x[3] + a2 * q2 / e2; let d2 = a2 * P.A / e2
      # F(sd) = A(b2 - b1) - (A(d1 + d2) + c) sd   (soft actuator row)
      let f0 = P.A * (b2 - b1); let ceff = P.A * (d1 + d2) + P.c
      let om = (Iz * x[1] + h * (tauG(x[0]) + J * f0)) / (Iz + h * J * J * ceff)
      let sd = J * om
      x[2] = max(P.pVap, b1 + d1 * sd); x[3] = max(P.pVap, b2 - d2 * sd)  # floor applied after the solve (approximate)
      x[1] = om
    x[0] += h * x[1]
    t += h
    for j in 0..3:
      if classify(x[j]) in {fcNan, fcInf} or abs(x[2]) > 1e9 or abs(x[3]) > 1e9:
        return (result.rec, true, result.maxP)
    result.maxP = max(result.maxP, max(x[2], x[3]))
    if (i + 1) mod every == 0: result.rec.add [t, x[0], x[1], x[2], x[3]]

proc compare(a, rr: Rec): tuple[ds, dp: float] =
  ## match by time: reference records every 1/240 s
  var r: Rec
  for x in a:
    let k = int(round(x[0] * 240)) - 1
    if k >= 0 and k < rr.len: r.add rr[k]
  let n = min(a.len, r.len)
  for i in 0 ..< n:
    let tt = r[i][0]
    var near = false
    for sw in [1.0, 2.0, 3.0, 6.0]:
      if tt >= sw - 1e-9 and tt < sw + 0.02: near = true
    if near: continue
    result.ds = max(result.ds, abs(geo(a[i][1]).s - geo(r[i][1]).s))
    result.dp = max(result.dp, max(abs(a[i][3] - r[i][3]), abs(a[i][4] - r[i][4])))

when isMainModule:
  let args = commandLineParams()
  for (betaArg, v0Arg) in [(1.2e9, 0.0), (1.8e9, 2e-4)]:
    for sm in [0, 1]:
      P.beta = betaArg; P.v0 = v0Arg; stepMode = sm
      let T = 10.0
      let refR = runRef(T, 1e-6, 1.0/240)
      let x0 = equilibrium()
      let last = refR[^1]
      echo &"== beta={betaArg:.2e} spool={(if sm == 0: \"Naya +-0.01\" else: \"adversarial +-0.05\")} kappa0={kappa0:.6f} p1_0={x0[2]/1e6:.4f} p2_0={x0[3]/1e6:.4f} MPa ref s(10)={geo(last[1]).s:.6f} p1={last[3]/1e6:.4f} p2={last[4]/1e6:.4f}"
      var pk1, pk2 = 0.0
      for r in refR: (pk1 = max(pk1, r[3]); pk2 = max(pk2, r[4]))
      var smin, smax = 0.5
      for r in refR: (smin = min(smin, geo(r[1]).s); smax = max(smax, geo(r[1]).s))
      echo &"   ref peak p1={pk1/1e6:.4f} p2={pk2/1e6:.4f} MPa v0={v0Arg} s range=[{smin:.4f}, {smax:.4f}] (stroke [0.279, 0.721])"
      for scheme in [0, 1]:
        for hz in [60.0, 240.0, 960.0, 3840.0, 15360.0]:
          let r = runScheme(scheme, T, 1.0 / hz, 1.0/240)
          if r.blew:
            echo &"   scheme={(if scheme == 0: \"explicit\" else: \"implicit\")} {hz:>6.0f} Hz: BLEW UP (after {r.rec.len} records)"
          else:
            let (ds, dp) = compare(r.rec, refR)
            echo &"   scheme={(if scheme == 0: \"explicit\" else: \"implicit\")} {hz:>6.0f} Hz: max|ds|={ds*1000:.4f} mm max|dp|={dp/1e6:.4f} MPa peakP={r.maxP/1e6:.4f}"
