## Cycle 342 (Slot 2) engine-consistency probe (derived from the Cycle 341 probe). Mode 0: x += h*vbar (prototype);
## mode 1: x += h*v+ (TGS symplectic position update), pressure from vbar; mode 2: x += h*v+, pressure from v+.
## Cycle 341 (Slot 1) probes for Slice 86 hydraulics (Note 344). Generic 1-DOF linear
## actuator: mass m on a cylinder (piston area aA, annulus area aB), load force fL,
## viscous seal c, 4/3 valve (P->A, B->T for u>0; P->B, A->T for u<0), dead volumes.
## Scheme: linearly implicit coupled soft row (Note 343) with optional active-set
## cavitation floor. Reference: RK4 h=1e-6 with a rate-clamp floor.
## nim c -r -d:release --hints:off vault/prototypes/cycle341_hydraulic_probes.nim
import std/[math, strformat, sequtils]  # sequtils: min/max on seq

type Cyl = object
  m, aA, aB, stroke, v0, c, beta, cd, rho, pP, pT, aMax, pLam, pVap, fL: float

proc orif(P: Cyl; a, dp: float): float = P.cd * a * sqrt(2 / P.rho) * dp / pow(dp*dp + P.pLam*P.pLam, 0.25)
proc dorif(P: Cyl; a, dp: float): float =
  let r = dp*dp + P.pLam*P.pLam
  P.cd * a * sqrt(2 / P.rho) * (pow(r, -0.25) - 0.5 * dp * dp * pow(r, -1.25))

## valve opening areas for spool u in [-1, 1]
proc areas(P: Cyl; u: float): tuple[pa, at, pb, bt: float] =
  let up = max(u, 0.0) * P.aMax; let un = max(-u, 0.0) * P.aMax
  (up, un, un, up)

## net inflow to chambers A, B and their pressure derivatives (conductances)
proc qA(P: Cyl; u, pa: float): tuple[q, g: float] =
  let a = P.areas(u)
  (P.orif(a.pa, P.pP - pa) - P.orif(a.at, pa - P.pT), -(P.dorif(a.pa, P.pP - pa) + P.dorif(a.at, pa - P.pT)))
proc qB(P: Cyl; u, pb: float): tuple[q, g: float] =
  let a = P.areas(u)
  (P.orif(a.pb, P.pP - pb) - P.orif(a.bt, pb - P.pT), -(P.dorif(a.pb, P.pP - pb) + P.dorif(a.bt, pb - P.pT)))
proc volA(P: Cyl; x: float): float = P.aA * x + P.v0
proc volB(P: Cyl; x: float): float = P.aB * (P.stroke - x) + P.v0

type Led = object
  pump, throttle, fluid0, fluid1, seal, load, ke0, ke1: float

proc fluidE(P: Cyl; x, pa, pb: float): float =
  ## constant-beta elastic storage (gauge w.r.t. 0): V p^2 / (2 beta)
  P.volA(x) * pa * pa / (2 * P.beta) + P.volB(x) * pb * pb / (2 * P.beta)

type S = tuple[x, v, pa, pb: float]

proc stepImplicit(P: Cyl; s: var S; u, h: float; activeSet: bool; L: var Led) =
  let (q1, g1) = P.qA(u, s.pa); let (q2, g2) = P.qB(u, s.pb)
  let a1 = h * P.beta / P.volA(s.x); let a2 = h * P.beta / P.volB(s.x)
  var fixA, fixB = false
  var pa, pb, v: float
  for iter in 0 .. 3:
    # pA+ = b1 + d1 v, pB+ = b2 - d2 v   (fixed chamber: p = pVap, d = 0)
    let b1 = if fixA: P.pVap else: s.pa + a1 * q1 / (1 - a1 * g1)
    let d1 = if fixA: 0.0 else: a1 * P.aA / (1 - a1 * g1) * (-1.0)   # extension (v>0) grows V_A -> pressure falls
    let b2 = if fixB: P.pVap else: s.pb + a2 * q2 / (1 - a2 * g2)
    let d2 = if fixB: 0.0 else: a2 * P.aB / (1 - a2 * g2)
    # force on mass: pA aA - pB aB - c v - fL ;  pA = b1 + d1 v (d1 < 0), pB = b2 + d2 v
    let f0 = b1 * P.aA - b2 * P.aB - P.fL
    let ceff = P.c - d1 * P.aA + d2 * P.aB
    v = (P.m * s.v + h * f0) / (P.m + h * ceff)
    pa = b1 + d1 * v; pb = b2 + d2 * v
    if not activeSet:
      pa = max(pa, P.pVap); pb = max(pb, P.pVap); break
    var changed = false
    if not fixA and pa < P.pVap: (fixA = true; changed = true)
    if not fixB and pb < P.pVap: (fixB = true; changed = true)
    if not changed: break
  # ledger (discrete, per step): pump work = pP * (flow drawn from P), throttle = sum dp*q
  let ar = P.areas(u)
  let qPA = P.orif(ar.pa, P.pP - pa); let qAT = P.orif(ar.at, pa - P.pT)
  let qPB = P.orif(ar.pb, P.pP - pb); let qBT = P.orif(ar.bt, pb - P.pT)
  L.pump += h * (P.pP * (qPA + qPB) - P.pT * (qAT + qBT))
  L.throttle += h * ((P.pP - pa) * qPA + (pa - P.pT) * qAT + (P.pP - pb) * qPB + (pb - P.pT) * qBT)
  L.seal += h * P.c * v * v
  L.load += h * P.fL * v
  s.x += h * v; s.v = v; s.pa = pa; s.pb = pb

var gMode = 0
proc stepTheta(P: Cyl; s: var S; u, h, th: float; L: var Led) =
  ## theta-method soft row (th = 1: backward Euler with post-clamp; th = 0.5: trapezoidal)
  let (q1, g1) = P.qA(u, s.pa); let (q2, g2) = P.qB(u, s.pb)
  let a1 = h * P.beta / P.volA(s.x); let a2 = h * P.beta / P.volB(s.x)
  let e1 = a1 * q1 / (1 - th * a1 * g1); let k1 = -a1 * P.aA / (1 - th * a1 * g1)
  let e2 = a2 * q2 / (1 - th * a2 * g2); let k2 = a2 * P.aB / (1 - th * a2 * g2)
  let K = P.aA * k1 - P.aB * k2
  let f0 = s.pa * P.aA - s.pb * P.aB - P.c * s.v - P.fL
  let w = (P.m * s.v + h * f0 + h * th * (P.aA * e1 - P.aB * e2) + h * th * (1 - th) * K * s.v + h * th * P.c * s.v) /
          (P.m - h * th * th * K + h * th * P.c)
  let vb = th * w + (1 - th) * s.v
  let vp = if gMode == 2: w else: vb
  let pa = max(P.pVap, s.pa + e1 + k1 * vp); let pb = max(P.pVap, s.pb + e2 + k2 * vp)
  let pam = th * pa + (1 - th) * s.pa; let pbm = th * pb + (1 - th) * s.pb
  let ar = P.areas(u)
  let qPA = P.orif(ar.pa, P.pP - pam); let qAT = P.orif(ar.at, pam - P.pT)
  let qPB = P.orif(ar.pb, P.pP - pbm); let qBT = P.orif(ar.bt, pbm - P.pT)
  L.pump += h * (P.pP * (qPA + qPB) - P.pT * (qAT + qBT))
  L.throttle += h * ((P.pP - pam) * qPA + (pam - P.pT) * qAT + (P.pP - pbm) * qPB + (pbm - P.pT) * qBT)
  L.seal += h * P.c * vb * vb
  L.load += h * P.fL * vb
  s.x += h * (if gMode == 0: vb else: w); s.v = w; s.pa = pa; s.pb = pb

proc deriv(P: Cyl; s: S; u: float): S =
  let (q1, _) = P.qA(u, s.pa); let (q2, _) = P.qB(u, s.pb)
  var dpa = P.beta / P.volA(s.x) * (q1 - P.aA * s.v)
  var dpb = P.beta / P.volB(s.x) * (q2 + P.aB * s.v)
  if s.pa <= P.pVap and dpa < 0: dpa = 0
  if s.pb <= P.pVap and dpb < 0: dpb = 0
  (s.v, (s.pa * P.aA - s.pb * P.aB - P.c * s.v - P.fL) / P.m, dpa, dpb)

proc rk4(P: Cyl; s: var S; u, h: float) =
  template add(a: S; k: float; b: S): S = (a.x + k*b.x, a.v + k*b.v, a.pa + k*b.pa, a.pb + k*b.pb)
  let k1 = P.deriv(s, u); let k2 = P.deriv(add(s, h/2, k1), u)
  let k3 = P.deriv(add(s, h/2, k2), u); let k4 = P.deriv(add(s, h, k3), u)
  s = (s.x + h/6*(k1.x+2*k2.x+2*k3.x+k4.x), s.v + h/6*(k1.v+2*k2.v+2*k3.v+k4.v),
       s.pa + h/6*(k1.pa+2*k2.pa+2*k3.pa+k4.pa), s.pb + h/6*(k1.pb+2*k2.pb+2*k3.pb+k4.pb))

proc base(): Cyl =
  Cyl(m: 2000, aA: 0.0126, aB: 0.0069, stroke: 1.0, v0: 2e-4, c: 2e4, beta: 1.2e9, cd: 0.67, rho: 850,
      pP: 20e6, pT: 0.2e6, aMax: 1.2e-4, pLam: 1e4, pVap: 0.0, fL: 50e3)

## equilibrium start: valve closed (u=0), x=0.5, pA carries the load with pB = 2 MPa
proc start(P: Cyl): S = (0.5, 0.0, (P.fL + 2e6 * P.aB) / P.aA, 2e6)

proc uProfile(t: float; amp: float): float =
  ## stroke-safe: extend 0.3 s, abrupt full reversal 0.1 s, hold, retract 0.3 s at half
  if t < 0.5: 0.0 elif t < 0.8: amp elif t < 0.9: -amp elif t < 2.0: 0.0 elif t < 2.3: -amp * 0.5 else: 0.0

when isMainModule:
 for mode in 0 .. 2:
  gMode = mode
  echo "######## mode ", mode
  # ---- P1: active-set cavitation vs post-clamp, against RK4 reference -------------
  echo "P1 cavitation floor: abrupt valve reversal (amp 1.0), m=2000 kg, fL=50 kN"
  for (mass, amp) in [(2000.0, 1.0), (20000.0, 1.0), (60000.0, 1.0)]:
    var P = base(); P.m = mass
    let T = 5.0
    var sr = P.start; var refX: seq[float]; var refPb: seq[float]; var minP = 1e99
    let hr = 1e-6
    for i in 0 ..< int(T / hr):
      P.rk4(sr, uProfile(i.float * hr, amp), hr)
      minP = min(minP, min(sr.pa, sr.pb))
      if (i + 1) mod 4167 == 0 or false: discard
      if (i + 1) mod int(round(1.0/240/hr)) == 0: (refX.add sr.x; refPb.add sr.pb)
    echo &"  m={mass:.0f} amp={amp}: ref x(5)={sr.x:.6f} m, min chamber p={minP/1e6:.4f} MPa, x range=[{refX.min:.4f}, {refX.max:.4f}]"
    for aset in [false, true]:
      for hz in [240.0, 960.0, 3840.0, 15360.0]:
        var s = P.start; var L: Led; var dx = 0.0; var k = 0
        let h = 1.0 / hz; let every = int(round(hz / 240))
        for i in 0 ..< int(round(T * hz)):
          P.stepImplicit(s, uProfile(i.float * h, amp), h, aset, L)
          if (i + 1) mod every == 0 and k < refX.len:
            let t = (i + 1).float * h
            var near = false
            for sw in [0.5, 0.8, 0.9, 2.0, 2.3]:
              if t >= sw and t < sw + 0.02: near = true
            if not near: dx = max(dx, abs(s.x - refX[k]))
            inc k
        echo &"    floor={(if aset: \"active-set\" else: \"post-clamp\")} {hz:>6.0f} Hz: max|dx|={dx*1000:.4f} mm x(5)={s.x:.6f}"
    for hz in [240.0, 960.0, 3840.0]:
      var s = P.start; var L: Led; var dx = 0.0; var k = 0
      let h = 1.0 / hz; let every = int(round(hz / 240))
      for i in 0 ..< int(round(T * hz)):
        P.stepTheta(s, uProfile(i.float * h, amp), h, 0.5, L)
        if (i + 1) mod every == 0 and k < refX.len:
          let t = (i + 1).float * h
          var near = false
          for sw in [0.5, 0.8, 0.9, 2.0, 2.3]:
            if t >= sw and t < sw + 0.02: near = true
          if not near: dx = max(dx, abs(s.x - refX[k]))
          inc k
      echo &"    theta=0.5 post-clamp {hz:>6.0f} Hz: max|dx|={dx*1000:.4f} mm x(5)={s.x:.6f}"

  # ---- P2: energy ledger closure (no cavitation: amp 0.3, m=2000) ----------------
  echo "P2 ledger: pump = throttle + dFluid + seal + load + dKE (residual / pump)"
  for (th, hz) in [(1.0, 60.0), (1.0, 240.0), (1.0, 960.0), (0.5, 60.0), (0.5, 240.0), (0.5, 960.0)]:
    var P = base()
    var s = P.start; var L: Led
    L.fluid0 = P.fluidE(s.x, s.pa, s.pb); L.ke0 = 0.5 * P.m * s.v * s.v
    let h = 1.0 / hz
    for i in 0 ..< int(round(5.0 * hz)):
      P.stepTheta(s, uProfile(i.float * h, 0.3), h, th, L)
    L.fluid1 = P.fluidE(s.x, s.pa, s.pb); L.ke1 = 0.5 * P.m * s.v * s.v
    let res = L.pump - L.throttle - (L.fluid1 - L.fluid0) - L.seal - L.load - (L.ke1 - L.ke0)
    echo &"  theta={th} {hz:>5.0f} Hz: pump={L.pump:.1f} J throttle={L.throttle:.1f} dFluid={L.fluid1-L.fluid0:.1f} seal={L.seal:.1f} load={L.load:.1f} dKE={L.ke1-L.ke0:.2f} residual={res:.2f} J rel={abs(res)/abs(L.pump):.3e}"

  # ---- P3: steady extension speed vs closed form (u = 1, fL = 50 kN) ---------------
  echo "P3 steady speed vs orifice closed form"
  for fl in [0.0, 50e3, 150e3]:
    var P = base(); P.fL = fl; P.pLam = 1.0   # closed form uses the pure sqrt law
    # closed form: aA v = Cd a sqrt(2(pP-pA)/rho), aB v = Cd a sqrt(2(pB-pT)/rho), pA aA - pB aB = fL + c v
    var lo = 0.0; var hi = 5.0
    for _ in 0 ..< 200:
      let v = 0.5 * (lo + hi)
      let k = P.cd * P.aMax * sqrt(2 / P.rho)
      let pa = P.pP - (P.aA * v / k) ^ 2
      let pb = P.pT + (P.aB * v / k) ^ 2
      if pa * P.aA - pb * P.aB - P.c * v - fl > 0: lo = v else: hi = v
    let vcf = 0.5 * (lo + hi)
    for hz in [60.0, 240.0]:
      var s: S = (0.05, 0.0, (fl + 2e6 * P.aB) / P.aA, 2e6); var L: Led
      let h = 1.0 / hz
      for i in 0 ..< int(round(0.6 * hz)): P.stepImplicit(s, 1.0, h, true, L)
      echo &"  fL={fl/1e3:.0f} kN {hz:>4.0f} Hz: v={s.v:.6f} m/s closed form={vcf:.6f} rel={abs(s.v - vcf)/vcf:.3e}"

  # ---- P4: hydraulic natural frequency with a closed valve -------------------------
  echo "P4 locked-valve natural frequency vs sqrt(beta (aA^2/VA + aB^2/VB) / m)"
  for (beta, mass) in [(1.2e9, 2000.0), (0.3e9, 20000.0), (1.8e9, 500.0)]:
    var P = base(); P.beta = beta; P.m = mass; P.c = 0
    let kh = beta * (P.aA*P.aA / P.volA(0.5) + P.aB*P.aB / P.volB(0.5))
    let fAn = sqrt(kh / mass) / (2 * PI)
    for (th, hz) in [(1.0, 240.0), (1.0, 960.0), (0.5, 240.0), (0.5, 960.0), (0.5, 60.0)]:
      var s = P.start; s.v = 0.01; var L: Led
      let h = 1.0 / hz; var crossings: seq[float]; var prev = s.v
      for i in 0 ..< int(round(2.0 * hz)):
        P.stepTheta(s, 0.0, h, th, L)
        if prev > 0 and s.v <= 0: crossings.add (i + 1).float * h
        prev = s.v
      let fNum = if crossings.len >= 3: (crossings.len - 1).float / (crossings[^1] - crossings[0]) else: 0.0
      echo &"  beta={beta:.1e} m={mass:.0f}: analytic {fAn:.3f} Hz, theta={th} {hz:>5.0f} Hz step -> {fNum:.3f} Hz (rel {abs(fNum-fAn)/fAn:.3e}), amplitude decay v_end/v0={abs(s.v)/0.01:.3f}"
