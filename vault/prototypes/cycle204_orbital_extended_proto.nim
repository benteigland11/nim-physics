## Cycle 204 (Slot 0) Extended Verification:
## 1. Rein-Tamayo incremental (f-1, gdot-1) in float32 Wisdom-Holman
## 2. Eccentric Sun-Jupiter-Comet (e=0.9) WH vs Verlet
## 3. Gravity-gradient pitch libration analytical frequency
## 4. Clohessy-Wiltshire LVLH 2-impulse rendezvous vs nonlinear Kepler
## 5. Variable-mass Tsiolkovsky exact finite-burn delta-V
## 6. Zero steady-state allocations (-d:nimAllocStats)

import std/[math, strformat]

type
  V3[T: SomeFloat] = object
    x*, y*, z*: T

func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`[T: SomeFloat](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T: SomeFloat](a, b: V3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lenSq[T: SomeFloat](a: V3[T]): T {.inline.} = dot(a, a)
func len[T: SomeFloat](a: V3[T]): T {.inline.} = sqrt(lenSq(a))

func stumpff[T: SomeFloat](z: T): tuple[c2, c3: T] {.inline.} =
  let az = abs(z)
  if az <= T(1e-3):
    let c2 = T(1.0 / 2.0) + z * (T(-1.0 / 24.0) + z * (T(1.0 / 720.0) +
             z * (T(-1.0 / 40320.0) + z * (T(1.0 / 3628800.0) +
             z * (T(-1.0 / 479001600.0) + z * T(1.0 / 87178291200.0))))))
    let c3 = T(1.0 / 6.0) + z * (T(-1.0 / 120.0) + z * (T(1.0 / 5040.0) +
             z * (T(-1.0 / 362880.0) + z * (T(1.0 / 39916800.0) +
             z * (T(-1.0 / 6227020800.0) + z * T(1.0 / 1307674368000.0))))))
    return (c2, c3)
  elif z > T(0):
    let s = sqrt(z)
    return ((T(1) - cos(s)) / z, (s - sin(s)) / (z * s))
  else:
    let s = sqrt(-z)
    return ((cosh(s) - T(1)) / (-z), (sinh(s) - s) / ((-z) * s))

proc keplerPropagateInc[T: SomeFloat](r0, v0: V3[T]; mu, dt: T): tuple[r, v: V3[T]] =
  if dt == T(0): return (r0, v0)
  let r0Mag = len(r0)
  let v0Sq = lenSq(v0)
  let sqrtMu = sqrt(mu)
  let alpha = T(2) / r0Mag - v0Sq / mu
  let rv0 = dot(r0, v0) / sqrtMu
  var dtEff = dt
  if alpha > T(1e-12):
    let period = T(2) * T(PI) / (sqrtMu * alpha * sqrt(alpha))
    if abs(dtEff) > period:
      dtEff = dtEff - floor(dtEff / period + T(0.5)) * period
      if dtEff == T(0): return (r0, v0)
  var chi = if alpha > T(1e-6): sqrtMu * dtEff * alpha
            elif alpha < T(-1e-6):
              let a = T(1) / alpha
              let sgn = if dtEff >= T(0): T(1) else: T(-1)
              let arg = abs(T(-2) * mu * alpha * dtEff / (dot(r0, v0) + sgn * sqrt(-mu * a) * (T(1) - r0Mag * alpha)))
              sgn * sqrt(-a) * ln(max(arg, T(1.0001)))
            else:
              let p = lenSq(cross(r0, v0)) / mu
              let s = T(0.5) * arctan(T(1) / (T(3) * sqrt(mu / (p * p * p)) * dtEff))
              let w = arctan(cbrt(tan(s)))
              sqrt(p) * T(2) / tan(T(2) * w)
  let tol = when T is float64: T(1e-13) else: T(1e-6)
  var c2, c3: T
  for _ in 1 .. 50:
    let chi2 = chi * chi
    let z = alpha * chi2
    (c2, c3) = stumpff(z)
    let f = rv0 * chi2 * c2 + (T(1) - alpha * r0Mag) * chi2 * chi * c3 + r0Mag * chi - sqrtMu * dtEff
    let fp = rv0 * chi * (T(1) - z * c3) + (T(1) - alpha * r0Mag) * chi2 * c2 + r0Mag
    let fpp = rv0 * (T(1) - z * c2) + (T(1) - alpha * r0Mag) * chi * (T(1) - z * c3)
    let n = T(5)
    let disc = max(T(0), (n - T(1)) * (n - T(1)) * fp * fp - n * (n - T(1)) * f * fpp)
    let sgnFp = if fp >= T(0): T(1) else: T(-1)
    let denom = fp + sgnFp * sqrt(disc)
    let dchi = if abs(denom) > T(1e-30): n * f / denom else: f / (if abs(fp) > T(1e-30): fp else: T(1))
    chi -= dchi
    if abs(dchi) <= tol * (T(1) + abs(chi)): break
  let chi2 = chi * chi
  let z = alpha * chi2
  (c2, c3) = stumpff(z)
  # Rein & Tamayo (2015) incremental Gauss form: avoids (1 - tiny) cancellation!
  let fm1 = -chi2 / r0Mag * c2
  let g = dtEff - chi2 * chi / sqrtMu * c3
  let r = r0 + (r0 * fm1 + v0 * g)
  let rMag = len(r)
  let fdot = sqrtMu / (rMag * r0Mag) * chi * (z * c3 - T(1))
  let gdotm1 = -chi2 / rMag * c2
  let v = v0 + (r0 * fdot + v0 * gdotm1)
  (r, v)

proc runExtra[T: SomeFloat](label: string) =
  echo "=== ", label, " ==="

  # 1. Incremental Gauss form on Sun-Jupiter-Comet (e = 0.9)
  block:
    let G = T(4.0 * PI * PI)
    let aComet = T(3.0)
    let eComet = T(0.9)
    let rp = aComet * (T(1) - eComet)
    let vp = sqrt(G * (T(1) + eComet) / rp)
    var posWH = @[v3(T(0), T(0), T(0)), v3(rp, T(0), T(0)), v3(T(5.2), T(0), T(0))]
    var velWH = @[v3(T(0), T(0), T(0)), v3(T(0), vp, T(0)), v3(T(0), sqrt(G / T(5.2)), T(0))]
    let mass = @[T(1.0), T(1e-9), T(9.547919e-4)]
    var pTot = v3(T(0), T(0), T(0))
    for i in 1 ..< 3: pTot = pTot + velWH[i] * mass[i]
    velWH[0] = pTot * (T(-1) / mass[0])
    var posVV = posWH
    var velVV = velWH
    proc calcE(pos, vel: seq[V3[T]]): T =
      var ke = T(0); var pe = T(0)
      for i in 0 ..< 3:
        ke += T(0.5) * mass[i] * lenSq(vel[i])
        for j in (i + 1) ..< 3:
          pe -= G * mass[i] * mass[j] / len(pos[j] - pos[i])
      ke + pe
    proc calcA(pos: seq[V3[T]]; acc: var seq[V3[T]]) =
      for i in 0 ..< 3: acc[i] = v3(T(0), T(0), T(0))
      for i in 0 ..< 3:
        for j in (i + 1) ..< 3:
          let d = pos[j] - pos[i]
          let r2 = lenSq(d)
          let invR3 = G / (r2 * sqrt(r2))
          acc[i] = acc[i] + d * (mass[j] * invR3)
          acc[j] = acc[j] - d * (mass[i] * invR3)
    let E0 = calcE(posWH, velWH)
    var rJ = newSeq[V3[T]](3); var vJ = newSeq[V3[T]](3); var acc = newSeq[V3[T]](3); var eta = newSeq[T](3)
    let h = T(0.02) # ~7.3 days
    var maxWH = T(0); var maxVV = T(0)
    # Measure allocs across 500 steady-state steps
    let allocBefore = getAllocStats()
    for _ in 0 ..< 500:
      # WH step
      eta[0] = mass[0]; var Rc = posWH[0]; var Vc = velWH[0]
      for i in 1 ..< 3:
        rJ[i] = posWH[i] - Rc; vJ[i] = velWH[i] - Vc
        eta[i] = eta[i - 1] + mass[i]
        let f = mass[i] / eta[i]
        Rc = Rc + rJ[i] * f; Vc = Vc + vJ[i] * f
      rJ[0] = Rc + Vc * (T(0.5) * h); vJ[0] = Vc
      for i in 1 ..< 3:
        let (rn, vn) = keplerPropagateInc(rJ[i], vJ[i], G * eta[i], T(0.5) * h)
        rJ[i] = rn; vJ[i] = vn
      Rc = rJ[0]; Vc = vJ[0]
      for i in countdown(2, 1):
        let f = mass[i] / eta[i]
        let Rp = Rc - rJ[i] * f; let Vp = Vc - vJ[i] * f
        posWH[i] = Rp + rJ[i]; velWH[i] = Vp + vJ[i]
        Rc = Rp; Vc = Vp
      posWH[0] = Rc; velWH[0] = Vc
      calcA(posWH, acc)
      var Ac = acc[0]
      for i in 1 ..< 3:
        let rm = len(rJ[i])
        vJ[i] = vJ[i] + (acc[i] - Ac + rJ[i] * (G * eta[i] / (rm * rm * rm))) * h
        let f = mass[i] / eta[i]
        Ac = Ac * (T(1) - f) + acc[i] * f
      rJ[0] = rJ[0] + vJ[0] * (T(0.5) * h)
      for i in 1 ..< 3:
        let (rn, vn) = keplerPropagateInc(rJ[i], vJ[i], G * eta[i], T(0.5) * h)
        rJ[i] = rn; vJ[i] = vn
      Rc = rJ[0]; Vc = vJ[0]
      for i in countdown(2, 1):
        let f = mass[i] / eta[i]
        let Rp = Rc - rJ[i] * f; let Vp = Vc - vJ[i] * f
        posWH[i] = Rp + rJ[i]; velWH[i] = Vp + vJ[i]
        Rc = Rp; Vc = Vp
      posWH[0] = Rc; velWH[0] = Vc

      # Verlet step
      calcA(posVV, acc)
      for i in 0 ..< 3:
        velVV[i] = velVV[i] + acc[i] * (T(0.5) * h)
        posVV[i] = posVV[i] + velVV[i] * h
      calcA(posVV, acc)
      for i in 0 ..< 3:
        velVV[i] = velVV[i] + acc[i] * (T(0.5) * h)

      maxWH = max(maxWH, abs(calcE(posWH, velWH) - E0) / abs(E0))
      maxVV = max(maxVV, abs(calcE(posVV, velVV) - E0) / abs(E0))
    let allocAfter = getAllocStats()
    echo fmt"  Sun-Jup-Comet(e=0.9) 10yr: WH={maxWH:.3e} vs Verlet={maxVV:.3e} (ratio={maxVV/max(maxWH, T(1e-30)):.1f}x, allocs={allocAfter - allocBefore})"

  # 2. Gravity-gradient pitch libration frequency: omega_pitch = n * sqrt(3*(I2 - I1)/I3)
  block:
    let mu = T(3.986004418e14)
    let rOrb = T(7_000_000.0)
    let n = sqrt(mu / (rOrb * rOrb * rOrb))
    let I1 = T(10.0)  # nadir-aligned (minor)
    let I2 = T(40.0)  # along-track
    let I3 = T(45.0)  # orbit-normal (pitch axis)
    let omegaTheory = n * sqrt(T(3) * (I2 - I1) / I3)
    # Small pitch angle theta(t) relative to rotating LVLH frame:
    # tau_gg_z = -3 n^2 (I2 - I1) sin(theta) cos(theta)
    # I3 * d^2(theta)/dt^2 = tau_gg_z
    var th = T(0.02) # 0.02 rad (~1.15 deg) small-angle libration
    var thDot = T(0)
    let tLib = T(2) * T(PI) / omegaTheory
    let steps = 4000
    let dt = tLib / T(steps)
    var crossings = 0
    var tCross = T(0)
    var prevTh = th
    for s in 1 .. steps:
      let a0 = -T(3) * n * n * (I2 - I1) / I3 * sin(th) * cos(th)
      thDot += T(0.5) * dt * a0
      th += dt * thDot
      let a1 = -T(3) * n * n * (I2 - I1) / I3 * sin(th) * cos(th)
      thDot += T(0.5) * dt * a1
      if prevTh > T(0) and th <= T(0):
        inc crossings
        if crossings == 1:
          let frac = prevTh / (prevTh - th)
          tCross = (T(s - 1) + frac) * dt
      prevTh = th
    # First zero crossing occurs at T_lib / 4
    let omegaMeas = T(0.5) * T(PI) / tCross
    let freqErr = abs(omegaMeas - omegaTheory) / omegaTheory
    echo fmt"  Gravity-gradient pitch libration: omegaMeas={omegaMeas:.6e} vs theory={omegaTheory:.6e} (relErr={freqErr:.3e})"

  # 3. Clohessy-Wiltshire LVLH 2-impulse rendezvous vs nonlinear Kepler
  block:
    let mu = T(3.986004418e14)
    let r0 = T(6_778_137.0) # 400 km ISS LEO
    let n = sqrt(mu / (r0 * r0 * r0))
    let tRdv = T(1200.0) # 20-minute rendezvous transfer
    let nt = n * tRdv
    let c = cos(nt); let s = sin(nt)
    # Initial relative state in LVLH: 200 m below, 500 m behind, 50 m out-of-plane
    let dr0 = v3(T(-200.0), T(-500.0), T(50.0))
    # CW state transition: dr(t) = Phi_rr * dr0 + Phi_rv * dv0 = 0 => dv0 = -Phi_rv^-1 * Phi_rr * dr0
    # Phi_rr:
    #   x(t) = (4 - 3c) x0 + (s/n) vx0 + (2/n)(1-c) vy0
    #   y(t) = 6(s - nt) x0 + y0 + (2/n)(c-1) vx0 + (1/n)(4s - 3nt) vy0
    #   z(t) = c z0 + (s/n) vz0
    let rhsX = -(T(4) - T(3) * c) * dr0.x
    let rhsY = -(T(6) * (s - nt) * dr0.x + dr0.y)
    let a11 = s / n
    let a12 = T(2) * (T(1) - c) / n
    let a21 = T(2) * (c - T(1)) / n
    let a22 = (T(4) * s - T(3) * nt) / n
    let det = a11 * a22 - a12 * a21
    let dv0 = v3(
      (a22 * rhsX - a12 * rhsY) / det,
      (-a21 * rhsX + a11 * rhsY) / det,
      -n * c / s * dr0.z,
    )
    # Verify in nonlinear inertial Kepler propagation!
    let vCirc = sqrt(mu / r0)
    let rTarget0 = v3(r0, T(0), T(0))
    let vTarget0 = v3(T(0), vCirc, T(0))
    # Chaser inertial state at t=0: r_chaser = rTarget + dr0, v_chaser = vTarget + dv0 + omega x dr0
    let rChaser0 = rTarget0 + dr0
    let vChaser0 = vTarget0 + dv0 + cross(v3(T(0), T(0), n), dr0)
    let (rT1, _) = keplerPropagateInc(rTarget0, vTarget0, mu, tRdv)
    let (rC1, _) = keplerPropagateInc(rChaser0, vChaser0, mu, tRdv)
    let missDist = len(rC1 - rT1)
    let initDist = len(dr0)
    echo fmt"  CW LVLH Rendezvous (541m -> 0 in 20min): nonlinear miss={missDist:.4f} m ({missDist/initDist*T(100):.4f}% of initial sep)"

  # 4. Variable-mass Tsiolkovsky finite burn
  block:
    let mDry = T(1000.0)
    var mProp = T(3000.0)
    let isp = T(320.0)
    let g0 = T(9.80665)
    let ve = isp * g0
    let fMax = T(50_000.0)
    let mDot = fMax / ve
    var v = T(0)
    let dt = T(0.1)
    while mProp > T(0):
      let m0 = mDry + mProp
      let dm = min(mProp, mDot * dt)
      v += ve * ln(m0 / (m0 - dm))
      mProp -= dm
    let dvTheory = ve * ln((mDry + T(3000.0)) / mDry)
    echo fmt"  Tsiolkovsky finite burn: v={v:.6f} vs theory={dvTheory:.6f} (relErr={abs(v - dvTheory)/dvTheory:.3e})"

runExtra[float64]("float64")
runExtra[float32]("float32")
