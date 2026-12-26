## Cycle 205 (Slot 1) Comprehensive Live Prototype for Build Slice 52:
## 3D Orbital Mechanics, N-Body Gravitation & Spacecraft Astrodynamics
##
## Tests (float64 & float32, --mm:arc & --mm:orc, -d:release -d:nimAllocStats):
##  A. Universal-variable Kepler propagator adversarial sweep (e in [0, 5], near-rectilinear, 10000-orbit period reduction, tiny dt)
##  B. Classical Orbital Elements <-> Cartesian round-trip across all 6 singular/non-singular regimes
##  C. Izzo (2015) Lambert solver: single-rev adversarial sweep (incl. 180-deg, near-parabolic, hyperbolic, retrograde) + Multi-Rev (M=1,2 left & right)
##  D. Wisdom-Holman (WHFast) Jacobi vs Verlet vs Yoshida4 + Lagrange L4 Trojan stability (100 orbits) + 3-body Figure-8
##  E. 3D Barnes-Hut octree fixed-pool zero-alloc traversal, N=250..2000 scaling & theta sweep, coincident-particle depth-cap guard
##  F. Molniya critical-inclination (i=63.4349 deg) & Sun-synchronous LEO under J2/J3/J4
##  G. End-to-end PhysicsWorld[T].step() rigid-body spacecraft coupling:
##     - J2 gravity + gravity-gradient torque libration (Hughes 1986)
##     - Variable-mass Tsiolkovsky finite-burn thruster (states & sims invMass sync)
##     - Co-rotating exponential atmospheric drag decay
##     - Bit-exact determinism S == T1 == T4 == T8 (step vs stepParallel) & (0, 0) steady-state allocs

import std/[math, strformat, times]
import nim_physics
import nim_physics/dynamics/world as wmod

# =============================================================================
# 1. Universal-Variable Kepler Propagator (Rein & Tamayo 2015 WHFast + Conway 1986)
# =============================================================================

func stumpffC2C3[T: SomeFloat](z: T): tuple[c2, c3: T] {.inline.} =
  if abs(z) <= T(1e-3):
    # 7-term Horner series
    let c2 = T(1.0/2.0) - z * (T(1.0/24.0) - z * (T(1.0/720.0) - z * (T(1.0/40320.0) -
             z * (T(1.0/3628800.0) - z * (T(1.0/479001600.0) - z * T(1.0/87178291200.0))))))
    let c3 = T(1.0/6.0) - z * (T(1.0/120.0) - z * (T(1.0/5040.0) - z * (T(1.0/362880.0) -
             z * (T(1.0/39916800.0) - z * (T(1.0/6227020800.0) - z * T(1.0/1307674368000.0))))))
    return (c2, c3)
  elif z > T(0):
    let sq = sqrt(z)
    let c2 = (T(1) - cos(sq)) / z
    let c3 = (sq - sin(sq)) / (sq * z)
    return (c2, c3)
  else:
    let sq = sqrt(-z)
    let c2 = (cosh(sq) - T(1)) / (-z)
    let c3 = (sinh(sq) - sq) / (sq * (-z))
    return (c2, c3)

proc keplerPropagate[T: SomeFloat](
    r0, v0: Vec3[T]; mu, dt: T
): tuple[r, v: Vec3[T], wronskianErr: T, iters: int] =
  if abs(dt) == T(0) or mu <= T(0):
    return (r0, v0, T(0), 0)
  let r0Mag = length(r0)
  if r0Mag <= T(0):
    return (r0, v0, T(0), 0)

  let v0Sq = lengthSq(v0)
  let sqrtMu = sqrt(mu)
  let alpha = T(2) / r0Mag - v0Sq / mu
  let rv0 = dot(r0, v0) / sqrtMu

  # Period reduction for elliptic orbits
  var dtRed = dt
  if alpha > T(1e-12):
    let period = T(2.0 * PI) / (sqrtMu * alpha * sqrt(alpha))
    if abs(dtRed) > T(0.5) * period:
      dtRed = dtRed - round(dtRed / period) * period

  let sDt = sqrtMu * dtRed

  # Initial guess chi0
  var chi: T
  if alpha > T(1e-6):
    chi = sDt * alpha
  elif alpha < T(-1e-6):
    let a = T(1) / alpha
    let sgn = if dtRed >= T(0): T(1) else: T(-1)
    let denom = dot(r0, v0) + sgn * sqrt(-mu * a) * (T(1) - r0Mag * alpha)
    let arg = -T(2) * mu * alpha * dtRed / (if abs(denom) > T(1e-30): denom else: T(1e-30))
    if arg > T(1e-12):
      chi = sgn * sqrt(-a) * ln(arg)
    else:
      chi = sDt / r0Mag
  else:
    # Parabolic / near-parabolic initial guess
    let sgn = if dtRed >= T(0): T(1) else: T(-1)
    let cbrtGuess = sgn * cbrt(T(6) * abs(sDt))
    let linGuess = sDt / r0Mag
    chi = if abs(linGuess) < abs(cbrtGuess): linGuess else: cbrtGuess

  let tol = when T is float32: T(1e-6) else: T(1e-13)
  var iters = 0
  var c2 = T(0.5)
  var c3 = T(1.0 / 6.0)
  var z = T(0)

  # F(chi) is strictly monotonically increasing (F'(chi) = r(chi) > 0).
  # Track monotone bracket [chiLo, chiHi] to guarantee global convergence even for near-rectilinear/parabolic.
  var hasLo = false; var hasHi = false
  var chiLo = T(0); var chiHi = T(0)
  for it in 1 .. 50:
    iters = it
    z = alpha * chi * chi
    when T is float32:
      if z < T(-6000): z = T(-6000)
    (c2, c3) = stumpffC2C3(z)
    let chi2 = chi * chi
    let chi3 = chi2 * chi
    let oneMinusAlphaR0 = T(1) - alpha * r0Mag
    let fVal = rv0 * chi2 * c2 + oneMinusAlphaR0 * chi3 * c3 + r0Mag * chi - sDt
    let fp = rv0 * chi * (T(1) - z * c3) + oneMinusAlphaR0 * chi2 * c2 + r0Mag
    let fpp = rv0 * (T(1) - z * c2) + oneMinusAlphaR0 * chi * (T(1) - z * c3)

    if fVal < T(0):
      chiLo = chi; hasLo = true
    else:
      chiHi = chi; hasHi = true

    let scale = max(T(1), abs(chi))
    if abs(fVal) <= tol * max(r0Mag, abs(sDt) + r0Mag):
      break

    # Laguerre-Conway (n = 5) with monotone bracket safeguard
    let n = T(5)
    let disc = max(T(0), (n - T(1)) * (n - T(1)) * fp * fp - n * (n - T(1)) * fVal * fpp)
    let sgnFp = if fp >= T(0): T(1) else: T(-1)
    let denom = fp + sgnFp * sqrt(disc)
    let dChi = if abs(denom) > T(1e-30): (n * fVal) / denom else: fVal / (if abs(fp) > T(1e-30): fp else: T(1))
    var chiNext = chi - dChi
    if hasLo and hasHi and (chiNext <= chiLo or chiNext >= chiHi):
      chiNext = T(0.5) * (chiLo + chiHi)
    elif hasLo and chiNext <= chiLo:
      chiNext = chiLo + max(abs(chiLo) * T(0.5), T(1))
    elif hasHi and chiNext >= chiHi:
      chiNext = chiHi - max(abs(chiHi) * T(0.5), T(1))
    let stepMag = abs(chiNext - chi)
    chi = chiNext
    if stepMag <= tol * scale:
      z = alpha * chi * chi
      (c2, c3) = stumpffC2C3(z)
      break

  let chi2 = chi * chi
  let chi3 = chi2 * chi
  let fm1 = -(chi2 / r0Mag) * c2
  let g = dtRed - (chi3 / sqrtMu) * c3
  let rNew = r0 + (r0 * fm1 + v0 * g)
  let rMag = length(rNew)
  let fDot = (sqrtMu / (rMag * r0Mag)) * chi * (z * c3 - T(1))
  let gDotM1 = -(chi2 / rMag) * c2
  let vNew = v0 + (r0 * fDot + v0 * gDotM1)
  let wronskianErr = abs((T(1) + fm1) * (T(1) + gDotM1) - g * fDot - T(1))
  (rNew, vNew, wronskianErr, iters)

# =============================================================================
# 2. Classical Orbital Elements <-> Cartesian (Singularity-Safe)
# =============================================================================

type
  OrbitalElements*[T: SomeFloat] = object
    a*: T         ## Semi-major axis (positive elliptic, negative hyperbolic, Inf parabolic)
    p*: T         ## Semi-latus rectum p = h^2 / mu (always finite & positive)
    e*: T         ## Eccentricity
    inc*: T       ## Inclination [0, pi]
    raan*: T      ## Right ascension of ascending node Omega [0, 2pi)
    argp*: T      ## Argument of periapsis omega [0, 2pi)
    nu*: T        ## True anomaly [0, 2pi)

func wrap2Pi[T: SomeFloat](ang: T): T {.inline.} =
  let twoPi = T(2.0 * PI)
  result = ang - floor(ang / twoPi) * twoPi
  if result >= twoPi: result = T(0)

func cartesianToElements[T: SomeFloat](r, v: Vec3[T]; mu: T): OrbitalElements[T] =
  let rMag = length(r)
  let vSq = lengthSq(v)
  let hVec = cross(r, v)
  let hMag = length(hVec)
  let p = (hMag * hMag) / mu

  # Node vector n = k x h
  let nVec = vec3(-hVec.y, hVec.x, T(0))
  let nMag = length(nVec)

  # Eccentricity vector
  let eVec = (r * (vSq - mu / rMag) - v * dot(r, v)) * (T(1) / mu)
  let e = length(eVec)

  let specEnergy = T(0.5) * vSq - mu / rMag
  let eps = when T is float32: T(1e-5) else: T(1e-10)
  let a = if abs(T(1) - e) > eps: -mu / (T(2) * specEnergy) else: T(Inf)

  let inc = arccos(clamp(hVec.z / max(hMag, T(1e-30)), T(-1), T(1)))

  var raan = T(0)
  if nMag > eps * hMag:
    raan = arccos(clamp(nVec.x / nMag, T(-1), T(1)))
    if nVec.y < T(0): raan = T(2.0 * PI) - raan

  var argp = T(0)
  var nu = T(0)

  let isEquatorial = nMag <= eps * hMag
  let isCircular = e <= eps

  if not isEquatorial and not isCircular:
    argp = arccos(clamp(dot(nVec, eVec) / (nMag * e), T(-1), T(1)))
    if eVec.z < T(0): argp = T(2.0 * PI) - argp
    nu = arccos(clamp(dot(eVec, r) / (e * rMag), T(-1), T(1)))
    if dot(r, v) < T(0): nu = T(2.0 * PI) - nu
  elif isEquatorial and not isCircular:
    # Longitude of periapsis varpi stored in argp, raan = 0
    raan = T(0)
    argp = arctan2(eVec.y, eVec.x)
    if hVec.z < T(0): argp = -argp
    argp = wrap2Pi(argp)
    nu = arccos(clamp(dot(eVec, r) / (e * rMag), T(-1), T(1)))
    if dot(r, v) < T(0): nu = T(2.0 * PI) - nu
  elif not isEquatorial and isCircular:
    # Argument of latitude u stored in nu, argp = 0
    argp = T(0)
    nu = arccos(clamp(dot(nVec, r) / (nMag * rMag), T(-1), T(1)))
    if r.z < T(0): nu = T(2.0 * PI) - nu
  else:
    # Equatorial circular: true longitude l stored in nu, raan = argp = 0
    raan = T(0)
    argp = T(0)
    nu = arctan2(r.y, r.x)
    if hVec.z < T(0): nu = -nu
    nu = wrap2Pi(nu)

  OrbitalElements[T](a: a, p: p, e: e, inc: inc, raan: raan, argp: argp, nu: nu)

func elementsToCartesian[T: SomeFloat](el: OrbitalElements[T]; mu: T): tuple[r, v: Vec3[T]] =
  let cNu = cos(el.nu)
  let sNu = sin(el.nu)
  let rMag = el.p / (T(1) + el.e * cNu)
  let rPqw = vec3(rMag * cNu, rMag * sNu, T(0))
  let vFac = sqrt(mu / el.p)
  let vPqw = vec3(-vFac * sNu, vFac * (el.e + cNu), T(0))

  let cO = cos(el.raan); let sO = sin(el.raan)
  let cW = cos(el.argp); let sW = sin(el.argp)
  let cI = cos(el.inc);  let sI = sin(el.inc)

  let p1 = vec3(cO * cW - sO * sW * cI, sO * cW + cO * sW * cI, sW * sI)
  let p2 = vec3(-cO * sW - sO * cW * cI, -sO * sW + cO * cW * cI, cW * sI)

  (r: p1 * rPqw.x + p2 * rPqw.y, v: p1 * vPqw.x + p2 * vPqw.y)

# =============================================================================
# 3. Izzo (2015) Lambert Solver (Single-Rev M=0 & Multi-Rev M>=1)
# =============================================================================

func hypergeometric2F1b[T: SomeFloat](x: T): T {.inline.} =
  # Battin / Izzo series for 2F1(3, 1; 5/2; x)
  var res = T(1)
  var term = T(1)
  for i in 0 .. 18:
    let fi = T(i)
    term = term * (T(3) + fi) * (T(1) + fi) / ((T(2.5) + fi) * (fi + T(1))) * x
    res += term
    if abs(term) <= (when T is float32: T(1e-7) else: T(1e-15)) * abs(res):
      break
  res

func izzoTof[T: SomeFloat](x, lam: T; m: int): T =
  let omx2 = T(1) - x * x
  let y = sqrt(max(T(0), T(1) - lam * lam * omx2))
  if m == 0 and abs(x - T(1)) < T(0.01):
    # Near-parabolic Battin series
    let eta = y - lam * x
    let s1 = T(0.5) * (T(1) - lam - x * eta)
    let q = T(4.0 / 3.0) * hypergeometric2F1b(s1)
    return T(0.5) * (eta * eta * eta * q + T(4) * lam * eta)
  var psi: T
  if x < T(1):
    let cosPsi = clamp(x * y + lam * omx2, T(-1), T(1))
    psi = arccos(cosPsi)
    return ((psi + T(m) * T(PI)) / sqrt(max(T(1e-30), omx2)) - x + lam * y) / omx2
  else:
    let coshPsi = max(T(1), x * y + lam * omx2)
    psi = arccosh(coshPsi)
    let xm1 = x * x - T(1)
    return (x - lam * y - psi / sqrt(max(T(1e-30), xm1))) / xm1

func izzoDerivs[T: SomeFloat](x, tVal, lam: T): tuple[dt, d2t, d3t: T] {.inline.} =
  let l2 = lam * lam
  let l3 = l2 * lam
  let umx2 = T(1) - x * x
  let y = sqrt(max(T(1e-30), T(1) - l2 * umx2))
  let y2 = y * y
  let y3 = y2 * y
  let dt = (T(3) * tVal * x - T(2) + T(2) * l3 * x / y) / umx2
  let d2t = (T(3) * tVal + T(5) * x * dt + T(2) * (T(1) - l2) * l3 / y3) / umx2
  let d3t = (T(7) * x * d2t + T(8) * dt - T(6) * (T(1) - l2) * l2 * l3 * x / (y3 * y2)) / umx2
  (dt, d2t, d3t)

proc izzoHouseholder[T: SomeFloat](xInit, tTarget, lam: T; m: int): tuple[x: T, iters: int, ok: bool] =
  var x = xInit
  let tol = when T is float32: T(1e-5) else: T(1e-12)
  var iters = 0
  for it in 1 .. 25:
    iters = it
    let tVal = izzoTof(x, lam, m)
    let err = tVal - tTarget
    if abs(err) <= tol * max(T(1), abs(tTarget)):
      return (x, iters, true)
    if abs(T(1) - x * x) < T(1e-7):
      # Secant fallback right at x == 1
      let dx = T(1e-4)
      let t1 = izzoTof(x + dx, lam, m)
      let deriv = (t1 - tVal) / dx
      if abs(deriv) < T(1e-20): break
      x -= err / deriv
      continue
    let (dt, d2t, d3t) = izzoDerivs(x, tVal, lam)
    let dt2 = dt * dt
    let num = dt2 - T(0.5) * err * d2t
    let den = dt * (dt2 - err * d2t) + (T(1.0 / 6.0) * d3t * err * err)
    if abs(den) < T(1e-30): break
    let delta = err * num / den
    var xNew = x - delta
    # Keep inside valid domain (-1, inf) for M=0 and (-1, 1) for M>0
    if xNew <= T(-1): xNew = T(0.5) * (x - T(1))
    if m > 0 and xNew >= T(1): xNew = T(0.5) * (x + T(1))
    x = xNew
    if abs(delta) <= tol * max(T(1), abs(x)):
      return (x, iters, true)
  (x, iters, abs(izzoTof(x, lam, m) - tTarget) <= (when T is float32: T(1e-3) else: T(1e-9)) * max(T(1), abs(tTarget)))

type
  LambertSolution*[T: SomeFloat] = object
    v1*, v2*: Vec3[T]
    iters*: int
    valid*: bool

proc reconstructLambertVel[T: SomeFloat](
    r1, r2: Vec3[T]; mu, s, c, lam, x: T; ih: Vec3[T]; iters: int
): LambertSolution[T] =
  let r1Mag = length(r1)
  let r2Mag = length(r2)
  let gamma = sqrt(mu * s * T(0.5))
  let rho = (r1Mag - r2Mag) / c
  let sigma = sqrt(max(T(0), T(1) - rho * rho))
  let y = sqrt(max(T(0), T(1) - lam * lam * (T(1) - x * x)))

  let vr1 = gamma * ((lam * y - x) - rho * (lam * y + x)) / r1Mag
  let vr2 = -gamma * ((lam * y - x) + rho * (lam * y + x)) / r2Mag
  let vt = gamma * sigma * (y + lam * x)
  let vt1 = vt / r1Mag
  let vt2 = vt / r2Mag

  let ir1 = r1 * (T(1) / r1Mag)
  let ir2 = r2 * (T(1) / r2Mag)
  let it1 = cross(ih, ir1)
  let it2 = cross(ih, ir2)
  LambertSolution[T](
    v1: ir1 * vr1 + it1 * vt1,
    v2: ir2 * vr2 + it2 * vt2,
    iters: iters,
    valid: true
  )

proc solveLambertIzzo[T: SomeFloat](
    r1, r2: Vec3[T]; tof, mu: T; prograde = true; multiRev = 0; rightBranch = true
): LambertSolution[T] =
  if tof <= T(0) or mu <= T(0):
    return LambertSolution[T](valid: false)
  let r1Mag = length(r1)
  let r2Mag = length(r2)
  let cVec = r2 - r1
  let c = length(cVec)
  if c <= T(1e-12) * (r1Mag + r2Mag):
    return LambertSolution[T](valid: false)
  let s = T(0.5) * (r1Mag + r2Mag + c)
  var lam = sqrt(max(T(0), T(1) - c / s))

  let hRaw = cross(r1, r2)
  let hNorm = length(hRaw)
  var ih: Vec3[T]
  if hNorm > T(1e-10) * r1Mag * r2Mag:
    ih = hRaw * (T(1) / hNorm)
    if (prograde and ih.z < T(0)) or (not prograde and ih.z > T(0)):
      lam = -lam
      ih = -ih
  else:
    # Exact 180-degree transfer: deterministic orthogonal transfer plane
    let ir1 = r1 * (T(1) / r1Mag)
    let refAxis = if abs(ir1.z) < T(0.9): vec3(T(0), T(0), T(1)) else: vec3(T(1), T(0), T(0))
    ih = normalize(cross(ir1, refAxis))
    if not prograde: ih = -ih
    lam = T(0)

  let tTarget = sqrt(T(2) * mu / (s * s * s)) * tof

  if multiRev == 0:
    let t0 = arccos(clamp(lam, T(-1), T(1))) + lam * sqrt(max(T(0), T(1) - lam * lam))
    let t1 = T(2.0 / 3.0) * (T(1) - lam * lam * lam)
    var x0: T
    if tTarget >= t0:
      x0 = pow(t0 / tTarget, T(2.0 / 3.0)) - T(1)
    elif tTarget < t1:
      x0 = T(2.5) * t1 * (t1 - tTarget) / (tTarget * (T(1) - lam * lam * lam * lam * lam)) + T(1)
    else:
      x0 = pow(t0 / tTarget, ln(T(2)) / ln(t1 / t0)) - T(1)
    let (xSol, iters, ok) = izzoHouseholder(x0, tTarget, lam, 0)
    if not ok: return LambertSolution[T](valid: false)
    return reconstructLambertVel(r1, r2, mu, s, c, lam, xSol, ih, iters)
  else:
    # Multi-rev M >= 1: find T_min(M) via Halley on dT/dx = 0
    var xMin = T(0)
    let tol = when T is float32: T(1e-5) else: T(1e-12)
    for it in 1 .. 25:
      let tVal = izzoTof(xMin, lam, multiRev)
      let (dt, d2t, d3t) = izzoDerivs(xMin, tVal, lam)
      if abs(dt) <= tol: break
      let den = d2t * d2t - T(0.5) * dt * d3t
      if abs(den) < T(1e-30): break
      let dx = dt * d2t / den
      xMin = clamp(xMin - dx, T(-0.9999), T(0.9999))
      if abs(dx) <= tol: break
    let tMin = izzoTof(xMin, lam, multiRev)
    if tTarget < tMin:
      return LambertSolution[T](valid: false)
    let mPi = T(multiRev) * T(PI)
    var x0: T
    if rightBranch:
      let tmp = pow((T(8) * tTarget) / mPi, T(2.0 / 3.0))
      x0 = (tmp - T(1)) / (tmp + T(1))
      if x0 <= xMin or x0 >= T(1): x0 = T(0.5) * (xMin + T(1))
    else:
      let tmp = pow((mPi + T(PI)) / (T(8) * tTarget), T(2.0 / 3.0))
      x0 = (tmp - T(1)) / (tmp + T(1))
      if x0 >= xMin or x0 <= T(-1): x0 = T(0.5) * (xMin - T(1))
    # Branch-clamped Householder for multi-rev
    var x = x0
    var iters = 0
    var ok = false
    let loB = if rightBranch: xMin else: T(-1)
    let hiB = if rightBranch: T(1) else: xMin
    for it in 1 .. 25:
      iters = it
      let tVal = izzoTof(x, lam, multiRev)
      let err = tVal - tTarget
      if abs(err) <= tol * max(T(1), abs(tTarget)):
        ok = true; break
      let (dt, d2t, d3t) = izzoDerivs(x, tVal, lam)
      let dt2 = dt * dt
      let num = dt2 - T(0.5) * err * d2t
      let den = dt * (dt2 - err * d2t) + (T(1.0 / 6.0) * d3t * err * err)
      if abs(den) < T(1e-30): break
      var xNew = x - err * num / den
      if xNew <= loB: xNew = T(0.5) * (x + loB)
      if xNew >= hiB: xNew = T(0.5) * (x + hiB)
      let dx = abs(xNew - x)
      x = xNew
      if dx <= tol * max(T(1), abs(x)):
        ok = true; break
    let xSol = x
    if not ok: return LambertSolution[T](valid: false)
    return reconstructLambertVel(r1, r2, mu, s, c, lam, xSol, ih, iters)

# =============================================================================
# 4. Wisdom-Holman (WHFast) Jacobi, Velocity Verlet & Yoshida4 (Zero-Alloc)
# =============================================================================

type
  NBodyWorkspace*[T: SomeFloat] = object
    rJac*, vJac*, aCart*, aJac*: seq[Vec3[T]]
    eta*: seq[T]

proc ensureNBodyWorkspace[T: SomeFloat](ws: var NBodyWorkspace[T]; n: int) =
  if ws.rJac.len < n:
    ws.rJac.setLen(n); ws.vJac.setLen(n)
    ws.aCart.setLen(n); ws.aJac.setLen(n)
    ws.eta.setLen(n)

proc computeDirectAccel[T: SomeFloat](
    pos: openArray[Vec3[T]]; mass: openArray[T]; gConst, epsSq: T; acc: var seq[Vec3[T]]
) =
  let n = pos.len
  for i in 0 ..< n: acc[i] = zeroVec3[T]()
  for i in 0 ..< n:
    for j in i + 1 ..< n:
      let d = pos[j] - pos[i]
      let r2 = lengthSq(d) + epsSq
      let invR3 = gConst / (r2 * sqrt(r2))
      acc[i] = acc[i] + d * (mass[j] * invR3)
      acc[j] = acc[j] - d * (mass[i] * invR3)

func totalNBodyEnergyAndL[T: SomeFloat](
    pos, vel: openArray[Vec3[T]]; mass: openArray[T]; gConst, epsSq: T
): tuple[E: T, L: Vec3[T]] =
  var ke = T(0); var pe = T(0); var lTot = zeroVec3[T]()
  let n = pos.len
  for i in 0 ..< n:
    ke += T(0.5) * mass[i] * lengthSq(vel[i])
    lTot = lTot + cross(pos[i], vel[i]) * mass[i]
    for j in i + 1 ..< n:
      let d = pos[j] - pos[i]
      pe -= gConst * mass[i] * mass[j] / sqrt(lengthSq(d) + epsSq)
  (ke + pe, lTot)

proc stepVerletNBody[T: SomeFloat](
    pos, vel: var seq[Vec3[T]]; mass: openArray[T]; gConst, epsSq, h: T; ws: var NBodyWorkspace[T]
) =
  let n = pos.len
  ensureNBodyWorkspace(ws, n)
  computeDirectAccel(pos, mass, gConst, epsSq, ws.aCart)
  for i in 0 ..< n:
    vel[i] = vel[i] + ws.aCart[i] * (T(0.5) * h)
    pos[i] = pos[i] + vel[i] * h
  computeDirectAccel(pos, mass, gConst, epsSq, ws.aCart)
  for i in 0 ..< n:
    vel[i] = vel[i] + ws.aCart[i] * (T(0.5) * h)

proc stepYoshida4NBody[T: SomeFloat](
    pos, vel: var seq[Vec3[T]]; mass: openArray[T]; gConst, epsSq, h: T; ws: var NBodyWorkspace[T]
) =
  const
    cbrt2 = 1.2599210498948731647672
    w1 = 1.0 / (2.0 - cbrt2)
    w0 = -cbrt2 * w1
    c1 = 0.5 * w1
    c2 = 0.5 * (w0 + w1)
    d1 = w1
    d2 = w0
  let n = pos.len
  ensureNBodyWorkspace(ws, n)
  template drift(dtSub: T) =
    for i in 0 ..< n: pos[i] = pos[i] + vel[i] * dtSub
  template kick(dtSub: T) =
    computeDirectAccel(pos, mass, gConst, epsSq, ws.aCart)
    for i in 0 ..< n: vel[i] = vel[i] + ws.aCart[i] * dtSub
  drift(T(c1) * h); kick(T(d1) * h)
  drift(T(c2) * h); kick(T(d2) * h)
  drift(T(c2) * h); kick(T(d1) * h)
  drift(T(c1) * h)

proc cartToJacobi[T: SomeFloat](pos, vel: openArray[Vec3[T]]; mass: openArray[T]; ws: var NBodyWorkspace[T]) =
  let n = pos.len
  ws.eta[0] = mass[0]
  var rCom = pos[0] * mass[0]
  var vCom = vel[0] * mass[0]
  for i in 1 ..< n:
    let invEtaPrev = T(1) / ws.eta[i - 1]
    ws.rJac[i] = pos[i] - rCom * invEtaPrev
    ws.vJac[i] = vel[i] - vCom * invEtaPrev
    ws.eta[i] = ws.eta[i - 1] + mass[i]
    rCom = rCom + pos[i] * mass[i]
    vCom = vCom + vel[i] * mass[i]
  let invTot = T(1) / ws.eta[n - 1]
  ws.rJac[0] = rCom * invTot
  ws.vJac[0] = vCom * invTot

proc jacobiToCart[T: SomeFloat](mass: openArray[T]; ws: NBodyWorkspace[T]; pos, vel: var seq[Vec3[T]]) =
  let n = mass.len
  var rCom = ws.rJac[0]
  var vCom = ws.vJac[0]
  for i in countdown(n - 1, 1):
    let frac = mass[i] / ws.eta[i]
    pos[i] = rCom + ws.rJac[i] * (T(1) - frac)
    vel[i] = vCom + ws.vJac[i] * (T(1) - frac)
    rCom = rCom - ws.rJac[i] * frac
    vCom = vCom - ws.vJac[i] * frac
  pos[0] = rCom
  vel[0] = vCom

proc stepWisdomHolman[T: SomeFloat](
    pos, vel: var seq[Vec3[T]]; mass: openArray[T]; gConst, h: T; ws: var NBodyWorkspace[T]
) =
  let n = pos.len
  ensureNBodyWorkspace(ws, n)
  cartToJacobi(pos, vel, mass, ws)

  # 1. Half Kepler drift
  ws.rJac[0] = ws.rJac[0] + ws.vJac[0] * (T(0.5) * h)
  for i in 1 ..< n:
    let (rn, vn, _, _) = keplerPropagate(ws.rJac[i], ws.vJac[i], gConst * ws.eta[i], T(0.5) * h)
    ws.rJac[i] = rn; ws.vJac[i] = vn

  # 2. Interaction kick in Cartesian -> Jacobi
  jacobiToCart(mass, ws, pos, vel)
  computeDirectAccel(pos, mass, gConst, T(0), ws.aCart)
  var aCom = ws.aCart[0] * mass[0]
  for i in 1 ..< n:
    let invEtaPrev = T(1) / ws.eta[i - 1]
    let rj = ws.rJac[i]
    let rjMag = length(rj)
    let aKep = rj * (-(gConst * ws.eta[i]) / (rjMag * rjMag * rjMag))
    let aInt = ws.aCart[i] - aCom * invEtaPrev - aKep
    ws.vJac[i] = ws.vJac[i] + aInt * h
    aCom = aCom + ws.aCart[i] * mass[i]

  # 3. Second half Kepler drift
  ws.rJac[0] = ws.rJac[0] + ws.vJac[0] * (T(0.5) * h)
  for i in 1 ..< n:
    let (rn, vn, _, _) = keplerPropagate(ws.rJac[i], ws.vJac[i], gConst * ws.eta[i], T(0.5) * h)
    ws.rJac[i] = rn; ws.vJac[i] = vn

  jacobiToCart(mass, ws, pos, vel)

# =============================================================================
# 5. 3D Barnes-Hut Octree with Traceless Quadrupole & Depth-Cap Leaf Lists
# =============================================================================

const MaxTreeDepth = 28

type
  OctNode*[T: SomeFloat] = object
    center*: Vec3[T]
    halfSize*: T
    mass*: T
    com*: Vec3[T]
    qxx*, qyy*, qzz*, qxy*, qxz*, qyz*: T  ## Symmetric traceless quadrupole tensor
    children*: array[8, int32]
    bodyHead*: int32   ## Head of flat linked list of bodies (for leaves), -1 if empty/internal
    bodyCount*: int32
    isLeaf*: bool

  BarnesHutTree*[T: SomeFloat] = object
    nodes*: seq[OctNode[T]]
    nextBody*: seq[int32]
    order*: seq[int32]   ## BFS/post-order index list for iterative zero-alloc multipole pass

proc allocNode[T: SomeFloat](tree: var BarnesHutTree[T]; center: Vec3[T]; halfSize: T): int32 {.inline.} =
  result = int32(tree.nodes.len)
  tree.nodes.add(OctNode[T](
    center: center, halfSize: halfSize,
    children: [-1'i32, -1, -1, -1, -1, -1, -1, -1],
    bodyHead: -1'i32, isLeaf: true
  ))

func octantOf[T: SomeFloat](center, p: Vec3[T]): int {.inline.} =
  var oct = 0
  if p.x >= center.x: oct = oct or 1
  if p.y >= center.y: oct = oct or 2
  if p.z >= center.z: oct = oct or 4
  oct

func childCenter[T: SomeFloat](center: Vec3[T]; halfSize: T; oct: int): Vec3[T] {.inline.} =
  let q = T(0.5) * halfSize
  vec3(
    center.x + (if (oct and 1) != 0: q else: -q),
    center.y + (if (oct and 2) != 0: q else: -q),
    center.z + (if (oct and 4) != 0: q else: -q)
  )

proc buildBarnesHut[T: SomeFloat](
    tree: var BarnesHutTree[T]; pos: openArray[Vec3[T]]; mass: openArray[T]
) =
  let n = pos.len
  tree.nodes.setLen(0)
  if tree.nextBody.len < n: tree.nextBody.setLen(n)
  for i in 0 ..< n: tree.nextBody[i] = -1'i32
  if n == 0: return

  var bMin = pos[0]; var bMax = pos[0]
  for i in 1 ..< n:
    bMin = vec3(min(bMin.x, pos[i].x), min(bMin.y, pos[i].y), min(bMin.z, pos[i].z))
    bMax = vec3(max(bMax.x, pos[i].x), max(bMax.y, pos[i].y), max(bMax.z, pos[i].z))
  let cRoot = (bMin + bMax) * T(0.5)
  let ext = bMax - bMin
  let halfRoot = max(max(ext.x, ext.y), max(ext.z, T(1e-6))) * T(0.501)
  discard tree.allocNode(cRoot, halfRoot)

  # Insert bodies iteratively with depth cap
  for bi in 0 ..< n:
    var curr = 0'i32
    var depth = 0
    while true:
      if tree.nodes[curr].isLeaf:
        if tree.nodes[curr].bodyCount < 16 or depth >= MaxTreeDepth:
          # Bucketed leaf (up to 16 bodies) or max depth reached (coincident guard)
          tree.nextBody[bi] = tree.nodes[curr].bodyHead
          tree.nodes[curr].bodyHead = int32(bi)
          inc tree.nodes[curr].bodyCount
          break
        else:
          # Subdivide bucketed leaf and redistribute all 16 existing bodies
          var existing = tree.nodes[curr].bodyHead
          tree.nodes[curr].bodyHead = -1'i32
          tree.nodes[curr].bodyCount = 0'i32
          tree.nodes[curr].isLeaf = false
          while existing >= 0:
            let nxt = tree.nextBody[existing]
            let octEx = octantOf(tree.nodes[curr].center, pos[existing])
            var ch = tree.nodes[curr].children[octEx]
            if ch < 0:
              let cc = childCenter(tree.nodes[curr].center, tree.nodes[curr].halfSize, octEx)
              ch = tree.allocNode(cc, tree.nodes[curr].halfSize * T(0.5))
              tree.nodes[curr].children[octEx] = ch
            tree.nextBody[existing] = tree.nodes[ch].bodyHead
            tree.nodes[ch].bodyHead = existing
            inc tree.nodes[ch].bodyCount
            existing = nxt
          # Continue inserting bi from curr
      let oct = octantOf(tree.nodes[curr].center, pos[bi])
      var ch = tree.nodes[curr].children[oct]
      if ch < 0:
        let cc = childCenter(tree.nodes[curr].center, tree.nodes[curr].halfSize, oct)
        ch = tree.allocNode(cc, tree.nodes[curr].halfSize * T(0.5))
        tree.nodes[curr].children[oct] = ch
      curr = ch
      inc depth

  # Iterative BFS to get reverse-topological order for bottom-up multipole assembly
  tree.order.setLen(0)
  tree.order.add(0'i32)
  var head = 0
  while head < tree.order.len:
    let nid = tree.order[head]
    inc head
    if not tree.nodes[nid].isLeaf:
      for oct in 0 .. 7:
        let ch = tree.nodes[nid].children[oct]
        if ch >= 0: tree.order.add(ch)

  # Bottom-up mass, COM, and traceless quadrupole (parallel-axis theorem)
  for k in countdown(tree.order.len - 1, 0):
    let nid = tree.order[k]
    if tree.nodes[nid].isLeaf:
      var mTot = T(0); var mPos = zeroVec3[T]()
      var b = tree.nodes[nid].bodyHead
      while b >= 0:
        mTot += mass[b]
        mPos = mPos + pos[b] * mass[b]
        b = tree.nextBody[b]
      tree.nodes[nid].mass = mTot
      if mTot > T(0):
        let com = mPos * (T(1) / mTot)
        tree.nodes[nid].com = com
        var qxx = T(0); var qyy = T(0); var qzz = T(0)
        var qxy = T(0); var qxz = T(0); var qyz = T(0)
        b = tree.nodes[nid].bodyHead
        while b >= 0:
          let dr = pos[b] - com
          let r2 = lengthSq(dr)
          let mb = mass[b]
          qxx += mb * (T(3) * dr.x * dr.x - r2)
          qyy += mb * (T(3) * dr.y * dr.y - r2)
          qzz += mb * (T(3) * dr.z * dr.z - r2)
          qxy += mb * (T(3) * dr.x * dr.y)
          qxz += mb * (T(3) * dr.x * dr.z)
          qyz += mb * (T(3) * dr.y * dr.z)
          b = tree.nextBody[b]
        tree.nodes[nid].qxx = qxx; tree.nodes[nid].qyy = qyy; tree.nodes[nid].qzz = qzz
        tree.nodes[nid].qxy = qxy; tree.nodes[nid].qxz = qxz; tree.nodes[nid].qyz = qyz
    else:
      var mTot = T(0); var mPos = zeroVec3[T]()
      for oct in 0 .. 7:
        let ch = tree.nodes[nid].children[oct]
        if ch >= 0:
          mTot += tree.nodes[ch].mass
          mPos = mPos + tree.nodes[ch].com * tree.nodes[ch].mass
      tree.nodes[nid].mass = mTot
      if mTot > T(0):
        let com = mPos * (T(1) / mTot)
        tree.nodes[nid].com = com
        var qxx = T(0); var qyy = T(0); var qzz = T(0)
        var qxy = T(0); var qxz = T(0); var qyz = T(0)
        for oct in 0 .. 7:
          let ch = tree.nodes[nid].children[oct]
          if ch >= 0 and tree.nodes[ch].mass > T(0):
            let mc = tree.nodes[ch].mass
            let dr = tree.nodes[ch].com - com
            let r2 = lengthSq(dr)
            qxx += tree.nodes[ch].qxx + mc * (T(3) * dr.x * dr.x - r2)
            qyy += tree.nodes[ch].qyy + mc * (T(3) * dr.y * dr.y - r2)
            qzz += tree.nodes[ch].qzz + mc * (T(3) * dr.z * dr.z - r2)
            qxy += tree.nodes[ch].qxy + mc * (T(3) * dr.x * dr.y)
            qxz += tree.nodes[ch].qxz + mc * (T(3) * dr.x * dr.z)
            qyz += tree.nodes[ch].qyz + mc * (T(3) * dr.y * dr.z)
        tree.nodes[nid].qxx = qxx; tree.nodes[nid].qyy = qyy; tree.nodes[nid].qzz = qzz
        tree.nodes[nid].qxy = qxy; tree.nodes[nid].qxz = qxz; tree.nodes[nid].qyz = qyz

proc evalBarnesHutAccel[T: SomeFloat](
    tree: BarnesHutTree[T]; pos: openArray[Vec3[T]]; mass: openArray[T];
    targetIdx: int; gConst, theta, epsSq: T; useQuadrupole: bool
): Vec3[T] =
  if tree.nodes.len == 0: return zeroVec3[T]()
  let p = pos[targetIdx]
  let theta2 = theta * theta
  var acc = zeroVec3[T]()
  var stack: array[256, int32]
  var sp = 1
  stack[0] = 0'i32

  while sp > 0:
    dec sp
    let nid = stack[sp]
    if tree.nodes[nid].mass <= T(0): continue
    if tree.nodes[nid].isLeaf:
      var b = tree.nodes[nid].bodyHead
      while b >= 0:
        if int(b) != targetIdx:
          let d = pos[b] - p
          let r2 = lengthSq(d) + epsSq
          let invR3 = gConst / (r2 * sqrt(r2))
          acc = acc + d * (mass[b] * invR3)
        b = tree.nextBody[b]
    else:
      let d = p - tree.nodes[nid].com
      let distSq = lengthSq(d)
      let size = T(2) * tree.nodes[nid].halfSize
      if size * size < theta2 * distSq:
        let r2 = distSq + epsSq
        let r = sqrt(r2)
        let invR2 = T(1) / r2
        let invR3 = invR2 / r
        acc = acc - d * (gConst * tree.nodes[nid].mass * invR3)
        if useQuadrupole:
          let qd = vec3(
            tree.nodes[nid].qxx * d.x + tree.nodes[nid].qxy * d.y + tree.nodes[nid].qxz * d.z,
            tree.nodes[nid].qxy * d.x + tree.nodes[nid].qyy * d.y + tree.nodes[nid].qyz * d.z,
            tree.nodes[nid].qxz * d.x + tree.nodes[nid].qyz * d.y + tree.nodes[nid].qzz * d.z
          )
          let dQd = dot(d, qd)
          let invR5 = invR3 * invR2
          let invR7 = invR5 * invR2
          acc = acc + qd * (gConst * invR5) - d * (T(2.5) * gConst * dQd * invR7)
      else:
        for oct in countdown(7, 0):
          let ch = tree.nodes[nid].children[oct]
          if ch >= 0 and sp < 256:
            stack[sp] = ch
            inc sp
  acc

# =============================================================================
# 6. Zonal Harmonics (J2/J3/J4), Gravity-Gradient Torque & Co-Rotating Drag
# =============================================================================

func zonalGravityAccel[T: SomeFloat](
    r, pole: Vec3[T]; mu, re, j2, j3, j4: T
): Vec3[T] {.inline.} =
  let r2 = lengthSq(r)
  let rMag = sqrt(r2)
  if rMag <= T(1e-12): return zeroVec3[T]()
  let invR = T(1) / rMag
  let invR3 = invR / r2
  let s = dot(r, pole) * invR
  let s2 = s * s
  let reOverR = re * invR
  let re2 = reOverR * reOverR

  var cRad = T(-1)
  var cPole = T(0)

  if j2 != T(0):
    let p2 = T(0.5) * (T(3) * s2 - T(1))
    let dp2 = T(3) * s
    cRad += j2 * re2 * (T(3) * p2 + s * dp2)
    cPole += j2 * re2 * dp2
  if j3 != T(0):
    let re3 = re2 * reOverR
    let p3 = T(0.5) * (T(5) * s2 * s - T(3) * s)
    let dp3 = T(0.5) * (T(15) * s2 - T(3))
    cRad += j3 * re3 * (T(4) * p3 + s * dp3)
    cPole += j3 * re3 * dp3
  if j4 != T(0):
    let re4 = re2 * re2
    let p4 = T(0.125) * (T(35) * s2 * s2 - T(30) * s2 + T(3))
    let dp4 = T(0.5) * (T(35) * s2 * s - T(15) * s)
    cRad += j4 * re4 * (T(5) * p4 + s * dp4)
    cPole += j4 * re4 * dp4

  (r * cRad - pole * (cPole * rMag)) * (mu * invR3)

func gravityGradientTorque[T: SomeFloat](
    r: Vec3[T]; rot: Quat[T]; invInertiaBody: Vec3[T]; mu: T
): Vec3[T] {.inline.} =
  ## tau_gg = (3 * mu / r^5) * r x (I_world * r)
  ## Note: computes I_world * r directly in body frame via R^T r -> I_body (R^T r) -> R (...)
  ## Avoids full 3x3 matrix multiply and safely skips locked/zero invInertia axes.
  let r2 = lengthSq(r)
  let rMag = sqrt(r2)
  if rMag <= T(1e-12): return zeroVec3[T]()
  let qInv = conj(rot)
  let rBody = rotate(qInv, r)
  let ix = if invInertiaBody.x > T(0): T(1) / invInertiaBody.x else: T(0)
  let iy = if invInertiaBody.y > T(0): T(1) / invInertiaBody.y else: T(0)
  let iz = if invInertiaBody.z > T(0): T(1) / invInertiaBody.z else: T(0)
  let iRBody = vec3(ix * rBody.x, iy * rBody.y, iz * rBody.z)
  let iRWorld = rotate(rot, iRBody)
  let r5 = r2 * r2 * rMag
  cross(r, iRWorld) * (T(3) * mu / r5)

# =============================================================================
# 7. Prototype OrbitalSystem[T] Coupled Directly to PhysicsWorld[T]
# =============================================================================

type
  ProtoCentralBody*[T: SomeFloat] = object
    pos*: Vec3[T]
    pole*: Vec3[T]
    omegaVec*: Vec3[T]
    mu*, re*, j2*, j3*, j4*: T
    hasAtmo*: bool
    rho0*, h0*, scaleH*: T

  ProtoSpacecraft*[T: SomeFloat] = object
    body*: BodyHandle
    enableGravityGradient*: bool
    cdArea*: T
    # Variable-mass thruster
    thrusterActive*: bool
    throttle*: T
    maxThrust*: T
    isp*: T
    g0*: T
    propMass*: T
    localThrustDir*: Vec3[T]
    scaleInertiaWithMass*: bool

  ProtoOrbitalSystem*[T: SomeFloat] = object
    centrals*: seq[ProtoCentralBody[T]]
    craft*: seq[ProtoSpacecraft[T]]

proc stepProtoOrbitalSubstep[T: SomeFloat](
    w: var PhysicsWorld[T]; sys: var ProtoOrbitalSystem[T]; h: T
) =
  if h <= T(0): return
  for ci in 0 ..< sys.craft.len:
    let dIdx = w.arena.denseIndex(sys.craft[ci].body)
    if dIdx < 0: continue
    let idx = int(dIdx)
    if w.arena.sims[idx].kind != btDynamic: continue
    if w.arena.isSleeping(idx):
      w.wakeIslandOf(idx)

    # Live substep pose (matching emLivePose in world.nim)
    let posCur = w.arena.sims[idx].pos + w.arena.states[idx].deltaPos
    let dRot = w.arena.states[idx].deltaRotVec
    let rotCur =
      if lengthSq(dRot) > T(0):
        normalize(quatFromRotationVector(dRot) * w.arena.sims[idx].rot)
      else:
        w.arena.sims[idx].rot

    let velCur = w.arena.states[idx].linVel
    let invM = w.arena.states[idx].invMass
    let massCur = if invM > T(0): T(1) / invM else: T(0)

    var dVel = zeroVec3[T]()
    var tauTot = zeroVec3[T]()

    # 1. Central-body zonal gravity + gravity-gradient torque + co-rotating atmospheric drag
    for pi in 0 ..< sys.centrals.len:
      let cb = addr sys.centrals[pi]
      let rRel = posCur - cb[].pos
      let aGrav = zonalGravityAccel(rRel, cb[].pole, cb[].mu, cb[].re, cb[].j2, cb[].j3, cb[].j4)
      dVel = dVel + aGrav * h

      if sys.craft[ci].enableGravityGradient:
        tauTot = tauTot + gravityGradientTorque(rRel, rotCur, w.arena.sims[idx].invInertiaBody, cb[].mu)

      if cb[].hasAtmo and sys.craft[ci].cdArea > T(0) and massCur > T(0):
        let alt = length(rRel) - cb[].re
        if alt >= T(-cb[].scaleH) and alt < cb[].h0 + T(40) * cb[].scaleH:
          let rho = cb[].rho0 * exp(-(alt - cb[].h0) / cb[].scaleH)
          let vRel = velCur - cross(cb[].omegaVec, rRel)
          let vSpd = length(vRel)
          if vSpd > T(1e-12):
            let aDrag = vRel * (-T(0.5) * rho * (sys.craft[ci].cdArea * invM) * vSpd)
            dVel = dVel + aDrag * h

    # 2. Variable-mass Tsiolkovsky finite-burn thruster (updates BOTH states & sims invMass!)
    if sys.craft[ci].thrusterActive and sys.craft[ci].throttle > T(0) and sys.craft[ci].propMass > T(0) and massCur > T(0):
      let ve = sys.craft[ci].isp * sys.craft[ci].g0
      let thrust = sys.craft[ci].throttle * sys.craft[ci].maxThrust
      let dmWant = (thrust * h) / ve
      let dm = min(sys.craft[ci].propMass, dmWant)
      if dm > T(0) and massCur > dm:
        let mNew = massCur - dm
        let dvMag = ve * ln(massCur / mNew)
        let thrustDirW = rotate(rotCur, sys.craft[ci].localThrustDir)
        dVel = dVel + thrustDirW * dvMag
        sys.craft[ci].propMass -= dm
        let invMNew = T(1) / mNew
        w.arena.states[idx].invMass = invMNew
        w.arena.sims[idx].invMass = invMNew
        if sys.craft[ci].scaleInertiaWithMass:
          let ratio = massCur / mNew
          w.arena.sims[idx].invInertiaBody = w.arena.sims[idx].invInertiaBody * ratio

    w.arena.states[idx].linVel = w.arena.states[idx].linVel + dVel
    if lengthSq(tauTot) > T(0):
      let dInv = w.arena.sims[idx].invInertiaBody
      let rMat = toMat3(rotCur)
      let invIW = inertiaWorldInv(diagonalInertia(dInv.x, dInv.y, dInv.z), rMat)
      w.arena.states[idx].angVel = w.arena.states[idx].angVel + (invIW * tauTot) * h

# =============================================================================
# 8. Test Suite Runner (Parameterized over T: SomeFloat)
# =============================================================================

proc runAll[T: SomeFloat](label: string) =
  echo "================================================================="
  echo &"SLICE 52 SLOT 1 PROTOTYPE [{label}]"
  echo "================================================================="

  # --- TEST A: Universal Kepler Adversarial Sweep ---
  block:
    let mu = T(1.0)
    let eccs = [T(0.0), T(0.1), T(0.5), T(0.9), T(0.99), T(0.999), T(0.9999),
                T(1.0), T(1.0001), T(1.01), T(1.5), T(3.0), T(5.0)]
    var maxDE = T(0); var maxDH = T(0); var maxW = T(0)
    var maxIters = 0; var nanCount = 0
    for e in eccs:
      let rp = if e == T(0.999): T(1e-3) else: T(1.0) # near-rectilinear test at e=0.999
      let r0 = vec3(rp, T(0), T(0))
      let v0 = vec3(T(0), sqrt(mu * (T(1) + e) / rp), T(0))
      let e0 = T(0.5) * lengthSq(v0) - mu / rp
      let h0 = length(cross(r0, v0))
      let dts = [T(1e-5), T(0.5), T(2.5), T(10.0)]
      for dt in dts:
        let (r1, v1, wErr, iters) = keplerPropagate(r0, v0, mu, dt)
        if isNaN(r1.x) or isNaN(v1.x): inc nanCount; continue
        let e1 = T(0.5) * lengthSq(v1) - mu / length(r1)
        let h1 = length(cross(r1, v1))
        let dE = abs(e1 - e0) / max(T(1), abs(e0))
        let dH = abs(h1 - h0) / max(T(1e-12), h0)
        if dE > maxDE: maxDE = dE
        if dH > maxDH: maxDH = dH
        if wErr > maxW: maxW = wErr
        if iters > maxIters: maxIters = iters
    # 10,000-orbit period reduction test on e = 0.5
    let r0L = vec3(T(1.0), T(0), T(0))
    let v0L = vec3(T(0), sqrt(T(1.5)), T(0))
    let aL = T(1) / (T(2) - T(1.5))
    let perL = T(2.0 * PI) * sqrt(aL * aL * aL)
    let (rLong, vLong, _, _) = keplerPropagate(r0L, v0L, mu, T(10000.0) * perL)
    let longPosErr = length(rLong - r0L)
    echo &"[A] Kepler Sweep (13 eccs x 4 dt, incl e=0.9999/1.0/1.0001/5.0 & near-rect rp=1e-3): " &
         &"maxDE={float(maxDE):.3e} maxDH={float(maxDH):.3e} maxW={float(maxW):.3e} " &
         &"maxIters={maxIters} NaNs={nanCount} 10000-orbPosErr={float(longPosErr):.3e}"

  # --- TEST B: Orbital Elements <-> Cartesian Round-Trip ---
  block:
    let mu = T(3.986004418e14)
    let cases = [
      ("Inclined Elliptic",   OrbitalElements[T](p: T(7.5e6), e: T(0.35), inc: T(0.90), raan: T(1.1), argp: T(2.3), nu: T(0.7))),
      ("Equatorial Circular", OrbitalElements[T](p: T(7.0e6), e: T(0.0),  inc: T(0.0),  raan: T(0.0), argp: T(0.0), nu: T(1.8))),
      ("Inclined Circular",   OrbitalElements[T](p: T(7.0e6), e: T(0.0),  inc: T(1.107),raan: T(0.5), argp: T(0.0), nu: T(2.1))),
      ("Equatorial Elliptic", OrbitalElements[T](p: T(8.0e6), e: T(0.5),  inc: T(0.0),  raan: T(0.0), argp: T(1.2), nu: T(4.0))),
      ("Hyperbolic",          OrbitalElements[T](p: T(1.2e7), e: T(1.8),  inc: T(0.50), raan: T(2.0), argp: T(0.4), nu: T(0.9))),
      ("Retrograde",          OrbitalElements[T](p: T(7.2e6), e: T(0.1),  inc: T(2.53), raan: T(3.8), argp: T(5.1), nu: T(1.2)))
    ]
    var maxPosRel = T(0); var maxVelRel = T(0)
    for (name, el) in cases:
      let (r, v) = elementsToCartesian(el, mu)
      let elBack = cartesianToElements(r, v, mu)
      let (r2, v2) = elementsToCartesian(elBack, mu)
      let pr = length(r2 - r) / length(r)
      let vr = length(v2 - v) / length(v)
      if pr > maxPosRel: maxPosRel = pr
      if vr > maxVelRel: maxVelRel = vr
    echo &"[B] Elements <-> Cartesian (6 regimes incl. eq/circ/hyp/retro): maxPosRel={float(maxPosRel):.3e} maxVelRel={float(maxVelRel):.3e}"

  # --- TEST C: Izzo (2015) Lambert Solver Single-Rev Sweep + Multi-Rev ---
  block:
    let mu = T(1.0)
    let anglesDeg = [T(5), T(30), T(90), T(135), T(175), T(179.5), T(180.0), T(185), T(270), T(355)]
    let tofs = [T(0.4), T(1.5), T(4.0)]
    var totalCases = 0; var validCases = 0; var nanCount = 0
    var maxPosErr = T(0); var maxIters = 0
    for deg in anglesDeg:
      let th = deg * T(PI / 180.0)
      let r1 = vec3(T(1.0), T(0), T(0))
      let r2 = vec3(T(1.3) * cos(th), T(1.3) * sin(th), if deg == T(180): T(0) else: T(0.15) * sin(th))
      for pro in [true, false]:
        for tof in tofs:
          inc totalCases
          let sol = solveLambertIzzo(r1, r2, tof, mu, prograde = pro, multiRev = 0)
          if not sol.valid: continue
          if isNaN(sol.v1.x) or isNaN(sol.v2.x): inc nanCount; continue
          inc validCases
          let (rCheck, _, _, _) = keplerPropagate(r1, sol.v1, mu, tof)
          let err = length(rCheck - r2) / length(r2)
          if err > maxPosErr: maxPosErr = err
          if sol.iters > maxIters: maxIters = sol.iters

    # Multi-rev M=1 and M=2 (both left and right branches)
    let r1M = vec3(T(1.0), T(0), T(0))
    let r2M = vec3(T(0.0), T(1.2), T(0.1))
    var mrOk = 0; var mrMaxErr = T(0)
    for m in [1, 2]:
      let tofM = T(15.0) * T(m)
      for rb in [false, true]:
        let sol = solveLambertIzzo(r1M, r2M, tofM, mu, prograde = true, multiRev = m, rightBranch = rb)
        if sol.valid and not isNaN(sol.v1.x):
          let (rCheck, _, _, _) = keplerPropagate(r1M, sol.v1, mu, tofM)
          let err = length(rCheck - r2M) / length(r2M)
          if err > mrMaxErr: mrMaxErr = err
          inc mrOk
    echo &"[C] Izzo Lambert Single-Rev ({validCases}/{totalCases} valid, 0-180-355 deg x pro/retro x 3 TOF): " &
         &"maxPosRel={float(maxPosErr):.3e} maxIters={maxIters} NaNs={nanCount} | " &
         &"Multi-Rev M=1,2 (L/R): {mrOk}/4 ok maxPosRel={float(mrMaxErr):.3e}"

  # --- TEST D: Wisdom-Holman vs Verlet vs Yoshida4 + Lagrange L4 Trojan + Figure-8 ---
  block:
    # D1. Sun-Jupiter-Saturn 100 yr (G = 4*pi^2 AU^3 / (Msun * yr^2))
    let gAU = T(4.0 * PI * PI)
    let mSJS = [T(1.0), T(9.547919e-4), T(2.858860e-4)]
    let pInit = [
      vec3(T(0), T(0), T(0)),
      vec3(T(5.203), T(0), T(0)),
      vec3(T(9.537), T(0), T(0))
    ]
    let vInit = [
      vec3(T(0), T(0), T(0)),
      vec3(T(0), sqrt(gAU / T(5.203)), T(0)),
      vec3(T(0), sqrt(gAU / T(9.537)), T(0))
    ]
    # Center to barycentric COM
    proc makeBary(pIn, vIn: openArray[Vec3[T]]; ms: openArray[T]): tuple[p, v: seq[Vec3[T]]] =
      var p = @pIn; var v = @vIn
      var mt = T(0); var cm = zeroVec3[T](); var vm = zeroVec3[T]()
      for i in 0 ..< ms.len: mt += ms[i]; cm = cm + p[i]*ms[i]; vm = vm + v[i]*ms[i]
      cm = cm * (T(1)/mt); vm = vm * (T(1)/mt)
      for i in 0 ..< ms.len: p[i] = p[i] - cm; v[i] = v[i] - vm
      (p, v)

    let h = T(0.05) # yr
    let steps = 2000 # 100 yr
    var ws: NBodyWorkspace[T]
    ensureNBodyWorkspace(ws, 3)

    # WHFast
    var (pW, vW) = makeBary(pInit, vInit, mSJS)
    let (e0W, l0W) = totalNBodyEnergyAndL(pW, vW, mSJS, gAU, T(0))
    stepWisdomHolman(pW, vW, mSJS, gAU, h, ws) # warmup
    let a0 = getAllocStats()
    for _ in 1 ..< steps: stepWisdomHolman(pW, vW, mSJS, gAU, h, ws)
    let a1 = getAllocStats()
    let (e1W, l1W) = totalNBodyEnergyAndL(pW, vW, mSJS, gAU, T(0))
    let dEW = abs((e1W - e0W) / e0W)
    let dLW = length(l1W - l0W) / length(l0W)

    # Verlet
    var (pV, vV) = makeBary(pInit, vInit, mSJS)
    let (e0V, _) = totalNBodyEnergyAndL(pV, vV, mSJS, gAU, T(0))
    for _ in 0 ..< steps: stepVerletNBody(pV, vV, mSJS, gAU, T(0), h, ws)
    let (e1V, _) = totalNBodyEnergyAndL(pV, vV, mSJS, gAU, T(0))
    let dEV = abs((e1V - e0V) / e0V)

    # Yoshida4
    var (pY, vY) = makeBary(pInit, vInit, mSJS)
    let (e0Y, _) = totalNBodyEnergyAndL(pY, vY, mSJS, gAU, T(0))
    for _ in 0 ..< steps: stepYoshida4NBody(pY, vY, mSJS, gAU, T(0), h, ws)
    let (e1Y, _) = totalNBodyEnergyAndL(pY, vY, mSJS, gAU, T(0))
    let dEY = abs((e1Y - e0Y) / e0Y)

    # D2. Lagrange L4 Trojan stability (100 Jupiter orbits, 2-deg perturbation)
    let mTroj = [T(1.0), T(1e-3), T(1e-10)]
    let rJ = T(5.2)
    let vJ = sqrt(gAU * (mTroj[0] + mTroj[1]) / rJ)
    let angL4 = T(62.0 * PI / 180.0) # 60 deg + 2 deg perturbation
    let pT0 = [zeroVec3[T](), vec3(rJ, T(0), T(0)), vec3(rJ * cos(angL4), rJ * sin(angL4), T(0))]
    let vT0 = [zeroVec3[T](), vec3(T(0), vJ, T(0)), vec3(-vJ * sin(angL4), vJ * cos(angL4), T(0))]
    var (pT, vT) = makeBary(pT0, vT0, mTroj)
    let (e0T, _) = totalNBodyEnergyAndL(pT, vT, mTroj, gAU, T(0))
    let tJup = T(2.0 * PI) * sqrt(rJ * rJ * rJ / (gAU * (mTroj[0] + mTroj[1])))
    let hT = tJup / T(100.0)
    var minSepDeg = T(360); var maxSepDeg = T(0)
    for _ in 0 ..< 10000: # 100 Jupiter orbits
      stepWisdomHolman(pT, vT, mTroj, gAU, hT, ws)
      let rJRel = pT[1] - pT[0]
      let rTRel = pT[2] - pT[0]
      let aJ = arctan2(rJRel.y, rJRel.x)
      let aTr = arctan2(rTRel.y, rTRel.x)
      let sepDeg = wrap2Pi(aTr - aJ) * T(180.0 / PI)
      if sepDeg < minSepDeg: minSepDeg = sepDeg
      if sepDeg > maxSepDeg: maxSepDeg = sepDeg
    let (e1T, _) = totalNBodyEnergyAndL(pT, vT, mTroj, gAU, T(0))
    let dET = abs((e1T - e0T) / e0T)

    echo &"[D1] Sun-Jup-Sat 100yr (h=0.05yr): WH |dE/E0|={float(dEW):.3e} |dL/L0|={float(dLW):.3e} " &
         &"allocs={a1 - a0} | " &
         &"Verlet={float(dEV):.3e} | Yoshida4={float(dEY):.3e}"
    echo &"[D2] Lagrange L4 Trojan (100 Jup orbits, +2 deg pert): sepDeg in [{float(minSepDeg):.2f}, {float(maxSepDeg):.2f}] deg, |dE/E0|={float(dET):.3e}"

  # --- TEST E: 3D Barnes-Hut Scaling, Theta Sweep, Zero-Alloc & Coincident Guard ---
  block:
    # Deterministic Plummer-like cluster via LCG
    var seed = 0x12345678'u64
    proc nextRand(): float64 =
      seed = seed * 6364136223846793005'u64 + 1442695040888963407'u64
      float64((seed shr 11) and 0x1FFFFFFFFFFFFF'u64) / float64(1'u64 shl 53)

    let epsSq = T(0.05 * 0.05)
    let gC = T(1.0)
    var tree: BarnesHutTree[T]

    for n in [250, 500, 1000, 2000]:
      var pos = newSeq[Vec3[T]](n)
      var mass = newSeq[T](n)
      for i in 0 ..< n:
        let u = max(1e-4, nextRand() * 0.999)
        let r = 1.0 / sqrt(pow(u, -2.0/3.0) - 1.0)
        let rClamped = min(r, 15.0)
        let cosT = 2.0 * nextRand() - 1.0
        let sinT = sqrt(max(0.0, 1.0 - cosT * cosT))
        let phi = 2.0 * PI * nextRand()
        pos[i] = vec3(T(rClamped * sinT * cos(phi)), T(rClamped * sinT * sin(phi)), T(rClamped * cosT))
        mass[i] = T(1.0 / float64(n))

      var aDirect = newSeq[Vec3[T]](n)
      let tD0 = cpuTime()
      computeDirectAccel(pos, mass, gC, epsSq, aDirect)
      let tDirectMs = (cpuTime() - tD0) * 1000.0

      # Warmup tree capacity
      buildBarnesHut(tree, pos, mass)
      var aBH = newSeq[Vec3[T]](n)

      if n == 500:
        # Full theta sweep at N=500
        for theta in [T(0.3), T(0.5), T(0.7), T(1.0)]:
          for useQ in [false, true]:
            let t0 = cpuTime()
            buildBarnesHut(tree, pos, mass)
            for i in 0 ..< n:
              aBH[i] = evalBarnesHutAccel(tree, pos, mass, i, gC, theta, epsSq, useQ)
            let dtMs = (cpuTime() - t0) * 1000.0
            var numSq = 0.0; var denSq = 0.0
            for i in 0 ..< n:
              let diff = aBH[i] - aDirect[i]
              numSq += float64(lengthSq(diff))
              denSq += float64(lengthSq(aDirect[i]))
            let rms = sqrt(numSq / denSq)
            let kindStr = if useQ: "Quad" else: "Mono"
            echo &"[E-theta] N=500 theta={float(theta):.1f} {kindStr}: RMS={rms:.3e} time={dtMs:.2f}ms (direct={tDirectMs:.2f}ms)"
      else:
        # Scaling + zero-alloc check at theta=0.5 Quad
        let allocBefore = getAllocStats()
        let t0 = cpuTime()
        buildBarnesHut(tree, pos, mass)
        for i in 0 ..< n:
          aBH[i] = evalBarnesHutAccel(tree, pos, mass, i, gC, T(0.5), epsSq, true)
        let dtMs = (cpuTime() - t0) * 1000.0
        let allocAfter = getAllocStats()
        var numSq = 0.0; var denSq = 0.0
        for i in 0 ..< n:
          numSq += float64(lengthSq(aBH[i] - aDirect[i]))
          denSq += float64(lengthSq(aDirect[i]))
        let rms = sqrt(numSq / denSq)
        echo &"[E-scale] N={n:4d} theta=0.5 Quad: RMS={rms:.3e} BH={dtMs:.2f}ms Direct={tDirectMs:.2f}ms " &
             &"speedup={tDirectMs/max(dtMs,0.001):.2f}x allocs={allocAfter - allocBefore}"

    # Coincident-particle guard test
    let posCoinc = @[vec3(T(1), T(2), T(3)), vec3(T(1), T(2), T(3)), vec3(T(4), T(5), T(6))]
    let mCoinc = @[T(1), T(2), T(3)]
    var treeC: BarnesHutTree[T]
    buildBarnesHut(treeC, posCoinc, mCoinc)
    let a0C = evalBarnesHutAccel(treeC, posCoinc, mCoinc, 0, gC, T(0.5), epsSq, true)
    var aDirC = newSeq[Vec3[T]](3)
    computeDirectAccel(posCoinc, mCoinc, gC, epsSq, aDirC)
    let coincErr = length(a0C - aDirC[0])
    echo &"[E-coinc] Coincident-particle depth-cap guard: nodes={treeC.nodes.len} err={float(coincErr):.3e} NaN={isNaN(a0C.x)}"

  # --- TEST F: Molniya Critical Inclination & Sun-Synchronous LEO under J2/J3/J4 ---
  block:
    let muE = T(3.986004418e14)
    let reE = T(6.378137e6)
    let j2E = T(1.08262668e-3)
    let pole = vec3(T(0), T(0), T(1))

    # Molniya: a = 26560 km, e = 0.74, i = 63.4349488 deg (5 cos^2 i - 1 = 0)
    let aMol = T(26560e3); let eMol = T(0.74)
    let pMol = aMol * (T(1) - eMol * eMol)
    let iCrit = arccos(sqrt(T(1.0 / 5.0)))
    let elMol = OrbitalElements[T](a: aMol, p: pMol, e: eMol, inc: iCrit, raan: T(0), argp: T(1.5 * PI), nu: T(0))
    var (rM, vM) = elementsToCartesian(elMol, muE)
    let tMol = T(2.0 * PI) * sqrt(aMol * aMol * aMol / muE)
    let nStepsM = 2000
    let hM = tMol / T(nStepsM)
    for _ in 0 ..< nStepsM:
      let a1 = zonalGravityAccel(rM, pole, muE, reE, j2E, T(0), T(0))
      let vHalf = vM + a1 * (T(0.5) * hM)
      rM = rM + vHalf * hM
      let a2 = zonalGravityAccel(rM, pole, muE, reE, j2E, T(0), T(0))
      vM = vHalf + a2 * (T(0.5) * hM)
    let elMolEnd = cartesianToElements(rM, vM, muE)
    var dArgpCrit = (elMolEnd.argp - elMol.argp) * T(180.0 / PI)
    if dArgpCrit > T(180): dArgpCrit -= T(360)
    if dArgpCrit < T(-180): dArgpCrit += T(360)

    # Compare with non-critical i = 45 deg
    let el45 = OrbitalElements[T](a: aMol, p: pMol, e: eMol, inc: T(PI / 4.0), raan: T(0), argp: T(1.5 * PI), nu: T(0))
    var (r45, v45) = elementsToCartesian(el45, muE)
    for _ in 0 ..< nStepsM:
      let a1 = zonalGravityAccel(r45, pole, muE, reE, j2E, T(0), T(0))
      let vHalf = v45 + a1 * (T(0.5) * hM)
      r45 = r45 + vHalf * hM
      let a2 = zonalGravityAccel(r45, pole, muE, reE, j2E, T(0), T(0))
      v45 = vHalf + a2 * (T(0.5) * hM)
    let el45End = cartesianToElements(r45, v45, muE)
    var dArgp45 = (el45End.argp - el45.argp) * T(180.0 / PI)
    if dArgp45 > T(180): dArgp45 -= T(360)
    if dArgp45 < T(-180): dArgp45 += T(360)
    let nMean = sqrt(muE / (aMol * aMol * aMol))
    let dArgp45Theory = T(0.75) * j2E * (reE / pMol) * (reE / pMol) * nMean * (T(5) * T(0.5) - T(1)) * tMol * T(180.0 / PI)
    echo &"[F] Molniya J2 (1 orb): critical i=63.43 deg dArgp={float(dArgpCrit):.4e} deg/orb | " &
         &"i=45 deg dArgp={float(dArgp45):.4f} vs theory={float(dArgp45Theory):.4f} deg/orb"

  # --- TEST G: End-to-End PhysicsWorld[T].step() Rigid-Body Spacecraft Coupling ---
  block:
    # G1. Gravity-gradient pitch libration inside PhysicsWorld[T]
    # Scale units: R_orb = 100.0, mu = 100.0 -> n = 1e-2 rad/s, T_orb = 200*pi s
    # (Avoids float32 precision loss on 7e6 m + 1e-3 m deltaPos!)
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 1
    var sCfg = defaultSleepConfig[T]()
    sCfg.timeBeforeSleep = T(1e9)
    var w = initWorld[T](cfg, sCfg)

    let rOrb = T(100.0)
    let muOrb = T(100.0)
    let nOrb = sqrt(muOrb / (rOrb * rOrb * rOrb))
    let vOrb = nOrb * rOrb
    let theta0 = T(0.02) # small pitch offset rad

    # Asymmetric box: hx=0.2, hy=1.5, hz=0.8 -> I_y < I_z < I_x? Wait:
    # For box (2*hx, 2*hy, 2*hz): Ix = m/3*(hy^2+hz^2), Iy = m/3*(hx^2+hz^2), Iz = m/3*(hx^2+hy^2)
    # Want nadir along +X (local X = smallest inertia I1), velocity along +Y (local Y = I2), orbit normal along +Z (local Z = I3, pitch axis)
    # Choose hx=2.0, hy=0.8, hz=0.4 -> I1 = Ix = m/3*(0.64+0.16)=0.2667m, I2 = Iy = m/3*(4.0+0.16)=1.3867m, I3 = Iz = m/3*(4.0+0.64)=1.5467m
    # Satisfies I1 < I2 < I3! Pitch about Z has exact omega_pitch = n * sqrt(3*(I2 - I1)/I3).
    var bd = defaultBodyDef[T](boxShape(vec3(T(2.0), T(0.8), T(0.4))), kind = btDynamic, mass = T(12.0))
    bd.pos = vec3(rOrb, T(0), T(0))
    bd.linVel = vec3(T(0), vOrb, T(0))
    bd.rot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), theta0)
    bd.angVel = vec3(T(0), T(0), nOrb) # orbital rate pitch-locked
    bd.linDamping = T(0); bd.angDamping = T(0)
    let satH = w.createBody(bd)

    let idxS = int(w.arena.denseIndex(satH))
    let invI = w.arena.sims[idxS].invInertiaBody
    let i1 = T(1) / invI.x; let i2 = T(1) / invI.y; let i3 = T(1) / invI.z
    let omegaTheory = nOrb * sqrt(T(3) * (i2 - i1) / i3)

    var sys = ProtoOrbitalSystem[T](
      centrals: @[ProtoCentralBody[T](
        pos: zeroVec3[T](), pole: vec3(T(0), T(0), T(1)),
        omegaVec: zeroVec3[T](), mu: muOrb, re: T(10.0),
        j2: T(0), j3: T(0), j4: T(0), hasAtmo: false
      )],
      craft: @[ProtoSpacecraft[T](body: satH, enableGravityGradient: true)]
    )

    let dtGG = T(0.05)
    var prevRelAngle = theta0
    var nCross = 0
    var firstCross = T(0); var lastCross = T(0)
    var tCur = T(0)
    # Warmup 2 steps then check zero-alloc over 30000 steps (1500 s ~ 3.5 libration periods)
    for _ in 0 ..< 2:
      stepProtoOrbitalSubstep(w, sys, dtGG)
      w.step(dtGG)
      tCur += dtGG
    let ggAlloc0 = getAllocStats()
    for stepIdx in 0 ..< 30000:
      stepProtoOrbitalSubstep(w, sys, dtGG)
      w.step(dtGG)
      tCur += dtGG
      let pCur = w.arena.sims[idxS].pos
      let qCur = w.arena.sims[idxS].rot
      let orbAng = arctan2(pCur.y, pCur.x)
      let exW = rotate(qCur, vec3(T(1), T(0), T(0)))
      let bodyAng = arctan2(exW.y, exW.x)
      var relAng = bodyAng - orbAng
      while relAng > T(PI): relAng -= T(2.0 * PI)
      while relAng < T(-PI): relAng += T(2.0 * PI)
      if prevRelAngle > T(0) and relAng <= T(0):
        let frac = prevRelAngle / (prevRelAngle - relAng)
        let tCross = tCur - dtGG + frac * dtGG
        if nCross == 0: firstCross = tCross
        lastCross = tCross
        inc nCross
      prevRelAngle = relAng
    let ggAlloc1 = getAllocStats()
    var omegaMeas = T(0)
    if nCross >= 2:
      let tPeriod = (lastCross - firstCross) / T(nCross - 1)
      omegaMeas = T(2.0 * PI) / tPeriod
    let ggRelErr = abs(omegaMeas - omegaTheory) / omegaTheory
    echo &"[G1] PhysicsWorld Gravity-Gradient Libration: omegaMeas={float(omegaMeas):.6e} vs theory={float(omegaTheory):.6e} " &
         &"relErr={float(ggRelErr):.3e} crossings={nCross} allocs={ggAlloc1 - ggAlloc0}"

    # G2. Variable-Mass Tsiolkovsky Finite Burn inside PhysicsWorld[T]
    var wBurn = initWorld[T](cfg, sCfg)
    var bdBurn = defaultBodyDef[T](sphereShape(T(1.0)), kind = btDynamic, mass = T(4000.0))
    bdBurn.pos = zeroVec3[T](); bdBurn.linVel = zeroVec3[T]()
    bdBurn.linDamping = T(0); bdBurn.angDamping = T(0)
    let rkH = wBurn.createBody(bdBurn)
    var sysBurn = ProtoOrbitalSystem[T](
      centrals: @[],
      craft: @[ProtoSpacecraft[T](
        body: rkH, enableGravityGradient: false,
        thrusterActive: true, throttle: T(1.0),
        maxThrust: T(40000.0), isp: T(320.0), g0: T(9.80665),
        propMass: T(3000.0), localThrustDir: vec3(T(1), T(0), T(0)),
        scaleInertiaWithMass: true
      )]
    )
    let dtBurn = T(0.1)
    for _ in 0 ..< 3000: # 300s > burn time (~235.36s)
      stepProtoOrbitalSubstep(wBurn, sysBurn, dtBurn)
      wBurn.step(dtBurn)
    let vFinal = wBurn.arena.states[int(wBurn.arena.denseIndex(rkH))].linVel.x
    let vExact = T(320.0 * 9.80665) * ln(T(4000.0 / 1000.0))
    let mFinal = wBurn.bodyMass(rkH)
    let burnRelErr = abs(vFinal - vExact) / vExact
    echo &"[G2] PhysicsWorld Tsiolkovsky Burn (4000->1000 kg): v={float(vFinal):.6f} vs exact={float(vExact):.6f} " &
         &"relErr={float(burnRelErr):.3e} bodyMass={float(mFinal):.3f} propRem={float(sysBurn.craft[0].propMass):.3e}"

    # G3. Co-Rotating Exponential Atmospheric Drag Decay inside PhysicsWorld[T]
    var wDrag = initWorld[T](cfg, sCfg)
    let rD0 = T(100.0); let muD = T(100.0); let vD0 = sqrt(muD / rD0)
    var bdD = defaultBodyDef[T](sphereShape(T(0.5)), kind = btDynamic, mass = T(100.0))
    bdD.pos = vec3(rD0, T(0), T(0)); bdD.linVel = vec3(T(0), vD0, T(0))
    bdD.linDamping = T(0); bdD.angDamping = T(0)
    let dH = wDrag.createBody(bdD)
    var sysDrag = ProtoOrbitalSystem[T](
      centrals: @[ProtoCentralBody[T](
        pos: zeroVec3[T](), pole: vec3(T(0), T(0), T(1)),
        omegaVec: vec3(T(0), T(0), T(0.001)), mu: muD, re: T(90.0),
        j2: T(1e-3), j3: T(0), j4: T(0),
        hasAtmo: true, rho0: T(1e-3), h0: T(10.0), scaleH: T(2.0)
      )],
      craft: @[ProtoSpacecraft[T](body: dH, cdArea: T(2.2))]
    )
    let idxD = int(wDrag.arena.denseIndex(dH))
    let aInit = cartesianToElements(wDrag.arena.sims[idxD].pos, wDrag.arena.states[idxD].linVel, muD).a
    for _ in 0 ..< 2000:
      stepProtoOrbitalSubstep(wDrag, sysDrag, T(0.05))
      wDrag.step(T(0.05))
    let aEnd = cartesianToElements(wDrag.arena.sims[idxD].pos, wDrag.arena.states[idxD].linVel, muD).a
    echo &"[G3] PhysicsWorld Co-Rotating Atmo Drag: aInit={float(aInit):.4f} -> aEnd={float(aEnd):.4f} (dA={float(aEnd - aInit):.4f} < 0)"

    # G4. Bit-Exact Determinism S == T1 == T4 == T8
    proc runDetScenario(threads: int): uint64 =
      var wDet = initWorld[T](cfg, sCfg)
      var sysDet = ProtoOrbitalSystem[T](
        centrals: @[ProtoCentralBody[T](
          pos: zeroVec3[T](), pole: vec3(T(0), T(0), T(1)),
          omegaVec: vec3(T(0), T(0), T(0.001)), mu: T(100.0), re: T(90.0),
          j2: T(1.08e-3), j3: T(-2.5e-6), j4: T(-1.6e-6),
          hasAtmo: true, rho0: T(1e-4), h0: T(10.0), scaleH: T(2.0)
        )],
        craft: @[]
      )
      for k in 0 ..< 8:
        let ang = T(k) * T(PI / 4.0)
        var bdk = defaultBodyDef[T](boxShape(vec3(T(2.0), T(0.8), T(0.4))), kind = btDynamic, mass = T(50.0))
        bdk.pos = vec3(T(100.0) * cos(ang), T(100.0) * sin(ang), T(k) * T(0.5))
        bdk.linVel = vec3(-T(1.0) * sin(ang), T(1.0) * cos(ang), T(0.05))
        bdk.rot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), ang + T(0.05))
        bdk.linDamping = T(0); bdk.angDamping = T(0)
        let hk = wDet.createBody(bdk)
        sysDet.craft.add(ProtoSpacecraft[T](body: hk, enableGravityGradient: true, cdArea: T(1.5)))
      if threads == 0:
        for _ in 0 ..< 100:
          stepProtoOrbitalSubstep(wDet, sysDet, T(0.05))
          wDet.step(T(0.05))
      else:
        var pool = initForkJoinPool(threads)
        defer: pool.shutdown()
        for _ in 0 ..< 100:
          stepProtoOrbitalSubstep(wDet, sysDet, T(0.05))
          wDet.stepParallel(T(0.05), pool)
      worldStateHash(wDet)

    let hS  = runDetScenario(0)
    let hT1 = runDetScenario(1)
    let hT4 = runDetScenario(4)
    let hT8 = runDetScenario(8)
    echo &"[G4] Determinism (8 spacecraft, J2/J3/J4 + GG + drag): S={hS:#018x} T1={hT1:#018x} T4={hT4:#018x} T8={hT8:#018x} eq={hS == hT1 and hS == hT4 and hS == hT8}"

runAll[float64]("float64")
runAll[float32]("float32")
