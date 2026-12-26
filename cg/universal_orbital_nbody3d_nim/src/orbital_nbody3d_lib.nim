## Pure-Nim, zero-dependency generic 3D orbital mechanics, symplectic N-body
## gravitation, Barnes-Hut octree (traceless quadrupole), and spacecraft
## astrodynamics library over float32 and float64.

import std/math

type
  OrbVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  OrbitalElements*[T: SomeFloat] = object
    a*: T         ## Semimajor axis (Inf for parabolic, < 0 for hyperbolic)
    p*: T         ## Semilatus rectum (always > 0, nonsingular across e = 1)
    e*: T         ## Eccentricity (>= 0)
    inc*: T       ## Inclination [0, pi]
    raan*: T      ## Right ascension of ascending node [0, 2*pi)
    argp*: T      ## Argument of periapsis [0, 2*pi)
    nu*: T        ## True anomaly [0, 2*pi)
    u*: T         ## Argument of latitude (circular inclined fallback)
    varpi*: T     ## Longitude of periapsis (elliptic equatorial fallback)
    trueLon*: T   ## True longitude (circular equatorial fallback)

  KeplerResult*[T: SomeFloat] = object
    r*, v*: OrbVec3[T]
    iters*: int
    converged*: bool

  LambertResult*[T: SomeFloat] = object
    v1*, v2*: OrbVec3[T]
    iters*: int
    valid*: bool

  CWRendezvousResult*[T: SomeFloat] = object
    dv1*, dv2*: OrbVec3[T]
    valid*: bool

  NBodyWorkspace*[T: SomeFloat] = object
    rJac*, vJac*, aCart*, aJac*: seq[OrbVec3[T]]
    eta*: seq[T]

  OctNode*[T: SomeFloat] = object
    center*: OrbVec3[T]
    halfSize*: T
    mass*: T
    com*: OrbVec3[T]
    qxx*, qyy*, qzz*, qxy*, qxz*, qyz*: T  ## Traceless quadrupole tensor
    children*: array[8, int32]
    firstBody*: int32
    bodyCount*: int32
    isLeaf*: bool

  BarnesHutTree*[T: SomeFloat] = object
    nodes*: seq[OctNode[T]]
    nextBody*: seq[int32]
    order*: seq[int32]
    maxLeafBodies*: int32   ## Default: 16
    maxDepth*: int32        ## Default: 28

# =============================================================================
# 1. Vector Helpers
# =============================================================================

func orbVec3*[T: SomeFloat](x, y, z: T): OrbVec3[T] {.inline.} =
  OrbVec3[T](x: x, y: y, z: z)

func orbZero*[T: SomeFloat](): OrbVec3[T] {.inline.} =
  OrbVec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: OrbVec3[T]): OrbVec3[T] {.inline.} =
  OrbVec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: OrbVec3[T]): OrbVec3[T] {.inline.} =
  OrbVec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `-`*[T: SomeFloat](a: OrbVec3[T]): OrbVec3[T] {.inline.} =
  OrbVec3[T](x: -a.x, y: -a.y, z: -a.z)

func `*`*[T: SomeFloat](a: OrbVec3[T]; s: T): OrbVec3[T] {.inline.} =
  OrbVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func `*`*[T: SomeFloat](s: T; a: OrbVec3[T]): OrbVec3[T] {.inline.} =
  OrbVec3[T](x: s * a.x, y: s * a.y, z: s * a.z)

func orbDot*[T: SomeFloat](a, b: OrbVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func orbCross*[T: SomeFloat](a, b: OrbVec3[T]): OrbVec3[T] {.inline.} =
  OrbVec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x
  )

func orbNormSq*[T: SomeFloat](a: OrbVec3[T]): T {.inline.} =
  a.x * a.x + a.y * a.y + a.z * a.z

func orbNorm*[T: SomeFloat](a: OrbVec3[T]): T {.inline.} =
  sqrt(a.x * a.x + a.y * a.y + a.z * a.z)

func wrapTwoPi[T: SomeFloat](ang: T): T {.inline.} =
  let twoPi = T(2.0 * PI)
  result = ang - floor(ang / twoPi) * twoPi
  if result >= twoPi:
    result = T(0)

# =============================================================================
# 2. Universal-Variable Kepler Propagator & Classical Orbital Elements
# =============================================================================

func stumpffC2C3*[T: SomeFloat](z: T): tuple[c2, c3: T] {.inline.} =
  ## Stumpff functions c2(z), c3(z) with 7-term Horner series for |z| <= 1e-3.
  if abs(z) <= T(1e-3):
    let c2 = T(1.0 / 2.0) - z * (T(1.0 / 24.0) - z * (T(1.0 / 720.0) - z * (
             T(1.0 / 40320.0) - z * (T(1.0 / 3628800.0) - z * (
             T(1.0 / 479001600.0) - z * T(1.0 / 87178291200.0))))))
    let c3 = T(1.0 / 6.0) - z * (T(1.0 / 120.0) - z * (T(1.0 / 5040.0) - z * (
             T(1.0 / 362880.0) - z * (T(1.0 / 39916800.0) - z * (
             T(1.0 / 6227020800.0) - z * T(1.0 / 1307674368000.0))))))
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

func keplerPropagate*[T: SomeFloat](
    r0, v0: OrbVec3[T]; mu, dt: T
): KeplerResult[T] =
  ## Singularity-free universal-variable Kepler propagator (Conway 1986;
  ## Rein & Tamayo 2015 incremental Gauss (f - 1, gdot - 1) update).
  if abs(dt) == T(0) or mu <= T(0):
    return KeplerResult[T](r: r0, v: v0, iters: 0, converged: true)
  let r0Mag = orbNorm(r0)
  if r0Mag <= T(0):
    return KeplerResult[T](r: r0, v: v0, iters: 0, converged: false)

  let v0Sq = orbNormSq(v0)
  let sqrtMu = sqrt(mu)
  let alpha = T(2) / r0Mag - v0Sq / mu
  let rv0 = orbDot(r0, v0) / sqrtMu

  # Elliptic period reduction prevents large-chi precision loss over thousands of orbits
  var dtRed = dt
  if alpha > T(1e-12):
    let period = T(2.0 * PI) / (sqrtMu * alpha * sqrt(alpha))
    if abs(dtRed) > T(0.5) * period:
      dtRed = dtRed - round(dtRed / period) * period

  let sDt = sqrtMu * dtRed

  # Initial universal anomaly guess
  var chi: T
  if alpha > T(1e-6):
    chi = sDt * alpha
  elif alpha < T(-1e-6):
    let a = T(1) / alpha
    let sgn = if dtRed >= T(0): T(1) else: T(-1)
    let denom = orbDot(r0, v0) + sgn * sqrt(-mu * a) * (T(1) - r0Mag * alpha)
    let safeDenom = if abs(denom) > T(1e-30): denom else: T(1e-30)
    let arg = -T(2) * mu * alpha * dtRed / safeDenom
    if arg > T(1e-12):
      chi = sgn * sqrt(-a) * ln(arg)
    else:
      chi = sDt / r0Mag
  else:
    let sgn = if dtRed >= T(0): T(1) else: T(-1)
    let cbrtGuess = sgn * cbrt(T(6) * abs(sDt))
    let linGuess = sDt / r0Mag
    chi = if abs(linGuess) < abs(cbrtGuess): linGuess else: cbrtGuess

  let tol = when T is float32: T(1e-6) else: T(1e-13)
  var iters = 0
  var converged = false
  var c2 = T(0.5)
  var c3 = T(1.0 / 6.0)
  var z = T(0)

  # F(chi) is strictly monotonically increasing (F'(chi) = r(chi) > 0).
  var hasLo = false
  var hasHi = false
  var chiLo = T(0)
  var chiHi = T(0)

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
      chiLo = chi
      hasLo = true
    else:
      chiHi = chi
      hasHi = true

    let scale = max(T(1), abs(chi))
    if abs(fVal) <= tol * max(r0Mag, abs(sDt) + r0Mag):
      converged = true
      break

    let n = T(5)
    let disc = max(T(0), (n - T(1)) * (n - T(1)) * fp * fp - n * (n - T(1)) * fVal * fpp)
    let sgnFp = if fp >= T(0): T(1) else: T(-1)
    let denom = fp + sgnFp * sqrt(disc)
    let dChi = if abs(denom) > T(1e-30):
                 (n * fVal) / denom
               else:
                 fVal / (if abs(fp) > T(1e-30): fp else: T(1))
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
      converged = true
      break

  let chi2 = chi * chi
  let chi3 = chi2 * chi
  let fm1 = -(chi2 / r0Mag) * c2
  let g = dtRed - (chi3 / sqrtMu) * c3
  let rNew = r0 + (r0 * fm1 + v0 * g)
  let rMag = orbNorm(rNew)
  let fDot = (sqrtMu / (rMag * r0Mag)) * chi * (z * c3 - T(1))
  let gDotM1 = -(chi2 / rMag) * c2
  let vNew = v0 + (r0 * fDot + v0 * gDotM1)
  KeplerResult[T](r: rNew, v: vNew, iters: iters, converged: converged)

func cartesianToElements*[T: SomeFloat](
    r, v: OrbVec3[T]; mu: T
): OrbitalElements[T] =
  ## Converts Cartesian state (r, v) to classical orbital elements with
  ## singularity-safe fallbacks (u, varpi, trueLon) for equatorial/circular orbits.
  let rMag = orbNorm(r)
  let vSq = orbNormSq(v)
  let hVec = orbCross(r, v)
  let hMag = orbNorm(hVec)
  let p = (hMag * hMag) / mu

  let nVec = orbVec3(-hVec.y, hVec.x, T(0))
  let nMag = orbNorm(nVec)

  let eVec = (r * (vSq - mu / rMag) - v * orbDot(r, v)) * (T(1) / mu)
  let e = orbNorm(eVec)

  let specEnergy = T(0.5) * vSq - mu / rMag
  let eps = when T is float32: T(1e-5) else: T(1e-10)
  let a = if abs(T(1) - e) > eps: -mu / (T(2) * specEnergy) else: T(Inf)

  let inc = arccos(clamp(hVec.z / max(hMag, T(1e-30)), T(-1), T(1)))

  var raan = T(0)
  if nMag > eps * hMag:
    raan = arccos(clamp(nVec.x / nMag, T(-1), T(1)))
    if nVec.y < T(0):
      raan = T(2.0 * PI) - raan

  var argp = T(0)
  var nu = T(0)
  var u = T(0)
  var varpi = T(0)
  var trueLon = T(0)

  let isEquatorial = nMag <= eps * hMag
  let isCircular = e <= eps

  if not isEquatorial and not isCircular:
    argp = arccos(clamp(orbDot(nVec, eVec) / (nMag * e), T(-1), T(1)))
    if eVec.z < T(0):
      argp = T(2.0 * PI) - argp
    nu = arccos(clamp(orbDot(eVec, r) / (e * rMag), T(-1), T(1)))
    if orbDot(r, v) < T(0):
      nu = T(2.0 * PI) - nu
    u = wrapTwoPi(argp + nu)
    varpi = wrapTwoPi(raan + argp)
    trueLon = wrapTwoPi(raan + argp + nu)
  elif isEquatorial and not isCircular:
    raan = T(0)
    varpi = arctan2(eVec.y, eVec.x)
    if hVec.z < T(0):
      varpi = -varpi
    varpi = wrapTwoPi(varpi)
    argp = varpi
    nu = arccos(clamp(orbDot(eVec, r) / (e * rMag), T(-1), T(1)))
    if orbDot(r, v) < T(0):
      nu = T(2.0 * PI) - nu
    u = wrapTwoPi(argp + nu)
    trueLon = u
  elif not isEquatorial and isCircular:
    argp = T(0)
    u = arccos(clamp(orbDot(nVec, r) / (nMag * rMag), T(-1), T(1)))
    if r.z < T(0):
      u = T(2.0 * PI) - u
    nu = u
    varpi = raan
    trueLon = wrapTwoPi(raan + u)
  else:
    raan = T(0)
    argp = T(0)
    trueLon = arctan2(r.y, r.x)
    if hVec.z < T(0):
      trueLon = -trueLon
    trueLon = wrapTwoPi(trueLon)
    nu = trueLon
    u = trueLon
    varpi = T(0)

  OrbitalElements[T](
    a: a, p: p, e: e, inc: inc, raan: raan, argp: argp, nu: nu,
    u: u, varpi: varpi, trueLon: trueLon
  )

func elementsToCartesian*[T: SomeFloat](
    el: OrbitalElements[T]; mu: T
): tuple[r, v: OrbVec3[T]] =
  ## Converts classical orbital elements to Cartesian (r, v) via perifocal PQW frame.
  let cNu = cos(el.nu)
  let sNu = sin(el.nu)
  let rMag = el.p / (T(1) + el.e * cNu)
  let rPqw = orbVec3(rMag * cNu, rMag * sNu, T(0))
  let vFac = sqrt(mu / el.p)
  let vPqw = orbVec3(-vFac * sNu, vFac * (el.e + cNu), T(0))

  let cO = cos(el.raan)
  let sO = sin(el.raan)
  let cW = cos(el.argp)
  let sW = sin(el.argp)
  let cI = cos(el.inc)
  let sI = sin(el.inc)

  let p1 = orbVec3(cO * cW - sO * sW * cI, sO * cW + cO * sW * cI, sW * sI)
  let p2 = orbVec3(-cO * sW - sO * cW * cI, -sO * sW + cO * cW * cI, cW * sI)

  (r: p1 * rPqw.x + p2 * rPqw.y, v: p1 * vPqw.x + p2 * vPqw.y)

# =============================================================================
# 3. Izzo (2015) Lambert Solver & Clohessy-Wiltshire LVLH Rendezvous
# =============================================================================

func hypergeometric2F1b[T: SomeFloat](x: T): T {.inline.} =
  var res = T(1)
  var term = T(1)
  let eps = when T is float32: T(1e-7) else: T(1e-15)
  for i in 0 .. 18:
    let fi = T(i)
    term = term * (T(3) + fi) * (T(1) + fi) / ((T(2.5) + fi) * (fi + T(1))) * x
    res += term
    if abs(term) <= eps * abs(res):
      break
  res

func izzoTof[T: SomeFloat](x, lam: T; m: int): T =
  let omx2 = T(1) - x * x
  let y = sqrt(max(T(0), T(1) - lam * lam * omx2))
  if m == 0 and abs(x - T(1)) < T(0.01):
    let eta = y - lam * x
    let s1 = T(0.5) * (T(1) - lam - x * eta)
    let q = T(4.0 / 3.0) * hypergeometric2F1b(s1)
    return T(0.5) * (eta * eta * eta * q + T(4) * lam * eta)
  if x < T(1):
    let cosPsi = clamp(x * y + lam * omx2, T(-1), T(1))
    let psi = arccos(cosPsi)
    return ((psi + T(m) * T(PI)) / sqrt(max(T(1e-30), omx2)) - x + lam * y) / omx2
  else:
    let coshPsi = max(T(1), x * y + lam * omx2)
    let psi = arccosh(coshPsi)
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

func izzoHouseholder[T: SomeFloat](
    xInit, tTarget, lam: T; m: int
): tuple[x: T, iters: int, ok: bool] =
  var x = xInit
  let tol = when T is float32: T(1e-5) else: T(1e-12)
  var iters = 0
  for it in 1 .. 25:
    iters = it
    let tVal = izzoTof(x, lam, m)
    let err = tVal - tTarget
    if abs(err) <= tol * max(T(1), abs(tTarget)):
      return (x, iters, true)
    var delta: T
    if abs(T(1) - x * x) < T(1e-7):
      let dx = T(1e-4)
      let t1 = izzoTof(x + dx, lam, m)
      let slope = (t1 - tVal) / dx
      if abs(slope) < T(1e-30):
        break
      delta = err / slope
    else:
      let (dt, d2t, d3t) = izzoDerivs(x, tVal, lam)
      let dt2 = dt * dt
      let num = dt2 - T(0.5) * err * d2t
      let den = dt * (dt2 - err * d2t) + (T(1.0 / 6.0) * d3t * err * err)
      if abs(den) < T(1e-30):
        break
      delta = err * num / den
    var xNew = x - delta
    if xNew <= T(-1):
      xNew = T(0.5) * (x - T(1))
    if m > 0 and xNew >= T(1):
      xNew = T(0.5) * (x + T(1))
    x = xNew
    if abs(delta) <= tol * max(T(1), abs(x)):
      return (x, iters, true)
  let finalTol = when T is float32: T(1e-3) else: T(1e-9)
  (x, iters, abs(izzoTof(x, lam, m) - tTarget) <= finalTol * max(T(1), abs(tTarget)))

func reconstructLambertVel[T: SomeFloat](
    r1, r2: OrbVec3[T]; mu, s, c, lam, x: T; ih: OrbVec3[T]; iters: int
): LambertResult[T] =
  let r1Mag = orbNorm(r1)
  let r2Mag = orbNorm(r2)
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
  let it1 = orbCross(ih, ir1)
  let it2 = orbCross(ih, ir2)
  LambertResult[T](
    v1: ir1 * vr1 + it1 * vt1,
    v2: ir2 * vr2 + it2 * vt2,
    iters: iters,
    valid: true
  )

func solveLambertIzzo*[T: SomeFloat](
    r1, r2: OrbVec3[T]; tof, mu: T;
    prograde = true; multiRev = 0; leftBranch = true
): LambertResult[T] =
  ## Izzo (2015) Householder-3 Lambert solver supporting single-rev (M = 0),
  ## multi-rev (M >= 1, left/right branch), hyperbolic transfers, and exact 180-deg geometry.
  if tof <= T(0) or mu <= T(0) or multiRev < 0:
    return LambertResult[T](valid: false)
  let r1Mag = orbNorm(r1)
  let r2Mag = orbNorm(r2)
  if r1Mag <= T(0) or r2Mag <= T(0):
    return LambertResult[T](valid: false)
  let cVec = r2 - r1
  let c = orbNorm(cVec)
  if c <= T(1e-12) * (r1Mag + r2Mag):
    return LambertResult[T](valid: false)
  let s = T(0.5) * (r1Mag + r2Mag + c)
  var lam = sqrt(max(T(0), T(1) - c / s))

  let hRaw = orbCross(r1, r2)
  let hNorm = orbNorm(hRaw)
  var ih: OrbVec3[T]
  if hNorm > T(1e-10) * r1Mag * r2Mag:
    ih = hRaw * (T(1) / hNorm)
    if (prograde and ih.z < T(0)) or (not prograde and ih.z > T(0)):
      lam = -lam
      ih = -ih
  else:
    let ir1 = r1 * (T(1) / r1Mag)
    let refAxis = if abs(ir1.z) < T(0.9): orbVec3(T(0), T(0), T(1))
                  else: orbVec3(T(1), T(0), T(0))
    let hOrth = orbCross(ir1, refAxis)
    let hOrthMag = orbNorm(hOrth)
    ih = hOrth * (T(1) / max(hOrthMag, T(1e-30)))
    if not prograde:
      ih = -ih
    lam = T(0)

  let tTarget = sqrt(T(2) * mu / (s * s * s)) * tof

  if multiRev == 0:
    let t0 = arccos(clamp(lam, T(-1), T(1))) + lam * sqrt(max(T(0), T(1) - lam * lam))
    let t1 = T(2.0 / 3.0) * (T(1) - lam * lam * lam)
    var x0: T
    if tTarget >= t0:
      x0 = pow(t0 / tTarget, T(2.0 / 3.0)) - T(1)
    elif tTarget < t1:
      x0 = T(2.5) * t1 * (t1 - tTarget) /
           (tTarget * (T(1) - lam * lam * lam * lam * lam)) + T(1)
    else:
      x0 = pow(t0 / tTarget, ln(T(2)) / ln(t1 / t0)) - T(1)
    let (xSol, iters, ok) = izzoHouseholder(x0, tTarget, lam, 0)
    if not ok:
      return LambertResult[T](valid: false)
    return reconstructLambertVel(r1, r2, mu, s, c, lam, xSol, ih, iters)
  else:
    # Multi-rev M >= 1: locate T_min(M) via Halley on dT/dx = 0
    var xMin = T(0)
    let tol = when T is float32: T(1e-5) else: T(1e-12)
    for _ in 1 .. 25:
      let tVal = izzoTof(xMin, lam, multiRev)
      let (dt, d2t, d3t) = izzoDerivs(xMin, tVal, lam)
      if abs(dt) <= tol:
        break
      let den = d2t * d2t - T(0.5) * dt * d3t
      if abs(den) < T(1e-30):
        break
      let dx = dt * d2t / den
      xMin = clamp(xMin - dx, T(-0.9999), T(0.9999))
      if abs(dx) <= tol:
        break
    let tMin = izzoTof(xMin, lam, multiRev)
    if tTarget < tMin:
      return LambertResult[T](valid: false)

    let mPi = T(multiRev) * T(PI)
    let rightBranch = not leftBranch
    var x0: T
    if rightBranch:
      let tmp = pow((T(8) * tTarget) / mPi, T(2.0 / 3.0))
      x0 = (tmp - T(1)) / (tmp + T(1))
      if x0 <= xMin or x0 >= T(1):
        x0 = T(0.5) * (xMin + T(1))
    else:
      let tmp = pow((mPi + T(PI)) / (T(8) * tTarget), T(2.0 / 3.0))
      x0 = (tmp - T(1)) / (tmp + T(1))
      if x0 >= xMin or x0 <= T(-1):
        x0 = T(0.5) * (xMin - T(1))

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
        ok = true
        break
      let (dt, d2t, d3t) = izzoDerivs(x, tVal, lam)
      let dt2 = dt * dt
      let num = dt2 - T(0.5) * err * d2t
      let den = dt * (dt2 - err * d2t) + (T(1.0 / 6.0) * d3t * err * err)
      if abs(den) < T(1e-30):
        break
      var xNew = x - err * num / den
      if xNew <= loB:
        xNew = T(0.5) * (x + loB)
      if xNew >= hiB:
        xNew = T(0.5) * (x + hiB)
      let dx = abs(xNew - x)
      x = xNew
      if dx <= tol * max(T(1), abs(x)):
        ok = true
        break
    if not ok:
      return LambertResult[T](valid: false)
    return reconstructLambertVel(r1, r2, mu, s, c, lam, x, ih, iters)

func propagateClohessyWiltshire*[T: SomeFloat](
    r0, v0: OrbVec3[T]; n, t: T
): tuple[r, v: OrbVec3[T]] =
  ## Exact Clohessy-Wiltshire (Hill) LVLH linear relative motion propagator.
  ## Frame: x = radial outward, y = along-track, z = cross-track.
  if n <= T(0) or t == T(0):
    return (r0, v0)
  let tau = n * t
  let c = cos(tau)
  let s = sin(tau)
  let invN = T(1) / n
  let omc = T(1) - c

  let rx = (T(4) - T(3) * c) * r0.x + (s * invN) * v0.x + (T(2) * omc * invN) * v0.y
  let ry = T(6) * (s - tau) * r0.x + r0.y - (T(2) * omc * invN) * v0.x +
           ((T(4) * s - T(3) * tau) * invN) * v0.y
  let rz = c * r0.z + (s * invN) * v0.z

  let vx = (T(3) * n * s) * r0.x + c * v0.x + (T(2) * s) * v0.y
  let vy = (-T(6) * n * omc) * r0.x - (T(2) * s) * v0.x + (T(4) * c - T(3)) * v0.y
  let vz = (-n * s) * r0.z + c * v0.z

  (r: orbVec3(rx, ry, rz), v: orbVec3(vx, vy, vz))

func solveClohessyWiltshireRendezvous*[T: SomeFloat](
    r0, v0: OrbVec3[T]; n, tof: T
): CWRendezvousResult[T] =
  ## Closed-form 2-impulse Clohessy-Wiltshire LVLH rendezvous to the origin (r=0, v=0).
  if n <= T(0) or tof <= T(0):
    return CWRendezvousResult[T](valid: false)
  let tau = n * tof
  let c = cos(tau)
  let s = sin(tau)
  let omc = T(1) - c

  # Dimensionless Phi_rv XY determinant: s * (4*s - 3*tau) + 4*(1 - c)^2
  let a11 = s
  let a12 = T(2) * omc
  let a21 = -T(2) * omc
  let a22 = T(4) * s - T(3) * tau
  let detXY = a11 * a22 - a12 * a21

  let singTol = when T is float32: T(1e-5) else: T(1e-12)
  if abs(detXY) < singTol or abs(s) < singTol:
    return CWRendezvousResult[T](valid: false)

  # rhs = -Phi_rr * r0
  let bx = -(T(4) - T(3) * c) * r0.x
  let by = -(T(6) * (s - tau) * r0.x + r0.y)
  let bz = -c * r0.z

  # (1/n) * A * v0Plus = b  =>  v0Plus = n * A^{-1} * b
  let invDet = n / detXY
  let v0PlusX = invDet * (a22 * bx - a12 * by)
  let v0PlusY = invDet * (-a21 * bx + a11 * by)
  let v0PlusZ = (n / s) * bz
  let v0Plus = orbVec3(v0PlusX, v0PlusY, v0PlusZ)

  let dv1 = v0Plus - v0
  let (_, vfMinus) = propagateClohessyWiltshire(r0, v0Plus, n, tof)
  let dv2 = -vfMinus
  CWRendezvousResult[T](dv1: dv1, dv2: dv2, valid: true)

# =============================================================================
# 4. Symplectic N-Body Integrators (Zero Steady-State Allocations)
# =============================================================================

proc ensureNBodyWorkspace*[T: SomeFloat](ws: var NBodyWorkspace[T]; n: int) =
  if ws.rJac.len < n:
    ws.rJac.setLen(n)
    ws.vJac.setLen(n)
    ws.aCart.setLen(n)
    ws.aJac.setLen(n)
    ws.eta.setLen(n)

proc computeDirectGravityAccel*[T: SomeFloat](
    pos: openArray[OrbVec3[T]]; mass: openArray[T];
    gConst, eps: T; acc: var seq[OrbVec3[T]]
) =
  ## Direct O(N^2) pairwise Plummer-softened Newtonian gravity into pre-allocated acc.
  let n = pos.len
  if acc.len != n:
    acc.setLen(n)
  for i in 0 ..< n:
    acc[i] = orbZero[T]()
  let epsSq = eps * eps
  for i in 0 ..< n:
    for j in i + 1 ..< n:
      let d = pos[j] - pos[i]
      let r2 = orbNormSq(d) + epsSq
      let invR3 = gConst / (r2 * sqrt(r2))
      acc[i] = acc[i] + d * (mass[j] * invR3)
      acc[j] = acc[j] - d * (mass[i] * invR3)

func totalNBodyEnergyAndL*[T: SomeFloat](
    pos, vel: openArray[OrbVec3[T]]; mass: openArray[T]; gConst, eps: T
): tuple[energy: T, angMom: OrbVec3[T], linMom: OrbVec3[T]] =
  ## Total mechanical energy, angular momentum L, and linear momentum P.
  var ke = T(0)
  var pe = T(0)
  var lTot = orbZero[T]()
  var pTot = orbZero[T]()
  let n = pos.len
  let epsSq = eps * eps
  for i in 0 ..< n:
    ke += T(0.5) * mass[i] * orbNormSq(vel[i])
    lTot = lTot + orbCross(pos[i], vel[i]) * mass[i]
    pTot = pTot + vel[i] * mass[i]
    for j in i + 1 ..< n:
      let d = pos[j] - pos[i]
      pe -= gConst * mass[i] * mass[j] / sqrt(orbNormSq(d) + epsSq)
  (energy: ke + pe, angMom: lTot, linMom: pTot)

proc stepVerletNBody*[T: SomeFloat](
    pos, vel: var seq[OrbVec3[T]]; mass: openArray[T];
    gConst, eps, dt: T; ws: var NBodyWorkspace[T]
) =
  ## 2nd-order symplectic Velocity Verlet N-body step.
  let n = pos.len
  if n == 0:
    return
  ensureNBodyWorkspace(ws, n)
  computeDirectGravityAccel(pos, mass, gConst, eps, ws.aCart)
  let halfDt = T(0.5) * dt
  for i in 0 ..< n:
    vel[i] = vel[i] + ws.aCart[i] * halfDt
    pos[i] = pos[i] + vel[i] * dt
  computeDirectGravityAccel(pos, mass, gConst, eps, ws.aCart)
  for i in 0 ..< n:
    vel[i] = vel[i] + ws.aCart[i] * halfDt

proc stepYoshida4NBody*[T: SomeFloat](
    pos, vel: var seq[OrbVec3[T]]; mass: openArray[T];
    gConst, eps, dt: T; ws: var NBodyWorkspace[T]
) =
  ## 4th-order symplectic Yoshida N-body step.
  const
    cbrt2 = 1.2599210498948731647672
    w1 = 1.0 / (2.0 - cbrt2)
    w0 = -cbrt2 * w1
    c1 = 0.5 * w1
    c2 = 0.5 * (w0 + w1)
    d1 = w1
    d2 = w0
  let n = pos.len
  if n == 0:
    return
  ensureNBodyWorkspace(ws, n)
  template drift(dtSub: T) =
    for i in 0 ..< n:
      pos[i] = pos[i] + vel[i] * dtSub
  template kick(dtSub: T) =
    computeDirectGravityAccel(pos, mass, gConst, eps, ws.aCart)
    for i in 0 ..< n:
      vel[i] = vel[i] + ws.aCart[i] * dtSub
  drift(T(c1) * dt); kick(T(d1) * dt)
  drift(T(c2) * dt); kick(T(d2) * dt)
  drift(T(c2) * dt); kick(T(d1) * dt)
  drift(T(c1) * dt)

proc cartToJacobi[T: SomeFloat](
    pos, vel: openArray[OrbVec3[T]]; mass: openArray[T]; ws: var NBodyWorkspace[T]
) =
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

proc jacobiToCart[T: SomeFloat](
    mass: openArray[T]; ws: NBodyWorkspace[T]; pos, vel: var seq[OrbVec3[T]]
) =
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

proc stepWisdomHolman*[T: SomeFloat](
    pos, vel: var seq[OrbVec3[T]]; mass: openArray[T];
    gConst, dt: T; ws: var NBodyWorkspace[T]
) =
  ## Wisdom-Holman (WHFast) symplectic Jacobi DKD step using universal Kepler drifts.
  let n = pos.len
  if n == 0:
    return
  if n == 1:
    pos[0] = pos[0] + vel[0] * dt
    return
  ensureNBodyWorkspace(ws, n)
  cartToJacobi(pos, vel, mass, ws)

  let halfDt = T(0.5) * dt
  # 1. Half Kepler drift
  ws.rJac[0] = ws.rJac[0] + ws.vJac[0] * halfDt
  for i in 1 ..< n:
    let kr = keplerPropagate(ws.rJac[i], ws.vJac[i], gConst * ws.eta[i], halfDt)
    ws.rJac[i] = kr.r
    ws.vJac[i] = kr.v

  # 2. Interaction kick
  jacobiToCart(mass, ws, pos, vel)
  computeDirectGravityAccel(pos, mass, gConst, T(0), ws.aCart)
  var aCom = ws.aCart[0] * mass[0]
  for i in 1 ..< n:
    let invEtaPrev = T(1) / ws.eta[i - 1]
    let rj = ws.rJac[i]
    let rjMag = orbNorm(rj)
    let aKep = rj * (-(gConst * ws.eta[i]) / (rjMag * rjMag * rjMag))
    let aInt = ws.aCart[i] - aCom * invEtaPrev - aKep
    ws.vJac[i] = ws.vJac[i] + aInt * dt
    aCom = aCom + ws.aCart[i] * mass[i]

  # 3. Second half Kepler drift
  ws.rJac[0] = ws.rJac[0] + ws.vJac[0] * halfDt
  for i in 1 ..< n:
    let kr = keplerPropagate(ws.rJac[i], ws.vJac[i], gConst * ws.eta[i], halfDt)
    ws.rJac[i] = kr.r
    ws.vJac[i] = kr.v

  jacobiToCart(mass, ws, pos, vel)

# =============================================================================
# 5. 3D Barnes-Hut Octree with Traceless Quadrupole (Zero Steady-State Allocs)
# =============================================================================

func initBarnesHutTree*[T: SomeFloat](
    maxLeafBodies = 16'i32; maxDepth = 28'i32
): BarnesHutTree[T] =
  BarnesHutTree[T](
    nodes: @[],
    nextBody: @[],
    order: @[],
    maxLeafBodies: if maxLeafBodies > 0'i32: maxLeafBodies else: 16'i32,
    maxDepth: if maxDepth > 0'i32: maxDepth else: 28'i32
  )

proc allocOctNode[T: SomeFloat](
    tree: var BarnesHutTree[T]; center: OrbVec3[T]; halfSize: T
): int32 {.inline.} =
  result = int32(tree.nodes.len)
  tree.nodes.add(OctNode[T](
    center: center,
    halfSize: halfSize,
    children: [-1'i32, -1, -1, -1, -1, -1, -1, -1],
    firstBody: -1'i32,
    bodyCount: 0'i32,
    isLeaf: true
  ))

func octantOf[T: SomeFloat](center, p: OrbVec3[T]): int {.inline.} =
  var oct = 0
  if p.x >= center.x: oct = oct or 1
  if p.y >= center.y: oct = oct or 2
  if p.z >= center.z: oct = oct or 4
  oct

func childCenter[T: SomeFloat](center: OrbVec3[T]; halfSize: T; oct: int): OrbVec3[T] {.inline.} =
  let q = T(0.5) * halfSize
  orbVec3(
    center.x + (if (oct and 1) != 0: q else: -q),
    center.y + (if (oct and 2) != 0: q else: -q),
    center.z + (if (oct and 4) != 0: q else: -q)
  )

proc buildBarnesHut*[T: SomeFloat](
    tree: var BarnesHutTree[T]; pos: openArray[OrbVec3[T]]; mass: openArray[T]
) =
  ## Builds a bucketed 3D Barnes-Hut octree with bottom-up traceless quadrupole moments.
  let n = pos.len
  let leafCap = if tree.maxLeafBodies > 0'i32: tree.maxLeafBodies else: 16'i32
  let depthCap = if tree.maxDepth > 0'i32: int(tree.maxDepth) else: 28
  tree.nodes.setLen(0)
  if tree.nextBody.len < n:
    tree.nextBody.setLen(n)
  for i in 0 ..< n:
    tree.nextBody[i] = -1'i32
  if n == 0:
    return

  var bMin = pos[0]
  var bMax = pos[0]
  for i in 1 ..< n:
    bMin = orbVec3(min(bMin.x, pos[i].x), min(bMin.y, pos[i].y), min(bMin.z, pos[i].z))
    bMax = orbVec3(max(bMax.x, pos[i].x), max(bMax.y, pos[i].y), max(bMax.z, pos[i].z))
  let cRoot = (bMin + bMax) * T(0.5)
  let ext = bMax - bMin
  let halfRoot = max(max(ext.x, ext.y), max(ext.z, T(1e-6))) * T(0.501)
  discard tree.allocOctNode(cRoot, halfRoot)

  for bi in 0 ..< n:
    var curr = 0'i32
    var depth = 0
    while true:
      if tree.nodes[curr].isLeaf:
        if tree.nodes[curr].bodyCount < leafCap or depth >= depthCap:
          tree.nextBody[bi] = tree.nodes[curr].firstBody
          tree.nodes[curr].firstBody = int32(bi)
          inc tree.nodes[curr].bodyCount
          break
        else:
          var existing = tree.nodes[curr].firstBody
          tree.nodes[curr].firstBody = -1'i32
          tree.nodes[curr].bodyCount = 0'i32
          tree.nodes[curr].isLeaf = false
          while existing >= 0:
            let nxt = tree.nextBody[existing]
            let octEx = octantOf(tree.nodes[curr].center, pos[existing])
            var ch = tree.nodes[curr].children[octEx]
            if ch < 0:
              let cc = childCenter(tree.nodes[curr].center, tree.nodes[curr].halfSize, octEx)
              ch = tree.allocOctNode(cc, tree.nodes[curr].halfSize * T(0.5))
              tree.nodes[curr].children[octEx] = ch
            tree.nextBody[existing] = tree.nodes[ch].firstBody
            tree.nodes[ch].firstBody = existing
            inc tree.nodes[ch].bodyCount
            existing = nxt
      let oct = octantOf(tree.nodes[curr].center, pos[bi])
      var ch = tree.nodes[curr].children[oct]
      if ch < 0:
        let cc = childCenter(tree.nodes[curr].center, tree.nodes[curr].halfSize, oct)
        ch = tree.allocOctNode(cc, tree.nodes[curr].halfSize * T(0.5))
        tree.nodes[curr].children[oct] = ch
      curr = ch
      inc depth

  # Iterative BFS to obtain reverse-topological order for bottom-up multipoles
  tree.order.setLen(0)
  tree.order.add(0'i32)
  var head = 0
  while head < tree.order.len:
    let nid = tree.order[head]
    inc head
    if not tree.nodes[nid].isLeaf:
      for oct in 0 .. 7:
        let ch = tree.nodes[nid].children[oct]
        if ch >= 0:
          tree.order.add(ch)

  for k in countdown(tree.order.len - 1, 0):
    let nid = tree.order[k]
    if tree.nodes[nid].isLeaf:
      var mTot = T(0)
      var mPos = orbZero[T]()
      var b = tree.nodes[nid].firstBody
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
        b = tree.nodes[nid].firstBody
        while b >= 0:
          let dr = pos[b] - com
          let r2 = orbNormSq(dr)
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
      var mTot = T(0)
      var mPos = orbZero[T]()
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
            let r2 = orbNormSq(dr)
            qxx += tree.nodes[ch].qxx + mc * (T(3) * dr.x * dr.x - r2)
            qyy += tree.nodes[ch].qyy + mc * (T(3) * dr.y * dr.y - r2)
            qzz += tree.nodes[ch].qzz + mc * (T(3) * dr.z * dr.z - r2)
            qxy += tree.nodes[ch].qxy + mc * (T(3) * dr.x * dr.y)
            qxz += tree.nodes[ch].qxz + mc * (T(3) * dr.x * dr.z)
            qyz += tree.nodes[ch].qyz + mc * (T(3) * dr.y * dr.z)
        tree.nodes[nid].qxx = qxx; tree.nodes[nid].qyy = qyy; tree.nodes[nid].qzz = qzz
        tree.nodes[nid].qxy = qxy; tree.nodes[nid].qxz = qxz; tree.nodes[nid].qyz = qyz

proc evalBarnesHutAccel*[T: SomeFloat](
    tree: BarnesHutTree[T]; pos: openArray[OrbVec3[T]]; mass: openArray[T];
    gConst, theta, eps: T; useQuadrupole: bool; acc: var seq[OrbVec3[T]]
) =
  ## Evaluates Barnes-Hut gravitational acceleration for all bodies into acc (zero alloc).
  let n = pos.len
  if acc.len != n:
    acc.setLen(n)
  if tree.nodes.len == 0:
    for i in 0 ..< n:
      acc[i] = orbZero[T]()
    return

  let theta2 = theta * theta
  let epsSq = eps * eps
  var stack: array[256, int32]

  for targetIdx in 0 ..< n:
    let p = pos[targetIdx]
    var a = orbZero[T]()
    var sp = 1
    stack[0] = 0'i32
    while sp > 0:
      dec sp
      let nid = stack[sp]
      if tree.nodes[nid].mass <= T(0):
        continue
      if tree.nodes[nid].isLeaf:
        var b = tree.nodes[nid].firstBody
        while b >= 0:
          if int(b) != targetIdx:
            let d = pos[b] - p
            let r2 = orbNormSq(d) + epsSq
            let invR3 = gConst / (r2 * sqrt(r2))
            a = a + d * (mass[b] * invR3)
          b = tree.nextBody[b]
      else:
        let d = p - tree.nodes[nid].com
        let distSq = orbNormSq(d)
        let size = T(2) * tree.nodes[nid].halfSize
        if size * size < theta2 * distSq:
          let r2 = distSq + epsSq
          let r = sqrt(r2)
          let invR2 = T(1) / r2
          let invR3 = invR2 / r
          a = a - d * (gConst * tree.nodes[nid].mass * invR3)
          if useQuadrupole:
            let qd = orbVec3(
              tree.nodes[nid].qxx * d.x + tree.nodes[nid].qxy * d.y + tree.nodes[nid].qxz * d.z,
              tree.nodes[nid].qxy * d.x + tree.nodes[nid].qyy * d.y + tree.nodes[nid].qyz * d.z,
              tree.nodes[nid].qxz * d.x + tree.nodes[nid].qyz * d.y + tree.nodes[nid].qzz * d.z
            )
            let dQd = orbDot(d, qd)
            let invR5 = invR3 * invR2
            let invR7 = invR5 * invR2
            a = a + qd * (gConst * invR5) - d * (T(2.5) * gConst * dQd * invR7)
        else:
          for oct in countdown(7, 0):
            let ch = tree.nodes[nid].children[oct]
            if ch >= 0 and sp < 256:
              stack[sp] = ch
              inc sp
    acc[targetIdx] = a

# =============================================================================
# 6. Spacecraft Perturbations & Propulsion
# =============================================================================

func zonalPotential*[T: SomeFloat](
    r: OrbVec3[T]; mu, rEq, j2, j3, j4: T
): T {.inline.} =
  ## Gravitational potential U(r) with zonal harmonics J2, J3, J4 about local +Z pole.
  let r2 = orbNormSq(r)
  let rMag = sqrt(r2)
  if rMag <= T(1e-12):
    return T(0)
  let invR = T(1) / rMag
  let s = r.z * invR
  let s2 = s * s
  let reOverR = rEq * invR
  let re2 = reOverR * reOverR

  var sum = T(0)
  if j2 != T(0):
    let p2 = T(0.5) * (T(3) * s2 - T(1))
    sum += j2 * re2 * p2
  if j3 != T(0):
    let re3 = re2 * reOverR
    let p3 = T(0.5) * (T(5) * s2 * s - T(3) * s)
    sum += j3 * re3 * p3
  if j4 != T(0):
    let re4 = re2 * re2
    let p4 = T(0.125) * (T(35) * s2 * s2 - T(30) * s2 + T(3))
    sum += j4 * re4 * p4

  -(mu * invR) * (T(1) - sum)

func zonalGravityAccel*[T: SomeFloat](
    r: OrbVec3[T]; mu, rEq, j2, j3, j4: T
): OrbVec3[T] {.inline.} =
  ## Exact conservative gravitational acceleration a = -grad U with J2, J3, J4 about local +Z pole.
  let r2 = orbNormSq(r)
  let rMag = sqrt(r2)
  if rMag <= T(1e-12):
    return orbZero[T]()
  let invR = T(1) / rMag
  let invR3 = invR / r2
  let s = r.z * invR
  let s2 = s * s
  let reOverR = rEq * invR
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

  let scale = mu * invR3
  orbVec3(
    r.x * cRad * scale,
    r.y * cRad * scale,
    (r.z * cRad - cPole * rMag) * scale
  )

func gravityGradientTorqueBody*[T: SomeFloat](
    rBody, diagInertia: OrbVec3[T]; mu: T
): OrbVec3[T] {.inline.} =
  ## Body-frame gravity-gradient torque: (3 * mu / r^5) * r_b x (I_body * r_b).
  ## Locked/zero principal inertia components produce zero torque contribution without NaNs.
  let r2 = orbNormSq(rBody)
  let rMag = sqrt(r2)
  if rMag <= T(1e-12):
    return orbZero[T]()
  let iR = orbVec3(
    diagInertia.x * rBody.x,
    diagInertia.y * rBody.y,
    diagInertia.z * rBody.z
  )
  let r5 = r2 * r2 * rMag
  orbCross(rBody, iR) * (T(3) * mu / r5)

func coRotatingAtmoDragAccel*[T: SomeFloat](
    rRel, vRel, omegaPlanet: OrbVec3[T];
    rRef, rho0, scaleHeight, ballisticCdAOverM: T
): OrbVec3[T] {.inline.} =
  ## Co-rotating exponential atmospheric drag acceleration.
  if rho0 <= T(0) or scaleHeight <= T(0) or ballisticCdAOverM <= T(0):
    return orbZero[T]()
  let rMag = orbNorm(rRel)
  let alt = rMag - rRef
  let expo = -alt / scaleHeight
  if expo < T(-80):
    return orbZero[T]()
  let rho = rho0 * exp(min(expo, T(20)))
  let vAtm = orbCross(omegaPlanet, rRel)
  let vAir = vRel - vAtm
  let vMag = orbNorm(vAir)
  if vMag <= T(1e-15):
    return orbZero[T]()
  vAir * (T(-0.5) * rho * ballisticCdAOverM * vMag)

func tsiolkovskySubstep*[T: SomeFloat](
    dryMass, propRem, mdot, exhaustVel, dt: T
): tuple[dvMag, newPropRem, newMass: T] {.inline.} =
  ## Exact variable-mass Tsiolkovsky finite-burn substep.
  ## Computes newMass = dryMass + newPropRem directly to avoid float32 cumulative subtraction drift.
  let mOld = dryMass + propRem
  if propRem <= T(0) or mdot <= T(0) or exhaustVel <= T(0) or dt <= T(0) or mOld <= T(0):
    return (dvMag: T(0), newPropRem: max(T(0), propRem), newMass: dryMass + max(T(0), propRem))
  let dm = min(propRem, mdot * dt)
  let newProp = max(T(0), propRem - dm)
  let newMass = dryMass + newProp
  let dvMag = if newMass > T(0) and mOld > newMass: exhaustVel * ln(mOld / newMass) else: T(0)
  (dvMag: dvMag, newPropRem: newProp, newMass: newMass)
