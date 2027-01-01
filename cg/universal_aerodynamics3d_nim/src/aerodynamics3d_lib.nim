## Pure-Nim, zero-dependency generic 3D aerodynamics and rotorcraft BEMT library.
##
## Generic over `T: SomeFloat` (`float32` and `float64`), zero heap allocation in all
## evaluation kernels, deterministic fixed-iteration inflow bisection.

import std/math

type
  IsaState*[T: SomeFloat] = object
    temperature*, pressure*, density*, speedOfSound*, dynViscosity*: T

  AirfoilPolar*[T: SomeFloat] = object
    clAlpha*, alphaZero*, alphaStall*, cd0*, cm0*, aspectRatio*, oswaldE*: T

  WagnerState*[T: SomeFloat] = object
    y1*, y2*: T

  RotorSpec*[T: SomeFloat] = object
    numBlades*: int
    radius*, rHub*, chord*, theta0*, twist*: T
    polar*: AirfoilPolar[T]
    nRadial*, nAzimuth*: int

  RotorHubLoads*[T: SomeFloat] = object
    thrust*, torque*, hForce*, yForce*, rollMoment*, pitchMoment*, vi*: T
    inflowEvals*: int
    reversedSamples*: int
    bracketed*: bool

func wrapAnglePi[T: SomeFloat](angle: T): T {.inline.} =
  ## Wraps angle into (-PI, PI] in O(1) without loops.
  let twoPi = T(2.0 * PI)
  var a = angle - twoPi * floor((angle + T(PI)) / twoPi)
  if a <= -T(PI):
    a += twoPi
  a

func sutherlandViscosity*[T: SomeFloat](tempK: T): T =
  ## Dynamic viscosity of air [Pa*s] via Sutherland's law.
  let t = max(tempK, T(1.0))
  T(1.458e-6) * t * sqrt(t) / (t + T(110.4))

const
  IsaMinAltitudeM* = -1000.0
  IsaMaxAltitudeM* = 32000.0

func evalIsa1976*[T: SomeFloat](altitudeM: T): IsaState[T] =
  ## U.S. Standard Atmosphere 1976, first three layers. Input is
  ## geopotential altitude in metres, clamped to [-1000, 32000].
  ## https://www.pdas.com/atmosdef.html
  let hc = clamp(altitudeM, T(IsaMinAltitudeM), T(IsaMaxAltitudeM))
  const
    t0 = 288.15
    lapse = 0.0065
    p0 = 101325.0
    g0 = 9.80665
    rAir = 287.05287
    gammaAir = 1.4
    tropExp = g0 / (rAir * lapse)
    stratScale = g0 / (rAir * 216.65)
    warming = 0.001  # K/m, 20 to 32 km
    stratExp = -g0 / (rAir * warming)
  var temp, pres: T
  if hc <= T(11000.0):
    temp = T(t0) - T(lapse) * hc
    pres = T(p0) * pow(temp / T(t0), T(tropExp))
  else:
    temp = T(216.65)
    let p11 = T(p0) * pow(temp / T(t0), T(tropExp))
    let isothermalTop = min(hc, T(20000.0))
    pres = p11 * exp(-T(stratScale) * (isothermalTop - T(11000.0)))
    if hc > T(20000.0):
      # Start at the computed 20 km pressure to keep the layers continuous.
      temp = T(216.65) + T(warming) * (hc - T(20000.0))
      pres *= pow(temp / T(216.65), T(stratExp))
  let dens = pres / (T(rAir) * temp)
  let sos = sqrt(T(gammaAir * rAir) * temp)
  let mu = sutherlandViscosity(temp)
  IsaState[T](
    temperature: temp,
    pressure: pres,
    density: dens,
    speedOfSound: sos,
    dynViscosity: mu,
  )

func finiteWingLiftSlope*[T: SomeFloat](clAlpha2D, aspectRatio, oswaldE: T): T =
  ## Prandtl finite-wing lift-curve slope: a = a0 / (1 + a0 / (pi * e * AR)).
  let ar = max(aspectRatio, T(1.0))
  let e = max(oswaldE, T(1e-6))
  clAlpha2D / (T(1.0) + clAlpha2D / (T(PI) * e * ar))

func evalAirfoil360*[T: SomeFloat](p: AirfoilPolar[T]; alphaRad: T): tuple[cl, cd, cm: T] =
  ## C0-continuous 360-degree airfoil polar:
  ## - Thin-airfoil attached branch with Prandtl finite-wing lift slope
  ## - Viterna-Corrigan (1982) post-stall branch
  ## - Mirrored reversed flow for |alpha| > pi/2
  ## - Quarter-chord pitching moment
  let a = wrapAnglePi(alphaRad - p.alphaZero)
  let signA = if a < T(0.0): T(-1.0) else: T(1.0)
  var absA = abs(a)
  var reversed = false
  if absA > T(0.5 * PI):
    absA = T(PI) - absA
    reversed = true
  let ar = max(p.aspectRatio, T(1.0))
  let e = max(p.oswaldE, T(1e-6))
  let cdMax = T(1.11) + T(0.018) * min(ar, T(50.0))
  let clAlpha3D = finiteWingLiftSlope(p.clAlpha, ar, e)
  let alphaS = clamp(p.alphaStall, T(0.05), T(0.45 * PI))
  let clS = clAlpha3D * sin(alphaS)
  let cdS = p.cd0 + (clS * clS) / (T(PI) * e * ar)
  var clMag, cdVal: T
  if absA <= alphaS:
    clMag = clAlpha3D * sin(absA)
    cdVal = p.cd0 + (clMag * clMag) / (T(PI) * e * ar)
  else:
    let sinAs = sin(alphaS)
    let cosAs = cos(alphaS)
    let coeffA = (clS - cdMax * sinAs * cosAs) * sinAs / (cosAs * cosAs)
    let coeffB = (cdS - cdMax * sinAs * sinAs) / cosAs
    let sinA = sin(absA)
    let cosA = cos(absA)
    clMag = T(0.5) * cdMax * sin(T(2.0) * absA) + coeffA * (cosA * cosA) / max(sinA, T(1e-6))
    cdVal = cdMax * sinA * sinA + coeffB * cosA
  let clVal = if reversed: -signA * clMag else: signA * clMag
  let cn = clVal * cos(a) + cdVal * sin(a)
  let cmVal = p.cm0 - T(0.25) * sin(absA) * sin(absA) * cn
  (cl: clVal, cd: max(cdVal, p.cd0), cm: cmVal)

func wieselsbergerGroundFactor*[T: SomeFloat](heightOverSpan: T): T =
  ## Wieselsberger (1921) induced-drag ground-effect factor sigma in [0, 1).
  let x16 = T(16.0) * max(heightOverSpan, T(0.0))
  (x16 * x16) / (T(1.0) + x16 * x16)

func stripDrag*[T: SomeFloat](p: AirfoilPolar[T]; alphaRad, cl, cdPolar, sigmaGE: T): T =
  ## Full-polar strip drag with Wieselsberger ground effect applied only to attached induced drag.
  ## Far from ground (sigmaGE = 1), returns cdPolar identically across all angles of attack.
  let a = wrapAnglePi(alphaRad - p.alphaZero)
  let alphaS = clamp(p.alphaStall, T(0.05), T(0.45 * PI))
  if abs(a) <= alphaS:
    let ar = max(p.aspectRatio, T(1.0))
    let e = max(p.oswaldE, T(1e-6))
    let cdIndAttached = (cl * cl) / (T(PI) * e * ar)
    let sigma = clamp(sigmaGE, T(0.0), T(1.0))
    max(cdPolar - (T(1.0) - sigma) * cdIndAttached, p.cd0)
  else:
    max(cdPolar, p.cd0)

func initWagnerSteady*[T: SomeFloat](alpha0: T): WagnerState[T] =
  ## Initializes R. T. Jones two-pole Wagner lag states to steady equilibrium at alpha0.
  WagnerState[T](y1: T(0.165) * alpha0, y2: T(0.335) * alpha0)

func stepWagner*[T: SomeFloat](st: var WagnerState[T]; alpha34, ds: T): T =
  ## Exact exponential update of R. T. Jones (1940) two-pole Wagner indicial lift lag.
  ## ds = 2 * V * dt / chord (semi-chords travelled). Returns effective circulatory angle of attack.
  if ds > T(0.0):
    let e1 = exp(-T(0.0455) * ds)
    let e2 = exp(-T(0.300) * ds)
    st.y1 = e1 * st.y1 + T(0.165) * (T(1.0) - e1) * alpha34
    st.y2 = e2 * st.y2 + T(0.335) * (T(1.0) - e2) * alpha34
  T(0.5) * alpha34 + st.y1 + st.y2

func glauertResidual[T: SomeFloat](v, vz, vx: T): T {.inline.} =
  v * sqrt(vx * vx + (vz + v) * (vz + v)) - T(1.0)

func bisectGlauert[T: SomeFloat](vz, vx, lo0, hi0: T): T =
  var lo = lo0
  var hi = hi0
  let flo = glauertResidual(lo, vz, vx)
  let tol = T(4.0) * (when T is float32: T(1.2e-7) else: T(2.3e-16))
  for _ in 0 ..< 80:
    if (hi - lo) <= tol * max(T(1.0), abs(hi)):
      break
    let m = T(0.5) * (lo + hi)
    let fm = glauertResidual(m, vz, vx)
    if (fm < T(0.0)) == (flo < T(0.0)):
      lo = m
    else:
      hi = m
  T(0.5) * (lo + hi)

func momentumInflow[T: SomeFloat](vz, vx: T; workingSamples = 256; windmillSamples = 512): T =
  ## Physical Glauert momentum root (working state or windmill-brake state).
  if vz >= T(-2.0) or vx > T(0.7):
    var hi = T(2.0)
    for _ in 0 ..< 64:
      if glauertResidual(hi, vz, vx) >= T(0.0):
        break
      hi *= T(2.0)
    if vz < T(-1.5) and vx <= T(0.7):
      var prev = glauertResidual(T(0.0), vz, vx)
      for i in 1 .. workingSamples:
        let v = hi * T(i) / T(workingSamples)
        let cur = glauertResidual(v, vz, vx)
        if prev < T(0.0) and cur >= T(0.0):
          return bisectGlauert(vz, vx, hi * T(i - 1) / T(workingSamples), v)
        prev = cur
    return bisectGlauert(vz, vx, T(0.0), hi)
  else:
    let hi = T(2.0)
    var prev = glauertResidual(T(0.0), vz, vx)
    for i in 1 .. windmillSamples:
      let v = hi * T(i) / T(windmillSamples)
      let cur = glauertResidual(v, vz, vx)
      if prev < T(0.0) and cur >= T(0.0):
        return bisectGlauert(vz, vx, hi * T(i - 1) / T(windmillSamples), v)
      prev = cur
    return T(0.0)

func johnsonVrsBaseline[T: SomeFloat](vz, vx: T): T {.inline.} =
  ## Johnson (2005) NASA/TP-2005-213477 baseline VRS inflow model.
  let s5 = sqrt(T(5.0))
  let a = s5 / T(6.0)
  let b = (T(4.0) * s5 - T(3.0)) / T(6.0)
  vz * (a * vz * vz - b + T(0.598) * vx * vx) - vz

func inVrsRegion[T: SomeFloat](vz, vx: T): bool {.inline.} =
  vz < T(0.0) and (T(1.5) * vx * vx + (T(2.0) * vz + T(3.0)) * (T(2.0) * vz + T(3.0))) < T(1.0)

func diskInflowRatio*[T: SomeFloat](vzOverVh, vxOverVh: T): T =
  ## Normalized disk inflow v_i / v_h using Glauert momentum theory outside VRS
  ## and C1-repaired Johnson (2005) baseline inside the VRS envelope.
  let vxm = abs(vxOverVh)
  if inVrsRegion(vzOverVh, vxm):
    let base = johnsonVrsBaseline(vzOverVh, vxm)
    if vzOverVh >= T(-1.5):
      return max(base, T(0.0))
    let q = T(1.0) - T(1.5) * vxm * vxm
    if q <= T(0.0):
      return max(base, T(0.0))
    let d = sqrt(q)
    let vzLo = (T(-3.0) - d) / T(2.0)
    let jump = momentumInflow(vzLo, vxm) - johnsonVrsBaseline(vzLo, vxm)
    let s = clamp((T(-1.5) - vzOverVh) / max(T(-1.5) - vzLo, T(1e-6)), T(0.0), T(1.0))
    let w = s * s * (T(3.0) - T(2.0) * s)
    return max(base + jump * w, T(0.0))
  max(momentumInflow(vzOverVh, vxm), T(0.0))

func glauertAxialInflowRatio*[T: SomeFloat](vzOverVh: T): T =
  ## Closed-form axial Glauert inflow ratio for climb (vz >= 0) and windmill brake (vz <= -2).
  ## Falls back to diskInflowRatio in the vortex-ring-state band (-2 < vz < 0).
  if vzOverVh >= T(0.0):
    -T(0.5) * vzOverVh + sqrt(T(0.25) * vzOverVh * vzOverVh + T(1.0))
  elif vzOverVh <= T(-2.0):
    T(1.0) / (-T(0.5) * vzOverVh + sqrt(max(T(0.25) * vzOverVh * vzOverVh - T(1.0), T(0.0))))
  else:
    diskInflowRatio(vzOverVh, T(0.0))

func prandtlTipLoss*[T: SomeFloat](numBlades: int; rNorm, sinPhi: T): T =
  ## Prandtl blade-tip loss factor F in [1e-3, 1].
  let nb = max(numBlades, 1)
  let rn = clamp(rNorm, T(1e-6), T(1.0))
  let f = T(0.5) * T(nb) * (T(1.0) - rn) / max(rn * abs(sinPhi), T(1e-5))
  max(T(2.0 / PI) * arccos(clamp(exp(-min(f, T(40.0))), T(0.0), T(1.0))), T(1e-3))

func evalBladeElementLoads[T: SomeFloat](rs: RotorSpec[T]; omegaAbs, vxEdge, vzAxial, vi, rho: T;
    nRad, nPsi: int): RotorHubLoads[T] =
  var loads: RotorHubLoads[T]
  let dr = (rs.radius - rs.rHub) / T(nRad)
  let dPsi = T(2.0 * PI) / T(nPsi)
  let nbWeight = T(rs.numBlades) / T(nPsi)
  let up = vzAxial + vi
  for i in 0 ..< nRad:
    let r = rs.rHub + (T(i) + T(0.5)) * dr
    let rn = r / rs.radius
    let theta = rs.theta0 + rs.twist * rn
    for j in 0 ..< nPsi:
      let psi = (T(j) + T(0.5)) * dPsi
      let sPsi = sin(psi)
      let cPsi = cos(psi)
      let ut = omegaAbs * r + vxEdge * sPsi
      let u2 = ut * ut + up * up
      if u2 <= T(1e-12):
        continue
      let phi = arctan2(up, ut)
      let alpha = theta - phi
      if ut < T(0.0):
        inc loads.reversedSamples
      let pol = evalAirfoil360(rs.polar, alpha)
      let sPhi = sin(phi)
      let cPhi = cos(phi)
      let tipF = prandtlTipLoss(rs.numBlades, rn, sPhi)
      let q = T(0.5) * rho * u2 * rs.chord * dr
      let dL = q * pol.cl * tipF
      let dD = q * pol.cd
      let dT = dL * cPhi - dD * sPhi
      let dFt = dL * sPhi + dD * cPhi
      let px = -r * cPsi
      let py = r * sPsi
      loads.thrust += nbWeight * dT
      loads.torque += nbWeight * dFt * r
      loads.hForce += nbWeight * dFt * sPsi
      loads.yForce += nbWeight * dFt * cPsi
      loads.rollMoment += nbWeight * py * dT
      loads.pitchMoment += -nbWeight * px * dT
  loads

func solveRotor*[T: SomeFloat](rs: RotorSpec[T]; omegaSigned, vxEdge, vzAxial, rho: T; scanIntervals = 48): RotorHubLoads[T] =
  ## Azimuthal blade-element momentum theory (BEMT) rotor solver coupled to uniform disk inflow
  ## via deterministic bounded bisection on f(vi) = vi - g(vi).
  ## Spin direction: positive omegaSigned is CCW viewed from above (advancing side +y);
  ## negative omegaSigned flips body-frame yForce and rollMoment while preserving thrust,
  ## hForce, pitchMoment, and shaft drag torque magnitude.
  let nRad = if rs.nRadial > 0: rs.nRadial else: 20
  let nPsi = if rs.nAzimuth > 0: rs.nAzimuth else: 72
  if rho <= T(0.0) or rs.radius <= T(0.0) or rs.rHub >= rs.radius or rs.numBlades <= 0:
    return RotorHubLoads[T](bracketed: true)

  let omegaAbs = abs(omegaSigned)
  let vxAbs = abs(vxEdge)
  let tipSpeed = omegaAbs * rs.radius
  if omegaAbs <= T(1e-9) or tipSpeed <= T(1e-9):
    var loads = evalBladeElementLoads(rs, T(0.0), vxAbs, vzAxial, T(0.0), rho, nRad, nPsi)
    if omegaSigned < T(0.0):
      loads.yForce = -loads.yForce
      loads.rollMoment = -loads.rollMoment
    loads.vi = T(0.0)
    loads.inflowEvals = 1
    loads.bracketed = true
    return loads

  let area = T(PI) * rs.radius * rs.radius
  let twoRhoA = T(2.0) * rho * area

  template evalResidual(viVal: T): T =
    let ld = evalBladeElementLoads(rs, omegaAbs, vxAbs, vzAxial, viVal, rho, nRad, nPsi)
    inc evals
    let gVal =
      if ld.thrust <= T(0.0):
        T(0.0)
      else:
        let vh = sqrt(ld.thrust / twoRhoA)
        vh * diskInflowRatio(vzAxial / vh, vxAbs / vh)
    viVal - gVal

  let vLo = -T(0.5) * tipSpeed
  let vHi = T(4.0) * tipSpeed
  let nScan = max(scanIntervals, 4)
  var evals = 0
  var a = vLo
  var b = vHi
  var found = false
  var bestV = T(0.0)
  var bestAbsF = T(1e30)

  var vPrev = vLo
  var fPrev = evalResidual(vPrev)
  if abs(fPrev) < bestAbsF:
    bestAbsF = abs(fPrev)
    bestV = vPrev

  for k in 1 .. nScan:
    let vCur = vLo + (vHi - vLo) * (T(k) / T(nScan))
    let fCur = evalResidual(vCur)
    if abs(fCur) < bestAbsF:
      bestAbsF = abs(fCur)
      bestV = vCur
    if fPrev <= T(0.0) and fCur >= T(0.0):
      a = vPrev
      b = vCur
      found = true
      break
    vPrev = vCur
    fPrev = fCur

  var vi: T
  if found:
    const nBisect = when T is float32: 24 else: 52
    for _ in 0 ..< nBisect:
      let mid = T(0.5) * (a + b)
      let fMid = evalResidual(mid)
      if fMid <= T(0.0):
        a = mid
      else:
        b = mid
    vi = T(0.5) * (a + b)
  else:
    vi = bestV

  var loads = evalBladeElementLoads(rs, omegaAbs, vxAbs, vzAxial, vi, rho, nRad, nPsi)
  if omegaSigned < T(0.0):
    loads.yForce = -loads.yForce
    loads.rollMoment = -loads.rollMoment
  loads.vi = vi
  loads.inflowEvals = evals
  loads.bracketed = found
  loads

func cheesemanBennettRatio*[T: SomeFloat](radius, height: T): T =
  ## Cheeseman-Bennett (1955) rotor in-ground-effect thrust multiplier T_IGE / T_OGE.
  ## Height is clamped at 0.35 * radius; multiplier capped at 4.0.
  if radius <= T(0.0):
    return T(1.0)
  let z = max(height, T(0.35) * radius)
  let ratio = radius / (T(4.0) * z)
  T(1.0) / max(T(1.0) - ratio * ratio, T(0.25))

func morrisonSphereCd*[T: SomeFloat](re: T): T =
  ## Morrison (2013) all-Reynolds sphere drag coefficient correlation.
  ## Numerically safe in float32 across Re in [1e-6, 1e9].
  let r = max(re, T(1e-6))
  let t1 = T(24.0) / r
  let t2 = (T(2.6) * (r / T(5.0))) / (T(1.0) + pow(r / T(5.0), T(1.52)))
  let u = r / T(2.63e5)
  let t3 =
    if u <= T(1.0):
      (T(0.411) * pow(u, T(0.06))) / (T(1.0) + pow(u, T(8.0)))
    else:
      (T(0.411) * pow(u, T(-7.94))) / (T(1.0) + pow(u, T(-8.0)))
  let t4 = (T(0.25) * (r / T(1.0e6))) / (T(1.0) + (r / T(1.0e6)))
  t1 + t2 + t3 + t4

func baseballLiftCl*[T: SomeFloat](spinRatio: T): T =
  ## Nathan / Sawicki-Hubbard-Stronge (2008) Magnus lift coefficient vs spin ratio S = R*omega/V.
  let s = max(spinRatio, T(0.0))
  if s < T(0.1): T(1.5) * s else: T(0.09) + T(0.6) * s

const StandardAirDensity* = 1.225 ## kg/m^3, sea-level air

func quadraticDragCoefficient*[T: SomeFloat](cdA, airDensity: T): T {.inline.} =
  ## Drag magnitude = coefficient * speed^2. Drag area cdA is in m^2.
  if cdA > T(0) and airDensity > T(0): T(0.5) * airDensity * cdA
  else: T(0)

func quadraticDragStepFactor*[T: SomeFloat](speed, cdA, airDensity, invMass, h: T): T {.inline.} =
  ## Fraction of velocity removed by quadratic drag in one isolated step.
  ## F = -c |v| v(next), i.e. linearly implicit drag; for a single direction this is the
  ## exact solution of dv/dt = -c |v| v / m. The result is in [0, 1), so drag never reverses motion.
  let c = quadraticDragCoefficient(cdA, airDensity)
  if c <= T(0) or speed <= T(0) or invMass <= T(0) or h <= T(0): return T(0)
  let a = h * c * speed * invMass
  a / (T(1) + a)
