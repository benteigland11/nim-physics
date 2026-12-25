## Cycle 189 (Slot 1) Live Prototype: 3D aerodynamics world coupling, forward-flight BEMT & VRS inflow
##   A. Glauert forward-flight disk inflow + Johnson (2005) baseline VRS bridge, bounded bisection
##   B. Azimuthal blade-element rotor: thrust, torque, H-force, rolling moment vs advance ratio
##   C. AeroSystem[T] coupled to live PhysicsWorld[T].step() / stepParallel() (external pre-step hook prototype)
##   D. Scenarios: 6-DoF glider phugoid + roll damping, quadrotor hover/IGE/yaw, Magnus curveball + terminal velocity
##   E. Zero steady-state allocations (-d:nimAllocStats, ARC & ORC) and S == T1 == T4 == T8 hashes
import std/[math, strformat, strutils]
import nim_physics

# ---------------------------------------------------------------------------
# Atmosphere / polars (from Cycle 188 Slot 0 prototype, unchanged formulations)
# ---------------------------------------------------------------------------
func isaDensity*[T: SomeFloat](h: T): T =
  let hc = clamp(h, T(-1000), T(20000))
  if hc <= T(11000):
    let t = T(288.15) - T(0.0065) * hc
    let p = T(101325) * pow(t / T(288.15), T(9.80665 / (287.05287 * 0.0065)))
    p / (T(287.05287) * t)
  else:
    let t11 = T(216.65)
    let p11 = T(101325) * pow(t11 / T(288.15), T(9.80665 / (287.05287 * 0.0065)))
    p11 * exp(-T(9.80665 / (287.05287 * 216.65)) * (hc - T(11000))) / (T(287.05287) * t11)

func isaViscosity*[T: SomeFloat](h: T): T =
  let hc = clamp(h, T(-1000), T(20000))
  let t = if hc <= T(11000): T(288.15) - T(0.0065) * hc else: T(216.65)
  T(1.458e-6) * pow(t, T(1.5)) / (t + T(110.4))

type AirfoilPolar[T: SomeFloat] = object
  clAlpha, alphaZero, alphaStall, cd0, cm0, aspectRatio, oswaldE: T

func evalAirfoil360[T: SomeFloat](p: AirfoilPolar[T]; alphaRad: T): tuple[cl, cd, cm: T] =
  var a = alphaRad - p.alphaZero
  while a > T(PI): a -= T(2.0 * PI)
  while a <= -T(PI): a += T(2.0 * PI)
  let signA = if a < T(0): T(-1) else: T(1)
  var absA = abs(a)
  var reversed = false
  if absA > T(0.5 * PI):
    absA = T(PI) - absA
    reversed = true
  let ar = max(p.aspectRatio, T(1.0))
  let cdMax = T(1.11) + T(0.018) * min(ar, T(50.0))
  let clAlpha3D = p.clAlpha / (T(1) + p.clAlpha / (T(PI) * p.oswaldE * ar))
  let alphaS = clamp(p.alphaStall, T(0.05), T(0.45 * PI))
  let clS = clAlpha3D * sin(alphaS)
  let cdS = p.cd0 + (clS * clS) / (T(PI) * p.oswaldE * ar)
  var clMag, cdVal: T
  if absA <= alphaS:
    clMag = clAlpha3D * sin(absA)
    cdVal = p.cd0 + (clMag * clMag) / (T(PI) * p.oswaldE * ar)
  else:
    let sinAs = sin(alphaS)
    let cosAs = cos(alphaS)
    let A = (clS - cdMax * sinAs * cosAs) * sinAs / (cosAs * cosAs)
    let B = (cdS - cdMax * sinAs * sinAs) / cosAs
    let sinA = sin(absA)
    let cosA = cos(absA)
    clMag = T(0.5) * cdMax * sin(T(2) * absA) + A * (cosA * cosA) / max(sinA, T(1e-6))
    cdVal = cdMax * sinA * sinA + B * cosA
  let clVal = (if reversed: -signA * clMag else: signA * clMag)
  let cn = clVal * cos(a) + cdVal * sin(a)
  let cmVal = p.cm0 - T(0.25) * sin(absA) * sin(absA) * cn
  (cl: clVal, cd: max(cdVal, p.cd0), cm: cmVal)

func morrisonSphereCd[T: SomeFloat](re: T): T =
  let r = max(re, T(1e-6))
  let t1 = T(24.0) / r
  let t2 = (T(2.6) * (r / T(5.0))) / (T(1.0) + pow(r / T(5.0), T(1.52)))
  let u = r / T(2.63e5)
  let t3 = if u <= T(1.0): (T(0.411) * pow(u, T(0.06))) / (T(1.0) + pow(u, T(8.0)))
           else: (T(0.411) * pow(u, T(-7.94))) / (T(1.0) + pow(u, T(-8.0)))
  let t4 = (T(0.25) * (r / T(1.0e6))) / (T(1.0) + (r / T(1.0e6)))
  t1 + t2 + t3 + t4

## Nathan / SHS baseball lift parameterization (Nathan 2008, Am. J. Phys. 76, 119, Eq. 2)
func shsBaseballCl[T: SomeFloat](s: T): T =
  if s < T(0.1): T(1.5) * s else: T(0.09) + T(0.6) * s

# ---------------------------------------------------------------------------
# A. Disk inflow: Glauert forward-flight momentum theory + Johnson (2005) VRS baseline
#    All velocities scaled by vh = sqrt(T / (2 rho A)). vz > 0 = climb along thrust axis.
# ---------------------------------------------------------------------------
type InflowStats = object
  maxBisectIters: int
  calls: int

func glauertResidual[T: SomeFloat](v, vz, vx: T): T {.inline.} =
  v * sqrt(vx * vx + (vz + v) * (vz + v)) - T(1)

func bisectRoot[T: SomeFloat](vz, vx, lo0, hi0: T; stats: var InflowStats): T =
  ## Bounded bisection on a bracket with a sign change; fixed iteration cap -> deterministic.
  var lo = lo0
  var hi = hi0
  let flo = glauertResidual(lo, vz, vx)
  var it = 0
  let tol = T(4) * (if T is float32: T(1.2e-7) else: T(2.3e-16))
  while it < 80 and (hi - lo) > tol * max(T(1), abs(hi)):
    let m = T(0.5) * (lo + hi)
    let fm = glauertResidual(m, vz, vx)
    if (fm < T(0)) == (flo < T(0)): lo = m else: hi = m
    inc it
  stats.maxBisectIters = max(stats.maxBisectIters, it)
  T(0.5) * (lo + hi)

func momentumInflow[T: SomeFloat](vz, vx: T; stats: var InflowStats): T =
  ## Physical momentum-theory root: working-state root (vz + v > 0) when vz >= -2 (axial),
  ## otherwise the windmill-brake root (smallest positive root, vz + v < 0).
  inc stats.calls
  # bracket working root: v in [0, hi] where vz + v > 0
  if vz >= T(-2.0) or vx > T(0.7):
    var hi = T(2)
    while glauertResidual(hi, vz, vx) < T(0): hi *= T(2)
    # if multiple roots exist (deep descent, small vx) choose smallest positive root
    if vz < T(-1.5) and vx <= T(0.7):
      # scan for first sign change from 0 upward
      let n = 256
      var prev = glauertResidual(T(0), vz, vx)
      for i in 1 .. n:
        let v = hi * T(i) / T(n)
        let cur = glauertResidual(v, vz, vx)
        if prev < T(0) and cur >= T(0):
          return bisectRoot(vz, vx, hi * T(i - 1) / T(n), v, stats)
        prev = cur
    return bisectRoot(vz, vx, T(0), hi, stats)
  else:
    # windmill: smallest positive root
    var hi = T(2)
    let n = 512
    var prev = glauertResidual(T(0), vz, vx)
    for i in 1 .. n:
      let v = hi * T(i) / T(n)
      let cur = glauertResidual(v, vz, vx)
      if prev < T(0) and cur >= T(0):
        return bisectRoot(vz, vx, hi * T(i - 1) / T(n), v, stats)
      prev = cur
    return T(0)

func johnsonBaseline[T: SomeFloat](vz, vx: T): T =
  ## Johnson (2005) NASA/TP-2005-213477 baseline: vz + v = vz (a vz^2 - b + c vx^2)
  let a = sqrt(T(5)) / T(6)
  let b = (T(4) * sqrt(T(5)) - T(3)) / T(6)
  vz * (a * vz * vz - b + T(0.598) * vx * vx) - vz

func inVrsRegion[T: SomeFloat](vz, vx: T): bool {.inline.} =
  vz < T(0) and (T(1.5) * vx * vx + (T(2) * vz + T(3)) * (T(2) * vz + T(3))) < T(1)

func diskInflowRatio[T: SomeFloat](vz, vx: T; stats: var InflowStats; smoothLower = true): T =
  ## Returns v / vh.
  let vxm = abs(vx)
  if inVrsRegion(vz, vxm):
    let base = johnsonBaseline(vz, vxm)
    if not smoothLower or vz >= T(-1.5):
      return base
    # C0 repair of the documented lower-boundary jump: blend toward windmill root at lower edge
    let q = T(1) - T(1.5) * vxm * vxm
    if q <= T(0): return base
    let d = sqrt(q)
    let vzLo = (T(-3) - d) / T(2)
    let vzHi = (T(-3) + d) / T(2)
    let jump = momentumInflow(vzLo, vxm, stats) - johnsonBaseline(vzLo, vxm)
    var s = (T(-1.5) - vz) / max(T(-1.5) - vzLo, T(1e-6))
    s = clamp(s, T(0), T(1))
    let w = s * s * (T(3) - T(2) * s)
    return base + jump * w
  momentumInflow(vz, vxm, stats)

# ---------------------------------------------------------------------------
# B. Azimuthal blade-element rotor (uniform disk inflow from A)
# ---------------------------------------------------------------------------
type RotorSpec[T: SomeFloat] = object
  numBlades: int
  radius, rHub, chord, theta0, twist, oswaldE: T
  polar: AirfoilPolar[T]

type RotorLoads[T: SomeFloat] = object
  thrust, torque, hForce, yForce, rollMoment, pitchMoment, vi: T
  inflowIters: int
  reversedSamples: int

func prandtlTipLoss[T: SomeFloat](nb: int; rNorm, sinPhi: T): T {.inline.} =
  let f = T(0.5) * T(nb) * (T(1) - rNorm) / max(rNorm * abs(sinPhi), T(1e-5))
  max(T(2.0 / PI) * arccos(clamp(exp(-min(f, T(40))), T(0), T(1))), T(1e-3))

func bladeElementLoads[T: SomeFloat](rs: RotorSpec[T]; omega, vx, vzAxial, vi, rho: T;
    nRad, nPsi: int; loads: var RotorLoads[T]) =
  ## Hub frame: x forward, y right (advancing side +y for CCW rotor viewed from above), z up (thrust).
  ## vx = edgewise speed (>=0, along +x), vzAxial = climb speed along +z.
  loads.thrust = T(0); loads.torque = T(0); loads.hForce = T(0); loads.yForce = T(0)
  loads.rollMoment = T(0); loads.pitchMoment = T(0); loads.reversedSamples = 0
  let dr = (rs.radius - rs.rHub) / T(nRad)
  let dPsi = T(2.0 * PI) / T(nPsi)
  for i in 0 ..< nRad:
    let r = rs.rHub + (T(i) + T(0.5)) * dr
    let rn = r / rs.radius
    let theta = rs.theta0 + rs.twist * rn
    for j in 0 ..< nPsi:
      let psi = (T(j) + T(0.5)) * dPsi
      let ut = omega * r + vx * sin(psi)
      let up = vzAxial + vi
      let u2 = ut * ut + up * up
      if u2 <= T(1e-12): continue
      let phi = arctan2(up, ut)
      var alpha = theta - phi
      if ut < T(0):
        inc loads.reversedSamples
      let pol = evalAirfoil360(rs.polar, alpha)
      let F = prandtlTipLoss(rs.numBlades, rn, sin(phi))
      let q = T(0.5) * rho * u2 * rs.chord * dr
      let dL = q * pol.cl * F
      let dD = q * pol.cd
      # section force normal to disk (thrust) and tangential (opposing rotation)
      let dT = dL * cos(phi) - dD * sin(phi)
      let dFt = dL * sin(phi) + dD * cos(phi)
      let nb = T(rs.numBlades) / T(nPsi)  # each azimuth sample represents Nb/Npsi blades
      let px = -r * cos(psi)
      let py = r * sin(psi)
      loads.thrust += nb * dT
      loads.torque += nb * dFt * r
      loads.hForce += nb * dFt * sin(psi)
      loads.yForce += nb * dFt * cos(psi)
      loads.rollMoment += nb * py * dT
      loads.pitchMoment += -nb * px * dT

func solveRotor[T: SomeFloat](rs: RotorSpec[T]; omega, vx, vzAxial, rho: T; nRad = 20; nPsi = 72;
    stats: var InflowStats): RotorLoads[T] =
  ## Fixed-point coupling of blade-element thrust to disk inflow, with relaxation and iteration cap.
  let area = T(PI) * rs.radius * rs.radius
  var vi = T(0)
  var loads: RotorLoads[T]
  var it = 0
  for k in 0 ..< 200:
    bladeElementLoads(rs, omega, vx, vzAxial, vi, rho, nRad, nPsi, loads)
    it = k + 1
    let t = loads.thrust
    var viNew: T
    if t <= T(0):
      viNew = T(0)
    else:
      let vh = sqrt(t / (T(2) * rho * area))
      let tip = omega * rs.radius
      viNew = vh * diskInflowRatio(vzAxial / vh, vx / vh, stats)
    let delta = viNew - vi
    vi = vi + T(0.5) * delta
    if abs(delta) <= T(1e-6) * max(abs(viNew), T(1e-3) * omega * rs.radius):
      break
  bladeElementLoads(rs, omega, vx, vzAxial, vi, rho, nRad, nPsi, loads)
  loads.vi = vi
  loads.inflowIters = it
  loads

# ---------------------------------------------------------------------------
# C. AeroSystem[T]: external pre-step coupling prototype (forces applied before step)
# ---------------------------------------------------------------------------
type
  AeroKind = enum
    akWingStrips, akSphere, akRotor

  WindFn[T] = proc (p: Vec3[T]; t: T): Vec3[T] {.nimcall.}

  AeroAttachment[T: SomeFloat] = object
    kind: AeroKind
    body: BodyHandle
    # wing strips
    span, chord, incidence: T
    nStrips: int
    polar: AirfoilPolar[T]
    tailArm, tailArea, tailIncidence, tailSlope: T
    # sphere
    radius: T
    magnus: bool
    # rotor
    rotor: RotorSpec[T]
    omega: T            # signed spin about body +y (up)
    hubOffset: Vec3[T]
    groundEffect: bool
    wagner: bool
    wagY1, wagY2: seq[T]

  AeroSystem[T: SomeFloat] = object
    attachments: seq[AeroAttachment[T]]
    wind: WindFn[T]
    groundY: T
    time: T
    rho: T
    stats: InflowStats
    lastRotorThrust, lastRotorTorque: T

func noWind[T: SomeFloat](p: Vec3[T]; t: T): Vec3[T] {.nimcall.} = zeroVec3[T]()

func wagnerStep[T: SomeFloat](y1, y2: var T; a34, ds: T): T =
  if ds > T(0):
    let e1 = exp(-T(0.0455) * ds)
    let e2 = exp(-T(0.300) * ds)
    y1 = e1 * y1 + T(0.165) * (T(1) - e1) * a34
    y2 = e2 * y2 + T(0.335) * (T(1) - e2) * a34
  T(0.5) * a34 + y1 + y2

proc applyAero[T: SomeFloat](sys: var AeroSystem[T]; w: var PhysicsWorld[T]; dt: T) =
  for ai in 0 ..< sys.attachments.len:
    let body = sys.attachments[ai].body
    if not w.isBodyAlive(body): continue
    let pos = w.bodyPos(body)
    let rot = w.bodyRot(body)
    let vel = w.bodyLinVel(body)
    let omg = w.bodyAngVel(body)
    let qinv = conj(rot)
    case sys.attachments[ai].kind
    of akWingStrips:
      let a = addr sys.attachments[ai]
      # body axes: +x forward (chord), +y up (normal), +z right (span)
      let ex = rotate(rot, vec3(T(1), T(0), T(0)))
      let ey = rotate(rot, vec3(T(0), T(1), T(0)))
      let ez = rotate(rot, vec3(T(0), T(0), T(1)))
      let dz = a.span / T(a.nStrips)
      var fTot = zeroVec3[T]()
      var tTot = zeroVec3[T]()
      for i in 0 ..< a.nStrips:
        let z = -T(0.5) * a.span + (T(i) + T(0.5)) * dz
        let rWorld = ez * z
        let pWorld = pos + rWorld
        let vPoint = vel + cross(omg, rWorld)
        let wv = sys.wind(pWorld, sys.time) - vPoint   # air velocity relative to surface
        let wc = dot(wv, ex)
        let wn = dot(wv, ey)
        let v2 = dot(wv, wv)
        if v2 < T(1e-10): continue
        let alpha = arctan2(wn, -wc) + a.incidence
        var pol = evalAirfoil360(a.polar, alpha)
        if a.wagner:
          let ds = T(2) * sqrt(v2) * dt / a.chord
          let aEff = wagnerStep(a.wagY1[i], a.wagY2[i], alpha, ds)
          let ratio = if abs(alpha) > T(1e-6): aEff / alpha else: T(1)
          if abs(alpha) < a.polar.alphaStall: pol.cl = pol.cl * ratio
        # ground effect (Wieselsberger 1921) on induced drag
        let hOverB = (pWorld.y - sys.groundY) / a.span
        let x16 = T(16) * max(hOverB, T(0))
        let sigma = (x16 * x16) / (T(1) + x16 * x16)
        let qS = T(0.5) * sys.rho * v2 * a.chord * dz
        let cdInduced = sigma * pol.cl * pol.cl / (T(PI) * a.polar.oswaldE * a.polar.aspectRatio)
        let cd = a.polar.cd0 + cdInduced
        let dragDir = wv * (T(1) / sqrt(v2))
        var liftDir = cross(wv, ez)
        let ll = length(liftDir)
        var f = dragDir * (qS * cd)
        if ll > T(1e-9):
          liftDir = liftDir * (T(1) / ll)
          # ensure liftDir points to geometric upper side when alpha ~ 0: use ey projection
          if dot(liftDir, ey) < T(0) and abs(alpha) < T(0.5 * PI):
            liftDir = liftDir * T(-1)
          f = f + liftDir * (qS * pol.cl)
        fTot = fTot + f
        tTot = tTot + cross(rWorld, f)
        # quarter-chord pitching moment
        let mqc = qS * a.chord * pol.cm
        tTot = tTot + ez * mqc
      # horizontal tail: flat-plate-free symmetric surface at -x tailArm, pitch stiffness/damping
      if a.tailArea > T(0):
        let rTail = ex * (-a.tailArm)
        let vPoint = vel + cross(omg, rTail)
        let wv = sys.wind(pos + rTail, sys.time) - vPoint
        let v2 = dot(wv, wv)
        if v2 > T(1e-10):
          let alphaT = arctan2(dot(wv, ey), -dot(wv, ex)) + a.tailIncidence
          let clTail = a.tailSlope * alphaT
          var liftDir = cross(wv, ez)
          let ll = length(liftDir)
          let qS = T(0.5) * sys.rho * v2 * a.tailArea
          var f = (wv * (T(1) / sqrt(v2))) * (qS * (T(0.01) + clTail * clTail / T(12)))
          if ll > T(1e-9):
            liftDir = liftDir * (T(1) / ll)
            if dot(liftDir, ey) < T(0) and abs(alphaT) < T(0.5 * PI): liftDir = liftDir * T(-1)
            f = f + liftDir * (qS * clTail)
          fTot = fTot + f
          tTot = tTot + cross(rTail, f)
      w.applyForce(body, fTot)
      w.applyTorque(body, tTot)
    of akSphere:
      let a = sys.attachments[ai]
      let wv = vel - sys.wind(pos, sys.time)   # body velocity relative to air
      let sp = length(wv)
      if sp < T(1e-9): continue
      let re = sys.rho * sp * T(2) * a.radius / isaViscosity(pos.y)
      let cd = morrisonSphereCd(re)
      let area = T(PI) * a.radius * a.radius
      var f = wv * (-T(0.5) * sys.rho * cd * area * sp)
      if a.magnus:
        let wl = length(omg)
        if wl > T(1e-9):
          let sr = a.radius * wl / sp
          let cl = shsBaseballCl(sr)
          let dir = cross(omg, wv)  # |omg x wv| = |omg| |wv| sin
          let dl = length(dir)
          if dl > T(1e-12):
            f = f + dir * (T(0.5) * sys.rho * area * cl * sp * sp / dl)
      w.applyForce(body, f)
    of akRotor:
      let a = addr sys.attachments[ai]
      # rotor shaft = body +y
      let hub = pos + rotate(rot, a.hubOffset)
      let vHub = vel + cross(omg, rotate(rot, a.hubOffset))
      let vRel = vHub - sys.wind(hub, sys.time)  # hub velocity relative to air
      let vBody = rotate(qinv, vRel)
      let vzAxial = vBody.y
      let vx = sqrt(vBody.x * vBody.x + vBody.z * vBody.z)
      let loads = solveRotor(a.rotor, abs(a.omega), vx, vzAxial, sys.rho, stats = sys.stats)
      var thrust = loads.thrust
      if a.groundEffect:
        let z = hub.y - sys.groundY
        let ratio = a.rotor.radius / (T(4) * max(z, T(0.35) * a.rotor.radius))
        thrust = thrust * (T(1) / max(T(1) - ratio * ratio, T(0.25)))
      # H-force opposes edgewise velocity: direction opposite to in-plane velocity
      var hDir = zeroVec3[T]()
      if vx > T(1e-9):
        hDir = vec3(-vBody.x / vx, T(0), -vBody.z / vx)
      let fBody = vec3(T(0), thrust, T(0)) + hDir * loads.hForce
      let spinSign = if a.omega >= T(0): T(1) else: T(-1)
      # reaction torque on airframe opposes rotor spin: rotor spinning +omega about +y -> torque -y
      let tBody = vec3(T(0), -spinSign * loads.torque, T(0))
      sys.lastRotorThrust = thrust
      sys.lastRotorTorque = loads.torque
      w.applyForce(body, rotate(rot, fBody))
      w.applyTorque(body, rotate(rot, tBody) + cross(rotate(rot, a.hubOffset), rotate(rot, fBody)))

func aeroHash[T: SomeFloat](sys: AeroSystem[T]): uint64 =
  var h = initStateHasher()
  for a in sys.attachments:
    for y in a.wagY1: h.update(y)
    for y in a.wagY2: h.update(y)
  h.finish()
