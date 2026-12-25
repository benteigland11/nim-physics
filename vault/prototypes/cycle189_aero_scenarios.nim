include cycle189_aero_world_proto

# ---------------------------------------------------------------------------
# Runners
# ---------------------------------------------------------------------------
proc runInflow[T: SomeFloat](label: string) =
  var st: InflowStats
  echo "--- A. Disk inflow v/vh (", label, ") ---"
  echo fmt"hover vz=0 vx=0: v/vh={diskInflowRatio(T(0), T(0), st):.6f} (exact 1)"
  var maxErr = T(0)
  for k in 0 .. 40:
    let vz = T(k) * T(0.1)
    let exact = -vz / T(2) + sqrt(vz * vz / T(4) + T(1))
    maxErr = max(maxErr, abs(diskInflowRatio(vz, T(0), st) - exact))
  echo fmt"axial climb vz in [0,4]: maxAbsErr vs analytic = {maxErr:.3e}"
  var maxErrW = T(0)
  for k in 0 .. 40:
    let vz = T(-2) - T(k) * T(0.1)
    let exact = T(1) / (-vz / T(2) + sqrt(max(vz * vz / T(4) - T(1), T(0))))
    maxErrW = max(maxErrW, abs(diskInflowRatio(vz, T(0), st) - exact))
  echo fmt"axial windmill vz in [-6,-2]: maxAbsErr vs analytic = {maxErrW:.3e}"
  for vx in [T(0), T(0.3), T(0.6)]:
    var maxJumpRaw = T(0)
    var maxJumpSmooth = T(0)
    var prevR = diskInflowRatio(T(1), vx, st, false)
    var prevS = diskInflowRatio(T(1), vx, st, true)
    var vz = T(1)
    var minSlope = T(1e9)
    var vzAtMin = T(0)
    var nanCount = 0
    while vz > T(-4):
      vz -= T(0.002)
      let r = diskInflowRatio(vz, vx, st, false)
      let s = diskInflowRatio(vz, vx, st, true)
      if classify(s) in {fcNan, fcInf, fcNegInf}: inc nanCount
      maxJumpRaw = max(maxJumpRaw, abs(r - prevR))
      maxJumpSmooth = max(maxJumpSmooth, abs(s - prevS))
      let slope = (s - prevS) / T(-0.002) + T(1)
      if slope < minSlope:
        minSlope = slope
        vzAtMin = vz
      prevR = r
      prevS = s
    echo fmt"vx={vx:.1f}: max |dv/vh| per dvz=0.002: raw Johnson={maxJumpRaw:.5f} smoothed={maxJumpSmooth:.5f}; min d(vz+v)/dvz={minSlope:.4f} at vz={vzAtMin:.3f}; NaN={nanCount}"
  var maxDiff = T(0)
  for k in 1 .. 20:
    let vx = T(k) * T(0.25)
    let vb = diskInflowRatio(T(0), vx, st)
    var v = T(0.5)
    for _ in 0 ..< 500: v = T(1) / sqrt(vx * vx + v * v)
    maxDiff = max(maxDiff, abs(vb - v))
  echo fmt"edgewise level vx/vh in [0.25,5]: max |bisection - fixed point| = {maxDiff:.3e}; max bisection iters={st.maxBisectIters}"

proc defaultRotor[T: SomeFloat](): RotorSpec[T] =
  let polar = AirfoilPolar[T](clAlpha: T(2 * PI), alphaZero: T(0), alphaStall: T(14 * PI / 180),
    cd0: T(0.012), cm0: T(0), aspectRatio: T(1000), oswaldE: T(1))
  RotorSpec[T](numBlades: 2, radius: T(0.5), rHub: T(0.08), chord: T(0.05),
    theta0: T(10 * PI / 180), twist: T(0), oswaldE: T(1), polar: polar)

proc runRotor[T: SomeFloat](label: string) =
  echo "--- B. Azimuthal BEMT rotor (", label, ") ---"
  let rho = isaDensity(T(0))
  let rs = defaultRotor[T]()
  var st: InflowStats
  let om = T(200)
  let hov = solveRotor(rs, om, T(0), T(0), rho, stats = st)
  echo fmt"hover: T={hov.thrust:.4f} N Q={hov.torque:.5f} Nm vi={hov.vi:.4f} H={hov.hForce:.3e} Mroll={hov.rollMoment:.3e} iters={hov.inflowIters}"
  for mu in [T(0.05), T(0.1), T(0.15), T(0.2), T(0.3)]:
    let vx = mu * om * rs.radius
    let ld = solveRotor(rs, om, vx, T(0), rho, stats = st)
    echo fmt"mu={mu:.2f}: T={ld.thrust:.4f} Q={ld.torque:.5f} vi={ld.vi:.4f} H={ld.hForce:.4f} Y={ld.yForce:.4f} Mroll={ld.rollMoment:.5f} Mpitch={ld.pitchMoment:.3e} iters={ld.inflowIters} rev={ld.reversedSamples}"
  let vh0 = hov.vi
  for r in [T(0), T(-0.5), T(-1.0), T(-1.5), T(-2.0), T(-2.5), T(-3.0)]:
    let ld = solveRotor(rs, om, T(0), r * vh0, rho, stats = st)
    echo fmt"axial Vz/vh_hover={r:.1f}: T={ld.thrust:.4f} vi={ld.vi:.4f} iters={ld.inflowIters}"
  let vxf = T(0.2) * om * rs.radius
  let a36 = solveRotor(rs, om, vxf, T(0), rho, nPsi = 36, stats = st)
  let a72 = solveRotor(rs, om, vxf, T(0), rho, nPsi = 72, stats = st)
  let a144 = solveRotor(rs, om, vxf, T(0), rho, nPsi = 144, stats = st)
  echo fmt"mu=0.2 azimuth convergence Mroll: 36={a36.rollMoment:.6f} 72={a72.rollMoment:.6f} 144={a144.rollMoment:.6f}; H: 36={a36.hForce:.6f} 72={a72.hForce:.6f} 144={a144.hForce:.6f}"

proc makeWorld[T: SomeFloat](substeps: int): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.80665), T(0))
  cfg.substeps = substeps
  initWorld[T](cfg)

proc stepAny[T: SomeFloat](w: var PhysicsWorld[T]; dt: T; pool: ptr ForkJoinPool) =
  if pool == nil: w.step(dt) else: w.stepParallel(dt, pool[])

proc isFiniteT[T: SomeFloat](x: T): bool = classify(x) notin {fcNan, fcInf, fcNegInf}

# ---- D1: 6-DoF glider ----
type GliderOut = object
  period, minY, maxY, alphaMeanDeg, alphaStdDeg, pitchAmpDeg: float
  hash: uint64
  finite: bool
  crossings: int

var tailAreaG {.global.} = 0.25

proc runGlider[T: SomeFloat](substeps: int; threads: int; vFactor: T; dt: T; tailIncDeg: T; log: bool): GliderOut =
  var w = makeWorld[T](substeps)
  let def = defaultBodyDef[T](boxShape(vec3(T(0.6), T(0.06), T(1.5))), btDynamic, pos = vec3(T(0), T(500), T(0)), mass = T(10))
  let body = w.createBody(def)
  var sys = AeroSystem[T](wind: noWind[T], groundY: T(-1e9), rho: isaDensity(T(0)))
  let polar = AirfoilPolar[T](clAlpha: T(2 * PI), alphaZero: T(0), alphaStall: T(15 * PI / 180),
    cd0: T(0.0), cm0: T(0), aspectRatio: T(8), oswaldE: T(0.9))
  var att = AeroAttachment[T](kind: akWingStrips, body: body, span: T(3.0), chord: T(0.375), nStrips: 24,
    polar: polar, tailArm: T(0.9), tailArea: tailAreaG, tailSlope: T(3.5))
  let S = T(3.0) * T(0.375)
  let clTrim = T(0.6)
  let vTrim = sqrt(T(2) * T(10) * T(9.80665) / (sys.rho * S * clTrim))
  let clA3D = T(2 * PI) / (T(1) + T(2 * PI) / (T(PI) * T(0.9) * T(8)))
  let alphaTrim = arcsin(clTrim / clA3D)
  att.incidence = T(0)  # wing aligned with body x; body pitched to alphaTrim
  att.tailIncidence = tailIncDeg * T(PI / 180)
  sys.attachments.add(att)
  # initial attitude: pitch up by alphaTrim so wing starts at trim alpha with horizontal velocity
  discard w.setBodyRot(body, quatFromAxisAngle(vec3(T(0), T(0), T(1)), alphaTrim))
  discard w.setBodyLinVel(body, vec3(vFactor * vTrim, T(0), T(0)))
  var pool: ForkJoinPool
  var pp: ptr ForkJoinPool = nil
  if threads > 0:
    pool = initForkJoinPool(threads)
    pp = addr pool
  var prevVy = T(0)
  var crossings: seq[T] = @[]
  var minY = T(1e9)
  var maxY = T(-1e9)
  var sumA = 0.0
  var sumA2 = 0.0
  var nA = 0
  var pitchMin = T(1e9)
  var pitchMax = T(-1e9)
  let nSteps = int(T(45) / dt)
  for k in 1 .. nSteps:
    let omBefore = w.bodyAngVel(body)
    let qBefore = w.bodyRot(body)
    applyAero(sys, w, dt)
    let omMid = w.bodyAngVel(body)
    stepAny(w, dt, pp)
    sys.time += dt
    let v = w.bodyLinVel(body)
    if false:
      echo "    omBefore=", omBefore, " omMid=", omMid, " qBefore=", qBefore
    let p = w.bodyPos(body)
    minY = min(minY, p.y); maxY = max(maxY, p.y)
    if k > 1 and prevVy < T(0) and v.y >= T(0):
      let frac = -prevVy / (v.y - prevVy)
      crossings.add((T(k - 1) + frac) * dt)
    prevVy = v.y
    let rot = w.bodyRot(body)
    let fwd = rotate(rot, vec3(T(1), T(0), T(0)))
    let pitch = arctan2(fwd.y, fwd.x)
    let omg2 = w.bodyAngVel(body)
    let rightAx = rotate(rot, vec3(T(0), T(0), T(1)))
    let upAx = rotate(rot, vec3(T(0), T(1), T(0)))
    pitchMin = min(pitchMin, pitch); pitchMax = max(pitchMax, pitch)
    let vb = rotate(conj(rot), v)
    let alpha = arctan2(-vb.y, vb.x) + alphaTrim
    sumA += float(alpha); sumA2 += float(alpha) * float(alpha); inc nA
    if log and k mod 120 == 0:
      echo fmt"    t={T(k)*dt:.2f} y={p.y:.2f} vx={v.x:.3f} vy={v.y:.3f} pitch={pitch*T(180/PI):.2f}deg alpha={(alpha-alphaTrim)*T(180/PI):.2f}deg wz={w.bodyAngVel(body).z:.3f} roll={arctan2(-rightAx.y, upAx.y)*T(180/PI):.2f} wx={w.bodyAngVel(body).x:.3f} vz={v.z:.3f} q=({rot.x:.4f},{rot.y:.4f},{rot.z:.4f},{rot.w:.4f}) om=({omg2.x:.3f},{omg2.y:.3f},{omg2.z:.3f})"
  result.minY = float(minY); result.maxY = float(maxY)
  result.crossings = crossings.len
  if crossings.len >= 3: result.period = float(crossings[2] - crossings[1])
  elif crossings.len == 2: result.period = float(crossings[1] - crossings[0])
  else: result.period = -1
  result.hash = w.worldStateHash() xor aeroHash(sys)
  result.finite = isFiniteT(w.bodyPos(body).x) and isFiniteT(w.bodyLinVel(body).y)
  let mA = sumA / float(nA)
  result.alphaMeanDeg = mA * 180 / PI
  result.alphaStdDeg = sqrt(max(0.0, sumA2 / float(nA) - mA * mA)) * 180 / PI
  result.pitchAmpDeg = float(pitchMax - pitchMin) * 180 / PI
  if log:
    echo "  crossings: ", crossings
    echo fmt"  vTrim={vTrim:.4f} alphaTrim={alphaTrim*T(180/PI):.3f}deg Lanchester Tp={sqrt(T(2))*T(PI)*vTrim/T(9.80665):.4f}s"

proc runRollDamping[T: SomeFloat](substeps: int): tuple[tauNum, tauLin, clp, pEnd: T] =
  var w = makeWorld[T](substeps)
  let mass = T(10)
  var def = defaultBodyDef[T](boxShape(vec3(T(0.6), T(0.06), T(1.5))), btDynamic, pos = vec3(T(0), T(500), T(0)), mass = mass)
  def.gravityScale = T(0)
  let body = w.createBody(def)
  var sys = AeroSystem[T](wind: noWind[T], groundY: T(-1e9), rho: isaDensity(T(0)))
  let polar = AirfoilPolar[T](clAlpha: T(2 * PI), alphaZero: T(0), alphaStall: T(15 * PI / 180),
    cd0: T(0.0), cm0: T(0), aspectRatio: T(8), oswaldE: T(0.9))
  let att = AeroAttachment[T](kind: akWingStrips, body: body, span: T(3.0), chord: T(0.375), nStrips: 32, polar: polar)
  sys.attachments.add(att)
  let V = T(25)
  discard w.setBodyLinVel(body, vec3(V, T(0), T(0)))
  let p0 = T(0.3)
  discard w.setBodyAngVel(body, vec3(p0, T(0), T(0)))
  let dt = T(1.0 / 240.0)
  var pA = T(0)
  var pB = T(0)
  for k in 1 .. 360:
    applyAero(sys, w, dt)
    w.step(dt)
    if k == 120: pA = w.bodyAngVel(body).x
    if k == 360: pB = w.bodyAngVel(body).x
  let tauNum = -T(1.0) / ln(pB / pA)
  let ixx = mass * (T(0.06) * T(0.06) + T(1.5) * T(1.5)) / T(3)
  let clA3D = T(2 * PI) / (T(1) + T(2 * PI) / (T(PI) * T(0.9) * T(8)))
  var rollMom = T(0)
  let span = T(3.0)
  let dz = span / T(32)
  let pr = T(0.05)
  for i in 0 ..< 32:
    let z = -T(0.5) * span + (T(i) + T(0.5)) * dz
    let dAlpha = pr * z / V
    rollMom -= z * T(0.5) * sys.rho * V * V * T(0.375) * dz * clA3D * dAlpha
  let clp = rollMom / (T(0.5) * sys.rho * V * V * (span * T(0.375)) * span * (pr * span / (T(2) * V)))
  let tauLin = -T(4) * ixx / (sys.rho * V * (span * T(0.375)) * span * span * clp)
  (tauNum, tauLin, clp, pB)

# ---- D2: quadrotor ----
proc runQuad[T: SomeFloat](threads: int; z0: T; rpmScale: T; substeps: int; ground: bool; steps: int; dt: T): tuple[y, vy, yaw, yawRate: T, hash: uint64, thrust: T] =
  var w = makeWorld[T](substeps)
  let mass = T(1.2)
  let def = defaultBodyDef[T](boxShape(vec3(T(0.08), T(0.03), T(0.08))), btDynamic, pos = vec3(T(0), z0, T(0)), mass = mass)
  let body = w.createBody(def)
  if ground:
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(20), T(0.5), T(20))), btStatic, pos = vec3(T(0), T(-0.5), T(0))))
  var sys = AeroSystem[T](wind: noWind[T], groundY: T(0), rho: isaDensity(T(0)))
  let rs = defaultRotor[T]()
  let arm = T(0.25)
  let offs = [vec3(arm, T(0.03), arm), vec3(arm, T(0.03), -arm), vec3(-arm, T(0.03), arm), vec3(-arm, T(0.03), -arm)]
  let spins = [T(1), T(-1), T(-1), T(1)]
  for i in 0 ..< 4:
    var att = AeroAttachment[T](kind: akRotor, body: body, rotor: rs, omega: spins[i] * T(200) * rpmScale, hubOffset: offs[i], groundEffect: ground)
    sys.attachments.add(att)
  var pool: ForkJoinPool
  var pp: ptr ForkJoinPool = nil
  if threads > 0:
    pool = initForkJoinPool(threads)
    pp = addr pool
  for k in 1 .. steps:
    applyAero(sys, w, dt)
    stepAny(w, dt, pp)
  let v = w.bodyLinVel(body)
  let om = w.bodyAngVel(body)
  (w.bodyPos(body).y, v.y, om.y, om.y, w.worldStateHash() xor aeroHash(sys), sys.lastRotorThrust)

# ---- D3: Magnus ball ----
proc runBall[T: SomeFloat](threads: int; spin: Vec3[T]; magnus: bool; steps: int; dt: T): tuple[pos, vel: Vec3[T], hash: uint64] =
  var w = makeWorld[T](4)
  let r = T(0.0366)
  let mass = T(0.145)
  var def = defaultBodyDef[T](sphereShape(r), btDynamic, pos = vec3(T(0), T(2), T(0)), mass = mass)
  def.linVel = vec3(T(40), T(0), T(0))
  def.angVel = spin
  let body = w.createBody(def)
  var sys = AeroSystem[T](wind: noWind[T], groundY: T(-1e9), rho: isaDensity(T(0)))
  sys.attachments.add(AeroAttachment[T](kind: akSphere, body: body, radius: r, magnus: magnus))
  var pool: ForkJoinPool
  var pp: ptr ForkJoinPool = nil
  if threads > 0:
    pool = initForkJoinPool(threads)
    pp = addr pool
  for k in 1 .. steps:
    applyAero(sys, w, dt)
    stepAny(w, dt, pp)
  (w.bodyPos(body), w.bodyLinVel(body), w.worldStateHash() xor aeroHash(sys))

proc runTerminal[T: SomeFloat](radius, mass: T): tuple[vNum, vRef, re: T] =
  var w = makeWorld[T](4)
  var def = defaultBodyDef[T](sphereShape(radius), btDynamic, pos = vec3(T(0), T(0), T(0)), mass = mass)
  let body = w.createBody(def)
  var sys = AeroSystem[T](wind: noWind[T], groundY: T(-1e9), rho: isaDensity(T(0)))
  sys.attachments.add(AeroAttachment[T](kind: akSphere, body: body, radius: radius, magnus: false))
  let dt = T(1.0 / 240.0)
  for k in 1 .. 240 * 60:
    applyAero(sys, w, dt)
    w.step(dt)
  let v = abs(w.bodyLinVel(body).y)
  let rho = sys.rho
  let mu = isaViscosity(T(0))
  let area = T(PI) * radius * radius
  # reference: solve m g = 1/2 rho Cd(Re) A v^2 by bisection
  var lo = T(0)
  var hi = T(1e4)
  for _ in 0 ..< 200:
    let m = T(0.5) * (lo + hi)
    let cd = morrisonSphereCd(rho * m * T(2) * radius / mu)
    let drag = T(0.5) * rho * cd * area * m * m
    if drag < mass * T(9.80665): lo = m else: hi = m
  let vRef = T(0.5) * (lo + hi)
  (v, vRef, rho * vRef * T(2) * radius / mu)

proc runAlloc[T: SomeFloat](label: string) =
  # mixed scene: glider + quadrotor + spinning ball, 4 substeps
  var w = makeWorld[T](4)
  var sys = AeroSystem[T](wind: noWind[T], groundY: T(0), rho: isaDensity(T(0)))
  let g = w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.6), T(0.05), T(0.12))), btDynamic, pos = vec3(T(0), T(500), T(0)), mass = T(10)))
  let polar = AirfoilPolar[T](clAlpha: T(2 * PI), alphaZero: T(0), alphaStall: T(15 * PI / 180),
    cd0: T(0.01), cm0: T(0), aspectRatio: T(8), oswaldE: T(0.9))
  var wing = AeroAttachment[T](kind: akWingStrips, body: g, span: T(3.0), chord: T(0.375), nStrips: 24,
    polar: polar, incidence: T(0.12), tailArm: T(0.9), tailArea: T(0.25), tailSlope: T(3.5), wagner: true)
  wing.wagY1 = newSeq[T](24)
  wing.wagY2 = newSeq[T](24)
  sys.attachments.add(wing)
  discard w.setBodyLinVel(g, vec3(T(15), T(0), T(0)))
  let q = w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.08), T(0.03), T(0.08))), btDynamic, pos = vec3(T(0), T(50), T(0)), mass = T(1.2)))
  let rs = defaultRotor[T]()
  for i in 0 ..< 4:
    sys.attachments.add(AeroAttachment[T](kind: akRotor, body: q, rotor: rs, omega: T(200), hubOffset: vec3(T(0.25), T(0.03), T(0.25))))
  let b = w.createBody(defaultBodyDef[T](sphereShape(T(0.0366)), btDynamic, pos = vec3(T(0), T(100), T(0)), mass = T(0.145)))
  discard w.setBodyLinVel(b, vec3(T(40), T(0), T(0)))
  discard w.setBodyAngVel(b, vec3(T(0), T(250), T(0)))
  sys.attachments.add(AeroAttachment[T](kind: akSphere, body: b, radius: T(0.0366), magnus: true))
  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 30:
    applyAero(sys, w, dt)
    w.step(dt)
  when defined(nimAllocStats):
    let s0 = getAllocStats()
  for _ in 0 ..< 300:
    applyAero(sys, w, dt)
    w.step(dt)
  when defined(nimAllocStats):
    let s1 = getAllocStats()
    echo fmt"[{label}] mixed aero scene steady-state allocs over 300 steps (applyAero + step): {s1 - s0}"
  else:
    echo fmt"[{label}] mixed aero scene hash={w.worldStateHash() xor aeroHash(sys):016X}"


proc runQuadYaw[T: SomeFloat](scale: T): T =
  var w = makeWorld[T](4)
  let body = w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.08), T(0.03), T(0.08))), btDynamic, pos = vec3(T(0), T(20), T(0)), mass = T(1.2)))
  var sys = AeroSystem[T](wind: noWind[T], groundY: T(0), rho: isaDensity(T(0)))
  let rs = defaultRotor[T]()
  let arm = T(0.25)
  let offs = [vec3(arm, T(0.03), arm), vec3(arm, T(0.03), -arm), vec3(-arm, T(0.03), arm), vec3(-arm, T(0.03), -arm)]
  let spins = [T(1), T(-1), T(-1), T(1)]
  for i in 0 ..< 4:
    let sc = if spins[i] > T(0): T(1.05) else: T(1.0)
    sys.attachments.add(AeroAttachment[T](kind: akRotor, body: body, rotor: rs, omega: spins[i] * T(200) * scale * sc, hubOffset: offs[i]))
  let dt = T(1.0/240.0)
  for k in 1 .. 480:
    applyAero(sys, w, dt)
    w.step(dt)
  w.bodyAngVel(body).y

proc runGliderOrder[T: SomeFloat](so: SolveOrder; threads: int): uint64 =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.80665), T(0))
  cfg.substeps = 4
  cfg.solveOrder = so
  var w = initWorld[T](cfg)
  let body = w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.6), T(0.06), T(1.5))), btDynamic, pos = vec3(T(0), T(500), T(0)), mass = T(10)))
  for i in 0 ..< 12:
    let bb = w.createBody(defaultBodyDef[T](sphereShape(T(0.05)), btDynamic, pos = vec3(T(50 + 3*i), T(300), T(0)), mass = T(0.2)))
    discard w.setBodyLinVel(bb, vec3(T(10), T(0), T(3)))
    discard w.setBodyAngVel(bb, vec3(T(0), T(100), T(0)))
  var sys = AeroSystem[T](wind: noWind[T], groundY: T(-1e9), rho: isaDensity(T(0)))
  let polar = AirfoilPolar[T](clAlpha: T(2 * PI), alphaZero: T(0), alphaStall: T(15 * PI / 180),
    cd0: T(0.0), cm0: T(0), aspectRatio: T(8), oswaldE: T(0.9))
  var wing = AeroAttachment[T](kind: akWingStrips, body: body, span: T(3.0), chord: T(0.375), nStrips: 24,
    polar: polar, tailArm: T(0.9), tailArea: T(0.25), tailSlope: T(3.5), tailIncidence: T(-7 * PI / 180), wagner: true)
  wing.wagY1 = newSeq[T](24)
  wing.wagY2 = newSeq[T](24)
  sys.attachments.add(wing)
  let rs = defaultRotor[T]()
  let q = w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.08), T(0.03), T(0.08))), btDynamic, pos = vec3(T(-50), T(400), T(0)), mass = T(1.2)))
  for i in 0 ..< 4:
    sys.attachments.add(AeroAttachment[T](kind: akRotor, body: q, rotor: rs, omega: (if i mod 2 == 0: T(46) else: T(-46)), hubOffset: vec3(T(0.25), T(0.03), T(0.25))))
  discard w.setBodyRot(body, quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(0.12)))
  discard w.setBodyLinVel(body, vec3(T(15.8), T(0), T(0)))
  var pool: ForkJoinPool
  var pp: ptr ForkJoinPool = nil
  if threads > 0:
    pool = initForkJoinPool(threads)
    pp = addr pool
  let dt = T(1.0/120.0)
  for k in 1 .. 360:
    applyAero(sys, w, dt)
    stepAny(w, dt, pp)
    sys.time += dt
  var h = initStateHasher()
  h.updateUint64(w.worldStateHash())
  h.updateUint64(aeroHash(sys))
  h.finish()

proc runAll[T: SomeFloat](label: string) =
  echo "================ ", label, " ================"
  runInflow[T](label)
  runRotor[T](label)
  echo "--- D1. 6-DoF glider in PhysicsWorld (", label, ") ---"
  for ti in [T(-7)]:
    let g = runGlider[T](4, 0, T(1.03), T(1.0/240.0), ti, false)
    echo fmt"tailInc={ti:.1f}deg: period={g.period:.4f}s crossings={g.crossings} yRange=[{g.minY:.2f},{g.maxY:.2f}] alphaMean={g.alphaMeanDeg:.3f}deg alphaStd={g.alphaStdDeg:.3f}deg pitchRange={g.pitchAmpDeg:.2f}deg finite={g.finite}"
  let rd = runRollDamping[T](4)
  echo fmt"roll damping: tauNum={rd.tauNum:.5f}s tauLin={rd.tauLin:.5f}s relErr={abs(rd.tauNum-rd.tauLin)/rd.tauLin:.3e} strip Clp={rd.clp:.5f}"
  echo "--- D2. Quadrotor (", label, ") ---"
  let rho = isaDensity(T(0))
  var st: InflowStats
  let hov = solveRotor(defaultRotor[T](), T(200), T(0), T(0), rho, stats = st)
  let scale = sqrt(T(1.2) * T(9.80665) / (T(4) * hov.thrust))
  echo fmt"hover thrust/rotor at 200 rad/s = {hov.thrust:.4f} N; trim rpmScale = {scale:.5f} (omega={T(200)*scale:.3f} rad/s)"
  for thr in [0, 1, 4, 8]:
    let q = runQuad[T](thr, T(20), scale, 4, false, 240 * 5, T(1.0/240.0))
    echo fmt"hover 5s threads={thr}: y={q.y:.5f} vy={q.vy:.6f} yawRate={q.yawRate:.3e} hash={q.hash:016X}"
  for (zg, ge) in [(T(0.30), true), (T(0.30), false), (T(3.0), true)]:
    let q = runQuad[T](0, zg, scale, 4, ge, 240 * 2, T(1.0/240.0))
    echo fmt"start z={zg} groundEffect={ge}: y(2s)={q.y:.5f} vy={q.vy:.5f} lastThrust/rotor={q.thrust:.4f}"
  let qy = runQuadYaw[T](scale)
  echo fmt"yaw imbalance (CW rotors x1.05): yawRate(2s)={qy:.5f} rad/s"
  for so in [soCanonical, soColoredScalar, soColoredSimd]:
    var line = fmt"glider order={so}: S={runGliderOrder[T](so, 0):016X}"
    for thr in [1, 4, 8]:
      line.add(fmt" T{thr}={runGliderOrder[T](so, thr):016X}")
    echo line
  runAlloc[T](label)
  echo "--- D3. Magnus ball (", label, ") ---"
  let bS = runBall[T](0, vec3(T(0), T(250), T(0)), true, 120, T(1.0/240.0))
  let bN = runBall[T](0, vec3(T(0), T(250), T(0)), false, 120, T(1.0/240.0))
  let bNeg = runBall[T](0, vec3(T(0), T(-250), T(0)), true, 120, T(1.0/240.0))
  echo fmt"spin +y: pos=({bS.pos.x:.3f},{bS.pos.y:.3f},{bS.pos.z:.4f}) | noMagnus z={bN.pos.z:.4f} | spin -y z={bNeg.pos.z:.4f}"
  for (rr, mm) in [(T(0.0366), T(0.145)), (T(0.005), T(0.001)), (T(0.0005), T(1e-6)), (T(0.1), T(5.0))]:
    let tv = runTerminal[T](rr, mm)
    echo fmt"terminal velocity r={rr} m={mm}: num={tv.vNum:.5f} ref={tv.vRef:.5f} relErr={abs(tv.vNum-tv.vRef)/tv.vRef:.3e} Re={tv.re:.4e}"

when isMainModule:
  runAll[float64]("float64")
  runAll[float32]("float32")
