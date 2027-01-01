## S86-1: Naya et al. 2011 rod and cylinder, in 3D. Included by test_slice86_hydraulic.nim.
## Independent reduced-coordinate reference (no engine calls).

type NayaRef = object
  samples: seq[array[3, float]] # s, p1, p2 at the end of each 240 Hz frame
  kappa0, p1, p2: float

const nayaDead = 1e-9

func nayaOrif(a, dp: float): float {.inline.} =
  0.67 * a * sqrt(2.0 / 850.0) * dp / sqrt(sqrt(dp * dp + 1e8))

func nayaGeo(th: float): tuple[s, j: float] {.inline.} =
  let dx = 0.5 * cos(th) - sqrt(3.0) / 2
  let dy = 0.5 * sin(th)
  let s = sqrt(dx * dx + dy * dy)
  (s, (dx * (-0.5 * sin(th)) + dy * (0.5 * cos(th))) / s)

func nayaKappa(k0, t: float): float =
  if t < 2.0: k0 elif t < 6.0: k0 - 0.01 else: k0 + 0.01

func nayaDeriv(x: array[4, float]; k: float): array[4, float] {.inline.} =
  let (s, j) = nayaGeo(x[0])
  let sd = j * x[1]
  let ai = 0.0005 * k
  let ao = 0.0005 * (1.0 - k)
  let q1 = nayaOrif(ai, 7.6e6 - x[2]) - nayaOrif(ao, x[2] - 0.1e6)
  let q2 = nayaOrif(ao, 7.6e6 - x[3]) - nayaOrif(ai, x[3] - 0.1e6)
  let f = (x[3] - x[2]) * 0.0065 - 1e5 * sd
  let tau = -9.81 * cos(x[0]) * 350.0
  var d1 = 1.2e9 / (0.0065 * (0.721 - s) + nayaDead) * (0.0065 * sd + q1)
  var d2 = 1.2e9 / (0.0065 * (s - 0.279) + nayaDead) * (-0.0065 * sd + q2)
  if x[2] <= 0 and d1 < 0: d1 = 0
  if x[3] <= 0 and d2 < 0: d2 = 0
  [x[1], (tau + j * f) / (200.0 / 3.0 + 250.0), d1, d2]

proc nayaEquilibrium(): NayaRef =
  let (_, j) = nayaGeo(PI / 6)
  let dp = 9.81 * cos(PI / 6) * 350.0 / (j * 0.0065)
  var lo = 0.1e6 + 1.0
  var hi = 7.6e6 - dp - 1.0
  # Zero net flow in both chambers for the same regularized orifice law the simulation uses.
  for _ in 0 ..< 200:
    let p1 = 0.5 * (lo + hi)
    let p2 = p1 + dp
    let r = nayaOrif(1.0, p1 - 0.1e6) / nayaOrif(1.0, 7.6e6 - p1)
    let f2 = nayaOrif(1.0, 7.6e6 - p2) - r * nayaOrif(1.0, p2 - 0.1e6)
    if f2 > 0: lo = p1 else: hi = p1
  result.p1 = 0.5 * (lo + hi)
  result.p2 = result.p1 + dp
  let r = nayaOrif(1.0, result.p1 - 0.1e6) / nayaOrif(1.0, 7.6e6 - result.p1)
  result.kappa0 = r / (1 + r)

proc nayaReference(): NayaRef =
  result = nayaEquilibrium()
  var x = [PI / 6, 0.0, result.p1, result.p2]
  const per = 4167                  # 1/(240*4167) < 1e-6, lands exactly on every frame
  const h = 1.0 / (240.0 * float(per))
  result.samples = newSeq[array[3, float]](2400)
  for i in 0 ..< 2400:
    let k = nayaKappa(result.kappa0, float(i) / 240.0)
    for _ in 0 ..< per:
      let k1 = nayaDeriv(x, k)
      var y: array[4, float]
      for d in 0..3: y[d] = x[d] + h / 2 * k1[d]
      let k2 = nayaDeriv(y, k)
      for d in 0..3: y[d] = x[d] + h / 2 * k2[d]
      let k3 = nayaDeriv(y, k)
      for d in 0..3: y[d] = x[d] + h * k3[d]
      let k4 = nayaDeriv(y, k)
      for d in 0..3: x[d] += h / 6 * (k1[d] + 2 * k2[d] + 2 * k3[d] + k4[d])
    result.samples[i] = [nayaGeo(x[0]).s, x[2], x[3]]

proc testNaya[T](label: string; pool: ptr ForkJoinPool; rf: NayaRef; theta = 0.6; fault: uint8 = 0) =
  ## The benchmark pin is ideal: a rigid hinge (hertz = 0) needs converged iterations.
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 4
  cfg.velocityIterations = 8
  var w = initWorld[T](cfg)
  # One body with the exact mass, centre of mass and inertia of a 1 m, 200 kg rod
  # plus a 250 kg tip mass. The box is inertia-equivalent; collisions are off.
  let com = 350.0 / 450.0
  let iCom = 200.0 / 3.0 + 250.0 - 450.0 * com * com
  let thick = 0.02
  let len = sqrt(12.0 * iCom / 450.0 - thick * thick)
  let th0 = PI / 6
  let ground = w.createBoxBody(vec3(T(0.1), T(0.1), T(0.1)), zeroVec3[T](), T(0), btStatic,
    collisionLayer = 0'u32, collisionMask = 0'u32)
  let rot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(th0))
  let body = w.createBoxBody(vec3(T(len / 2), T(thick / 2), T(thick / 2)),
    vec3(T(com * cos(th0)), T(com * sin(th0)), T(0)), T(450), btDynamic, rot,
    collisionLayer = 0'u32, collisionMask = 0'u32)
  let z = vec3(T(0), T(0), T(1))
  discard w.addJoint(hingeJointDef(ground, body, zeroVec3[T](), vec3(T(-com), T(0), T(0)), z, z, hertz = T(0)))
  # The reference's chamber 2 expands with the cylinder length, so it is engine chamber A.
  let d = HydraulicCylinderDef[T](bodyA: ground, bodyB: body,
    anchorA: vec3(T(sqrt(3.0) / 2), T(0), T(0)), anchorB: vec3(T(0.5 - com), T(0), T(0)),
    boreArea: T(0.0065), rodSideArea: T(0.0065), closedLength: T(0.279), stroke: T(0.442),
    deadVolumeA: T(nayaDead), deadVolumeB: T(nayaDead), bulkModulus: T(1.2e9),
    viscousFriction: T(1e5), theta: T(theta), initialPressureA: T(rf.p2), initialPressureB: T(rf.p1))
  var valve = defaultValve[T](T(0.0005))
  valve.openCenter = true
  var supply = defaultSupply[T](T(7.6e6))
  supply.tankPressure = T(0.1e6)
  let cyl = w.addHydraulicCylinder(d, valve, supply)
  if fault != 0'u8: w.plantHydraulicFault(cyl, fault)
  let dt = T(1) / T(240)
  let s0 = nayaGeo(th0).s
  var maxS, maxP, hold, maxPin = 0.0
  var finite = true
  var atS, atP = 0.0
  for i in 0 ..< 2400:
    let k = nayaKappa(rf.kappa0, float(i) / 240.0)
    discard w.setValveCommand(cyl, T(1.0 - 2.0 * k))
    if pool == nil: w.step(dt) else: w.stepParallel(dt, pool[])
    let t = float(i + 1) / 240.0
    let st = w.hydraulicState(cyl)
    let p = w.bodyPos(body)
    let q = w.bodyRot(body)
    let mid = p + rotate(q, vec3(T(0.5 - com), T(0), T(0)))
    let pin = p + rotate(q, vec3(T(-com), T(0), T(0)))
    let s = float(length(mid - d.anchorA))
    let eS = abs(s - rf.samples[i][0])
    let eP = max(abs(float(st.pressureB) - rf.samples[i][1]), abs(float(st.pressureA) - rf.samples[i][2]))
    if classify(s) in {fcNan, fcInf} or classify(eP) in {fcNan, fcInf}:
      finite = false
      break
    maxPin = max(maxPin, float(length(pin)))
    if i < 480: hold = max(hold, abs(s - s0))
    var near = false
    for sw in [2.0, 6.0]:
      if t >= sw - 1e-9 and t < sw + 0.02 - 1e-9: near = true
    if not near:
      if eS > maxS: (maxS = eS; atS = t)
      if eP > maxP: (maxP = eP; atP = t)
  echo &"[{label}] S86-1 Naya theta={theta}: max|ds|={maxS*1000:.5f} mm (t={atS:.3f}) max|dp|={maxP/1000:.4f} kPa (t={atP:.3f}) hold={hold:.3e} m hinge={maxPin:.3e} m kappa0={rf.kappa0:.6f} s(10)={rf.samples[^1][0]:.6f}"
  let tolS = when T is float32: 0.5e-3 else: 0.1e-3
  let tolP = when T is float32: 50e3 else: 10e3
  expect(finite, &"{label} S86-1 non-finite")
  expect(maxS <= tolS, &"{label} S86-1 displacement {maxS}")
  expect(maxP <= tolP, &"{label} S86-1 pressure {maxP}")
  expect(hold <= 1e-6, &"{label} S86-1 equilibrium hold {hold}")
