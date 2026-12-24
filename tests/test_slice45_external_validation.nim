## Build Slice 45: External Validation, Curve-Validation Widget & PBF Lattice Helpers
##
## Gates verified in BOTH float64 and float32:
##   S45-1: universal-curve-validation-nim API, edge cases & zero steady-state allocations
##   S45-2: SimBenchmark Bowling Ball sliding-to-rolling & Rolling Circular Friction Cone
##   S45-3: SimBenchmark Elastic Bouncing energy conservation & multi-dt convergence
##   S45-4: External scipy DOP853 Double Pendulum (Featherstone ABA RK4 & PhysicsWorld hinges)
##   S45-5: External scipy DOP853 Heavy Symmetric Lagrange Spinning Top (gmSplitting vs gmImplicitEuler)
##   S45-6: Martin & Moyce (1952) Dam Break (n^2=2, n^2=1) & Hydrostatic Closed-Tank Settling
##   S45-7: Adversarial PBF multi-kernel, multi-supportScale, multi-scale & f64/f32 parity sweep

import std/[unittest, math, strformat]
import nim_physics

# --- S45-1: universal-curve-validation-nim ---
proc runS45_1[T: SomeFloat](tag: string) =
  let raw = [
    DataPoint[T](x: T(3.0), y: T(3.90)),
    DataPoint[T](x: T(1.0), y: T(1.44)),
    DataPoint[T](x: T(2.0), y: T(2.52)),
    DataPoint[T](x: T(0.0), y: T(1.00)),
  ]
  let curve = initReferenceCurve(raw)
  check curve.points.len == 4
  check curve.points[0].x == T(0.0)
  check curve.points[3].x == T(3.0)

  # Knots, interior interpolation, and endpoint clamping
  check abs(evalCurve(curve, T(-0.5)) - T(1.00)) < T(1e-6)
  check abs(evalCurve(curve, T(0.0)) - T(1.00)) < T(1e-6)
  check abs(evalCurve(curve, T(1.5)) - T(1.98)) < T(1e-5)
  check abs(evalCurve(curve, T(2.0)) - T(2.52)) < T(1e-6)
  check abs(evalCurve(curve, T(4.0)) - T(3.90)) < T(1e-6)

  # Asymmetric relative tolerance validation
  let samples = [
    DataPoint[T](x: T(1.0), y: T(1.50)),
    DataPoint[T](x: T(2.0), y: T(2.55)),
    DataPoint[T](x: T(3.0), y: T(4.00)),
  ]
  let m = validateAgainstCurve(samples, curve, minRelTol = T(-0.05), maxRelTol = T(0.10))
  check m.count == 3
  check m.inBandCount == 3
  check m.allInBand
  check m.maxRelErr < T(0.05)

  # Convergence order estimation: p = 1.0 and p = 2.0
  let hs = [T(0.08), T(0.04), T(0.02), T(0.01)]
  let e1 = [T(0.16), T(0.08), T(0.04), T(0.02)]
  let e2 = [T(0.064), T(0.016), T(0.004), T(0.001)]
  let fit1 = estimateConvergenceOrder(hs, e1)
  let fit2 = estimateConvergenceOrder(hs, e2)
  check fit1.validPoints == 4
  check abs(fit1.order - T(1.0)) < T(1e-4)
  check fit1.rSquared > T(0.9999)
  check fit2.validPoints == 4
  check abs(fit2.order - T(2.0)) < T(1e-4)
  check fit2.rSquared > T(0.9999)

  # Error handling
  expect(ValueError):
    discard initReferenceCurve(newSeq[DataPoint[T]]())
  expect(ValueError):
    discard initReferenceCurve([
      DataPoint[T](x: T(1.0), y: T(1.0)),
      DataPoint[T](x: T(1.0), y: T(2.0)),
    ])

  # Zero-alloc hot-path verification over 1,000 calls
  when defined(nimAllocStats):
    let a0 = getAllocStats()
    var acc = T(0)
    for _ in 0 ..< 1000:
      let mm = validateAgainstCurve(samples, curve, T(-0.05), T(0.10))
      let ff = estimateConvergenceOrder(hs, e1)
      acc += mm.l2 + ff.order
    let diff = getAllocStats() - a0
    check acc > T(0)
    check $diff == "(allocCount: 0, deallocCount: 0)"
    echo fmt"  [S45-1 {tag}] 1000 calls allocs={diff}, p1={fit1.order:.4f}, p2={fit2.order:.4f}"

# --- S45-2: SimBenchmark Bowling Ball & Rolling Circular Friction Cone ---
proc runS45_2[T: SomeFloat](tag: string) =
  # Part A: Bowling Ball Sliding-to-Rolling
  block:
    let g = T(9.81)
    let v0 = T(6.0)
    let r = T(0.108)
    let mu = T(0.2)
    let dt = T(1.0 / 240.0)

    let tRollExact = (T(2) * v0) / (T(7) * mu * g)
    let vRollExact = (T(5) * v0) / T(7)
    let wRollExact = vRollExact / r

    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), -g, T(0))
    cfg.substeps = 4
    cfg.enableSleeping = false
    var w = initWorld[T](cfg)

    var fl = defaultBodyDef[T](boxShape(vec3(T(50), T(0.5), T(50))), btStatic, pos = vec3(T(0), T(-0.5), T(0)))
    fl.friction = mu
    fl.restitution = T(0)
    discard w.createBody(fl)

    var bDef = defaultBodyDef[T](sphereShape(r), btDynamic, pos = vec3(T(0), r, T(0)), mass = T(7.0))
    bDef.linVel = vec3(v0, T(0), T(0))
    bDef.friction = mu
    bDef.restitution = T(0)
    let bh = w.createBody(bDef)

    var tRollMeas = T(-1)
    let totalSteps = int(round(1.5 / float64(dt)))
    for s in 1 .. totalSteps:
      w.step(dt)
      let vx = w.bodyLinVel(bh).x
      let wz = -w.bodyAngVel(bh).z # rolling +x => angVel.z < 0
      if tRollMeas < T(0) and abs(vx - r * wz) < T(0.02):
        tRollMeas = T(s) * dt

    let vFinal = w.bodyLinVel(bh).x
    let wFinal = -w.bodyAngVel(bh).z
    let errT = abs(tRollMeas - tRollExact) / tRollExact
    let errV = abs(vFinal - vRollExact) / vRollExact
    let errW = abs(wFinal - wRollExact) / wRollExact
    echo fmt"  [S45-2A {tag}] Bowling: tRoll={tRollMeas:.4f} (err={errT*100:.3f}%), v={vFinal:.4f} (err={errV*100:.3f}%), w={wFinal:.4f} (err={errW*100:.3f}%)"
    check errT < T(0.01)
    check errV < T(0.005)
    check errW < T(0.005)

  # Part B: SimBenchmark Rolling Test (isotropic circular friction cone at 45 deg)
  block:
    let g = T(9.81)
    let dt = T(0.001)
    let mBox = T(10.0)
    let mBall = T(1.0)
    let nBalls = 25
    let muGround = T(0.4)
    let muBall = T(0.8)
    let forceMag = T(150.0)
    let fDiag = forceMag / sqrt(T(2.0))

    let aBoxExact = (forceMag - muGround * (mBox + T(nBalls) * mBall) * g) / (mBox + T(nBalls) * mBall * (T(2) / T(7)))
    let aBallExact = (T(2) / T(7)) * aBoxExact

    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), -g, T(0))
    cfg.substeps = 4
    cfg.enableSleeping = false
    var w = initWorld[T](cfg, initialBodyCap = 40)

    var fl = defaultBodyDef[T](boxShape(vec3(T(50), T(0.5), T(50))), btStatic, pos = vec3(T(0), T(-0.5), T(0)))
    fl.friction = muGround
    fl.restitution = T(0)
    discard w.createBody(fl)

    # Box has friction = muGround; note pair friction is sqrt(muA * muB) in solver, so set ball friction accordingly
    let boxHalf = vec3(T(2.0), T(0.25), T(2.0))
    var boxDef = defaultBodyDef[T](boxShape(boxHalf), btDynamic, pos = vec3(T(0), T(0.25), T(0)), mass = mBox)
    boxDef.friction = muGround
    boxDef.restitution = T(0)
    let boxH = w.createBody(boxDef)

    # To get effective ball-box friction = muBall = 0.8 under geometric mean sqrt(muBox * muBallAdj),
    # set muBallAdj = muBall^2 / muGround = 1.6 (no-slip rolling still holds easily since f_ball = 0.211 N << 7.85 N)
    let rBall = T(0.1)
    var ballHandles: seq[BodyHandle] = @[]
    for ix in 0 ..< 5:
      for iz in 0 ..< 5:
        let x = (T(ix) - T(2)) * T(0.6)
        let z = (T(iz) - T(2)) * T(0.6)
        var bd = defaultBodyDef[T](sphereShape(rBall), btDynamic, pos = vec3(x, T(0.5) + rBall, z), mass = mBall)
        bd.friction = (muBall * muBall) / muGround
        bd.restitution = T(0)
        ballHandles.add(w.createBody(bd))

    let steps = 1000 # 1.0 s
    let dir = vec3(T(1) / sqrt(T(2)), T(0), T(1) / sqrt(T(2)))
    for _ in 0 ..< steps:
      w.applyForce(boxH, vec3(fDiag, T(0), fDiag))
      w.step(dt)

    let vBox = dot(w.bodyLinVel(boxH), dir)
    var vBallSum = T(0)
    for bh in ballHandles:
      vBallSum += dot(w.bodyLinVel(bh), dir)
    let vBallAvg = vBallSum / T(nBalls)

    let errBox = abs(vBox - aBoxExact) / aBoxExact
    let errBall = abs(vBallAvg - aBallExact) / aBallExact
    echo fmt"  [S45-2B {tag}] SimBench Rolling: vBox={vBox:.5f} (exact={aBoxExact:.5f}, err={errBox*100:.3f}%), vBall={vBallAvg:.5f} (exact={aBallExact:.5f}, err={errBall*100:.3f}%)"
    check errBox < T(0.005)
    check errBall < T(0.005)

# --- S45-3: SimBenchmark Elastic Bouncing & Multi-dt Convergence ---
proc runS45_3[T: SomeFloat](tag: string) =
  let g = T(9.81)
  let m = T(10.0)
  let r = T(0.25)
  let h0 = T(2.0)
  let e0 = m * g * h0

  proc measureBounceEnergyErr(dt: T; substeps: int; specMargin: T; hz: T): tuple[relLoss: T, ef: T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), -g, T(0))
    cfg.substeps = substeps
    cfg.speculativeMargin = specMargin
    cfg.contactHertz = hz
    cfg.restitutionThreshold = T(0)
    cfg.enableSleeping = false
    var w = initWorld[T](cfg)

    var fl = defaultBodyDef[T](boxShape(vec3(T(10), T(0.5), T(10))), btStatic, pos = vec3(T(0), T(-0.5), T(0)))
    fl.friction = T(0)
    fl.restitution = T(1.0)
    discard w.createBody(fl)

    var bd = defaultBodyDef[T](sphereShape(r), btDynamic, pos = vec3(T(0), h0 + r, T(0)), mass = m)
    bd.friction = T(0)
    bd.restitution = T(1.0)
    let bh = w.createBody(bd)

    let nSteps = int(round(2.0 / float64(dt)))
    for _ in 0 ..< nSteps:
      w.step(dt)

    let p = w.bodyPos(bh)
    let v = w.bodyLinVel(bh)
    let ef = m * g * (p.y - r) + T(0.5) * m * lengthSq(v)
    ((e0 - ef) / e0, ef)

  # Standard SimBenchmark dt = 0.001 s with default solver settings
  let stdRes = measureBounceEnergyErr(T(0.001), 4, T(0.02), T(30.0))
  echo fmt"  [S45-3 {tag}] Elastic bounce dt=1e-3: Ef={stdRes.ef:.3f} vs E0={e0:.3f} (dE/E0={-stdRes.relLoss*100:.3f}%)"
  check abs(stdRes.relLoss) < T(0.01)
  check stdRes.ef <= e0 * T(1.0001)

  # Multi-dt convergence sweep with pure rigid-contact settings (hz=0, spec=0, sub=1)
  let dts = [T(1.0 / 240.0), T(1.0 / 500.0), T(1.0 / 1000.0)]
  var errs: array[3, T]
  for i in 0 ..< 3:
    let r = measureBounceEnergyErr(dts[i], 1, T(0.0), T(0.0))
    errs[i] = abs(r.relLoss)
    check r.ef <= e0 * T(1.0001)
  let fit = estimateConvergenceOrder(dts, errs)
  echo fmt"  [S45-3 {tag}] Convergence sweep: errs={[float64(errs[0]), float64(errs[1]), float64(errs[2])]}, p={fit.order:.3f}, R^2={fit.rSquared:.5f}"
  check fit.order > T(0.85) and fit.order < T(1.15)
  check fit.rSquared > T(0.99)

# --- S45-4: External scipy DOP853 Double Pendulum ---
proc runS45_4[T: SomeFloat](tag: string) =
  # Part A: Featherstone ABA RK4 (point-mass double pendulum m1=m2=1, L1=L2=1, th1=th2=pi/2)
  # scipy DOP853 (rtol=1e-13, atol=1e-14) at t = 2.0 s: th1 = -0.482971534, th2 = -1.324048712
  block:
    let g = vec3(T(0), T(-9.81), T(0))
    var art = initArticulation[T](floatingBase = false, basePos = zeroVec3[T]())
    let l0 = defaultArtLinkDef[T](-1'i32, ajFixed, T(0), zeroMat3[T]())
    discard art.addLink(l0)
    var l1 = ArtLinkDef[T](
      parent: 0'i32, jointKind: ajRevolute,
      axis: vec3(T(0), T(0), T(1)),
      xTree: identitySpatialTransform[T](),
      mass: T(1.0), com: vec3(T(0), T(-1.0), T(0)),
      inertiaCom: zeroMat3[T](),
    )
    discard art.addLink(l1)
    var l2 = ArtLinkDef[T](
      parent: 1'i32, jointKind: ajRevolute,
      axis: vec3(T(0), T(0), T(1)),
      xTree: SpatialTransform[T](E: identitySpatialTransform[T]().E, r: vec3(T(0), T(-1.0), T(0))),
      mass: T(1.0), com: vec3(T(0), T(-1.0), T(0)),
      inertiaCom: zeroMat3[T](),
    )
    discard art.addLink(l2)
    art.finalizeArticulation()
    art.q[0] = T(PI * 0.5)
    art.q[1] = T(0.0) # relative angle => absolute th2 = th1 + q1 = pi/2
    art.forwardKinematics()

    let dt = T(0.001)
    for _ in 0 ..< 2000:
      art.stepArticulationRk4(g, dt)

    let th1 = art.q[0]
    let th2 = art.q[0] + art.q[1]
    let ref1 = T(-0.482971534)
    let ref2 = T(-1.324048712)
    let err1 = abs(th1 - ref1)
    let err2 = abs(th2 - ref2)
    echo fmt"  [S45-4A {tag}] ABA RK4 DoublePend t=2s: err1={err1:.3e}, err2={err2:.3e}"
    when T is float64:
      check err1 < T(1e-8)
      check err2 < T(1e-8)
    else:
      check err1 < T(5e-4)
      check err2 < T(5e-4)

  # Part B: Maximal-Coordinate PhysicsWorld Hinge-Joint Double Pendulum
  # Uniform rods m1=m2=1, L1=L2=1, I_z=m*L^2/12, th1=th2=pi/2
  # scipy DOP853 (rtol=1e-13, atol=1e-14) at t=2.0s: th1 = -0.082758307, th2 = 0.407362075
  proc runMaximalPendulum(dt: T; hz: T): tuple[err1, err2: T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    cfg.enableSleeping = false
    var w = initWorld[T](cfg)

    let anchor = w.createStaticBox(vec3(T(0.05), T(0.05), T(0.05)), zeroVec3[T]())
    # Thin box with exact I_z = m*L^2/12: for box (hx, hy, hz), I_z = m*(hx^2 + hy^2)/3.
    # Choose hx = 0.5, hy = 1e-4 => I_z = m*(0.25)/3 = m/12 to 8+ digits!
    let rodShape = boxShape(vec3(T(0.5), T(1e-4), T(1e-4)))
    var r1Def = defaultBodyDef[T](rodShape, btDynamic, pos = vec3(T(0.5), T(0), T(0)), mass = T(1.0))
    var r2Def = defaultBodyDef[T](rodShape, btDynamic, pos = vec3(T(1.5), T(0), T(0)), mass = T(1.0))
    let r1 = w.createBody(r1Def)
    let r2 = w.createBody(r2Def)

    discard w.addJoint(hingeJointDef[T](
      anchor, r1,
      zeroVec3[T](), vec3(T(-0.5), T(0), T(0)),
      vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)),
      hertz = hz, dampingRatio = T(1.0), collideConnected = false,
    ))
    discard w.addJoint(hingeJointDef[T](
      r1, r2,
      vec3(T(0.5), T(0), T(0)), vec3(T(-0.5), T(0), T(0)),
      vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)),
      hertz = hz, dampingRatio = T(1.0), collideConnected = false,
    ))

    let nSteps = int(round(2.0 / float64(dt)))
    for _ in 0 ..< nSteps:
      w.step(dt)

    let u1 = rotate(w.bodyRot(r1), vec3(T(1), T(0), T(0)))
    let u2 = rotate(w.bodyRot(r2), vec3(T(1), T(0), T(0)))
    let th1 = arctan2(u1.x, -u1.y)
    let th2 = arctan2(u2.x, -u2.y)
    (abs(th1 - T(-0.082758307)), abs(th2 - T(0.407362075)))

  let res60 = runMaximalPendulum(T(1.0 / 240.0), T(60.0))
  echo fmt"  [S45-4B {tag}] Maximal DoublePend (dt=1/240, hz=60): err1={res60.err1:.3e}, err2={res60.err2:.3e}"
  check res60.err1 < T(5e-3)
  check res60.err2 < T(5e-3)

  # Convergence sweep under hz = 0
  let dts = [T(1.0 / 120.0), T(1.0 / 240.0), T(1.0 / 480.0)]
  var eTot: array[3, T]
  for i in 0 ..< 3:
    let rr = runMaximalPendulum(dts[i], T(0.0))
    eTot[i] = sqrt(rr.err1 * rr.err1 + rr.err2 * rr.err2)
  let fit = estimateConvergenceOrder(dts, eTot)
  echo fmt"  [S45-4B {tag}] Maximal hz=0 convergence: p={fit.order:.3f}, R^2={fit.rSquared:.5f}"
  check fit.order >= T(0.85) and fit.order <= T(1.15)
  check fit.rSquared > T(0.99)

# --- S45-5: External scipy DOP853 Heavy Symmetric Lagrange Spinning Top ---
proc runS45_5[T: SomeFloat](tag: string) =
  # I_pivot = (0.05, 0.05, 0.02), m = 1 kg, l = 0.2 m, th0 = 30 deg, wz = 50 rad/s, g = 9.81 along -Z
  # DOP853 reference at t = 2.0 s:
  #   e3 = (-0.480394548, +0.287601433, +0.828556874), Lz = 0.8660254038
  let iBody = vec3(T(0.05), T(0.05), T(0.02))
  let m = T(1.0)
  let l = T(0.2)
  let g = T(9.81)
  let th0 = T(PI / 6.0)
  let wz0 = T(50.0)
  let refE3 = vec3(T(-0.480394548), T(0.287601433), T(0.828556874))
  let lz0 = cos(th0) * iBody.z * wz0 # 0.8660254038

  proc runTop(mode: GyroMode; dt: T): tuple[e3Err, dLz: T] =
    var q = quatFromAxisAngle(vec3(T(1), T(0), T(0)), th0)
    var wWorld = rotate(q, vec3(T(0), T(0), wz0))
    let nSteps = int(round(2.0 / float64(dt)))
    let fGrav = vec3(T(0), T(0), -m * g)
    for _ in 0 ..< nSteps:
      let e3 = rotate(q, vec3(T(0), T(0), T(1)))
      let tau = cross(e3 * l, fGrav)
      stepRigidRotation(q, wWorld, iBody, tau, dt, mode)

    let e3End = rotate(q, vec3(T(0), T(0), T(1)))
    let wBodyEnd = rotate(conj(q), wWorld)
    let lBodyEnd = vec3(iBody.x * wBodyEnd.x, iBody.y * wBodyEnd.y, iBody.z * wBodyEnd.z)
    let lWorldEnd = rotate(q, lBodyEnd)
    (length(e3End - refE3), abs(lWorldEnd.z - lz0))

  let splitRes = runTop(gmSplitting, T(1.0 / 1000.0))
  let eulerRes = runTop(gmImplicitEuler, T(1.0 / 1000.0))
  let ratio = eulerRes.e3Err / max(splitRes.e3Err, T(1e-12))
  echo fmt"  [S45-5 {tag}] Lagrange Top dt=1/1000: gmSplitting |de3|={splitRes.e3Err:.3e} |dLz|={splitRes.dLz:.3e}, gmImplicitEuler |de3|={eulerRes.e3Err:.3e} (ratio={ratio:.1f}x)"
  check splitRes.e3Err < T(5e-3)
  check ratio > T(20.0)
  when T is float64:
    check splitRes.dLz < T(1e-9)
  else:
    check splitRes.dLz < T(1e-3)

# --- S45-6: Martin & Moyce (1952) Dam Break & Hydrostatic Settling ---
proc runS45_6[T: SomeFloat](tag: string) =
  # Published Martin & Moyce (1952) experimental n^2 = 2 surge front Z(T) = x_front / a
  let mmExpCurve = initReferenceCurve([
    DataPoint[T](x: T(0.0), y: T(1.00)),
    DataPoint[T](x: T(1.0), y: T(1.44)),
    DataPoint[T](x: T(1.5), y: T(1.95)),
    DataPoint[T](x: T(2.0), y: T(2.52)),
    DataPoint[T](x: T(2.5), y: T(3.20)),
    DataPoint[T](x: T(3.0), y: T(3.90)),
  ])

  let a = T(0.05715)
  let g = T(9.81)
  let grav = vec3(T(0), -g, T(0))

  proc runDamBreak(nSq: T; nx: int; tankLenFactor: T): tuple[
    samples: seq[DataPoint[T]],
    heights: seq[T],
    step1MaxSpd: T,
  ] =
    let sp = a / T(nx)
    let ny = int(round(float64(nSq))) * nx
    let nz = max(4, nx div 2)
    let h0 = nSq * a
    var cfg = defaultPbfConfig[T]()
    cfg.particleSpacing = sp
    cfg.supportScale = T(2.1)
    cfg.kernelKind = fkWendlandC2
    cfg.restDensity = T(1000.0)
    cfg.substeps = 2
    cfg.iterations = 4
    cfg.xsphViscosity = T(0.01)
    cfg.vorticityEps = T(0.0)
    var f = initPbfFluid[T](cfg, particleCap = nx * ny * nz + 16)
    f.normalizeLatticeParticleMass()
    let tank = sampleTankBoundary[T](
      zeroVec3[T](),
      vec3(tankLenFactor * a, T(2.5) * a, T(nz) * sp),
      sp,
      layers = 2,
    )
    f.setUniformStaticBoundaries(tank, f.particleMass)
    f.addFluidBox(zeroVec3[T](), nx, ny, nz)

    let dt = T(0.001)
    let tScale = sqrt(nSq * g / a)
    let targetTs = [T(1.0), T(1.5), T(2.0), T(2.5), T(3.0)]
    var nextIdx = 0
    var samples: seq[DataPoint[T]] = @[]
    var heights: seq[T] = @[]
    var step1Spd = T(0)

    let maxSteps = int(ceil(3.05 / (float64(dt) * float64(tScale))))
    for s in 1 .. maxSteps:
      f.step(dt)
      if s == 1:
        for v in f.vel:
          let spv = length(v)
          if spv > step1Spd: step1Spd = spv
      let tDim = T(s) * dt * tScale
      if nextIdx < targetTs.len and tDim >= targetTs[nextIdx]:
        var xMax = T(0)
        var yMax = T(0)
        for p in f.pos:
          if p.x > xMax: xMax = p.x
          if p.y > yMax: yMax = p.y
        samples.add(DataPoint[T](x: tDim, y: xMax / a))
        heights.add(yMax / h0)
        inc nextIdx
        if nextIdx == targetTs.len:
          break
    (samples, heights, step1Spd)

  # n^2 = 2 at nx = 8 and nx = 12
  for nx in [8, 12]:
    let res = runDamBreak(T(2.0), nx, T(4.5))
    let metrics = validateAgainstCurve(res.samples, mmExpCurve, minRelTol = T(-0.05), maxRelTol = T(0.20))
    echo fmt"  [S45-6 {tag}] DamBreak n^2=2 nx={nx}: inBand={metrics.inBandCount}/{metrics.count} maxSignedRel={metrics.maxSignedRelErr*100:.2f}% minSignedRel={metrics.minSignedRelErr*100:.2f}% step1MaxSpd={res.step1MaxSpd:.5f}"
    check metrics.count == 5
    check metrics.allInBand
    # Monotonic H(T) collapse and H(T) < 1.0
    check res.heights[0] < T(1.0)
    for i in 1 ..< res.heights.len:
      check res.heights[i] < res.heights[i - 1]
    # Step-1 maxSpd should be close to g*dt (0.00981 m/s), no velocity cannon!
    check res.step1MaxSpd < T(0.05)

  # n^2 = 1 with tankMax.x = 6.0 * a
  let res1 = runDamBreak(T(1.0), 8, T(6.0))
  check res1.samples.len == 5
  check res1.samples[^1].y > T(4.0) and res1.samples[^1].y < T(5.8)
  check res1.heights[0] < T(1.0) and res1.heights[^1] < res1.heights[0]
  check res1.step1MaxSpd < T(0.05)
  echo fmt"  [S45-6 {tag}] DamBreak n^2=1 nx=8: Z(3.0)={res1.samples[^1].y:.3f}, H(3.0)={res1.heights[^1]:.3f}, step1MaxSpd={res1.step1MaxSpd:.5f}"

  # Quiescent hydrostatic closed-tank settling (8x12x8 over 1.0 s)
  block:
    let sp = T(0.05)
    var cfg = defaultPbfConfig[T]()
    cfg.particleSpacing = sp
    cfg.supportScale = T(2.1)
    cfg.substeps = 2
    cfg.iterations = 4
    cfg.xsphViscosity = T(0.02)
    cfg.vorticityEps = T(0.0)
    var f = initPbfFluid[T](cfg, particleCap = 8 * 12 * 8 + 16)
    f.normalizeLatticeParticleMass()
    let tank = sampleTankBoundary[T](
      zeroVec3[T](),
      vec3(T(8) * sp, T(16) * sp, T(8) * sp),
      sp,
      layers = 2,
    )
    f.setUniformStaticBoundaries(tank, f.particleMass)
    f.addFluidBox(zeroVec3[T](), 8, 12, 8)
    let dt = T(1.0 / 120.0)
    for _ in 0 ..< 120:
      f.step(dt)
    var maxSpd = T(0)
    var yMax = T(0)
    for i in 0 ..< f.pos.len:
      let s = length(f.vel[i])
      if s > maxSpd: maxSpd = s
      if f.pos[i].y > yMax: yMax = f.pos[i].y
    echo fmt"  [S45-6 {tag}] Hydrostatic 8x12x8 (1.0s): maxSpd={maxSpd:.4f} m/s, yMax={yMax:.4f} m (ref=0.600 m)"
    check maxSpd < T(0.25)
    check yMax > T(0.52) and yMax < T(0.65)

# --- S45-7: Adversarial Parameter Sweep ---
proc runS45_7[T: SomeFloat](tag: string) =
  # Exact cubic lattice kernel sums at supportScale = 2.1
  let sW = computeCubicLatticeKernelSum[T](T(2.1), fkWendlandC2)
  let sC = computeCubicLatticeKernelSum[T](T(2.1), fkCubicSpline)
  let sP = computeCubicLatticeKernelSum[T](T(2.1), fkPoly6Spiky)
  check abs(sW - T(1.028097)) < T(1e-5)
  check abs(sC - T(1.002863)) < T(1e-5)
  check abs(sP - T(1.014802)) < T(1e-5)
  echo fmt"  [S45-7 {tag}] Lattice sums (2.1): Wendland={sW:.6f}, Cubic={sC:.6f}, Poly6={sP:.6f}"

  # Multi-kernel & multi-supportScale stability sweep
  let grav = vec3(T(0), T(-9.81), T(0))
  for kk in [fkWendlandC2, fkCubicSpline, fkPoly6Spiky]:
    for sc in [T(1.8), T(2.1), T(2.5)]:
      let sp = T(0.02)
      var cfg = defaultPbfConfig[T]()
      cfg.particleSpacing = sp
      cfg.supportScale = sc
      cfg.kernelKind = kk
      cfg.substeps = 2
      cfg.iterations = 3
      cfg.vorticityEps = T(0.0)
      var f = initPbfFluid[T](cfg, particleCap = 128)
      f.normalizeLatticeParticleMass()
      let tank = sampleTankBoundary[T](zeroVec3[T](), vec3(T(8) * sp, T(8) * sp, T(4) * sp), sp, layers = 2)
      f.setUniformStaticBoundaries(tank, f.particleMass)
      f.addFluidBox(zeroVec3[T](), 4, 4, 4)
      for _ in 0 ..< 15:
        f.step(T(0.002))
      var maxSpd = T(0)
      for i in 0 ..< f.pos.len:
        check classify(f.pos[i].x) notin {fcNan, fcInf, fcNegInf}
        check classify(f.pos[i].y) notin {fcNan, fcInf, fcNegInf}
        let spd = length(f.vel[i])
        if spd > maxSpd: maxSpd = spd
      check maxSpd < T(2.0)

  # Multi-scale sweep: laboratory (sp = 0.00714 m) vs meter-scale (sp = 0.10 m)
  for sp in [T(0.00714), T(0.10)]:
    var cfg = defaultPbfConfig[T]()
    cfg.particleSpacing = sp
    cfg.supportScale = T(2.1)
    cfg.substeps = 2
    cfg.iterations = 3
    cfg.vorticityEps = T(0.0)
    var f = initPbfFluid[T](cfg, particleCap = 128)
    f.normalizeLatticeParticleMass()
    let tank = sampleTankBoundary[T](zeroVec3[T](), vec3(T(8) * sp, T(8) * sp, T(4) * sp), sp, layers = 2)
    f.setUniformStaticBoundaries(tank, f.particleMass)
    f.addFluidBox(zeroVec3[T](), 4, 4, 4)
    f.step(T(0.001))
    var step1Max = T(0)
    for v in f.vel:
      let spd = length(v)
      if spd > step1Max: step1Max = spd
    check step1Max < T(0.06)

suite "Slice 45 — External Validation & Adversarial Suite [float64]":
  test "S45-1: universal-curve-validation-nim API, edge cases & zero-alloc":
    runS45_1[float64]("f64")
  test "S45-2: SimBenchmark Bowling Ball & Rolling Circular Friction Cone":
    runS45_2[float64]("f64")
  test "S45-3: SimBenchmark Elastic Bouncing & multi-dt convergence":
    runS45_3[float64]("f64")
  test "S45-4: External scipy DOP853 Double Pendulum (ABA RK4 & PhysicsWorld)":
    runS45_4[float64]("f64")
  test "S45-5: External scipy DOP853 Heavy Symmetric Lagrange Spinning Top":
    runS45_5[float64]("f64")
  test "S45-6: Martin & Moyce (1952) Dam Break & Hydrostatic Settling":
    runS45_6[float64]("f64")
  test "S45-7: Adversarial PBF multi-kernel, multi-supportScale & multi-scale sweep":
    runS45_7[float64]("f64")

suite "Slice 45 — External Validation & Adversarial Suite [float32]":
  test "S45-1: universal-curve-validation-nim API, edge cases & zero-alloc":
    runS45_1[float32]("f32")
  test "S45-2: SimBenchmark Bowling Ball & Rolling Circular Friction Cone":
    runS45_2[float32]("f32")
  test "S45-3: SimBenchmark Elastic Bouncing & multi-dt convergence":
    runS45_3[float32]("f32")
  test "S45-4: External scipy DOP853 Double Pendulum (ABA RK4 & PhysicsWorld)":
    runS45_4[float32]("f32")
  test "S45-5: External scipy DOP853 Heavy Symmetric Lagrange Spinning Top":
    runS45_5[float32]("f32")
  test "S45-6: Martin & Moyce (1952) Dam Break & Hydrostatic Settling":
    runS45_6[float32]("f32")
  test "S45-7: Adversarial PBF multi-kernel, multi-supportScale & multi-scale sweep":
    runS45_7[float32]("f32")
