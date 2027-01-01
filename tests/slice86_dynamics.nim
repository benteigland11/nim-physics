## S86-3 and S86-5. Included by test_slice86_hydraulic.nim.

type Rig[T] = object
  w: PhysicsWorld[T]
  b: BodyHandle
  c: HydraulicHandle

proc makeRig[T](m, beta, theta: float; x0 = 0.5; substeps = 4; friction = 2e4;
                fLoad = 50e3; relief = false; pFloor = 0.0; balanced = false): Rig[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = substeps
  cfg.velocityIterations = 2
  cfg.enableSleeping = false
  result.w = initWorld[T](cfg)
  result.b = result.w.createSphereBody(T(0.2), vec3(T(1.0 + x0), T(0), T(0)), T(m), btDynamic,
    identityQuat[T](), collisionLayer = 0'u32, collisionMask = 0'u32)
  var d = HydraulicCylinderDef[T](bodyA: InvalidBodyHandle, bodyB: result.b,
    anchorA: zeroVec3[T](), anchorB: zeroVec3[T](), boreArea: T(0.0126), rodSideArea: T(0.0069),
    closedLength: T(1), stroke: T(1), deadVolumeA: T(2e-4), deadVolumeB: T(2e-4),
    bulkModulus: T(beta), viscousFriction: T(friction), theta: T(theta),
    initialPressureA: T((fLoad + 2e6 * 0.0069) / 0.0126), initialPressureB: T(2e6))
  if balanced:
    d.initialPressureA = T(6e6)
    d.initialPressureB = T(6e6 * 0.0126 / 0.0069)
  var supply = defaultSupply[T](T(20e6))
  supply.cavitationPressure = T(pFloor)
  if relief:
    supply.reliefCrack = T(22e6)
    supply.reliefFull = T(24e6)
    supply.reliefArea = T(1e-4)
  result.c = result.w.addHydraulicCylinder(d, defaultValve[T](T(1.2e-4)), supply)

proc stepRig[T](r: var Rig[T]; dt: T; pool: ptr ForkJoinPool) {.inline.} =
  if pool == nil: r.w.step(dt) else: r.w.stepParallel(dt, pool[])

func fin(x: float): bool {.inline.} = classify(x) notin {fcNan, fcInf}

type FreqResult = object
  freqError, retained: float
  monotonic, finite: bool
  omegaH, frequency: float
  peaks: int

proc frequencyRun[T](pool: ptr ForkJoinPool; beta, m, theta, maxOmegaH: float; fault: uint8 = 0): FreqResult =
  let va = 0.0126 * 0.5 + 2e-4
  let vb = 0.0069 * 0.5 + 2e-4
  let omega = sqrt(beta * (0.0126 * 0.0126 / va + 0.0069 * 0.0069 / vb) / m)
  # 240 Hz frames; choose enough substeps for the requested omega*h.
  let nSub = max(4, int(ceil(omega / maxOmegaH / 240.0)))
  # Step every substep as its own frame so that every velocity sample is observable.
  let subHz = 240.0 * float(nSub)
  var r = makeRig[T](m, beta, theta, substeps = 1, friction = 0.0, balanced = true)
  if fault != 0'u8: r.w.plantHydraulicFault(r.c, fault)
  let amp0 = 0.0005
  let v0 = amp0 * omega
  discard r.w.setBodyLinVel(r.b, vec3(T(v0), T(0), T(0)))
  let h = 1.0 / subHz
  let dt = T(h)
  var crossings: seq[float]
  var peaks: seq[float]
  var prev = v0
  var prev2 = v0
  result.finite = true
  let n = int(round(2.0 * subHz))
  for i in 0 ..< n:
    r.stepRig(dt, pool)
    let v = float(r.w.bodyLinVel(r.b).x)
    let t = float(i + 1) * h
    if not fin(v):
      result.finite = false
      break
    if prev > 0 and v <= 0:
      let tc = t - h + h * prev / (prev - v)
      crossings.add tc
    # velocity extremum: parabola through three samples
    if i > 0 and ((prev > 0 and prev >= prev2 and prev > v) or (prev < 0 and prev <= prev2 and prev < v)):
      let den = prev2 - 2.0 * prev + v
      let correction = if den != 0: -0.125 * (prev2 - v) * (prev2 - v) / abs(den) else: 0.0
      peaks.add abs(prev) + abs(correction)
    prev2 = prev
    prev = v
  result.omegaH = omega * h
  if theta == 1.0 and crossings.len > 4:
    # The damped signal falls into round-off; report its frequency from the early cycles.
    crossings.setLen(4)
  if crossings.len >= 2:
    result.frequency = float(crossings.len - 1) / (crossings[^1] - crossings[0])
  result.freqError = abs(result.frequency - omega / (2.0 * PI)) / (omega / (2.0 * PI))
  result.peaks = peaks.len
  result.monotonic = true
  var last = v0
  for p in peaks:
    if p > last * (1.0 + 1e-4) + 1e-7: result.monotonic = false
    last = p
  if peaks.len > 0:
    result.retained = peaks[^1] / v0

proc testFrequency[T](label: string; pool: ptr ForkJoinPool; fault: uint8 = 0) =
  for (beta, m) in [(1.2e9, 2000.0), (0.3e9, 20000.0), (1.8e9, 500.0)]:
    let a = frequencyRun[T](pool, beta, m, 0.5, 0.15, fault)
    let b = frequencyRun[T](pool, beta, m, 1.0, 0.15, fault)
    echo &"[{label}] S86-3 beta={beta:.2e} m={m:.0f}: theta0.5 f={a.frequency:.4f} Hz err={a.freqError*100:.4f}% retained={a.retained:.4f} omegaH={a.omegaH:.4f}; theta1 f={b.frequency:.4f} Hz err={b.freqError*100:.4f}% retained={b.retained:.6f} monotonic={b.monotonic} peaks={b.peaks}"
    expect(a.finite and b.finite, &"{label} S86-3 non-finite")
    expect(a.omegaH <= 0.15 + 1e-12, &"{label} S86-3 omegaH")
    expect(a.freqError <= 0.005, &"{label} S86-3 frequency beta={beta}: {a.freqError}")
    expect(a.retained >= 0.9, &"{label} S86-3 theta 0.5 retained {a.retained}")
    expect(b.monotonic and b.retained < 0.9, &"{label} S86-3 theta 1 decay beta={beta}")

func cavProfile(t: float): float =
  if t < 0.5: 0.0 elif t < 0.8: 1.0 elif t < 0.9: -1.0 elif t < 2.0: 0.0 elif t < 2.3: -0.5 else: 0.0

type CavX = array[4, float]

func cavDeriv(x: CavX; u: float): CavX {.inline.} =
  ## Independent 20 t linear-cylinder equations (Note 344 P1).
  func q(a, dp: float): float {.inline.} =
    if a <= 0: 0.0
    else: 0.67 * a * sqrt(2.0 / 850.0) * dp / sqrt(sqrt(dp * dp + 1e8))
  let e = max(u, 0.0) * 1.2e-4
  let r = max(-u, 0.0) * 1.2e-4
  let qa = q(e, 20e6 - x[2]) - q(r, x[2] - 0.2e6)
  let qb = q(r, 20e6 - x[3]) - q(e, x[3] - 0.2e6)
  let xc = clamp(x[0], 0.0, 1.0)
  var da = 1.2e9 / (0.0126 * xc + 2e-4) * (qa - 0.0126 * x[1])
  var db = 1.2e9 / (0.0069 * (1.0 - xc) + 2e-4) * (qb + 0.0069 * x[1])
  if x[2] <= 0 and da < 0: da = 0
  if x[3] <= 0 and db < 0: db = 0
  [x[1], (x[2] * 0.0126 - x[3] * 0.0069 - 2e4 * x[1] - 50e3) / 20000.0, da, db]

proc cavReference(): seq[float] =
  var x: CavX = [0.5, 0.0, (50e3 + 2e6 * 0.0069) / 0.0126, 2e6]
  const per = 4167
  const h = 1.0 / (240.0 * float(per))
  result = newSeq[float](1200)
  for i in 0 ..< 1200:
    let u = cavProfile(float(i) / 240.0)
    for _ in 0 ..< per:
      let k1 = cavDeriv(x, u)
      var y: CavX
      for d in 0..3: y[d] = x[d] + h / 2 * k1[d]
      let k2 = cavDeriv(y, u)
      for d in 0..3: y[d] = x[d] + h / 2 * k2[d]
      let k3 = cavDeriv(y, u)
      for d in 0..3: y[d] = x[d] + h * k3[d]
      let k4 = cavDeriv(y, u)
      for d in 0..3: x[d] += h / 6 * (k1[d] + 2 * k2[d] + 2 * k3[d] + k4[d])
    result[i] = x[0]

proc cavRun[T](pool: ptr ForkJoinPool; reference: seq[float]; theta: float): tuple[err, errAll, minP: float; cavSteps: int; finite: bool] =
  var r = makeRig[T](20000, 1.2e9, theta, substeps = 4)
  let dt = T(1) / T(240)
  result.minP = Inf
  result.finite = true
  for i in 0 ..< reference.len:
    discard r.w.setValveCommand(r.c, T(cavProfile(float(i) / 240.0)))
    r.w.applyForce(r.b, vec3(T(-50e3), T(0), T(0)))
    r.stepRig(dt, pool)
    let st = r.w.hydraulicState(r.c)
    let x = float(r.w.bodyPos(r.b).x) - 1.0
    let p = min(float(st.pressureA), float(st.pressureB))
    if not (fin(x) and fin(float(st.pressureA)) and fin(float(st.pressureB))):
      result.finite = false
      break
    if st.cavitatingA or st.cavitatingB: inc result.cavSteps
    result.minP = min(result.minP, p)
    let t = float(i + 1) / 240.0
    var near = false
    for sw in [0.5, 0.8, 0.9, 2.0, 2.3]:
      if t >= sw - 1e-9 and t < sw + 0.02 - 1e-9: near = true
    let e = abs(x - reference[i])
    result.errAll = max(result.errAll, e)
    if not near: result.err = max(result.err, e)

proc testCavitation[T](label: string; pool: ptr ForkJoinPool; reference: seq[float]) =
  for theta in [0.5, 0.6]:
    let c = cavRun[T](pool, reference, theta)
    echo &"[{label}] S86-5 cavitation theta={theta}: max|dx|={c.err*1000:.4f} mm (all samples {c.errAll*1000:.4f} mm) minP={c.minP/1000:.3f} kPa cavitation frames={c.cavSteps}"
    expect(c.finite, &"{label} S86-5 cavitation non-finite")
    expect(c.minP >= 0.0, &"{label} S86-5 pressure below vapour {c.minP}")
    expect(c.cavSteps > 0, &"{label} S86-5 did not cavitate")
    expect(c.errAll <= 0.006, &"{label} S86-5 reversal error theta={theta}: {c.errAll}")

proc testRelief[T](label: string; pool: ptr ForkJoinPool) =
  var r = makeRig[T](2000, 1.2e9, 0.6, substeps = 4, relief = true)
  var closed = makeRig[T](2000, 1.2e9, 0.6, substeps = 4, relief = false)
  let dt = T(1) / T(240)
  var maxP, maxClosed = 0.0
  var finite = true
  var initialRelief = r.w.hydraulicLedger(r.c).reliefFlowVolume
  for i in 0 ..< 144:
    # 320 kN opposing load is applied at once to a cylinder with a closed valve.
    r.w.applyForce(r.b, vec3(T(-320e3), T(0), T(0)))
    closed.w.applyForce(closed.b, vec3(T(-320e3), T(0), T(0)))
    r.stepRig(dt, pool)
    closed.stepRig(dt, pool)
    let st = r.w.hydraulicState(r.c)
    let sc = closed.w.hydraulicState(closed.c)
    if not (fin(float(st.pressureA)) and fin(float(st.pressureB)) and fin(float(st.extension))):
      finite = false
      break
    maxP = max(maxP, max(float(st.pressureA), float(st.pressureB)))
    maxClosed = max(maxClosed, float(sc.pressureA))
  let flow = float(r.w.hydraulicLedger(r.c).reliefFlowVolume - initialRelief)
  let st = r.w.hydraulicState(r.c)
  echo &"[{label}] S86-5 relief: maxP={maxP/1e6:.4f} MPa finalA={float(st.pressureA)/1e6:.4f} MPa volume={flow*1000:.4f} L without relief={maxClosed/1e6:.4f} MPa"
  expect(finite, &"{label} S86-5 relief non-finite")
  expect(maxP >= 22e6, &"{label} S86-5 relief did not reach crack pressure")
  expect(flow > 0.0, &"{label} S86-5 no relief flow")
  expect(maxP <= 24e6 * 1.05, &"{label} S86-5 relief pressure {maxP}")

proc testEndStops[T](label: string; pool: ptr ForkJoinPool) =
  for direction in [1.0, -1.0]:
    let x0 = if direction > 0: 0.9 else: 0.1
    var r = makeRig[T](2000, 1.2e9, 0.6, x0 = x0, substeps = 4, fLoad = 0.0)
    let dt = T(1) / T(240)
    var penetration = 0.0
    var finite = true
    discard r.w.setValveCommand(r.c, T(direction))
    for i in 0 ..< 240:
      r.stepRig(dt, pool)
      let x = float(r.w.bodyPos(r.b).x) - 1.0
      if not fin(x):
        finite = false
        break
      penetration = max(penetration, max(-x, x - 1.0))
    let st = r.w.hydraulicState(r.c)
    let endX = float(st.extension)
    let energy = float(r.w.hydraulicLedger(r.c).endStopWork)
    echo &"[{label}] end stop direction={direction:.0f}: x={endX:.6f} m max penetration={penetration*1000:.5f} mm events={st.endStopEvents} absorbed={energy:.3f} J"
    expect(finite and penetration <= 0.001, &"{label} end stop penetration {penetration}")
    expect(st.endStopEvents > 0 and st.endStop == int32(direction), &"{label} end stop event")
    expect((if direction > 0: endX > 0.999 else: endX < 0.001), &"{label} did not reach end stop {endX}")
    # Reverse the valve: the rod must leave the stop.
    discard r.w.setValveCommand(r.c, T(-0.3 * direction))
    for i in 0 ..< 120: r.stepRig(dt, pool)
    let back = float(r.w.hydraulicState(r.c).extension)
    expect((if direction > 0: back < endX - 0.01 else: back > endX + 0.01), &"{label} end stop did not release: {endX} -> {back}")
