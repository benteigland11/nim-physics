## Build Slice 72 (vault Notes 285-288): variable-mass rigid body gate scenarios.
## Generic over T; every gate runs through PhysicsWorld.step / tryStep.
import std/[math]
import nim_physics

const G0* = 9.81

proc pick*[T](a64, a32: float64): float64 =
  when T is float32: a32 else: a64

proc v3*[T](x, y, z: float64): Vec3[T] = vec3(T(x), T(y), T(z))
proc f3*[T](v: Vec3[T]): array[3, float64] = [float64(v.x), float64(v.y), float64(v.z)]
proc n3*(a: array[3, float64]): float64 = sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2])
proc d3*(a, b: array[3, float64]): array[3, float64] = [a[0]-b[0], a[1]-b[1], a[2]-b[2]]
proc s3*(a, b: array[3, float64]): array[3, float64] = [a[0]+b[0], a[1]+b[1], a[2]+b[2]]
proc k3*(a: array[3, float64]; k: float64): array[3, float64] = [a[0]*k, a[1]*k, a[2]*k]
proc x3*(a, b: array[3, float64]): array[3, float64] =
  [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
proc dot3*(a, b: array[3, float64]): float64 = a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
proc qrot*(q: array[4, float64]; v: array[3, float64]): array[3, float64] =
  ## q = [x, y, z, w]
  let u = [q[0], q[1], q[2]]
  let t = k3(x3(u, v), 2.0)
  s3(s3(v, k3(t, q[3])), x3(u, t))
proc q4*[T](q: Quat[T]): array[4, float64] = [float64(q.x), float64(q.y), float64(q.z), float64(q.w)]
proc qconj*(q: array[4, float64]): array[4, float64] = [-q[0], -q[1], -q[2], q[3]]
proc finite*(x: float64): bool = x == x and x - x == 0.0

proc vmWorld*[T](gravity: Vec3[T]; substeps = 4; gyro = gmImplicitEuler): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = gravity
  cfg.substeps = substeps
  cfg.gyroMode = gyro
  initWorld[T](cfg)

proc vmBox*[T](w: var PhysicsWorld[T]; pos: Vec3[T]; linVel = zeroVec3[T](); angVel = zeroVec3[T]()): BodyHandle =
  ## Box (0.3, 0.5, 0.8): Ixx > Iyy > Izz, so the principal frame equals the authoring frame.
  let c = buildCompoundShape[T]([compoundChildInput(boxShape(v3[T](0.3, 0.5, 0.8)), mass = T(1))])
  result = w.createCompoundBody(c, btDynamic, pos, linVel = linVel, angVel = angVel)
  let q = w.bodyRot(result)
  doAssert abs(float64(q.w)) > 1.0 - 1e-6, "principal frame must equal the authoring frame"

proc tank*[T](center: Vec3[T]; axis: int; sign, radius, height, density, prop: float64;
              slosh = false; nu = 0.0): VmTankDesc[T] =
  VmTankDesc[T](centerBody: center, axis: axis, axisSign: T(sign), radius: T(radius), height: T(height),
                density: T(density), propMass: T(prop), slosh: slosh, kinViscosity: T(nu))

proc engine*[T](tankIdx: int; nozzle, axis: Vec3[T]; mdot, ve: float64; gmax = 0.0; grate = 0.0): VmEngineDesc[T] =
  VmEngineDesc[T](tank: tankIdx, nozzleBody: nozzle, axisBody: axis, mdotMax: T(mdot), exhaustVel: T(ve),
                  gimbalMax: T(gmax), gimbalRateMax: T(grate))

proc stepOk*[T](w: var PhysicsWorld[T]; dt: float64) =
  let d = w.tryStep(T(dt))
  doAssert d.fault == nfNone, "tryStep reported a numerical failure: " & $d.fault

# ---------------------------------------------------------------- S72-1
proc gateTsiolkovsky*[T](ratio, dt, burnTime: float64): tuple[relDv, relMass: float64; substeps: int] =
  let D = 10.0
  let prop = D * (ratio - 1.0)
  let r = 0.3
  let H = 1.0
  let dens = prop / (PI * r * r * H) * 1.05
  let mdot = prop / burnTime
  let ve = 2500.0
  var w = vmWorld[T](zeroVec3[T]())
  let b = w.vmBox(zeroVec3[T]())
  let a = w.addVariableMass(b, T(D), v3[T](0, 0, -0.05), v3[T](1, 1, 0.5),
    [tank[T](v3[T](0, 0, 0.2), 2, 1, r, H, dens, prop)],
    [engine[T](0, v3[T](0, 0, -1), v3[T](0, 0, 1), mdot, ve)])
  doAssert a.err == vmOk
  let m0 = float64(w.vehicleMass(a.handle))
  discard w.setEngineThrottle(a.handle, 0, T(1))
  let steps = min(max(1, int(0.8 * burnTime / dt)), 2400)
  for i in 0 ..< steps: w.stepOk(dt)
  let m1 = float64(w.vehicleMass(a.handle))
  let vz = float64(w.arena.getState(b).linVel.z)
  let expect = ve * ln(m0 / m1)
  result.relDv = abs(vz - expect) / expect
  result.relMass = abs(m1 - (m0 - mdot * float64(steps) * dt)) / m0
  result.substeps = steps * w.cfg.substeps

proc gateBurnout*[T](): tuple[massErr, propLeft, relDv, coastDv: float64] =
  ## Burnout inside one substep (97.25 substeps of propellant at dt = 1/240, 4 substeps).
  let D = 10.0
  let prop = 15.0
  let ve = 2500.0
  let burn = 97.25 / 960.0
  var w = vmWorld[T](zeroVec3[T]())
  let b = w.vmBox(zeroVec3[T]())
  let a = w.addVariableMass(b, T(D), v3[T](0, 0, 0), v3[T](1, 1, 0.5),
    [tank[T](v3[T](0, 0, 0.2), 2, 1, 0.3, 1.0, prop / (PI * 0.09) * 1.05, prop)],
    [engine[T](0, v3[T](0, 0, -1), v3[T](0, 0, 1), prop / burn, ve)])
  doAssert a.err == vmOk
  let m0 = float64(w.vehicleMass(a.handle))
  discard w.setEngineThrottle(a.handle, 0, T(1))
  for i in 0 ..< 30: w.stepOk(1.0 / 240.0)
  let vb = float64(w.arena.getState(b).linVel.z)
  for i in 0 ..< 30: w.stepOk(1.0 / 240.0)
  let vz = float64(w.arena.getState(b).linVel.z)
  result.massErr = abs(float64(w.vehicleMass(a.handle)) - D) / D
  result.propLeft = float64(w.propellantMass(a.handle, 0))
  let expect = ve * ln(m0 / D)
  result.relDv = abs(vz - expect) / expect
  result.coastDv = abs(vz - vb)

# ---------------------------------------------------------------- S72-2 / S72-8b ledger
proc momentaRel*[T](w: PhysicsWorld[T]; h: VariableMassHandle; P0, L0: array[3, float64]): tuple[lin, ang: float64] =
  let vm = w.vehicleMomentum(h)
  let lg = w.exhaustLedger(h)
  let P = s3(f3(vm.linMom), f3(lg.linMom))
  let L = s3(f3(vm.angMomOrigin), f3(lg.angMomOrigin))
  let sP = max(max(n3(f3(lg.linMom)), n3(P0)), n3(f3(vm.linMom)))
  # Angular scale includes |c| |p|, the magnitude the origin moment cross(c, p) is rounded at
  # (a body that has flown km at km/s in f32 cannot hold origin moments below that).
  let c = f3(w.bodyPos(w.variableMassVehicle(h).body))
  let sL = max(max(max(n3(f3(lg.angMomOrigin)), n3(L0)), n3(f3(vm.angMomOrigin))), n3(c) * n3(f3(vm.linMom)))
  (n3(d3(P, P0)) / sP, n3(d3(L, L0)) / sL)

proc gateLedger*[T](slosh: bool): tuple[relLin, relAng, feedRatio, burned: float64] =
  ## Gimballed off-axis nozzles, off-centre tanks, spinning body, no gravity, 2,000 substeps.
  ## Planar (all torques about z, z principal) so the base integrator conserves L exactly.
  var w = vmWorld[T](zeroVec3[T]())
  let b = w.vmBox(v3[T](1.0, 0.5, 0.0), v3[T](0.2, -0.1, 0), v3[T](0, 0, 0.3))
  let a = w.addVariableMass(b, T(40), v3[T](0.02, 0, 0), v3[T](3, 2.5, 1.5),
    [tank[T](v3[T](0.35, 0, 0), 0, 1, 0.2, 0.6, 800, 60, slosh),
     tank[T](v3[T](-0.3, 0, 0), 0, 1, 0.18, 0.5, 800, 40, slosh)],
    [engine[T](0, v3[T](-0.9, 0.08, 0), v3[T](1, 0, 0), 15, 300, 0.1, 0.5),
     engine[T](1, v3[T](-0.9, -0.05, 0), v3[T](1, 0, 0), 10, 280, 0.1, 0.5)])
  doAssert a.err == vmOk
  let veh = w.variableMassVehicle(a.handle)
  var zAxis: array[2, bool]
  for e in 0 .. 1:
    zAxis[e] = abs(float64(veh.engines[e].a1.z)) > 0.99
    doAssert zAxis[e] or abs(float64(veh.engines[e].a2.z)) > 0.99
  let m0 = float64(w.vehicleMass(a.handle))
  let vm0 = w.vehicleMomentum(a.handle)
  let P0 = f3(vm0.linMom)
  let L0 = f3(vm0.angMomOrigin)
  for e in 0 .. 1: discard w.setEngineThrottle(a.handle, e, T(1))
  proc cmd(w: var PhysicsWorld[T]; e: int; ang: float64) =
    if zAxis[e]: discard w.setEngineGimbal(a.handle, e, T(ang), T(0))
    else: discard w.setEngineGimbal(a.handle, e, T(0), T(ang))
  w.cmd(0, 0.08); w.cmd(1, -0.06)
  for s in 0 ..< 500:
    if s == 250: w.cmd(0, -0.05); w.cmd(1, 0.04)
    w.stepOk(1.0 / 240.0)
    let r = w.momentaRel(a.handle, P0, L0)
    result.relLin = max(result.relLin, r.lin)
    result.relAng = max(result.relAng, r.ang)
  let parts = w.exhaustLedgerParts(a.handle)
  result.feedRatio = n3(f3(parts.feedAng)) / max(1e-300, n3(f3(parts.exhaustAng)))
  result.burned = 1.0 - float64(w.vehicleMass(a.handle)) / m0

# ---------------------------------------------------------------- S72-3
proc gateComMigration*[T](): tuple[comErr, vertErr, shiftMax, posMax: float64] =
  let D = 30.0
  let dryCom = [0.0, 0.0, -0.1]
  let r = 0.25
  let H = 0.8
  let rho = 900.0
  let prop0 = 120.0
  let c0 = [0.0, 0.0, 0.25]
  var w = vmWorld[T](zeroVec3[T](), substeps = 1)
  let b = w.vmBox(v3[T](0.5, 1.0, -0.2), v3[T](0.4, -0.3, 0.2))
  let a = w.addVariableMass(b, T(D), v3[T](dryCom[0], dryCom[1], dryCom[2]), v3[T](2, 2, 1),
    [tank[T](v3[T](c0[0], c0[1], c0[2]), 2, 1, r, H, rho, prop0)],
    [engine[T](0, v3[T](0, 0, -1), v3[T](0, 0, 1), 40, 300)])
  doAssert a.err == vmOk
  discard w.setEngineThrottle(a.handle, 0, T(1))
  let ci = int(w.arena.getSim(b).staticColliderIdx)
  proc verts(w: PhysicsWorld[T]): array[8, array[3, float64]] =
    let sim = w.arena.sims[int(w.arena.denseIndex(b))]
    let p = f3(sim.pos)
    let q = q4(sim.rot)
    let c = f3(w.compounds[ci].children[0].localXf.translation)
    var k = 0
    for sx in [-0.3, 0.3]:
      for sy in [-0.5, 0.5]:
        for sz in [-0.8, 0.8]:
          result[k] = s3(p, qrot(q, s3(c, [sx, sy, sz])))
          inc k
  let dt = 1.0 / 240.0
  for s in 0 ..< 600:
    let before = w.verts()
    let sh0 = f3(w.comShiftBody(a.handle))
    w.stepOk(dt)
    let after = w.verts()
    let v = f3(w.arena.getState(b).linVel)
    for k in 0 ..< 8:
      result.vertErr = max(result.vertErr, n3(d3(d3(after[k], before[k]), k3(v, dt))))
      result.posMax = max(result.posMax, n3(after[k]))
    let prop = float64(w.propellantMass(a.handle, 0))
    let lvl = prop / (rho * PI * r * r)
    let liq = [c0[0], c0[1], c0[2] + (lvl * 0.5 - H * 0.5)]
    let expect = k3(s3(k3(dryCom, D), k3(liq, prop)), 1.0 / (D + prop))
    let sh = f3(w.comShiftBody(a.handle))
    result.comErr = max(result.comErr, n3(d3(sh, expect)))
    result.shiftMax = max(result.shiftMax, n3(d3(sh, sh0)))
    if prop <= 0.0: break

# ---------------------------------------------------------------- S72-4
proc gateJetDamping*[T](le2OverKp2, dt: float64): tuple[rel, burned, omegaRatio: float64] =
  let r = 0.3
  let kp2 = r * r * 0.5
  let le = sqrt(le2OverKp2 * kp2)
  let prop = 40.0
  let mdot = 3.0
  var w = vmWorld[T](zeroVec3[T]())
  let w0 = 2.0
  let b = w.vmBox(zeroVec3[T](), zeroVec3[T](), v3[T](w0, 0, 0))
  let a = w.addVariableMass(b, T(10), zeroVec3[T](), v3[T](0.3, 2, 2),
    [tank[T](v3[T](0.35, 0, 0), 0, 1, r, 0.4, 1000, prop),
     tank[T](v3[T](-0.35, 0, 0), 0, -1, r, 0.4, 1000, prop)],
    [engine[T](0, v3[T](0, 0, -le), v3[T](0, 0, 1), mdot, 300),
     engine[T](1, v3[T](0, 0, -le), v3[T](0, 0, 1), mdot, 300)])
  doAssert a.err == vmOk
  let I0 = float64(w.variableMassVehicle(a.handle).bodyInertia.x)
  let p = (le2OverKp2 * kp2 - kp2) / kp2
  for e in 0 .. 1: discard w.setEngineThrottle(a.handle, e, T(1))
  let steps = int(round(0.8 * prop / mdot / dt))
  var last = 0.0
  for s in 0 ..< steps:
    w.stepOk(dt)
    let I = float64(w.variableMassVehicle(a.handle).bodyInertia.x)
    let om = float64(w.arena.getState(b).angVel.x)
    let expect = w0 * pow(I / I0, p)
    result.rel = max(result.rel, abs(om - expect) / abs(expect))
    last = om
  result.burned = 1.0 - float64(w.propellantMass(a.handle, 0)) / prop
  result.omegaRatio = last / w0

# ---------------------------------------------------------------- S72-5
proc gateHover*[T](): tuple[drift, massDrop: float64] =
  var w = vmWorld[T](v3[T](0, -G0, 0))
  let b = w.vmBox(v3[T](0, 5, 0))
  let a = w.addVariableMass(b, T(10), zeroVec3[T](), v3[T](1, 1, 1),
    [tank[T](v3[T](0, 0.2, 0), 1, 1, 0.2, 0.5, 10.0 / (PI * 0.04 * 0.5) * 1.02, 10)],
    [engine[T](0, v3[T](0, -0.8, 0), v3[T](0, 1, 0), 2, 200)])
  doAssert a.err == vmOk
  let m0 = float64(w.vehicleMass(a.handle))
  doAssert w.setEngineHover(a.handle, 0, T(G0)) == vmOk
  # Altitude of the structure (the authoring origin), not of the migrating composite CoM.
  proc structY(w: PhysicsWorld[T]): float64 =
    let q = q4(w.bodyRot(b))
    (f3(w.bodyPos(b)) .d3(qrot(q, f3(w.comShiftBody(a.handle)))))[1]
  let y0 = w.structY()
  for s in 0 ..< 2400:
    w.stepOk(1.0 / 240.0)
    result.drift = max(result.drift, abs(w.structY() - y0))
  result.massDrop = 1.0 - float64(w.vehicleMass(a.handle)) / m0

# ---------------------------------------------------------------- S72-6
proc gateTvc*[T](): tuple[angleErr, satErr, relImpulse: float64] =
  var w = vmWorld[T](zeroVec3[T](), substeps = 1, gyro = gmNone)
  let b = w.vmBox(zeroVec3[T](), zeroVec3[T](), v3[T](0.3, -0.2, 0.5))
  let a = w.addVariableMass(b, T(20), zeroVec3[T](), v3[T](2, 1.5, 1),
    [tank[T](v3[T](0, 0, 0.1), 2, 1, 0.2, 0.6, 800, 50)],
    [engine[T](0, v3[T](0.05, 0.02, -0.9), v3[T](0, 0, 1), 10, 300, 0.05, 1.0)])
  doAssert a.err == vmOk
  discard w.setEngineThrottle(a.handle, 0, T(1))
  discard w.setEngineGimbal(a.handle, 0, T(0.08), T(0))
  let dt = 1.0 / 240.0
  for s in 1 .. 60:
    if s == 31: discard w.setEngineGimbal(a.handle, 0, T(0.08), T(-0.03))
    let R = q4(w.bodyRot(b))
    let I0 = f3(w.variableMassVehicle(a.handle).bodyInertia)
    let om0 = f3(w.arena.getState(b).angVel)
    let noz = f3(w.engineState(a.handle, 0).nozzleBody)
    w.stepOk(dt)
    let es = w.engineState(a.handle, 0)
    let pe = min(float64(s) * dt, 0.05)
    result.angleErr = max(result.angleErr, abs(float64(es.pitch) - pe))
    if s >= 31:
      let ye = -min(float64(s - 30) * dt, 0.03)
      result.angleErr = max(result.angleErr, abs(float64(es.yaw) - ye))
    if s == 60: result.satErr = abs(float64(es.pitch) - 0.05)
    # Measured angular impulse about the CoM (world), with frame-start rotation R.
    let I1 = f3(w.variableMassVehicle(a.handle).bodyInertia)
    let om1 = f3(w.arena.getState(b).angVel)
    proc hw(I, om: array[3, float64]): array[3, float64] =
      let ob = qrot(qconj(R), om)
      qrot(R, [I[0]*ob[0], I[1]*ob[1], I[2]*ob[2]])
    let dH = d3(hw(I1, om1), hw(I0, om0))
    let re = qrot(R, noz)
    let m1 = float64(w.vehicleMass(a.handle))
    let J = k3(f3(es.lastDirWorld), m1 * float64(es.lastDv))
    let jd = k3(x3(re, x3(om0, re)), -float64(es.lastDm))
    let pred = s3(x3(re, J), jd)
    result.relImpulse = max(result.relImpulse, n3(d3(dH, pred)) / n3(pred))

# ---------------------------------------------------------------- S72-7 / S72-8
proc dodge*(r, h: float64): tuple[m1r, L1, H1: float64] =
  const xi = 1.841
  let th = tanh(xi * h / r)
  result.m1r = 2.0 * r * th / (xi * (xi * xi - 1.0) * h)
  result.L1 = r / (xi * th)
  result.H1 = h * 0.5 - (2.0 * r / xi) * tanh(xi * h / (2.0 * r)) + result.L1

proc f11*(r, h: float64): float64 = sqrt(G0 * 1.841 / r * tanh(1.841 * h / r)) / (2.0 * PI)

type SloshRun* = object
  freq*, f11*, ampRatio*, gammaMeas*, gamma*: float64
  tableRel*: float64

proc sloshScene*[T](w: var PhysicsWorld[T]; r, h: float64; nu: float64; angle: float64): tuple[b: BodyHandle; a: VmAttach] =
  discard w.createStaticBox(v3[T](20, 0.5, 20), v3[T](0, -0.5, 0))
  let rho = 1.0
  let liq = rho * PI * r * r * h
  let D = liq * 1e6
  result.b = w.vmBox(v3[T](0, 0.5, 0))
  result.a = w.addVariableMass(result.b, T(D), zeroVec3[T](), v3[T](D * 0.3, D * 0.3, D * 0.1),
    [tank[T](zeroVec3[T](), 1, 1, r, h, rho, liq, true, nu)], newSeq[VmEngineDesc[T]]())
  doAssert result.a.err == vmOk
  doAssert w.setSloshAngle(result.a.handle, 0, T(angle), v3[T](0, 0, 1)) == vmOk

proc gateSloshFrequency*[T](r, h: float64; cycles = 20): SloshRun =
  var w = vmWorld[T](v3[T](0, -G0, 0))
  let sc = w.sloshScene(r, h, 0.0, 0.05)
  let dt = 1.0 / 240.0
  let si = w.sloshInfo(sc.a.handle, 0)
  let d = dodge(r, h)
  result.tableRel = max(abs(float64(si.m1) / (PI * r * r * h) - d.m1r) / d.m1r,
                    max(abs(float64(si.L1) - d.L1) / d.L1, abs(float64(si.H1) - d.H1) / abs(d.H1)))
  result.f11 = f11(r, h)
  let steps = int(ceil((float64(cycles) + 1.5) / result.f11 / dt))
  var prev = float64(si.bobRelBody.x)
  var crossings: seq[float64]
  let m1 = float64(si.m1)
  let theta0 = 0.05
  var sumSq = 0.0   # amplitude = sqrt(2 * mean square) over two whole periods (robust to f32 noise)
  var nLat = 0
  var fc, fs = 0.0
  let hsub = dt / 4.0
  for s in 1 .. steps:
    w.stepOk(dt)
    let x = float64(w.sloshInfo(sc.a.handle, 0).bobRelBody.x)
    if (prev < 0.0) != (x < 0.0) and prev != x:
      crossings.add (float64(s - 1) + prev / (prev - x)) * dt
    prev = x
    # Steady oscillation window (skips the first half cycle, where the resting contact settles).
    let tt = float64(s) * dt
    if tt > 0.5 / result.f11 and tt < 2.5 / result.f11:
      let lat = float64(w.variableMassVehicle(sc.a.handle).tanks[0].lastReaction.x) / hsub
      sumSq += lat * lat
      fc += lat * cos(2.0 * PI * result.f11 * tt)
      fs += lat * sin(2.0 * PI * result.f11 * tt)
      inc nLat
    if crossings.len > 2 * cycles: break
  doAssert crossings.len > 2 * cycles, "too few zero crossings"
  result.freq = float64(cycles) / (crossings[2 * cycles] - crossings[0])
  result.ampRatio = sqrt(2.0 * sumSq / float64(max(nLat, 1))) / (m1 * G0 * theta0)
  when defined(s72trace):
    echo "fourier ", 2.0 * sqrt(fc*fc + fs*fs) / float64(max(nLat, 1)) / (m1 * G0 * theta0), " rms ", result.ampRatio

proc gateSloshDecay*[T](r, h, nu: float64; cycles = 10): SloshRun =
  var w = vmWorld[T](v3[T](0, -G0, 0))
  let sc = w.sloshScene(r, h, nu, 0.05)
  let dt = 1.0 / 240.0
  result.f11 = f11(r, h)
  let steps = int(ceil((float64(cycles) + 0.75) / result.f11 / dt))
  var x0 = float64(w.sloshInfo(sc.a.handle, 0).bobRelBody.x)
  var x1 = x0
  var peaks: seq[float64]
  for s in 1 .. steps:
    w.stepOk(dt)
    let x2 = float64(w.sloshInfo(sc.a.handle, 0).bobRelBody.x)
    if x1 > x0 and x1 >= x2 and x1 > 0.0: peaks.add x1
    x0 = x1; x1 = x2
  doAssert peaks.len >= cycles
  result.gamma = float64(w.sloshInfo(sc.a.handle, 0).gamma)
  let n = peaks.len - 1
  result.gammaMeas = ln(peaks[0] / peaks[n]) / (2.0 * PI * float64(n))

proc gateSloshIdentity*[T](): float64 =
  ## m0 H0 + m1 (H1 - L1) = 0 at rest, relative to liquid mass * radius.
  for (r, h) in [(0.5, 1.0), (0.5, 0.25), (1.0, 0.5), (2.0, 4.0), (0.5, 0.05)]:
    var w = vmWorld[T](v3[T](0, -G0, 0))
    let sc = w.sloshScene(r, h, 0.0, 0.0)
    let si = w.sloshInfo(sc.a.handle, 0)
    let ri = w.sloshRigidInfo(sc.a.handle, 0)
    let mb = float64(w.variableMassVehicle(sc.a.handle).tanks[0].bobMass)
    let s = float64(ri.m0) * float64(ri.H0) + mb * (float64(si.H1) - float64(si.L1))
    result = max(result, abs(s) / (float64(ri.liquidMass) * r))

proc gateSloshCoupling*[T](): tuple[relLin, relAng, maxFix: float64] =
  ## Zero-g vehicle under axial thrust with a lateral kick (bob at 0.15 rad, body drift and spin).
  var w = vmWorld[T](zeroVec3[T]())
  let b = w.vmBox(v3[T](0.3, -0.2, 0.1), v3[T](0.5, 0, 0.2), v3[T](0, 0, 0.1))
  let a = w.addVariableMass(b, T(50), zeroVec3[T](), v3[T](4, 3, 2),
    [tank[T](v3[T](0, 0.2, 0), 1, 1, 0.3, 0.8, 900, 150, true, 1e-3)],
    [engine[T](0, v3[T](0, -0.8, 0), v3[T](0, 1, 0), 8, 300)])
  doAssert a.err == vmOk
  doAssert w.setSloshAngle(a.handle, 0, T(0.15), v3[T](0, 0, 1)) == vmOk
  let vm0 = w.vehicleMomentum(a.handle)
  let P0 = f3(vm0.linMom)
  let L0 = f3(vm0.angMomOrigin)
  discard w.setEngineThrottle(a.handle, 0, T(1))
  for s in 0 ..< 250:
    w.stepOk(1.0 / 240.0)
    let r = w.momentaRel(a.handle, P0, L0)
    result.relLin = max(result.relLin, r.lin)
    result.relAng = max(result.relAng, r.ang)
    result.maxFix = max(result.maxFix, n3(f3(w.variableMassVehicle(a.handle).lastMomentumFix)))

# ---------------------------------------------------------------- S72-A
type AdvResult* = object
  cases*, failures*: int
  maxRelLin*, maxRelAng*, maxLenErr*: float64
  minMassMargin*: float64

proc gateAdversarial*[T](): AdvResult =
  result.minMassMargin = Inf
  for ratio in [2.0, 50.0]:
    for burnout in [false, true]:
      for grate in [0.0, 1e3]:
        for hr in [0.02, 4.0]:
          for dt in [1.0 / 30.0, 1.0 / 240.0]:
            inc result.cases
            let D = 4.0
            let prop = D * (ratio - 1.0)
            let r = 0.3
            let hl = hr * r
            let rho = prop / (PI * r * r * hl)
            let mdot = if burnout: prop * 1e4 else: prop / 3.0
            var w = vmWorld[T](zeroVec3[T]())
            # Planar (spin and torques about z, a principal axis) so the base gyroscopic
            # integrator conserves angular momentum and the ledger can be checked exactly.
            let b = w.vmBox(v3[T](0.1, 0.2, 0.3), v3[T](0.3, 0.1, 0), v3[T](0, 0, 0.2))
            let a = w.addVariableMass(b, T(D), zeroVec3[T](), v3[T](0.5, 0.4, 0.3),
              [tank[T](v3[T](0, 0.1, 0), 1, 1, r, hl, rho, prop, true, 1e-3)],
              [engine[T](0, v3[T](0.03, -0.9, 0), v3[T](0, 1, 0), mdot, 250, 0.2, grate)])
            doAssert a.err == vmOk
            let zA = abs(float64(w.variableMassVehicle(a.handle).engines[0].a1.z)) > 0.99
            discard w.setSloshAngle(a.handle, 0, T(0.1), v3[T](0, 0, 1))
            let vm0 = w.vehicleMomentum(a.handle)
            let P0 = f3(vm0.linMom)
            let L0 = f3(vm0.angMomOrigin)
            discard w.setEngineThrottle(a.handle, 0, T(1))
            var ok = true
            for s in 0 ..< 120:
              if s mod 10 == 0:
                let sg = if (s div 10) mod 2 == 0: 0.15 else: -0.15
                if zA: discard w.setEngineGimbal(a.handle, 0, T(sg), T(0))
                else: discard w.setEngineGimbal(a.handle, 0, T(0), T(sg))
              let d = w.tryStep(T(dt))
              if d.fault != nfNone:
                ok = false; break
              let veh = w.variableMassVehicle(a.handle)
              let m = float64(w.vehicleMass(a.handle))
              let pr = float64(w.propellantMass(a.handle, 0))
              if not (finite(m) and finite(pr)) or pr < 0.0 or m < D * (1.0 - 1e-12):
                ok = false; break
              result.minMassMargin = min(result.minMassMargin, m - D)
              let st = w.arena.getState(b)
              for c in f3(st.linVel): ok = ok and finite(c)
              for c in f3(st.angVel): ok = ok and finite(c)
              for t in veh.tanks:
                for c in f3(t.bobPos): ok = ok and finite(c)
                if t.bobMass > T(0) and t.sloshActive:
                  let rel = w.sloshInfo(a.handle, 0).bobRelBody
                  result.maxLenErr = max(result.maxLenErr, abs(n3(f3(rel)) - float64(t.L1)) / float64(t.L1))
              if not ok: break
              let rr = w.momentaRel(a.handle, P0, L0)
              result.maxRelLin = max(result.maxRelLin, rr.lin)
              result.maxRelAng = max(result.maxRelAng, rr.ang)
            if not ok: inc result.failures
            when defined(s72trace):
              echo "adv ratio=", ratio, " burnout=", burnout, " grate=", grate, " hr=", hr, " dt=", dt, " ok=", ok,
                " lin=", result.maxRelLin, " ang=", result.maxRelAng, " len=", result.maxLenErr
