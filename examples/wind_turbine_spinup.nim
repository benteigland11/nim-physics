## Slice 88 viability scene: a 180 s spin-up, hold and braking cycle of a
## horizontal-axis wind turbine with three flexible 20 m blades.
## The blades are uniform; real turbine blades are tapered and twisted.
## Usage: wind_turbine_spinup [f32|f64|both] [full|quick]
import std/[math, strformat, os, monotimes, times, strutils]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

const
  TurbineHz* = 60
  TurbineElements* = 8
  TurbineModes* = 6
  BladeLength = 20.0
  BladeE = 20.0e9
  BladeRho = 500.0
  BladeA = 0.1
  HoldSpeed = 2.0

type
  Turbine*[T: SomeFloat] = object
    w*: PhysicsWorld[T]
    tower*, nacelle*, hub*: BodyHandle
    joint*: JointHandle
    blades*: array[3, FlexHandle]
    defs*: array[3, FlexBeamDef[T]]
    rigid*: bool

  TurbineResult* = object
    hash*: uint64
    amplitude*, reference*, relativeError*: float64
    slope*, motorInput*, positiveInput*, kinetic*, elastic*, dissipate*, gravity*: float64
    residual*, finalSpeed*, secondsPerStep*: float64
    allocs*: int64
    steps*: int

proc tv[T: SomeFloat](x, y, z: float64): Vec3[T] = vec3(T(x), T(y), T(z))

func turbineSpeed*(t: float64): float64 =
  if t <= 0.0: 0.0
  elif t < 60.0: HoldSpeed*0.5*(1.0-cos(PI*t/60.0))
  elif t < 150.0: HoldSpeed
  elif t < 180.0: HoldSpeed*0.5*(1.0+cos(PI*(t-150.0)/30.0))
  else: 0.0

proc initTurbine*[T: SomeFloat](rigid = false): Turbine[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = tv[T](0, -9.81, 0)
  cfg.substeps = 4
  result.w = initWorld[T](cfg)
  result.rigid = rigid
  proc body(w: var PhysicsWorld[T]; kind: BodyType; half, pos: Vec3[T]; mass: float64): BodyHandle =
    var d = defaultBodyDef[T](boxShape(half), kind, pos = pos, mass = T(mass))
    d.collisionLayer = 0
    d.collisionMask = 0
    w.createBody(d)
  result.tower = body(result.w, btStatic, tv[T](1.5, 29, 1.5), tv[T](-3, 29, 0), 1)
  result.nacelle = body(result.w, btStatic, tv[T](3, 1.5, 1.5), tv[T](-3, 60, 0), 1)
  result.hub = body(result.w, btDynamic, tv[T](1, 1, 1), tv[T](0, 60, 0), 2000)

  # Flap frequency about 10 rad/s; edgewise stiffness three times flapwise.
  let flapOmega = 10.0
  let beta2 = 1.8751040687*1.8751040687
  let flapEI = (flapOmega/beta2)*(flapOmega/beta2)*BladeRho*BladeA*pow(BladeLength, 4.0)
  let iy = flapEI/BladeE
  let iz = 3.0*iy
  var mass = 2000.0
  var inertia = tv[T](100000, 100000, 100000)
  for i in 0 ..< 3:
    let phi = 2.0*PI*float64(i)/3.0
    var d = initFlexBeamDef[T](result.hub, T(BladeLength), T(BladeE), T(8.0e9), T(BladeA),
                              T(iy), T(iz), T(iy+iz), T(BladeRho), TurbineElements, TurbineModes)
    d.axisLocal = tv[T](0, cos(phi), sin(phi))
    d.axisYLocal = tv[T](0, -sin(phi), cos(phi))
    d.zeta = T(0.05)
    result.defs[i] = d
    let p = flexBeamMassProperties(d)
    mass += float64(p.mass)
    inertia.x += p.inertia.cols[0].x
    inertia.y += p.inertia.cols[1].y
    inertia.z += p.inertia.cols[2].z
    if not rigid:
      result.blades[i] = result.w.addFlexBeam(d)
  result.w.arena.setBodyMassProperties(int(result.w.arena.denseIndex(result.hub)), T(mass), inertia)
  result.joint = result.w.addJoint(hingeJointDef[T](result.nacelle, result.hub,
    tv[T](3, 0, 0), zeroVec3[T](), tv[T](1, 0, 0), tv[T](1, 0, 0),
    enableMotor = true, motorSpeed = T(0), maxMotorTorque = T(1.0e9)))
  result.w.reserveScratch(32, 128, 128)

proc turbineReference*(): float64 =
  ## Independent planar full-FE solution: (K + omega^2 G1) u = gravity load.
  ## Returns the tip deflection for a unit transverse acceleration.
  const ne = 40
  const n = 2*ne
  let l = BladeLength/float64(ne)
  let beta2 = 1.8751040687*1.8751040687
  let ei = 3.0*(10.0/beta2)*(10.0/beta2)*BladeRho*BladeA*pow(BladeLength, 4.0)
  var k = newSeq[float64](n*n)
  var f = newSeq[float64](n)
  let gp = [-sqrt(3.0/5.0), 0.0, sqrt(3.0/5.0)]
  let gw = [5.0/9.0, 8.0/9.0, 5.0/9.0]
  for e in 0 ..< ne:
    for g in 0 ..< 3:
      let t = (gp[g]+1.0)/2.0
      let wt = gw[g]*l/2.0
      let x = (float64(e)+t)*l
      let sh = [1.0-3.0*t*t+2.0*t*t*t, l*(t-2.0*t*t+t*t*t),
                3.0*t*t-2.0*t*t*t, l*(t*t*t-t*t)]
      let ds = [(-6.0*t+6.0*t*t)/l, 1.0-4.0*t+3.0*t*t, (6.0*t-6.0*t*t)/l, 3.0*t*t-2.0*t]
      let dd = [(-6.0+12.0*t)/(l*l), (-4.0+6.0*t)/l, (6.0-12.0*t)/(l*l), (6.0*t-2.0)/l]
      let tension = HoldSpeed*HoldSpeed*BladeRho*BladeA*(BladeLength*BladeLength-x*x)/2.0
      for a in 0 ..< 4:
        let i = 2*e+a-2
        if i < 0: continue
        f[i] += wt*BladeRho*BladeA*sh[a]
        for b in 0 ..< 4:
          let j = 2*e+b-2
          if j < 0: continue
          k[i*n+j] += wt*(ei*dd[a]*dd[b]+tension*ds[a]*ds[b])
  var lc = newSeq[float64](n*n)
  var y = newSeq[float64](n)
  var x = newSeq[float64](n)
  doAssert factorDenseCholesky(k, n, lc)
  solveDenseCholesky(lc, n, f, y, x)
  abs(x[n-2])*9.81

proc turbineAngle*[T: SomeFloat](s: Turbine[T]): float64 =
  let d = int(s.w.arena.denseIndex(s.hub))
  let y = rotate(s.w.arena.sims[d].rot, tv[T](0, 1, 0))
  arctan2(float64(y.z), float64(y.y))

proc turbineEnergy*[T: SomeFloat](s: Turbine[T]): tuple[kinetic, elastic, dissipated, gravity: float64] =
  ## Absolute kinetic energy, elastic energy, structural dissipation and gravity potential.
  template w: untyped = s.w
  let d = int(w.arena.denseIndex(s.hub))
  let st = w.arena.states[d]
  let sm = w.arena.sims[d]
  let inv = conj(sm.rot)
  let vv = rotate(inv, st.linVel)
  let ww = rotate(inv, st.angVel)
  let v = [float64(vv.x), float64(vv.y), float64(vv.z)]
  let omg = [float64(ww.x), float64(ww.y), float64(ww.z)]
  result.kinetic = 0.5*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2])/float64(st.invMass)
  result.kinetic += 0.5*(omg[0]*omg[0]/float64(sm.invInertiaBody.x)+
                         omg[1]*omg[1]/float64(sm.invInertiaBody.y)+
                         omg[2]*omg[2]/float64(sm.invInertiaBody.z))
  if s.rigid:
    return
  let g = rotate(inv, w.cfg.gravity)
  let gl = [float64(g.x), float64(g.y), float64(g.z)]
  let om = skew(omg)
  for h in s.blades:
    let b = unsafeAddr w.flexBodyView(h)
    let e = w.flexEnergy(h)
    result.kinetic += float64(e.kinetic)
    result.elastic += float64(e.elastic)
    result.dissipated += b.state.ledger.dissipated.total
    let n = b.nm
    for k in 0 ..< 3:
      var uk, dk = 0.0
      for a in 0 ..< n:
        uk += float64(b.s[k][a])*float64(b.state.q[a])
        dk += float64(b.s[k][a])*float64(b.state.qd[a])
      result.gravity -= gl[k]*uk
      result.kinetic += v[k]*dk + fcross(v, omg)[k]*uk
      for l in 0 ..< 3:
        var ru, rd, uu, ud = 0.0
        for a in 0 ..< n:
          let qa = float64(b.state.q[a])
          ru += float64(b.p[l*3+k][a])*qa
          rd += float64(b.p[l*3+k][a])*float64(b.state.qd[a])
          for c in 0 ..< n:
            let ss = float64(b.S[k*3+l][a*n+c])
            uu += ss*qa*float64(b.state.q[c])
            ud += ss*qa*float64(b.state.qd[c])
        var dot1, dot2 = 0.0
        for i in 0 ..< 3: dot1 += om[i][k]*om[i][l]
        dot2 = om[l][k]
        result.kinetic += dot1*ru + dot2*rd + 0.5*dot1*uu + dot2*ud

proc fitAmplitude(coef: array[3, array[4, float64]]): float64 =
  var a = coef
  for c in 0 ..< 3:
    var p = c
    for r in c+1 ..< 3:
      if abs(a[r][c]) > abs(a[p][c]): p = r
    swap(a[c], a[p])
    for r in 0 ..< 3:
      if r != c:
        let f = a[r][c]/a[c][c]
        for k in c ..< 4: a[r][k] -= f*a[c][k]
  let c = a[1][3]/a[1][1]
  let s = a[2][3]/a[2][2]
  sqrt(c*c+s*s)

proc addFit(a: var array[3, array[4, float64]]; theta, value: float64) =
  let x = [1.0, cos(theta), sin(theta)]
  for i in 0 ..< 3:
    for j in 0 ..< 3: a[i][j] += x[i]*x[j]
    a[i][3] += x[i]*value

proc advanceTurbine[T: SomeFloat](s: var Turbine[T]; i: int; pool: ptr ForkJoinPool) =
  discard s.w.setJointMotor(s.joint, true, T(turbineSpeed(float64(i+1)/float64(TurbineHz))), T(1.0e9))
  if pool != nil: s.w.stepParallel(T(1.0/float64(TurbineHz)), pool[])
  else: s.w.step(T(1.0/float64(TurbineHz)))

proc runTurbine*[T: SomeFloat](workers = 0; restoreAt = -1; duration = 180.0;
                              rigid = false; count = true): TurbineResult =
  var s = initTurbine[T](rigid)
  var pool: ForkJoinPool
  var pp: ptr ForkJoinPool = nil
  if workers > 0:
    pool = initForkJoinPool(workers)
    pp = addr pool
  let total = int(round(duration*float64(TurbineHz)))
  let initial = turbineEnergy(s)
  var input, positive: Compensated
  var windows: array[9, array[3, array[4, float64]]]
  var elapsed = 0.0
  let hd = int(s.w.arena.denseIndex(s.hub))
  for i in 0 ..< total:
    if i == restoreAt:
      let saved = s.w.saveWorldBytes()
      doAssert saved.error == seOk
      let before = s.w.worldStateHash()
      var fresh = initTurbine[T](rigid)
      doAssert fresh.w.restoreWorldBytes(saved.data) == seOk
      doAssert fresh.w.worldStateHash() == before
      s = move(fresh)
    let w0 = float64(s.w.arena.states[hd].angVel.x)
    var reaction0 = 0.0
    if not rigid:
      for blade in s.blades:
        reaction0 += s.w.flexBodyView(blade).state.ledger.reactionAngularImpulse[0].total
    let start = getMonoTime()
    when defined(nimAllocStats):
      if count and i >= 60:
        var al: int64
        let delta = countAllocs:
          s.advanceTurbine(i, pp)
        al = int64(delta.allocs)
        result.allocs += al
      else:
        s.advanceTurbine(i, pp)
    else:
      s.advanceTurbine(i, pp)
    elapsed += float64((getMonoTime()-start).inNanoseconds)*1e-9

    let w1 = float64(s.w.arena.states[hd].angVel.x)
    var impulse = float64(s.w.joints[int(s.joint.index)].frameAngImpulse.x)
    if not rigid:
      # Reconstruct the motor impulse from the hub's angular-momentum balance.
      # The joint's accumulated float32 impulse loses precision over many substeps.
      # The undeformed three-blade rotor has zero gravity torque about the hub.
      var reaction1 = 0.0
      for blade in s.blades:
        reaction1 += s.w.flexBodyView(blade).state.ledger.reactionAngularImpulse[0].total
      impulse = (w1-w0)/float64(s.w.arena.sims[hd].invInertiaBody.x) - (reaction1-reaction0)
    let work = impulse*0.5*(w0+w1)
    input.add(work)
    if work > 0.0: positive.add(work)

    let t = float64(i+1)/float64(TurbineHz)
    if not rigid and t > 60.0 and t <= 150.0:
      let wi = min(8, int((t-60.0-1e-9)/10.0))
      windows[wi].addFit(turbineAngle(s), float64(s.w.flexTipDeflectionLocal(s.blades[0]).y))

  let e = turbineEnergy(s)
  result.hash = s.w.worldStateHash()
  result.steps = total
  result.secondsPerStep = elapsed/float64(max(1, total))
  result.finalSpeed = float64(s.w.arena.states[hd].angVel.x)
  result.motorInput = input.total
  result.positiveInput = positive.total
  result.kinetic = e.kinetic-initial.kinetic
  result.elastic = e.elastic-initial.elastic
  result.dissipate = e.dissipated-initial.dissipated
  result.gravity = e.gravity-initial.gravity
  let balance = result.kinetic+result.elastic+result.dissipate+result.gravity
  result.residual = abs(result.motorInput-balance)/max(1.0, result.positiveInput)
  if not rigid and duration >= 150.0:
    var amps: array[9, float64]
    for i in 0 ..< 9: amps[i] = fitAmplitude(windows[i])
    result.amplitude = amps[8]
    result.reference = turbineReference()
    result.relativeError = abs(result.amplitude-result.reference)/result.reference
    var mean = 0.0
    # Assess the settled second half of the hold (windows 4..8, 100-150 s).
    for i in 4 ..< 9: mean += amps[i]/5.0
    var num, den = 0.0
    for i in 4 ..< 9:
      let x = float64(i-6)
      num += x*(amps[i]-mean)
      den += x*x
    result.slope = (num/den)/mean
    doAssert not s.w.flexModalGrowth(s.blades[0])
  if workers > 0: pool.shutdown()

proc reportTurbine*(r: TurbineResult; label: string) =
  echo &"S88 turbine {label}: steps {r.steps}; 1P {r.amplitude:.6e} m, FE {r.reference:.6e} m, error {100.0*r.relativeError:.4f}%; slope {100.0*r.slope:.6f}%/10 s"
  echo &"S88 turbine {label}: motor {r.motorInput:.3f} J (positive {r.positiveInput:.3f} J); kinetic {r.kinetic:.3f}; elastic {r.elastic:.3f}; dissipated {r.dissipate:.3f}; gravity {r.gravity:.3f}; residual {r.residual:.3e}; final speed {r.finalSpeed:.6f}; allocs {r.allocs}; hash {r.hash}; {1000.0*r.secondsPerStep:.4f} ms/step"

proc checkTurbine*(r: TurbineResult) =
  doAssert r.relativeError <= 0.03, "turbine: 1P amplitude differs from full FE"
  doAssert r.slope < 0.01, "turbine: hold envelope grows"
  doAssert r.residual < 1e-4, "turbine: energy balance residual too large"
  doAssert r.allocs == 0, "turbine: step allocations"
  doAssert abs(r.finalSpeed) < 1e-3, "turbine: did not stop"

proc mainTurbine[T: SomeFloat](quick: bool) =
  let label = when T is float32: "f32" else: "f64"
  let duration = if quick: 2.0 else: 180.0
  let serial = runTurbine[T](duration = duration)
  reportTurbine(serial, label & " serial")
  let p4 = runTurbine[T](workers = 4, duration = duration)
  reportTurbine(p4, label & " 4 workers")
  let p8 = runTurbine[T](workers = 8, duration = duration)
  reportTurbine(p8, label & " 8 workers")
  let restored = runTurbine[T](restoreAt = (if quick: 61 else: 90*TurbineHz+1), duration = duration)
  reportTurbine(restored, label & " restore")
  doAssert serial.hash == p4.hash and serial.hash == p8.hash and serial.hash == restored.hash,
    "turbine: nondeterministic hashes"
  if not quick:
    for r in [serial, p4, p8, restored]: checkTurbine(r)
  let rigid = runTurbine[T](duration = duration, rigid = true, count = false)
  echo &"S88 turbine {label}: timing flexible {1000.0*serial.secondsPerStep:.4f} ms/step, rigid blades {1000.0*rigid.secondsPerStep:.4f} ms/step, ratio {serial.secondsPerStep/rigid.secondsPerStep:.3f}"

when isMainModule:
  let precision = if paramCount() >= 1: paramStr(1) else: "both"
  let quick = paramCount() >= 2 and paramStr(2) == "quick"
  if precision in ["both", "f64"]: mainTurbine[float64](quick)
  if precision in ["both", "f32"]: mainTurbine[float32](quick)
