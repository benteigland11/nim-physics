## Slice 58 (Cycle 231): 3D ship propulsion & maneuvering gates S58-1..S58-10 and S58-A.
## World gates run end-to-end through PhysicsWorld step()/stepParallel, in f64 and f32.

import std/[math, unittest, strformat, strutils]
import nim_physics
import nim_physics/fields/propulsion
import cg/universal_marine_propulsion3d_nim/src/marine_propulsion3d_lib as mp

const
  KL = 7.0
  KB = 1.27
  KDr = 0.46
  KNabla = 3.27
  KRho = 1025.0
  NProp = 17.95
  U0 = 1.179
  RudRate = 15.8 * PI / 180.0
  KH = 0.01
  RefMass = KRho * KNabla
  IzRef = RefMass * (0.25 * KL) * (0.25 * KL)

proc deg(x: float): float = x * 180.0 / PI
proc finiteF(x: float): bool = x.classify notin {fcNan, fcInf, fcNegInf}

proc kvlcc2Rudder[T: SomeFloat](symmetric: bool): mp.RudderMmgCoeffs[T] =
  result = mp.kvlcc2L7Rudder[T]()
  if symmetric:
    result.gammaMinus = T(0.5)
    result.gammaPlus = T(0.5)

proc buildKvlcc2[T: SomeFloat](symmetric = false; substeps = 1; parallel = false;
    shaftTau = 0.0; threads = 1; crossFlow = false):
    tuple[w: PhysicsWorld[T], b: BodyHandle, p: PropellerHandle, r: RudderHandle] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = substeps
  cfg.enableSleeping = false
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
  w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(KRho), g = T(9.81), depth = T(100))
  let height = T(0.92)
  let shape = boxShape(vec3(T(KL / 2), height / T(2), T(KB / 2)))
  let dEq = T(KNabla / (KL * KB))
  let y0 = height / T(2) - dEq
  var bd = defaultBodyDef[T](shape, btDynamic, pos = vec3(T(0), y0, T(0)), mass = T(RefMass))
  bd.linDamping = T(0)
  bd.angDamping = T(0)
  let b = w.createBody(bd)
  let idx = w.arena.denseIndex(b)
  w.arena.sims[idx].invInertiaBody = vec3(w.arena.sims[idx].invInertiaBody.x, T(1.0 / IzRef), w.arena.sims[idx].invInertiaBody.z)
  let subFrac = dEq / height
  let mx = T(0.022) * T(0.5 * KRho * KL * KL * KDr) / subFrac
  let my = T(0.223) * T(0.5 * KRho * KL * KL * KDr) / subFrac
  let jz = T(0.011) * T(0.5 * KRho * KL^4 * KDr) / subFrac
  discard w.marineSystem.attachMarineBody(b, hullPartFromShape(shape),
    addedMass = diagonalAddedMass[T](mx, T(0), my, T(0), jz, T(0)),
    hasAddedMass = true, useFroudeKrylov = false, useKirchhoffCoriolis = false)
  w.attachHullMmg(b, mp.kvlcc2L7Hull[T](), vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)))
  if crossFlow:
    w.attachHullCrossFlow(b, T(0.5), 20)
  let p = w.attachPropeller(b, vec3(T(-0.69 * KL), T(0), T(0)), vec3(T(1), T(0), T(0)),
    T(0.216), T(0.40), T(0.220), T(-0.69), mp.kvlcc2L7PropellerCurve[T](), shaftTau = T(shaftTau))
  let r = w.attachRudder(b, p, kvlcc2Rudder[T](symmetric), maxAngle = T(90.0 * PI / 180.0), maxRate = T(RudRate))
  w.setPropellerRps(p, T(NProp))
  discard w.setBodyLinVel(b, vec3(T(U0), T(0), T(0)))
  result = (w, b, p, r)

proc headingOf[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): float =
  let i = w.arena.denseIndex(b)
  let f = rotate(w.arena.sims[i].rot, vec3(T(1), T(0), T(0)))
  arctan2(-float(f.z), float(f.x))

proc unwrap(prev, cur: float): float =
  var d = cur - prev
  while d > PI: d -= 2 * PI
  while d < -PI: d += 2 * PI
  prev + d

proc rollPitch[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): tuple[roll, pitch: float] =
  ## Tilt of the body up axis away from world up, split into roll (about fwd) and pitch (about lateral).
  let q = w.arena.sims[w.arena.denseIndex(b)].rot
  let up = rotate(q, vec3(T(0), T(1), T(0)))
  let fwd = rotate(q, vec3(T(1), T(0), T(0)))
  let lat = rotate(q, vec3(T(0), T(0), T(-1)))
  (abs(deg(arctan2(float(lat.y), float(up.y)))), abs(deg(arctan2(float(fwd.y), float(up.y)))))

type TurnRes = tuple[ad, td, drift, maxRoll, maxPitch: float; finite: bool; hash: uint64]

proc runTurning[T: SomeFloat](sgn: float; symmetric = false; substeps = 1; parallel = false; threads = 1): TurnRes =
  var (w, b, p, r) = buildKvlcc2[T](symmetric, substeps, parallel, 0.0, threads)
  w.setRudderAngle(r, T(sgn * 35.0 * PI / 180.0))
  var pool = initForkJoinPool(max(1, threads))
  let dt = T(KH * float(substeps))
  let i = w.arena.denseIndex(b)
  let x0 = float(w.arena.sims[i].pos.x)
  let z0 = float(w.arena.sims[i].pos.z)
  var psiPrev = headingOf(w, b)
  var psi = psiPrev
  var pxPrev = 0.0
  var pzPrev = 0.0
  var gotAd = false
  var gotTd = false
  var t = 0.0
  result.finite = true
  while t < 600.0 and not gotTd:
    if parallel: w.stepParallel(dt, pool) else: w.step(dt)
    t += float(dt)
    let cur = headingOf(w, b)
    let psiNew = unwrap(psiPrev, cur)
    let a0 = abs(psi)
    let a1 = abs(psiNew)
    let px = float(w.arena.sims[i].pos.x) - x0
    let pz = -(float(w.arena.sims[i].pos.z) - z0)
    if not (finiteF(px) and finiteF(pz) and finiteF(psiNew)): result.finite = false
    if not gotAd and a1 >= PI / 2 and a0 < PI / 2:
      let f = (PI / 2 - a0) / max(1e-12, a1 - a0)
      result.ad = (pxPrev + f * (px - pxPrev)) / KL
      gotAd = true
    if not gotTd and a1 >= PI and a0 < PI:
      let f = (PI - a0) / max(1e-12, a1 - a0)
      result.td = abs(pzPrev + f * (pz - pzPrev)) / KL
      gotTd = true
    pxPrev = px
    pzPrev = pz
    psiPrev = cur
    psi = psiNew
    let rp = rollPitch(w, b)
    result.maxRoll = max(result.maxRoll, rp.roll)
    result.maxPitch = max(result.maxPitch, rp.pitch)
  pool.shutdown()
  let vb = rotate(conj(w.arena.sims[i].rot), w.arena.states[i].linVel)
  result.drift = deg(arctan2(-float(vb.z), float(vb.x)))
  result.hash = w.worldStateHash()

proc runZigzag[T: SomeFloat](sgn: float; substeps = 1): tuple[osa1, osa2: float] =
  ## 10/10 zig-zag. sgn = +1 starboard first, -1 port first. Overshoots in degrees.
  var (w, b, p, r) = buildKvlcc2[T](false, substeps)
  let dt = T(KH * float(substeps))
  w.setRudderAngle(r, T(sgn * 10.0 * PI / 180.0))
  var psiPrev = headingOf(w, b)
  var psi = psiPrev
  var phase = 0   # 0: waiting for psi = +10; 1: waiting for peak then psi = -10; 2: waiting for peak then psi = +10
  var peak = 0.0
  var t = 0.0
  while t < 400.0 and phase < 3:
    w.step(dt)
    t += float(dt)
    let cur = headingOf(w, b)
    psi = unwrap(psiPrev, cur)
    psiPrev = cur
    let ps = deg(psi) * sgn
    case phase
    of 0:
      if ps >= 10.0:
        w.setRudderAngle(r, T(-sgn * 10.0 * PI / 180.0))
        phase = 1
        peak = ps
    of 1:
      peak = max(peak, ps)
      if ps <= -10.0:
        result.osa1 = peak - 10.0
        w.setRudderAngle(r, T(sgn * 10.0 * PI / 180.0))
        phase = 2
        peak = ps
    of 2:
      peak = min(peak, ps)
      if ps >= 10.0:
        result.osa2 = -peak - 10.0
        phase = 3
    else: discard
  result

when defined(nimAllocStats):
  proc parseAllocCount(s: string): int64 =
    let idx = s.find("allocCount:")
    if idx < 0: return -1
    var p = idx + "allocCount:".len
    while p < s.len and s[p] in {' ', ':'}: inc p
    var v = 0'i64
    while p < s.len and s[p] in {'0'..'9'}:
      v = v * 10 + int64(ord(s[p]) - ord('0'))
      inc p
    v

proc note230Rudder[T: SomeFloat](): mp.RudderMmgCoeffs[T] =
  result = mp.kvlcc2L7Rudder[T]()
  result.eps = T(1.137)
  result.kappa = T(0.551)
  result.etaRatio = T(0.914)

proc runSlice58Suite(T: typedesc, label: string) =
  suite "Slice 58 Marine Propulsion [" & label & "]":

    test "S58-1: widget B4-70 bollard coefficients and thrust":
      let c = mp.fourierCurve(mp.b4_70Coeffs[T]())
      let ahead = mp.evalPropeller(c, T(0), T(2.05), T(4), T(1025))
      let rev = mp.evalPropeller(c, T(0), T(-2.05), T(4), T(1025))
      let den = T(1025) * T(2.05) * T(2.05) * T(256)
      let ktA = ahead.thrust / den
      let kqA = ahead.torque / (den * T(4))
      let ktR = rev.thrust / den
      let kqR = rev.torque / (den * T(4))
      echo &"  [S58-1 {label}] KT(0)={float(ktA):.6f} KQ(0)={float(kqA):.6f} KT_rev={float(ktR):.6f} KQ_rev={float(kqR):.6f} bollard={float(ahead.thrust)/1000:.3f} kN"
      check abs(float(ktA) - 0.4451) < 5e-5
      check abs(float(kqA) - 0.06660) < 5e-6
      check abs(abs(float(ktR)) - 0.3471) < 5e-5
      check abs(abs(float(kqR)) - 0.06280) < 5e-6
      check abs(float(ahead.thrust) / 490.8e3 - 1.0) < 1e-3

    test "S58-2: bollard pull, hull held by weld joint":
      var cfg = defaultSolverConfig[T]()
      cfg.substeps = 2
      cfg.enableSleeping = false
      var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(100))
      let shape = boxShape(vec3(T(20), T(4), T(8)))
      let mass = T(1025 * 40 * 16 * 4)
      let hull = w.createBody(defaultBodyDef[T](shape, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = mass))
      discard w.marineSystem.attachMarineBody(hull, hullPartFromShape(shape), useFroudeKrylov = false)
      let anchor = w.createBody(defaultBodyDef[T](boxShape(vec3(T(1), T(1), T(1))), btStatic, pos = vec3(T(0), T(0), T(0))))
      let jh = w.addJoint(weldJointDef[T](anchor, hull, zeroVec3[T](), zeroVec3[T](), hertz = T(60)))
      let tp = T(0.2)
      let p = w.attachPropeller(hull, vec3(T(-20), T(-2), T(0)), vec3(T(1), T(0), T(0)),
        T(4), T(0.39), tp, T(-0.5), mp.fourierCurve(mp.b4_70Coeffs[T]()))
      w.setPropellerRps(p, T(2.05))
      for _ in 0 ..< 600: w.step(T(1.0 / 60.0))
      let thrust = float(w.propellerThrust(p))
      let react = float(w.joints[int(jh.index)].lastForce)
      let expect = (1.0 - float(tp)) * thrust
      echo &"  [S58-2 {label}] thrust={thrust/1000:.3f} kN reaction={react/1000:.3f} kN (1-tP)T={expect/1000:.3f} kN relErr={abs(react-expect)/expect:.3e}"
      check abs(thrust / 490.8e3 - 1.0) < 1e-3
      check abs(react - expect) / expect < 1e-2

    test "S58-3: self-propulsion convergence (MMG R0)":
      var (w, b, p, r) = buildKvlcc2[T]()
      let i = w.arena.denseIndex(b)
      for _ in 0 ..< 60000: w.step(T(KH))
      let u = float(rotate(conj(w.arena.sims[i].rot), w.arena.states[i].linVel).x)
      let thrust = float(w.propellerThrust(p))
      let res = 0.5 * KRho * KL * KDr * u * abs(u) * 0.022
      let eff = (1.0 - 0.220) * thrust
      let resid = abs(eff - res) / abs(thrust)
      let tol = when T is float32: 1e-2 else: 1e-3
      echo &"  [S58-3 {label}] u={u:.6f} T={thrust:.4f} (1-tP)T={eff:.4f} R={res:.4f} residual/T={resid:.3e} tol={tol}"
      check resid < tol

    test "S58-4: KVLCC2 L7 35 deg turning circle vs 3-DOF reference":
      let tp = runTurning[T](1.0)
      let tm = runTurning[T](-1.0)
      echo &"  [S58-4 {label}] +35 AD/L={tp.ad:.4f} ({(tp.ad/2.5584-1)*100:+.2f}%) TD/L={tp.td:.4f} ({(tp.td/2.7022-1)*100:+.2f}%) roll={tp.maxRoll:.3f} pitch={tp.maxPitch:.3f}"
      echo &"  [S58-4 {label}] -35 AD/L={tm.ad:.4f} ({(tm.ad/2.4334-1)*100:+.2f}%) TD/L={tm.td:.4f} ({(tm.td/2.4605-1)*100:+.2f}%) roll={tm.maxRoll:.3f} pitch={tm.maxPitch:.3f}"
      check tp.finite and tm.finite
      check abs(tp.ad / 2.5584 - 1) < 0.03
      check abs(tp.td / 2.7022 - 1) < 0.03
      check abs(tm.ad / 2.4334 - 1) < 0.03
      check abs(tm.td / 2.4605 - 1) < 0.03
      let sp = runTurning[T](1.0, symmetric = true)
      let sm = runTurning[T](-1.0, symmetric = true)
      let dAd = abs(sp.ad - sm.ad) / abs(sp.ad)
      let dTd = abs(sp.td - sm.td) / abs(sp.td)
      let mirrorTol = when T is float32: 1e-3 else: 1e-9
      echo &"  [S58-4 {label}] symmetric gamma: +AD/L={sp.ad:.9f} -AD/L={sm.ad:.9f} relAD={dAd:.3e}; +TD/L={sp.td:.9f} -TD/L={sm.td:.9f} relTD={dTd:.3e}"
      check dAd < mirrorTol
      check dTd < mirrorTol

    test "S58-5: KVLCC2 10/10 zig-zag overshoot angles":
      let z = runZigzag[T](1.0)
      let zp = runZigzag[T](-1.0)
      echo &"  [S58-5 {label}] starboard-first OSA1={z.osa1:.4f} OSA2={z.osa2:.4f}; port-first OSA1={zp.osa1:.4f} OSA2={zp.osa2:.4f}"
      check abs(z.osa1 - 4.678) < 1.0
      check abs(z.osa2 - 12.174) < 1.0

    test "S58-6: crash stop with shaft lag":
      let c = mp.fourierCurve(mp.b4_70Coeffs[T]())
      let rc = note230Rudder[T]()
      let ua = mp.rudderSlipstreamUR(T(0), T(0), T(2.05), mp.evalPropeller(c, T(0), T(2.05), T(4), T(1025)).thrust, T(4), T(1025), rc.kappa, rc.etaRatio, rc.eps, rc.blendCosBeta)
      let ur = mp.rudderSlipstreamUR(T(0), T(0), T(-2.05), mp.evalPropeller(c, T(0), T(-2.05), T(4), T(1025)).thrust, T(4), T(1025), rc.kappa, rc.etaRatio, rc.eps, rc.blendCosBeta)
      echo &"  [S58-6 {label}] widget bollard uR ahead={float(ua):.5f} reverse={float(ur):.5f}"
      check abs(float(ua) - 5.22866) < 1e-4
      check abs(float(ur) + 3.76254) < 1e-4
      # KVLCC2 crash stop, shaft tau scaled from 5 s full scale
      let tau = 5.0 / sqrt(320.0 / 7.0)
      var (w, b, p, r) = buildKvlcc2[T](false, 1, false, tau)
      w.propulsionSystem.propellers[int(int32(p))].curve = mp.fourierCurve(mp.b4_70Coeffs[T]())
      let i = w.arena.denseIndex(b)
      let hc = T(0.0025)
      for _ in 0 ..< 12000: w.step(hc)
      let bollard = abs(float(mp.evalPropeller(mp.fourierCurve(mp.b4_70Coeffs[T]()), T(0), T(NProp), T(0.216), T(KRho)).thrust))
      w.setPropellerRps(p, T(-NProp))
      var prevT = float(w.propellerThrust(p))
      var maxJump = 0.0
      var allFinite = true
      var stopped = false
      var tStop = 0.0
      for k in 0 ..< 240000:
        w.step(hc)
        let th = float(w.propellerThrust(p))
        let uin = float(w.rudderInflow(r))
        if not (finiteF(th) and finiteF(uin)): allFinite = false
        maxJump = max(maxJump, abs(th - prevT))
        prevT = th
        let u = float(rotate(conj(w.arena.sims[i].rot), w.arena.states[i].linVel).x)
        if not finiteF(u): allFinite = false
        if u <= 0 and not stopped:
          stopped = true
          tStop = float(k + 1) * float(hc)
          break
      echo &"  [S58-6 {label}] tau={tau:.3f}s bollardT={bollard:.3f} N maxJump={maxJump:.4f} N ({maxJump/bollard*100:.3f}% of bollard) stopped={stopped} tStop={tStop:.2f}s finite={allFinite}"
      check allFinite
      check stopped
      check maxJump / bollard < 0.02

    test "S58-7: propeller against mooring line":
      var cfg = defaultSolverConfig[T]()
      cfg.substeps = 4
      cfg.enableSleeping = false
      var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(100))
      let shape = boxShape(vec3(T(20), T(4), T(8)))
      let mass = T(1025 * 40 * 16 * 4)
      let hull = w.createBody(defaultBodyDef[T](shape, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = mass))
      discard w.marineSystem.attachMarineBody(hull, hullPartFromShape(shape), useFroudeKrylov = false,
        morison = MorisonParams[T](cdLin: T(20), cdQuad: T(0), cdAng: T(0), areaRef: T(128), lengthRef: T(40)))
      w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(100), seabedEnabled = false, useMarineEnv = false)
      var lt = defaultMoorLineType[T]()
      lt.ea = T(1e8)
      lt.massPerLen = T(5)
      let li = w.addMooringLine(lt, 8, T(40), moorFixed(vec3(T(-60), T(0), T(0))), moorBody(hull, vec3(T(-20), T(0), T(0))))
      check li >= 0
      let tp = T(0.2)
      let p = w.attachPropeller(hull, vec3(T(20), T(-2), T(0)), vec3(T(1), T(0), T(0)),
        T(4), T(0.39), tp, T(-0.5), mp.fourierCurve(mp.b4_70Coeffs[T]()))
      w.setPropellerRps(p, T(2.05))
      for _ in 0 ..< 7200: w.step(T(1.0 / 60.0))
      let thrust = float(w.propellerThrust(p))
      let tens = float(w.mooringFairleadTension(li))
      let expect = (1.0 - float(tp)) * thrust
      let u = float(w.arena.states[w.arena.denseIndex(hull)].linVel.x)
      echo &"  [S58-7 {label}] thrust={thrust/1000:.3f} kN tension={tens/1000:.3f} kN (1-tP)T={expect/1000:.3f} kN relErr={abs(tens-expect)/expect:.3e} u={u:.4e}"
      check abs(tens - expect) / expect < 0.02

    test "S58-8: determinism serial == stepParallel 1/4/8, snapshot mid-crash-stop":
      proc runDet(threads: int): uint64 =
        var (w, b, p, r) = buildKvlcc2[T](false, 2, threads > 0, 0.5, max(1, threads))
        w.setRudderAngle(r, T(20.0 * PI / 180.0))
        var pool = initForkJoinPool(max(1, threads))
        for k in 0 ..< 1500:
          if k == 500: w.setPropellerRps(p, T(-NProp))
          if threads > 0: w.stepParallel(T(2 * KH), pool) else: w.step(T(2 * KH))
        pool.shutdown()
        w.worldStateHash()
      let hS = runDet(0)
      let h1 = runDet(1)
      let h4 = runDet(4)
      let h8 = runDet(8)
      echo &"  [S58-8 {label}] serial={hS:016X} T1={h1:016X} T4={h4:016X} T8={h8:016X}"
      check hS == h1 and hS == h4 and hS == h8

      var (w, b, p, r) = buildKvlcc2[T](false, 1, false, 0.5)
      w.setRudderAngle(r, T(10.0 * PI / 180.0))
      for _ in 0 ..< 2000: w.step(T(KH))
      w.setPropellerRps(p, T(-NProp))
      for _ in 0 ..< 150: w.step(T(KH))
      let s = saveWorldBytes(w)
      check s.error == seOk
      check ssPropulsion in snapshotSubsystems(s.data)
      let hSnap = w.worldStateHash()
      var refr = w
      for _ in 0 ..< 600: refr.step(T(KH))
      let hRef = refr.worldStateHash()
      var f = initWorld[T]()
      check restoreWorldBytes(f, s.data) == seOk
      check f.worldStateHash() == hSnap
      for _ in 0 ..< 600: f.step(T(KH))
      let hF = f.worldStateHash()
      echo &"  [S58-8 {label}] snapshot bytes={s.data.len} hSnap={hSnap:016X} hRef+600={hRef:016X} restored+600={hF:016X}"
      check hF == hRef
      check hRef != hSnap

      when defined(nimAllocStats):
        var (wa, ba, pa, ra) = buildKvlcc2[T]()
        for _ in 0 ..< 50: wa.step(T(KH))
        let s0 = getAllocStats()
        for _ in 0 ..< 200: wa.step(T(KH))
        let s1 = getAllocStats()
        let da = parseAllocCount($s1) - parseAllocCount($s0)
        echo &"  [S58-8 {label}] steady-state allocations over 200 steps: {da}"
        check da == 0

    test "S58-9: constant-thrust propeller on submerged sphere (added-mass coupling)":
      var dvs: seq[float] = @[]
      for amOn in [true, false]:
        for subs in [1, 2, 4, 8]:
          var cfg = defaultSolverConfig[T]()
          cfg.substeps = subs
          cfg.enableSleeping = false
          
          var w = initWorld[T](cfg = cfg, initialBodyCap = 4)
          w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(100))
          let shape = sphereShape(T(0.5))
          let b = w.createBody(defaultBodyDef[T](shape, btDynamic, pos = vec3(T(0), T(-3.0), T(0)), mass = T(536.689)))
          let am = sphereAddedMass[T](T(1025), T(0.5))
          discard w.marineSystem.attachMarineBody(b, hullPartFromShape(shape), addedMass = am,
            hasAddedMass = amOn, useFroudeKrylov = false)
          # constant thrust: quadratic KT with k1 = k2 = 0, T = rho n^2 D^4 k0 = 1000 N
          let n = T(1)
          let d = T(1)
          let k0 = T(1000) / (T(1025) * n * n * d * d * d * d)
          let p = w.attachPropeller(b, zeroVec3[T](), vec3(T(1), T(0), T(0)), d, T(0), T(0), T(0),
            mp.quadraticKtCurve(k0, T(0), T(0)))
          w.setPropellerRps(p, n)
          let vStart = float(w.arena.states[w.arena.denseIndex(b)].linVel.x)
          let steps = 60
          for _ in 0 ..< steps:
            w.applyForce(b, vec3(T(0), T(0), T(0)))
            w.step(T(1.0 / 60.0))
          let dv = float(w.arena.states[w.arena.denseIndex(b)].linVel.x) - vStart
          dvs.add(dv)
          let fUser = w.arena.sims[w.arena.denseIndex(b)].force
          check fUser.x == T(0) and fUser.y == T(0) and fUser.z == T(0)
          echo &"  [S58-9 {label}] addedMass={amOn} substeps={subs} dv={dv:.6f} thrust={float(w.propellerThrust(p)):.4f}"
      let tol = when T is float32: 1e-4 else: 1e-5
      for k in 0 .. 3:
        check abs(dvs[k] - 1.242185) < tol
        check abs(dvs[4 + k] - 1.863277) < tol
      # user applyForce on the same body unchanged: compare accumulator path with and without propulsion
      proc userForceDv(withProp: bool): float =
        var cfg = defaultSolverConfig[T]()
        cfg.substeps = 1
        cfg.enableSleeping = false
        
        var w = initWorld[T](cfg = cfg, initialBodyCap = 4)
        w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(100))
        let shape = sphereShape(T(0.5))
        let b = w.createBody(defaultBodyDef[T](shape, btDynamic, pos = vec3(T(0), T(-3.0), T(0)), mass = T(536.689)))
        discard w.marineSystem.attachMarineBody(b, hullPartFromShape(shape), addedMass = sphereAddedMass[T](T(1025), T(0.5)),
          hasAddedMass = true, useFroudeKrylov = false)
        if withProp:
          let p = w.attachPropeller(b, zeroVec3[T](), vec3(T(1), T(0), T(0)), T(1), T(0), T(0), T(0),
            mp.quadraticKtCurve(T(0), T(0), T(0)))
          w.setPropellerRps(p, T(1))
        for _ in 0 ..< 60:
          w.applyForce(b, vec3(T(1000), T(0), T(0)))
          w.step(T(1.0 / 60.0))
        float(w.arena.states[w.arena.denseIndex(b)].linVel.x)
      let dUser = userForceDv(false)
      let dUserProp0 = userForceDv(true)
      echo &"  [S58-9 {label}] user applyForce dv without prop={dUser:.6f} with zero-thrust prop={dUserProp0:.6f}"
      check abs(dUser - 1.242185) < tol
      check abs(dUserProp0 - dUser) < tol

    test "S58-10: unified slipstream equals MMG uR in Q1; straight-line acceleration":
      let rc = mp.kvlcc2L7Rudder[float64]()
      var maxRel = 0.0
      var u = 0.05
      while u <= 20.0:
        let n = 17.95
        let d = 0.216
        let wp = 0.40
        let va = (1.0 - wp) * u
        let pe = mp.evalPropeller(mp.kvlcc2L7PropellerCurve[float64](), va, n, d, 1025.0)
        let j = va / (n * d)
        let kt = 0.2931 - 0.2753 * j - 0.1385 * j * j
        let urOrig = rc.eps * va * sqrt(rc.etaRatio * (1.0 + rc.kappa * (sqrt(1.0 + 8.0 * kt / (PI * j * j)) - 1.0))^2 + (1.0 - rc.etaRatio))
        let urNew = mp.rudderSlipstreamUR(va, va, n, pe.thrust, d, 1025.0, rc.kappa, rc.etaRatio, rc.eps, rc.blendCosBeta)
        maxRel = max(maxRel, abs(urNew - urOrig) / abs(urOrig))
        u += 0.05
      echo &"  [S58-10 {label}] max rel diff unified vs original MMG uR in Q1: {maxRel:.3e}"
      check maxRel < 1e-12
      var (w, b, p, r) = buildKvlcc2[T]()
      let i = w.arena.denseIndex(b)
      let uStart = float(rotate(conj(w.arena.sims[i].rot), w.arena.states[i].linVel).x)
      w.step(T(KH))
      let uEnd = float(rotate(conj(w.arena.sims[i].rot), w.arena.states[i].linVel).x)
      let acc = (uEnd - uStart) / KH
      echo &"  [S58-10 {label}] straight-line du/dt at t=0: {acc:.6f} m/s^2 (ref +0.02306, rel {(acc/0.02306-1)*100:+.3f}%)"
      check abs(acc / 0.02306 - 1) < 0.01

    test "S58-A: adversarial sweep":
      var bad = 0
      var maxV = 0.0
      var cases = 0
      for subs in [1, 2, 4, 8]:
        for variant in 0 .. 5:
          var (w, b, p, r) = buildKvlcc2[T](false, subs, variant mod 2 == 1, 0.2, 4, crossFlow = variant == 5)
          var pool = initForkJoinPool(4)
          let i = w.arena.denseIndex(b)
          case variant
          of 1:
            w.setRudderAngle(r, T(90.0 * PI / 180.0))
            discard w.setBodyLinVel(b, vec3(T(-2), T(0), T(0.5)))
          of 2:
            w.setRudderAngle(r, T(-90.0 * PI / 180.0))
            w.propulsionSystem.propellers[int(int32(p))].wP0 = T(0.49)
            w.propulsionSystem.propellers[int(int32(p))].tP = T(0.9)
          of 3:
            w.setRudderAngle(r, T(35.0 * PI / 180.0))
            w.propulsionSystem.propellers[int(int32(p))].wP0 = T(0)
            w.propulsionSystem.propellers[int(int32(p))].tP = T(-0.5)
            discard w.setBodyLinVel(b, vec3(T(6), T(0), T(0)))  # windmilling: fast ahead, modest n
          of 4:
            # partial emergence: lift hull to ~25% submergence
            w.arena.sims[i].pos.y = w.arena.sims[i].pos.y + T(0.92 * 0.75 - (0.92 / 2 - KNabla / (KL * KB)))
            w.setRudderAngle(r, T(-35.0 * PI / 180.0))
          of 5:
            w.setRudderAngle(r, T(45.0 * PI / 180.0))
          else:
            w.setRudderAngle(r, T(35.0 * PI / 180.0))
          let dt = T(KH * float(subs))
          for k in 0 ..< (3000 div subs):
            let tt = float(k * subs) * KH
            if tt > 5.0 and tt < 10.0: w.setPropellerRps(p, T(-NProp))
            elif tt >= 10.0 and tt < 12.0: w.setPropellerRps(p, T(0))
            elif tt >= 12.0: w.setPropellerRps(p, T(NProp * 0.3))
            if variant mod 2 == 1: w.stepParallel(dt, pool) else: w.step(dt)
            let s = w.arena.states[i]
            let sp = float(length(s.linVel))
            let om = float(length(s.angVel))
            let th = float(w.propellerThrust(p))
            let ur = float(w.rudderInflow(r))
            let fn = float(w.rudderNormalForce(r))
            if not (finiteF(sp) and finiteF(om) and finiteF(th) and finiteF(ur) and finiteF(fn) and
                    finiteF(float(w.arena.sims[i].pos.x)) and finiteF(float(w.arena.sims[i].pos.y))):
              inc bad
            maxV = max(maxV, sp)
          pool.shutdown()
          inc cases
      # uR continuity across n = 0 for dn = 1e-4 rps
      let rc = mp.kvlcc2L7Rudder[float64]()
      var maxStep = 0.0
      for va in [-1.0, -0.2, 0.0, 0.3, 1.0]:
        var n = -0.01
        var prev = 0.0
        var first = true
        while n <= 0.01:
          let pe = mp.evalPropeller(mp.kvlcc2L7PropellerCurve[float64](), va, n, 0.216, 1025.0)
          let ur = mp.rudderSlipstreamUR(va, va, n, pe.thrust, 0.216, 1025.0, rc.kappa, rc.etaRatio, rc.eps, rc.blendCosBeta)
          if not first: maxStep = max(maxStep, abs(ur - prev))
          prev = ur
          first = false
          n += 1e-4
      echo &"  [S58-A {label}] cases={cases} nonFinite={bad} maxSpeed={maxV:.4f} m/s max |duR| across n=0 (dn=1e-4)={maxStep:.3e}"
      check bad == 0
      check maxV < 50.0
      check maxStep < 0.01

runSlice58Suite(float64, "f64")
runSlice58Suite(float32, "f32")
