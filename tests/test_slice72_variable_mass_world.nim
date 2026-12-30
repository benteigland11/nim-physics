## Build Slice 72 (vault Notes 285-288): variable-mass world tests — lander end-to-end (S72-9),
## snapshot VMAS bit 13, determinism S == T1 == T4 == T8 (S72-10), attach errors and detach.
import std/[math, strformat, unittest]
import nim_physics
import ./slice72_variable_mass_gates

type Lander[T] = object
  b: BodyHandle
  h: VariableMassHandle

proc addLander[T](w: var PhysicsWorld[T]; x, z, y: float64): Lander[T] =
  ## Body (0.35, 0.45, 0.6) plus four legs; two slosh tanks fed to two nozzles.
  var kids = @[compoundChildInput(boxShape(v3[T](0.35, 0.45, 0.6)), mass = T(4))]
  for sx in [-1.0, 1.0]:
    for sz in [-1.0, 1.0]:
      kids.add compoundChildInput(boxShape(v3[T](0.05, 0.2, 0.05)),
        transform(identityQuat[T](), v3[T](0.3 * sx, -0.6, 0.5 * sz)), mass = T(0.1))
  let c = buildCompoundShape[T](kids)
  result.b = w.createCompoundBody(c, btDynamic, v3[T](x, y, z))
  let q = w.bodyRot(result.b)
  doAssert abs(float64(q.w)) > 1.0 - 1e-6, "lander principal frame must equal the authoring frame"
  let a = w.addVariableMass(result.b, T(40), zeroVec3[T](), v3[T](4, 3, 2),
    [tank[T](v3[T](0, 0.1, 0.25), 1, 1, 0.15, 0.5, 900, 25, true, 1e-3),
     tank[T](v3[T](0, 0.1, -0.25), 1, 1, 0.15, 0.5, 900, 25, true, 1e-3)],
    [engine[T](0, v3[T](0, -0.5, 0.25), v3[T](0, 1, 0), 2.0, 600, 0.1, 1.0),
     engine[T](1, v3[T](0, -0.5, -0.25), v3[T](0, 1, 0), 2.0, 600, 0.1, 1.0)])
  doAssert a.err == vmOk
  result.h = a.handle

proc contactPoints[T](w: PhysicsWorld[T]): int =
  for c in w.cache.prev: result += c.manifold.count  # endFrame swaps: prev = last step's manifolds

proc maxPenetration[T](w: PhysicsWorld[T]): float64 =
  for c in w.cache.prev:
    for k in 0 ..< c.manifold.count:
      result = max(result, float64(c.manifold.points[k].penetration))

proc groundWorld[T](): PhysicsWorld[T] =
  result = vmWorld[T](v3[T](0, -G0, 0))
  discard result.createStaticBox(v3[T](30, 0.5, 30), v3[T](0, -0.5, 0))

proc setThrottle[T](w: var PhysicsWorld[T]; l: Lander[T]; t: float64) =
  for e in 0 .. 1: doAssert w.setEngineThrottle(l.h, e, T(t)) == vmOk

type LanderRun = object
  minPhaseA, startA: int
  maxPen, restSpeed, liftHeight: float64
  touchdownStep: int
  shiftsA: int

proc landerRun[T](): LanderRun =
  var w = groundWorld[T]()
  let l = w.addLander(0, 0, 0.83)
  let dt = 1.0 / 240.0
  for s in 0 ..< 240: w.step(T(dt))            # settle on the legs
  result.startA = w.contactPoints()
  result.minPhaseA = result.startA
  # Phase A: burn below the weight while standing (CoM shifts with persistent contacts).
  w.setThrottle(l, 0.15)
  for s in 0 ..< 240:
    let sh = f3(w.comShiftBody(l.h))
    w.step(T(dt))
    if n3(d3(f3(w.comShiftBody(l.h)), sh)) > 0.0: inc result.shiftsA
    result.minPhaseA = min(result.minPhaseA, w.contactPoints())
    result.maxPen = max(result.maxPen, w.maxPenetration())
  # Phase B: lift off, cut off, fall back, touch down, come to rest.
  let y0 = float64(w.bodyPos(l.b).y)
  w.setThrottle(l, 1.0)
  for s in 0 ..< 120: w.step(T(dt))
  w.setThrottle(l, 0.0)
  var airborne = false
  result.touchdownStep = -1
  for s in 0 ..< 240 * 8:
    w.step(T(dt))
    result.liftHeight = max(result.liftHeight, float64(w.bodyPos(l.b).y) - y0)
    let n = w.contactPoints()
    if n == 0: airborne = true
    if airborne and n > 0 and result.touchdownStep < 0: result.touchdownStep = s
    result.maxPen = max(result.maxPen, w.maxPenetration())
    if result.touchdownStep >= 0 and s == result.touchdownStep + 3 * 240:
      result.restSpeed = n3(f3(w.arena.getState(l.b).linVel))
      break

proc burningWorld[T](n: int): PhysicsWorld[T] =
  result = groundWorld[T]()
  for i in 0 ..< n:
    let l = result.addLander(float64(i mod 4) * 2.5 - 3.75, float64(i div 4) * 2.5, 0.9)
    for e in 0 .. 1:
      discard result.setEngineThrottle(l.h, e, T(0.5 + 0.1 * float64(i mod 3)))
      discard result.setEngineGimbal(l.h, e, T(0.04 * float64(e * 2 - 1)), T(0.02))

proc detRun[T](threads: int; steps: int): seq[uint64] =
  var w = burningWorld[T](8)
  if threads == 0:
    for s in 0 ..< steps:
      w.step(T(1.0 / 240.0))
      result.add w.worldStateHash()
  else:
    var pool = initForkJoinPool(threads)
    for s in 0 ..< steps:
      w.stepParallel(T(1.0 / 240.0), pool)
      result.add w.worldStateHash()
    pool.shutdown()

proc snapshotRoundTrip[T](): tuple[ok, hashEq, bytesEq, maskOk: bool] =
  var w = groundWorld[T]()
  let l = w.addLander(0, 0, 0.83)
  w.setThrottle(l, 1.0)
  for s in 0 ..< 60: w.step(T(1.0 / 240.0))     # mid-burn, airborne
  let snap = saveWorldBytes(w)
  result.ok = snap.error == seOk
  result.maskOk = ssVariableMass in snapshotSubsystems(snap.data)
  for s in 0 ..< 60: w.step(T(1.0 / 240.0))
  let h1 = w.worldStateHash()
  var w2 = initWorld[T]()
  result.ok = result.ok and restoreWorldBytes(w2, snap.data) == seOk
  let again = saveWorldBytes(w2)
  result.bytesEq = again.error == seOk and again.data == snap.data
  for s in 0 ..< 60: w2.step(T(1.0 / 240.0))
  result.hashEq = w2.worldStateHash() == h1

proc noComponentBytes[T](): tuple[noBit, noTag: bool] =
  var w = groundWorld[T]()
  let c = buildCompoundShape[T]([compoundChildInput(boxShape(v3[T](0.3, 0.5, 0.8)), mass = T(1))])
  discard w.createCompoundBody(c, btDynamic, v3[T](0, 1, 0))
  for s in 0 ..< 30: w.step(T(1.0 / 240.0))
  let snap = saveWorldBytes(w)
  result.noBit = ssVariableMass notin snapshotSubsystems(snap.data)
  result.noTag = true
  for i in 0 .. snap.data.len - 4:
    if snap.data[i] == byte('V') and snap.data[i+1] == byte('M') and snap.data[i+2] == byte('A') and snap.data[i+3] == byte('S'):
      result.noTag = false

proc attachErrors[T](): seq[(string, VmError, VmError)] =
  var w = groundWorld[T]()
  let goodTank = tank[T](v3[T](0, 0.1, 0), 1, 1, 0.2, 0.5, 900, 20)
  let goodEng = engine[T](0, v3[T](0, -0.6, 0), v3[T](0, 1, 0), 2, 300)
  let boxBody = w.createBody(defaultBodyDef[T](boxShape(v3[T](0.3, 0.5, 0.8)), btDynamic, pos = v3[T](5, 1, 0), mass = T(1)))
  let c = buildCompoundShape[T]([compoundChildInput(boxShape(v3[T](0.3, 0.5, 0.8)), mass = T(1))])
  let kin = w.createCompoundBody(c, btKinematic, v3[T](8, 1, 0))
  let dyn = w.createCompoundBody(c, btDynamic, v3[T](0, 1, 0))
  template tryAttach(body: BodyHandle; dry: float64; tanks: openArray[VmTankDesc[T]]; engines: openArray[VmEngineDesc[T]]): VmError =
    w.addVariableMass(body, T(dry), zeroVec3[T](), v3[T](1, 1, 1), tanks, engines).err
  result.add ("box body", tryAttach(boxBody, 10, [goodTank], [goodEng]), vmNotCompound)
  result.add ("kinematic compound", tryAttach(kin, 10, [goodTank], [goodEng]), vmNotDynamic)
  result.add ("dry mass <= 0", tryAttach(dyn, -1, [goodTank], [goodEng]), vmBadParam)
  var over = goodTank
  over.propMass = T(1e4)
  result.add ("propellant above capacity", tryAttach(dyn, 10, [over], [goodEng]), vmBadParam)
  var badEng = goodEng
  badEng.tank = 3
  result.add ("engine tank index", tryAttach(dyn, 10, [goodTank], [badEng]), vmBadParam)
  var zeroAxis = goodEng
  zeroAxis.axisBody = zeroVec3[T]()
  result.add ("zero thrust axis", tryAttach(dyn, 10, [goodTank], [zeroAxis]), vmBadParam)
  var badAxis = goodTank
  badAxis.axis = 3
  result.add ("tank axis index", tryAttach(dyn, 10, [badAxis], [goodEng]), vmMisalignedTank)
  var offAxis = goodTank
  offAxis.centerBody = v3[T](0.3, 0.3, 0)
  result.add ("tank off principal axes (products of inertia)", tryAttach(dyn, 10, [offAxis], [goodEng]), vmMisalignedTank)
  var nan = goodTank
  nan.radius = T(NaN)
  result.add ("non-finite radius", tryAttach(dyn, 10, [nan], [goodEng]), vmBadParam)
  let ok = w.addVariableMass(dyn, T(10), zeroVec3[T](), v3[T](1, 1, 1), [goodTank], [goodEng])
  result.add ("valid attach", ok.err, vmOk)
  result.add ("second attach on the same body", tryAttach(dyn, 10, [goodTank], [goodEng]), vmBadParam)
  let gone = w.createCompoundBody(c, btDynamic, v3[T](-5, 1, 0))
  discard w.destroyBody(gone)
  result.add ("dead body", tryAttach(gone, 10, [goodTank], [goodEng]), vmBadHandle)
  result.add ("throttle bad engine", w.setEngineThrottle(ok.handle, 5, T(1)), vmBadParam)
  result.add ("throttle out of range", w.setEngineThrottle(ok.handle, 0, T(1.5)), vmBadParam)
  result.add ("gimbal bad handle", w.setEngineGimbal(VariableMassHandle(42'i32), 0, T(0), T(0)), vmBadHandle)
  result.add ("remove", w.removeVariableMass(ok.handle), vmOk)
  result.add ("throttle after remove", w.setEngineThrottle(ok.handle, 0, T(1)), vmBadHandle)
  result.add ("remove twice", w.removeVariableMass(ok.handle), vmBadHandle)

suite "Slice 72 variable-mass world":
  test "S72-9 lander end-to-end (f64 and f32)":
    for prec in ["f64", "f32"]:
      let r = if prec == "f64": landerRun[float64]() else: landerRun[float32]()
      echo &"  [S72-9 {prec}] contacts start={r.startA} min during standing burn={r.minPhaseA} (CoM-shift steps {r.shiftsA}); lift={r.liftHeight:.3f} m touchdown step={r.touchdownStep} max pen={r.maxPen * 1000:.2f} mm rest |v| 3 s after touchdown={r.restSpeed:.3e} m/s"
      check r.startA > 0
      check r.shiftsA > 200
      check r.minPhaseA >= r.startA
      check r.liftHeight > 0.05
      check r.touchdownStep >= 0
      check r.maxPen <= 0.01
      check r.restSpeed < 1e-3

  test "S72-9 snapshot VMAS bit 13 round-trips bit-exactly mid-burn; no-component worlds unchanged":
    for prec in ["f64", "f32"]:
      let r = if prec == "f64": snapshotRoundTrip[float64]() else: snapshotRoundTrip[float32]()
      echo &"  [S72-9 snapshot {prec}] ok={r.ok} mask bit 13={r.maskOk} re-save bytes equal={r.bytesEq} continued hash equal={r.hashEq}"
      check r.ok and r.maskOk and r.bytesEq and r.hashEq
      let n = if prec == "f64": noComponentBytes[float64]() else: noComponentBytes[float32]()
      check n.noBit and n.noTag

  test "S72-10 determinism S == T1 == T4 == T8 (8 burning landers)":
    for prec in ["f64", "f32"]:
      var same = true
      if prec == "f64":
        let s = detRun[float64](0, 240)
        for th in [1, 4, 8]: same = same and detRun[float64](th, 240) == s
      else:
        let s = detRun[float32](0, 240)
        for th in [1, 4, 8]: same = same and detRun[float32](th, 240) == s
      echo &"  [S72-10 {prec}] S == T1 == T4 == T8 over 240 steps: {same}"
      check same

  test "attach errors (every VmError) and detach":
    for prec in ["f64", "f32"]:
      let rows = if prec == "f64": attachErrors[float64]() else: attachErrors[float32]()
      for (name, got, want) in rows:
        if got != want: echo &"  [attach {prec}] {name}: got {got}, want {want}"
        check got == want
      echo &"  [attach {prec}] {rows.len} cases"
