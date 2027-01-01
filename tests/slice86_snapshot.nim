## S86-7 determinism and hydraulic snapshots. Included by test_slice86_hydraulic.nim.

type DetRig[T] = object
  w: PhysicsWorld[T]
  bodies: seq[BodyHandle]
  cyl: seq[HydraulicHandle]

proc makeDet[T](): DetRig[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 4
  cfg.velocityIterations = 2
  result.w = initWorld[T](cfg)
  for k in 0 ..< 8:
    let z = T(float(k) * 4.0)
    let b = result.w.createSphereBody(T(0.15), vec3(T(1.5), T(0), z), T(500 + 250 * k), btDynamic,
      collisionLayer = 0'u32, collisionMask = 0'u32)
    var d = HydraulicCylinderDef[T](bodyA: InvalidBodyHandle, bodyB: b,
      anchorA: vec3(T(0), T(0), z), anchorB: zeroVec3[T](),
      boreArea: T(0.0126), rodSideArea: T(0.0069), closedLength: T(1), stroke: T(0.65),
      deadVolumeA: T(2e-4), deadVolumeB: T(2e-4), bulkModulus: T(1.2e9),
      viscousFriction: T(2e4), theta: T(if k mod 2 == 0: 0.6 else: 0.5))
    if k mod 2 == 1:
      let barrel = result.w.createSphereBody(T(0.15), vec3(T(0), T(0), z), T(3000), btDynamic,
        collisionLayer = 0'u32, collisionMask = 0'u32)
      d.bodyA = barrel
      d.anchorA = zeroVec3[T]()
      result.bodies.add barrel
    var supply = defaultSupply[T](T(20e6))
    supply.reliefCrack = T(22e6)
    supply.reliefFull = T(24e6)
    supply.reliefArea = T(1e-5)
    result.bodies.add b
    result.cyl.add result.w.addHydraulicCylinder(d, defaultValve[T](T(1.2e-4)), supply)

proc advanceDet[T](r: var DetRig[T]; i: int; pool: ptr ForkJoinPool) =
  for k in 0 ..< r.cyl.len:
    if r.w.isHydraulicAlive(r.cyl[k]):
      let u = if i < 70: 0.4 + 0.07 * float(k) elif i < 110: -0.8 else: 0.2
      discard r.w.setValveCommand(r.cyl[k], T(u))
  let dt = T(1) / T(120)
  if pool == nil: r.w.step(dt) else: r.w.stepParallel(dt, pool[])

proc testDeterminism[T](label: string) =
  var p4 = initForkJoinPool(4)
  var p8 = initForkJoinPool(8)
  var serial = makeDet[T]()
  var four = makeDet[T]()
  var eight = makeDet[T]()

  # Save a fresh world built only with bodies, without ever adding a cylinder.
  var legacyWorld = initWorld[T](serial.w.cfg)
  discard legacyWorld.createSphereBody(T(0.2), vec3(T(1.5), T(0), T(0)), T(1000), btDynamic,
    collisionLayer = 0'u32, collisionMask = 0'u32)
  let legacy = saveWorldBytes(legacyWorld)
  expect(legacy.error == seOk, &"{label} S86-7 save legacy")
  expect(ssHydraulics notin snapshotSubsystems(legacy.data), &"{label} S86-7 legacy has no hydraulic chunk")

  var restored: DetRig[T]
  var saved: SnapshotSaveResult
  var same = true
  for i in 0 ..< 160:
    if i == 90:
      saved = four.w.saveWorldBytes()
      expect(saved.error == seOk, &"{label} S86-7 save mid-motion: {saved.error}")
      expect(ssHydraulics in snapshotSubsystems(saved.data), &"{label} S86-7 hydraulic chunk present")
      var loaded = loadWorldBytes[T](saved.data)
      expect(loaded.error == seOk, &"{label} S86-7 load mid-motion: {loaded.error}")
      restored = DetRig[T](w: move(loaded.world), bodies: four.bodies, cyl: four.cyl)
      let again = restored.w.saveWorldBytes()
      expect(again.error == seOk and again.data == saved.data, &"{label} S86-7 snapshot bytes round trip")
    serial.advanceDet(i, nil)
    four.advanceDet(i, addr p4)
    eight.advanceDet(i, addr p8)
    if i >= 90:
      restored.advanceDet(i, addr p4)
      if restored.w.worldStateHash() != four.w.worldStateHash(): same = false
    if i mod 40 == 39:
      let h0 = serial.w.worldStateHash()
      expect(h0 == four.w.worldStateHash() and h0 == eight.w.worldStateHash(),
        &"{label} S86-7 serial/4/8 differ at step {i}")
  let hs = serial.w.worldStateHash()
  expect(hs == four.w.worldStateHash() and hs == eight.w.worldStateHash(), &"{label} S86-7 final serial/4/8")
  expect(same and restored.w.worldStateHash() == hs, &"{label} S86-7 restored continuation differs")
  let finalA = serial.w.saveWorldBytes()
  let finalB = restored.w.saveWorldBytes()
  expect(finalA.error == seOk and finalB.error == seOk and finalA.data == finalB.data,
    &"{label} S86-7 final snapshot differs after restore")

  # Removing a cylinder and reusing its slot preserves generations across a restore.
  let removed = restored.cyl[2]
  let def = restored.w.hydraulicDef(removed)
  expect(restored.w.removeHydraulicCylinder(removed), &"{label} S86-7 remove")
  let removedBytes = restored.w.saveWorldBytes()
  var afterRemove = loadWorldBytes[T](removedBytes.data)
  expect(afterRemove.error == seOk, &"{label} S86-7 load after removal")
  let h1 = restored.w.addHydraulicCylinder(def, defaultValve[T](T(1.2e-4)), defaultSupply[T](T(20e6)))
  let h2 = afterRemove.world.addHydraulicCylinder(def, defaultValve[T](T(1.2e-4)), defaultSupply[T](T(20e6)))
  expect(h1.index == h2.index and h1.gen == h2.gen and h1.gen != removed.gen,
    &"{label} S86-7 handle reuse after restore")

  # Restore an old snapshot into a world that currently contains cylinders.
  let err = restored.w.restoreWorldBytes(legacy.data)
  expect(err == seOk, &"{label} S86-7 restore old snapshot: {err}")
  expect(restored.w.hydraulicCount() == 0, &"{label} S86-7 old snapshot left cylinders behind")
  legacyWorld.step(T(1) / T(120))
  restored.w.step(T(1) / T(120))
  expect(restored.w.worldStateHash() == legacyWorld.worldStateHash(), &"{label} S86-7 old snapshot continuation")
  echo &"[{label}] S86-7 determinism: serial={hs:016x} 4={four.w.worldStateHash():016x} 8={eight.w.worldStateHash():016x} restored={finalB.data == finalA.data} legacy={err}"
  p4.shutdown()
  p8.shutdown()
