## Slice 41 — Public Handle API, Zero-Alloc Contact/Sensor Events,
## Exact Overlap Queries Across All 4 ColliderKinds, and Adversarial Sweeps (f64 & f32).

import std/[unittest, math]
import nim_physics
import cg/universal_pair_events_nim/src/pair_events_lib

proc runApi1[T: SomeFloat]() =
  var w = initWorld[T]()
  let floorH = w.createStaticBox(
    vec3(T(10), T(0.5), T(10)),
    vec3(T(0), T(-0.5), T(0)),
    userData = 100'u64,
  )
  let boxH = w.createBoxBody(
    vec3(T(0.5), T(0.5), T(0.5)),
    vec3(T(0), T(2.0), T(0)),
    mass = T(2.0),
    userData = 200'u64,
    collisionLayer = 1'u32,
    collisionMask = 3'u32,
  )
  let sphH = w.createSphereBody(
    T(0.4),
    vec3(T(3), T(1.5), T(0)),
    mass = T(1.5),
    userData = 300'u64,
  )
  let capH = w.createCapsuleBody(
    T(0.5), T(0.25),
    vec3(T(-3), T(1.5), T(0)),
    mass = T(1.2),
    userData = 400'u64,
  )

  check w.isBodyAlive(floorH)
  check w.isBodyAlive(boxH)
  check w.isBodyAlive(sphH)
  check w.isBodyAlive(capH)
  check w.bodyType(floorH) == btStatic
  check w.bodyType(boxH) == btDynamic
  check abs(w.bodyMass(floorH)) < T(1e-6)
  check abs(w.bodyMass(boxH) - T(2.0)) < T(1e-5)
  check w.bodyUserData(boxH) == 200'u64
  check w.bodyCollisionFilter(boxH) == (1'u32, 3'u32)
  check not w.isBodySensor(boxH)

  # Setters + immediate BVH coherence without calling step()
  check w.setBodyPos(boxH, vec3(T(5.0), T(5.0), T(5.0)))
  check length(w.bodyPos(boxH) - vec3(T(5.0), T(5.0), T(5.0))) < T(1e-5)
  let qHits = w.overlapAabb(aabb(vec3(T(4.4), T(4.4), T(4.4)), vec3(T(5.6), T(5.6), T(5.6))))
  check qHits.len == 1 and qHits[0].body == boxH

  let r45 = quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(PI * 0.25))
  check w.setBodyRot(boxH, r45)
  check abs(abs(dot(w.bodyRot(boxH), r45)) - T(1)) < T(1e-5)

  check w.setBodyTransform(boxH, vec3(T(0), T(2.0), T(0)), identityQuat[T]())
  check length(w.bodyTransform(boxH).translation - vec3(T(0), T(2.0), T(0))) < T(1e-5)

  check w.setBodyLinVel(boxH, vec3(T(1), T(2), T(3)))
  check length(w.bodyLinVel(boxH) - vec3(T(1), T(2), T(3))) < T(1e-5)
  check w.setBodyAngVel(boxH, vec3(T(0.1), T(0.2), T(0.3)))
  check length(w.bodyAngVel(boxH) - vec3(T(0.1), T(0.2), T(0.3))) < T(1e-5)
  check w.setBodyUserData(boxH, 999'u64)
  check w.bodyUserData(boxH) == 999'u64
  check w.setBodyCollisionFilter(boxH, 4'u32, 8'u32)
  check w.bodyCollisionFilter(boxH) == (4'u32, 8'u32)

  # Torque and angular impulse
  let angBefore = w.bodyAngVel(sphH)
  w.applyAngularImpulse(sphH, vec3(T(0), T(1.0), T(0)))
  check w.bodyAngVel(sphH).y > angBefore.y
  w.applyTorque(capH, vec3(T(0), T(5.0), T(0)))
  w.step(T(1.0 / 60.0))
  check w.bodyAngVel(capH).y > T(0)

  # Destroy & stale handle safety
  check w.destroyBody(boxH)
  check not w.isBodyAlive(boxH)
  check length(w.bodyPos(boxH)) == T(0)
  check abs(w.bodyRot(boxH).w - T(1)) < T(1e-6)
  check length(w.bodyLinVel(boxH)) == T(0)
  check length(w.bodyAngVel(boxH)) == T(0)
  check w.bodyType(boxH) == btStatic
  check w.bodyMass(boxH) == T(0)
  check w.bodyUserData(boxH) == 0'u64
  check not w.isBodySleeping(boxH)
  check not w.isBodySensor(boxH)
  check w.bodyCollisionFilter(boxH) == (0'u32, 0'u32)
  check not w.setBodyPos(boxH, vec3(T(1), T(1), T(1)))
  check not w.setBodyRot(boxH, identityQuat[T]())
  check not w.setBodyTransform(boxH, zeroVec3[T](), identityQuat[T]())
  check not w.setBodyLinVel(boxH, zeroVec3[T]())
  check not w.setBodyAngVel(boxH, zeroVec3[T]())
  check not w.setBodyUserData(boxH, 1'u64)
  check not w.setBodyCollisionFilter(boxH, 1'u32, 1'u32)

proc runEvt1[T: SomeFloat]() =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = true
  var w = initWorld[T](cfg = cfg)
  let floorH = w.createStaticBox(vec3(T(10), T(0.5), T(10)), vec3(T(0), T(-0.5), T(0)))
  # Drop height h = 2.0 m (box half-extent 0.5 -> bottom at y=2.0, floor top at y=0.0)
  let boxH = w.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(0), T(2.5), T(0)), mass = T(1.0))

  let dt = T(1.0 / 60.0)
  var totalBegin = 0
  var totalHit = 0
  var totalEnd = 0
  var hitApproach = T(0)
  var persistSteps = 0
  var sawSleep = false

  for stepIdx in 0 ..< 240:
    w.step(dt)
    # Verify lent zero-copy accessor identity
    if w.contactEvents.beginEvents.len > 0:
      check cast[pointer](addr w.contactEvents.beginEvents[0]) ==
            cast[pointer](addr w.lastContactEvents.beginEvents[0])
    totalBegin += w.contactEvents.beginEvents.len
    totalEnd += w.contactEvents.endEvents.len
    persistSteps += w.contactEvents.persistEvents.len
    for he in w.contactEvents.hitEvents:
      inc totalHit
      hitApproach = he.approachSpeed
    if w.isBodySleeping(boxH):
      sawSleep = true
      check w.activeContacts.len == 1
      check w.contactEvents.beginEvents.len == 0
      check w.contactEvents.endEvents.len == 0

  let analytical = sqrt(T(2.0 * 9.81 * 2.0))
  check totalBegin == 1
  check totalHit == 1
  check totalEnd == 0
  check persistSteps > 10
  check sawSleep
  check abs(hitApproach - analytical) / analytical < T(0.05)

  # Wake gently (still touching) -> 0 spurious Begin/End
  w.wakeBody(boxH)
  w.step(dt)
  check w.contactEvents.beginEvents.len == 0
  check w.contactEvents.endEvents.len == 0
  check w.contactEvents.persistEvents.len == 1

  # Liftoff via upward velocity -> exactly 1 End
  check w.setBodyLinVel(boxH, vec3(T(0), T(8.0), T(0)))
  var endCount = 0
  for _ in 0 ..< 15:
    w.step(dt)
    endCount += w.contactEvents.endEvents.len
    for ee in w.contactEvents.endEvents:
      check (ee.bodyA == floorH and ee.bodyB == boxH) or (ee.bodyA == boxH and ee.bodyB == floorH)
  check endCount == 1
  check w.activeContacts.len == 0

proc runEvt2[T: SomeFloat]() =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = true
  var w = initWorld[T](cfg = cfg)
  let floorH = w.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
  let boxA = w.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(-2), T(0.5), T(0)))
  let boxB = w.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(2), T(0.5), T(0)))

  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 10:
    w.step(dt)
  check w.activeContacts.len == 2

  # Destroy boxA mid-contact (boxB swap-moves to dense index 1)
  check w.destroyBody(boxA)
  w.step(dt)
  check w.contactEvents.beginEvents.len == 0
  check w.contactEvents.persistEvents.len == 1
  check w.contactEvents.persistEvents[0].bodyA == floorH and w.contactEvents.persistEvents[0].bodyB == boxB
  check w.contactEvents.endEvents.len == 1
  check w.contactEvents.endEvents[0].bodyA == floorH and w.contactEvents.endEvents[0].bodyB == boxA

  # Let boxB fall asleep, then destroy it while asleep
  for _ in 0 ..< 200:
    w.step(dt)
  check w.isBodySleeping(boxB)
  check w.activeContacts.len == 1
  check w.destroyBody(boxB)
  w.step(dt)
  check w.contactEvents.endEvents.len == 1
  check w.contactEvents.endEvents[0].bodyA == floorH and w.contactEvents.endEvents[0].bodyB == boxB
  check w.activeContacts.len == 0

proc runEvt3[T: SomeFloat]() =
  let dt = T(1.0 / 60.0)
  # Reference world with no sensor (free fall)
  var wRef = initWorld[T]()
  let refBox = wRef.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(0), T(3.0), T(0)))

  # Sensor world with static sensor volume at y = 1.0
  var wSen = initWorld[T]()
  let senVol = wSen.createStaticBox(
    vec3(T(2.0), T(0.5), T(2.0)),
    vec3(T(0), T(1.0), T(0)),
    isSensor = true,
  )
  let senBox = wSen.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(0), T(3.0), T(0)))
  check wSen.isBodySensor(senVol)

  var senBegins = 0
  var senPersists = 0
  var senEnds = 0
  var senHits = 0
  for _ in 0 ..< 90:
    wRef.step(dt)
    wSen.step(dt)
    # Exact ballistic trajectory unchanged by sensor
    check length(wRef.bodyPos(refBox) - wSen.bodyPos(senBox)) == T(0)
    check length(wRef.bodyLinVel(refBox) - wSen.bodyLinVel(senBox)) == T(0)
    for e in wSen.contactEvents.beginEvents:
      check e.isSensor
      inc senBegins
    for e in wSen.contactEvents.persistEvents:
      check e.isSensor
      inc senPersists
    for e in wSen.contactEvents.endEvents:
      check e.isSensor
      inc senEnds
    senHits += wSen.contactEvents.hitEvents.len

  check senBegins == 1
  check senPersists > 0
  check senEnds == 1
  check senHits == 0

  # Non-overlapping 32-bit layer/mask passes straight through with 0 contacts
  var wMask = initWorld[T]()
  discard wMask.createStaticBox(
    vec3(T(10), T(0.5), T(10)),
    vec3(T(0), T(-0.5), T(0)),
    collisionLayer = 1'u32,
    collisionMask = 1'u32,
  )
  let ghostBox = wMask.createBoxBody(
    vec3(T(0.5), T(0.5), T(0.5)),
    vec3(T(0), T(1.0), T(0)),
    collisionLayer = 2'u32,
    collisionMask = 2'u32,
  )
  var maskContacts = 0
  for _ in 0 ..< 60:
    wMask.step(dt)
    maskContacts += wMask.activeContacts.len
  check maskContacts == 0
  check wMask.bodyPos(ghostBox).y < T(-2.0)

proc runEvt4[T: SomeFloat]() =
  proc buildScene(): PhysicsWorld[T] =
    result = initWorld[T]()
    discard result.createStaticBox(vec3(T(15), T(0.5), T(15)), vec3(T(0), T(-0.5), T(0)))
    discard result.createStaticBox(vec3(T(4), T(0.5), T(4)), vec3(T(0), T(1.2), T(0)), isSensor = true)
    for i in 0 ..< 6:
      discard result.createBoxBody(
        vec3(T(0.45), T(0.45), T(0.45)),
        vec3(T((i mod 3) - 1) * T(1.1), T(0.8 + float(i div 3) * 1.3), T(0)),
      )
    let comp = buildCompoundShape[T]([
      compoundChildInput(boxShape(vec3(T(0.4), T(0.2), T(0.4))), transform(identityQuat[T](), vec3(T(0), T(0), T(0))), mass = T(0.8)),
      compoundChildInput(sphereShape(T(0.3)), transform(identityQuat[T](), vec3(T(0.6), T(0), T(0))), mass = T(0.7)),
    ])
    discard result.createCompoundBody(comp, btDynamic, authoringPos = vec3(T(0), T(3.2), T(1.0)))

  var wSer = buildScene()
  var wPar = buildScene()
  var pool = initForkJoinPool(2)
  defer: pool.shutdown()
  var pCfg = defaultParallelWorldConfig()
  pCfg.minParallelPairs = 1
  pCfg.minParallelIslands = 1

  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 60:
    wSer.step(dt)
    wPar.stepParallel(dt, pool, pCfg)
    check wSer.worldStateHash() == wPar.worldStateHash()
    check wSer.contactEvents.beginEvents == wPar.contactEvents.beginEvents
    check wSer.contactEvents.persistEvents == wPar.contactEvents.persistEvents
    check wSer.contactEvents.endEvents == wPar.contactEvents.endEvents
    check wSer.contactEvents.hitEvents == wPar.contactEvents.hitEvents
    check wSer.activeContacts == wPar.activeContacts

proc runEvt5() =
  type Payload = object
    val: int
  proc mergeP(dst: var Payload; src: Payload) {.nimcall, gcsafe.} =
    dst.val += src.val

  for n in [0, 1, 32, 33, 1024]:
    var t = initPairEventTracker[Payload](max(16, n * 2))
    t.beginFrame()
    var state = 0xCAFE_BABE_1234_5678'u64 + uint64(n)
    for i in 0 ..< n:
      state = state * 6364136223846793005'u64 + 1442695040888963407'u64
      let a = state mod 200'u64
      let b = (state shr 17) mod 200'u64
      t.addPair(makeCanonicalPairKey(a, b), Payload(val: 1))
      if (i and 7) == 0:
        # Duplicate pair to exercise multi-cluster dedup
        t.addPair(makeCanonicalPairKey(b, a), Payload(val: 2))
    t.finishFrame(mergeP)
    let act = t.activePairs
    for i in 1 ..< act.len:
      check pairKeyLess(act[i - 1].key, act[i].key)

proc runOvl1[T: SomeFloat]() =
  var w = initWorld[T]()

  # 1. ckConvex: sphere, box, capsule, convex hull
  let sphH = w.createSphereBody(T(0.5), vec3(T(0), T(0), T(0)), kind = btStatic, collisionLayer = 1'u32)
  let boxH = w.createStaticBox(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(3), T(0), T(0)), collisionLayer = 2'u32)
  let capH = w.createCapsuleBody(T(0.5), T(0.3), vec3(T(6), T(0), T(0)), kind = btStatic, collisionLayer = 4'u32)
  let hullVerts = [
    vec3(T(-0.5), T(-0.5), T(-0.5)), vec3(T(0.5), T(-0.5), T(-0.5)),
    vec3(T(0.5), T(0.5), T(-0.5)), vec3(T(-0.5), T(0.5), T(-0.5)),
    vec3(T(0), T(0), T(0.8)),
  ]
  var hullDef = defaultBodyDef[T](convexHullShape(hullVerts), btStatic, pos = vec3(T(9), T(0), T(0)), mass = T(0))
  hullDef.collisionLayer = 8'u32
  let hullH = w.createBody(hullDef)

  # 2. ckCompound (2 children)
  let comp = buildCompoundShape[T]([
    compoundChildInput(sphereShape(T(0.5)), transform(identityQuat[T](), vec3(T(0), T(0), T(0)))),
    compoundChildInput(boxShape(vec3(T(0.5), T(0.5), T(0.5))), transform(identityQuat[T](), vec3(T(1.5), T(0), T(0)))),
  ], recenterToCom = false)
  let compH = w.createCompoundBody(comp, btStatic, authoringPos = vec3(T(12), T(0), T(0)))

  # 3. ckTriMesh (flat quad in XZ at y=0, x in [16, 18], z in [-1, 1])
  let triVerts = [
    vec3(T(0), T(0), T(-1)), vec3(T(2), T(0), T(-1)),
    vec3(T(2), T(0), T(1)), vec3(T(0), T(0), T(1)),
  ]
  let triIdx = [[0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32]]
  let mesh = buildStaticTriMesh[T](triVerts, triIdx)
  let meshH = w.createStaticTriMeshBody(mesh, pos = vec3(T(16), T(0), T(0)))

  # 4. ckHeightField (flat at y=0 AND sloped cell with diagonal p00->p11)
  let hfFlat = initHeightField[T](3, 3, T(1.0), T(1.0), [T(0), T(0), T(0), T(0), T(0), T(0), T(0), T(0), T(0)])
  let hfFlatH = w.createHeightFieldBody(hfFlat, pos = vec3(T(20), T(0), T(0)))

  # Sloped 2x2 cell: h00=0, h10=2, h01=0, h11=1 -> diagonal p00(0)->p11(1)
  let hfSlope = initHeightField[T](2, 2, T(1.0), T(1.0), [T(0), T(2), T(0), T(1)])
  let hfSlopeH = w.createHeightFieldBody(hfSlope, pos = vec3(T(25), T(0), T(0)))

  # Sensor body for includeSensors filter
  let senH = w.createStaticBox(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(0), T(0), T(0)), collisionLayer = 8'u32, isSensor = true)

  # overlapAabb + QueryFilter (includeSensors, ignoreBody, layerMask)
  let allOrigin = w.overlapAabb(aabb(vec3(T(-0.6), T(-0.6), T(-0.6)), vec3(T(0.6), T(0.6), T(0.6))))
  check allOrigin.len == 2
  check allOrigin[0].body == sphH and allOrigin[1].body == senH

  var fNoSen = defaultQueryFilter()
  fNoSen.includeSensors = false
  let noSenHits = w.overlapAabb(aabb(vec3(T(-0.6), T(-0.6), T(-0.6)), vec3(T(0.6), T(0.6), T(0.6))), fNoSen)
  check noSenHits.len == 1 and noSenHits[0].body == sphH

  var fIgnore = defaultQueryFilter()
  fIgnore.ignoreBody = sphH
  let ignHits = w.overlapAabb(aabb(vec3(T(-0.6), T(-0.6), T(-0.6)), vec3(T(0.6), T(0.6), T(0.6))), fIgnore)
  check ignHits.len == 1 and ignHits[0].body == senH

  var fLayer = defaultQueryFilter()
  fLayer.layerMask = 2'u32
  let layHits = w.overlapAabb(aabb(vec3(T(-1), T(-1), T(-1)), vec3(T(10), T(1), T(1))), fLayer)
  check layHits.len == 1 and layHits[0].body == boxH

  # overlapPoint on all 4 ColliderKinds
  check w.overlapPoint(vec3(T(0), T(0), T(0)), fNoSen).len == 1
  check w.overlapPoint(vec3(T(3.4), T(0.4), T(0)), defaultQueryFilter())[0].body == boxH
  check w.overlapPoint(vec3(T(6.0), T(0.6), T(0)), defaultQueryFilter())[0].body == capH
  check w.overlapPoint(vec3(T(9.0), T(0.0), T(0.2)), defaultQueryFilter())[0].body == hullH

  let compP0 = w.overlapPoint(vec3(T(12.0), T(0), T(0)))
  check compP0.len == 1 and compP0[0].body == compH and compP0[0].subShapeIdx == 0'i32
  let compP1 = w.overlapPoint(vec3(T(13.5), T(0), T(0)))
  check compP1.len == 1 and compP1[0].body == compH and compP1[0].subShapeIdx == 1'i32

  let triHit = w.overlapPoint(vec3(T(17.0), T(0.0005), T(0.0)), surfaceTol = T(1e-3))
  check triHit.len == 1 and triHit[0].body == meshH
  check w.overlapPoint(vec3(T(17.0), T(0.1), T(0.0)), surfaceTol = T(1e-3)).len == 0

  # Flat heightfield + surfaceTol
  check w.overlapPoint(vec3(T(21.0), T(0.0005), T(1.0)), surfaceTol = T(1e-3))[0].body == hfFlatH
  check w.overlapPoint(vec3(T(21.0), T(0.05), T(1.0)), surfaceTol = T(1e-3)).len == 0

  # Sloped heightfield exact diagonal check:
  # Lower tri (u=0.25, v=0.75, u<=v): h = 0 + 0.25*(1-0) + 0.75*(0-0) = 0.25
  check w.overlapPoint(vec3(T(25.25), T(0.24), T(0.75)), surfaceTol = T(1e-3))[0].body == hfSlopeH
  check w.overlapPoint(vec3(T(25.25), T(0.30), T(0.75)), surfaceTol = T(1e-3)).len == 0
  # Upper tri (u=0.75, v=0.25, u>v): h = 0 + 0.75*(2-0) + 0.25*(1-2) = 1.25
  check w.overlapPoint(vec3(T(25.75), T(1.24), T(0.25)), surfaceTol = T(1e-3))[0].body == hfSlopeH
  check w.overlapPoint(vec3(T(25.75), T(1.30), T(0.25)), surfaceTol = T(1e-3)).len == 0

  # overlapShape across all 4 ColliderKinds (and *Into zero-alloc reuse)
  var buf = newSeqOfCap[OverlapHit](16)
  let qBox = boxShape(vec3(T(1.0), T(0.5), T(0.5)))
  w.overlapShapeInto(qBox, transform(identityQuat[T](), vec3(T(12.75), T(0), T(0))), buf)
  check buf.len == 2
  check buf[0].body == compH and buf[0].subShapeIdx == 0'i32
  check buf[1].body == compH and buf[1].subShapeIdx == 1'i32

  let triSh = w.overlapShape(sphereShape(T(0.2)), transform(identityQuat[T](), vec3(T(17.0), T(0.1), T(0.0))))
  check triSh.len == 1 and triSh[0].body == meshH

  let hfSh = w.overlapShape(sphereShape(T(0.2)), transform(identityQuat[T](), vec3(T(21.0), T(0.1), T(1.0))))
  check hfSh.len == 1 and hfSh[0].body == hfFlatH

proc runOvl2[T: SomeFloat]() =
  var w = initWorld[T]()
  let scales = [T(0.02), T(0.25), T(1.0), T(5.0)]
  var handles: seq[BodyHandle] = @[]
  var centers: seq[Vec3[T]] = @[]
  var xCursor = T(0)
  for idx, r in scales:
    let c = vec3(xCursor, T(0), T(0))
    let q = normalize(quatFromAxisAngle(normalize(vec3(T(1), T(2), T(3))), T(0.4 * float(idx + 1))))
    handles.add(w.createBoxBody(vec3(r, r * T(0.8), r * T(1.2)), c, kind = btStatic, rot = q))
    centers.add(c)
    xCursor += T(25.0)

  let tol = T(1e-3)
  for idx, r in scales:
    let h = handles[idx]
    let xf = w.bodyTransform(h)
    # Center always inside
    let ch = w.overlapPoint(centers[idx], surfaceTol = tol)
    check ch.len == 1 and ch[0].body == h
    # Just inside rotated +X face vs just outside
    let pIn = transformPoint(xf, vec3(r - tol * T(0.5), T(0), T(0)))
    let pOut = transformPoint(xf, vec3(r + tol * T(3.0), T(0), T(0)))
    check w.overlapPoint(pIn, surfaceTol = tol).len == 1
    check w.overlapPoint(pOut, surfaceTol = tol).len == 0

  # Empty queries return 0 hits
  check w.overlapAabb(aabb(vec3(T(-100), T(-100), T(-100)), vec3(T(-90), T(-90), T(-90)))).len == 0
  check w.overlapPoint(vec3(T(-100), T(0), T(0))).len == 0
  check w.overlapShape(sphereShape(T(0.5)), transform(identityQuat[T](), vec3(T(-100), T(0), T(0)))).len == 0

suite "Slice 41 — Public Handle API, Contact/Sensor Events & Overlap Queries":
  test "API-1: Handle constructors, getters, setters, BVH coherence & stale safety (f64 & f32)":
    runApi1[float64]()
    runApi1[float32]()

  test "EVT-1: Full contact lifecycle touchdown -> persist -> sleep -> wake -> liftoff (f64 & f32)":
    runEvt1[float64]()
    runEvt1[float32]()

  test "EVT-2: Swap-remove mid-contact & destroy-while-asleep (f64 & f32)":
    runEvt2[float64]()
    runEvt2[float32]()

  test "EVT-3: Sensor isolation & 32-bit layer/mask filtering (f64 & f32)":
    runEvt3[float64]()
    runEvt3[float32]()

  test "EVT-4: Serial step() == parallel stepParallel() bitwise event parity (f64 & f32)":
    runEvt4[float64]()
    runEvt4[float32]()

  test "EVT-5: Adversarial pair-event sweep (0, 1, 32, 33, 1024 + dedup)":
    runEvt5()

  test "OVL-1: Exact overlap queries across all 4 ColliderKinds & QueryFilter (f64 & f32)":
    runOvl1[float64]()
    runOvl1[float32]()

  test "OVL-2: Adversarial scale (0.02..5.0 m) & 3D rotation sweep + empty queries (f64 & f32)":
    runOvl2[float64]()
    runOvl2[float32]()
