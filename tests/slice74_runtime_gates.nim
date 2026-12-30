## Shared Slice 74 runtime gates S74-11 through S74-15.
proc parallel74(team: bool): ParallelWorldConfig =
  result = defaultParallelWorldConfig()
  if team:
    result.minIntraIslandContacts = 1
    result.minParallelIslands = 100000
  else:
    result.minParallelIslands = 2

proc addContactPairs[T: SomeFloat](w: var PhysicsWorld[T]; n = 128; offset = 100.0) =
  for i in 0 ..< n:
    let x = offset + 3.0 * float(i)
    discard w.sphere74(v[T](x, 0), 1, btDynamic, 0.5, true)
    discard w.sphere74(v[T](x + 0.98, 0), 1, btDynamic, 0.5, true)

proc staleAll[T: SomeFloat](w: var PhysicsWorld[T]; t: TendonHandle; r: var Report; label: string) =
  r.expect(not w.removeTendon(t), label & " remove stale")
  r.expect(not w.cutTendon(t), label & " cut stale")
  r.expect(not w.setTendonWinch(t, T(0.1)), label & " winch stale")
  r.expect(not w.setTendonWinchTarget(t, T(1)), label & " target stale")
  r.expect(not w.setTendonExcitation(t, T(0.1)), label & " excitation stale")
  r.expect(not w.setTendonRestLength(t, T(1)), label & " rest stale")
  r.expect(not w.setTendonMaterial(t, T(1), T(0)), label & " material stale")

proc attachmentLocals[T: SomeFloat](w: PhysicsWorld[T]; t: TendonHandle; b: BodyHandle): seq[Vec3[T]] =
  let d = w.tendonDef(t)
  for branch in d.branches:
    for e in branch.elements:
      if e.kind == teSite:
        if not e.site.fixedToWorld and e.site.body == b: result.add e.site.local
      else:
        if not e.obstacleFixed and e.body == b: result.add e.localCenter
        if e.hasSide and not e.side.fixedToWorld and e.side.body == b: result.add e.side.local

proc worldAttachment[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle; p: Vec3[T]): Vec3[float64] =
  fdv(w.bodyPos(b)) + fdv(rotate(w.bodyRot(b), p))

proc gateLifecycle[T: SomeFloat](): Report =
  var r: Report
  block:
    var w = world74[T](false)
    let a = w.sphere74(v[T](-1, 0.2))
    let b = w.sphere74(v[T](1, 0.2))
    let dead = w.sphere74(v[T](5, 5))
    discard w.destroyBody(dead)
    let support = w.hinge74(1)
    let base = def74([bodyPt[T](a), bodyPt[T](b)], 1)
    discard w.addTendon(base)
    var invalid: seq[tuple[name: string, d: TendonDef[T]]]
    template bad(label: string; body: untyped) =
      block:
        var d {.inject.} = base
        discard d
        body
        invalid.add((label, d))
    bad("NaN stiffness"): d.stiffness = T(NaN)
    bad("Inf damping"): d.damping = T(Inf)
    bad("negative Inf rest"): d.restLength = -T(Inf)
    bad("NaN coordinate"): d.branches[0].elements[0].site.local.x = T(NaN)
    bad("negative stiffness"): d.stiffness = T(-1)
    bad("zero weight"): d.branches[0].weight = T(0)
    bad("zero radius"): d = def74([bodyPt[T](a), tendonWorldSphere(zeroVec3[T](), T(0)), bodyPt[T](b)])
    bad("negative radius"): d = def74([bodyPt[T](a), tendonWorldSphere(zeroVec3[T](), T(-1)), bodyPt[T](b)])
    bad("too many branches"):
      for _ in 1 .. 8: d.branches.add base.branches[0]
    bad("too many elements"):
      for _ in 1 .. 31: d.branches[0].elements.add bodyPt[T](a)
    bad("total elements"):
      d.branches = @[]
      for _ in 0 ..< 5:
        var elements: seq[TendonElement[T]]
        for _ in 0 ..< 32: elements.add bodyPt[T](a)
        d.branches.add tendonBranch(elements)
    bad("too many joint terms"):
      var terms: seq[TendonJointTerm[T]]
      for _ in 0 ..< 17: terms.add term74[T](support.joint, 1)
      d = fixedDef74[T](terms, 0)
    bad("adjacent obstacles"):
      d = def74([bodyPt[T](a), tendonWorldSphere(zeroVec3[T](), T(0.2)),
                 tendonWorldSphere(v[T](0, 0, 1), T(0.2)), bodyPt[T](b)])
    bad("empty"): d = defaultTendonDef[T]()
    bad("stale body"): d = def74([bodyPt[T](a), bodyPt[T](dead)])
    bad("initial inside"): d = def74([bodyPt[T](a), tendonWorldSphere(v[T](-1, 0.2), T(0.5)), bodyPt[T](b)])
    bad("initial surface"): d = def74([fixedPt[T](-0.5, 0), tendonWorldSphere(zeroVec3[T](), T(0.5)), fixedPt[T](1, 0)])
    let unsupported = w.addJoint(ballSocketJointDef(a, b, zeroVec3[T](), zeroVec3[T]()))
    bad("unsupported joint"): d = fixedDef74[T]([term74[T](unsupported, 1)], 0)
    let other = w.hinge74(1)
    discard w.removeJoint(other.joint)
    bad("stale joint"): d = fixedDef74[T]([term74[T](other.joint, 1)], 0)
    for item in invalid:
      let before = w.worldStateHash()
      let count = w.tendonCount()
      var rejected = false
      try:
        discard w.addTendon(item.d)
      except TendonError:
        rejected = true
      r.expect(rejected, "S74-11 rejected " & item.name)
      r.expect(w.worldStateHash() == before and w.tendonCount() == count,
        "S74-11 invalid addition mutated world: " & item.name)
    r.expect(w.tryStep(dt74[T]()).isOk, "S74-11 step after rejected additions")
    echo &"  [S74-11 {prec[T]()}] invalid definitions tested={invalid.len}"

  # Destroy site, obstacle, side site and fractured parent.
  for mode in 0 .. 3:
    var w = world74[T](false)
    var target: BodyHandle
    if mode < 3:
      target = w.sphere74(v[T](0, 0))
    else:
      target = w.createBoxBody(v[T](0.2, 0.2, 0.2), zeroVec3[T](), T(2))
    let sideLocal = if mode == 2: v[T](0, 1) else: zeroVec3[T]()
    var elems: seq[TendonElement[T]]
    case mode
    of 0, 3: elems = @[fixedPt[T](-2, 1), bodyPt[T](target)]
    of 1: elems = @[fixedPt[T](-2, 0.1), tendonSphere(target, zeroVec3[T](), T(0.5)), fixedPt[T](2, 0.1)]
    else:
      elems = @[fixedPt[T](-2, 0.1), withTendonSide(tendonWorldSphere(v[T](0, -3), T(0.5)),
        tendonSite(target, sideLocal)), fixedPt[T](2, 0.1)]
    let dependent = w.add74(elems, 3, tlElastic, 0)
    let dependent2 = w.add74(elems, 3, tlElastic, 0)
    let unrelatedBody = w.sphere74(v[T](10, 10))
    let unrelated = w.add74([fixedPt[T](10, 12), bodyPt[T](unrelatedBody)], 3, tlElastic, 0)
    if mode < 3:
      r.expect(w.destroyBody(target), "S74-11 destroy body")
    else:
      var desc = defaultBrittleBodyDesc[T](impulseThreshold = T(1), fragmentCount = 4, density = T(100))
      r.expect(w.registerBrittleBody(target, desc), "S74-11 register brittle body")
      discard w.createSphereBody(T(0.25), v[T](-0.8, 0), T(10), btDynamic, linVel = v[T](20, 0))
      for _ in 1 .. 30:
        w.step(dt74[T]())
        if not w.isBodyAlive(target): break
      r.expect(not w.isBodyAlive(target) and w.fractureEvents().len >= 0, "S74-11 parent fractured")
      r.expect(w.fractureEvents().len > 0 or not w.isBodyAlive(target), "S74-11 fracture occurred")
      for t in w.tendonHandles():
        r.expect(t == unrelated, "S74-11 fracture transferred tendon to fragment")
    r.expect(not w.isTendonAlive(dependent) and not w.isTendonAlive(dependent2),
      &"S74-11 cascade mode {mode} removed dependents")
    r.expect(w.tendonHandles() == @[unrelated], &"S74-11 cascade mode {mode} retained unrelated tendon")
    w.staleAll(dependent, r, &"S74-11 cascade {mode}")
    w.step(dt74[T]())

  for breaking in [false, true]:
    var w = world74[T](true)
    let anchor = w.anchor74(zeroVec3[T]())
    let b = w.sphere74(v[T](1, 0), 2)
    var jd = hingeJointDef(anchor, b, zeroVec3[T](), v[T](-1, 0), v[T](0, 0, 1), v[T](0, 0, 1))
    if breaking:
      jd.breakForce = T(0.1)
      jd.breakTorque = T(0.1)
    let j = w.addJoint(jd)
    let t1 = w.addTendon(fixedDef74[T]([term74[T](j, 1)], 0, tlBilateralElastic, 1))
    let t2 = w.addTendon(fixedDef74[T]([term74[T](j, -1)], 0, tlBilateralElastic, 1))
    let independent = w.add74([fixedPt[T](1, 2), bodyPt[T](b)], 3, tlElastic, 0)
    if breaking:
      for _ in 1 .. 10:
        w.step(dt74[T]())
        if not w.isTendonAlive(t1): break
    else:
      r.expect(w.removeJoint(j), "S74-11 remove joint")
    r.expect(w.tendonHandles() == @[independent], &"S74-11 joint cascade breaking={breaking}")
    r.expect(w.tendonBreakEvents().len == 0, "S74-11 cascade emitted no tendon rupture")
    w.staleAll(t1, r, "S74-11 joint first")
    w.staleAll(t2, r, "S74-11 joint second")

  block:
    var w = world74[T](true)
    let h1 = w.hang74(1.1, 1, tlElastic, 200, 20)
    let h2 = w.hang74(1.1, 1, tlElastic, 200, 20)
    let removed = w.removeTendon(h1.tendon)
    r.expect(removed, "S74-11 remove tendon")
    r.expect(not w.isTendonAlive(h1.tendon), "S74-11 stale immediately after removal")
    w.staleAll(h1.tendon, r, "S74-11 removed")
    w.staleAll(InvalidTendonHandle, r, "S74-11 invalid")
    let reused = w.addTendon(winch74(def74([fixedPt[T](0, 0), bodyPt[T](h1.body)], 1, tlHard)))
    r.expect(reused.index == h1.tendon.index and reused.gen != h1.tendon.gen, "S74-11 reused slot generation")
    r.expect(w.tendonHandles() == @[reused, h2.tendon], "S74-11 ascending live handles")
    w.step(dt74[T]())
    r.expect(w.cutTendon(reused), "S74-11 cut tendon")
    r.expect(w.isTendonAlive(reused) and w.tendonInfo(reused).broken, "S74-11 cut tendon remains inspectable")
    r.expect(not w.cutTendon(reused), "S74-11 repeated cut")
    r.expect(not w.setTendonWinch(reused, T(0.2)), "S74-11 broken tendon setter")
    w.step(dt74[T]())
    r.expect(w.tendonInfo(reused).tension == T(0), "S74-11 cut tendon exerts no force")
    r.expect(w.removeTendon(reused), "S74-11 remove cut tendon")
    r.expect(not w.tendonInfo(h1.tendon).valid, "S74-11 stale info")

  block:
    var w = world74[T](false)
    let built = buildCompoundShape[T]([compoundChildInput(boxShape(v[T](0.3, 0.5, 0.8)), mass = T(1))])
    let q = quatFromAxisAngle(normalize(v[T](1, 2, 3)), T(0.4))
    let body = w.createCompoundBody(built, btDynamic, v[T](0, 0, 0), q)
    let t1 = w.add74([fixedPt[T](-3, 0), tendonPoint(tendonSite(body, v[T](0.2, 0.1, -0.1)))], 1, tlElastic, 0)
    let t2 = w.add74([fixedPt[T](-3, 0.3), tendonSphere(body, v[T](0.1, 0, 0), T(0.5)), fixedPt[T](3, 0.3)], 1, tlElastic, 0)
    let t3 = w.add74([fixedPt[T](-3, 3.3), withTendonSide(tendonWorldSphere(v[T](0, 3), T(0.5)),
      tendonSite(body, v[T](0, 4.2, 0))), fixedPt[T](3, 3.3)], 1, tlElastic, 0)
    let ts = [t1, t2, t3]
    var initial: seq[Vec3[T]]
    var initialWorld: seq[Vec3[float64]]
    for t in ts:
      let p = w.attachmentLocals(t, body)[0]
      initial.add p
      initialWorld.add w.worldAttachment(body, p)

    let tank = VmTankDesc[T](centerBody: v[T](0, 0.3, 0), axis: 1, axisSign: T(1),
      radius: T(0.4), height: T(1), density: T(900), propMass: T(20))
    let engine = VmEngineDesc[T](tank: 0, nozzleBody: v[T](0, -0.5), axisBody: v[T](0, 1),
      mdotMax: T(2), exhaustVel: T(1))
    let attached = w.addVariableMass(body, T(10), v[T](0, -0.2, 0), v[T](4, 3, 2), [tank], [engine])
    r.expect(attached.err == vmOk, &"S74-11 attach variable mass: {attached.err}")
    var maxErr = 0.0
    let limit = tol[T](1e-9, 1e-4)
    for k, t in ts:
      let local = w.attachmentLocals(t, body)[0]
      let err = float(length(w.worldAttachment(body, local) - initialWorld[k]))
      maxErr = max(maxErr, err)
      r.le(err, limit, &"S74-11 immediate CoM world attachment {k}")
      r.le(float(length(fdv(local) + fdv(w.comShiftBody(attached.handle)) - fdv(initial[k]))),
        limit, &"S74-11 immediate CoM local attachment {k}")
    let initialShift = w.comShiftBody(attached.handle)
    r.expect(w.setEngineThrottle(attached.handle, 0, T(1)) == vmOk, "S74-11 start draining")
    for frame in 1 .. 120:
      w.step(dt74[T]())
      for k, t in ts:
        let local = w.attachmentLocals(t, body)[0]
        let err = float(length(fdv(local) + fdv(w.comShiftBody(attached.handle)) - fdv(initial[k])))
        maxErr = max(maxErr, err)
        r.le(err, limit, &"S74-11 draining CoM attachment {k} frame {frame}")
    r.expect(float(length(w.comShiftBody(attached.handle) - initialShift)) > 0.0, "S74-11 draining shifted center of mass")
    echo &"  [S74-11 {prec[T]()}] CoM maximum error={maxErr:.3e}"

  for mode in 0 .. 3:
    var w = world74[T](false)
    let a1 = w.sphere74(v[T](-1, 0.2))
    let a0 = w.sphere74(v[T](-1, 3.2))
    var ts: seq[TendonHandle]
    ts.add w.add74([bodyPt[T](a0), tendonWorldSphere(v[T](0, 3), T(0.5)), fixedPt[T](1, 3.2)], 1)
    ts.add w.add74([bodyPt[T](a1), tendonWorldSphere(zeroVec3[T](), T(0.5)), fixedPt[T](1, 0.2)], 1)
    if mode >= 2:
      w.addContactPairs(4)
      w.cfg.solveOrder = soColoredScalar
    w.step(dt74[T]())
    let p0 = w.bodyPos(a0)
    let p1 = w.bodyPos(a1)
    # Move the higher-slot endpoint first; the lower faulting slot must still be reported.
    discard w.setBodyPos(a1, v[T](0.1, 0))
    discard w.setBodyPos(a0, v[T](0.1, 3, 0))
    let before = w.worldStateHash()
    var cp: WorldCheckpoint[T]
    var pool = initForkJoinPool(4)
    var diagnostic: NumericalDiagnostic
    case mode
    of 0: diagnostic = w.tryStep(dt74[T]())
    of 1: diagnostic = w.tryStepParallel(dt74[T](), pool, parallel74(false))
    of 2: diagnostic = w.tryStepRollback(dt74[T](), cp)
    else: diagnostic = w.tryStepParallelRollback(dt74[T](), pool, cp, parallel74(true))
    pool.shutdown()
    let expected = "tendon.wrap"
    r.expect(diagnostic.fault == nfOutOfRange and diagnostic.subsystem == nsTendon and
             diagnostic.index == int32(ts[0].index) and diagnostic.phase == npPostStep and
             (if diagnostic.field.isNil: false else: $diagnostic.field == expected) and
             diagnostic.subIndex == 1,
      &"S74-11 fault mode {mode}: {describe(diagnostic)}")
    if mode < 2:
      r.expect(w.worldStateHash() != before, &"S74-11 mode {mode} fault without rollback")
      r.expect(not w.tendonInfo(ts[0]).geometryValid, "S74-11 invalid geometry query")
      r.expect(w.tendonPath(ts[0]).len == 0 and w.tendonJacobian(ts[0]).len == 0,
        "S74-11 invalid geometry returns empty paths and Jacobians")
      r.expect(not w.clearNumericalFault().isOk, "S74-11 fault remains while geometry is invalid")
      if mode == 0:
        discard w.setBodyPos(a0, p0)
        discard w.setBodyPos(a1, p1)
      else:
        r.expect(w.removeTendon(ts[0]), "S74-11 remove faulting tendon")
        r.expect(w.cutTendon(ts[1]), "S74-11 cut faulting tendon")
      r.expect(w.clearNumericalFault().isOk, &"S74-11 clear corrected fault mode {mode}")
    else:
      r.expect(w.worldStateHash() == before, &"S74-11 mode {mode} rollback exact hash")
      discard w.setBodyPos(a0, p0)
      discard w.setBodyPos(a1, p1)
    r.expect(w.tryStep(dt74[T]()).isOk, &"S74-11 recovered step mode {mode}")

  let art = default(ArtHandle)
  r.expect(not compiles(tendonSite(art, zeroVec3[T]())), "S74-11 articulation handle must not compile as tendon site")
  # A dynamic body remains valid input to the same constructor.
  r.expect(compiles(tendonSite(InvalidBodyHandle, zeroVec3[T]())), "S74-11 body handle compiles as tendon site")
  result = r

proc island74[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): int =
  int(w.lastIslands.islandOf[int(w.arena.denseIndex(b))])

type ParallelScene[T] = object
  w: PhysicsWorld[T]
  a, b, c: BodyHandle
  connected, winch1, winch2, muscle1, muscle2: TendonHandle

proc parallelScene[T: SomeFloat](sideOnly, team: bool; order = soColoredScalar): ParallelScene[T] =
  result.w = world74[T](false)
  if team:
    result.w.cfg.solveOrder = order
    result.w.addContactPairs(128)
  result.a = result.w.sphere74(v[T](-1, 0.7))
  result.b = result.w.sphere74(v[T](1, 0.7))
  result.c = result.w.sphere74(v[T](0, 1.5))
  if sideOnly:
    result.connected = result.w.add74([bodyPt[T](result.a),
      withTendonSide(tendonWorldSphere(zeroVec3[T](), T(0.5)), tendonSite(result.c, zeroVec3[T]())),
      bodyPt[T](result.b)], 5, tlElastic, 100)
  else:
    result.connected = result.w.add74([bodyPt[T](result.a), bodyPt[T](result.c), bodyPt[T](result.b)],
      5, tlElastic, 100)
    discard result.w.setBodyLinVel(result.a, v[T](-0.1, 0))

  let x = result.w.sphere74(v[T](10, 0))
  let y = result.w.sphere74(v[T](12, 0))
  discard result.w.add74([bodyPt[T](x), bodyPt[T](y)], 1.5, tlHard)

  let s1 = result.w.anchor74(v[T](20, 0))
  let s2 = result.w.anchor74(v[T](22, 0))
  let k = result.w.anchor74(v[T](25, 0), btKinematic)
  let k2 = result.w.anchor74(v[T](27, 0), btStatic)
  result.winch1 = result.w.addTendon(winch74(def74([bodyPt[T](s1), bodyPt[T](s2)], 1)))
  result.winch2 = result.w.addTendon(winch74(def74([bodyPt[T](k), bodyPt[T](k2)], 1)))
  result.muscle1 = result.w.addTendon(muscle74(def74([bodyPt[T](s1), bodyPt[T](s2)], 1, tlElastic, 0), 10, 0))
  result.muscle2 = result.w.addTendon(muscle74(def74([bodyPt[T](k), bodyPt[T](k2)], 1, tlElastic, 0), 10, 0))
  discard result.w.setTendonWinch(result.winch1, T(0.25))
  discard result.w.setTendonWinch(result.winch2, T(-0.25))
  discard result.w.setTendonExcitation(result.muscle1, T(1))
  discard result.w.setTendonExcitation(result.muscle2, T(1))

proc gateParallel[T: SomeFloat](): Report =
  var r: Report
  var pool = initForkJoinPool(4)
  for variant in 0 .. 3:
    for sideOnly in [false, true]:
      let team = variant < 2
      let order = case variant
        of 0: soColoredScalar
        of 1: soColoredSimd
        else: soCanonical
      var serial = parallelScene[T](sideOnly, team, order)
      var par = parallelScene[T](sideOnly, team, order)
      var equal = true
      var maxRestError = 0.0
      for frame in 1 .. 20:
        let before1 = par.w.tendonInfo(par.winch1).restLength
        let before2 = par.w.tendonInfo(par.winch2).restLength
        serial.w.step(dt74[T]())
        par.w.stepParallel(dt74[T](), pool, parallel74(team))
        if serial.w.worldStateHash() != par.w.worldStateHash():
          equal = false
          r.expect(false, &"S74-12 serial/parallel mismatch variant={variant} side={sideOnly} frame={frame}")
        let ia = par.w.island74(par.a)
        r.expect(ia >= 0 and ia == par.w.island74(par.b) and ia == par.w.island74(par.c),
          &"S74-12 connected island variant={variant} side={sideOnly} frame={frame}")
        let rate = float(T(0.25)) * float(dt74[T]())
        let d1 = float(par.w.tendonInfo(par.winch1).restLength) - float(before1)
        let d2 = float(before2) - float(par.w.tendonInfo(par.winch2).restLength)
        maxRestError = max(maxRestError, max(abs(d1-rate), abs(d2-rate)))
        r.close(d1, rate, tol[T](1e-10, 1e-5), "S74-12 static winch advance")
        r.close(d2, rate, tol[T](1e-10, 1e-5), "S74-12 kinematic winch advance")
        for t in [par.winch1, par.winch2, par.muscle1, par.muscle2]:
          r.expect(par.w.tendonInfo(t).tension == T(0), "S74-12 non-dynamic tendon zero tension")
      if team:
        r.expect(par.w.joints.len == 0 and par.w.activeContacts().len >= 128,
          &"S74-12 team contacts={par.w.activeContacts().len}, joints={par.w.joints.len}")
      else:
        r.expect(par.w.lastIslands.islandCount >= 2, "S74-12 at least two islands")
      r.expect(par.w.tendonInfo(par.muscle1).activation > T(0.9), "S74-12 non-dynamic muscle activation")
      echo &"  [S74-12 {prec[T]()}] parallel variant={variant}, side-only={sideOnly}, equal={equal}, max winch error={maxRestError:.3e}"
  pool.shutdown()
  result = r

proc gateSleeping[T: SomeFloat](): Report =
  var r: Report
  for trigger in 0 .. 3:
    var w = world74[T](true, substeps = 4, sleeping = true)
    let supportPos = zeroVec3[T]()
    let support = w.anchor74(supportPos, if trigger == 1: btKinematic else: btStatic)
    var extension = 19.62 / 200.0
    if trigger == 3: extension = 0.0
    let b = w.guided74(0, -1.0 - extension, 0, 2)
    # The connected load needs its own support; otherwise it falls under gravity.
    let cp = w.bodyPos(b) + v[T](1, 0)
    let c = w.guided74(float(cp.x), float(cp.y), float(cp.z), 1)
    discard w.add74([fixedPt[T](float(cp.x), 0, float(cp.z)), bodyPt[T](c)],
                    -float(cp.y) - 9.81 / 200.0, tlElastic, 200, 60)
    var d = def74([bodyPt[T](support), bodyPt[T](b)], 1, tlElastic, 200, 60)
    if trigger == 2: d = winch74(d)
    if trigger == 3:
      d = muscle74(d, 19.62, 1, 1)
    let t = w.addTendon(d)
    let link = w.add74([bodyPt[T](b), bodyPt[T](c)], 1, tlElastic, 0)
    var slept = false
    for frame in 1 .. 1200:
      w.step(dt74[T]())
      if w.isBodySleeping(b) and w.isBodySleeping(c) and w.tendonInfo(t).sleeping:
        slept = true
        break
    r.expect(slept, &"S74-12 suspended load went to sleep, trigger={trigger}")
    let before = w.tendonInfo(t)
    let beforeDef = w.tendonDef(t)
    let beforeB = w.bodyPos(b)
    for frame in 1 .. 60:
      w.step(dt74[T]())
      r.expect(w.tendonInfo(t) == before and w.tendonDef(t) == beforeDef,
        &"S74-12 sleeping tendon changed trigger={trigger} frame={frame}")
    r.expect(w.bodyPos(b) == beforeB, "S74-12 sleeping body moved")

    # Successful commands that do not change a value must not wake the tendon.
    if trigger == 2:
      r.expect(w.setTendonWinch(t, T(0)), "S74-12 unchanged winch command")
    elif trigger == 3:
      r.expect(w.setTendonExcitation(t, T(1)), "S74-12 unchanged excitation")
    r.expect(w.isBodySleeping(b), "S74-12 unchanged command woke body")

    case trigger
    of 0:
      let changed = w.setBodyPos(support, w.bodyPos(support) + v[T](0, 0.01))
      r.expect(changed, "S74-12 move static support")
    of 1:
      r.expect(w.setBodyLinVel(support, v[T](0, 0.1)), "S74-12 kinematic support velocity")
    of 2:
      r.expect(w.setTendonWinchTarget(t, T(0.8)), "S74-12 start winch")
    else:
      r.expect(w.setTendonExcitation(t, T(0.5)), "S74-12 change muscle excitation")
    w.step(dt74[T]())
    r.expect(not w.isBodySleeping(b) and not w.isBodySleeping(c),
      &"S74-12 trigger={trigger} did not wake all connected bodies")
    var sleepingFrames = 0
    if trigger == 2:
      for _ in 1 .. 11:
        w.step(dt74[T]())
        if w.isBodySleeping(b) or w.isBodySleeping(c) or w.tendonInfo(t).sleeping:
          inc sleepingFrames
      r.expect(sleepingFrames == 0, &"S74-12 active winch slept {sleepingFrames} frames")
    r.expect(w.isTendonAlive(link), "S74-12 connected tendon remains")
    echo &"  [S74-12 {prec[T]()}] wake trigger={trigger}, slept={slept}, awake={not w.isBodySleeping(b) and not w.isBodySleeping(c)}, active winch sleeping frames={sleepingFrames}"
  result = r

proc gateWarm[T: SomeFloat](): Report =
  var r: Report
  for relaxation in [false, true]:
    var tensions: seq[float]
    for iterations in [1, 2, 8]:
      var w = world74[T](false, substeps = 1)
      w.cfg.velocityIterations = iterations
      w.cfg.enableRelaxation = relaxation
      let b = w.sphere74(v[T](1.1, 0), 1)
      let t = w.add74([fixedPt[T](0, 0), bodyPt[T](b)], 1, tlElastic, 200)
      let c = float(w.tendonInfo(t).length) - 1.0
      let h = float(dt74[T]())
      w.step(dt74[T]())
      let tension = float(w.tendonInfo(t).tension)
      let expected = 200.0 * (c + h * float(w.bodyLinVel(b).x))
      r.close(tension, expected, tol[T](1e-8, 1e-3),
        &"S74-13 isolated tension iterations={iterations} relaxation={relaxation}")
      tensions.add tension
      echo &"  [S74-13 {prec[T]()}] relaxation={relaxation}, iterations={iterations}, tension={tension:.8f}, expected={expected:.8f}"
    for x in tensions:
      r.close(x, tensions[0], tol[T](1e-8, 1e-3), "S74-13 iteration independence")

  for warm in [false, true]:
    for relaxation in [false, true]:
      var w = world74[T](true)
      w.cfg.enableWarmStarting = warm
      w.cfg.enableRelaxation = relaxation
      let a = w.guided74(0, -1, 0, 1)
      let b = w.guided74(0, -2, 0, 3)
      let upper = w.add74([fixedPt[T](0, 0), bodyPt[T](a)], 1, tlElastic, 400, 40)
      let lower = w.add74([bodyPt[T](a), bodyPt[T](b)], 1, tlElastic, 400, 40)
      var su, sl = 0.0
      for frame in 1 .. 120:
        w.step(dt74[T]())
        if frame > 90:
          su += float(w.tendonInfo(upper).tension) / 30.0
          sl += float(w.tendonInfo(lower).tension) / 30.0
      r.near74(su, 39.24, tol[T](0.02, 0.03), &"S74-13 upper chain warm={warm} relaxation={relaxation}")
      r.near74(sl, 29.43, tol[T](0.02, 0.03), &"S74-13 lower chain warm={warm} relaxation={relaxation}")
      echo &"  [S74-13 {prec[T]()}] chain warm={warm}, relaxation={relaxation}: upper={su:.6f}, lower={sl:.6f}"

  block:
    var w = world74[T](false, substeps = 1)
    let b = w.sphere74(v[T](1.01, 0), 1)
    discard w.setBodyLinVel(b, v[T](-2, 0))
    let t = w.add74([fixedPt[T](0, 0), bodyPt[T](b)], 1, tlElastic, 1000)
    var checked = false
    for frame in 1 .. 30:
      let before = w.tendonInfo(t)
      let velocity = w.bodyLinVel(b)
      w.step(T(1) / T(240))
      let info = w.tendonInfo(t)
      r.unilateral(info, "S74-13 warm release")
      if before.length < T(1) and before.lengthRate < T(0):
        let change = float(length(w.bodyLinVel(b) - velocity))
        r.le(change, tol[T](1e-8, 1e-5), "S74-13 warm release velocity change")
        r.expect(info.tension == T(0) and info.elasticTension == T(0), "S74-13 warm release tension exactly zero")
        echo &"  [S74-13 {prec[T]()}] warm release frame={frame}, velocity change={change:.3e}, tension={float(info.tension):.3e}"
        checked = true
        break
    r.expect(checked, "S74-13 warm release never became slack")

  block:
    var w = world74[T](true)
    let h = w.hang74(1.0981, 1, tlElastic, 200, 20)
    for _ in 1 .. 60: w.step(T(1) / T(60))
    var endTension = 0.0
    for _ in 1 .. 240:
      w.step(T(1) / T(120))
      endTension = float(w.tendonInfo(h.tendon).tension)
    r.near74(endTension, 19.62, tol[T](0.01, 0.02), "S74-13 tension after dt change")
    echo &"  [S74-13 {prec[T]()}] tension after dt change={endTension:.7f}"
  result = r

type MixedScene[T] = object
  w: PhysicsWorld[T]
  broken, winch: TendonHandle

proc mixedScene[T: SomeFloat](team = true): MixedScene[T] =
  result.w = world74[T](false)
  if team:
    result.w.cfg.solveOrder = soColoredScalar
    result.w.addContactPairs(16)
  for ci in 0 .. 1:
    let z = float(ci) * 5.0
    let a = result.w.sphere74(v[T](-1, 0.3, z), 2)
    let o = result.w.sphere74(v[T](0, 0, z), 5)
    let b = result.w.sphere74(v[T](1, 0.3, z), 1.5)
    let ob = if ci == 0: tendonSphere(o, zeroVec3[T](), T(0.5))
             else: tendonCylinder(o, zeroVec3[T](), v[T](0, 0, 1), T(0.5))
    let elems = [bodyPt[T](a), ob, bodyPt[T](b)]
    let t = result.w.addTendon(winch74(def74(elems, if ci == 0: 2.0 else: 2.1,
      if ci == 0: tlElastic else: tlHard, 50, 2)))
    discard result.w.setTendonWinch(t, T(if ci == 0: -0.02 else: -0.03))
    result.winch = t

  let m1 = result.w.sphere74(v[T](5, 0))
  let m2 = result.w.sphere74(v[T](6, 0))
  let muscle = result.w.addTendon(muscle74(def74([bodyPt[T](m1), bodyPt[T](m2)], 1, tlElastic, 10), 10, 0))
  discard result.w.setTendonExcitation(muscle, T(0.8))

  let h = result.w.hinge74(0.5)
  discard result.w.setBodyAngVel(h.body, v[T](0, 0, 1))
  discard result.w.addTendon(fixedDef74[T]([term74[T](h.joint, 1)], 0, tlBilateralElastic, 5, 0.1))

  let rb = result.w.sphere74(v[T](10, 0))
  var rd = def74([fixedPt[T](9, 0), bodyPt[T](rb)], 0.98, tlElastic, 100)
  rd.breakForce = T(1)
  result.broken = result.w.addTendon(rd)

proc runMixed[T: SomeFloat](mode: int; r: var Report): seq[uint64] =
  # 0, 1 serial; 2, 3 team; 4, 5 island; 6 tryStep. Repeated serial is mode 1.
  let team = mode notin [4, 5]
  var scene = mixedScene[T](team)
  # Team and island runs use matching serial counterparts, constructed below by the caller check.
  let threads = if mode in [2, 4]: 1 else: 4
  var pool = initForkJoinPool(threads)
  var ruptures = 0
  for frame in 1 .. 120:
    case mode
    of 0, 1: scene.w.step(dt74[T]())
    of 2, 3: scene.w.stepParallel(dt74[T](), pool, parallel74(true))
    of 4, 5: scene.w.stepParallel(dt74[T](), pool, parallel74(false))
    else:
      r.expect(scene.w.tryStep(dt74[T]()).isOk, "S74-14 tryStep diagnostic")
    result.add scene.w.worldStateHash()
    ruptures += scene.w.tendonBreakEvents().len
  pool.shutdown()
  r.expect(ruptures == 1 and scene.w.tendonInfo(scene.broken).broken,
    &"S74-14 mixed scene rupture mode={mode}, ruptures={ruptures}")

proc runMixedReference[T: SomeFloat](team: bool; r: var Report): seq[uint64] =
  var scene = mixedScene[T](team)
  for _ in 1 .. 120:
    scene.w.step(dt74[T]())
    result.add scene.w.worldStateHash()

proc trajectory74[T: SomeFloat](kind: int; f: Frame74[T]): seq[Vec3[float64]] =
  var w = world74[T](true, f)
  var bodies: seq[BodyHandle]
  if kind == 0:
    let h = w.hang74(1.0, 1, tlElastic, 200, 10, 2, f)
    bodies.add h.body
  else:
    let a = w.atwood74(3, 2, kind == 2, f)
    bodies = @[a.a, a.b]
  for _ in 1 .. 60:
    w.step(dt74[T]())
    for b in bodies:
      result.add fdv(f.back(w.bodyPos(b)))

proc gateDeterminism[T: SomeFloat](): Report =
  var r: Report
  let teamRef = runMixedReference[T](true, r)
  let islandRef = runMixedReference[T](false, r)
  var differences = 0
  for mode in 0 .. 6:
    let actual = runMixed[T](mode, r)
    let reference = if mode in [4, 5]: islandRef else: teamRef
    for frame in 0 ..< 120:
      if actual[frame] != reference[frame]:
        inc differences
  r.expect(differences == 0, &"S74-14 differing determinism hashes={differences}")
  # Cross-check the same 120-frame trajectories as tests/test_slice74_arc.nim.
  var teamDigest = 14695981039346656037'u64
  var islandDigest = 14695981039346656037'u64
  for x in teamRef: teamDigest = (teamDigest xor x) * 1099511628211'u64
  for x in islandRef: islandDigest = (islandDigest xor x) * 1099511628211'u64
  let expectedTeamDigest = when T is float32: 11572247882927748206'u64 else: 12617712665616875100'u64
  let expectedIslandDigest = when T is float32: 5838245342180624258'u64 else: 13825822044490903440'u64
  r.expect(teamDigest == expectedTeamDigest and islandDigest == expectedIslandDigest,
    "S74-14 trajectory differs from ARC/ORC reference")
  const memoryManager = when defined(gcOrc): "ORC" elif defined(gcArc): "ARC" else: "other"
  echo &"  [S74-14 {prec[T]()}] memory manager={memoryManager}, modes=7, frames=120, differing hashes={differences}, final hash={teamRef[^1]}"

  for kind in 0 .. 2:
    let original = trajectory74[T](kind, identityFrame[T]())
    let transformed = trajectory74[T](kind, tiltedFrame[T]())
    let reference = trajectory74[float64](kind, identityFrame[float64]())
    let precision = trajectory74[float32](kind, identityFrame[float32]())
    var maxTransform, maxPrecision = 0.0
    for k in 0 ..< original.len:
      let dt = float(length(transformed[k] - original[k]))
      let dp = float(length(precision[k] - reference[k]))
      maxTransform = max(maxTransform, dt)
      maxPrecision = max(maxPrecision, dp)
      r.le(dt, tol[T](1e-6, 0.01), &"S74-14 transformed trajectory kind={kind} sample={k}")
      r.le(dp, 0.01, &"S74-14 precision trajectory kind={kind} sample={k}")
    echo &"  [S74-14 {prec[T]()}] trajectory kind={kind}, transformed error={maxTransform:.3e}, f32/f64 error={maxPrecision:.3e}"
  result = r

proc rd74(d: openArray[byte]; pos: int): uint32 =
  uint32(d[pos]) or (uint32(d[pos+1]) shl 8) or (uint32(d[pos+2]) shl 16) or (uint32(d[pos+3]) shl 24)

proc wr74(d: var seq[byte]; pos: int; value: uint32) =
  for k in 0 ..< 4: d[pos+k] = byte((value shr (8*k)) and 0xff'u32)

proc fix74(d: var seq[byte]) =
  var crc = cgCodec74.crc32c(d.toOpenArray(0, 19))
  if d.len > 24: crc = cgCodec74.crc32cUpdate(crc, d.toOpenArray(24, d.len-1))
  wr74(d, 20, crc)

proc tendonChunk74(d: openArray[byte]): tuple[start, len: int] =
  var pos = 24
  while pos + 8 <= d.len:
    let n = int(rd74(d, pos+4))
    if char(d[pos]) == 'T' and char(d[pos+1]) == 'E' and char(d[pos+2]) == 'N' and char(d[pos+3]) == 'D':
      return (pos+8, n)
    pos += 8+n
    doAssert n >= 0
  (-1, 0)

proc putFloat74[T: SomeFloat](d: var seq[byte]; pos: int; value: T) =
  var x = value
  copyMem(addr d[pos], addr x, sizeof(T))

proc continuation74[T: SomeFloat](w: var PhysicsWorld[T]; r: var Report; label: string) =
  var cp = initWorldCheckpoint[T]()
  r.expect(w.saveCheckpoint(cp) == seOk, label & " save checkpoint")
  let bytes = saveWorldBytes(w).data
  var expected: seq[uint64]
  for _ in 1 .. 60:
    w.step(dt74[T]())
    expected.add w.worldStateHash()
  var restored = world74[T](false)
  r.expect(restored.restoreCheckpoint(cp) == seOk, label & " restore checkpoint")
  let saved = saveWorldBytes(restored)
  r.expect(saved.error == seOk and saved.data == bytes, label & " re-saved bytes")
  var same = true
  for frame in 0 ..< 60:
    restored.step(dt74[T]())
    if restored.worldStateHash() != expected[frame]:
      same = false
      r.expect(false, &"{label} continuation hash differs at frame {frame+1}")
  echo &"  [S74-15 {prec[T]()}] {label}: continuation equal={same}"

proc gateSnapshots[T: SomeFloat](): Report =
  var r: Report
  block:
    var s = mixedScene[T](false)
    # Delay rupture so the first snapshot is taken before it.
    let rbTendon = s.broken
    r.expect(s.w.setTendonMaterial(rbTendon, T(1), T(0)), "S74-15 reduce initial rupture load")
    for _ in 1 .. 3: s.w.step(dt74[T]())
    let hs = s.w.tendonHandles()
    r.expect(s.w.tendonInfo(hs[0]).wraps[0].wrapped, "S74-15 snapshot mid-wrap")
    var active = false
    for h in hs:
      let info = s.w.tendonInfo(h)
      if info.activation > T(0) and info.activation < info.excitation: active = true
    r.expect(active, "S74-15 snapshot mid-activation")
    r.expect(s.w.tendonInfo(s.winch).winchRate != T(0), "S74-15 snapshot during winch motion")
    s.w.continuation74(r, "active")

  block:
    var s = mixedScene[T](false)
    let hs = s.w.tendonHandles()
    var broke = false
    for _ in 1 .. 60:
      s.w.step(dt74[T]())
      if s.w.tendonInfo(s.broken).broken:
        broke = true
        break
    r.expect(broke, "S74-15 rupture before second snapshot")
    r.expect(s.w.removeTendon(hs[0]), "S74-15 remove slot before snapshot")
    s.w.continuation74(r, "rupture and removal")

  block:
    var legacy = world74[T](false)
    let a = legacy.sphere74(v[T](0, 0))
    legacy.step(dt74[T]())
    let old = saveWorldBytes(legacy)
    r.expect(old.error == seOk and tendonChunk74(old.data).start < 0, "S74-15 legacy snapshot has no tendon chunk")
    var s = mixedScene[T](false)
    r.expect(s.w.restoreWorldBytes(old.data) == seOk, "S74-15 restore legacy snapshot")
    r.expect(s.w.tendonCount() == 0, "S74-15 legacy snapshot restores zero tendons")
    s.w.step(dt74[T]())
    legacy.step(dt74[T]())
    r.expect(s.w.worldStateHash() == legacy.worldStateHash(), "S74-15 legacy continuation")

    let t = legacy.add74([fixedPt[T](-1, 0), bodyPt[T](a)], 1, tlElastic, 0)
    discard legacy.removeTendon(t)
    let removed = saveWorldBytes(legacy)
    r.expect(removed.error == seOk and tendonChunk74(removed.data).start >= 0, "S74-15 removed slots retained in snapshot")
    var restored = world74[T](false)
    r.expect(restored.restoreWorldBytes(removed.data) == seOk, "S74-15 restore removed slots")
    let again = restored.add74([fixedPt[T](-1, 0), bodyPt[T](a)], 1, tlElastic, 0)
    r.expect(again.index == t.index and again.gen == t.gen + 1, "S74-15 restored generation history")

  block:
    var w = world74[T](false)
    let b = w.sphere74(v[T](1.1, 0))
    let t = w.add74([fixedPt[T](0, 0), bodyPt[T](b)], 1, tlElastic, 100)
    w.step(dt74[T]())
    r.expect(w.tendonInfo(t).tension > T(0), "S74-15 corrupt fixture is taut")
    let good = saveWorldBytes(w).data
    let chunk = tendonChunk74(good)
    doAssert chunk.start >= 0
    let f = sizeof(T)
    let p = chunk.start
    # One straight branch from a fixed site to a body site.
    let firstElement = p + 8 + 5 + 4 + f + 4
    let siteSize = 1 + 1 + 8 + 3*f
    let secondElement = firstElement + siteSize
    let jointTerms = secondElement + siteSize
    let scalars = jointTerms + 4
    let law = scalars + 18*f
    let wraps = law + 3
    let storedWraps = w.tendonSystemView().slots[int(t.index)].wraps.len
    let impulses = wraps + storedWraps * (2 + 3*f)
    r.expect(good[secondElement] == 0 and rd74(good, secondElement+2) == b.index,
      "S74-15 locate serialized body reference")

    var destination = mixedScene[T](false).w
    for kind in 0 .. 5:
      var bad = good
      let names = ["truncation", "bad count", "invalid enum", "NaN", "stale reference", "negative unilateral impulse"]
      case kind
      of 0:
        let remove = 5
        let endPos = chunk.start + chunk.len
        bad = bad[0 ..< endPos-remove] & bad[endPos .. ^1]
        wr74(bad, chunk.start-4, uint32(chunk.len-remove))
      of 1: wr74(bad, p+4, 100000'u32)
      of 2: bad[law] = 99
      of 3: bad.putFloat74(scalars+2*f, T(NaN))
      of 4: wr74(bad, secondElement+2+4, b.gen+1)
      else: bad.putFloat74(impulses, T(-1))
      fix74(bad)
      let before = destination.worldStateHash()
      let err = destination.restoreWorldBytes(bad)
      r.expect(err != seOk and err != seChecksumMismatch, &"S74-15 corruption {names[kind]} result={err}")
      r.expect(destination.worldStateHash() == before, &"S74-15 corruption {names[kind]} changed destination")
      echo &"  [S74-15 {prec[T]()}] corrupt {names[kind]}: {err}"
    r.expect(destination.restoreWorldBytes(good) == seOk, "S74-15 valid snapshot restores after corrupt attempts")

  block:
    var expected: seq[string]
    let root = currentSourcePath().parentDir()
    let precisionName = when T is float32: "float32" else: "float64"
    for line in readFile(root / "slice71_reference.tsv").splitLines:
      if line.len == 0 or line.startsWith("#"): continue
      if line.startsWith(precisionName & $char(9)): expected.add line
    var actual = serialTraces[T]()
    actual.add parallelTraces[T]()
    r.expect(expected.len > 0, "S74-15 reference traces loaded")
    var matches = 0
    var lookup = expected
    for line in actual:
      let idx = lookup.find(line)
      if idx >= 0:
        inc matches
        lookup.delete(idx)
      else:
        r.expect(false, "S74-15 reference trace mismatch: " & line)
    r.expect(lookup.len == 0 and matches == expected.len,
      &"S74-15 reference traces matched={matches}, expected={expected.len}")
    echo &"  [S74-15 {prec[T]()}] tendon-free reference traces matched={matches}/{expected.len}"
  result = r
