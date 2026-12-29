## Cycle 265: error policies, atomic setters, rollback, callbacks, orbital scales,
## parallel diagnostic parity and direct crash-site checks.
import std/[strutils, math, random, algorithm]
import nim_physics
import cycle265_fixtures
import std/tables
import cycle265_validate
import cycle265_inventory

const prec = when defined(f32): "f32" else: "f64"
let dt = R(1) / R(60)

proc bytes(w: PhysicsWorld[R]): seq[byte] =
  saveWorldBytes(w, allowPartial = true).data

proc diag(f: NumericalFault; sub: NumericalSubsystem; idx: int; field: cstring;
          phase = npApi): NumericalDiagnostic =
  NumericalDiagnostic(fault: f, phase: phase, subsystem: sub, index: int32(idx),
                     subIndex: -1, field: field)

proc checkedForce(w: var PhysicsWorld[R]; h: BodyHandle; force: Vec3[R]): NumericalDiagnostic =
  if hasBad(force):
    return diag(nfNonFinite, nsBody, int(w.arena.denseIndex(h)), cstring("force"))
  w.applyForce(h, force)

proc checkedCreate(w: var PhysicsWorld[R]; d: BodyDef[R]): NumericalDiagnostic =
  if hasBad(d):
    return diag(nfNonFinite, nsBody, -1, cstring("BodyDef"))
  let q = d.rot
  if q.x == 0 and q.y == 0 and q.z == 0 and q.w == 0:
    return diag(nfInvalidRotation, nsBody, -1, cstring("rot"))
  discard w.createBody(d)

type
  Cb = object
    value: R
    bad: bool
    calls: int

proc checkedWind(p: Vec3[R]; t: R; ctx: pointer): Vec3[R] {.nimcall, gcsafe.} =
  let c = cast[ptr Cb](ctx)
  inc c.calls
  result = vec3(c.value, R(0), R(0))
  if hasBad(result):
    c.bad = true

proc checkedFriction(ia, ib: int32; a, b: R; ctx: pointer): R {.nimcall, gcsafe.} =
  let c = cast[ptr Cb](ctx)
  inc c.calls
  result = c.value
  if not isFiniteBits(result):
    # Single-body test scene uses serial stepping. A parallel engine needs per-worker recording.
    c.bad = true

proc callbackStep(w: var PhysicsWorld[R]; vs: var ValidationState; c: var Cb): NumericalDiagnostic =
  c.bad = false
  result = guardedStep(w, vs, dt)
  if c.bad:
    result = diag(nfNonFinite, nsCallback, -1, cstring("callback"), npCallback)
    vs.last = result
    vs.latched = true

proc policies() =
  for policy in [npStrict, npSkipReported, npLegacyOff]:
    var w = coreScene[R]("rigid")
    for _ in 0 ..< 3: w.step(dt)
    let before = w.bytes
    w.arena.sims[1].force.x = R(NaN)
    let injected = w.bytes
    var vs = initValidationState(policy)
    var outcome = ""
    try:
      let d = w.guardedStep(vs, dt)
      outcome = "returned " & describe(d)
    except NumericalError as e:
      outcome = "raised NumericalError " & describe(e.diagnostic)
    echo prec, "|policy|", policy, "|", outcome, "|unchangedInjected=", w.bytes == injected,
      "|changedFromBefore=", w.bytes != before

  var w = coreScene[R]("rigid")
  var vs = initValidationState(npStrict)
  for (label, d) in [("0", R(0)), ("-1", R(-1)), ("-Inf", R(NegInf)), ("NaN", R(NaN))]:
    let before = w.bytes
    var outcome = ""
    try:
      let r = w.guardedStep(vs, d)
      outcome = describe(r)
    except NumericalError as e:
      outcome = describe(e.diagnostic)
    echo prec, "|dt|", label, "|", outcome, "|unchanged=", before == w.bytes

proc rollback() =
  for memoryCopy in [false, true]:
    var w = initWorld[R]()
    var cfg = defaultSolverConfig[R]()
    cfg.gravity = zeroVec3[R]()
    cfg.substeps = 1
    w = initWorld[R](cfg)
    let h = w.createSphereBody(R(0.3), vec3(R(0), R(2), R(0)), mass = R(1))
    w.step(dt)
    var cp = initWorldCheckpoint[R]()
    doAssert w.saveCheckpoint(cp) == seOk
    var memory = w
    let start = w.bytes
    let big = when defined(f32): R(3e38) else: R(1e308)
    w.arena.states[0].linVel.x = big
    # Restore the velocity from the checkpoint into a replay world below.
    var vs = initValidationState(npSkipReported)
    let d = w.guardedStep(vs, R(10))
    let latched = w.guardedStep(vs, dt)
    var restored = false
    if memoryCopy:
      w = memory
      restored = true
    else:
      restored = w.restoreCheckpoint(cp) == seOk
    vs.latched = false
    vs.last = default(NumericalDiagnostic)
    let same = w.bytes == start
    discard w.guardedStep(vs, dt)
    var control = memory
    control.step(dt)
    echo prec, "|rollback|", (if memoryCopy: "memory" else: "checkpoint"), "|", describe(d),
      "|latched=", latched.fault != nfNone, "|restored=", restored, "|restoredSame=", same,
      "|replaySame=", w.bytes == control.bytes, "|handle=", h.index

proc quarantine() =
  var w = coreScene[R]("rigid")
  for _ in 0 ..< 3: w.step(dt)
  let good = w.arena.sims[1].pos
  w.arena.sims[1].pos.x = R(NaN)
  let d = checkWorldFinite(w, dt)
  # Illustrative per-body quarantine: requires a separately retained last valid pose.
  w.arena.sims[int(d.index)].pos = good
  w.arena.states[int(d.index)].linVel = zeroVec3[R]()
  w.arena.states[int(d.index)].angVel = zeroVec3[R]()
  w.arena.sims[int(d.index)].kind = btStatic
  let afterRepair = checkWorldFinite(w, dt)
  w.step(dt)
  echo prec, "|quarantine|", describe(d), "|afterRepair=", describe(afterRepair),
    "|afterStep=", describe(checkWorldFinite(w, dt, npPostStep)),
    "|y=", w.arena.sims[1].pos.y

proc atomicApis() =
  var cfg = defaultSolverConfig[R]()
  cfg.enableSleeping = true
  var w = initWorld[R](cfg)
  discard w.createStaticBox(vec3(R(10), R(0.5), R(10)), vec3(R(0), R(-0.5), R(0)))
  let h = w.createBoxBody(vec3(R(0.3), R(0.3), R(0.3)), vec3(R(0), R(0.3), R(0)), mass = R(1))
  for _ in 0 ..< 180: w.step(dt)
  var rejected, unchanged, total = 0
  for v in [R(NaN), R(Inf), R(NegInf)]:
    let before = w.bytes
    let hh = worldStateHash(w)
    let sleeping = w.arena.sims[1].setKind
    let n = w.arena.len
    inc total
    if checkedForce(w, h, vec3(v, R(0), R(0))).fault != nfNone: inc rejected
    if before == w.bytes and hh == worldStateHash(w) and sleeping == w.arena.sims[1].setKind: inc unchanged
    inc total
    var d = defaultBodyDef(sphereShape(R(0.2)), btDynamic, vec3(R(3), R(1), R(0)), mass = v)
    if checkedCreate(w, d).fault != nfNone: inc rejected
    if before == w.bytes and n == w.arena.len: inc unchanged
  var ok = checkedForce(w, h, vec3(R(1), R(0), R(0)))
  echo prec, "|atomic|total=", total, "|rejected=", rejected, "|unchanged=", unchanged,
    "|validForce=", describe(ok), "|state=", w.arena.sims[1].setKind

proc callbacks() =
  for kind in ["wind", "friction"]:
    for (label, v) in [("valid", R(0.4)), ("negative", R(-1)), ("NaN", R(NaN)), ("+Inf", R(Inf))]:
      var w = if kind == "wind": scene[R]("aero") else: coreScene[R]("rigid")
      var c = Cb(value: R(0.4))
      if kind == "wind": w.aeroSystem.setWind(checkedWind, addr c)
      else:
        w.pairFrictionOverride = checkedFriction
        w.pairFrictionUserPtr = addr c
      for _ in 0 ..< 3: w.step(dt)
      c.value = v
      c.calls = 0
      var vs = initValidationState(npSkipReported)
      let plain = block:
        discard w.guardedStep(vs, dt)
        vs.last
      let wrappedBad = c.bad
      var bodiesBad = false
      for i in 0 ..< w.arena.len:
        if hasBad(w.arena.sims[i].pos) or hasBad(w.arena.states[i].linVel): bodiesBad = true
      let contactsBad = hasBad(w.scratch.contacts)
      echo prec, "|callback|", kind, "|", label, "|calls=", c.calls,
        "|stateScan=", describe(plain), "|callbackBad=", wrappedBad,
        "|bodyBad=", bodiesBad, "|contactBad=", contactsBad

proc scales() =
  for (label, r, mu) in [("1e6", 1.0e6, 1.0e8), ("3.986e14", 6.771e6, 3.986004418e14),
                         ("1.327e20", 1.496e11, 1.32712440018e20)]:
    var cfg = defaultSolverConfig[R]()
    cfg.gravity = zeroVec3[R]()
    cfg.substeps = 1
    var w = initWorld[R](cfg)
    w.orbitalSystem.addCentralBody(mu = R(mu))
    var bd = defaultBodyDef(sphereShape(R(1)), btDynamic, pos = vec3(R(r), R(0), R(0)), mass = R(10))
    bd.linVel = vec3(R(0), R(sqrt(mu / r)), R(0))
    let h = w.createBody(bd)
    w.orbitalSystem.addSpacecraft(h)
    var vs = initValidationState(npSkipReported)
    var d = default(NumericalDiagnostic)
    let stepDt = if r > 1e10: R(60) else: R(1)
    for _ in 0 ..< 5:
      d = w.guardedStep(vs, stepDt)
      if d.fault != nfNone: break
    echo prec, "|orbital-scale|radius=", label, "|mu=", mu, "|", describe(d),
      "|pos=", w.arena.sims[0].pos, "|rejectedBy1e10=", max(r, mu) > 1e10

proc parallelWorld(): PhysicsWorld[R] =
  var cfg = defaultSolverConfig[R]()
  cfg.substeps = 2
  cfg.enableSleeping = false
  result = initWorld[R](cfg)
  discard result.createStaticBox(vec3(R(60), R(0.5), R(60)), vec3(R(0), R(-0.5), R(0)))
  for i in 0 ..< 16:
    for j in 0 ..< 16:
      discard result.createBoxBody(vec3(R(0.4), R(0.4), R(0.4)),
        vec3(R(i) * R(2) - R(15), R(0.4), R(j) * R(2) - R(15)), mass = R(2))

proc parallelParity() =
  var a = parallelWorld()
  var b = parallelWorld()
  var pool = initForkJoinPool(4)
  var va = initValidationState(npSkipReported)
  var vb = initValidationState(npSkipReported)
  for _ in 0 ..< 3:
    discard a.guardedStep(va, dt)
    discard b.guardedStepParallel(vb, dt, pool)
  let sameValid = a.bytes == b.bytes
  var same = 0
  let n = 12
  for k in 0 ..< n:
    # Plant two invalid bodies in reverse index order; the lower index must be reported.
    let i = 1 + k * 13
    let j = 255 - k
    let oldI = a.arena.sims[i].pos.y
    let oldJ = a.arena.states[j].linVel.z
    a.arena.states[j].linVel.z = R(Inf)
    b.arena.states[j].linVel.z = R(Inf)
    a.arena.sims[i].pos.y = R(NaN)
    b.arena.sims[i].pos.y = R(NaN)
    let da = a.guardedStep(va, dt)
    let db = b.guardedStepParallel(vb, dt, pool)
    if describe(da) == describe(db) and da.index == int32(i) and
       da.handle == packBodyHandle(a.arena.sims[i].handle):
      inc same
    a.arena.states[j].linVel.z = oldJ
    b.arena.states[j].linVel.z = oldJ
    a.arena.sims[i].pos.y = oldI
    b.arena.sims[i].pos.y = oldI
  discard a.guardedStep(va, dt)
  discard b.guardedStepParallel(vb, dt, pool)
  echo prec, "|parallel-parity|validSame=", sameValid, "|diagnosticSame=", same, "/", n,
    "|afterRetrySame=", a.bytes == b.bytes, "|pairs=", b.scratch.pairs.len
  pool.shutdown()

proc direct() =
  var rng = initRand(265)
  var h = 1469598103934665603'u64
  proc mix(x: uint64) =
    h = (h xor x) * 1099511628211'u64
  var contacts = 0
  for i in 0 ..< 2000:
    let p = vec3(R(rng.rand(-1.0 .. 1.0)), R(rng.rand(-1.0 .. 1.0)), R(rng.rand(-1.0 .. 1.0)))
    let q = normalize(quatFromAxisAngle(vec3(R(1), R(0), R(0)), R(rng.rand(-1.0 .. 1.0))))
    let m = collideBoxBox(vec3(R(0.5), R(0.4), R(0.3)), identityTransform[R](),
                          vec3(R(0.4), R(0.5), R(0.3)), transform(q, p))
    if m.count > 0: inc contacts
    mix(cast[uint64](int64(m.count)))
    for k in 0 ..< int(m.count):
      for v in [m.normal.x, m.normal.y, m.normal.z, m.points[k].worldA.x, m.points[k].worldA.y,
                m.points[k].worldA.z]:
        mix(cast[uint64](float64(v)))
  echo prec, "|direct-box|finitePairs=2000|contacts=", contacts, "|hash=", toHex(h)

  for (label, v) in [("NaN", R(NaN)), ("+Inf", R(Inf)), ("1e31", R(1e31))]:
    try:
      var he = vec3(R(0.5), R(0.5), R(0.5))
      if label == "1e31": he = vec3(v, v, v)
      let pos = if label == "1e31": zeroVec3[R]() else: vec3(v, R(0), R(0))
      let m = collideBoxBox(he, identityTransform[R](), he, transform(identityQuat[R](), pos))
      echo prec, "|direct-box|", label, "|count=", m.count
    except Exception as e:
      echo prec, "|direct-box|", label, "|", e.name, ": ", e.msg

  h = 1469598103934665603'u64
  var pts: seq[Vec3[R]]
  for i in 0 ..< 500:
    pts.add vec3(R(rng.rand(-10.0 .. 10.0)), R(rng.rand(-10.0 .. 10.0)), R(rng.rand(-10.0 .. 10.0)))
  # Include large finite coordinates whose old signed hash still fits.
  pts.add vec3(R(1e8), R(-1e8), R(12345))
  var pairs: seq[SpatialHashPair]
  try:
    var grid = initSpatialHash3D[R](R(1))
    grid.rebuild(pts)
    grid.queryPairs(pts, R(1), pairs)
    for p in pairs:
      mix(cast[uint64](int64(p.a)))
      mix(cast[uint64](int64(p.b)))
    echo prec, "|direct-hash|finitePoints=", pts.len, "|pairs=", pairs.len, "|hash=", toHex(h)
  except Exception as e:
    echo prec, "|direct-hash|finite|", e.name, ": ", e.msg

  for (label, v) in [("NaN", R(NaN)), ("+Inf", R(Inf)), ("-Inf", R(NegInf)),
                     ("1e20", R(1e20)), ("-1e20", R(-1e20)), ("1e15", R(1e15))]:
    try:
      var bad = pts
      bad[0].x = v
      var grid = initSpatialHash3D[R](R(1))
      grid.rebuild(bad)
      grid.queryPairs(bad, R(1), pairs)
      echo prec, "|direct-hash|", label, "|returned|pairs=", pairs.len
    except Exception as e:
      echo prec, "|direct-hash|", label, "|", e.name, ": ", e.msg

  var helperBad = 0
  var arr: seq[R]
  for i in 0 ..< 19: arr.add R(i)
  arr[0] = -R(0)
  # In Nim, high(float64) and high(float32) are +Inf; use the largest finite values.
  let maxFinite = when defined(f32): R(3.4028234663852886e38) else: R(1.7976931348623157e308)
  arr[1] = maxFinite
  arr[2] = -maxFinite
  if firstBad(arr) != -1: inc helperBad
  for i in 0 ..< arr.len:
    let old = arr[i]
    for v in [R(NaN), R(Inf), R(NegInf)]:
      arr[i] = v
      if firstBad(arr) != i: inc helperBad
    arr[i] = old
  echo prec, "|helper|planted=57|failures=", helperBad

  var w = initWorld[R]()
  discard w.addGranularSystem(initGranularSystem[R]())
  discard w.granularSystems[0].granularTimestep()
  var inv = newInventory()
  inv.inventory(w)
  var sentinel = ""
  if "granularSystems[].dtDem" in inv.fields:
    sentinel = inv.fields["granularSystems[].dtDem"].badExample
  echo prec, "|sentinel|empty granular dtDem=", sentinel, "|validator=", describe(checkWorldFinite(w, dt))

proc main() =
  policies()
  rollback()
  quarantine()
  atomicApis()
  callbacks()
  scales()
  parallelParity()
  direct()

main()
