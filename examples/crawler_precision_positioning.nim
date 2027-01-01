## Build Slice 87 proof-of-viability scene (vault Note 350, section 8).
## 190 s at 240 Hz: a 30 t excavator undercarriage on sandy loam and an 11 t
## carrier on a translating kinematic platform perform opposing precision pivots,
## creep into boxes, turn on one track, reverse and stop.
## Compile from the repository root:
##   nim c -r -d:release --mm:arc --threads:on --path:src --path:. examples/crawler_precision_positioning.nim
## The default executable runs the complete matrix. Timing uses an executable
## without allocation instrumentation; the matrix builds a companion executable
## for the separate allocation-instrumented runs when necessary.
import std/[math, strformat, strutils, times, monotimes, json, os, osproc]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib
import ../tests/slice87_common

const
  SceneHz = 240
  Lengths = [3.6, 2.67]
  Gauges = [2.4, 2.2]
  Widths = [0.6, 0.38]
  Masses = [30000.0, 11000.0]
  TrenchZ = 6.0 ## Diagnostic marker only.

type
  V = array[3, float]
  Obb = object
    c: V
    axis: array[3, V]
    half: V
  Phase = object
    time: int
    left, right: float
    brake: bool
  HashSample* = object
    label*: string
    hash*: uint64

  SceneRun* = object
    precision*, name*: string
    legacy*: bool
    workers*, steps*: int
    smoke*: bool
    hashes*: seq[HashSample]
    snapshot*: seq[byte]
    snapshotHash*: uint64
    windows*: array[2, array[3, Window87]]
    headings*: array[2, array[7, float]]
    nonfinite*: int
    ledgerFailures*: int
    unsupported*: int
    worstAbs*, worstRel*: float
    maxLedgerRatio*: float
    boxGroundPen*, boxChassisPen*: float
    boxDisplacement*: array[2, float]
    clearance*: float
    finalSpeed*, finalYaw*: array[2, float]
    holdSpeed*, holdYaw*: array[2, float]
    finalLedger*: seq[string]
    allocations*: int64
    medianMs*, p95Ms*: float
    ratio*: float
    created*, removed*: int
    boxHandles*: array[2, BodyHandle]   ## handles at creation (kept in snapshots)
    boxStart*, creepDir*: array[2, V]
    finalHash*: uint64
    failures*: seq[string]
    report*: JsonNode

func dotv(a, b: V): float = a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
func crossv(a, b: V): V =
  [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
func vv[T: SomeFloat](a: Vec3[T]): V = [float(a.x), float(a.y), float(a.z)]

proc obb[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle; half: V): Obb =
  result.c = vv(w.bodyPos(b))
  let q = w.bodyRot(b)
  result.axis[0] = vv(rotate(q, vec3(T(1), T(0), T(0))))
  result.axis[1] = vv(rotate(q, vec3(T(0), T(1), T(0))))
  result.axis[2] = vv(rotate(q, vec3(T(0), T(0), T(1))))
  result.half = half

func overlap(a, b: Obb): float =
  var axes: array[15, V]
  for i in 0 ..< 3:
    axes[i] = a.axis[i]
    axes[3+i] = b.axis[i]
  for i in 0 ..< 3:
    for j in 0 ..< 3:
      axes[6+3*i+j] = crossv(a.axis[i], b.axis[j])
  let d = [b.c[0]-a.c[0], b.c[1]-a.c[1], b.c[2]-a.c[2]]
  result = Inf
  for axis in axes:
    let n = sqrt(dotv(axis, axis))
    if n <= 1e-9: continue
    let u = [axis[0]/n, axis[1]/n, axis[2]/n]
    var depth = -abs(dotv(d, u))
    for k in 0 ..< 3:
      depth += a.half[k] * abs(dotv(a.axis[k], u)) + b.half[k] * abs(dotv(b.axis[k], u))
    if depth <= 0: return 0
    result = min(result, depth)

func corner(o: Obb; sx, sy, sz: int): V =
  result = o.c
  let s = [float(sx), float(sy), float(sz)]
  for k in 0 ..< 3:
    for j in 0 ..< 3:
      result[j] += s[k] * o.half[k] * o.axis[k][j]

func chassisHalf(k: int): V =
  [0.5*Lengths[k] + 0.15, 0.35, 0.5*(Gauges[k] + Widths[k])]

proc heading[T: SomeFloat](w: PhysicsWorld[T]; k: int): float =
  let f = rotate(w.bodyRot(w.trackedSystem.vehicles[k].chassis), vec3(T(1), T(0), T(0)))
  arctan2(-float(f.z), float(f.x))

proc phases(smoke: bool): seq[Phase] =
  if smoke:
    @[Phase(time: 0), Phase(time: 1, left: -0.1, right: 0.1),
      Phase(time: 3, brake: true), Phase(time: 4, left: 0.1, right: -0.1),
      Phase(time: 6, brake: true), Phase(time: 7, left: 0.1, right: 0.1),
      Phase(time: 10, brake: true)]
  else:
    @[Phase(time: 0), Phase(time: 3, left: -0.1, right: 0.1),
      Phase(time: 49, brake: true), Phase(time: 52, left: 0.1, right: -0.1),
      Phase(time: 98, brake: true), Phase(time: 101, left: 0.1, right: 0.1),
      Phase(time: 121, left: 0.0, right: 0.1),
      Phase(time: 167, left: -0.6, right: -0.6), Phase(time: 177, brake: true)]

type
  SceneWorld[T: SomeFloat] = object
    w: PhysicsWorld[T]
    platform: BodyHandle
    boxes: array[2, BodyHandle]

proc buildScene[T: SomeFloat](legacy: bool): SceneWorld[T] =
  result.w = baseWorld87[T](sleep = false, substeps = 1)
  let nx = 61
  let nz = 59
  let hs = newSeq[T](nx * nz)
  discard result.w.createHeightFieldBody(initHeightField[T](nx, nz, T(1), T(1), hs,
    origin = vec3(T(-30), T(0), T(-30))))
  var pd = defaultBodyDef[T](boxShape(vec3(T(10), T(1), T(10))), btKinematic,
    pos = vec3(T(0), T(-1), T(40)))
  pd.linVel = vec3(T(0), T(0), T(0.03))
  pd.friction = T(0.8)
  result.platform = result.w.createBody(pd)
  discard result.w.makeCrawler(vec3(T(0), crawlerRideHeight[T](), T(0)), T(30000), T(3.6),
    T(2.4), T(0.6), sandyLoamSoil[T]())
  let b = result.w.makeCrawler(vec3(T(0), crawlerRideHeight[T](), T(40)), T(11000), T(2.67),
    T(2.2), T(0.38), sandyLoamSoil[T]())
  result.w.setTrackedFirmGround(b, T(0.8), T(0.025))
  discard result.w.setBodyLinVel(result.w.trackedSystem.vehicles[int(b)].chassis, pd.linVel)
  if legacy:
    for k in 0'i32 .. 1'i32:
      result.w.setTrackedSoilResponse(k, tsrLegacyDiscrete)

proc record[T: SomeFloat](r: var SceneRun; sc: SceneWorld[T]; label: string) =
  r.hashes.add HashSample(label: label, hash: sc.w.worldStateHash())

func jnum(x: float): JsonNode =
  if fin87(x): %x else: newJNull()

proc runPositioning*[T: SomeFloat](workers = 0; legacy = false; smoke = false;
    name = "serial"; restoreFrom = newSeq[byte]();
    source = SceneRun()): SceneRun {.discardable.} =
  ## When restoreFrom is given, source is the run that saved it. If that
  ## snapshot was taken after the boxes were created (smoke schedule), their
  ## handles, start positions and creep directions are taken from source.
  result.precision = when T is float32: "f32" else: "f64"
  result.name = name
  result.legacy = legacy
  result.workers = workers
  result.smoke = smoke
  result.clearance = Inf
  result.allocations = when defined(nimAllocStats): 0 else: -1
  let duration = if smoke: 12 else: 190
  let total = duration * SceneHz
  let saveAt = (if smoke: 8 else: 80) * SceneHz
  let createAt = (if smoke: 7 else: 101) * SceneHz
  let removeAt = (if smoke: 10 else: 121) * SceneHz
  let schedule = phases(smoke)
  var sc = buildScene[T](legacy)
  let h = T(1) / T(SceneHz)
  var start = 0
  if restoreFrom.len > 0:
    # The serial run grows its transient contact buffers during the first
    # (unaudited) second. A fresh world that is restored has not stepped, so
    # reserve them first, as a zero-allocation user would. reserveScratch
    # clears the contact cache, so it must run before the restore.
    sc.w.reserveScratch(maxBodies = 64, maxPairs = 256, maxContacts = 1024)
    let e = sc.w.restoreWorldBytes(restoreFrom)
    if e != seOk:
      result.failures.add "restore failed: " & $e
      return
    start = saveAt
    # Map handles from the restored snapshot state.
    sc.platform = InvalidBodyHandle
    for i in 0 ..< sc.w.arena.len:
      if sc.w.arena.sims[i].kind == btKinematic:
        sc.platform = sc.w.arena.sims[i].handle
    if not sc.platform.isValid:
      result.failures.add "restored platform not found"
      return
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  var samples = newSeqOfCap[float](total)
  var boxStart: array[2, V]
  var creepDir: array[2, V]
  if restoreFrom.len > 0 and start > createAt and start <= removeAt:
    for k in 0 ..< 2:
      sc.boxes[k] = source.boxHandles[k]
      boxStart[k] = source.boxStart[k]
      creepDir[k] = source.creepDir[k]
      if not sc.boxes[k].isValid:
        result.failures.add "restored box " & $k & " handle missing"
    result.boxHandles = source.boxHandles
    result.boxStart = source.boxStart
    result.creepDir = source.creepDir
    result.created = source.created
  let marks = [3, 49, 98, 101, 121, 167, 190]

  template groundOf(k: int): BodyHandle =
    if k == 1: sc.platform else: InvalidBodyHandle

  proc relBox(sc: SceneWorld[T]; k: int): V =
    let p = sc.w.bodyPos(sc.boxes[k])
    if k == 1:
      let g = sc.w.bodyPos(sc.platform)
      [float(p.x)-float(g.x), float(p.y)-float(g.y), float(p.z)-float(g.z)]
    else:
      vv(p)

  for i in start ..< total:
    if i == saveAt:
      let saved = sc.w.save87()
      result.snapshot = saved
      result.snapshotHash = sc.w.worldStateHash()
      result.record(sc, "snapshot")
    for ph in schedule:
      if i == ph.time * SceneHz:
        for k in 0 ..< 2:
          sc.w.drive87(int32(k), ph.left, ph.right, if ph.brake: 1.0 else: 0.0)
        result.record(sc, "command@" & $i)
    if i == createAt:
      for k in 0 ..< 2:
        let ch = sc.w.trackedSystem.vehicles[k].chassis
        let pos = sc.w.bodyPos(ch)
        let f = rotate(sc.w.bodyRot(ch), vec3(T(1), T(0), T(0)))
        let n = sqrt(float(f.x)^2 + float(f.z)^2)
        let fx = float(f.x) / n
        let fz = float(f.z) / n
        creepDir[k] = [fx, 0.0, fz]
        let dist = Lengths[k]/2 + 0.15 + 0.6 + 0.3
        var def = defaultBodyDef[T](boxShape(vec3(T(0.3), T(0.3), T(0.3))), btDynamic,
          pos = vec3(T(float(pos.x) + fx*dist), T(0.31), T(float(pos.z) + fz*dist)),
          mass = T(200))
        def.rot = quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(sc.w.heading(k)))
        def.friction = T(0.8)
        if k == 1:
          let gp = sc.w.bodyPos(sc.platform)
          def.linVel = sc.w.bodyLinVel(sc.platform) +
            cross(sc.w.bodyAngVel(sc.platform), def.pos - gp)
        sc.boxes[k] = sc.w.createBody(def)
        boxStart[k] = relBox(sc, k)
        result.boxHandles[k] = sc.boxes[k]
        result.boxStart[k] = boxStart[k]
        result.creepDir[k] = creepDir[k]
        inc result.created
      result.record(sc, "boxes created")
    if i == removeAt:
      for k in 0 ..< 2:
        let p = relBox(sc, k)
        result.boxDisplacement[k] =
          (p[0]-boxStart[k][0])*creepDir[k][0] + (p[2]-boxStart[k][2])*creepDir[k][2]
        if sc.w.destroyBody(sc.boxes[k]): inc result.removed
        else: result.failures.add "could not destroy box " & $k
        sc.boxes[k] = InvalidBodyHandle
      result.record(sc, "boxes removed")

    let t0 = getMonoTime()
    when defined(nimAllocStats):
      if i >= SceneHz:
        let d = countAllocs:
          if workers > 0: sc.w.stepParallel(h, pool)
          else: sc.w.step(h)
        result.allocations += d.allocs
      else:
        if workers > 0: sc.w.stepParallel(h, pool)
        else: sc.w.step(h)
    else:
      if workers > 0: sc.w.stepParallel(h, pool)
      else: sc.w.step(h)
    let t1 = getMonoTime()
    samples.add float((t1-t0).inNanoseconds) / 1e6
    inc result.steps

    let now = i + 1
    # Kinematic bodies carry a prescribed velocity; the scene advances their pose
    # after each step, as in the existing moving-platform examples.
    discard sc.w.setBodyPos(sc.platform, vec3(T(0), T(-1), T(40.0 + 0.03 * float(now) / float(SceneHz))))
    var chassis: array[2, Obb]
    for k in 0 ..< 2:
      let v = unsafeAddr sc.w.trackedSystem.vehicles[k]
      let di = int(sc.w.arena.denseIndex(v[].chassis))
      let st = unsafeAddr sc.w.arena.states[di]
      for x in [sc.w.arena.sims[di].pos.x, sc.w.arena.sims[di].pos.y, sc.w.arena.sims[di].pos.z,
                st[].linVel.x, st[].linVel.y, st[].linVel.z,
                st[].angVel.x, st[].angVel.y, st[].angVel.z]:
        if not fin87(float(x)): inc result.nonfinite
      for side in 0 .. 1:
        let tr = unsafeAddr v[].states[side]
        if now > SceneHz and tr[].normalLoad <= T(0): inc result.unsupported
        for cell in 0 ..< tr[].ring.n:
          if not fin87(float(tr[].ring.jx[cell])) or not fin87(float(tr[].ring.jy[cell])):
            inc result.nonfinite
      let l = unsafeAddr v[].ledger
      let residual = abs(float(trackedLedgerResidual(l[])))
      let flow = float(trackedLedgerEnergyFlow(l[]))
      if not fin87(residual): inc result.nonfinite
      result.worstAbs = max(result.worstAbs, residual)
      result.worstRel = max(result.worstRel, trackedLedgerRelative(l[]))
      result.maxLedgerRatio = max(result.maxLedgerRatio,
        residual / max(ledgerFloor87[T](), (when T is float32: 1e-4 else: 1e-10) * flow))
      if not ledgerGate87[T](l[]): inc result.ledgerFailures

      chassis[k] = obb(sc.w, v[].chassis, chassisHalf(k))
      var minX = -30.0
      var maxX = 30.0
      var minZ = -30.0
      var maxZ = 28.0
      if k == 1:
        let gp = sc.w.bodyPos(sc.platform)
        minX = float(gp.x)-10
        maxX = float(gp.x)+10
        minZ = float(gp.z)-10
        maxZ = float(gp.z)+10
      for sx in [-1, 1]:
        for sy in [-1, 1]:
          for sz in [-1, 1]:
            let c = corner(chassis[k], sx, sy, sz)
            result.clearance = min(result.clearance,
              min(min(c[0]-minX, maxX-c[0]), min(c[2]-minZ, maxZ-c[2])))

      if i >= createAt and i < removeAt:
        let b = obb(sc.w, sc.boxes[k], [0.3, 0.3, 0.3])
        result.boxChassisPen = max(result.boxChassisPen, overlap(b, chassis[k]))
        for sx in [-1, 1]:
          for sy in [-1, 1]:
            for sz in [-1, 1]:
              result.boxGroundPen = max(result.boxGroundPen, -corner(b, sx, sy, sz)[1])
        for j in 0 ..< 3:
          if not fin87(b.c[j]): inc result.nonfinite

      if not smoke:
        const bounds = [(39, 49), (88, 98), (157, 167)]
        for wi in 0 ..< 3:
          if now > bounds[wi][0]*SceneHz and now <= bounds[wi][1]*SceneHz:
            result.windows[k][wi].add87(sc.w, int32(k), groundOf(k))
        for mi, mark in marks:
          if now == mark*SceneHz:
            result.headings[k][mi] = sc.w.heading(k)
        let rel = sc.w.relative87(int32(k), groundOf(k))
        if now > 185*SceneHz:
          result.holdSpeed[k] = max(result.holdSpeed[k], rel.speed)
          result.holdYaw[k] = max(result.holdYaw[k], abs(rel.yaw))
        if now == total:
          result.finalSpeed[k] = rel.speed
          result.finalYaw[k] = rel.yaw
    if overlap(chassis[0], chassis[1]) > 0:
      result.failures.add "crawlers touched at step " & $now

    if now mod SceneHz == 0:
      result.record(sc, "step@" & $now)

  if workers > 0: pool.shutdown()
  result.finalHash = sc.w.worldStateHash()
  for k in 0 ..< 2:
    var ledger = newJObject()
    for name, value in sc.w.trackedSystem.vehicles[k].ledger.fieldPairs:
      when typeof(value) is SomeFloat:
        ledger[name] = jnum(float(value))
    result.finalLedger.add $ledger
  let stats = computeBenchStats(samples)
  result.medianMs = stats.medianMs
  result.p95Ms = stats.p95Ms

proc evaluate*[T: SomeFloat](r: var SceneRun) =
  let restored = r.name == "restored"
  proc require(r: var SceneRun; ok: bool; msg: string) =
    if not ok: r.failures.add msg

  r.require(r.nonfinite == 0, "nonfinite values: " & $r.nonfinite)
  var crawlers = newJArray()
  let commands = [(-0.1, 0.1), (0.1, -0.1), (0.0, 0.1)]
  for k in 0 ..< 2:
    let g = if k == 0: geom87("G30", loam = true) else: geom87("G11", mu = 0.8, k = 0.025)
    var wins = newJArray()
    if not r.smoke:
      for wi in 0 ..< 3:
        let raw = r.windows[k][wi]
        if restored and wi == 0 and raw.n == 0:
          wins.add newJNull()
          continue
        let m = raw.mean87()
        let br = refSteadyTurn(rlBristle, g, commands[wi][0], commands[wi][1])
        let wc = refSteadyTurn(rlWongChiang, g, commands[wi][0], commands[wi][1])
        let yawErr = relErr87(raw.yaw, br.yaw)
        let latErr = abs(m.lateral - br.lateralMoment) / max(abs(br.lateralMoment), 1e-300)
        let wcErr = abs(m.lateral - wc.lateralMoment) / max(abs(wc.lateralMoment), 1e-300)
        let label = "crawler " & $(k) & " window " & $(wi)
        r.require(raw.n > 0 and raw.cv87 <= 0.02, label & " yaw CV " & $raw.cv87)
        r.require(m.closure87 <= 1e-3, label & " closure " & $m.closure87)
        if wi == 0: r.require(raw.yaw > 0, label & " yaw sign")
        if wi == 1: r.require(raw.yaw < 0, label & " yaw sign")
        r.require(br.ok, label & " bristle reference did not converge")
        r.require(yawErr <= 0.02, label & " yaw error " & $yawErr)
        r.require(latErr <= 0.02, label & " lateral moment error " & $latErr)
        if k == 1:
          r.require(wc.ok, label & " Wong-Chiang reference did not converge")
          r.require(wcErr <= 0.02, label & " Wong-Chiang error " & $wcErr)
        wins.add %*{
          "window": ["39-49 s", "88-98 s", "157-167 s"][wi],
          "samples": raw.n, "meanYaw": jnum(raw.yaw), "cv": jnum(raw.cv87),
          "sd": jnum(raw.sd87), "lateralMoment": jnum(m.lateral),
          "closure": jnum(m.closure87), "referenceYaw": jnum(br.yaw),
          "referenceLateralMoment": jnum(br.lateralMoment),
          "wongChiangLateralMoment": jnum(wc.lateralMoment),
          "yawRelativeError": jnum(yawErr), "lateralRelativeError": jnum(latErr),
          "wongChiangRelativeError": jnum(wcErr)}
      let label = "crawler " & $k
      r.require(abs(wrap87(r.headings[k][2])) * 180 / PI <= 5, label & " heading at 98 s")
      r.require(abs(wrap87(r.headings[k][4] - r.headings[k][3])) * 180 / PI <= 1,
                label & " heading changed during creep")
      r.require(r.boxDisplacement[k] >= 0.20, label & " box displacement " & $r.boxDisplacement[k])
      r.require(r.holdSpeed[k] <= 0.01, label & " holding speed " & $r.holdSpeed[k])
      r.require(r.holdYaw[k] <= 0.005, label & " holding yaw " & $r.holdYaw[k])
    var heads = newJObject()
    let marks = [3, 49, 98, 101, 121, 167, 190]
    for mi, mark in marks:
      if not r.smoke and (not restored or mark >= 80):
        heads[$mark] = jnum(r.headings[k][mi])
    crawlers.add %*{
      "name": (if k == 0: "A" else: "B"), "windows": wins, "headingsRad": heads,
      "boxDisplacement": jnum(r.boxDisplacement[k]),
      "finalSpeed": jnum(r.finalSpeed[k]), "finalYawRate": jnum(r.finalYaw[k]),
      "holdMaxSpeed": jnum(r.holdSpeed[k]), "holdMaxYawRate": jnum(r.holdYaw[k]),
      "finalLedger": parseJson(r.finalLedger[k])}
  r.require(r.ledgerFailures == 0, "ledger gate failures: " & $r.ledgerFailures)
  r.require(r.unsupported == 0, "unsupported track samples: " & $r.unsupported)
  r.require(r.clearance >= 0.5, "support edge clearance " & $r.clearance)
  r.require(r.boxGroundPen <= 0.01, "box ground penetration " & $r.boxGroundPen)
  r.require(r.boxChassisPen <= 0.01, "box chassis penetration " & $r.boxChassisPen)
  r.require(r.created == 2 and r.removed == 2, "box creation/removal")
  when defined(nimAllocStats):
    r.require(r.allocations == 0, "step allocations " & $r.allocations)
  r.report = %*{
    "precision": r.precision, "run": r.name,
    "mode": (if r.legacy: "legacy" else: "continuous"),
    "workers": r.workers, "steps": r.steps, "smoke": r.smoke,
    "allocationInstrumented": defined(nimAllocStats),
    "nonfinite": r.nonfinite, "unsupportedTrackSamples": r.unsupported,
    "crawlers": crawlers,
    "boxGroundPenetration": jnum(r.boxGroundPen),
    "boxChassisPenetration": jnum(r.boxChassisPen),
    "boxesCreated": r.created, "boxesRemoved": r.removed,
    "ledgerFailures": r.ledgerFailures,
    "maxAbsLedgerResidual": jnum(r.worstAbs), "maxRelativeLedgerResidual": jnum(r.worstRel),
    "maxLedgerGateRatio": jnum(r.maxLedgerRatio),
    "minSupportClearance": jnum(r.clearance), "allocations": r.allocations,
    "medianStepMs": jnum(r.medianMs), "p95StepMs": jnum(r.p95Ms),
    "legacyTimingRatio": jnum(r.ratio), "finalHash": $r.finalHash,
    "diagnosticTrenchZ": TrenchZ,
    "pass": r.failures.len == 0, "failures": r.failures}

proc sameHashes*(a, b: SceneRun): bool =
  if b.name == "restored":
    var idx = -1
    for i, x in a.hashes:
      if x.label == "snapshot":
        idx = i
        break
    if idx < 0: return false
    return a.hashes[idx .. ^1] == b.hashes and a.snapshotHash == b.hashes[0].hash
  a.hashes == b.hashes

proc outputDir(): string = "build" / "slice87_viability"

proc writeRun(r: SceneRun; suffix = "") =
  createDir(outputDir())
  let base = outputDir() / (r.precision & "_" & r.name & suffix)
  writeFile(base & ".json", pretty(r.report))
  var stream = ""
  for x in r.hashes:
    stream.add x.label & "\t" & $x.hash & "\n"
  writeFile(base & ".hashes", stream)

proc printRun(r: SceneRun) =
  echo &"=== {r.precision} {r.name}: steps={r.steps} median={r.medianMs:.5f} ms p95={r.p95Ms:.5f} ms ledger={r.worstAbs:.3e} J/{r.worstRel:.3e} allocs={r.allocations} hash={r.finalHash}"
  for k in 0 ..< 2:
    if not r.smoke:
      for wi in 0 ..< 3:
        let raw = r.windows[k][wi]
        if raw.n > 0:
          let e = r.report["crawlers"][k]["windows"][wi]
          let m = raw.mean87()
          echo &"  crawler {k} window {wi}: yaw={raw.yaw:.6f} cv={raw.cv87:.3e} lateral={m.lateral:.2f} yawErr={e[\"yawRelativeError\"].getFloat:.4e} latErr={e[\"lateralRelativeError\"].getFloat:.4e} closure={m.closure87:.3e}"
    else:
      discard
    echo &"  crawler {k}: box displacement={r.boxDisplacement[k]:.4f} m final speed={r.finalSpeed[k]:.6f} final yaw={r.finalYaw[k]:.6f}"
  echo &"  penetration ground={r.boxGroundPen:.6f} chassis={r.boxChassisPen:.6f} clearance={r.clearance:.3f} nonfinite={r.nonfinite}"
  for f in r.failures:
    echo "  ", (if r.legacy: "legacy diagnostic: " else: "FAIL: "), f

proc smokePositioning*[T: SomeFloat](): bool =
  when not defined(nimAllocStats):
    {.error: "smokePositioning requires -d:nimAllocStats".}
  var serial = runPositioning[T](name = "smoke serial", smoke = true)
  var parallel = runPositioning[T](workers = 4, name = "smoke parallel", smoke = true)
  var restored = runPositioning[T](name = "restored", smoke = true, restoreFrom = serial.snapshot,
                                  source = serial)
  evaluate[T](serial)
  evaluate[T](parallel)
  evaluate[T](restored)
  result = serial.failures.len == 0 and parallel.failures.len == 0 and restored.failures.len == 0
  # The first smoke schedule differs only by its duration; compare hash streams.
  result = result and sameHashes(serial, parallel) and sameHashes(serial, restored)
  if not result:
    printRun(serial)
    printRun(parallel)
    printRun(restored)

type PrecisionSummary = object
  serial: SceneRun
  ok: bool

proc fullPrecision[T: SomeFloat](allocOnly: bool): PrecisionSummary =
  result.ok = true
  let prec = when T is float32: "f32" else: "f64"
  var all: seq[SceneRun]
  if allocOnly:
    var a = runPositioning[T](name = "serial")
    evaluate[T](a)
    printRun(a)
    writeRun(a, "_alloc")
    result.serial = a
    result.ok = a.failures.len == 0
    return

  all.add runPositioning[T](name = "serial")
  all.add runPositioning[T](name = "serial_rerun")
  all.add runPositioning[T](workers = 4, name = "parallel4")
  all.add runPositioning[T](workers = 8, name = "parallel8")
  let snap = all[0].snapshot
  all.add runPositioning[T](name = "restored", restoreFrom = snap)
  var legacy = runPositioning[T](legacy = true, name = "legacy")

  when not defined(nimAllocStats):
    all[0].ratio = all[0].medianMs / legacy.medianMs
    legacy.ratio = all[0].ratio
    if not (all[0].ratio <= 1.25):
      all[0].failures.add &"step-time ratio {all[0].ratio:.4f} exceeds 1.25"
    echo &"{prec}: serial median step-time ratio default/legacy = {all[0].ratio:.4f}"

  for i in 0 ..< all.len:
    evaluate[T](all[i])
    if i > 0 and not sameHashes(all[0], all[i]):
      all[i].failures.add "hash stream differs from serial run"
      all[i].report["pass"] = %false
      all[i].report["failures"] = %all[i].failures
    printRun(all[i])
    writeRun(all[i])
    if all[i].failures.len > 0: result.ok = false
  evaluate[T](legacy)
  printRun(legacy)
  writeRun(legacy)
  if legacy.nonfinite != 0:
    echo "FAIL: legacy scene contains nonfinite values"
    result.ok = false
  result.serial = all[0]

proc main() =
  var precision = "both"
  var smoke = false
  for arg in commandLineParams():
    if arg.startsWith("--precision="):
      precision = arg["--precision=".len .. ^1]
    elif arg == "--smoke":
      smoke = true
    else:
      echo "usage: crawler_precision_positioning [--precision=f32|f64|both] [--smoke]"
      quit(2)
  if precision notin ["f32", "f64", "both"]:
    echo "unknown precision: ", precision
    quit(2)

  if smoke:
    when defined(nimAllocStats):
      var ok = true
      if precision in ["f64", "both"]: ok = smokePositioning[float64]() and ok
      if precision in ["f32", "both"]: ok = smokePositioning[float32]() and ok
      echo (if ok: "SMOKE PASS" else: "SMOKE FAIL")
      quit(if ok: 0 else: 1)
    else:
      echo "--smoke requires -d:nimAllocStats"
      quit(2)

  let allocOnly = getEnv("SLICE87_ALLOC_ONLY") == "1"
  var ok = true
  var a, b: PrecisionSummary
  if precision in ["f64", "both"]:
    a = fullPrecision[float64](allocOnly)
    ok = a.ok and ok
  if precision in ["f32", "both"]:
    b = fullPrecision[float32](allocOnly)
    ok = b.ok and ok

  if precision == "both" and not allocOnly:
    for k in 0 ..< 2:
      for wi in 0 ..< 3:
        let y64 = a.serial.windows[k][wi].yaw
        let y32 = b.serial.windows[k][wi].yaw
        let err = relErr87(y32, y64)
        echo &"cross precision crawler {k} window {wi}: yaw relative difference={err:.4e}"
        if not (err <= 0.01):
          echo "FAIL: f32/f64 yaw difference"
          ok = false
      let dh = abs(wrap87(a.serial.headings[k][6] - b.serial.headings[k][6])) * 180 / PI
      echo &"cross precision crawler {k}: final heading difference={dh:.5f} deg"
      if not (dh <= 2):
        echo "FAIL: f32/f64 final heading difference"
        ok = false

  if not allocOnly:
    when not defined(nimAllocStats):
      createDir(outputDir())
      let companion = absolutePath(outputDir() / "crawler_precision_positioning_alloc")
      let source = absolutePath(currentSourcePath())
      let root = source.parentDir.parentDir
      let cmd = "nim c -d:release --mm:arc --threads:on --hints:off --warnings:off -d:nimAllocStats" &
        " --path:" & quoteShell(root / "src") & " --path:" & quoteShell(root) &
        " --nimcache:" & quoteShell(absolutePath(outputDir() / "nimcache_alloc")) &
        " -o:" & quoteShell(companion) & " " & quoteShell(source)
      echo "Building allocation-instrumented companion..."
      if execCmd(cmd) != 0:
        echo "FAIL: could not build allocation-instrumented companion"
        ok = false
      else:
        putEnv("SLICE87_ALLOC_ONLY", "1")
        let code = execCmd(quoteShell(companion) & " --precision=" & precision)
        delEnv("SLICE87_ALLOC_ONLY")
        if code != 0:
          echo "FAIL: allocation-instrumented run"
          ok = false
        for prec in ["f64", "f32"]:
          if precision in [prec, "both"]:
            let x = outputDir() / (prec & "_serial.hashes")
            let y = outputDir() / (prec & "_serial_alloc.hashes")
            if not fileExists(x) or not fileExists(y) or readFile(x) != readFile(y):
              echo "FAIL: allocation-instrumented hash stream differs for ", prec
              ok = false
    else:
      echo "FAIL: allocation-instrumented executable cannot measure performance; run the matrix without -d:nimAllocStats"
      ok = false
  echo (if ok: "PASS" else: "FAIL")
  if not ok: quit(1)

when isMainModule:
  main()
