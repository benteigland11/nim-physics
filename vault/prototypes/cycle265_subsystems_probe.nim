## Cycle 265: remaining subsystems, static geometry, callbacks and worker-dispatching scenes.
## Linux only. Each case runs in a forked child; a second child runs the guarded variant.
## nim c -d:release --stacktrace:on --linetrace:on --hints:off -o:build/c265/sub vault/prototypes/cycle265_subsystems_probe.nim
import std/[strutils, math, os, posix, atomics, tables]
import nim_physics
import cycle265_fixtures
import cycle265_validate
import cycle265_inventory

proc c_exit(code: cint) {.importc: "_exit", header: "<unistd.h>", nodecl.}
proc gettid(): clong {.importc: "gettid", header: "<unistd.h>", nodecl.}

type CallbackData[T] = object
  value: T
  enabled: bool
  mainTid: clong
  calls: Atomic[int]
  workerCalls: Atomic[int]

proc windCb[T](p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  let d = cast[ptr CallbackData[T]](ctx)
  d.calls += 1
  if d.enabled: vec3(d.value, T(0), T(0)) else: vec3(T(3), T(0), T(0))

proc frictionCb[T](ia, ib: int32; muA, muB: T; ctx: pointer): T {.nimcall, gcsafe.} =
  let d = cast[ptr CallbackData[T]](ctx)
  d.calls += 1
  if gettid() != d.mainTid: d.workerCalls += 1
  if d.enabled: d.value else: T(0.5)

proc parallelScene*[T](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 2
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(60), T(0.5), T(60)), vec3(T(0), T(-0.5), T(0)))
  # 16 x 16 separated stacks of two boxes each: 512 dynamic bodies.
  for i in 0 ..< 16:
    for j in 0 ..< 16:
      let x = T(i) * T(2) - T(15)
      let z = T(j) * T(2) - T(15)
      discard result.createBoxBody(vec3(T(0.4), T(0.4), T(0.4)), vec3(x, T(0.4), z), mass = T(2))
      discard result.createBoxBody(vec3(T(0.4), T(0.4), T(0.4)), vec3(x + T(0.05), T(1.2), z), mass = T(2))

proc setPath[X](x: var X; path: string; value: float64; old: var float64): bool =
  ## Sets the scalar at an exact path such as aeroSystem.attachments[0].omega.
  when X is float32 or X is float64:
    if path.len == 0:
      old = float64(x)
      x = X(value)
      return true
  elif X is (SomeOrdinal or string or pointer or proc):
    discard
  elif X is distinct:
    discard
  elif X is seq or X is array:
    if path.len > 0 and path[0] == '[':
      let e = path.find(']')
      let i = parseInt(path[1 ..< e])
      if i >= int(x.low) and i <= int(x.high):
        return setPath(x[i], path[e + 1 .. ^1], value, old)
  elif X is object or X is tuple:
    var p = path
    if p.len > 0 and p[0] == '.': p = p[1 .. ^1]
    var e = 0
    while e < p.len and p[e] notin {'.', '['}: inc e
    let head = p[0 ..< e]
    for k, v in fieldPairs(x):
      if k == head:
        when typeof(v) is (enum or bool or char or SomeInteger or string or pointer or proc or distinct):
          return false
        else:
          return setPath(v, p[e .. ^1], value, old)
  false

type Case = tuple[name, scene, path: string]
const cases: array[40, Case] = [
  ("rod.pos", "rod", "cosseratRods[1].core.pos[2].y"),
  ("rod.vel", "rod", "cosseratRods[1].core.vel[2].x"),
  ("rod.extForce", "rod", "cosseratRods[1].core.extForce[2].x"),
  ("mooring.pos", "ocean", "mooringSystem.lines[0].pos[2].y"),
  ("mooring.vel", "ocean", "mooringSystem.lines[0].vel[2].x"),
  ("mooring.current", "ocean", "mooringSystem.env.current.x"),
  ("marine.waterY", "ocean", "marineSystem.env.waterY"),
  ("marine.waveAmp", "ocean", "marineSystem.env.waves[0].amp"),
  ("em.particleVel", "em", "emSystem.particles[0].vel.x"),
  ("em.uniformB", "em", "emSystem.uniformB.z"),
  ("em.loopCurrent", "em", "emSystem.loops[0].current"),
  ("aero.incidence", "aero", "aeroSystem.attachments[0].incidence"),
  ("aero.omega", "aero", "aeroSystem.attachments[1].omega"),
  ("aero.rho", "aero", "aeroSystem.rho"),
  ("vehicle.throttle", "vehicle", "vehicleSystem.vehicles[0].controls.throttle"),
  ("vehicle.wheelOmega", "vehicle", "vehicleSystem.vehicles[0].states[0].omega"),
  ("vehicle.springK", "vehicle", "vehicleSystem.vehicles[0].wheels[0].springK"),
  ("orbital.mu", "orbital", "orbitalSystem.centrals[0].mu"),
  ("orbital.propellant", "orbital", "orbitalSystem.spacecraft[0].thruster.propellantMass"),
  ("orbital.pos", "orbital", "arena.sims[0].pos.x"),
  ("propulsion.rps", "propulsion", ""),
  ("fracture.threshold", "fracture", "fractureSystem.bodies[0].desc.impulseThreshold"),
  ("fracture.blast", "fracture", "fractureSystem.bodies[0].desc.blastSpeed"),
  ("mesh.vertex", "mesh", "staticMeshes[0].verts[12].y"),
  ("heightfield.height", "heightfield", "heightFields[0].heights[12]"),
  ("heightfield.cell", "heightfield", "heightFields[0].cellSizeX"),
  ("compound.child", "compound", "compounds[0].children[0].shape.convexRadius"),
  ("mesh.constructor", "mesh", ""),
  ("heightfield.constructor", "heightfield", ""),
  ("compound.constructor", "compound", ""),
  ("aero.wind", "aero", ""),
  ("rigid.pairFriction", "rigid", ""),
  ("parallel.force", "parallel", "arena.sims[1].force.x"),
  ("parallel.pos", "parallel", "arena.sims[2].pos.y"),
  ("parallel.friction", "parallel", "arena.sims[3].friction"),
  ("parallel.dt", "parallel", ""),
  ("parallel.pairFriction", "parallel", ""),
  ("body.zeroRot", "rigid", ""),
  ("sleep.timeBeforeSleep", "rigid", "sleepCfg.timeBeforeSleep"),
  ("gran.radius", "gran", "granularSystems[0].radius[0]")]

proc primaryBad[T](w: PhysicsWorld[T]): seq[string] =
  ## Independent observation list: includes primary state and persistent subsystem history,
  ## excludes caches and scratch.
  var inv = newInventory()
  inv.inventory(w)
  for k, s in inv.fields:
    if s.bad == 0: continue
    var ignore = false
    for pre in ["scratch", "cache", "bvh", "lastContactEvents", "lastActiveContacts"]:
      if k.startsWith(pre): ignore = true
    if ".scratch" in k.toLowerAscii: ignore = true
    if not ignore: result.add(k)

proc encodeState[T](w: PhysicsWorld[T]): string =
  let s = saveWorldBytes(w, allowPartial = true)
  if s.error != seOk: return "save:" & $s.error
  result = newString(s.data.len)
  if s.data.len > 0: copyMem(addr result[0], unsafeAddr s.data[0], s.data.len)

proc stack(e: ref Exception): string =
  var frames: seq[string]
  for line in e.getStackTrace().strip().splitLines():
    let l = line.strip()
    for marker in ["/src/", "/cg/"]:
      let i = l.find(marker)
      if i >= 0:
        frames.add(l[i + 1 .. ^1])
        break
  if frames.len > 4: frames = frames[^4 .. ^1]
  frames.join(" <- ")

proc run(c: Case; label: string; v: R; guarded: bool) =
  var phase = "build"
  let mode = if guarded: "guarded" else: "live"
  let prec = when defined(f32): "f32" else: "f64"
  var output = ""
  try:
    var w: PhysicsWorld[R]
    let isCtor = c.name.endsWith(".constructor")
    if isCtor and label != "control":
      w = terrainBad[R](c.scene, v)
    elif c.scene == "parallel":
      w = parallelScene[R]()
    elif c.name == "rigid.pairFriction":
      w = coreScene[R]("rigid")
    else:
      w = scene[R](c.scene)
    var cb = CallbackData[R]()
    cb.mainTid = gettid()
    let isWind = c.name == "aero.wind"
    let isFriction = c.name.endsWith("pairFriction")
    if isWind:
      w.aeroSystem.setWind(windCb[R], addr cb)
    let par = c.scene == "parallel"
    if isFriction or par:
      w.pairFrictionOverride = frictionCb[R]
      w.pairFrictionUserPtr = addr cb
    var pool: ForkJoinPool
    if par: pool = initForkJoinPool(4)
    let dt = R(1) / R(60)
    var vs = initValidationState(npSkipReported)

    template advance(d: R): NumericalDiagnostic =
      block:
        var dd = default(NumericalDiagnostic)
        if guarded:
          if par: dd = guardedStepParallel(w, vs, d, pool)
          else: dd = guardedStep(w, vs, d)
        else:
          if par: w.stepParallel(d, pool) else: w.step(d)
        dd

    phase = "warmup"
    let warm = if isCtor: 0 elif c.scene == "fracture": 1 elif par: 2 else: 3
    for _ in 0 ..< warm:
      if par: w.stepParallel(dt, pool) else: w.step(dt)
    var old = 0.0
    var d = dt
    phase = "inject"
    if label != "control" and not isCtor:
      if c.path.len > 0:
        if not setPath(w, c.path, float64(v), old):
          raise newException(KeyError, "path not found: " & c.path)
      elif c.name == "propulsion.rps":
        w.setPropellerRps(PropellerHandle(0), v)
      elif c.name == "parallel.dt":
        d = v
      elif c.name == "body.zeroRot":
        w.arena.sims[1].rot = Quat[R](x: R(0), y: R(0), z: R(0), w: R(0))
      else:
        cb.value = v
        cb.enabled = true

    let before = if guarded: encodeState(w) else: ""
    let beforeHash = worldStateHash(w)
    cb.calls.store(0)
    cb.workerCalls.store(0)
    var first = default(NumericalDiagnostic)
    var firstStep = 0
    phase = "step1"
    first = advance(d)
    if first.fault != nfNone: firstStep = 1
    let unchanged = if guarded and first.fault != nfNone:
      (encodeState(w) == before and worldStateHash(w) == beforeHash)
      else: false
    let calls1 = cb.calls.load()
    let workers1 = cb.workerCalls.load()
    for k in 2 .. 5:
      if guarded and first.fault != nfNone: break
      phase = "step" & $k
      let dd = advance(dt)
      if dd.fault != nfNone:
        first = dd
        firstStep = k
        break
    let bad = primaryBad(w)
    var retry = "-"
    if guarded and first.fault != nfNone and first.phase == npPreStep and c.path.len > 0:
      var ignored = 0.0
      discard setPath(w, c.path, old, ignored)
      let rr = advance(dt)
      retry = if rr.fault == nfNone: "ok" else: describe(rr)
    var status = "FINITE"
    if bad.len > 0: status = "NONFINITE"
    if first.fault != nfNone: status = "REPORT"
    output = prec & "|" & mode & "|" & c.name & "|" & label & "|" & status & "|step=" & $firstStep &
      " diag=" & describe(first) & " unchanged=" & $unchanged & " retry=" & retry &
      " calls=" & $calls1 & " workerCalls=" & $workers1 & " pairs=" & $w.scratch.pairs.len &
      " bodies=" & $w.arena.len & " hash=" & toHex(worldStateHash(w)) &
      " bad=" & $bad.len & ":" & (if bad.len > 4: bad[0 ..< 4] else: bad).join(",")
  except Exception as e:
    output = prec & "|" & mode & "|" & c.name & "|" & label & "|EXC|" & phase & ": " & $e.name & ": " &
      e.msg.multiReplace(("\n", " ")) & " @ " & stack(e)
  echo output
  flushFile(stdout)
  c_exit(0)

proc isolated(c: Case; label: string; v: R; guarded: bool) =
  flushFile(stdout)
  let pid = fork()
  if pid == 0:
    discard alarm(5)
    run(c, label, v, guarded)
  var status: cint
  discard waitpid(pid, status, 0)
  if WIFSIGNALED(status):
    let sig = WTERMSIG(status)
    let prec = when defined(f32): "f32" else: "f64"
    echo prec, "|", (if guarded: "guarded" else: "live"), "|", c.name, "|", label, "|",
      (if sig == SIGALRM: "TIMEOUT" else: "SIGNAL"), "|", sig
    flushFile(stdout)

proc main() =
  let filter = if paramCount() > 0: paramStr(1) else: ""
  let mx = when defined(f32): float64(high(float32)) else: high(float64)
  # Kept for reproducing the recorded sweep: mx below is +Inf, because high(float64/float32) is +Inf.
  # Compile with -d:trueMaxFinite to probe the largest finite values instead.
  when defined(trueMaxFinite):
    let trueMax = when defined(f32): float64(3.4028234663852886e38'f32) else: 1.7976931348623157e308
    let vals = [("maxFinite", trueMax)]
  else:
    let vals = [("NaN", NaN), ("+Inf", Inf), ("-Inf", NegInf), ("1e20", 1e20), ("1e30", 1e30), ("max", mx)]
  var seen: seq[string]
  for c in cases:
    if filter.len > 0 and not c.name.startsWith(filter): continue
    let ctl = if c.name.endsWith(".constructor"): c.scene & ".ctor" else: c.scene &
      (if c.name in ["aero.wind", "rigid.pairFriction"]: "." & c.name else: "")
    if ctl notin seen:
      seen.add(ctl)
      var cc = c
      cc.name = ctl & ".control"
      isolated(cc, "control", R(0), false)
      isolated(cc, "control", R(0), true)
    if c.name == "body.zeroRot":
      isolated(c, "zero", R(0), false)
      isolated(c, "zero", R(0), true)
    else:
      for (label, v) in vals:
        isolated(c, label, R(v), false)
        isolated(c, label, R(v), true)

main()
