## Cycle 265: Cycle 264 sweep repeated through the prototype world validator.
## Original: Cycle 264 (Slice 67 research): non-finite and extreme-input sweep through world.step().
## Linux probe: every case runs in a forked child with a 3 s alarm so a crash or hang is isolated.
## Build: nim c -d:debug --hints:off --nimcache:build/c264/cache -o:build/c264/probe vault/prototypes/cycle264_nonfinite_probe.nim
## Same source with -d:f32 runs float32.
import std/[strutils, math, os, monotimes, times, posix]
import nim_physics
import cycle265_validate

when defined(f32):
  type R = float32
else:
  type R = float64

proc c_exit(code: cint) {.importc: "_exit", header: "<unistd.h>", nodecl.}

func fin(x: float64 | float32): bool = classify(x) notin {fcNan, fcInf, fcNegInf}
func finV[T](v: Vec3[T]): bool = fin(v.x) and fin(v.y) and fin(v.z)
func finQ[T](q: Quat[T]): bool = fin(q.x) and fin(q.y) and fin(q.z) and fin(q.w)

proc bodyFin[T](w: PhysicsWorld[T]; i: int): bool =
  let s = w.arena.sims[i]
  let st = w.arena.states[i]
  result = finV(s.pos) and finQ(s.rot) and finV(st.linVel) and finV(st.angVel) and finV(s.force) and finV(s.torque)

func boxI[T: SomeFloat](m, h: T): Mat3[T] =
  diagonalInertia(T(2) * m * h * h / T(3), T(2) * m * h * h / T(3), T(2) * m * h * h / T(3))

proc buildArt[T](): Articulation[T] =
  result = initArticulation[T](floatingBase = true, basePos = vec3(T(4), T(1.2), T(0)), baseRot = identityQuat[T]())
  var root = defaultArtLinkDef[T](-1'i32, ajFixed, T(2), boxI(T(2), T(0.15)))
  root.hasCollider = true
  root.shape = boxShape(vec3(T(0.15), T(0.15), T(0.15)))
  var prev = result.addLink(root)
  for i in 1 ..< 3:
    var d = defaultArtLinkDef[T](prev, ajRevolute, T(1), boxI(T(1), T(0.1)),
      xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.3), T(0))),
      axis = vec3(T(0), T(0), T(1)))
    d.hasCollider = true
    d.shape = boxShape(vec3(T(0.1), T(0.1), T(0.1)))
    prev = result.addLink(d)

proc sceneKind(c: string): string = c.split('.')[0]

const cases = [
  "rigid.control", "rigid.force", "rigid.torque", "rigid.impulse", "rigid.pos", "rigid.linVel",
  "rigid.angVel", "rigid.rot", "rigid.friction", "rigid.gravity", "rigid.contactHertz",
  "rigid.speculativeMargin", "rigid.dt", "rigid.create_mass", "rigid.create_pos", "rigid.create_radius",
  "rigid.sleeping_pos", "par.control", "par.force", "par.pos", "par.dt",
  "joint.control", "joint.restLength", "joint.anchor",
  "art.control", "art.fExt", "art.tau", "art.q",
  "gran.control", "gran.vel", "gran.constructor",
  "mpm.control", "mpm.vel", "mpm.pos",
  "euler.control", "euler.u", "euler.density"]

type Handle[T] = object
  w: PhysicsWorld[T]
  h: array[4, BodyHandle]

proc build[T](c: string; v: T): Handle[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 2
  cfg.enableSleeping = c == "rigid.sleeping_pos"
  result.w = initWorld[T](cfg)
  template w: untyped = result.w
  discard w.createStaticBox(vec3(T(30), T(0.5), T(30)), vec3(T(0), T(-0.5), T(0)))
  # dense 1: injected body; 2: touching neighbour; 3: far isolated body
  result.h[1] = w.createBoxBody(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(0), T(0.3), T(0)), mass = T(2))
  result.h[2] = w.createBoxBody(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(0.6), T(0.3), T(0)), mass = T(2))
  result.h[3] = w.createBoxBody(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(-20), T(0.3), T(20)), mass = T(2),
                                ccdEnabled = false)
  case c.sceneKind
  of "joint":
    discard w.addJoint(distanceJointDef[T](result.h[1], result.h[2], zeroVec3[T](), zeroVec3[T](), T(0.6)))
  of "art":
    discard w.addArticulation(buildArt[T]())
  of "gran":
    var gc = initGranularConfig[T]()
    gc.stiffnessScale = T(1e-4)
    var g = initGranularSystem[T](gc)
    let m = g.addGranularMaterial(initGranularMaterial(T(7e10), T(0.22), T(2500), T(0.6), T(0.4)))
    discard g.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
    for i in 0 ..< 4:
      discard g.addGrain(vec3(T(8) + T(0.019) * T(i), T(0.0099), T(0)), T(0.01), m)
    discard w.addGranularSystem(g)
  of "mpm":
    var mpm = initMlsMpmSystem[T](nx = 12'i32, ny = 12'i32, nz = 12'i32, h = T(0.05),
      origin = vec3(T(10), T(0), T(0)), gravity = vec3(T(0), T(-9.81), T(0)), maxSubsteps = 8'i32)
    let mi = mpm.addMpmMaterial(mpmElastic[T](T(2e4), T(0.3)))
    discard mpm.addMpmBox(vec3(T(10.2), T(0.1), T(0.2)), vec3(T(10.4), T(0.3), T(0.4)),
      zeroVec3[T](), T(1000), T(0.05), mi, snapCount = true)
    discard w.addMlsMpmSystem(mpm)
  of "euler":
    var ec = defaultEulerianConfig[T](8, 8, 8, T(0.2))
    ec.origin = vec3(T(10), T(0), T(0))
    ec.buoyAlpha = T(1)
    var f = initEulerianFluid[T](ec)
    f.addSmokeSphere(vec3(T(10.8), T(0.8), T(0.8)), T(0.4), T(1), T(1))
    discard w.addEulerianFluid(f)
  else: discard

proc nonlocalBad[T](w: PhysicsWorld[T]): seq[string] =
  for i in 0 ..< w.arena.len:
    if not w.bodyFin(i): result.add("body" & $i)
  for ai, a in w.articulations:
    var ok = finV(a.basePos) and finQ(a.baseRot) and finV(a.baseVel.ang) and finV(a.baseVel.lin)
    for x in a.q:
      if not fin(x): ok = false
    for x in a.dq:
      if not fin(x): ok = false
    if not ok: result.add("art" & $ai)
  for g in w.granularSystems:
    var ok = true
    for i in 0 ..< g.pos.len:
      if not (finV(g.pos[i]) and finV(g.vel[i])): ok = false
    if not ok: result.add("gran")
  for m in w.mpmSystems:
    var ok = true
    for p in m.core.particles:
      if not (fin(p.pos.x) and fin(p.pos.y) and fin(p.pos.z) and fin(p.vel.x) and fin(p.vel.y) and fin(p.vel.z)):
        ok = false
    if not ok: result.add("mpm")
  for f in w.eulerianFluids:
    var ok = true
    for arr in [f.u, f.v, f.w, f.p, f.density]:
      for x in arr:
        if not fin(x): ok = false
    if not ok: result.add("euler")

var prefix = ""

proc runCase[T](c, label: string; v: T) =
  var phase = "build"
  try:
    var sc = build[T](c, v)
    template w: untyped = sc.w
    let dt = T(1) / T(60)
    var pool: ForkJoinPool
    if c.sceneKind == "par": pool = initForkJoinPool(2)
    proc adv(w: var PhysicsWorld[T]; p: var ForkJoinPool; d: T; par: bool) =
      if par: w.stepParallel(d, p) else: w.step(d)
    let par = c.sceneKind == "par"
    phase = "warmup"
    let warm = if c == "rigid.sleeping_pos": 180 else: 10
    for _ in 0 ..< warm: adv(w, pool, dt, par)
    if c.endsWith(".control"):
      let bad = nonlocalBad(w)
      echo prefix, "|", c, "|control|", (if bad.len == 0: "FINITE" else: "NONFINITE"), "|-", "|control bad=", bad.join(",")
      c_exit(0)
    phase = "inject"
    var d = dt
    let h = sc.h[1]
    case c
    of "rigid.force", "par.force": w.applyForce(h, vec3(v, T(0), T(0)))
    of "rigid.torque": w.applyTorque(h, vec3(T(0), v, T(0)))
    of "rigid.impulse": w.applyImpulse(h, vec3(v, T(0), T(0)), vec3(T(0.1), T(0.4), T(0)))
    of "rigid.pos", "par.pos", "rigid.sleeping_pos": w.arena.sims[1].pos.x = v
    of "rigid.linVel": w.arena.states[1].linVel.x = v
    of "rigid.angVel": w.arena.states[1].angVel.y = v
    of "rigid.rot": w.arena.sims[1].rot.x = v
    of "rigid.friction": w.arena.sims[1].friction = v
    of "rigid.gravity": w.cfg.gravity.y = v
    of "rigid.contactHertz": w.cfg.contactHertz = v
    of "rigid.speculativeMargin": w.cfg.speculativeMargin = v
    of "rigid.dt", "par.dt": d = v
    of "rigid.create_mass":
      discard w.createBody(defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(-5), T(0.2), T(0)), mass = v))
    of "rigid.create_pos":
      discard w.createBody(defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(v, T(0.2), T(0)), mass = T(1)))
    of "rigid.create_radius":
      discard w.createBody(defaultBodyDef(sphereShape(v), btDynamic, vec3(T(-5), T(0.2), T(0)), mass = T(1)))
    of "joint.restLength": w.joints[0].def.restLength = v
    of "joint.anchor": w.joints[0].def.localAnchorA.x = v
    of "art.fExt": w.articulations[0].fExt[1].lin.x = v
    of "art.tau": w.articulations[0].tau[0] = v
    of "art.q": w.articulations[0].q[0] = v
    of "gran.vel": w.granularSystems[0].vel[0].x = v
    of "gran.constructor":
      discard w.granularSystems[0].addGrain(vec3(v, T(1), T(0)), T(0.01), 0)
    of "mpm.vel": w.mpmSystems[0].core.particles[0].vel.x = v
    of "mpm.pos": w.mpmSystems[0].core.particles[0].pos.x = v
    of "euler.u": w.eulerianFluids[0].u[200] = v
    of "euler.density": w.eulerianFluids[0].density[290] = v
    else: discard
    let before = worldStateHash(w)
    let beforeSave = saveWorldBytes(w, allowPartial = true).data
    var vs = initValidationState(npSkipReported)
    var reported = default(NumericalDiagnostic)
    var reportStep = 0
    var unchanged = false
    for k in 1 .. 5:
      phase = "step" & $k
      let dd = if k == 1: d else: dt
      if par: reported = guardedStepParallel(w, pool=pool, dt=dd, vs=vs)
      else: reported = guardedStep(w, vs, dd)
      if reported.fault != nfNone:
        reportStep = k
        if k == 1:
          unchanged = worldStateHash(w) == before and saveWorldBytes(w, allowPartial = true).data == beforeSave
        break
    if reported.fault != nfNone:
      echo prefix, "|", c, "|", label, "|REPORT|", $reported.phase, "|step=", reportStep,
        " diag=", describe(reported), " unchanged=", unchanged
      flushFile(stdout)
      c_exit(0)
    let after1 = worldStateHash(w)
    let bad = nonlocalBad(w)
    let sv = saveWorldBytes(w, allowPartial = true)
    let loaded = if sv.error == seOk: $loadWorldBytes[T](sv.data).error else: "n/a"
    echo prefix, "|", c, "|", label, "|", (if bad.len == 0: "FINITE" else: "NONFINITE"), "|-",
      "|bad=", bad.join(","), " step1_changed=", after1 != before,
      " p1=", w.arena.sims[1].pos.x, ",", w.arena.sims[1].pos.y,
      " save=", sv.error, " load=", loaded
  except Exception as e:
    let st = e.getStackTrace().strip().splitLines()
    var frames: seq[string]
    for line in st:
      let l = line.strip()
      if "/src/" in l or l.startsWith("src/"):
        let idx = l.find("/nim-physics/")
        frames.add(if idx >= 0: l[idx + 13 .. ^1] else: l)
    echo prefix, "|", c, "|", label, "|EXC|", $e.name, "|", phase, ": ", e.msg.multiReplace(("\n", " ")),
      " @ ", (if frames.len > 5: frames[^5 .. ^1] else: frames).join(" <- ")
  flushFile(stdout)
  c_exit(0)

proc bitFin[T: SomeFloat](x: T): bool {.inline.} =
  when T is float32:
    (cast[uint32](x) and 0x7F800000'u32) != 0x7F800000'u32
  else:
    (cast[uint64](x) and 0x7FF0000000000000'u64) != 0x7FF0000000000000'u64

proc scanRigid[T](w: PhysicsWorld[T]; classifyMode: static bool): bool =
  for i in 0 ..< w.arena.len:
    template ck(x: T) =
      when classifyMode:
        if not fin(x): return false
      else:
        if not bitFin(x): return false
    template b: untyped = w.arena.sims[i]
    template s: untyped = w.arena.states[i]
    ck(b.pos.x); ck(b.pos.y); ck(b.pos.z)
    ck(b.rot.x); ck(b.rot.y); ck(b.rot.z); ck(b.rot.w)
    ck(s.linVel.x); ck(s.linVel.y); ck(s.linVel.z)
    ck(s.angVel.x); ck(s.angVel.y); ck(s.angVel.z)
    ck(b.force.x); ck(b.force.y); ck(b.force.z)
    ck(b.torque.x); ck(b.torque.y); ck(b.torque.z)
  true

var sink: int

proc bench[T]() =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  var w = initWorld[T](cfg)
  for i in 0 ..< 1000:
    discard w.createBody(defaultBodyDef(sphereShape(T(0.2)), btDynamic,
      vec3(T(i mod 10), T((i div 10) mod 10), T(i div 100)), mass = T(1)))
  for _ in 0 ..< 3: w.step(T(1) / T(60))
  proc ms(t: MonoTime): float = float((getMonoTime() - t).inNanoseconds) / 1e6
  var stepT, clsT, bitT: seq[float]
  proc median(a: var seq[float]): float =
    for i in 1 ..< a.len:
      var j = i
      while j > 0 and a[j - 1] > a[j]:
        swap(a[j - 1], a[j]); dec j
    a[a.len div 2]
  for _ in 0 ..< 7:
    var t = getMonoTime()
    w.step(T(1) / T(60))
    stepT.add ms(t)
    t = getMonoTime()
    for _ in 0 ..< 20:
      if scanRigid[T](w, true): inc sink
    clsT.add ms(t) / 20
    t = getMonoTime()
    for _ in 0 ..< 20:
      if scanRigid[T](w, false): inc sink
    bitT.add ms(t) / 20
  echo prefix, "|bench|1000 spheres|median ms|step=", formatFloat(median(stepT), ffDecimal, 4),
    "|classify scan=", formatFloat(median(clsT), ffDecimal, 4),
    "|bit scan=", formatFloat(median(bitT), ffDecimal, 4), "|sink=", sink

  var mpm = initMlsMpmSystem[T](nx = 24'i32, ny = 24'i32, nz = 24'i32, h = T(0.05),
    origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)), maxSubsteps = 8'i32)
  let mi = mpm.addMpmMaterial(mpmElastic[T](T(2e4), T(0.3)))
  let n0 = mpm.addMpmBox(zeroVec3[T](), vec3(T(0.3), T(0.3), T(0.3)), zeroVec3[T](), T(1600), T(0.025), mi)
  echo prefix, "|mpm-count|default=", n0
  var m2 = initMlsMpmSystem[T](nx = 24'i32, ny = 24'i32, nz = 24'i32, h = T(0.05),
    origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)), maxSubsteps = 8'i32)
  let mi2 = m2.addMpmMaterial(mpmElastic[T](T(2e4), T(0.3)))
  let n1 = m2.addMpmBox(zeroVec3[T](), vec3(T(0.3), T(0.3), T(0.3)), zeroVec3[T](), T(1600), T(0.025), mi2, snapCount = true)
  echo prefix, "|mpm-count|snapCount=true=", n1

proc main() =
  prefix = when defined(f32): "f32" else: "f64"
  if paramCount() > 0 and paramStr(1) == "bench":
    bench[R]()
    return
  let huge32 = float64(3.402823466e38)
  var vals = @[("NaN", NaN), ("+Inf", Inf), ("-Inf", NegInf), ("1e20", 1e20), ("1e30", 1e30)]
  when defined(f32):
    vals.add ("max", huge32)
  else:
    vals.add ("max", 1.7976931348623157e308)
  let filter = if paramCount() > 0: paramStr(1) else: ""
  for c in cases:
    let n = if c.endsWith(".control"): 1 else: vals.len
    for k in 0 ..< n:
      flushFile(stdout)
      let pid = fork()
      if pid == 0:
        discard alarm(3)
        runCase[R](c, vals[k][0], R(vals[k][1]))
      var status: cint
      discard waitpid(pid, status, 0)
      if WIFSIGNALED(status):
        let sig = WTERMSIG(status)
        echo prefix, "|", c, "|", vals[k][0], "|", (if sig == SIGALRM: "TIMEOUT" else: "SIGNAL"), "|", sig, "|-"
        flushFile(stdout)
main()
