import std/[strformat, os, strutils, math]
import ../../../src/nim_physics

type Opt = object
  ccd: bool
  nb: int
  speed, rest, wallHalf, fric, groundRest: float
  substeps: int

proc build[T](o: Opt): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = o.substeps.int32
  result = initWorld[T](cfg = cfg, initialBodyCap = 32)
  result.reserveScratch(32, 128, 256)
  discard result.createStaticBox(vec3(T(10), T(0.5), T(10)), vec3(T(0), T(-0.5), T(0)))
  for sx in [1.0, -1.0]:
    var wd = defaultBodyDef[T](boxShape(vec3(T(o.wallHalf), T(3.0), T(6.0))), btStatic, pos = vec3(T(sx*(1.98+o.wallHalf)), T(3.0), T(0)))
    wd.restitution = T(o.rest)
    discard result.createBody(wd)
  let bulletShape = sphereShape(T(0.05))
  for k in 0 ..< o.nb:
    let z = T(k mod 4) * T(0.6) - T(0.9)
    let y = T(0.6) + T(k div 4) * T(0.5)
    let dir = if (k and 1) == 0: T(1) else: T(-1)
    var bd = defaultBodyDef[T](bulletShape, btDynamic, pos = vec3(T(0), y, z), mass = T(0.05))
    bd.linVel = vec3(dir * T(o.speed), T(0.5), T(0))
    bd.restitution = T(o.rest)
    bd.friction = T(o.fric)
    bd.ccdEnabled = o.ccd
    discard result.createBody(bd)

proc run[T](o: Opt): string =
  var w = build[T](o)
  let dt = T(1.0/60.0)
  var maxV = 0.0
  for s in 0 ..< 600:
    try:
      w.step(dt)
    except CatchableError as e:
      return &"FAIL@{s} {e.msg.split(' ')[^1]}"
    for i in 3 ..< w.arena.sims.len:
      let v = w.arena.states[i].linVel
      maxV = max(maxV, sqrt(float(v.x*v.x+v.y*v.y+v.z*v.z)))
  if maxV > 1.5 * o.speed + 5: return &"BLOWUP max|v|={maxV:.1f}"
  &"ok max|v|={maxV:.2f}"


proc bodyE[T](w: PhysicsWorld[T]; i: int): float =
  let st = w.arena.states[i]
  let m = 1.0 / float(st.invMass)
  let I = 1.0 / float(w.arena.sims[i].invInertiaBody.x)
  0.5*m*float(dot(st.linVel,st.linVel)) + 0.5*I*float(dot(st.angVel,st.angVel)) + m*9.81*float(w.arena.sims[i].pos.y)

proc fmt3[T](v: Vec3[T]): string = &"({v.x.float:.3f},{v.y.float:.3f},{v.z.float:.3f})"
proc spd[T](v: Vec3[T]): float = sqrt(float(dot(v,v)))
proc trace[T](o: Opt) =
  var w = build[T](o)
  var reported = 0
  for s in 0 ..< 600:
    var snap: seq[string]
    for i in 3 ..< w.arena.sims.len:
      snap.add &"b{i} p={fmt3(w.arena.sims[i].pos)} v={fmt3(w.arena.states[i].linVel)} w={fmt3(w.arena.states[i].angVel)}"
    try: w.step(T(1.0/60.0))
    except CatchableError: echo "FAIL@", s; return
    for i in 3 ..< w.arena.sims.len:
      if spd(w.arena.states[i].linVel) > 1.3*o.speed + 3 and reported < 2:
        inc reported
        echo &"step {s}: body {i} speed {spd(w.arena.states[i].linVel):.2f}"
        let pi = w.arena.sims[i].pos
        for j in 3 ..< w.arena.sims.len:
          let d = w.arena.sims[j].pos - pi
          if spd(d) < 0.3:
            echo "  pre ", snap[j-3], "\n   post v=", fmt3(w.arena.states[j].linVel), " w=", fmt3(w.arena.states[j].angVel), " p=", fmt3(w.arena.sims[j].pos)
        break
let base = Opt(ccd: false, nb: 16, speed: 10, rest: 0.9, wallHalf: 0.02, fric: 0.1, substeps: 4)
trace[float32](base)
var o2 = base; o2.fric = 0.0
echo "--- f64 fric=0"
trace[float64](o2)
