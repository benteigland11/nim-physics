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

proc totE[T](w: PhysicsWorld[T]): float =
  for i in 3 ..< w.arena.sims.len:
    let st = w.arena.states[i]
    let m = 1.0 / float(st.invMass)
    let I = 1.0 / float(w.arena.sims[i].invInertiaBody.x)
    result += 0.5*m*float(dot(st.linVel,st.linVel)) + 0.5*I*float(dot(st.angVel,st.angVel)) + m*9.81*float(w.arena.sims[i].pos.y)
proc run[T](o: Opt): string =
  var w = build[T](o)
  let dt = T(1.0/60.0)
  var maxV = 0.0
  let e0 = totE(w)
  var emax = e0
  for s in 0 ..< 600:
    try:
      w.step(dt)
    except CatchableError as e:
      return &"FAIL@{s} {e.msg.split(' ')[^1]}"
    for i in 3 ..< w.arena.sims.len:
      let v = w.arena.states[i].linVel
      maxV = max(maxV, sqrt(float(v.x*v.x+v.y*v.y+v.z*v.z)))
    emax = max(emax, totE(w))
  &"Emax/E0={emax/e0:.3f}"

let base = Opt(ccd: false, nb: 16, speed: 10, rest: 0.9, wallHalf: 0.02, fric: 0.1, substeps: 4)
proc both(label: string; o: Opt) =
  echo label, " | f32 ", run[float32](o), " | f64 ", run[float64](o)
both("base(nb16 v10 noccd e.9 wall.02 mu.1 ss4)", base)
for e in [0.0, 0.3, 0.6, 0.9]:
  var o = base; o.rest = e; both(&"rest={e}", o)
for wh in [0.02, 0.1, 0.5]:
  var o = base; o.wallHalf = wh; both(&"wallHalf={wh}", o)
for mu in [0.0, 0.1, 0.5]:
  var o = base; o.fric = mu; both(&"fric={mu}", o)
for sp in [10.0, 30.0, 60.0]:
  for ccd in [false, true]:
    var o = base; o.speed = sp; o.ccd = ccd; both(&"speed={sp} ccd={ccd}", o)
for ss in [1, 4, 8, 16]:
  var o = base; o.substeps = ss; both(&"substeps={ss}", o)
for nb in [5, 6, 8, 12]:
  var o = base; o.nb = nb; both(&"nb={nb}", o)
