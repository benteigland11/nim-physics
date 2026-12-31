import std/[strformat, math]
import ../../../src/nim_physics

type Opt = object
  ccd: bool
  nb: int
  speed, rest, wallHalf, fric: float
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

proc bodyE[T](w: PhysicsWorld[T]; i: int): float =
  let st = w.arena.states[i]
  let m = 1.0 / float(st.invMass)
  let I = 1.0 / float(w.arena.sims[i].invInertiaBody.x)
  0.5*m*float(dot(st.linVel,st.linVel)) + 0.5*I*float(dot(st.angVel,st.angVel)) + m*9.81*float(w.arena.sims[i].pos.y)
proc f3[T](v: Vec3[T]): string = &"({v.x.float:.4f},{v.y.float:.4f},{v.z.float:.4f})"

proc trace[T](o: Opt) =
  var w = build[T](o)
  let n = w.arena.sims.len
  var Ep = newSeq[float](n)
  var E0 = 0.0
  for i in 3 ..< n: Ep[i] = bodyE(w, i); E0 += Ep[i]
  var rep = 0
  for s in 0 ..< 600:
    var snap = newSeq[string](n)
    for i in 3 ..< n: snap[i] = &"p={f3(w.arena.sims[i].pos)} v={f3(w.arena.states[i].linVel)} w={f3(w.arena.states[i].angVel)}"
    w.step(T(1.0/60.0))
    var dEt = 0.0
    var dE = newSeq[float](n)
    for i in 3 ..< n:
      dE[i] = bodyE(w, i) - Ep[i]; dEt += dE[i]
    var Et = 0.0
    for i in 3 ..< n: Et += bodyE(w, i)
    if s mod 25 == 0 or dEt > 0.002*E0:
      var big = 3
      for i in 3 ..< n:
        if dE[i] > dE[big]: big = i
      echo &"  s{s} E/E0={Et/E0:.4f} dEt={dEt:.5f} top b{big} dE={dE[big]:.4f} p={f3(w.arena.sims[big].pos)} v={f3(w.arena.states[big].linVel)}"
    if false:
      inc rep
      echo &"step {s}: net dE={dEt:.4f} (E0={E0:.3f})"
      for i in 3 ..< n:
        if abs(dE[i]) > 0.05:
          echo &"  b{i} dE={dE[i]:.4f} pre ", snap[i], "\n        post p=", f3(w.arena.sims[i].pos), " v=", f3(w.arena.states[i].linVel), " w=", f3(w.arena.states[i].angVel)
    for i in 3 ..< n: Ep[i] = bodyE(w, i)

let base = Opt(ccd: true, nb: 16, speed: 10, rest: 0.9, wallHalf: 0.02, fric: 0.1, substeps: 4)
echo "=== f32 v10 ccd"
trace[float32](base)
var o = base; o.speed = 30
echo "=== f64 v30 ccd"
trace[float64](o)
