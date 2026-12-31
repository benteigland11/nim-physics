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

proc dump[T](o: Opt; target: int; s0, s1: int) =
  var w = build[T](o)
  for s in 0 ..< s1:
    let pre = w.arena.sims[target].pos
    let vpre = w.arena.states[target].linVel
    w.step(T(1.0/60.0))
    if s >= s0:
      echo &"s{s} b{target} pre p={f3(pre)} v={f3(vpre)} -> p={f3(w.arena.sims[target].pos)} v={f3(w.arena.states[target].linVel)} toi={w.scratch.ccdBodyToi[target].float:.4f} clamped={w.scratch.ccdBodyClamped[target]} deltaPos={f3(w.arena.states[target].deltaPos)}"
      for h in w.scratch.ccdHits:
        if h.bodyA == target.int32 or h.bodyB == target.int32:
          echo &"   hit toi={h.toi.float:.5f} A={h.bodyA} B={h.bodyB} n={f3(h.normal)} pA={f3(h.pointA)} pB={f3(h.pointB)}"
      # contacts involving target
      for c in w.scratch.contacts:
        if c.bodyA == target.int32 or c.bodyB == target.int32:
          echo &"   contact A={c.bodyA} B={c.bodyB} n={f3(c.normal)} cnt={c.count} sep0={c.points[0].sep0.float:.5f}"
let base = Opt(ccd: true, nb: 16, speed: 10, rest: 0.9, wallHalf: 0.02, fric: 0.1, substeps: 4)
dump[float32](base, 12, 190, 206)
