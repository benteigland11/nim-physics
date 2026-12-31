import std/[strformat, math]
import ../../../src/nim_physics

proc energy[T](w: PhysicsWorld[T]): float =
  for i in 0 ..< w.arena.sims.len:
    if w.arena.sims[i].kind != btDynamic: continue
    let st = w.arena.states[i]
    let m = 1.0 / float(st.invMass)
    let I = 1.0 / float(w.arena.sims[i].invInertiaBody.x)
    let v = st.linVel; let om = st.angVel
    result += 0.5*m*float(dot(v,v)) + 0.5*I*float(dot(om,om)) + m*9.81*float(w.arena.sims[i].pos.y)

# scenario: column of n spheres dropped from gap, optional side wall touching column, x velocity vx
proc run[T](n: int; e: float; ss: int; vx: float; wall: bool; gap: float): string =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = ss.int32
  var w = initWorld[T](cfg = cfg, initialBodyCap = 32)
  var g = defaultBodyDef[T](boxShape(vec3(T(10), T(0.5), T(10))), btStatic, pos = vec3(T(0), T(-0.5), T(0)))
  g.restitution = T(e)
  discard w.createBody(g)
  if wall:
    var wd = defaultBodyDef[T](boxShape(vec3(T(0.02), T(3.0), T(6.0))), btStatic, pos = vec3(T(0.07), T(3.0), T(0)))
    wd.restitution = T(e)
    discard w.createBody(wd)
  for k in 0 ..< n:
    var bd = defaultBodyDef[T](sphereShape(T(0.05)), btDynamic, pos = vec3(T(0), T(0.05 + k.float*(0.1+gap)), T(0)), mass = T(0.05))
    bd.linVel = vec3(T(vx), T(0), T(0))
    bd.restitution = T(e); bd.friction = T(0.1)
    discard w.createBody(bd)
  let e0 = energy(w)
  var emax = e0
  for s in 0 ..< 600:
    try: w.step(T(1.0/60.0))
    except CatchableError as ex: return &"FAIL@{s}"
    emax = max(emax, energy(w))
  &"E0={e0:.4f} Emax/E0={emax/e0:.3f} Eend/E0={energy(w)/e0:.3f}"

for wall in [false, true]:
  for n in [2, 3, 4]:
    for e in [0.0, 0.5, 0.9]:
      for ss in [1, 4, 8]:
        echo &"wall={wall} n={n} e={e} ss={ss} vx=0 gap=0.05 | f32 ", run[float32](n, e, ss, 0.0, wall, 0.05), " | f64 ", run[float64](n, e, ss, 0.0, wall, 0.05)
