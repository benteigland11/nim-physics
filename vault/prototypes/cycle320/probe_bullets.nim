import std/[strformat, os, strutils, math]
import ../../../src/nim_physics

proc build[T](ccd: bool; nb: int; speed: float): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  result = initWorld[T](cfg = cfg, initialBodyCap = 32)
  result.reserveScratch(32, 128, 256)
  discard result.createStaticBox(vec3(T(10), T(0.5), T(10)), vec3(T(0), T(-0.5), T(0)))
  var wallR = defaultBodyDef[T](boxShape(vec3(T(0.02), T(3.0), T(6.0))), btStatic, pos = vec3(T(2.0), T(3.0), T(0)))
  wallR.restitution = T(0.9)
  discard result.createBody(wallR)
  var wallL = defaultBodyDef[T](boxShape(vec3(T(0.02), T(3.0), T(6.0))), btStatic, pos = vec3(T(-2.0), T(3.0), T(0)))
  wallL.restitution = T(0.9)
  discard result.createBody(wallL)
  let bulletShape = sphereShape(T(0.05))
  for k in 0 ..< nb:
    let z = T(k mod 4) * T(0.6) - T(0.9)
    let y = T(0.6) + T(k div 4) * T(0.5)
    let dir = if (k and 1) == 0: T(1) else: T(-1)
    var bd = defaultBodyDef[T](bulletShape, btDynamic, pos = vec3(T(0), y, z), mass = T(0.05))
    bd.linVel = vec3(dir * T(speed), T(0.5), T(0))
    bd.restitution = T(0.9)
    bd.friction = T(0.1)
    bd.ccdEnabled = ccd
    discard result.createBody(bd)

proc run[T](name: string; ccd: bool; nb: int; speed: float; verbose: bool) =
  var w = build[T](ccd, nb, speed)
  let dt = T(1.0/60.0)
  var maxV = 0.0
  for s in 0 ..< 400:
    var prev: seq[string]
    if verbose:
      for i in 3 ..< w.arena.sims.len:
        let b = w.arena.sims[i]
        let q = w.arena.states[i]
        prev.add &"{i}: p=({b.pos.x.float:.4f},{b.pos.y.float:.4f},{b.pos.z.float:.4f}) v=({q.linVel.x.float:.3f},{q.linVel.y.float:.3f},{q.linVel.z.float:.3f}) w=({q.angVel.x.float:.2f},{q.angVel.y.float:.2f},{q.angVel.z.float:.2f})"
    try:
      w.step(dt)
    except CatchableError as e:
      echo name, " FAIL step ", s, ": ", e.msg
      if verbose:
        for l in prev: echo "  pre ", l
      return
    for i in 3 ..< w.arena.sims.len:
      let v = w.arena.states[i].linVel
      maxV = max(maxV, sqrt(float(v.x*v.x+v.y*v.y+v.z*v.z)))
  echo name, " OK 400 steps, max|v|=", maxV

let mode = if paramCount() > 0: paramStr(1) else: "sweep"
if mode == "verbose":
  run[float32]("f32 ccd nb16 v60", true, 16, 60.0, true)
else:
  for ccd in [true, false]:
    for nb in [1, 2, 4, 16]:
      for sp in [10.0, 30.0, 60.0]:
        run[float32](&"f32 ccd={ccd} nb={nb} v={sp}", ccd, nb, sp, false)
        run[float64](&"f64 ccd={ccd} nb={nb} v={sp}", ccd, nb, sp, false)
