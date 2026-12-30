## Runnable Demo (Slice 72): variable-mass rocket hop.
##
## A compound lander (body + four legs) with two sloshing propellant tanks feeding two gimballed
## engines: lift-off, feed-forward hover, a thrust-vector step, cutoff and touchdown on its legs.
## Prints the vehicle mass, the centre-of-mass shift as propellant drains, and the slosh bob offset.

import std/[math, strformat]
import nim_physics

type T = float64

proc main() =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(0.0, -9.80665, 0.0)
  cfg.substeps = 4
  var w = initWorld[T](cfg)
  discard w.createStaticBox(vec3(30.0, 0.5, 30.0), vec3(0.0, -0.5, 0.0))

  var kids = @[compoundChildInput(boxShape(vec3(0.35, 0.45, 0.6)), mass = 4.0)]
  for sx in [-1.0, 1.0]:
    for sz in [-1.0, 1.0]:
      kids.add compoundChildInput(boxShape(vec3(0.05, 0.2, 0.05)),
        transform(identityQuat[T](), vec3(0.3 * sx, -0.6, 0.5 * sz)), mass = 0.1)
  let body = w.createCompoundBody(buildCompoundShape[T](kids), btDynamic, vec3(0.0, 0.83, 0.0))

  proc tankAt(z: T): VmTankDesc[T] =
    VmTankDesc[T](centerBody: vec3(0.0, 0.1, z), axis: 1, axisSign: 1.0, radius: 0.15, height: 0.5,
                  density: 900.0, propMass: 25.0, slosh: true, kinViscosity: 1e-3)
  proc engineAt(tank: int; z: T): VmEngineDesc[T] =
    VmEngineDesc[T](tank: tank, nozzleBody: vec3(0.0, -0.5, z), axisBody: vec3(0.0, 1.0, 0.0),
                    mdotMax: 2.0, exhaustVel: 600.0, gimbalMax: 0.1, gimbalRateMax: 1.0)
  let a = w.addVariableMass(body, 40.0, zeroVec3[T](), vec3(4.0, 3.0, 2.0),
                            [tankAt(0.25), tankAt(-0.25)], [engineAt(0, 0.25), engineAt(1, -0.25)])
  doAssert a.err == vmOk, $a.err
  let h = a.handle
  let dt = 1.0 / 240.0

  proc report(phase: string; t: float) =
    let p = w.bodyPos(body)
    let sh = w.comShiftBody(h)
    let bob = w.sloshInfo(h, 0).bobRelBody
    echo &"t={t:5.2f} s  {phase:<8} y={p.y:6.3f} m  x={p.x:6.3f} z={p.z:6.3f} m  mass={w.vehicleMass(h):6.2f} kg  " &
         &"CoM shift y={sh.y * 1000:7.3f} mm  slosh bob lateral={hypot(bob.x, bob.z) * 1000:6.2f} mm"

  var t = 0.0
  proc run(phase: string; seconds: float) =
    let n = int(seconds / dt)
    for s in 0 ..< n:
      w.step(dt)
      t += dt
      if s mod 120 == 0: report(phase, t)

  for e in 0 .. 1: doAssert w.setEngineThrottle(h, e, 0.42) == vmOk
  run("liftoff", 1.0)
  # setEngineHover is per engine: each of the two engines carries half the weight.
  for e in 0 .. 1: doAssert w.setEngineHover(h, e, 9.80665 / 2.0) == vmOk
  run("hover", 1.5)
  # Thrust-vector doublet: tilt the nozzles one way, then back, then centre them.
  for e in 0 .. 1: doAssert w.setEngineGimbal(h, e, 0.0, 0.02) == vmOk
  run("tvc+", 0.25)
  for e in 0 .. 1: doAssert w.setEngineGimbal(h, e, 0.0, -0.02) == vmOk
  run("tvc-", 0.25)
  for e in 0 .. 1: doAssert w.setEngineGimbal(h, e, 0.0, 0.0) == vmOk
  # Descend: feed-forward thrust at 90 % of the weight, then cut off once on the legs.
  for e in 0 .. 1: doAssert w.setEngineHover(h, e, 0.9 * 9.80665 / 2.0) == vmOk
  run("descend", 3.0)
  for e in 0 .. 1: doAssert w.setEngineThrottle(h, e, 0.0) == vmOk
  run("cutoff", 2.0)
  report("final", t)
  echo &"propellant left: tank0={w.propellantMass(h, 0):.2f} kg tank1={w.propellantMass(h, 1):.2f} kg"
  let v = w.arena.getState(body).linVel
  doAssert w.vehicleMass(h) < 94.4, "propellant must have burned"
  echo &"final |v|={sqrt(v.x*v.x + v.y*v.y + v.z*v.z):.2e} m/s"

main()
