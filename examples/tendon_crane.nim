## Deterministic winch crane: lift a crate over a cylindrical guide,
## lower it onto the floor, let it rest, and lift it again.
import std/[math, strformat]
import nim_physics

type
  CraneReport* = object
    failures*: seq[string]
    suspendedHeight*, liftedHeight*, floorHeight*, finalHeight*: float
    maxFloorTension*, maxFloorSpeed*, maxPenetration*: float
    winchWork*: float

proc runCrane*[T: SomeFloat](law = tlHard; verbose = false): CraneReport =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  cfg.velocityIterations = 2
  cfg.enableWarmStarting = true
  cfg.enableRelaxation = true
  cfg.enableSleeping = false
  var w = initWorld[T](cfg)
  let radius = T(0.25)
  discard w.createStaticBox(vec3(T(5), T(0.5), T(5)), vec3(T(0), T(-0.5), T(0)))
  let crate = w.createSphereBody(radius, vec3(T(0.5), T(0.8), T(0)), T(2))
  let guideAnchor = w.createSphereBody(T(0.1), w.bodyPos(crate), T(1), btStatic,
    collisionLayer = 0'u32, collisionMask = 0'u32)
  discard w.addJoint(prismaticJointDef(guideAnchor, crate, zeroVec3[T](), zeroVec3[T](),
    vec3(T(0), T(1), T(0))))

  var d = defaultTendonDef[T]()
  d.branches = @[tendonBranch([
    tendonPoint(tendonWorldSite(vec3(T(-0.5), T(2), T(0)))),
    withTendonSide(tendonWorldCylinder(vec3(T(0), T(3), T(0)), vec3(T(0), T(0), T(1)), T(0.5)),
      tendonWorldSite(vec3(T(0), T(4), T(0)))),
    tendonPoint(tendonSite(crate, zeroVec3[T]()))])]
  d.law = law
  d.restLength = T(1.0 + 0.5 * PI + (3.0 - 0.8))
  if law == tlHard:
    d.stiffness = T(0)
    d.damping = T(0)
  else:
    d.stiffness = T(1000)
    d.damping = T(100)
  d.maxLength = d.restLength
  d.drive = tdWinch
  d.winchMaxRate = T(1)
  let t = w.addTendon(d)
  let initialRest = d.restLength
  let liftedRest = initialRest - T(0.4)
  var result0: CraneReport

  proc phase(name: string; frames: int; onFloor = false) =
    for frame in 1 .. frames:
      w.step(T(1) / T(60))
      let info = w.tendonInfo(t)
      let p = w.bodyPos(crate)
      let vel = w.bodyLinVel(crate)
      for value in [float(p.x), float(p.y), float(p.z), float(vel.x), float(vel.y), float(vel.z),
                    float(info.length), float(info.tension), float(info.restLength)]:
        if classify(value) in {fcNan, fcInf, fcNegInf}:
          result0.failures.add(name & ": non-finite state")
          return
      if onFloor:
        result0.maxPenetration = max(result0.maxPenetration, float(radius - p.y))
        if frame > frames - 60:
          result0.maxFloorTension = max(result0.maxFloorTension, abs(float(info.tension)))
          result0.maxFloorSpeed = max(result0.maxFloorSpeed, float(length(vel)))
          if info.tension != T(0):
            result0.failures.add(&"{name}: tension {info.tension} at frame {frame}")
    if verbose:
      let info = w.tendonInfo(t)
      echo &"{law} {name}: height={float(w.bodyPos(crate).y):.5f} m, rest={float(info.restLength):.5f} m, tension={float(info.tension):.5f} N"

  phase("suspend", 120)
  result0.suspendedHeight = float(w.bodyPos(crate).y)
  if not w.setTendonWinchTarget(t, liftedRest): result0.failures.add("lift command rejected")
  phase("lift", 150)
  result0.liftedHeight = float(w.bodyPos(crate).y)
  if not w.setTendonWinchTarget(t, liftedRest + T(1.25)): result0.failures.add("lower command rejected")
  phase("lower", 150)
  phase("rest", 120, true)
  result0.floorHeight = float(w.bodyPos(crate).y)
  if not w.setTendonWinchTarget(t, liftedRest): result0.failures.add("re-lift command rejected")
  phase("lift again", 240)
  result0.finalHeight = float(w.bodyPos(crate).y)
  result0.winchWork = float(w.tendonInfo(t).winchWork)

  let positionTol = when T is float32: 0.005 else: 0.002
  let speedTol = when T is float32: 0.02 else: 0.01
  if abs(result0.liftedHeight - result0.suspendedHeight - 0.4) > positionTol:
    result0.failures.add("initial lift did not raise crate by 0.4 m")
  if result0.maxFloorSpeed > speedTol:
    result0.failures.add(&"crate speed on floor {result0.maxFloorSpeed}")
  if result0.maxPenetration > positionTol:
    result0.failures.add(&"floor penetration {result0.maxPenetration}")
  if abs(result0.floorHeight - 0.25) > positionTol:
    result0.failures.add(&"crate did not rest on floor: {result0.floorHeight}")
  if abs(result0.finalHeight - result0.liftedHeight) > positionTol:
    result0.failures.add(&"re-lift height differs by {result0.finalHeight - result0.liftedHeight}")
  if not w.tendonInfo(t).wraps[0].wrapped:
    result0.failures.add("crate tendon left the cylindrical guide")
  result = result0

when isMainModule:
  var failed = false
  for law in [tlHard, tlElastic]:
    let r = runCrane[float64](law, true)
    let r32 = runCrane[float32](law, false)
    for f in r.failures:
      failed = true
      stderr.writeLine("f64 failure: ", f)
    for f in r32.failures:
      failed = true
      stderr.writeLine("f32 failure: ", f)
  if failed: quit(1)
  echo "Crane completed successfully."
