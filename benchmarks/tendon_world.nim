## Slice 74 benchmark scene: 100 dynamic wrapped tendons.
import nim_physics

proc buildTendonWorld*[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 4
  cfg.velocityIterations = 2
  cfg.enableWarmStarting = true
  cfg.enableRelaxation = true
  cfg.enableSleeping = false
  result = initWorld[T](cfg = cfg, initialBodyCap = 320)
  proc body(w: var PhysicsWorld[T]; p: Vec3[T]; mass: T): BodyHandle =
    w.createSphereBody(T(0.2), p, mass, btDynamic, collisionLayer = 0'u32, collisionMask = 0'u32)
  for i in 0 ..< 100:
    let z = T(float(i) * 4.0)
    let a = result.body(vec3(T(-1), T(0.3), z), T(2))
    let o = result.body(vec3(T(0), T(0), z), T(5))
    let b = result.body(vec3(T(1), T(0.3), z), T(1.5))
    let obstacle = if i mod 2 == 0:
        tendonSphere(o, zeroVec3[T](), T(0.5))
      else:
        tendonCylinder(o, zeroVec3[T](), vec3(T(0), T(0), T(1)), T(0.5))
    var d = defaultTendonDef[T]()
    d.branches = @[tendonBranch([tendonPoint(tendonSite(a, zeroVec3[T]())), obstacle,
                                tendonPoint(tendonSite(b, zeroVec3[T]()))])]
    d.restLength = T(2.040990237)
    d.maxLength = d.restLength
    if i mod 4 >= 2:
      d.law = tlHard
      d.stiffness = T(0)
      discard result.setBodyLinVel(a, vec3(T(-0.1), T(0), T(0)))
      discard result.setBodyLinVel(b, vec3(T(0.1), T(0), T(0)))
    else:
      d.law = tlElastic
      d.stiffness = T(50)
      d.damping = T(1)
      d.restLength = T(1.95)
      d.maxLength = d.restLength
    if i mod 10 == 0:
      d.drive = tdWinch
      d.winchMaxRate = T(0.01)
    let t = result.addTendon(d)
    if i mod 10 == 0:
      discard result.setTendonWinch(t, T(-0.01))
