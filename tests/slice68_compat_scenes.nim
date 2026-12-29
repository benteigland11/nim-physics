## Build Slice 68, gate S68-8 fixtures: Slice 66-style Eulerian scenes with no two-way registration.
## Uses only the Slice 66/67 API so the same file compiles against the Slice 67 tree, which produced
## the reference hashes in slice68_two_way_gates.nim (tools: tests/slice68_compat_gen.nim).
import std/math
import nim_physics

const compatNames* = ["smokeKinematicBox", "fallingSphereOneWay", "periodicTaylorGreen", "openViscousConfined",
                      "compoundOneWay"]

proc compatWorld[T: SomeFloat](gravity: Vec3[T]; substeps = 1): PhysicsWorld[T] =
  var wc = defaultSolverConfig[T]()
  wc.gravity = gravity
  wc.substeps = substeps
  initWorld[T](wc)

proc compatScene*[T: SomeFloat](name: string): PhysicsWorld[T] =
  case name
  of "smokeKinematicBox":
    var cfg = defaultEulerianConfig[T](16, 16, 16, T(1) / T(16))
    cfg.buoyAlpha = T(0.1); cfg.buoyBeta = T(1)
    result = compatWorld[T](vec3(T(0), T(-9.81), T(0)))
    var bd = defaultBodyDef[T](boxShape[T](vec3(T(0.1), T(0.1), T(0.1))), btKinematic, vec3(T(0.3), T(0.5), T(0.5)))
    bd.linVel = vec3(T(0.4), T(0), T(0))
    bd.angVel = vec3(T(0), T(0), T(1))
    discard result.createBody(bd)
    var f = initEulerianFluid(cfg)
    f.addSmokeSphere(vec3(T(0.5), T(0.25), T(0.5)), T(0.15), T(1), T(1))
    discard result.addEulerianFluid(f)
  of "fallingSphereOneWay":
    var cfg = defaultEulerianConfig[T](16, 16, 16, T(1) / T(16))
    cfg.applyGravity = true
    cfg.nu = T(1e-3)
    result = compatWorld[T](vec3(T(0), T(0), T(-9.81)), 2)
    discard result.createSphereBody(T(0.15), vec3(T(0.5), T(0.5), T(0.7)), mass = T(2))
    discard result.addEulerianFluid(initEulerianFluid(cfg))
  of "periodicTaylorGreen":
    var cfg = defaultEulerianConfig[T](16, 16, 16, T(2) * T(PI) / T(16))
    for s in 0 .. 5: cfg.boundary[s] = ebPeriodic
    cfg.advection = eaSemiLagrangian
    result = compatWorld[T](zeroVec3[T]())
    var f = initEulerianFluid(cfg)
    f.setVelocity(proc (x: Vec3[T]): Vec3[T] = vec3(sin(x.x) * cos(x.y), -cos(x.x) * sin(x.y), T(0.2) * sin(x.z)))
    discard result.addEulerianFluid(f)
  of "openViscousConfined":
    var cfg = defaultEulerianConfig[T](12, 16, 12, T(1) / T(12))
    cfg.boundary[3] = ebOpen
    cfg.viscosity = evExplicit
    cfg.nu = T(2e-3)
    cfg.vorticityEps = T(0.3)
    cfg.buoyBeta = T(2)
    cfg.wallVelocity[0] = vec3(T(0), T(0.5), T(0))
    result = compatWorld[T](vec3(T(0), T(-9.81), T(0)))
    var f = initEulerianFluid(cfg)
    f.setSolidBox(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(0.6), T(0.45), T(0.6)))
    f.setSolidBox(vec3(T(0), T(1.2), T(0)), vec3(T(0.2), T(1.4), T(1)), zeroVec3[T](), eckOpen)
    f.addSmokeSphere(vec3(T(0.5), T(0.15), T(0.5)), T(0.12), T(1), T(2))
    discard result.addEulerianFluid(f)
    discard result.createSphereBody(T(0.1), vec3(T(0.7), T(0.8), T(0.5)), mass = T(1))
  of "compoundOneWay":
    var cfg = defaultEulerianConfig[T](16, 16, 16, T(1) / T(16))
    result = compatWorld[T](vec3(T(0), T(0), T(-9.81)))
    let c = buildCompoundShape[T]([
      compoundChildInput(boxShape(vec3(T(0.08), T(0.08), T(0.08))), transform(identityQuat[T](), vec3(T(-0.1), T(0), T(0))), mass = T(1)),
      compoundChildInput(sphereShape(T(0.09)), transform(identityQuat[T](), vec3(T(0.12), T(0), T(0))), mass = T(1))])
    discard result.createCompoundBody(c, btDynamic, vec3(T(0.5), T(0.5), T(0.6)))
    discard result.addEulerianFluid(initEulerianFluid(cfg))
  else:
    raise newException(ValueError, "unknown compat scene " & name)

proc compatRun*[T: SomeFloat](name: string; par: bool; steps = 10): uint64 =
  var w = compatScene[T](name)
  var pool: ForkJoinPool
  if par: pool = initForkJoinPool(4)
  defer:
    if par: pool.shutdown()
  for _ in 0 ..< steps:
    if par: w.stepParallel(T(1) / T(60), pool) else: w.step(T(1) / T(60))
  worldStateHash(w)
