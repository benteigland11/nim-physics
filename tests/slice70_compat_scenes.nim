## Slice 70 compatibility fixtures: Slice 68 two-way scenes, generated from baseline cc3c6f1.
import std/math
import nim_physics

const twoWayCompatNames* = ["twoWayClosed", "twoWayPeriodicKinematic"]

proc twoWayCompatScene*[T: SomeFloat](name: string): PhysicsWorld[T] =
  var wc = defaultSolverConfig[T]()
  wc.gravity = vec3(T(0), T(0), T(-9.81))
  wc.substeps = 1
  var sc = defaultSleepConfig[T]()
  sc.timeBeforeSleep = T(1e9)
  result = initWorld[T](wc, sc)
  var ec = defaultEulerianConfig[T](10, 8, 10, T(0.1))
  ec.fluidDensity = T(1000)
  if name == "twoWayPeriodicKinematic":
    ec.boundary[2] = ebPeriodic
    ec.boundary[3] = ebPeriodic
  let fh = result.addEulerianFluid(initEulerianFluid[T](ec))
  var bd = defaultBodyDef[T](boxShape[T](vec3(T(0.15), T(0.15), T(0.15))), btDynamic, vec3(T(0.4), T(0.4), T(0.5)))
  bd.mass = T(27)
  bd.linVel = vec3(T(0.2), T(0), T(0.1))
  let b = result.createBody(bd)
  result.setEulerianTwoWay(fh, b)
  let s = result.createSphereBody(T(0.12), vec3(T(0.75), T(0.4), T(0.3)), mass = T(5))
  if name == "twoWayClosed":
    result.setEulerianTwoWay(fh, s)
  else:
    var kd = defaultBodyDef[T](sphereShape[T](T(0.1)), btKinematic, vec3(T(0.2), T(0.4), T(0.8)))
    kd.linVel = vec3(T(0.1), T(0), T(0))
    discard result.createBody(kd)
