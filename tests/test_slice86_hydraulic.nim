## Slice 86: hydraulic cylinders through the real step() API (serial and island-parallel).
import std/[math, strformat]
import nim_physics
from cg/universal_fluid_power_nim/src/fluid_power_lib as fp import nil

var failures86: seq[string]
var checks86 = 0
proc expect(c: bool; msg: string) =
  inc checks86
  if not c: failures86.add msg

include ./slice86_naya
include ./slice86_dynamics
include ./slice86_snapshot

type Sled[T] = object
  w: PhysicsWorld[T]
  bodies: seq[BodyHandle]
  cyl: seq[HydraulicHandle]

const mass = 2000.0
const load = 50e3

func cylDef[T](b: BodyHandle; x0: float; theta: float): HydraulicCylinderDef[T] =
  HydraulicCylinderDef[T](bodyA: InvalidBodyHandle, bodyB: b, anchorA: vec3(T(0), T(0), T(0)),
    anchorB: zeroVec3[T](), boreArea: T(0.0126), rodSideArea: T(0.0069), closedLength: T(1), stroke: T(1),
    deadVolumeA: T(2e-4), deadVolumeB: T(2e-4), bulkModulus: T(1.2e9), viscousFriction: T(2e4), theta: T(theta),
    initialPressureA: T((load + 2e6 * 0.0069) / 0.0126), initialPressureB: T(2e6))

proc makeSleds[T](n: int; theta: float; zSpacing = 5.0): Sled[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 4
  cfg.velocityIterations = 2
  cfg.enableSleeping = false
  result.w = initWorld[T](cfg)
  var valve = defaultValve[T](T(1.2e-4))
  valve.transitionPressure = T(1)
  let supply = defaultSupply[T](T(20e6))
  for k in 0 ..< n:
    let z = T(float(k) * zSpacing)
    let b = result.w.createSphereBody(T(0.2), vec3(T(1.05), T(0), z), T(mass), btDynamic, identityQuat[T](),
      collisionLayer = 0'u32, collisionMask = 0'u32)
    var d = cylDef[T](b, 0.05, theta)
    d.anchorA = vec3(T(0), T(0), z)
    result.bodies.add b
    result.cyl.add result.w.addHydraulicCylinder(d, valve, supply)

proc advance[T](s: var Sled[T]; dt: T; pool: ptr ForkJoinPool; cmd: proc(t: float): float; t: float) =
  for k in 0 ..< s.cyl.len:
    discard s.w.setValveCommand(s.cyl[k], T(cmd(t)))
    s.w.applyForce(s.bodies[k], vec3(T(-load), T(0), T(0)))
  if pool == nil: s.w.step(dt)
  else: s.w.stepParallel(dt, pool[])

proc run[T](label: string; pool: ptr ForkJoinPool) =
  let dt = T(1) / T(60)
  # S86-2 steady extension speed vs closed form (theta 0.6 at 60 Hz x 4 substeps)
  block:
    var s = makeSleds[T](2, 0.6)
    let vcf = fp.steadyExtensionSpeed(0.67, 1.2e-4, 850.0, 20e6, 0.2e6, 0.0126, 0.0069, 2e4, load)
    for i in 0 ..< 36: s.advance(dt, pool, proc(t: float): float = 1.0, float(i) * float(dt))
    for k in 0 ..< 2:
      let st = s.w.hydraulicState(s.cyl[k])
      let rel = abs(float(st.extensionRate) - vcf) / vcf
      let bodyV = float(s.w.bodyLinVel(s.bodies[k]).x)
      echo &"[{label}] steady speed sled {k}: rate={float(st.extensionRate):.9f} body={bodyV:.9f} closed={vcf:.9f} rel={rel:.3e}"
      expect(rel < (when T is float32: 1e-4 else: 1e-6), &"{label} steady speed rel {rel}")
  # S86-4 fluid-side ledger closure over a valve profile
  block:
    for theta in [0.5, 0.6, 1.0]:
      var s = makeSleds[T](2, theta)
      let L0 = s.w.hydraulicLedger(s.cyl[0])
      let x0 = float(s.w.bodyPos(s.bodies[0]).x)
      for i in 0 ..< 300:
        let t = float(i) / 60.0
        s.advance(dt, pool, proc(t: float): float =
          (if t < 0.5: 0.0 elif t < 2.0: 0.3 elif t < 2.2: -0.3 elif t < 4.0: 0.0 else: -0.15), t)
      let L = s.w.hydraulicLedger(s.cyl[0])
      let fluid = float(L.pumpWork - L.throttleLoss - L.mechanicalWork - L.compression - L.floorLoss - (L.fluidStorage - L0.fluidStorage))
      let v = float(s.w.bodyLinVel(s.bodies[0]).x)
      let dx = float(s.w.bodyPos(s.bodies[0]).x) - x0
      let mech = float(L.mechanicalWork - L.sealLoss) - load * dx - 0.5 * mass * v * v
      let sup = float(L.pumpWork)
      echo &"[{label}] ledger theta={theta}: fluid={fluid / sup:.3e} mech={mech / sup:.3e} pump={sup:.6g} J"
      expect(abs(fluid) / sup < (when T is float32: 1e-4 else: 1e-12), &"{label} fluid ledger theta {theta}: {fluid / sup}")
      # mechanical side: theta = 0.5 only the symplectic load-work booking (<= 1e-3); theta > 0.5 dissipates
      if theta == 0.5: expect(abs(mech) / sup < 1e-3, &"{label} mech ledger theta 0.5: {mech / sup}")
      else: expect(mech / sup > 1e-3, &"{label} theta {theta} should dissipate: {mech / sup}")

var pool = initForkJoinPool(4)
run[float64]("f64 serial", nil)
run[float64]("f64 parallel", addr pool)
run[float32]("f32 serial", nil)
run[float32]("f32 parallel", addr pool)
let nayaRef = nayaReference()
testNaya[float64]("f64 serial", nil, nayaRef)
testNaya[float64]("f64 parallel", addr pool, nayaRef)
testNaya[float32]("f32 serial", nil, nayaRef)
testNaya[float32]("f32 parallel", addr pool, nayaRef)

let cavRef = cavReference()
template dynamicTests(T: typedesc; label: string; pl: ptr ForkJoinPool) =
  testFrequency[T](label, pl)
  testCavitation[T](label, pl, cavRef)
  testRelief[T](label, pl)
  testEndStops[T](label, pl)

dynamicTests(float64, "f64 serial", nil)
dynamicTests(float64, "f64 parallel", addr pool)
dynamicTests(float32, "f32 serial", nil)
dynamicTests(float32, "f32 parallel", addr pool)

testDeterminism[float64]("f64")
testDeterminism[float32]("f32")

if failures86.len > 0:
  for f in failures86: echo "FAIL: ", f
  quit(1)
echo &"slice86 hydraulic: {checks86} checks OK"
