## Cycle 229 (Slice 58 Slot 1) probe (b): where must propeller/rudder loads enter the world?
## Ephemeral prototype, not part of src. Run:
##   nim c -r -d:release --hints:off --path:src vault/prototypes/cycle229_propulsion_coupling_probe.nim
## Scene: neutrally buoyant submerged sphere (r = 0.5 m, rho = 1025), calm water, no drag, no damping.
## Horizontal thrust F = 1000 N along +x for 1 s (dt = 1/60), substeps 1/2/4/8, step() and stepParallel().
import std/[strformat, math]
import nim_physics

type Mode = enum
  mNone          ## no thrust (baseline: buoyancy/gravity residual)
  mForceOnce     ## applyForce(F) once before each step -> accumulator persists over all substeps
  mImpulseOnce   ## applyImpulse(F*dt) once before each step (aero-style velocity impulse, lumped)
  mForceEachStepTwice ## applyForce(F) twice per step without clearing (demonstrates accumulation)

proc run[T: SomeFloat](mode: Mode; addedMass: bool; substeps: int; parallel: bool; torque: bool): tuple[vx, wy, y: T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = substeps
  cfg.enableSleeping = false
  var w = initWorld[T](cfg = cfg)
  w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(100))
  let r = T(0.5)
  let vol = T(4.0 / 3.0 * PI) * r * r * r
  let massNeut = T(1025) * vol
  var bd = defaultBodyDef[T](sphereShape(r), btDynamic, pos = vec3(T(0), T(-3.0), T(0)), mass = massNeut)
  bd.linDamping = T(0)
  bd.angDamping = T(0)
  let sph = w.createBody(bd)
  discard w.marineSystem.attachMarineBody(
    sph, hullPartFromShape(sphereShape(r)),
    addedMass = sphereAddedMass[T](T(1025), r),
    hasAddedMass = addedMass,
    useKirchhoffCoriolis = true
  )
  var pool = initForkJoinPool(4)
  let dt = T(1.0 / 60.0)
  let F = T(1000)
  let tau = T(200)
  for _ in 0 ..< 60:
    case mode
    of mNone: discard
    of mForceOnce:
      if torque: w.applyTorque(sph, vec3(T(0), tau, T(0))) else: w.applyForce(sph, vec3(F, T(0), T(0)))
    of mImpulseOnce:
      if torque: discard else: w.applyImpulse(sph, vec3(F * dt, T(0), T(0)))
    of mForceEachStepTwice:
      w.applyForce(sph, vec3(F, T(0), T(0)))
      w.applyForce(sph, vec3(F, T(0), T(0)))
    if parallel: w.stepParallel(dt, pool) else: w.step(dt)
  (w.bodyLinVel(sph).x, w.bodyAngVel(sph).y, w.bodyPos(sph).y)

proc report[T: SomeFloat](label: string) =
  let r = T(0.5)
  let vol = T(4.0 / 3.0 * PI) * r * r * r
  let m = T(1025) * vol
  let a = T(0.5) * m
  echo &"== {label}: m = {float(m):.3f} kg, A_surge = {float(a):.3f} kg, (m+A)/m = {float((m+a)/m):.4f}"
  echo &"   expected vx after 1 s: no added mass F/m = {float(T(1000)/m):.6f}; added mass F/(m+A) = {float(T(1000)/(m+a)):.6f}; impulse bypass with added mass F/m = {float(T(1000)/m):.6f}"
  for added in [false, true]:
    for ss in [1, 2, 4, 8]:
      for par in [false, true]:
        let b = run[T](mNone, added, ss, par, false)
        let f = run[T](mForceOnce, added, ss, par, false)
        let i = run[T](mImpulseOnce, added, ss, par, false)
        let d = run[T](mForceEachStepTwice, added, ss, par, false)
        echo &"   addedMass={added} substeps={ss} parallel={par}: base={float(b.vx):.6e} force={float(f.vx - b.vx):.6f} impulse={float(i.vx - b.vx):.6f} ratio_impulse/force={float((i.vx-b.vx)/(f.vx-b.vx)):.5f} doubleForce={float(d.vx-b.vx):.6f} y={float(f.y):.4f}"
  # torque about y (sphere has zero rotational added mass): tau = 200 N m
  let I = T(0.4) * m * r * r
  echo &"   torque test: I_yy = {float(I):.4f}, expected wy = tau/I = {float(T(200)/I):.6f}"
  for added in [false, true]:
    let b = run[T](mNone, added, 4, false, true)
    let f = run[T](mForceOnce, added, 4, false, true)
    echo &"   addedMass={added} substeps=4 torque-accumulator wy={float(f.wy - b.wy):.6f}"

report[float64]("f64")
report[float32]("f32")

# ---- Box barge (floating, calm water, no Morison drag, no damping): surge force and yaw torque ----
proc runBox[T: SomeFloat](kind: int; addedMass: bool; substeps: int; parallel: bool): tuple[vx, wy: T] =
  ## kind: 0 none, 1 force/torque accumulator once per step, 2 impulse once per step
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = substeps
  cfg.enableSleeping = false
  var w = initWorld[T](cfg = cfg)
  w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(40))
  let bargeShape = boxShape(vec3(T(3.0), T(0.6), T(1.5)))
  var bDef = defaultBodyDef[T](bargeShape, btDynamic, pos = vec3(T(0), T(0.1), T(0)), mass = T(9000))
  bDef.linDamping = T(0)
  bDef.angDamping = T(0)
  let barge = w.createBody(bDef)
  discard w.marineSystem.attachMarineBody(
    barge, hullPartFromShape(bargeShape),
    addedMass = diagonalAddedMass[T](T(1800), T(6500), T(3200), T(4200), T(6000), T(11000)),
    hasAddedMass = addedMass, useKirchhoffCoriolis = false, useFroudeKrylov = false)
  var pool = initForkJoinPool(4)
  let dt = T(1.0 / 60.0)
  let yawTest = kind >= 10
  let k = kind mod 10
  for _ in 0 ..< 60:
    if k == 1:
      if yawTest: w.applyTorque(barge, vec3(T(0), T(5000), T(0))) else: w.applyForce(barge, vec3(T(20000), T(0), T(0)))
    elif k == 2:
      if yawTest: w.applyAngularImpulse(barge, vec3(T(0), T(5000) * dt, T(0))) else: w.applyImpulse(barge, vec3(T(20000) * dt, T(0), T(0)))
    if parallel: w.stepParallel(dt, pool) else: w.step(dt)
  (w.bodyLinVel(barge).x, w.bodyAngVel(barge).y)

proc reportBox[T: SomeFloat](label: string) =
  echo &"== box barge {label}"
  for added in [false, true]:
    for ss in [1, 4]:
      for par in [false, true]:
        let b = runBox[T](0, added, ss, par)
        let f = runBox[T](1, added, ss, par)
        let i = runBox[T](2, added, ss, par)
        let bt = runBox[T](10, added, ss, par)
        let ft = runBox[T](11, added, ss, par)
        let it = runBox[T](12, added, ss, par)
        echo &"   addedMass={added} substeps={ss} parallel={par}: surge base={float(b.vx):.3e} force={float(f.vx-b.vx):.6f} impulse={float(i.vx-b.vx):.6f} ratio={float((i.vx-b.vx)/(f.vx-b.vx)):.5f} | yaw base={float(bt.wy):.3e} torque={float(ft.wy-bt.wy):.6f} angImpulse={float(it.wy-bt.wy):.6f} ratio={float((it.wy-bt.wy)/(ft.wy-bt.wy)):.5f}"

reportBox[float64]("f64")
reportBox[float32]("f32")

block:
  var cfg = defaultSolverConfig[float64]()
  cfg.substeps = 4
  var w = initWorld[float64](cfg = cfg)
  w.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = 1025.0, g = 9.81, depth = 40.0)
  let s = boxShape(vec3(3.0, 0.6, 1.5))
  var bd = defaultBodyDef[float64](s, btDynamic, pos = vec3(0.0, 0.1, 0.0), mass = 9000.0)
  let b = w.createBody(bd)
  discard w.marineSystem.attachMarineBody(b, hullPartFromShape(s),
    addedMass = diagonalAddedMass[float64](1800, 6500, 3200, 4200, 6000, 11000), hasAddedMass = true)
  for i in 0 ..< 60:
    w.applyForce(b, vec3(20000.0, 0.0, 0.0))
    w.step(1.0/60.0)
  echo "box submerged vol = ", w.marineSystem.bodies[0].lastSubmergedVol, " y = ", w.bodyPos(b).y
  echo "body inertia diag?"
