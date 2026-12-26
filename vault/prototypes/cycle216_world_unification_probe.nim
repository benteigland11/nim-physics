## Cycle 216 (Slot 0 — Slice 55 Research Probe):
## Live audit of all 8 substep paths in world.nim across:
##   - enableWarmStarting in {true, false}
##   - solveOrder in {soCanonical, soColoredScalar, soColoredSimd}
##   - regime in {singleSmall, singleLarge, multiIsland}
##   - T in {float64, float32}
##   - joints with enableWarmStarting = false (stale impulse leak check)

import std/[strformat]
import ../../src/nim_physics

proc buildSingleSmall[T: SomeFloat](order: SolveOrder; warm: bool): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.solveOrder = order
  cfg.enableWarmStarting = warm
  cfg.substeps = 4
  cfg.velocityIterations = 2
  result = initWorld[T](cfg)
  discard result.createStaticBox(
    vec3(T(20), T(0.5), T(20)),
    vec3(T(0), T(-0.5), T(0)),
    friction = T(0.5),
    restitution = T(0.1),
  )
  # Small 3-box stack (< minIntraIslandContacts = 32)
  for i in 0 ..< 3:
    var def = defaultBodyDef(
      boxShape(vec3(T(0.5), T(0.5), T(0.5))),
      btDynamic,
      vec3(T(0.02 * float(i)), T(0.5 + 1.01 * float(i)), T(0)),
      mass = T(1.0),
    )
    def.friction = T(0.5)
    def.restitution = T(0.1)
    discard result.createBody(def)

proc buildSingleLarge[T: SomeFloat](order: SolveOrder; warm: bool): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.solveOrder = order
  cfg.enableWarmStarting = warm
  cfg.substeps = 4
  cfg.velocityIterations = 2
  result = initWorld[T](cfg)
  discard result.createStaticBox(
    vec3(T(30), T(0.5), T(30)),
    vec3(T(0), T(-0.5), T(0)),
    friction = T(0.5),
    restitution = T(0.05),
  )
  # 4x3x4 = 48 boxes in a single connected pile (>= minIntraIslandContacts = 32)
  for iy in 0 ..< 3:
    for ix in 0 ..< 4:
      for iz in 0 ..< 4:
        var def = defaultBodyDef(
          boxShape(vec3(T(0.49), T(0.49), T(0.49))),
          btDynamic,
          vec3(
            T((float(ix) - 1.5) * 0.98),
            T(0.5 + float(iy) * 0.99),
            T((float(iz) - 1.5) * 0.98),
          ),
          mass = T(1.0),
        )
        def.friction = T(0.5)
        def.restitution = T(0.05)
        discard result.createBody(def)

proc buildMultiIsland[T: SomeFloat](order: SolveOrder; warm: bool): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.solveOrder = order
  cfg.enableWarmStarting = warm
  cfg.substeps = 4
  cfg.velocityIterations = 2
  result = initWorld[T](cfg)
  discard result.createStaticBox(
    vec3(T(100), T(0.5), T(100)),
    vec3(T(0), T(-0.5), T(0)),
    friction = T(0.5),
    restitution = T(0.1),
  )
  # 6 separated 2-box stacks -> 6 active islands (>= minParallelIslands = 2)
  for isl in 0 ..< 6:
    let x = T(float(isl) * 6.0 - 15.0)
    for k in 0 ..< 2:
      var def = defaultBodyDef(
        boxShape(vec3(T(0.5), T(0.5), T(0.5))),
        btDynamic,
        vec3(x, T(0.5 + float(k) * 1.01), T(0)),
        mass = T(1.0),
      )
      def.friction = T(0.5)
      def.restitution = T(0.1)
      discard result.createBody(def)

proc runMatrix[T: SomeFloat](label: string) =
  echo fmt"=== MATRIX [{label}] ==="
  let dt = T(1.0 / 60.0)
  let steps = 20
  var pool1 = initForkJoinPool(1)
  var pool4 = initForkJoinPool(4)
  defer:
    pool1.shutdown()
    pool4.shutdown()

  var mismatches = 0
  for warm in [true, false]:
    for order in [soCanonical, soColoredScalar, soColoredSimd]:
      for regime in ["singleSmall", "singleLarge", "multiIsland"]:
        var ws =
          if regime == "singleSmall": buildSingleSmall[T](order, warm)
          elif regime == "singleLarge": buildSingleLarge[T](order, warm)
          else: buildMultiIsland[T](order, warm)
        var wp1 =
          if regime == "singleSmall": buildSingleSmall[T](order, warm)
          elif regime == "singleLarge": buildSingleLarge[T](order, warm)
          else: buildMultiIsland[T](order, warm)
        var wp4 =
          if regime == "singleSmall": buildSingleSmall[T](order, warm)
          elif regime == "singleLarge": buildSingleLarge[T](order, warm)
          else: buildMultiIsland[T](order, warm)

        for s in 0 ..< steps:
          ws.step(dt)
          wp1.stepParallel(dt, pool1)
          wp4.stepParallel(dt, pool4)

        let hs = ws.worldStateHash()
        let h1 = wp1.worldStateHash()
        let h4 = wp4.worldStateHash()
        let ok = (hs == h1) and (hs == h4)
        if not ok:
          inc mismatches
          echo fmt"  [MISMATCH] warm={warm} order={order} regime={regime}: S=0x{hs:016X} T1=0x{h1:016X} T4=0x{h4:016X}"
  echo fmt"  Total mismatches [{label}]: {mismatches}"

  # Cross-order check for warm=false: soColoredScalar vs soColoredSimd in serial
  block:
    var wSc = buildSingleSmall[T](soColoredScalar, false)
    var wSm = buildSingleSmall[T](soColoredSimd, false)
    for s in 0 ..< steps:
      wSc.step(dt)
      wSm.step(dt)
    let hSc = wSc.worldStateHash()
    let hSm = wSm.worldStateHash()
    if hSc != hSm:
      echo fmt"  [MISMATCH] Serial soColoredScalar vs soColoredSimd (warm=false): Scalar=0x{hSc:016X} Simd=0x{hSm:016X}"
    else:
      echo fmt"  [OK] Serial soColoredScalar == soColoredSimd (warm=false): 0x{hSc:016X}"

proc checkJointWarmLeak[T: SomeFloat](label: string) =
  ## Tests whether enableWarmStarting=false still leaks stale joint impulses from frame N-1 into frame N.
  var cfg = defaultSolverConfig[T]()
  cfg.enableWarmStarting = false
  cfg.substeps = 4
  cfg.velocityIterations = 4
  var wA = initWorld[T](cfg)
  let anchorA = wA.createBody(defaultBodyDef(sphereShape(T(0.2)), btStatic, vec3(T(0), T(5), T(0))))
  let bobA = wA.createBody(defaultBodyDef(boxShape(vec3(T(0.4), T(0.4), T(0.4))), btDynamic, vec3(T(2), T(5), T(0)), mass = T(1.0)))
  var jDef = hingeJointDef[T](anchorA, bobA, vec3(T(0), T(0), T(0)), vec3(T(-2), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)))
  jDef.enableMotor = true
  jDef.motorMode = jmmVelocity
  jDef.motorSpeed = T(2.0)
  jDef.maxMotorTorque = T(5.0)
  discard wA.addJoint(jDef)

  let dt = T(1.0 / 60.0)
  for s in 0 ..< 10:
    wA.step(dt)

  # Clone exact body state into wB (which has zeroed joint impulses) and step both 1 frame
  var wB = initWorld[T](cfg)
  let anchorB = wB.createBody(defaultBodyDef(sphereShape(T(0.2)), btStatic, vec3(T(0), T(5), T(0))))
  var bobDefB = defaultBodyDef(boxShape(vec3(T(0.4), T(0.4), T(0.4))), btDynamic, wA.bodyPos(bobA), mass = T(1.0))
  bobDefB.rot = wA.bodyRot(bobA)
  bobDefB.linVel = wA.bodyLinVel(bobA)
  bobDefB.angVel = wA.bodyAngVel(bobA)
  let bobB = wB.createBody(bobDefB)
  var jDefB = hingeJointDef[T](anchorB, bobB, vec3(T(0), T(0), T(0)), vec3(T(-2), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)))
  jDefB.enableMotor = true
  jDefB.motorMode = jmmVelocity
  jDefB.motorSpeed = T(2.0)
  jDefB.maxMotorTorque = T(5.0)
  discard wB.addJoint(jDefB)

  wA.step(dt)
  wB.step(dt)
  let hA = wA.worldStateHash()
  let hB = wB.worldStateHash()
  let dp = length(wA.bodyPos(bobA) - wB.bodyPos(bobB))
  echo fmt"=== JOINT WARM-LEAK [{label}] ==="
  echo fmt"  staleJointImpulseHash=0x{hA:016X} vs freshZeroJointImpulseHash=0x{hB:016X}, |dp|={dp:.6e}"

runMatrix[float64]("float64")
runMatrix[float32]("float32")
checkJointWarmLeak[float64]("float64")
checkJointWarmLeak[float32]("float32")
