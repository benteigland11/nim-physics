## Adversarial Rapier #910 BVH Fat-AABB Divergence Probe
import std/[strformat]
import nim_physics/math/[vec3, quat, aabb]
import nim_physics/collision/[shapes, broadphase]
import nim_physics/dynamics/[arena, solver, sleeping, world]
import nim_physics/determinism

proc testAdversarialBvh[T: SomeFloat](label: string) =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(0), T(0))
  cfg.substeps = 1
  cfg.velocityIterations = 4
  cfg.speculativeMargin = T(0.25)
  cfg.enableSleeping = false

  let dt = T(1.0 / 60.0)
  var divergedNaive = 0
  var divergedTight = 0
  var totalCases = 0
  var firstNaiveDetail = ""
  var firstTightDetail = ""

  # Sweep speeds and starting distances to hit the exact fat-AABB speculative/CCD boundary
  for vInt in [6, 10, 15, 22, 30, 45]:
    for xStep in 0 ..< 8:
      inc totalCases
      var w = initWorld[T](cfg, defaultSleepConfig[T]())
      # Thin wall at x = 0.0 (half-extent 0.04)
      discard w.createBody(BodyDef[T](
        kind: btStatic, pos: vec3(T(0), T(0), T(0)), rot: identityQuat[T](),
        shape: boxShape(vec3(T(0.04), T(2.0), T(2.0))), friction: T(0.4), restitution: T(0.6),
      ))
      let v = T(vInt)
      let x0 = T(-0.8) - T(xStep) * T(0.07) - v * dt * T(3)
      discard w.createBody(BodyDef[T](
        kind: btDynamic, pos: vec3(x0, T(0), T(0)), rot: identityQuat[T](),
        linVel: vec3(v, T(0), T(0)), mass: T(1.0),
        shape: sphereShape(T(0.06)), friction: T(0.4), restitution: T(0.6),
        ccdEnabled: true,
      ))

      # Step 4 frames so fat AABB stretches asymmetrically in +x
      for _ in 0 ..< 4: w.step(dt)

      var wRef = w
      var wNaive = w
      var wTight = w

      for _ in 0 ..< 15: wRef.step(dt)
      let hRef = worldStateHash(wRef)

      # Naive: step forward 10 frames (BVH moves forward), restore state, update(..., zeroVec3)
      for _ in 0 ..< 10: wNaive.step(dt)
      wNaive.arena = w.arena
      wNaive.cache = w.cache
      wNaive.joints = w.joints
      wNaive.pairEventTracker = w.pairEventTracker
      for i in 0 ..< wNaive.arena.len:
        let pid = wNaive.arena.metas[i].proxyId
        if pid != NullProxy:
          discard wNaive.bvh.update(pid, wNaive.computeBodyAabb(i), zeroVec3[T]())
      for _ in 0 ..< 15: wNaive.step(dt)
      let hNaive = worldStateHash(wNaive)

      # Tight rebuild: clear BVH and reinsert tight AABBs (disp = 0)
      wTight.bvh = initDynamicBvh[T](w.arena.len)
      for i in 0 ..< wTight.arena.len:
        wTight.arena.metas[i].proxyId = wTight.bvh.insert(int32(i), wTight.computeBodyAabb(i))
      for _ in 0 ..< 15: wTight.step(dt)
      let hTight = worldStateHash(wTight)

      if hNaive != hRef:
        inc divergedNaive
        if firstNaiveDetail.len == 0:
          firstNaiveDetail = fmt"v={vInt} xStep={xStep} ref=0x{hRef:016X} naive=0x{hNaive:016X}"
      if hTight != hRef:
        inc divergedTight
        if firstTightDetail.len == 0:
          firstTightDetail = fmt"v={vInt} xStep={xStep} ref=0x{hRef:016X} tight=0x{hTight:016X}"

  echo fmt"[Adversarial Rapier#910 {label}] cases={totalCases} naiveDiverged={divergedNaive} tightDiverged={divergedTight}"
  if firstNaiveDetail.len > 0: echo "  firstNaive: ", firstNaiveDetail
  if firstTightDetail.len > 0: echo "  firstTight: ", firstTightDetail

testAdversarialBvh[float64]("f64")
testAdversarialBvh[float32]("f32")
