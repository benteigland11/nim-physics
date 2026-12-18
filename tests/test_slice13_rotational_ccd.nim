## Build Slice 13 — Rotational Swept CCD (Q-APCA), Scale-Aware GJK Tetrahedron Fix,
## and World Bilateral Rotational TOI Pipeline verification suite (RCCD-1 .. RCCD-10).
## Runs every gate in both float32 and float64.

import std/[math, unittest, strformat]
import nim_physics

# Deterministic SplitMix64 PRNG
type Rng = object
  state: uint64

func nextU64(r: var Rng): uint64 {.inline.} =
  r.state = r.state + 0x9E3779B97F4A7C15'u64
  var z = r.state
  z = (z xor (z shr 30)) * 0xBF58476D1CE4E5B9'u64
  z = (z xor (z shr 27)) * 0x94D049BB133111EB'u64
  z xor (z shr 31)

func rand01[T: SomeFloat](r: var Rng): T {.inline.} =
  T(float64(r.nextU64() shr 11) * (1.0 / float64(1'u64 shl 53)))

func randSigned[T: SomeFloat](r: var Rng): T {.inline.} =
  r.rand01[:T]() * T(2) - T(1)

func randUnitVec[T: SomeFloat](r: var Rng): Vec3[T] =
  while true:
    let v = vec3(r.randSigned[:T](), r.randSigned[:T](), r.randSigned[:T]())
    let l = length(v)
    if l > T(1e-3):
      return v * (T(1) / l)

func randQuat[T: SomeFloat](r: var Rng): Quat[T] =
  let ax = r.randUnitVec[:T]()
  let ang = r.randSigned[:T]() * T(PI)
  quatFromAxisAngle(ax, ang)

proc denseGroundTruthToi[T: SomeFloat; SA, SB](
  sA: SA; mA: RigidMotion[T];
  sB: SB; mB: RigidMotion[T];
  samples: int = 10_000;
): tuple[hit: bool, toi: T] =
  for k in 0 .. samples:
    let t = T(k) / T(samples)
    let g = gjkClosestDirect(sA, evalTransform(mA, t), sB, evalTransform(mB, t))
    if g.intersecting or g.distance <= T(1e-4):
      return (true, t)
  (false, T(1))

proc bodyLinMom[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Vec3[T] =
  let idx = int(w.arena.denseIndex(h))
  let im = w.arena.states[idx].invMass
  if im <= T(0): return zeroVec3[T]()
  w.arena.states[idx].linVel * (T(1) / im)

proc bodyAngMom[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Vec3[T] =
  let idx = int(w.arena.denseIndex(h))
  let sim = w.arena.sims[idx]
  let st = w.arena.states[idx]
  if st.invMass <= T(0): return zeroVec3[T]()
  let m = T(1) / st.invMass
  let ib = vec3(T(1) / sim.invInertiaBody.x, T(1) / sim.invInertiaBody.y, T(1) / sim.invInertiaBody.z)
  let wBody = rotate(conj(sim.rot), st.angVel)
  let lSpin = rotate(sim.rot, vec3(ib.x * wBody.x, ib.y * wBody.y, ib.z * wBody.z))
  cross(sim.pos, st.linVel * m) + lSpin

proc bodyKE[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): T =
  let idx = int(w.arena.denseIndex(h))
  let sim = w.arena.sims[idx]
  let st = w.arena.states[idx]
  if st.invMass <= T(0): return T(0)
  let m = T(1) / st.invMass
  let ib = vec3(T(1) / sim.invInertiaBody.x, T(1) / sim.invInertiaBody.y, T(1) / sim.invInertiaBody.z)
  let wBody = rotate(conj(sim.rot), st.angVel)
  T(0.5) * m * lengthSq(st.linVel) +
    T(0.5) * (ib.x * wBody.x * wBody.x + ib.y * wBody.y * wBody.y + ib.z * wBody.z * wBody.z)

proc runSuite[T: SomeFloat](label: string) =
  suite "Slice 13 Rotational Swept CCD (" & label & ")":

    test "RCCD-1: Scale-aware GJK coplanar-tet regression (20,000 tumbling separated pairs)":
      var rng = Rng(state: 0xC0FFEE13'u64)
      let boxA = boxShape(vec3(T(1.0), T(0.15), T(0.35)))
      let boxB = boxShape(vec3(T(0.45), T(0.8), T(0.2)))
      let rA = length(vec3(T(1.0), T(0.15), T(0.35)))
      let rB = length(vec3(T(0.45), T(0.8), T(0.2)))
      var falseDirect = 0
      var falseShapes = 0
      for trial in 0 ..< 20_000:
        let qA = rng.randQuat[:T]()
        let qB = rng.randQuat[:T]()
        let dir = rng.randUnitVec[:T]()
        let gap = T(0.02) + rng.rand01[:T]() * T(0.25)
        let xfA = transform(qA, zeroVec3[T]())
        let xfB = transform(qB, dir * (rA + rB + gap))
        let g1 = gjkClosestDirect(boxA, xfA, boxB, xfB)
        if g1.intersecting or g1.distance < gap * T(0.5):
          inc falseDirect
        if trial < 4000:
          let g2 = gjkClosestShapes(boxA, xfA, boxB, xfB)
          if g2.intersecting or g2.distance < gap * T(0.5):
            inc falseShapes
      echo &"  [{label}] RCCD-1 falseDirect={falseDirect}/20000 falseShapes={falseShapes}/4000"
      check falseDirect == 0
      check falseShapes == 0

    test "RCCD-2: sweptRotationalAabb exact containment & tighter volume than bounding sphere":
      var rng = Rng(state: 0xAABB13'u64)
      let shapes = [
        sphereShape(T(0.35)),
        boxShape(vec3(T(1.2), T(0.08), T(0.12))),
        capsuleShape(T(0.15), T(0.8)),
        convexHullShape(@[
          vec3(T(-0.6), T(-0.1), T(-0.2)),
          vec3(T(0.9), T(-0.1), T(-0.1)),
          vec3(T(0.2), T(0.5), T(0.1)),
          vec3(T(-0.3), T(-0.2), T(0.4)),
          vec3(T(0.4), T(0.1), T(-0.3)),
        ], T(0.02)),
      ]
      var violations = 0
      var volRatioSum = 0.0
      const Trials = 1000
      for trial in 0 ..< Trials:
        let s = shapes[trial mod shapes.len]
        let pos0 = vec3(rng.randSigned[:T]() * T(5), rng.randSigned[:T]() * T(5), rng.randSigned[:T]() * T(5))
        let rot0 = rng.randQuat[:T]()
        let disp = vec3(rng.randSigned[:T]() * T(2), rng.randSigned[:T]() * T(2), rng.randSigned[:T]() * T(2))
        let ang = rng.rand01[:T]() * T(3.0 * PI)
        let dTheta = rng.randUnitVec[:T]() * ang
        let localXf = transform(rng.randQuat[:T](), vec3(rng.randSigned[:T]() * T(0.4), T(0), T(0)))
        let m = RigidMotion[T](pos0: pos0, rot0: rot0, disp: disp, dTheta: dTheta, localXf: localXf)
        let sw = sweptRotationalAabb(s, m)

        for k in 0 .. 40:
          let t = T(k) / T(40)
          let abT = computeAabb(s, evalTransform(m, t))
          if abT.min.x < sw.min.x - T(1e-4) or abT.min.y < sw.min.y - T(1e-4) or abT.min.z < sw.min.z - T(1e-4) or
             abT.max.x > sw.max.x + T(1e-4) or abT.max.y > sw.max.y + T(1e-4) or abT.max.z > sw.max.z + T(1e-4):
            inc violations

        # Compare against swept bounding sphere AABB
        let a0 = computeAabb(s, evalTransform(m, T(0)))
        let rMax = max(length(a0.min - pos0), length(a0.max - pos0))
        let sp0 = aabb(pos0 - vec3(rMax, rMax, rMax), pos0 + vec3(rMax, rMax, rMax))
        let sp1 = aabb(pos0 + disp - vec3(rMax, rMax, rMax), pos0 + disp + vec3(rMax, rMax, rMax))
        let spSwept = merge(sp0, sp1)
        let eSw = sw.max - sw.min
        let eSp = spSwept.max - spSwept.min
        let vSw = float64(eSw.x) * float64(eSw.y) * float64(eSw.z)
        let vSp = float64(eSp.x) * float64(eSp.y) * float64(eSp.z)
        if vSp > 1e-12:
          volRatioSum += vSw / vSp
      let avgRatio = volRatioSum / float64(Trials)
      echo &"  [{label}] RCCD-2 violations={violations}/1000 avgVolRatioVsSphere={avgRatio:.3f}"
      check violations == 0
      check avgRatio < 0.85

    test "RCCD-3: toiQApca accuracy vs N=10,000 ground truth & grazing non-stall":
      # 1. Long-axis spinning rod approaching box
      let rod = boxShape(vec3(T(1.0), T(0.05), T(0.05)))
      let wall = boxShape(vec3(T(0.1), T(2.0), T(2.0)))
      let mWall = RigidMotion[T](pos0: vec3(T(2.5), T(0), T(0)), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
      let mLong = RigidMotion[T](pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(2.0), T(0), T(0)), dTheta: vec3(T(4.0), T(0), T(0)), localXf: identityTransform[T]())
      let gtLong = denseGroundTruthToi(rod, mLong, wall, mWall)
      let rLong = toiQApca(rod, mLong, wall, mWall)
      check gtLong.hit and rLong.status == tsHit
      check abs(rLong.toi - gtLong.toi) <= T(2e-3)

      # 2. In-plane spin (omega || normal)
      let mInPlane = RigidMotion[T](pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(3.0), T(0), T(0)), dTheta: vec3(T(3.0), T(0), T(0)), localXf: identityTransform[T]())
      let rIn = toiQApca(boxShape(vec3(T(0.2), T(0.6), T(0.6))), mInPlane, wall, mWall)
      check rIn.status == tsHit
      check rIn.iterations <= 6

      # 3. Bilateral tumbling box-box
      let bA = boxShape(vec3(T(0.5), T(0.12), T(0.18)))
      let bB = boxShape(vec3(T(0.3), T(0.4), T(0.15)))
      let mA = RigidMotion[T](pos0: vec3(T(-1.2), T(0.05), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(1.5), T(-0.1), T(0)), dTheta: vec3(T(0.5), T(1.8), T(1.2)), localXf: identityTransform[T]())
      let mB = RigidMotion[T](pos0: vec3(T(1.2), T(-0.05), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(-1.5), T(0.1), T(0)), dTheta: vec3(T(-0.7), T(-1.3), T(0.9)), localXf: identityTransform[T]())
      let gtTumble = denseGroundTruthToi(bA, mA, bB, mB)
      let rTumble = toiQApca(bA, mA, bB, mB)
      check gtTumble.hit and rTumble.status == tsHit
      check abs(rTumble.toi - gtTumble.toi) <= T(2e-3)

      # 4. Grazing miss (1.375 mm clearance) - no Zeno stall
      let grazeRod = boxShape(vec3(T(1.0), T(0.02), T(0.02)))
      let mGrazeA = RigidMotion[T](pos0: zeroVec3[T](), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(PI * 0.5)), localXf: identityTransform[T]())
      let mGrazeB = RigidMotion[T](pos0: vec3(T(0), T(1.021375) + T(0.1), T(0)), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
      let rGraze = toiQApca(grazeRod, mGrazeA, boxShape(vec3(T(2.0), T(0.1), T(1.0))), mGrazeB)
      echo &"  [{label}] RCCD-3 longErr={float(abs(rLong.toi - gtLong.toi)):.2e} tumbleErr={float(abs(rTumble.toi - gtTumble.toi)):.2e} graze={rGraze.status}({rGraze.iterations} iters)"
      check rGraze.status == tsSeparated
      check rGraze.iterations < 40

    test "RCCD-4: Fast-spinning thin blade vs thin static wall (0 tunneling, 0 post-clamp overlap)":
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      var w = initWorld[T](cfg)
      let wallShape = boxShape(vec3(T(0.02), T(3.0), T(3.0)))
      let hWall = w.createBody(defaultBodyDef(wallShape, btStatic, vec3(T(1.5), T(0), T(0))))

      let bladeShape = boxShape(vec3(T(1.0), T(0.02), T(0.02)))
      var bladeDef = defaultBodyDef(bladeShape, btDynamic, vec3(T(0), T(0), T(0)), mass = T(1.0))
      bladeDef.linVel = vec3(T(30.0), T(0), T(0))
      bladeDef.angVel = vec3(T(0), T(0), T(40.0))
      bladeDef.restitution = T(0.0)
      bladeDef.ccdEnabled = true
      let hBlade = w.createBody(bladeDef)

      # Also verify world.sweepShapeRotational
      let swHit = w.sweepShapeRotational(bladeShape, RigidMotion[T](
        pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(1.0), T(0), T(0)), dTheta: vec3(T(0), T(0), T(40.0 / 60.0)),
        localXf: identityTransform[T](),
      ), T(1), hBlade)
      check swHit.hit and swHit.body == hWall

      let dt = T(1.0 / 60.0)
      for _ in 0 ..< 5:
        w.step(dt)
        let sBlade = w.arena.getSim(hBlade)
        let sWall = w.arena.getSim(hWall)
        # Blade COM must stay strictly on left side of wall
        check sBlade.pos.x < T(1.48)
        let g = gjkClosestDirect(bladeShape, transform(sBlade.rot, sBlade.pos), wallShape, transform(sWall.rot, sWall.pos))
        check not g.intersecting
      echo &"  [{label}] RCCD-4 blade post-5-step pos.x={float(w.arena.getSim(hBlade).pos.x):.4f} (< 1.48)"

    test "RCCD-5: Fast-spinning box vs zero-thickness ckTriMesh & ckHeightField (0 tunneling)":
      let dt = T(1.0 / 60.0)
      # 5a: ckTriMesh zero-thickness floor at y = 0
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        let verts = @[
          vec3(T(-10), T(0), T(-10)), vec3(T(10), T(0), T(-10)),
          vec3(T(10), T(0), T(10)), vec3(T(-10), T(0), T(10)),
        ]
        let tris = @[[0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32]]
        discard w.createStaticTriMeshBody(buildStaticTriMesh(verts, tris), zeroVec3[T](), identityQuat[T](), T(0.2), T(0.0))
        var bDef = defaultBodyDef(boxShape(vec3(T(0.4), T(0.06), T(0.2))), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(1))
        bDef.linVel = vec3(T(0), T(-80.0), T(0))
        bDef.angVel = vec3(T(0), T(0), T(35.0))
        bDef.ccdEnabled = true
        let hB = w.createBody(bDef)
        for stepIdx in 0 ..< 5:
          w.step(dt)
          if stepIdx == 0: check w.arena.getSim(hB).pos.y > T(0.0)
          else: check w.arena.getSim(hB).pos.y > T(-0.10)

      # 5b: ckHeightField zero-thickness floor at y = 0
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        var heights = newSeq[T](5 * 5)
        let hf = initHeightField(5, 5, T(4.0), T(4.0), heights, vec3(T(-8), T(0), T(-8)))
        discard w.createHeightFieldBody(hf, zeroVec3[T](), identityQuat[T](), T(0.2), T(0.0))
        var bDef = defaultBodyDef(boxShape(vec3(T(0.4), T(0.06), T(0.2))), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(1))
        bDef.linVel = vec3(T(0), T(-80.0), T(0))
        bDef.angVel = vec3(T(0), T(0), T(35.0))
        bDef.ccdEnabled = true
        let hB = w.createBody(bDef)
        for _ in 0 ..< 5:
          w.step(dt)
          check w.arena.getSim(hB).pos.y > T(0.0)

    test "RCCD-6: Resting-contact flat ckTriMesh & ckHeightField seam test (120 m/s, 0 ghost bounce)":
      let dt = T(1.0 / 60.0)
      # 6a: ckTriMesh flat 2-triangle floor with internal diagonal seam
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        var w = initWorld[T](cfg)
        let verts = @[
          vec3(T(-20), T(0), T(-20)), vec3(T(20), T(0), T(-20)),
          vec3(T(20), T(0), T(20)), vec3(T(-20), T(0), T(20)),
        ]
        let tris = @[[0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32]]
        discard w.createStaticTriMeshBody(buildStaticTriMesh(verts, tris), zeroVec3[T](), identityQuat[T](), T(0.0), T(0.0))
        var bDef = defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic, vec3(T(-5.0), T(0.499), T(0)), mass = T(1))
        bDef.linVel = vec3(T(120.0), T(0), T(0))
        bDef.friction = T(0.0)
        bDef.restitution = T(0.0)
        bDef.linDamping = T(0.0)
        bDef.angDamping = T(0.0)
        bDef.ccdEnabled = true
        let hB = w.createBody(bDef)
        for _ in 0 ..< 5:
          w.step(dt)
        let vx = w.arena.getState(hB).linVel.x
        let vy = w.arena.getState(hB).linVel.y
        echo &"  [{label}] RCCD-6a TriMesh 120 m/s seam: vx={float(vx):.4f} vy={float(vy):.4f} pos.x={float(w.arena.getSim(hB).pos.x):.3f}"
        check abs(vx - T(120.0)) / T(120.0) < T(1e-3)
        check abs(vy) < T(0.5)

      # 6b: ckHeightField flat floor with internal diagonal seams
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        var w = initWorld[T](cfg)
        var heights = newSeq[T](11 * 11)
        let hf = initHeightField(11, 11, T(4.0), T(4.0), heights, vec3(T(-20), T(0), T(-20)))
        discard w.createHeightFieldBody(hf, zeroVec3[T](), identityQuat[T](), T(0.0), T(0.0))
        var bDef = defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic, vec3(T(-5.0), T(0.499), T(0)), mass = T(1))
        bDef.linVel = vec3(T(120.0), T(0), T(0))
        bDef.friction = T(0.0)
        bDef.restitution = T(0.0)
        bDef.linDamping = T(0.0)
        bDef.angDamping = T(0.0)
        bDef.ccdEnabled = true
        let hB = w.createBody(bDef)
        for _ in 0 ..< 5:
          w.step(dt)
        let vx = w.arena.getState(hB).linVel.x
        let vy = w.arena.getState(hB).linVel.y
        echo &"  [{label}] RCCD-6b HeightField 120 m/s seam: vx={float(vx):.4f} vy={float(vy):.4f}"
        check abs(vx - T(120.0)) / T(120.0) < T(1e-3)
        check abs(vy) < T(0.5)

    test "RCCD-7: Fast dynamic-dynamic bilateral head-on & compound-compound CCD + Pass 2 chain":
      let dt = T(1.0 / 60.0)
      # 7a: Two 60 m/s spinning boxes flying head-on
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        let bShape = boxShape(vec3(T(0.25), T(0.1), T(0.1)))
        var dA = defaultBodyDef(bShape, btDynamic, vec3(T(-0.8), T(0), T(0)), mass = T(1))
        dA.linVel = vec3(T(60.0), T(0), T(0))
        dA.angVel = vec3(T(0), T(0), T(25.0))
        dA.restitution = T(0.5)
        dA.ccdEnabled = true
        var dB = defaultBodyDef(bShape, btDynamic, vec3(T(0.8), T(0), T(0)), mass = T(1))
        dB.linVel = vec3(T(-60.0), T(0), T(0))
        dB.angVel = vec3(T(0), T(0), T(-25.0))
        dB.restitution = T(0.5)
        dB.ccdEnabled = true
        let hA = w.createBody(dA)
        let hB = w.createBody(dB)
        w.step(dt)
        let sA = w.arena.getSim(hA)
        let sB = w.arena.getSim(hB)
        check sA.pos.x < sB.pos.x
        let g = gjkClosestDirect(bShape, transform(sA.rot, sA.pos), bShape, transform(sB.rot, sB.pos))
        check not g.intersecting

      # 7b: Two L-bracket compounds flying head-on
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        let lBuilt = buildCompoundShape(@[
          CompoundChildInput[T](shape: boxShape(vec3(T(0.3), T(0.06), T(0.06))), localXf: transform(identityQuat[T](), vec3(T(0), T(0), T(0))), mass: T(1)),
          CompoundChildInput[T](shape: boxShape(vec3(T(0.06), T(0.3), T(0.06))), localXf: transform(identityQuat[T](), vec3(T(0.24), T(0.24), T(0))), mass: T(1)),
        ])
        let hA = w.createCompoundBody(lBuilt, btDynamic, vec3(T(-0.9), T(0), T(0)), identityQuat[T](), friction = T(0.2), restitution = T(0.5))
        let hB = w.createCompoundBody(lBuilt, btDynamic, vec3(T(0.9), T(0), T(0)), identityQuat[T](), friction = T(0.2), restitution = T(0.5))
        w.arena.metas[int(w.arena.denseIndex(hA))].ccdEnabled = true
        w.arena.metas[int(w.arena.denseIndex(hB))].ccdEnabled = true
        w.arena.states[int(w.arena.denseIndex(hA))].linVel = vec3(T(60.0), T(0), T(0))
        w.arena.states[int(w.arena.denseIndex(hA))].angVel = vec3(T(0), T(0), T(20.0))
        w.arena.states[int(w.arena.denseIndex(hB))].linVel = vec3(T(-60.0), T(0), T(0))
        w.arena.states[int(w.arena.denseIndex(hB))].angVel = vec3(T(0), T(0), T(-20.0))
        w.step(dt)
        check w.arena.getSim(hA).pos.x < w.arena.getSim(hB).pos.x

      # 7c: Pass-2 stale-partner piecewise chain (B hits wall at t=0.125, C catches stopped B in same step)
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        discard w.createBody(defaultBodyDef(boxShape(vec3(T(0.05), T(3), T(3))), btStatic, vec3(T(1.05), T(0), T(0))))
        let cube = boxShape(vec3(T(0.1), T(0.1), T(0.1)))
        var dB = defaultBodyDef(cube, btDynamic, vec3(T(0.775), T(0), T(0)), mass = T(1))
        dB.linVel = vec3(T(60.0), T(0), T(0))
        dB.restitution = T(0.0)
        dB.ccdEnabled = true
        var dC = defaultBodyDef(cube, btDynamic, vec3(T(0.20), T(0), T(0)), mass = T(1))
        dC.linVel = vec3(T(60.0), T(0), T(0))
        dC.restitution = T(0.0)
        dC.ccdEnabled = true
        let hB = w.createBody(dB)
        let hC = w.createBody(dC)
        w.step(dt)
        let xB = w.arena.getSim(hB).pos.x
        let xC = w.arena.getSim(hC).pos.x
        echo &"  [{label}] RCCD-7c Pass-2 chain: xC={float(xC):.4f} < xB={float(xB):.4f} < 1.00"
        check xB < T(0.95)
        check xC < xB - T(0.18)

    test "RCCD-8: Bilateral TOI impact conservation (P, L, KE) at TOI pose":
      let dt = T(1.0 / 60.0)
      for rest in [T(1.0), T(0.5), T(0.0)]:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        cfg.restitutionThreshold = T(0.1)
        cfg.speculativeMargin = T(0)
        cfg.substeps = 1
        var w = initWorld[T](cfg)
        let bShape = boxShape(vec3(T(0.25), T(0.25), T(0.25)))
        var dA = defaultBodyDef(bShape, btDynamic, vec3(T(-0.9), T(0.08), T(0.05)), mass = T(1.5))
        dA.linVel = vec3(T(50.0), T(2.0), T(-1.0))
        dA.angVel = vec3(T(8.0), T(15.0), T(-10.0))
        dA.restitution = rest
        dA.friction = T(0.0)
        dA.linDamping = T(0.0)
        dA.angDamping = T(0.0)
        dA.ccdEnabled = true

        var dB = defaultBodyDef(bShape, btDynamic, vec3(T(0.9), T(-0.08), T(-0.05)), mass = T(2.0))
        dB.linVel = vec3(T(-40.0), T(-1.5), T(2.0))
        dB.angVel = vec3(T(-6.0), T(10.0), T(12.0))
        dB.restitution = rest
        dB.friction = T(0.0)
        dB.linDamping = T(0.0)
        dB.angDamping = T(0.0)
        dB.ccdEnabled = true

        let hA = w.createBody(dA)
        let hB = w.createBody(dB)

        let p0 = bodyLinMom(w, hA) + bodyLinMom(w, hB)
        let l0 = bodyAngMom(w, hA) + bodyAngMom(w, hB)
        let ke0 = bodyKE(w, hA) + bodyKE(w, hB)

        w.step(dt)

        let p1 = bodyLinMom(w, hA) + bodyLinMom(w, hB)
        let l1 = bodyAngMom(w, hA) + bodyAngMom(w, hB)
        let ke1 = bodyKE(w, hA) + bodyKE(w, hB)

        let dP = length(p1 - p0)
        let dL = length(l1 - l0)
        let dKE = ke1 - ke0
        echo &"  [{label}] RCCD-8 e={float(rest):.1f}: |dP|={float(dP):.2e} |dL|={float(dL):.2e} dKE={float(dKE):.2e}"
        when T is float32:
          check dP < T(1e-4)
          check dL < T(1e-4)
          if rest == T(1.0):
            check abs(dKE) / ke0 < T(1e-3)
          else:
            check dKE < T(0)
        else:
          check dP < T(1e-12)
          check dL < T(1e-12)
          if rest == T(1.0):
            check abs(dKE) / ke0 < T(1e-11)
          else:
            check dKE < T(0)

    test "RCCD-9: Sleeping target wake-up & collideConnected == false joint exclusion":
      let dt = T(1.0 / 60.0)
      # 9a: Fast CCD projectile wakes sleeping dynamic target and transfers momentum
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        cfg.enableSleeping = true
        var w = initWorld[T](cfg)
        var targetDef = defaultBodyDef(boxShape(vec3(T(0.25), T(0.25), T(0.25))), btDynamic, vec3(T(0.8), T(0), T(0)), mass = T(1))
        targetDef.restitution = T(0.8)
        let hTarget = w.createBody(targetDef)
        # Put target to sleep
        for _ in 0 ..< 80:
          w.step(dt)
        check w.arena.isSleeping(int(w.arena.denseIndex(hTarget)))

        var projDef = defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(0), T(0), T(0)), mass = T(1))
        projDef.linVel = vec3(T(60.0), T(0), T(0))
        projDef.restitution = T(0.8)
        projDef.ccdEnabled = true
        discard w.createBody(projDef)

        w.step(dt)
        let targetIdx = int(w.arena.denseIndex(hTarget))
        check not w.arena.isSleeping(targetIdx)
        check w.arena.states[targetIdx].linVel.x > T(20.0)

      # 9b: Fast-spinning hinged limb with collideConnected = false does NOT self-clamp
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        let hParent = w.createBody(defaultBodyDef(boxShape(vec3(T(0.3), T(0.3), T(0.3))), btStatic, vec3(T(0), T(0), T(0))))
        var limbDef = defaultBodyDef(boxShape(vec3(T(0.8), T(0.05), T(0.05))), btDynamic, vec3(T(0.9), T(0), T(0)), mass = T(1))
        limbDef.linVel = vec3(T(0), T(30.0 * 0.7), T(0))
        limbDef.angVel = vec3(T(0), T(0), T(30.0))
        limbDef.ccdEnabled = true
        let hLimb = w.createBody(limbDef)
        let jDef = hingeJointDef(hParent, hLimb, vec3(T(0.2), T(0), T(0)), vec3(T(-0.7), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)), collideConnected = false)
        discard w.addJoint(jDef)

        let q0 = w.arena.getSim(hLimb).rot
        w.step(dt)
        let q1 = w.arena.getSim(hLimb).rot
        let dAng = T(2) * arccos(clamp(abs(dot(q0, q1)), T(0), T(1)))
        check dAng > T(0.25)

    test "RCCD-10: Bitwise determinism (step == stepParallel T=1,2,4,8)":
      proc buildCcdWorld(): PhysicsWorld[T] =
        var cfg = defaultSolverConfig[T]()
        cfg.enableSleeping = false
        result = initWorld[T](cfg = cfg, initialBodyCap = 64)
        result.reserveScratch(64, 512, 512)
        let verts = @[
          vec3(T(-15), T(0), T(-15)), vec3(T(15), T(0), T(-15)),
          vec3(T(15), T(0), T(15)), vec3(T(-15), T(0), T(15)),
        ]
        let tris = @[[0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32]]
        discard result.createStaticTriMeshBody(buildStaticTriMesh(verts, tris), zeroVec3[T](), identityQuat[T](), T(0.4), T(0.3))
        for k in 0 ..< 8:
          var bd = defaultBodyDef(boxShape(vec3(T(0.6), T(0.04), T(0.06))), btDynamic,
            vec3(T(-3.0 + float(k) * 0.85), T(1.5 + float(k mod 3) * 0.4), T(0)), mass = T(1))
          bd.linVel = vec3(T(15.0 * (if k mod 2 == 0: 1.0 else: -1.0)), T(-25.0), T(0))
          bd.angVel = vec3(T(5.0), T(25.0), T(35.0))
          bd.restitution = T(0.4)
          bd.ccdEnabled = true
          discard result.createBody(bd)

      let dt = T(1.0 / 60.0)
      var wSerial = buildCcdWorld()
      for _ in 0 ..< 30:
        wSerial.step(dt)
      let refHash = wSerial.worldStateHash()

      for nt in [1, 2, 4, 8]:
        var wPar = buildCcdWorld()
        var pool = initForkJoinPool(nt)
        for _ in 0 ..< 30:
          wPar.stepParallel(dt, pool)
        let h = wPar.worldStateHash()
        pool.shutdown()
        check h == refHash
      echo &"  [{label}] RCCD-10 bitwise hash parity (serial == T=1,2,4,8): 0x{refHash:016x}"

runSuite[float32]("float32")
runSuite[float64]("float64")
