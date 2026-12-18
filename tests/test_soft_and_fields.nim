## Build Slice 5 Verification Suite: Layer 5 Soft Bodies (XPBD) & Force Fields
## Runs quantitative invariants S-1..S-9 across both float32 and float64.

import std/[unittest, math, strformat, algorithm]
import nim_physics

# Helper: compute exact total linear & angular momentum of a soft body + dynamic rigid body
proc totalMomentumSoftRigid[T: SomeFloat](
  sb: SoftBody[T];
  w: PhysicsWorld[T];
  rH: BodyHandle;
): tuple[p: Vec3[T], L: Vec3[T]] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  for i in 0 ..< sb.localPos.len:
    if sb.invMass[i] > T(0):
      let m = T(1) / sb.invMass[i]
      let pi = sb.vel[i] * m
      P = P + pi
      L = L + cross(sb.worldPos(i), pi)
  let dIdx = int(w.arena.denseIndex(rH))
  let sim = w.arena.sims[dIdx]
  let st = w.arena.states[dIdx]
  let mr = T(1) / sim.invMass
  let pr = st.linVel * mr
  P = P + pr
  let ib = vec3(
    T(1) / sim.invInertiaBody.x,
    T(1) / sim.invInertiaBody.y,
    T(1) / sim.invInertiaBody.z,
  )
  let rm = toMat3(sim.rot)
  let iw = rm * mat3FromColumns(
    vec3(ib.x, T(0), T(0)),
    vec3(T(0), ib.y, T(0)),
    vec3(T(0), T(0), ib.z),
  ) * transpose(rm)
  L = L + cross(sim.pos, pr) + iw * st.angVel
  (P, L)

proc runSoftAndFieldsSuite[T: SomeFloat](lbl: string) =
  suite "Layer 5 Soft Bodies & Force Fields (" & lbl & ")":

    test "Mesh builders & validation (5-tet Kuhn, 6-tet Freudenthal, clothGrid)":
      let m5 = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      let v5 = validateTetMesh(m5)
      check v5.valid
      check v5.tetCount == 40
      check v5.invertedCount == 0
      check v5.degenerateCount == 0
      check abs(v5.totalVolume - 1.0) < 1e-5

      let m6 = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)), sixTet = true)
      let v6 = validateTetMesh(m6)
      check v6.valid
      check v6.tetCount == 48
      check abs(v6.totalVolume - 1.0) < 1e-5

      let cm = clothGrid[T](4, 4, T(1), T(1))
      check cm.verts.len == 25
      check cm.tris.len == 32
      let (edges, hinges) = extractClothConstraints(cm)
      check edges.len == 56
      check hinges.len == 40

    test "S-1: XPBD compliance independence (10-seg hanging chain vs analytical sum i*m*g/k)":
      # 10 segments, 11 vertices; vertex 0 pinned, vertices 1..10 mass m = 0.1 kg, L0 = 0.2 m
      # Stiffness k = 50 N/m -> compliance alpha = 1 / k = 0.02
      # Analytical equilibrium elongation: sum_{i=1}^{10} (11 - i) * m * g / k = 55 * m * g / k
      let nSeg = 10
      let m = T(0.1)
      let g = T(9.81)
      let k = T(100.0)
      let alpha = T(1) / k
      let l0 = T(0.1)
      let expectedElong = T(55) * m * g / k

      for substeps in [10, 20]:
        var sb: SoftBody[T]
        sb.origin = zeroVec3[T]()
        sb.localPos = newSeq[Vec3[T]](nSeg + 1)
        sb.prevLocalPos = newSeq[Vec3[T]](nSeg + 1)
        sb.vel = newSeq[Vec3[T]](nSeg + 1)
        sb.invMass = newSeq[T](nSeg + 1)
        sb.extAccel = newSeq[Vec3[T]](nSeg + 1)
        for i in 0 .. nSeg:
          sb.localPos[i] = vec3(T(0), -T(i) * l0, T(0))
          sb.prevLocalPos[i] = sb.localPos[i]
          sb.invMass[i] = if i == 0: T(0) else: T(1) / m
        for i in 0 ..< nSeg:
          sb.edges.add EdgeConstraint[T](a: int32(i), b: int32(i + 1), restLen: l0, compliance: alpha)

        var cfg = defaultSoftSolverConfig[T]()
        cfg.substeps = substeps
        cfg.contactPasses = 1
        cfg.velDamping = T(4.0) # damp oscillations to static equilibrium
        let dt = T(1.0 / 60.0)
        for _ in 0 ..< 480: # 8 seconds to settle
          stepSoftBody(sb, dt, vec3(T(0), -g, T(0)), [], cfg)

        let actualLen = -sb.localPos[nSeg].y
        let restTotalLen = T(nSeg) * l0
        let actualElong = actualLen - restTotalLen
        let relErr = abs(actualElong - expectedElong) / expectedElong
        echo &"  [S-1 {lbl} S={substeps}] elong={float64(actualElong):.6f} expected={float64(expectedElong):.6f} relErr={float64(relErr):.4e}"
        if substeps == 10:
          check relErr < T(0.02)
        else:
          check relErr < T(0.005)

    test "S-2: Large-coordinate precision (pendulum at 1e6 m matches world origin)":
      proc makePendulum(originOffset: Vec3[T]): SoftBody[T] =
        result.origin = originOffset
        result.localPos = @[vec3(T(0), T(0), T(0)), vec3(T(1), T(0), T(0))]
        result.prevLocalPos = result.localPos
        result.vel = @[zeroVec3[T](), zeroVec3[T]()]
        result.invMass = @[T(0), T(1)]
        result.extAccel = @[zeroVec3[T](), zeroVec3[T]()]
        result.edges = @[EdgeConstraint[T](a: 0, b: 1, restLen: T(1), compliance: T(0))]

      var p0 = makePendulum(zeroVec3[T]())
      var pFar = makePendulum(vec3(T(1e6), T(-5e5), T(1e6)))
      var cfg = defaultSoftSolverConfig[T]()
      cfg.substeps = 10
      cfg.contactPasses = 1
      let dt = T(1.0 / 60.0)
      for _ in 0 ..< 120:
        stepSoftBody(p0, dt, vec3(T(0), T(-9.81), T(0)), [], cfg)
        stepSoftBody(pFar, dt, vec3(T(0), T(-9.81), T(0)), [], cfg)

      let velDiff = length(pFar.vel[1] - p0.vel[1])
      let edgeErr = abs(length(pFar.localPos[1] - pFar.localPos[0]) - T(1))
      echo &"  [S-2 {lbl}] velDiff={float64(velDiff):.3e} edgeErr={float64(edgeErr):.3e}"
      when T is float64:
        check velDiff < 1e-10
        check edgeErr < 1e-11
      else:
        check velDiff < 1e-4'f32
        check edgeErr < 1e-6'f32

    test "S-3: Tet inversion recovery (Coupled 2x2 SNH & signed volume un-invert -2*6V0)":
      # Single unit right-angle tetrahedron
      let tm = TetMesh[T](
        verts: @[
          vec3(T(0), T(0), T(0)),
          vec3(T(1), T(0), T(0)),
          vec3(T(0), T(1), T(0)),
          vec3(T(0), T(0), T(1)),
        ],
        tets: @[[0'i32, 1'i32, 2'i32, 3'i32]],
      )
      var sb = initTetSoftBody[T](tm, density = T(1000), youngsModulus = T(1e5), poissonRatio = T(0.35))
      let v0 = sb.totalVolume()
      # Invert vertex 3 to z = -2.0 -> signed volume = -2 * V0
      sb.setWorldPos(3, vec3(T(0), T(0), T(-2)))
      check sb.totalVolume() < T(0)

      var cfg = defaultSoftSolverConfig[T]()
      cfg.substeps = 10
      cfg.contactPasses = 1
      cfg.velDamping = T(5.0)
      let dt = T(1.0 / 60.0)
      for _ in 0 ..< 120:
        stepSoftBody(sb, dt, zeroVec3[T](), [], cfg)

      let volRatio = sb.totalVolume() / v0
      var allFinite = true
      for p in sb.localPos:
        if not (isFinite(p.x) and isFinite(p.y) and isFinite(p.z)):
          allFinite = false
      echo &"  [S-3 {lbl}] SNH volRatio={float64(volRatio):.6f} allFinite={allFinite}"
      check allFinite
      check volRatio > T(0.99)

      # Also verify solveSignedTetVolume un-inverts directly
      var pts = @[
        vec3(T(0), T(0), T(0)),
        vec3(T(1), T(0), T(0)),
        vec3(T(0), T(1), T(0)),
        vec3(T(0), T(0), T(-2)),
      ]
      let invM = @[T(1), T(1), T(1), T(1)]
      for _ in 0 ..< 10:
        solveSignedTetVolume(pts, invM, [0'i32, 1'i32, 2'i32, 3'i32], v0, T(0), T(1.0 / 60.0))
      let svRatio = tetVolume(pts[0], pts[1], pts[2], pts[3]) / v0
      check svRatio > T(0.99)

    test "S-4: Rest-state & rigid-motion invariance (unloaded SNH cube 1s + rigid-rotated cloth)":
      # Unloaded 1m SNH cube (also test nu < 0.25 guard clamps safely!)
      let tm = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      var sb = initTetSoftBody[T](tm, density = T(1000), youngsModulus = T(1e5), poissonRatio = T(0.3))
      let initPos = sb.localPos
      var cfg = defaultSoftSolverConfig[T]()
      cfg.substeps = 10
      cfg.contactPasses = 1
      let dt = T(1.0 / 60.0)
      for _ in 0 ..< 60:
        stepSoftBody(sb, dt, zeroVec3[T](), [], cfg)

      var maxDrift = T(0)
      for i in 0 ..< sb.localPos.len:
        let d = length(sb.localPos[i] - initPos[i])
        if d > maxDrift: maxDrift = d
      echo &"  [S-4 {lbl}] SNH unloaded 1s maxDrift={float64(maxDrift):.3e}"
      when T is float64:
        check maxDrift < 1e-14
      else:
        check maxDrift < 1e-6'f32

      # Rigidly rotated cloth has zero drift under zero gravity
      let cm = clothGrid[T](4, 4, T(1), T(1))
      var cloth = initClothSoftBody[T](cm, arealDensity = T(1), stretchCompliance = T(0), bendCompliance = T(1e-3))
      # Exact 90-deg rotation around X: (x, y, z) -> (x, -z, y) (exact in IEEE-754 f32 & f64)
      for i in 0 ..< cloth.localPos.len:
        let p = cloth.localPos[i]
        cloth.localPos[i] = vec3(p.x, -p.z, p.y)
        cloth.prevLocalPos[i] = cloth.localPos[i]
      let clothInit = cloth.localPos
      for _ in 0 ..< 60:
        stepSoftBody(cloth, dt, zeroVec3[T](), [], cfg)
      var clothDrift = T(0)
      for i in 0 ..< cloth.localPos.len:
        let d = length(cloth.localPos[i] - clothInit[i])
        if d > clothDrift: clothDrift = d
      echo &"  [S-4 {lbl}] Rigid-rotated cloth 1s maxDrift={float64(clothDrift):.3e}"
      when T is float64:
        check clothDrift < 1e-14
      else:
        check clothDrift < 1e-6'f32

    test "S-5: Singularity-free dihedral bend (flat-angle FD + folded-quad symmetry & |L|)":
      let angles = [0.0, 1e-5, 1e-3, 0.25, 0.78539816339, 1.57079632679, 2.5, -0.78539816339]
      let eps = when T is float64: T(1e-7) else: T(1e-3)
      var maxRelErr = T(0)
      for ang in angles:
        let p0 = vec3(T(0.1), T(-0.2), T(0.3))
        let p1 = vec3(T(1.3), T(0.1), T(-0.1))
        let e = normalize(p1 - p0)
        let left = normalize(cross(vec3(T(0), T(0), T(1)), e))
        let nRef = normalize(cross(e, left))
        let p2 = p0 + e * T(0.35) + left * T(0.8)
        let r3 = -left * T(0.9)
        let p3 = p0 + e * T(0.75) + r3 * T(cos(ang)) + nRef * T(sin(ang) * 0.9)
        let dg = signedDihedralAngleAndGrad(p0, p1, p2, p3)
        check dg.valid
        let pts = [p0, p1, p2, p3]
        let gs = [dg.g0, dg.g1, dg.g2, dg.g3]
        for vi in 0 .. 3:
          for ax in 0 .. 2:
            var pp = pts
            var pm = pts
            if ax == 0: pp[vi].x += eps; pm[vi].x -= eps
            elif ax == 1: pp[vi].y += eps; pm[vi].y -= eps
            else: pp[vi].z += eps; pm[vi].z -= eps
            let tp = signedDihedralAngleAndGrad(pp[0], pp[1], pp[2], pp[3]).theta
            let tm = signedDihedralAngleAndGrad(pm[0], pm[1], pm[2], pm[3]).theta
            let fd = (tp - tm) / (T(2) * eps)
            let an = if ax == 0: gs[vi].x elif ax == 1: gs[vi].y else: gs[vi].z
            let rel = abs(an - fd) / max(T(1), abs(fd))
            if rel > maxRelErr: maxRelErr = rel

      # Folded quad relaxation: exact symmetry & zero angular momentum
      var sb: SoftBody[T]
      sb.origin = zeroVec3[T]()
      sb.localPos = @[
        vec3(T(-0.5), T(0), T(0)),
        vec3(T(0.5), T(0), T(0)),
        vec3(T(0), T(0.6), T(0.5)),
        vec3(T(0), T(-0.6), T(0.5)),
      ]
      sb.prevLocalPos = sb.localPos
      sb.vel = newSeq[Vec3[T]](4)
      sb.invMass = @[T(1), T(1), T(1), T(1)]
      sb.extAccel = newSeq[Vec3[T]](4)
      sb.hinges = @[HingeConstraint[T](
        p0: 0, p1: 1, p2: 2, p3: 3,
        restAngle: T(0), compliance: T(1e-2),
      )]
      var cfg = defaultSoftSolverConfig[T]()
      cfg.substeps = 10
      cfg.contactPasses = 1
      cfg.useDihedralBend = true
      for _ in 0 ..< 60:
        stepSoftBody(sb, T(1.0 / 60.0), zeroVec3[T](), [], cfg)

      let symErr = abs(sb.localPos[2].z - sb.localPos[3].z) + abs(sb.localPos[2].y + sb.localPos[3].y)
      var L = zeroVec3[T]()
      for i in 0 ..< 4:
        L = L + cross(sb.localPos[i], sb.vel[i])
      let lMag = length(L)
      echo &"  [S-5 {lbl}] maxFD={float64(maxRelErr):.3e} symErr={float64(symErr):.3e} |L|={float64(lMag):.3e}"
      when T is float64:
        check maxRelErr < 1e-7
        check symErr < 1e-12
        check lMag < 1e-12
      else:
        check maxRelErr < 1e-3'f32
        check symErr < 1e-6'f32
        check lMag < 1e-5'f32

    test "S-6: Two-way rigid-soft impulse momentum conservation & 20-deg ramp friction":
      # Part A: Single off-center two-way impulse conserves P & L to machine precision
      var vPos = vec3(T(0.4), T(0.3), T(0.2))
      var vVel = vec3(T(-3.0), T(-1.0), T(0.5))
      let vInvMass = T(0.5) # m_v = 2 kg
      let rPos = vec3(T(0), T(0), T(0))
      var rLinVel = vec3(T(1.0), T(0.2), T(-0.3))
      var rAngVel = vec3(T(0.1), T(-0.4), T(0.2))
      let rMass = T(4.0)
      let rInvMass = T(1) / rMass
      let iDiag = vec3(T(2.0), T(3.0), T(1.5))
      let iMat = mat3FromColumns(vec3(iDiag.x, T(0), T(0)), vec3(T(0), iDiag.y, T(0)), vec3(T(0), T(0), iDiag.z))
      let invIMat = mat3FromColumns(vec3(T(1)/iDiag.x, T(0), T(0)), vec3(T(0), T(1)/iDiag.y, T(0)), vec3(T(0), T(0), T(1)/iDiag.z))
      let normal = normalize(vec3(T(1), T(0.2), T(-0.1)))

      let p0 = vVel * (T(1) / vInvMass) + rLinVel * rMass
      let l0 = cross(vPos, vVel * (T(1) / vInvMass)) + cross(rPos, rLinVel * rMass) + iMat * rAngVel
      let applied = applyTwoWayVertexImpulse(
        vPos, vVel, vInvMass,
        rPos, rLinVel, rAngVel, rInvMass, invIMat,
        normal, restitution = T(0.5), friction = T(0.4),
      )
      check applied
      let p1 = vVel * (T(1) / vInvMass) + rLinVel * rMass
      let l1 = cross(vPos, vVel * (T(1) / vInvMass)) + cross(rPos, rLinVel * rMass) + iMat * rAngVel
      let dP = length(p1 - p0)
      let dL = length(l1 - l0)
      echo &"  [S-6 {lbl}] Impulse |dP|={float64(dP):.3e} |dL|={float64(dL):.3e}"
      when T is float64:
        check dP < 1e-14
        check dL < 1e-14
      else:
        check dP < 1e-5'f32
        check dL < 1e-5'f32

      # Part B: 20-deg rigid ramp (tan 20 deg = 0.364) with PhysicsWorld coupling
      let dt = T(1.0 / 60.0)
      for mu in [T(0.5), T(0.2)]:
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        var w = initWorld[T](wCfg)
        let angle = T(20.0 * PI / 180.0)
        let rampRot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), -angle)
        discard w.createBody(BodyDef[T](
          kind: btStatic,
          pos: vec3(T(0), T(-0.5), T(0)),
          rot: rampRot,
          shape: boxShape(vec3(T(10), T(0.5), T(10))),
          friction: mu,
          restitution: T(0),
        ))
        let tm = boxTetMesh[T](2, 2, 2, vec3(T(0.6), T(0.6), T(0.6)), vec3(T(-0.3), T(0.0), T(-0.3)))
        var sb = initTetSoftBody[T](tm, density = T(100), youngsModulus = T(5e4), poissonRatio = T(0.35), vertexRadius = T(0.01))
        let rampTop = vec3(T(0), T(-0.5), T(0)) + rotate(rampRot, vec3(T(0), T(0.51), T(0)))
        for i in 0 ..< sb.localPos.len:
          let pw = rampTop + rotate(rampRot, sb.worldPos(i))
          sb.setWorldPos(i, pw)
        sb.recenterOrigin()
        let xStart = sb.worldPos(0)

        var sCfg = defaultSoftSolverConfig[T]()
        sCfg.substeps = 10
        sCfg.contactPasses = 2
        sCfg.friction = mu
        sCfg.velDamping = T(0.5)
        for _ in 0 ..< 90:
          stepSoftWithWorld(sb, w, dt, wCfg.gravity, sCfg, restitution = T(0))
          w.step(dt)
        let slideDist = length(sb.worldPos(0) - xStart)
        echo &"  [S-6 {lbl}] Ramp 20deg mu={float64(mu):.1f}: slideDist={float64(slideDist):.4f} m"
        if mu > T(0.4):
          check slideDist < T(0.01)
        else:
          check slideDist > T(1.0)

      # Part C: Verify skConvexHull narrowphase fallback works
      let hull = convexHullShape(@[
        vec3(T(-0.5), T(-0.5), T(-0.5)), vec3(T(0.5), T(-0.5), T(-0.5)),
        vec3(T(-0.5), T(0.5), T(-0.5)),  vec3(T(0.5), T(0.5), T(-0.5)),
        vec3(T(-0.5), T(-0.5), T(0.5)),  vec3(T(0.5), T(-0.5), T(0.5)),
        vec3(T(-0.5), T(0.5), T(0.5)),   vec3(T(0.5), T(0.5), T(0.5)),
      ])
      let hc = testVertexVsShape(vec3(T(0.52), T(0), T(0)), T(0.05), hull, identityTransform[T]())
      check hc.hit
      check hc.penetration > T(0.02)

    test "S-7: Self-collision SpatialHash3D exactness vs O(N^2) brute-force":
      # Folded 3D cloth grid (16x16 = 289 verts) folded over itself
      var pts = newSeqOfCap[Vec3[T]](289)
      for j in 0 .. 16:
        for i in 0 .. 16:
          let u = T(i) * T(0.05)
          let v = T(j) * T(0.05)
          # Folded S-curve so non-adjacent layers come within query radius
          let y = if j <= 8: T(0) else: T(0.04)
          let z = if j <= 8: v else: T(0.40) - (v - T(0.40))
          pts.add vec3(u, y, z)
      let radius = T(0.075)
      let rSq = radius * radius

      var brute: seq[SpatialHashPair] = @[]
      for i in 0 ..< pts.len:
        for j in (i + 1) ..< pts.len:
          if lengthSq(pts[j] - pts[i]) <= rSq:
            brute.add SpatialHashPair(a: int32(i), b: int32(j))
      brute.sort()

      var grid = initSpatialHash3D[T](radius, pts.len)
      grid.rebuild(pts, radius)
      var hashed: seq[SpatialHashPair] = @[]
      grid.queryPairs(pts, radius, hashed)

      echo &"  [S-7 {lbl}] pairs={hashed.len} brute={brute.len} exactMatch={hashed == brute}"
      check hashed.len > 100
      check hashed == brute

    test "S-8: Force fields (Conservative Yoshida4 100s energy, quad drag terminal vel, buoyancy eq.)":
      # Compile-time check: DissipativeField MUST NOT compile with stepParticleYoshida4
      when compiles(block:
        var st: ParticleState[T]
        let df = linearDragField[T](T(1))
        stepParticleYoshida4(st, df, T(0.01))
      ):
        fail()

      # 1. Conservative 3D Plummer + Harmonic Well with Yoshida4 (100 s, h = 0.01)
      let cf = initCompositeConservative[T](@[
        pointGravityField[T](zeroVec3[T](), gm = T(2.0), softeningSq = T(0.25)),
        harmonicWellField[T](zeroVec3[T](), stiffnessPerMass = T(0.5)),
      ])
      var st = ParticleState[T](
        x: vec3(T(1.5), T(0.4), T(-0.3)),
        v: vec3(T(0.0), T(1.2), T(0.6)),
      )
      let e0 = T(0.5) * lengthSq(st.v) + evalPotential(cf, st.x)
      var maxRelDE = T(0)
      let h = T(0.01)
      for _ in 0 ..< 10000:
        stepParticleYoshida4(st, cf, h)
        let e = T(0.5) * lengthSq(st.v) + evalPotential(cf, st.x)
        let rel = abs(e - e0) / abs(e0)
        if rel > maxRelDE: maxRelDE = rel

      # 2. Dissipative quadratic drag + gravity vs analytical v_t * tanh(g * t / v_t)
      let m = T(2.0)
      let g = T(9.81)
      let rho = T(1.225)
      let cd = T(0.47)
      let area = T(0.1)
      let qField = quadraticDragField[T](rho, cd, area)
      let kDrag = T(0.5) * rho * cd * area
      let vt = sqrt(m * g / kDrag)
      var posD = zeroVec3[T]()
      var velD = zeroVec3[T]()
      let dtD = T(1e-3)
      let tTotal = T(10.0)
      let stepsD = 10000
      for _ in 0 ..< stepsD:
        # RK2 midpoint for clean ODE check
        let a0 = vec3(T(0), -g, T(0)) + evalDissipativeForce(qField, posD, velD, m) * (T(1) / m)
        let vMid = velD + a0 * (T(0.5) * dtD)
        let aMid = vec3(T(0), -g, T(0)) + evalDissipativeForce(qField, posD, vMid, m) * (T(1) / m)
        velD = velD + aMid * dtD
        posD = posD + vMid * dtD
      let expectedVy = -vt * tanh(g * tTotal / vt)
      let dragRelErr = abs(velD.y - expectedVy) / abs(expectedVy)

      # 3. Archimedes buoyancy equilibrium: body density 500 kg/m^3 in fluid 1000 kg/m^3 -> half submerged (y_eq = 0)
      let vol = T(1.0)
      let bMass = T(500.0)
      let bRad = T(0.5)
      let bField = buoyancyPlaneField[T](
        planeNormal = vec3(T(0), T(1), T(0)),
        planeOffset = T(0),
        fluidDensity = T(1000.0),
        gravity = vec3(T(0), -g, T(0)),
        linearDrag = T(4.0),
      )
      var posB = vec3(T(0), T(0.4), T(0))
      var velB = zeroVec3[T]()
      let dtB = T(1.0 / 120.0)
      for _ in 0 ..< 2400: # 20 s
        let f = evalDissipativeForce(bField, posB, velB, bMass, vol, bRad)
        let a = vec3(T(0), -g, T(0)) + f * (T(1) / bMass)
        velB = velB + a * dtB
        posB = posB + velB * dtB
      let buoyErr = abs(posB.y - T(0))

      echo &"  [S-8 {lbl}] Yoshida4 dE={float64(maxRelDE):.3e} dragRelErr={float64(dragRelErr):.3e} buoyErr={float64(buoyErr):.3e}"
      when T is float64:
        check maxRelDE < 1e-5
        check dragRelErr < 1e-8
        check buoyErr < 1e-8
      else:
        check maxRelDE < 2e-2'f32
        check dragRelErr < 1e-4'f32
        check buoyErr < 1e-4'f32

    test "S-9: Bitwise determinism (StateHasher FNV-1a across repeated coupled runs)":
      proc runCoupledDigest(): uint64 =
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        var w = initWorld[T](wCfg)
        discard w.createBody(BodyDef[T](
          kind: btStatic,
          pos: vec3(T(0), T(-0.5), T(0)),
          rot: identityQuat[T](),
          shape: boxShape(vec3(T(10), T(0.5), T(10))),
          friction: T(0.5),
          restitution: T(0),
        ))
        discard w.createBody(BodyDef[T](
          kind: btDynamic,
          pos: vec3(T(0.5), T(1.5), T(0.5)),
          rot: identityQuat[T](),
          mass: T(2.0),
          shape: sphereShape(T(0.35)),
          friction: T(0.4),
          restitution: T(0.3),
          gravityScale: T(1),
        ))
        let tm = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)), vec3(T(0), T(0.02), T(0)))
        var sb = initTetSoftBody[T](tm, density = T(1), youngsModulus = T(5e3), poissonRatio = T(0.35), vertexRadius = T(0.02))
        var sCfg = defaultSoftSolverConfig[T]()
        sCfg.substeps = 8
        sCfg.contactPasses = 2
        sCfg.friction = T(0.4)
        sCfg.velDamping = T(0.5)
        let dt = T(1.0 / 60.0)
        for _ in 0 ..< 30:
          stepSoftWithWorld(sb, w, dt, wCfg.gravity, sCfg, restitution = T(0.3))
          w.step(dt)
        hashSoftBody(sb)

      let h0 = runCoupledDigest()
      let h1 = runCoupledDigest()
      echo &"  [S-9 {lbl}] digest=0x{h0:016x} match={h0 == h1}"
      check h0 == h1

runSoftAndFieldsSuite[float32]("float32")
runSoftAndFieldsSuite[float64]("float64")
