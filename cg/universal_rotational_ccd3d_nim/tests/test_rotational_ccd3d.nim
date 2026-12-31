import std/[math, unittest]
import rotational_ccd3d_lib

proc runSuite[T: SomeFloat](label: string) =
  suite "RotationalCcd3D (" & label & ")":
    test "sweptRotationalAabb contains swept poses for large rotation":
      let rod = boxShape(vec3(T(1.0), T(0.05), T(0.05)))
      let m = RigidMotion[T](
        pos0: vec3(T(0), T(0), T(0)),
        rot0: identityQuat[T](),
        disp: vec3(T(0.5), T(-0.2), T(0.1)),
        dTheta: vec3(T(0), T(0), T(PI * 1.5)),
        localXf: identityTransform[T](),
      )
      let sw = sweptRotationalAabb(rod, m)
      for k in 0 .. 40:
        let t = T(k) / T(40)
        let ab = computeAabb(rod, evalTransform(m, t))
        check ab.min.x >= sw.min.x - T(1e-4)
        check ab.min.y >= sw.min.y - T(1e-4)
        check ab.min.z >= sw.min.z - T(1e-4)
        check ab.max.x <= sw.max.x + T(1e-4)
        check ab.max.y <= sw.max.y + T(1e-4)
        check ab.max.z <= sw.max.z + T(1e-4)

    test "toiQApca catches bilateral tumbling box impact and TriShape impact":
      let boxA = boxShape(vec3(T(0.5), T(0.1), T(0.15)))
      let boxB = boxShape(vec3(T(0.3), T(0.35), T(0.15)))
      let mA = RigidMotion[T](
        pos0: vec3(T(-1.2), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(1.6), T(0), T(0)), dTheta: vec3(T(0.3), T(1.5), T(1.1)),
        localXf: identityTransform[T](),
      )
      let mB = RigidMotion[T](
        pos0: vec3(T(1.2), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(-1.6), T(0), T(0)), dTheta: vec3(T(-0.4), T(-1.2), T(0.8)),
        localXf: identityTransform[T](),
      )
      let r = toiQApca(boxA, mA, boxB, mB)
      check r.status == tsHit
      check r.toi > T(0) and r.toi < T(1)

      let tri = triShape(vec3(T(-2), T(0), T(-2)), vec3(T(2), T(0), T(-2)), vec3(T(0), T(0), T(2)))
      let mFall = RigidMotion[T](
        pos0: vec3(T(0), T(1.0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(0), T(-2.0), T(0)), dTheta: vec3(T(0), T(0), T(1.2)),
        localXf: identityTransform[T](),
      )
      let mStatic = RigidMotion[T](
        pos0: zeroVec3[T](), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T](),
      )
      let rt = toiQApca(boxA, mFall, tri, mStatic)
      check rt.status == tsHit
      check rt.toi > T(0) and rt.toi < T(1)

    test "toiQApca avoids Zeno stall on grazing miss":
      let rod = boxShape(vec3(T(1.0), T(0.02), T(0.02)))
      let wall = boxShape(vec3(T(2.0), T(0.1), T(1.0)))
      let mA = RigidMotion[T](
        pos0: zeroVec3[T](), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(PI * 0.5)),
        localXf: identityTransform[T](),
      )
      let mB = RigidMotion[T](
        pos0: vec3(T(0), T(1.121375), T(0)), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T](),
      )
      let r = toiQApca(rod, mA, wall, mB)
      check r.status == tsSeparated
      check r.iterations < 40


    test "v1.1.0: touching within targetDist at t=0 approaching vs separating gate":
      let sA = sphereShape(T(0.1))
      let sB = boxShape(vec3(T(0.1), T(1.0), T(1.0)))
      let mB = RigidMotion[T](
        pos0: zeroVec3[T](), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](),
        localXf: identityTransform[T](),
      )
      # Gap = 5e-5 <= targetDist (1e-4)
      let mApproach = RigidMotion[T](
        pos0: vec3(T(-0.20005), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(1.0), T(0), T(0)), dTheta: zeroVec3[T](),
        localXf: identityTransform[T](),
      )
      let rApp = toiQApca(sA, mApproach, sB, mB)
      check rApp.status == tsHit
      check rApp.toi == T(0)

      let mSep = RigidMotion[T](
        pos0: vec3(T(-0.20005), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(-1.0), T(0), T(0)), dTheta: zeroVec3[T](),
        localXf: identityTransform[T](),
      )
      let rSep = toiQApca(sA, mSep, sB, mB)
      check rSep.status == tsSeparated


    test "v1.2.0: zero-copy mixin bridge procs match direct rotational CCD":
      let sA = sphereShape(T(0.1))
      let sB = boxShape(vec3(T(0.1), T(1.0), T(1.0)))
      let mA = RigidMotion[T](
        pos0: vec3(T(-1.0), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(2.0), T(0), T(0)), dTheta: vec3(T(0), T(0.5), T(0)),
        localXf: identityTransform[T](),
      )
      let mB = RigidMotion[T](
        pos0: zeroVec3[T](), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](),
        localXf: identityTransform[T](),
      )
      let xfRef = evalTransform(mA, T(0.5))
      let xfBr = bridgeEvalTransform[T, RigidMotion[T]](mA, T(0.5))
      check xfRef.translation == xfBr.translation
      let gjkRef = gjkClosestDirect(sA, evalTransform(mA, T(0)), sB, evalTransform(mB, T(0)), vec3(T(1), T(0), T(0)))
      let gjkBr = bridgeGjkClosestDirect[T, ConvexShape[T], ConvexShape[T], Transform[T]](
        sA, evalTransform(mA, T(0)), sB, evalTransform(mB, T(0)), vec3(T(1), T(0), T(0)))
      check gjkRef.distance == gjkBr.distance
      let toiRef = toiQApca(sA, mA, sB, mB)
      let toiBr = bridgeToiQApca[T, ConvexShape[T], ConvexShape[T], RigidMotion[T]](sA, mA, sB, mB)
      check toiRef.status == toiBr.status
      check toiRef.toi == toiBr.toi
      let aabbRef = sweptRotationalAabb(sA, mA)
      let aabbBr = bridgeSweptRotationalAabb[T, ConvexShape[T], RigidMotion[T]](sA, mA)
      check aabbRef.min == aabbBr.min
      check aabbRef.max == aabbBr.max

    test "coreAxisRadius removes the rotation-invariant rounding shell":
      let u = vec3(T(0), T(0), T(1))
      let q = identityQuat[T]()
      let id = identityTransform[T]()
      check coreAxisRadius(sphereShape(T(0.05)), id, q, u) == T(0)
      let off = transform(q, vec3(T(0.3), T(0.4), T(2)))
      check abs(coreAxisRadius(sphereShape(T(0.05)), off, q, u) - T(0.5)) <= T(1e-6)
      let cap = capsuleShape(T(0.1), T(0.5))
      let ux = vec3(T(1), T(0), T(0))
      check abs(coreAxisRadius(cap, id, q, ux) - T(0.5)) <= T(1e-6)
      check abs(computeAxisRadius(cap, id, q, ux) - T(0.6)) <= T(1e-6)
      let bx = boxShape(vec3(T(0.3), T(0.4), T(0.5)))
      check coreAxisRadius(bx, id, q, u) == computeAxisRadius(bx, id, q, u)
      let hull = convexHullShape(@[vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1))], T(0.02))
      check abs(computeAxisRadius(hull, id, q, u) - coreAxisRadius(hull, id, q, u) - T(0.02)) <= T(1e-6)
      let tri = triShape(vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1)), T(0.01))
      check abs(computeAxisRadius(tri, id, q, u) - coreAxisRadius(tri, id, q, u) - T(0.01)) <= T(1e-6)

    test "spinning sphere separating at grazing distance is not a time-zero hit":
      let ball = sphereShape(T(0.05))
      let wall = boxShape(vec3(T(0.02), T(3), T(6)))
      # Wall face at x = 0.05 near the origin so float32 GJK normals stay accurate at 1e-5 m gaps.
      let mWall = RigidMotion[T](pos0: vec3(T(0.07), T(0), T(0)), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
      for gap in [T(1e-5), T(5e-5), T(9e-5)]:
        for spin in [T(0.1), T(0.5), T(3.0)]:
          let mBall = RigidMotion[T](pos0: vec3(-gap, T(0), T(0)), rot0: identityQuat[T](),
            disp: vec3(T(-0.002), T(0.0044), T(-0.0258)), dTheta: vec3(T(0.2), spin, T(-0.4)),
            localXf: identityTransform[T]())
          let r = toiQApca(ball, mBall, wall, mWall)
          check r.status != tsHit
          # planted control: the 1.2.0 bound (full radius) would have reported approach
          let n0 = vec3(T(-1), T(0), T(0))
          check dot(mWall.disp - mBall.disp, n0) + T(0.05) * length(cross(mBall.dTheta, n0)) > T(0)
          let rb = bridgeToiQApca[T, ConvexShape[T], ConvexShape[T], RigidMotion[T]](ball, mBall, wall, mWall)
          check rb.status == r.status
      # approaching at the same grazing distance is still a hit at t = 0
      let mIn = RigidMotion[T](pos0: vec3(-T(5e-5), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(0.01), T(0), T(0)), dTheta: vec3(T(0), T(3), T(0)), localXf: identityTransform[T]())
      let rin = toiQApca(ball, mIn, wall, mWall)
      check rin.status == tsHit
      check rin.toi == T(0)

    test "spinning rounded shapes still stop at a thin wall":
      let wall = boxShape(vec3(T(0.005), T(1), T(1)))
      let mWall = RigidMotion[T](pos0: zeroVec3[T](), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
      let shapes = @[capsuleShape(T(0.05), T(0.2)),
        convexHullShape(@[vec3(T(0.1), T(0), T(0)), vec3(T(-0.1), T(0), T(0)), vec3(T(0), T(0.1), T(0)),
                          vec3(T(0), T(-0.1), T(0)), vec3(T(0), T(0), T(0.1)), vec3(T(0), T(0), T(-0.1))], T(0.03))]
      for sh in shapes:
        let m = RigidMotion[T](pos0: vec3(T(-0.6), T(0), T(0)), rot0: identityQuat[T](),
          disp: vec3(T(1.2), T(0), T(0)), dTheta: vec3(T(0.5), T(4), T(1)), localXf: identityTransform[T]())
        let r = toiQApca(sh, m, wall, mWall)
        check r.status == tsHit
        check r.toi > T(0) and r.toi < T(1)
        let g = gjkClosestDirect(sh, evalTransform(m, r.toi), wall, evalTransform(mWall, r.toi), zeroVec3[T]())
        when T is float64:
          check not g.intersecting
        else:
          # float32: the stop pose may touch within GJK tolerance; slightly earlier must be clear
          let g2 = gjkClosestDirect(sh, evalTransform(m, r.toi - T(1e-3)), wall, evalTransform(mWall, T(0)), zeroVec3[T]())
          check not g2.intersecting

runSuite[float32]("float32")
runSuite[float64]("float64")
