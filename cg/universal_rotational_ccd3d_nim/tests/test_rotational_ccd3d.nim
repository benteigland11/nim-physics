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

runSuite[float32]("float32")
runSuite[float64]("float64")
