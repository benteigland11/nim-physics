import std/[math, unittest]
import contact_manifold3d_lib

proc runSuite[T: SomeFloat](label: string) =
  suite "ContactManifold3D (" & label & ")":
    test "aligned square face clipping yields 4 corner contacts":
      let refVerts = [
        vec3(T(-1), T(0), T(1)),
        vec3(T(1), T(0), T(1)),
        vec3(T(1), T(0), T(-1)),
        vec3(T(-1), T(0), T(-1)),
      ]
      let incVerts = [
        vec3(T(-1), T(-0.1), T(1)),
        vec3(T(1), T(-0.1), T(1)),
        vec3(T(1), T(-0.1), T(-1)),
        vec3(T(-1), T(-0.1), T(-1)),
      ]
      let m = clipFacesToManifold3D(refVerts, incVerts, vec3(T(0), T(1), T(0)), 0'u8, 1'u8)
      check m.count == 4
      for i in 0 ..< 4:
        check abs(m.points[i].penetration - T(0.1)) <= T(1e-5)

    test "zero-alloc clipPolygonAgainstPlaneInto matches allocating version":
      let poly = [
        ClipVertex3D[T](point: vec3(T(-1), T(0), T(-1)), featureId: 1'u64),
        ClipVertex3D[T](point: vec3(T(2), T(0), T(-1)), featureId: 2'u64),
        ClipVertex3D[T](point: vec3(T(2), T(0), T(2)), featureId: 3'u64),
        ClipVertex3D[T](point: vec3(T(-1), T(0), T(2)), featureId: 4'u64),
      ]
      let seqOut = clipPolygonAgainstPlane(poly, vec3(T(1), T(0), T(0)), T(1), 5'u8)
      var buf: array[MaxClipVerts3D, ClipVertex3D[T]]
      let nOut = clipPolygonAgainstPlaneInto(poly, vec3(T(1), T(0), T(0)), T(1), 5'u8, buf)
      check nOut == seqOut.len
      for i in 0 ..< nOut:
        check abs(buf[i].point.x - seqOut[i].point.x) <= T(1e-6)
        check abs(buf[i].point.z - seqOut[i].point.z) <= T(1e-6)
        check buf[i].featureId == seqOut[i].featureId

    test "octagon reduction (alloc and Into) preserves deepest point and picks 4 distinct points":
      var pts: seq[Vec3[T]] = @[]
      var depths: seq[T] = @[]
      for i in 0 ..< 8:
        let ang = T(i) * T(PI * 0.25)
        pts.add(vec3(cos(ang), T(0), sin(ang)))
        depths.add(if i == 5: T(0.3) else: T(0.1))
      let chosen = reduceManifoldTo4(pts, depths, vec3(T(0), T(1), T(0)))
      var chosenArr: array[4, int]
      let nInto = reduceManifoldTo4Into(pts, depths, vec3(T(0), T(1), T(0)), chosenArr)
      check chosen.len == 4
      check nInto == 4
      check 5 in chosen
      for i in 0 ..< 4:
        check chosenArr[i] == chosen[i]

    test "clusterContactsByNormalInto collapses flat floor to 1 manifold and preserves 90-deg V-trough as 2":
      # Flat floor with 16 contacts
      var flatRaw: array[16, RawClusterContact3D[T]]
      for i in 0 ..< 16:
        let fx = T(i mod 4) - T(1.5)
        let fz = T(i div 4) - T(1.5)
        flatRaw[i] = RawClusterContact3D[T](
          pointRef: vec3(fx, T(0), fz),
          pointInc: vec3(fx, T(-0.05), fz),
          normal: vec3(T(0), T(1), T(0)),
          penetration: T(0.05) + T(i) * T(1e-4),
          featureId: uint64(i),
        )
      var outM: array[MaxNormalClusters3D, ContactManifold3D[T]]
      let nFlat = clusterContactsByNormalInto(flatRaw, outM)
      check nFlat == 1
      check outM[0].count == 4

      # 90-degree V-trough (normals (+0.707, +0.707, 0) and (-0.707, +0.707, 0))
      let s = T(1.0 / sqrt(2.0))
      let nRight = vec3(s, s, T(0))
      let nLeft = vec3(-s, s, T(0))
      var troughRaw: array[6, RawClusterContact3D[T]]
      for i in 0 ..< 3:
        troughRaw[i] = RawClusterContact3D[T](
          pointRef: vec3(T(0.5), T(0.5), T(i) - T(1)),
          pointInc: vec3(T(0.45), T(0.45), T(i) - T(1)),
          normal: nRight,
          penetration: T(0.07),
          featureId: uint64(i),
        )
        troughRaw[i + 3] = RawClusterContact3D[T](
          pointRef: vec3(T(-0.5), T(0.5), T(i) - T(1)),
          pointInc: vec3(T(-0.45), T(0.45), T(i) - T(1)),
          normal: nLeft,
          penetration: T(0.06),
          featureId: uint64(i + 10),
        )
      let nTrough = clusterContactsByNormalInto(troughRaw, outM)
      check nTrough == 2
      check abs(dot(outM[0].normal, outM[1].normal)) <= T(1e-5)
      # Lexicographic sort guarantees nLeft (x < 0) precedes nRight (x > 0)
      check outM[0].normal.x < outM[1].normal.x

runSuite[float32]("float32")
runSuite[float64]("float64")
