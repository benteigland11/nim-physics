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

    test "octagon reduction preserves deepest point and picks 4 distinct points":
      var pts: seq[Vec3[T]] = @[]
      var depths: seq[T] = @[]
      for i in 0 ..< 8:
        let ang = T(i) * T(PI * 0.25)
        pts.add(vec3(cos(ang), T(0), sin(ang)))
        depths.add(if i == 5: T(0.3) else: T(0.1))
      let chosen = reduceManifoldTo4(pts, depths, vec3(T(0), T(1), T(0)))
      check chosen.len == 4
      check 5 in chosen

runSuite[float32]("float32")
runSuite[float64]("float64")
