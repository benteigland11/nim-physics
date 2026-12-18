import std/[algorithm, math, unittest]
import static_bvh3d_lib

proc runSuite[T: SomeFloat](label: string) =
  suite "StaticBvh3D (" & label & ")":
    test "node sizes are 32B (f32) and 56B (f64)":
      when T is float32:
        check sizeof(StaticBvhNode[float32]) == 32
      else:
        check sizeof(StaticBvhNode[float64]) == 56

    test "watertight Woop ray-triangle has 0/10,000 seam leaks":
      let v00 = vec3(T(0), T(0), T(0))
      let v10 = vec3(T(1), T(0), T(0))
      let v01 = vec3(T(0), T(0), T(1))
      let v11 = vec3(T(1), T(0), T(1))
      var leaks = 0
      for i in 0 ..< 10_000:
        let s = T(i) / T(9_999)
        let target = vec3(s, T(0), s)
        let orig = vec3(T(0.3) - s * T(0.2), T(2.0), T(0.7) + s * T(0.1))
        let dir = (target - orig) * T(2.0)
        let h0 = woopRayTriangle(orig, dir, v00, v01, v11, T(1))
        let h1 = woopRayTriangle(orig, dir, v00, v11, v10, T(1))
        if not h0.hit and not h1.hit: inc leaks
      check leaks == 0

    test "flat grid active edges void internal diagonal and preserve boundary":
      let verts = [
        vec3(T(0), T(0), T(0)), vec3(T(1), T(0), T(0)),
        vec3(T(0), T(0), T(1)), vec3(T(1), T(0), T(1)),
      ]
      let indices = [[0'i32, 2'i32, 3'i32], [0'i32, 3'i32, 1'i32]]
      let mesh = buildStaticTriMesh(verts, indices)
      check (mesh.activeEdges[0] and ActiveEdge20) == 0'u8
      check (mesh.activeEdges[1] and ActiveEdge01) == 0'u8
      check (mesh.activeEdges[0] and ActiveEdge01) != 0'u8

      var outTris: array[8, int32]
      let n = queryAabbInto(mesh, aabb3d(vec3(T(0.2), T(-1), T(0.2)), vec3(T(0.8), T(1), T(0.8))), outTris)
      check n == 2
      let rh = raycastTriMesh(mesh, vec3(T(0.25), T(2), T(0.75)), vec3(T(0), T(-4), T(0)))
      check rh.hit
      check abs(rh.fraction - T(0.5)) < T(1e-5)

runSuite[float32]("float32")
runSuite[float64]("float64")
