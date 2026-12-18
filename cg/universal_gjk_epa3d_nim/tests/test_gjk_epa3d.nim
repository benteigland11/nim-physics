import std/[math, unittest]
import gjk_epa3d_lib

func boxSupport[T: SomeFloat](center, he, dir: Vec3[T]): Vec3[T] =
  vec3(
    center.x + (if dir.x >= T(0): he.x else: -he.x),
    center.y + (if dir.y >= T(0): he.y else: -he.y),
    center.z + (if dir.z >= T(0): he.z else: -he.z),
  )

proc runSuite[T: SomeFloat](label: string) =
  suite "GjkEpa3D (" & label & ")":
    test "GJK closest points on separated boxes":
      let cA = vec3(T(0), T(0), T(0))
      let cB = vec3(T(3.5), T(0), T(0))
      let he = vec3(T(1), T(1), T(1))
      let res = gjkClosestPoints[T](
        proc (d: Vec3[T]): Vec3[T] = boxSupport(cA, he, d),
        proc (d: Vec3[T]): Vec3[T] = boxSupport(cB, he, d),
        vec3(T(-1), T(0), T(0)),
      )
      check not res.intersecting
      check abs(res.distance - T(1.5)) <= T(1e-5)
      check abs(res.normal.x - T(1)) <= T(1e-5)

    test "GJK + float64 EPA penetration depth on overlapping boxes":
      let cA = vec3(T(0), T(0), T(0))
      let cB = vec3(T(1.7), T(0), T(0))
      let he = vec3(T(1), T(1), T(1))
      let sA: SupportFn[T] = proc (d: Vec3[T]): Vec3[T] = boxSupport(cA, he, d)
      let sB: SupportFn[T] = proc (d: Vec3[T]): Vec3[T] = boxSupport(cB, he, d)
      let gjk = gjkClosestPoints(sA, sB, vec3(T(-1), T(0), T(0)))
      check gjk.intersecting
      let epa = epaPenetration(sA, sB, gjk)
      check epa.status == esConverged
      check abs(epa.depth - T(0.3)) <= T(1e-4)
      check abs(epa.normal.x - T(1)) <= T(1e-4)


    test "stack-buffered EPA handles 20:1 thin slabs cleanly":
      check MaxEpaVerts == 72
      check MaxEpaFaces == 256
      check MaxEpaHorizon == 128
      let slabA = proc(d: Vec3[T]): Vec3[T] =
        vec3(
          (if d.x >= T(0): T(2.0) else: T(-2.0)),
          (if d.y >= T(0): T(0.1) else: T(-0.1)),
          (if d.z >= T(0): T(2.0) else: T(-2.0)),
        )
      let slabB = proc(d: Vec3[T]): Vec3[T] =
        vec3(
          (if d.x >= T(0): T(2.0) else: T(-2.0)),
          T(0.15) + (if d.y >= T(0): T(0.1) else: T(-0.1)),
          (if d.z >= T(0): T(2.0) else: T(-2.0)),
        )
      let g = gjkClosestPoints(slabA, slabB)
      check g.intersecting
      let e = epaPenetration(slabA, slabB, g)
      check e.status == esConverged
      check abs(e.depth - T(0.05)) < (when T is float32: T(1e-4) else: T(1e-9))

runSuite[float32]("float32")
runSuite[float64]("float64")
