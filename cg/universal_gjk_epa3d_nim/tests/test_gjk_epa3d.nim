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


    test "scale-aware coplanar tetrahedron avoids false positives on separated boxes":
      var state = 0x9E3779B97F4A7C15'u64
      proc nextU64(): uint64 =
        state = state + 0x9E3779B97F4A7C15'u64
        var z = state
        z = (z xor (z shr 30)) * 0xBF58476D1CE4E5B9'u64
        z = (z xor (z shr 27)) * 0x94D049BB133111EB'u64
        z xor (z shr 31)
      proc randSigned(): T =
        T(float64(nextU64() shr 11) * (1.0 / float64(1'u64 shl 53)) * 2.0 - 1.0)
      proc rotVec(ax: Vec3[T]; ang: T; v: Vec3[T]): Vec3[T] =
        let c = cos(ang)
        let s = sin(ang)
        v * c + cross(ax, v) * s + ax * (dot(ax, v) * (T(1) - c))
      let heA = vec3(T(1.5), T(0.4), T(0.8))
      let heB = vec3(T(0.6), T(1.2), T(0.5))
      var falsePos = 0
      for trial in 0 ..< 1000:
        var ax = vec3(randSigned(), randSigned(), randSigned())
        let al = length(ax)
        if al < T(1e-4): ax = vec3(T(0), T(1), T(0))
        else: ax = ax * (T(1) / al)
        let ang = randSigned() * T(PI)
        let gap = T(0.05) + abs(randSigned()) * T(0.25)
        let radA = length(heA)
        let radB = length(heB)
        let cB = vec3(radA + radB + gap, randSigned() * T(0.5), randSigned() * T(0.5))
        let sA: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] =
          let ld = rotVec(ax, -ang, d)
          rotVec(ax, ang, boxSupport(zeroVec3[T](), heA, ld))
        let sB: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] =
          boxSupport(cB, heB, d)
        let g = gjkClosestPoints(sA, sB, vec3(T(-1), T(0), T(0)))
        if g.intersecting or g.distance < gap * T(0.5):
          inc falsePos
      check falsePos == 0


    test "v1.2.0: nimcall SupportCtxFn gjkClosestPointsCtx and epaPenetrationCtx parity":
      type BoxCtx = object
        c: Vec3[T]
        he: Vec3[T]
      proc boxCtxSupp(d: Vec3[T]; ctx: pointer): Vec3[T] {.nimcall.} =
        let b = cast[ptr BoxCtx](ctx)[]
        boxSupport(b.c, b.he, d)
      var a = BoxCtx(c: zeroVec3[T](), he: vec3(T(0.5), T(0.5), T(0.5)))
      var bSep = BoxCtx(c: vec3(T(1.25), T(0), T(0)), he: vec3(T(0.5), T(0.5), T(0.5)))
      let gCtx = gjkClosestPointsCtx[T](boxCtxSupp, addr a, boxCtxSupp, addr bSep, vec3(T(1), T(0), T(0)))
      let gClo = gjkClosestPoints[T](
        proc(d: Vec3[T]): Vec3[T] = boxSupport(a.c, a.he, d),
        proc(d: Vec3[T]): Vec3[T] = boxSupport(bSep.c, bSep.he, d),
        vec3(T(1), T(0), T(0)))
      check gCtx.intersecting == gClo.intersecting
      check gCtx.distance == gClo.distance
      var bPen = BoxCtx(c: vec3(T(0.8), T(0), T(0)), he: vec3(T(0.5), T(0.5), T(0.5)))
      let gPen = gjkClosestPointsCtx[T](boxCtxSupp, addr a, boxCtxSupp, addr bPen, vec3(T(1), T(0), T(0)))
      check gPen.intersecting
      let eCtx = epaPenetrationCtx[T](boxCtxSupp, addr a, boxCtxSupp, addr bPen, gPen)
      let eClo = epaPenetration[T](
        proc(d: Vec3[T]): Vec3[T] = boxSupport(a.c, a.he, d),
        proc(d: Vec3[T]): Vec3[T] = boxSupport(bPen.c, bPen.he, d),
        gPen)
      check eCtx.status == eClo.status
      check eCtx.depth == eClo.depth

runSuite[float32]("float32")
runSuite[float64]("float64")
