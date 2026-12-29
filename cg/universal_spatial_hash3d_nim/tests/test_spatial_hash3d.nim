import std/[unittest, algorithm, math]
import ../src/spatial_hash3d_lib

proc runSuite[T: SomeFloat]() =
  test "Exact match vs O(N^2) brute-force on folded 3D grid":
    var pts: seq[Point3[T]] = @[]
    for j in 0 .. 10:
      for i in 0 .. 10:
        let u = T(i) * T(0.1)
        let v = T(j) * T(0.1)
        let y = if j <= 5: T(0) else: T(0.06)
        let z = if j <= 5: v else: T(0.5) - (v - T(0.5))
        pts.add point3(u, y, z)
    let r = T(0.12)
    let rSq = r * r
    var brute: seq[SpatialHashPair] = @[]
    for i in 0 ..< pts.len:
      for j in (i + 1) ..< pts.len:
        if distSq(pts[i], pts[j]) <= rSq:
          brute.add SpatialHashPair(a: int32(i), b: int32(j))
    brute.sort()

    var grid = initSpatialHash3D[T](r, pts.len)
    grid.rebuild(pts, r)
    var got: seq[SpatialHashPair] = @[]
    grid.queryPairs(pts, r, got)
    check got.len > 50
    check got == brute

  test "Negative coordinates & empty/single point edge cases":
    var grid = initSpatialHash3D[T](T(1.0), 8)
    var pairs: seq[SpatialHashPair] = @[]
    let emptyPts: seq[Point3[T]] = @[]
    grid.queryPairs(emptyPts, T(1.0), pairs)
    check pairs.len == 0

    let negPts = @[point3(T(-10.1), T(-20.2), T(-30.3)), point3(T(-10.2), T(-20.2), T(-30.3))]
    grid.rebuild(negPts, T(0.5))
    grid.queryPairs(negPts, T(0.25), pairs)
    check pairs == @[SpatialHashPair(a: 0, b: 1)]

suite "SpatialHash3D float32":
  runSuite[float32]()

suite "SpatialHash3D float64":
  runSuite[float64]()

type
  ExtPt3[T: SomeFloat] = object
    x, y, z: T

suite "SpatialHash3D v1.1.0 generic external Vec3":
  test "rebuild and queryPairs accept custom external point type (float64 & float32)":
    let pts64 = [
      ExtPt3[float64](x: 0.0, y: 0.0, z: 0.0),
      ExtPt3[float64](x: 0.3, y: 0.0, z: 0.0),
      ExtPt3[float64](x: 2.0, y: 0.0, z: 0.0),
      ExtPt3[float64](x: 2.2, y: 0.1, z: 0.0),
    ]
    var grid64 = initSpatialHash3D[float64](0.5, pts64.len)
    grid64.rebuild(pts64)
    var pairs64: seq[SpatialHashPair] = @[]
    grid64.queryPairs(pts64, 0.5, pairs64)
    check pairs64 == @[SpatialHashPair(a: 0, b: 1), SpatialHashPair(a: 2, b: 3)]

    let pts32 = [
      ExtPt3[float32](x: -1.0'f32, y: 0.0'f32, z: 0.0'f32),
      ExtPt3[float32](x: -0.8'f32, y: 0.1'f32, z: 0.0'f32),
      ExtPt3[float32](x: 5.0'f32, y: 0.0'f32, z: 0.0'f32),
    ]
    var grid32 = initSpatialHash3D[float32](0.5'f32, pts32.len)
    grid32.rebuild(pts32)
    var pairs32: seq[SpatialHashPair] = @[]
    grid32.queryPairs(pts32, 0.4'f32, pairs32)
    check pairs32 == @[SpatialHashPair(a: 0, b: 1)]

proc extremeSuite[T: SomeFloat]() =
  test "non-finite and extreme coordinates return without defects":
    let values = [T(NaN), T(Inf), T(NegInf), T(1e15), T(-1e15), T(1e20), T(-1e20), T(1e30), T(-1e30)]
    for v in values:
      for axis in 0 .. 2:
        var pts = @[point3(T(0), T(0), T(0)), point3(T(0.1), T(0), T(0)),
                    point3(T(0), T(0), T(0)), point3(T(5), T(5), T(5))]
        case axis
        of 0:
          pts[0].x = v
          pts[2].x = v
        of 1:
          pts[0].y = v
          pts[2].y = v
        else:
          pts[0].z = v
          pts[2].z = v
        var grid = initSpatialHash3D[T](T(1))
        grid.rebuild(pts)
        var got: seq[SpatialHashPair]
        grid.queryPairs(pts, T(1), got)
        for p in got:
          check p.a < p.b
        if classify(v) in {fcNormal}:
          check SpatialHashPair(a: 0, b: 2) in got

  test "degenerate query spans enumerate all pairs":
    let pts = @[point3(T(0), T(0), T(0)), point3(T(0.5), T(0), T(0)),
                point3(T(1.5), T(0), T(0)), point3(T(50), T(0), T(0))]
    for radius in [T(1.5), T(1000)]:
      var grid = initSpatialHash3D[T](T(1))
      grid.rebuild(pts)
      grid.invCellSize = T(1000)
      var got: seq[SpatialHashPair]
      grid.queryPairs(pts, radius, got)
      var want: seq[SpatialHashPair]
      for i in 0 ..< pts.len:
        for j in i + 1 ..< pts.len:
          if distSq(pts[i], pts[j]) <= radius * radius:
            want.add SpatialHashPair(a: int32(i), b: int32(j))
      check got == want
    var grid = initSpatialHash3D[T](T(1))
    grid.rebuild(pts)
    var got: seq[SpatialHashPair]
    grid.queryPairs(pts, T(NaN), got)
    check got.len == 0
    grid.queryPairs(pts, T(Inf), got)
    check got.len == 6
    check got[0] == SpatialHashPair(a: 0, b: 1)
    check got[^1] == SpatialHashPair(a: 2, b: 3)
    grid.rebuild(pts, T(1))
    grid.queryPairs(pts[0 .. 0], T(1), got)
    check got.len == 0
    grid.queryPairs(pts, T(-1), got)
    check got.len == 0

  test "integer conversion boundaries and wrapped hashes":
    let boundary = when sizeof(int) == 8: T(9223372036854775808.0) else: T(2147483648.0)
    for v in [boundary, -boundary, T(1073741824.0), T(-1073741824.0), T(-0.5), T(0.5)]:
      let pts = @[point3(v, v, v), point3(v, v, v)]
      var grid = initSpatialHash3D[T](T(1))
      grid.rebuild(pts)
      var got: seq[SpatialHashPair]
      grid.queryPairs(pts, T(1), got)
      check got == @[SpatialHashPair(a: 0, b: 1)]

suite "SpatialHash3D extreme values float32":
  extremeSuite[float32]()
suite "SpatialHash3D extreme values float64":
  extremeSuite[float64]()
