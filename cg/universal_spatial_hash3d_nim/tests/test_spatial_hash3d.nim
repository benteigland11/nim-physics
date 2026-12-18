import std/[unittest, algorithm]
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
