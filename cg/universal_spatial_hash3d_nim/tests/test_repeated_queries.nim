import std/[unittest, algorithm, math]
import ../src/spatial_hash3d_lib

proc repeatedSuite[T: SomeFloat]() =
  test "repeated queries match sorted brute force as point counts grow and shrink":
    var grid = initSpatialHash3D[T](T(1), 8)
    var got: seq[SpatialHashPair]
    var state = 12345'u32
    for n in [2, 3, 17, 65, 5, 0, 1, 128, 33, 9]:
      var pts: seq[Point3[T]]
      for i in 0 ..< n:
        var c: array[3, T]
        for a in 0 .. 2:
          state = state * 1664525'u32 + 1013904223'u32
          # Quantized coordinates include duplicate points.
          c[a] = T(int((state shr 16) mod 9) - 4) * T(0.25)
        pts.add point3(c[0], (if i mod 2 == 0: -c[1] * T(2) else: c[1] * T(2)), c[2])
      for radius in [T(0.5), T(1.0), T(0.1)]:
        var want: seq[SpatialHashPair]
        for i in 0 ..< n:
          for j in i + 1 ..< n:
            if distSq(pts[i], pts[j]) <= radius * radius:
              want.add SpatialHashPair(a: int32(i), b: int32(j))
        want.sort()
        grid.rebuild(pts, max(radius, T(1)))
        grid.queryPairs(pts, radius, got)
        check got == want
        grid.queryPairs(pts, radius, got)
        check got == want

  test "ordered and reversed clusters":
    var grid = initSpatialHash3D[T](T(1), 8)
    var got: seq[SpatialHashPair]
    for n in [0, 1, 2, 4, 7, 16, 31]:
      var pts: seq[Point3[T]]
      for i in 0 ..< n:
        pts.add point3(T(i mod 3) * T(0.2), T(0), T(0))
      grid.rebuild(pts, T(1))
      grid.queryPairs(pts, T(0.1), got)
      var want: seq[SpatialHashPair]
      for i in 0 ..< n:
        for j in i + 1 ..< n:
          if distSq(pts[i], pts[j]) <= T(0.1) * T(0.1):
            want.add SpatialHashPair(a: int32(i), b: int32(j))
      check got == want

suite "SpatialHash3D repeated queries float32":
  repeatedSuite[float32]()
suite "SpatialHash3D repeated queries float64":
  repeatedSuite[float64]()
