import std/[unittest, math]
import thin_shell_ccd_lib

type Rng = object
  s: uint64

func nextU64(r: var Rng): uint64 =
  r.s += 0x9e3779b97f4a7c15'u64
  var z = r.s
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func randF[T: SomeFloat](r: var Rng; lo, hi: T): T =
  let u = T(r.nextU64() shr 11) * T(1.0 / 9007199254740992.0)
  lo + (hi - lo) * u

func randV3[T: SomeFloat](r: var Rng; lo, hi: T): Vec3[T] =
  vec3(randF(r, lo, hi), randF(r, lo, hi), randF(r, lo, hi))

func lerpV64(a, b: Vec3[float64]; t: float64): Vec3[float64] {.inline.} =
  a + (b - a) * t

func l2Oracle64(isVf: bool; pts: array[8, Vec3[float64]]; xi: float64): tuple[hit: bool, toi: float64] =
  template evalD(t: float64): float64 =
    let a = lerpV64(pts[0], pts[4], t)
    let b = lerpV64(pts[1], pts[5], t)
    let c = lerpV64(pts[2], pts[6], t)
    let d = lerpV64(pts[3], pts[7], t)
    if isVf: sqrt(max(0.0, closestPointOnTriangle(a, b, c, d).distSq))
    else:    sqrt(max(0.0, closestPointsSegmentSegment(a, b, c, d).distSq))

  if evalD(0.0) <= xi:
    return (true, 0.0)
  const Steps = 128
  for i in 0 ..< Steps:
    let tA = float64(i) / float64(Steps)
    let tB = float64(i + 1) / float64(Steps)
    if evalD(tB) <= xi:
      var lo = tA; var hi = tB
      for _ in 0 ..< 28:
        let m = 0.5 * (lo + hi)
        if evalD(m) <= xi: hi = m else: lo = m
      return (true, lo)
    var lo = tA; var hi = tB
    for _ in 0 ..< 16:
      let m1 = lo + 0.38196601125 * (hi - lo)
      let m2 = hi - 0.38196601125 * (hi - lo)
      if evalD(m1) < evalD(m2): hi = m2 else: lo = m1
    let tm = 0.5 * (lo + hi)
    if evalD(tm) <= xi:
      var blo = tA; var bhi = tm
      for _ in 0 ..< 28:
        let m = 0.5 * (blo + bhi)
        if evalD(m) <= xi: bhi = m else: blo = m
      return (true, blo)
  (false, 1.0)

proc runSuite[T: SomeFloat](label: string) =
  suite "ThinShellCcd (" & label & ")":
    test "T1 high-speed VF impact":
      let a = vec3(T(-1), T(0), T(-1))
      let b = vec3(T(1), T(0), T(-1))
      let c = vec3(T(0), T(0), T(1))
      let v0 = vec3(T(0), T(1), T(0))
      let v1 = vec3(T(0), T(-1), T(0))
      let rAccd = accdVertexFace(v0, a, b, c, v1, a, b, c, T(0.001))
      let rTi = tiVertexFace(v0, a, b, c, v1, a, b, c, T(0.001))
      check rAccd.hit and rAccd.toi > T(0.49) and rAccd.toi <= T(0.5)
      check rAccd.normal.y > T(0.99)
      check rTi.hit and rTi.toi > T(0.49) and rTi.toi <= T(0.5)

    test "T2 EE scissor crossing":
      let a0 = vec3(T(-1), T(0.5), T(0))
      let b0 = vec3(T(1), T(0.5), T(0))
      let a1 = vec3(T(-1), T(-0.5), T(0))
      let b1 = vec3(T(1), T(-0.5), T(0))
      let c0 = vec3(T(0), T(0), T(-1))
      let d0 = vec3(T(0), T(0), T(1))
      let rAccd = accdEdgeEdge(a0, b0, c0, d0, a1, b1, c0, d0, T(0.001))
      let rTi = tiEdgeEdge(a0, b0, c0, d0, a1, b1, c0, d0, T(0.001))
      check rAccd.hit and rAccd.toi > T(0.49) and rAccd.toi <= T(0.5)
      check rAccd.normal.y > T(0.99)
      check rTi.hit and rTi.toi > T(0.49) and rTi.toi <= T(0.5)

    test "T3 coplanar slide (det === 0)":
      let a = vec3(T(0), T(0), T(0))
      let b = vec3(T(1), T(0), T(0))
      let c = vec3(T(0), T(0), T(1))
      let v0 = vec3(T(-0.5), T(0), T(0.25))
      let v1 = vec3(T(0.5), T(0), T(0.25))
      let rAccd = accdVertexFace(v0, a, b, c, v1, a, b, c, T(0.001))
      let rTi = tiVertexFace(v0, a, b, c, v1, a, b, c, T(0.001))
      check rAccd.hit and rAccd.toi > T(0.49) and rAccd.toi <= T(0.5)
      check rTi.hit and rTi.toi > T(0.49) and rTi.toi <= T(0.5)

    test "T4 large-coordinate 1e5 m shift":
      let shift = vec3(T(1e5), T(-1e5), T(1e5))
      let a = vec3(T(-1), T(0), T(-1)) + shift
      let b = vec3(T(1), T(0), T(-1)) + shift
      let c = vec3(T(0), T(0), T(1)) + shift
      let v0 = vec3(T(0), T(1), T(0)) + shift
      let v1 = vec3(T(0), T(-1), T(0)) + shift
      let rAccd = accdVertexFace(v0, a, b, c, v1, a, b, c, T(0.001))
      let rTi = tiVertexFace(v0, a, b, c, v1, a, b, c, T(0.001))
      check rAccd.hit and rAccd.toi > T(0.48) and rAccd.toi <= T(0.5)
      check rTi.hit and rTi.toi > T(0.48) and rTi.toi <= T(0.5)

    test "randomized L2 oracle audit (0 FN, 0 TOI overshoot)":
      var rng = Rng(s: 0xC24C0D'u64)
      const N = 250
      let xi = T(0.001)
      var fn = 0
      var overshoot = 0
      for isVf in [true, false]:
        for _ in 0 ..< N:
          var pts: array[8, Vec3[T]]
          var p64: array[8, Vec3[float64]]
          for k in 0 .. 3:
            pts[k] = randV3[T](rng, T(-0.5), T(0.5))
            pts[k + 4] = pts[k] + randV3[T](rng, T(-0.6), T(0.6))
          for k in 0 .. 7:
            p64[k] = vec3(float64(pts[k].x), float64(pts[k].y), float64(pts[k].z))
          let o = l2Oracle64(isVf, p64, 0.001)
          let r =
            if isVf: accdVertexFace(pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6], pts[7], xi)
            else:    accdEdgeEdge(pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6], pts[7], xi)
          if o.hit and not r.hit:
            inc fn
          if o.hit and r.hit and float64(r.toi) > o.toi + 1e-4:
            inc overshoot
      check fn == 0
      check overshoot == 0

runSuite[float32]("float32")
runSuite[float64]("float64")
