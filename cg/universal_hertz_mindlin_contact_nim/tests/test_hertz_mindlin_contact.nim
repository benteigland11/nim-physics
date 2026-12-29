import std/[unittest, math]
import ../src/hertz_mindlin_contact_lib

proc dropDuration[T: SomeFloat](youngs, poisson, radius, density, v0: T): T =
  let eStar = effectiveModulus(youngs, poisson, T(0), T(0))
  let m = density * T(4) / T(3) * T(PI) * radius * radius * radius
  let kh = hertzStiffness(eStar, radius)
  let tc = contactDuration(eStar, radius, m, v0)
  let h = tc / T(4000)
  var d = T(0)
  var v = v0
  var t = T(0)
  var a = T(0)
  while true:
    v += T(0.5) * h * a
    d += h * v
    a = -normalForce(kh, T(0), m, d, v) / m
    v += T(0.5) * h * a
    t += h
    if d <= T(0) and t > h: break
  (t - tc) / tc

suite "hertz mindlin contact":
  test "impact integral matches numerical quadrature":
    var acc = 0.0
    let n = 200000
    for i in 0 ..< n:
      let s = (i.float + 0.5) / n.float
      let x = 1.0 - s * s
      acc += 2.0 * s / sqrt(1.0 - pow(x, 2.5))
    check abs(hertzImpactIntegral() - acc / n.float) < 1e-6

  test "effective properties":
    check abs(effectiveRadius(1.0, 1.0) - 0.5) < 1e-15
    check effectiveRadius(2.0, 0.0) == 2.0
    check effectiveMass(3.0, 0.0) == 3.0
    check abs(effectiveModulus(1.0, 0.0, 1.0, 0.0) - 0.5) < 1e-15
    check abs(effectiveModulus(1.0, 0.0, 0.0, 0.0) - 1.0) < 1e-15
    check effectiveShearModulus(2.6, 0.3, 0.0, 0.0) > 0.0

  test "restitution is reproduced by the alpha bisection":
    for e in [0.1, 0.5, 0.9, 0.99]:
      let a = alphaForRestitution(e)
      check abs(restitutionForAlpha(a) - e) < 1e-10
    check alphaForRestitution(1.0) == 0.0
    check abs(restitutionForAlpha(0.0) - 1.0) < 1e-9

  test "damped impact restitution is speed independent":
    let eStar = effectiveModulus(63e9, 0.23, 0.0, 0.0)
    let r = 0.0025
    let m = 2500.0 * 4.0 / 3.0 * PI * r * r * r
    let kh = hertzStiffness(eStar, r)
    let alpha = alphaForRestitution(0.8)
    for v0 in [0.01, 1.0, 10.0]:
      let tc = contactDuration(eStar, r, m, v0)
      let h = tc / 4000.0
      var d = 0.0
      var v = v0
      var t = 0.0
      var a = 0.0
      while true:
        v += 0.5 * h * a
        d += h * v
        a = -normalForce(kh, alpha, m, d, v) / m
        v += 0.5 * h * a
        t += h
        if d <= 0.0 and t > h: break
      check abs(-v / v0 - 0.8) < 1e-3

  test "undamped contact duration (float32 and float64)":
    check abs(dropDuration[float64](210e9, 0.29, 0.005, 7850.0, 1.0)) < 5e-4
    check abs(dropDuration[float32](210e9'f32, 0.29'f32, 0.005'f32, 7850'f32, 1'f32)) < 2e-3

  test "tangential spring caps at Coulomb and rotates into the plane":
    var s = hmVec3(0.0, 0.0, 0.0)
    let n = hmVec3(0.0, 1.0, 0.0)
    var f = mindlinTangentialStep(s, n, hmVec3(1.0, 0.0, 0.0), 1e-3, 100.0, 1.0)
    check abs(f.x + 0.1) < 1e-12
    for _ in 0 ..< 100:
      f = mindlinTangentialStep(s, n, hmVec3(1.0, 0.0, 0.0), 1e-3, 100.0, 1.0)
    check abs(norm(f) - 1.0) < 1e-12
    check abs(norm(s) - 0.01) < 1e-12
    let n2 = hmVec3(0.6, 0.8, 0.0)
    f = mindlinTangentialStep(s, n2, hmVec3(0.0, 0.0, 0.0), 1e-3, 100.0, 10.0)
    check abs(dot(s, n2)) < 1e-12
    check abs(norm(s) - 0.01) < 1e-12

  test "rolling moment caps and ignores spin about the normal":
    var m = hmVec3(0.0, 0.0, 0.0)
    let n = hmVec3(0.0, 1.0, 0.0)
    var r = rollingResistanceStep(m, n, hmVec3(0.0, 0.0, 2.0), 1e-3, 10.0, 0.5)
    check abs(r.z + 0.02) < 1e-12
    for _ in 0 ..< 1000:
      r = rollingResistanceStep(m, n, hmVec3(0.0, 0.0, 2.0), 1e-3, 10.0, 0.5)
    check abs(norm(r) - 0.5) < 1e-12
    var m2 = hmVec3(0.0, 0.0, 0.0)
    r = rollingResistanceStep(m2, n, hmVec3(0.0, 5.0, 0.0), 1e-3, 10.0, 0.5)
    check norm(r) == 0.0

  test "exact restitution cache":
    var cache: AlphaCache
    check alphaCacheLen(cache) == 0
    for e in [0.01, 0.1, 0.3, 0.6, 0.9, 1.0, cast[float64](cast[uint64](0.6) + 1'u64), cast[float64](cast[uint64](0.6) - 1'u64)]:
      let a = cachedAlphaForRestitution(cache, e, 3)
      let b = cachedAlphaForRestitution(cache, e, 3)
      check cast[uint64](a) == cast[uint64](alphaForRestitution(e, 3))
      check cast[uint64](a) == cast[uint64](b)
    check alphaCacheLen(cache) == 8
    check alphaCacheHits(cache) == 8
    check alphaCacheMisses(cache) == 8
    discard cachedAlphaForRestitution(cache, 0.6, 2)
    check alphaCacheLen(cache) == 9
    for bad in [0.0, -0.0, -1.0, 1.1, NaN, Inf]:
      var left, right = ""
      try: discard alphaForRestitution(bad, 1)
      except AssertionDefect as ex: left = ex.msg
      try: discard cachedAlphaForRestitution(cache, bad, 1)
      except AssertionDefect as ex: right = ex.msg
      check left.len > 0
      check left == right
    check alphaCacheLen(cache) == 9

    var ring: AlphaCache
    for i in 1 .. 65:
      discard cachedAlphaForRestitution(ring, float(i) / 100.0, 1)
    check alphaCacheLen(ring) == 64
    discard cachedAlphaForRestitution(ring, 0.02, 1)
    check alphaCacheHits(ring) == 1
    let again = cachedAlphaForRestitution(ring, 0.01, 1)
    check alphaCacheMisses(ring) == 66
    check cast[uint64](again) == cast[uint64](alphaForRestitution(0.01, 1))
