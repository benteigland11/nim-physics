import std/[unittest, math]
import simd4_lib

proc runSuite[T: SomeFloat](label: string) =
  suite "Simd4 (" & label & ")":
    test "arithmetic and pack/unpack parity":
      let a = set4(T(1.5), T(-2.25), T(3.0), T(0.0))
      let b = set4(T(0.5), T(4.0), T(-1.5), T(2.0))
      let sum = unpack4(a + b)
      let diff = unpack4(a - b)
      let prod = unpack4(a * b)
      let quot = unpack4(a / b)
      let aArr = unpack4(a)
      let bArr = unpack4(b)
      for i in 0 .. 3:
        check sum[i] == aArr[i] + bArr[i]
        check diff[i] == aArr[i] - bArr[i]
        check prod[i] == aArr[i] * bArr[i]
        check quot[i] == aArr[i] / bArr[i]

    test "masked safe division avoids NaN and Inf":
      let num = set4(T(10.0), T(20.0), T(30.0), T(40.0))
      let den = set4(T(2.0), T(0.0), T(-5.0), T(0.0))
      let mask = cmpGt4(abs4(den), splat4(T(1e-6)))
      let safeDen = select4(mask, den, splat4(T(1.0)))
      let res = unpack4(maskZero4(mask, num / safeDen))
      check res[0] == T(5.0)
      check res[1] == T(0.0)
      check res[2] == T(-6.0)
      check res[3] == T(0.0)
      for i in 0 .. 3:
        check classify(res[i]) notin {fcNan, fcInf, fcNegInf}

    test "min, max, clamp, sqrt, and comparisons":
      let v = set4(T(-1.0), T(0.25), T(4.0), T(9.0))
      let clamped = unpack4(clamp4(v, splat4(T(0.0)), splat4(T(4.0))))
      check clamped == [T(0.0), T(0.25), T(4.0), T(4.0)]
      let sq = unpack4(sqrt4(max4(v, splat4(T(0.0)))))
      check abs(sq[0] - T(0.0)) <= T(1e-6)
      check abs(sq[1] - T(0.5)) <= T(1e-6)
      check abs(sq[2] - T(2.0)) <= T(1e-6)
      check abs(sq[3] - T(3.0)) <= T(1e-6)

    test "Vec3x4 dot, cross, and Mat3x4 multiplication":
      let a = vec3x4(
        set4(T(1), T(0), T(2), T(-1)),
        set4(T(0), T(1), T(3), T(4)),
        set4(T(0), T(0), T(4), T(2)),
      )
      let b = vec3x4(
        set4(T(0), T(0), T(5), T(1)),
        set4(T(1), T(0), T(-1), T(2)),
        set4(T(0), T(1), T(2), T(-3)),
      )
      let d = unpack4(dot4(a, b))
      check d == [T(0), T(0), T(15), T(1)]

      let c = cross4(a, b)
      let cx = unpack4(c.x)
      let cy = unpack4(c.y)
      let cz = unpack4(c.z)
      check cx[0] == T(0) and cy[0] == T(0) and cz[0] == T(1)
      check cx[1] == T(1) and cy[1] == T(0) and cz[1] == T(0)

      let idMat = Mat3x4[T](
        c0: vec3x4(splat4(T(1)), splat4(T(0)), splat4(T(0))),
        c1: vec3x4(splat4(T(0)), splat4(T(1)), splat4(T(0))),
        c2: vec3x4(splat4(T(0)), splat4(T(0)), splat4(T(1))),
      )
      let prod = mulMatVec4(idMat, a)
      check unpack4(prod.x) == unpack4(a.x)
      check unpack4(prod.y) == unpack4(a.y)
      check unpack4(prod.z) == unpack4(a.z)

runSuite[float32]("float32")
runSuite[float64]("float64")
