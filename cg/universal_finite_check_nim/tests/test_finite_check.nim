import std/[unittest, math]
import ../src/finite_check_lib

template runChecks(F: typedesc) =
  block:
    let maxF = when sizeof(F) == 4: F(3.4028234663852886e38) else: F(1.7976931348623157e308)
    let tiny = when sizeof(F) == 4: cast[F](1'u32) else: cast[F](1'u64)
    let negNan = when sizeof(F) == 4: cast[F](0xFFC00000'u32) else: cast[F](0xFFF8000000000000'u64)
    let bad = [F(NaN), negNan, F(Inf), F(NegInf)]

    test $F & " scalar special values":
      for x in [F(0), -F(0), tiny, -tiny, F(1), F(-1), maxF, -maxF]:
        check isFiniteBits(x)
        check allFinite3(x, x, x)
        check allFinite4(x, x, x, x)
      for x in bad:
        check not isFiniteBits(x)
        check not allFinite3(x, F(0), F(0))
        check not allFinite3(F(0), x, F(0))
        check not allFinite3(F(0), F(0), x)
        check not allFinite4(x, F(0), F(0), F(0))
        check not allFinite4(F(0), x, F(0), F(0))
        check not allFinite4(F(0), F(0), x, F(0))
        check not allFinite4(F(0), F(0), F(0), x)

    test $F & " arrays of every length 0..33":
      for n in 0 .. 33:
        var xs = newSeq[F](n)
        for i in 0 ..< n:
          xs[i] = if i mod 2 == 0: F(i) else: -F(i)
        check firstBad(xs) == -1
        check allFinite(xs)
        var mismatches = 0
        for i in 0 ..< n:
          let old = xs[i]
          for x in bad:
            xs[i] = x
            if firstBad(xs) != i or allFinite(xs): inc mismatches
            for j in [i + 1, n - 1]:
              if j > i and j < n:
                let other = xs[j]
                xs[j] = F(Inf)
                if firstBad(xs) != i: inc mismatches
                xs[j] = other
          xs[i] = old
        check mismatches == 0
        check firstBad(xs) == -1

    test $F & " arrays with a non-zero low index":
      var a: array[5 .. 24, F]
      for k in a.low .. a.high: a[k] = F(k)
      check firstBad(a) == -1
      a[17] = bad[1]
      check firstBad(a) == 12
      a[17] = F(17)
      a[5] = bad[2]
      check firstBad(a) == 0
      a[5] = F(100)
      check firstOutside(a, F(50)) == 0
      a[5] = F(5)
      a[24] = F(100)
      check firstOutside(a, F(50)) == 19

    test $F & " bounds":
      check withinBound(F(2), F(2))
      check withinBound(F(-2), F(2))
      check not withinBound(F(2.25), F(2))
      check not withinBound(F(-2.25), F(2))
      check withinBound(F(0), F(0))
      check withinBound(-F(0), F(0))
      check not withinBound(tiny, F(0))
      check withinBound(maxF, maxF)
      for bound in [F(-1), F(NaN), F(Inf), F(NegInf)]:
        check not withinBound(F(0), bound)
        check firstOutside([F(0), F(1)], bound) == 0
      for x in bad:
        check not withinBound(x, F(1))
      check firstOutside([F(0), F(1), F(-1)], F(1)) == -1
      check firstOutside([F(0), F(1), F(-2)], F(1)) == 2
      let empty: seq[F] = @[]
      check firstOutside(empty, F(1)) == -1
      check firstBad(empty) == -1

    when defined(nimAllocStats):
      test $F & " 1000 repeated scans allocate nothing":
        var xs: array[33, F]
        for i in 0 ..< xs.len: xs[i] = F(i)
        var acc = 0
        acc += firstBad(xs) + firstOutside(xs, F(100))
        let before = getAllocStats()
        for _ in 0 ..< 1000:
          acc += firstBad(xs) + firstOutside(xs, F(100))
          if allFinite(xs) and allFinite3(xs[0], xs[1], xs[2]) and
             allFinite4(xs[0], xs[1], xs[2], xs[3]): inc acc
        let after = getAllocStats()
        let delta = $(after - before)
        check "(allocCount: 0, deallocCount: 0)" == delta
        check acc != -123456

suite "Finite checks":
  runChecks(float32)
  runChecks(float64)
