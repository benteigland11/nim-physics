import std/[unittest, math]
import sym_eigen_lib

proc verify[T: SomeFloat]() =
  suite "symmetric generalized eigen " & $T:
    let tol = when T is float64: 1e-10 else: 1e-4

    test "coupled two-mass system":
      let k = [T(4), T(-2), T(-2), T(4)]
      let m = [T(2), T(0), T(0), T(2)]
      let e = solveGeneralizedEigen[T](k, m, 2)
      check abs(float64(e.values[0])-1.0) < tol
      check abs(float64(e.values[1])-3.0) < tol
      for a in 0 ..< 2:
        for b in 0 ..< 2:
          var orth = 0.0
          for i in 0 ..< 2:
            for j in 0 ..< 2:
              orth += float64(e.vectors[i*2+a])*float64(m[i*2+j])*float64(e.vectors[j*2+b])
          check abs(orth-(if a == b: 1.0 else: 0.0)) < tol

    test "generic residual with nondiagonal mass and scaling":
      let k = [T(6), T(1), T(0.5), T(1), T(5), T(-1), T(0.5), T(-1), T(4)]
      let m = [T(4e-6), T(1e-6), T(0), T(1e-6), T(3e-6), T(0.2e-6), T(0), T(0.2e-6), T(2e-6)]
      let e = solveGeneralizedEigen[T](k, m, 3)
      for mode in 0 ..< 3:
        if mode > 0: check e.values[mode] >= e.values[mode-1]
        for i in 0 ..< 3:
          var lhs, rhs = 0.0
          for j in 0 ..< 3:
            lhs += float64(k[i*3+j])*float64(e.vectors[j*3+mode])
            rhs += float64(m[i*3+j])*float64(e.vectors[j*3+mode])*float64(e.values[mode])
          check abs(lhs-rhs) < 3000.0*tol*1000.0

    test "split components agree and subset returns lowest modes":
      let k = [T(3), T(0), T(1), T(0), T(-2), T(0), T(1), T(0), T(3)]
      let m = [T(1), T(0), T(0), T(0), T(1), T(0), T(0), T(0), T(1)]
      let a = solveGeneralizedEigen[T](k, m, 3)
      let b = solveGeneralizedEigen[T](k, m, 3, splitComponents = false)
      let c = solveGeneralizedEigen[T](k, m, 3, count = 2)
      check abs(float64(a.values[0])+2.0) < tol
      check abs(float64(a.values[1])-2.0) < tol
      check abs(float64(a.values[2])-4.0) < tol
      for i in 0 ..< 3: check abs(float64(a.values[i]-b.values[i])) < tol
      check c.count == 2
      check c.values == a.values[0..1]
      check a.vectors == b.vectors

    test "Cholesky solves a linear system and rejects indefinite input":
      let a = [T(4), T(2), T(2), T(3)]
      var l = newSeq[T](4)
      doAssert factorDenseCholesky(a, 2, l)
      var y = newSeq[T](2)
      var x = newSeq[T](2)
      solveDenseCholesky(l, 2, [T(8), T(8)], y, x)
      check abs(float64(x[0])-1.0) < tol
      check abs(float64(x[1])-2.0) < tol
      check not factorDenseCholesky([T(1), T(2), T(2), T(1)], 2, l)

    test "invalid inputs":
      let id = [T(1), T(0), T(0), T(1)]
      expect ValueError:
        discard solveGeneralizedEigen[T](id, id, 0)
      expect ValueError:
        discard solveGeneralizedEigen[T](id, id, 2, count = 3)
      expect ValueError:
        discard solveGeneralizedEigen[T]([T(1), T(1), T(0), T(1)], id, 2)
      expect ValueError:
        discard solveGeneralizedEigen[T](id, [T(1), T(2), T(2), T(1)], 2)
      expect ValueError:
        discard solveGeneralizedEigen[T]([T(NaN), T(0), T(0), T(1)], id, 2)
      expect ValueError:
        discard cyclicJacobi([1.0, 2.0], 2)

verify[float32]()
verify[float64]()

suite "Jacobi edge cases":
  test "empty, scalar and repeated eigenvalues":
    check cyclicJacobi([], 0).values.len == 0
    check cyclicJacobi([5.0], 1).values == @[5.0]
    let e = cyclicJacobi([2.0, 0.0, 0.0, 2.0], 2)
    check e.values == @[2.0, 2.0]
