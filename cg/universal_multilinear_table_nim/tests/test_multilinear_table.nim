import std/[unittest, math]
import multilinear_table_lib

type CustomError = object of ValueError

proc checkPrecision[T: SomeFloat](tol: float64) =
  suite "Multilinear table " & $T:
    test "exact nodes and interpolation on nonuniform axes":
      let xs = [T(-10), T(-2), T(3), T(24)]
      let ys = [T(-24), T(0), T(24)]
      var vs: seq[T]
      for i in 0 ..< xs.len:
        for j in 0 ..< ys.len:
          vs.add T(2)*xs[i] - T(3)*ys[j] + T(5)
      let one = initGridTable1[T](xs, [T(1), T(-4), T(8), T(20)])
      let two = initGridTable2[T](xs, ys, vs)
      for i in 0 ..< xs.len:
        check one.lookupGrid(xs[i]).value == one.values[i]
        for j in 0 ..< ys.len:
          check two.lookupGrid(xs[i], ys[j]).value == vs[i*ys.len+j]
      for i in 0 ..< xs.len-1:
        for u in [T(0.25), T(0.5), T(0.75)]:
          let x = xs[i] + u*(xs[i+1]-xs[i])
          let f = float64(x-xs[i]) / float64(xs[i+1]-xs[i])
          let expected = (1-f)*float64(one.values[i]) + f*float64(one.values[i+1])
          check abs(float64(one.lookupGrid(x).value)-expected) <= tol*max(1.0,abs(expected))
          for j in 0 ..< ys.len-1:
            let y = ys[j] + T(0.5)*(ys[j+1]-ys[j])
            let r = two.lookupGrid(x,y)
            let ideal = 2*float64(x)-3*float64(y)+5
            check r.status == tsOk
            check abs(float64(r.value)-ideal) <= tol*max(1.0,abs(ideal))

    test "endpoints, clamping and strict reporting":
      let t = initGridTable1[T]([T(-24),T(0),T(24)], [T(-2),T(0),T(2)])
      check t.lookupGrid(T(-24)).status == tsOk
      check t.lookupGrid(T(24), gbStrict).status == tsOk
      for v in [T(-24.5),T(-25)]:
        check t.lookupGrid(v) == GridValue[T](value: T(-2), status: tsClamped)
        check t.lookupGrid(v,gbStrict) == GridValue[T](value: T(-2), status: tsOutOfRange)
      for v in [T(24.5),T(25)]:
        check t.lookupGrid(v) == GridValue[T](value: T(2), status: tsClamped)
        check t.lookupGrid(v,gbStrict) == GridValue[T](value: T(2), status: tsOutOfRange)
      let g = initGridTable2[T]([T(0),T(2)], [T(0),T(4)], [T(0),T(4),T(2),T(6)])
      check g.lookupGrid(T(-1),T(8)) == GridValue[T](value: T(4), status: tsClamped)
      check g.lookupGrid(T(3),T(1),gbStrict) == GridValue[T](value: T(3), status: tsOutOfRange)

    test "invalid inputs raise errors":
      expect TableError:
        discard initGridTable1[T]([T(0)], [T(1)])
      expect TableError:
        discard initGridTable1[T]([T(0),T(0)], [T(1),T(2)])
      expect TableError:
        discard initGridTable1[T]([T(1),T(0)], [T(1),T(2)])
      expect TableError:
        discard initGridTable1[T]([T(0),T(1)], [T(1)])
      expect TableError:
        discard initGridTable2[T]([T(0),T(1)], [T(0)], [T(1),T(2)])
      expect CustomError:
        discard initGridTable1As[T,CustomError]([T(0),T(1)], [T(1)])
      let t = initGridTable1[T]([T(0),T(1)], [T(1),T(2)])
      for bad in [T(NaN),T(Inf),T(-Inf)]:
        expect TableError:
          discard t.lookupGrid(bad)
        expect TableError:
          discard initGridTable1[T]([T(0),T(1)], [T(1),bad])
      expect CustomError:
        discard lookupGridAs[T,CustomError](t,T(0),T(1))

checkPrecision[float64](1e-12)
checkPrecision[float32](2e-6)
