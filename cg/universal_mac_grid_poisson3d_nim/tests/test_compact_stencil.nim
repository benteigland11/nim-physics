import std/[unittest, math]
import ../src/mac_grid_poisson3d_lib

func raw[T: SomeFloat](x: T): uint64 =
  when T is float32: uint64(cast[uint32](x)) else: cast[uint64](x)

type Coupling = object
  used: int
proc applyExtra[T](op: var Coupling; x: openArray[T]; y: var openArray[T]) =
  inc op.used
  for i in 0 ..< x.len: y[i] += T(0.25) * x[i]

proc cachedCheck[T: SomeFloat]() =
  var scratch: CgScratch[T]
  for dims in [[1, 1, 1], [1, 4, 3], [2, 3, 4], [4, 5, 3], [5, 5, 5]]:
    for regime in 0 .. 2:
      var g = GridDims(nx: dims[0], ny: dims[1], nz: dims[2])
      if regime == 1: g.periodic = [true, true, true]
      if regime == 2:
        g.periodic = [false, true, false]
        g.openSide = [true, false, false, false, true, true]
      let n = g.cellCount
      scratch.r.setLen(n); scratch.d.setLen(n); scratch.q.setLen(n)
      for kind in 0 .. 3:
        var mask = newSeq[uint8](n)
        var x = newSeq[T](n)
        var rhs = newSeq[T](n)
        for c in 0 ..< n:
          if kind == 1: mask[c] = uint8(c mod 4)
          elif kind == 2: mask[c] = cellSolid
          elif kind == 3: mask[c] = (if c == n div 2: cellFluid else: cellOpen)
          x[c] = (if mask[c] != cellFluid: T(NaN)
                  elif c mod 2 == 0: T(-0.0) else: T(0.2 * float(c mod 5)))
          rhs[c] = (if mask[c] == cellFluid: T(float(c mod 7) - 3.0) else: T(0))
        var a, b = newSeq[T](n)
        applyPoisson(g, mask, x, a)
        for repeat in 0 .. 1:
          applyPoissonCached(g, mask, x, b, scratch)
          for c in 0 ..< n:
            doAssert raw(a[c]) == raw(b[c])
        var xa = newSeq[T](n)
        var xb = newSeq[T](n)
        let ra = cgSolve(g, mask, rhs, xa, T(1e-5), 40, scratch)
        var op = Coupling()
        let rb = cgSolveOp(g, mask, rhs, xb, T(1e-5), 40, scratch, op)
        var xc = newSeq[T](n)
        var xcScratch = initCgScratch[T](g)
        var none = NoExtraOp()
        let rc = cgSolveOp(g, mask, rhs, xc, T(1e-5), 40, xcScratch, none)
        doAssert ra.iterations == rc.iterations
        doAssert raw(ra.relResidual) == raw(rc.relResidual)
        for c in 0 ..< n: doAssert raw(xa[c]) == raw(xc[c])
        doAssert rb.iterations >= 0

suite "compact Poisson stencil":
  test "float32": cachedCheck[float32]()
  test "float64": cachedCheck[float64]()
