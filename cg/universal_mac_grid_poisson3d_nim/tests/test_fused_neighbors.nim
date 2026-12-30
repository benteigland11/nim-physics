
import ../src/mac_grid_poisson3d_lib

proc bits[T: SomeFloat](x: T): uint64 =
  when T is float32: uint64(cast[uint32](x))
  else: cast[uint64](x)

proc checkFused[T: SomeFloat]() =
  var s = initCgScratch[T](GridDims(nx: 3, ny: 2, nz: 4))
  for periodic in [false, true]:
    let g = GridDims(nx: 3, ny: 2, nz: 4, periodic: [periodic, periodic, periodic],
                     openSide: [true, false, false, false, false, false])
    let n = g.cellCount
    var mask = newSeq[uint8](n)
    var rhs, x, y, z = newSeq[T](n)
    for i in 0 ..< n:
      rhs[i] = T(i mod 5 - 2)
      x[i] = T(i mod 3) / T(8)
    for maskKind in 0 .. 1:
      if maskKind == 1: mask[n - 1] = cellOpen
      applyPoisson(g, mask, x, y)
      applyPoissonCached(g, mask, x, z, s)
      for i in 0 ..< n: doAssert bits(y[i]) == bits(z[i])
      var a = x
      var b = x
      var op = NoExtraOp()
      let ra = cgSolve(g, mask, rhs, a, T(1e-5), 30, s)
      let rb = cgSolveOp(g, mask, rhs, b, T(1e-5), 30, s, op)
      doAssert ra.iterations == rb.iterations
      doAssert bits(ra.relResidual) == bits(rb.relResidual)
      for i in 0 ..< n: doAssert bits(a[i]) == bits(b[i])
    doAssert cellNeighborAt(g, 0, 0, 0, 0, 0, 1) == 1
    doAssert cellNeighborAt(g, 0, 0, 0, 0, 0, -1) == (if periodic: 2 else: -1)
    doAssert faceNeighborAt(g, 0, [3, 0, 0], 0, 1) == -1 or periodic
    doAssert faceNeighborAt(g, 1, [0, 0, 0], 1, 1) == g.vIndex(0, 1, 0)

checkFused[float32]()
checkFused[float64]()
echo "fused Poisson and neighbor addressing passed"
