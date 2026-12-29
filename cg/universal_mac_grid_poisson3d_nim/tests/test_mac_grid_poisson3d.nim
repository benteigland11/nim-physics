import std/[unittest, math, random]
import ../src/mac_grid_poisson3d_lib

proc manufacturedError(n: int): float =
  let g = GridDims(nx: n, ny: n, nz: n, periodic: [true, true, true])
  let h = 2.0 * PI / n.float
  let mask = newSeq[uint8](g.cellCount)
  var rhs = newSeq[float](g.cellCount)
  var exact = newSeq[float](g.cellCount)
  for k in 0 ..< n:
    for j in 0 ..< n:
      for i in 0 ..< n:
        let x = (i.float + 0.5) * h
        let y = (j.float + 0.5) * h
        let z = (k.float + 0.5) * h
        let e = sin(x) * sin(y) * sin(z)
        exact[g.cellIndex(i, j, k)] = e
        rhs[g.cellIndex(i, j, k)] = 3.0 * h * h * e
  var x = newSeq[float](g.cellCount)
  var s = initCgScratch[float](g)
  let res = cgSolve(g, mask, rhs, x, 1e-12, 2000, s)
  doAssert res.relResidual <= 1e-12
  removeFluidMean(mask, exact)
  for c in 0 ..< x.len: result = max(result, abs(x[c] - exact[c]))

proc randomField(g: GridDims; seed: int): (seq[float], seq[float], seq[float]) =
  var r = initRand(seed)
  var u = newSeq[float](g.uCount)
  var v = newSeq[float](g.vCount)
  var w = newSeq[float](g.wCount)
  for x in u.mitems: x = r.rand(2.0) - 1.0
  for x in v.mitems: x = r.rand(2.0) - 1.0
  for x in w.mitems: x = r.rand(2.0) - 1.0
  (u, v, w)

proc zeroWalls(g: GridDims; mask: seq[uint8]; u, v, w: var seq[float]) =
  ## Closed box: zero every domain-boundary face and every face touching a solid.
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 .. g.nx:
        let a = (if i == 0: cellSolid else: mask[g.cellIndex(i - 1, j, k)])
        let b = (if i == g.nx: cellSolid else: mask[g.cellIndex(i, j, k)])
        if a == cellSolid or b == cellSolid: u[g.uIndex(i, j, k)] = 0.0
  for k in 0 ..< g.nz:
    for j in 0 .. g.ny:
      for i in 0 ..< g.nx:
        let a = (if j == 0: cellSolid else: mask[g.cellIndex(i, j - 1, k)])
        let b = (if j == g.ny: cellSolid else: mask[g.cellIndex(i, j, k)])
        if a == cellSolid or b == cellSolid: v[g.vIndex(i, j, k)] = 0.0
  for k in 0 .. g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        let a = (if k == 0: cellSolid else: mask[g.cellIndex(i, j, k - 1)])
        let b = (if k == g.nz: cellSolid else: mask[g.cellIndex(i, j, k)])
        if a == cellSolid or b == cellSolid: w[g.wIndex(i, j, k)] = 0.0

suite "mac grid poisson 3d":
  test "manufactured periodic solution converges at second order":
    let e16 = manufacturedError(16)
    let e32 = manufacturedError(32)
    check e32 < e16
    check e16 / e32 >= 3.5

  test "closed box with interior solid projects to divergence free":
    let g = GridDims(nx: 12, ny: 12, nz: 12)
    var mask = newSeq[uint8](g.cellCount)
    for k in 4 .. 7:
      for j in 4 .. 7:
        for i in 4 .. 7: mask[g.cellIndex(i, j, k)] = cellSolid
    var (u, v, w) = randomField(g, 7)
    zeroWalls(g, mask, u, v, w)
    let before = maxAbsDivergence(g, mask, 0.1, u, v, w)
    var p = newSeq[float](g.cellCount)
    var rhs = newSeq[float](g.cellCount)
    var s = initCgScratch[float](g)
    let res = projectMac(g, mask, 0.1, 0.01, u, v, w, p, rhs, 1e-13, 5000, s)
    check res.iterations > 0
    check before * 0.1 > 0.1
    check maxAbsDivergence(g, mask, 0.1, u, v, w) * 0.1 <= 1e-9

  test "open side gives a non-singular system that converges":
    var g = GridDims(nx: 10, ny: 10, nz: 10)
    g.openSide[3] = true
    let mask = newSeq[uint8](g.cellCount)
    check hasDirichlet(g, mask)
    var (u, v, w) = randomField(g, 3)
    zeroWalls(g, mask, u, v, w)
    var p = newSeq[float](g.cellCount)
    var rhs = newSeq[float](g.cellCount)
    var s = initCgScratch[float](g)
    discard projectMac(g, mask, 0.1, 0.01, u, v, w, p, rhs, 1e-13, 5000, s)
    # +y boundary faces are free; interior divergence must still vanish
    check maxAbsDivergence(g, mask, 0.1, u, v, w) * 0.1 <= 1e-9

  test "warm start from the solution needs zero iterations":
    let g = GridDims(nx: 8, ny: 8, nz: 8, periodic: [true, true, true])
    let mask = newSeq[uint8](g.cellCount)
    var r = initRand(11)
    var rhs = newSeq[float](g.cellCount)
    for x in rhs.mitems: x = r.rand(1.0)
    var x = newSeq[float](g.cellCount)
    var s = initCgScratch[float](g)
    discard cgSolve(g, mask, rhs, x, 1e-12, 1000, s)
    let again = cgSolve(g, mask, rhs, x, 1e-10, 1000, s)
    check again.iterations == 0

  test "planted control: skipping the projection leaves divergence":
    let g = GridDims(nx: 8, ny: 8, nz: 8)
    let mask = newSeq[uint8](g.cellCount)
    var (u, v, w) = randomField(g, 5)
    zeroWalls(g, mask, u, v, w)
    check maxAbsDivergence(g, mask, 0.1, u, v, w) * 0.1 > 1e-3

  test "float32 projection":
    let g = GridDims(nx: 8, ny: 8, nz: 8, periodic: [true, true, true])
    let mask = newSeq[uint8](g.cellCount)
    var r = initRand(2)
    var u = newSeq[float32](g.uCount)
    var v = newSeq[float32](g.vCount)
    var w = newSeq[float32](g.wCount)
    for x in u.mitems: x = float32(r.rand(2.0) - 1.0)
    for x in v.mitems: x = float32(r.rand(2.0) - 1.0)
    for x in w.mitems: x = float32(r.rand(2.0) - 1.0)
    for k in 0 ..< 8:
      for j in 0 ..< 8:
        u[g.uIndex(8, j, k)] = u[g.uIndex(0, j, k)]
        v[g.vIndex(j, 8, k)] = v[g.vIndex(j, 0, k)]
        w[g.wIndex(j, k, 8)] = w[g.wIndex(j, k, 0)]
    var p = newSeq[float32](g.cellCount)
    var rhs = newSeq[float32](g.cellCount)
    var s = initCgScratch[float32](g)
    discard projectMac(g, mask, 0.125'f32, 0.01'f32, u, v, w, p, rhs, 1e-6'f32, 2000, s)
    check maxAbsDivergence(g, mask, 0.125'f32, u, v, w) * 0.125'f32 <= 1e-4'f32
