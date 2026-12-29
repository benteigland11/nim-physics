import std/[unittest, math, random, strutils]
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

type
  RankOneOp = object
    u: seq[float]
    sigma: float
    constNull: bool

proc applyExtra(op: var RankOneOp; x: openArray[float]; y: var openArray[float]) =
  var s = 0.0
  for c in 0 ..< op.u.len: s += op.u[c] * x[c]
  s *= op.sigma
  for c in 0 ..< op.u.len:
    if op.u[c] != 0.0: y[c] += s * op.u[c]

proc constantNullSpace(op: RankOneOp): bool = op.constNull

proc denseSolve(a: seq[seq[float]]; b: seq[float]): seq[float] =
  ## Gaussian elimination with partial pivoting (reference only).
  let n = b.len
  var m = a
  var r = b
  for col in 0 ..< n:
    var piv = col
    for row in col + 1 ..< n:
      if abs(m[row][col]) > abs(m[piv][col]): piv = row
    swap(m[col], m[piv]); swap(r[col], r[piv])
    for row in col + 1 ..< n:
      let f = m[row][col] / m[col][col]
      for k in col ..< n: m[row][k] -= f * m[col][k]
      r[row] -= f * r[col]
  result = newSeq[float](n)
  for row in countdown(n - 1, 0):
    var s = r[row]
    for k in row + 1 ..< n: s -= m[row][k] * result[k]
    result[row] = s / m[row][row]

suite "cgSolveOp operator hook (v1.1.0)":
  test "NoExtraOp reproduces cgSolve bitwise (closed, periodic, open, f32)":
    for variant in 0 .. 2:
      var g = GridDims(nx: 10, ny: 9, nz: 8)
      if variant == 1: g.periodic = [true, true, true]
      if variant == 2: g.openSide[5] = true
      var mask = newSeq[uint8](g.cellCount)
      for k in 3 .. 5:
        for j in 3 .. 5:
          for i in 3 .. 6: mask[g.cellIndex(i, j, k)] = cellSolid
      var r = initRand(100 + variant)
      var rhs = newSeq[float](g.cellCount)
      for x in rhs.mitems: x = r.rand(2.0) - 1.0
      var xa = newSeq[float](g.cellCount)
      for x in xa.mitems: x = r.rand(0.1)
      var xb = xa
      var sa = initCgScratch[float](g)
      var sb = initCgScratch[float](g)
      var op = NoExtraOp()
      let ra = cgSolve(g, mask, rhs, xa, 1e-11, 3000, sa)
      let rb = cgSolveOp(g, mask, rhs, xb, 1e-11, 3000, sb, op)
      check ra.iterations == rb.iterations
      check cast[uint64](ra.relResidual) == cast[uint64](rb.relResidual)
      var same = true
      for c in 0 ..< xa.len:
        if cast[uint64](xa[c]) != cast[uint64](xb[c]): same = false
      check same
    block:
      let g = GridDims(nx: 8, ny: 8, nz: 8)
      let mask = newSeq[uint8](g.cellCount)
      var r = initRand(9)
      var rhs = newSeq[float32](g.cellCount)
      for x in rhs.mitems: x = float32(r.rand(2.0) - 1.0)
      var xa = newSeq[float32](g.cellCount)
      var xb = xa
      var sa = initCgScratch[float32](g)
      var sb = initCgScratch[float32](g)
      var op = NoExtraOp()
      let ra = cgSolve(g, mask, rhs, xa, 1e-5'f32, 2000, sa)
      let rb = cgSolveOp(g, mask, rhs, xb, 1e-5'f32, 2000, sb, op)
      check ra.iterations == rb.iterations
      var same = true
      for c in 0 ..< xa.len:
        if cast[uint32](xa[c]) != cast[uint32](xb[c]): same = false
      check same

  test "SPD rank-1 extra term matches a dense reference (singular and non-singular)":
    for constNull in [true, false]:
      let g = GridDims(nx: 5, ny: 4, nz: 4)
      var mask = newSeq[uint8](g.cellCount)
      mask[g.cellIndex(2, 1, 1)] = cellSolid
      mask[g.cellIndex(2, 2, 1)] = cellSolid
      let n = g.cellCount
      var r = initRand(if constNull: 5 else: 6)
      var op = RankOneOp(u: newSeq[float](n), sigma: 2.5, constNull: constNull)
      for c in 0 ..< n:
        if mask[c] == cellFluid: op.u[c] = r.rand(2.0) - 1.0
      if constNull:
        # make u orthogonal to constants so the null space stays the constant vector
        var s = 0.0
        var cnt = 0
        for c in 0 ..< n:
          if mask[c] == cellFluid: s += op.u[c]; inc cnt
        for c in 0 ..< n:
          if mask[c] == cellFluid: op.u[c] -= s / cnt.float
      var rhs = newSeq[float](n)
      for c in 0 ..< n:
        if mask[c] == cellFluid: rhs[c] = r.rand(2.0) - 1.0
      if constNull: removeFluidMean(mask, rhs)
      # dense operator over fluid cells (plus a constant-pinning row when singular)
      var fl: seq[int]
      for c in 0 ..< n:
        if mask[c] == cellFluid: fl.add c
      let m = fl.len
      var a = newSeq[seq[float]](m)
      var e = newSeq[float](n)
      var y = newSeq[float](n)
      for jj in 0 ..< m:
        for c in 0 ..< n: e[c] = 0.0
        e[fl[jj]] = 1.0
        applyPoisson(g, mask, e, y)
        applyExtra(op, e, y)
        for ii in 0 ..< m:
          if a[ii].len == 0: a[ii] = newSeq[float](m)
          a[ii][jj] = y[fl[ii]]
      var b = newSeq[float](m)
      for ii in 0 ..< m: b[ii] = rhs[fl[ii]]
      if constNull:
        for jj in 0 ..< m: a[0][jj] += 1.0   # A + e0 1^T: unique solution with the same mean-free part
      var xref = denseSolve(a, b)
      if constNull:
        var s = 0.0
        for v in xref: s += v
        for v in xref.mitems: v -= s / m.float
      var x = newSeq[float](n)
      var s = initCgScratch[float](g)
      let res = cgSolveOp(g, mask, rhs, x, 1e-13, 1000, s, op)
      check res.relResidual <= 1e-13
      var err = 0.0
      var scale = 0.0
      for ii in 0 ..< m:
        err = max(err, abs(x[fl[ii]] - xref[ii]))
        scale = max(scale, abs(xref[ii]))
      check err <= 1e-9 * max(scale, 1.0)

  test "cgSolveOp allocates nothing":
    when defined(nimAllocStats):
      let g = GridDims(nx: 12, ny: 12, nz: 12)
      let mask = newSeq[uint8](g.cellCount)
      var op = RankOneOp(u: newSeq[float](g.cellCount), sigma: 1.0, constNull: true)
      for c in 0 ..< g.cellCount: op.u[c] = (if c mod 2 == 0: 1.0 else: -1.0)
      var rhs = newSeq[float](g.cellCount)
      for c in 0 ..< g.cellCount: rhs[c] = sin(c.float)
      var x = newSeq[float](g.cellCount)
      var s = initCgScratch[float](g)
      discard cgSolveOp(g, mask, rhs, x, 1e-10, 500, s, op)
      for c in 0 ..< g.cellCount: x[c] = 0.0
      let before = getAllocStats()
      let res = cgSolveOp(g, mask, rhs, x, 1e-10, 500, s, op)
      let after = getAllocStats()
      check res.iterations > 0
      let d = $(after - before)
      check d.startsWith("(allocCount: 0,")
    else:
      checkpoint "cgSolveOp allocation check needs -d:nimAllocStats (tests/config.nims)"
      check false

proc ghostCheck[T: SomeFloat](variant: int) =
  var g = GridDims(nx: 5, ny: 4, nz: 4)
  if variant == 1: g.periodic = [true, true, false]
  if variant == 2: g.openSide[5] = true
  var mask = newSeq[uint8](g.cellCount)
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        let c = g.cellIndex(i, j, k)
        if k >= 2 and variant != 2: mask[c] = cellOpen
        if i == 2 and j == 1: mask[c] = cellSolid
  var p = newSeq[T](g.cellCount)
  for c in 0 ..< p.len:
    if mask[c] == cellFluid:
      let k = c div (g.nx * g.ny)
      p[c] = T(4 - k) * T(0.5)
  var gx = newSeq[T](g.uCount)
  var gy = newSeq[T](g.vCount)
  var gz = newSeq[T](g.wCount)
  let h = T(0.25)
  let dt = T(0.125)
  var u = newSeq[T](g.uCount)
  var v = newSeq[T](g.vCount)
  var w = newSeq[T](g.wCount)
  var u0, v0, w0: seq[T]
  u[0] = T(-0.0)
  u0 = u; v0 = v; w0 = w
  subtractGradientMac(g, mask, h, dt, p, u0, v0, w0)
  subtractGradientMacGhost(g, mask, h, dt, p, gx, gy, gz, u, v, w)
  check u == u0 and v == v0 and w == w0

  for x in gx.mitems: x = T(0.75)
  for x in gy.mitems: x = T(-0.5)
  for x in gz.mitems: x = T(1.25)
  for x in u.mitems: x = T(0)
  for x in v.mitems: x = T(0)
  for x in w.mitems: x = T(0)
  subtractGradientMacGhost(g, mask, h, dt, p, gx, gy, gz, u, v, w)
  var ap = newSeq[T](g.cellCount)
  applyPoisson(g, mask, p, ap)
  var rhs = ap
  addGhostPressureRhs(g, mask, gx, gy, gz, rhs)
  # With zero initial velocity, div(new) = -(dt/h^2) * (A p - ghost).
  var err = 0.0
  for c in 0 ..< p.len:
    if mask[c] != cellFluid:
      check rhs[c] == ap[c]
      continue
    let i = c mod g.nx
    let j = (c div g.nx) mod g.ny
    let k = c div (g.nx * g.ny)
    let d = float64(u[g.uIndex(i+1,j,k)] - u[g.uIndex(i,j,k)] +
                    v[g.vIndex(i,j+1,k)] - v[g.vIndex(i,j,k)] +
                    w[g.wIndex(i,j,k+1)] - w[g.wIndex(i,j,k)])
    let want = float64(dt) / float64(h) * float64(ap[c] - (rhs[c] - ap[c]))
    err = max(err, abs(d - want))
  check err < (when T is float32: 1e-5 else: 1e-12)
  if g.periodic[0]:
    for k in 0 ..< g.nz:
      for j in 0 ..< g.ny: check u[g.uIndex(g.nx,j,k)] == u[g.uIndex(0,j,k)]

  # Solve the projected system from the ghost-generated velocity field.
  var divs = newSeq[T](g.cellCount)
  divergenceMac(g, h, u, v, w, divs)
  var b = newSeq[T](g.cellCount)
  for c in 0 ..< b.len:
    if mask[c] == cellFluid: b[c] = -h*h/dt * divs[c]
  addGhostPressureRhs(g, mask, gx, gy, gz, b)
  var x = newSeq[T](g.cellCount)
  var s = initCgScratch[T](g)
  var op = NoExtraOp()
  discard cgSolveOp(g, mask, b, x, (when T is float32: T(1e-5) else: T(1e-11)), 2000, s, op)
  for q in 0 ..< u.len: u[q] = T(0)
  for q in 0 ..< v.len: v[q] = T(0)
  for q in 0 ..< w.len: w[q] = T(0)
  subtractGradientMacGhost(g, mask, h, dt, p, gx, gy, gz, u, v, w)
  subtractGradientMacGhost(g, mask, h, dt, x, gx, gy, gz, u, v, w)
  let dv = maxAbsDivergenceChecked(g, mask, h, u, v, w)
  check dv < (when T is float32: 1e-3 else: 1e-8)
  var scratch = newSeq[T](g.cellCount)
  let tr = trueResidualOp(g, mask, b, x, scratch, op)
  check tr < (when T is float32: 1e-3 else: 1e-8)

  # A non-finite velocity on a fluid face is reported as infinity.
  w[g.wIndex(0, 0, 0)] = T(NaN)
  check maxAbsDivergenceChecked(g, mask, h, u, v, w) == Inf

suite "ghost pressure and checked diagnostics (v1.2.0)":
  test "ghost rhs and gradient agree, f64 and f32":
    for variant in 0 .. 2:
      ghostCheck[float64](variant)
      ghostCheck[float32](variant)
  test "true residual respects the null space":
    let g = GridDims(nx: 3, ny: 2, nz: 2)
    let mask = newSeq[uint8](g.cellCount)
    var x = newSeq[float](g.cellCount)
    for c in 0 ..< x.len: x[c] = sin(float(c))
    var rhs = newSeq[float](g.cellCount)
    applyPoisson(g, mask, x, rhs)
    for c in 0 ..< rhs.len: rhs[c] += 2.0
    var scratch = newSeq[float](g.cellCount)
    var op = NoExtraOp()
    check trueResidualOp(g, mask, rhs, x, scratch, op) < 1e-12
    var pinned = RankOneOp(u: newSeq[float](g.cellCount), sigma: 0.0, constNull: false)
    check trueResidualOp(g, mask, rhs, x, scratch, pinned) > 0.1
    let zero = newSeq[float](g.cellCount)
    check trueResidualOp(g, mask, zero, zero, scratch, op) == 0.0
    check trueResidualOp(g, mask, zero, x, scratch, op) > 0.0
    x[0] = Inf
    check trueResidualOp(g, mask, rhs, x, scratch, op) == Inf
  test "ghost helpers allocate nothing":
    when defined(nimAllocStats):
      let g = GridDims(nx: 4, ny: 4, nz: 4)
      var mask = newSeq[uint8](g.cellCount)
      mask[^1] = cellOpen
      var u = newSeq[float](g.uCount)
      var v = newSeq[float](g.vCount)
      var w = newSeq[float](g.wCount)
      var p = newSeq[float](g.cellCount)
      var scratch = newSeq[float](g.cellCount)
      var op = NoExtraOp()
      var gx = newSeq[float](g.uCount)
      var gy = newSeq[float](g.vCount)
      var gz = newSeq[float](g.wCount)
      var acc = 0.0
      let before = getAllocStats()
      addGhostPressureRhs(g, mask, gx, gy, gz, p)
      subtractGradientMacGhost(g, mask, 0.25, 0.1, p, gx, gy, gz, u, v, w)
      acc += maxAbsDivergenceChecked(g, mask, 0.25, u, v, w)
      acc += trueResidualOp(g, mask, p, p, scratch, op)
      let after = getAllocStats()
      check ($ (after - before)).startsWith("(allocCount: 0,")
      checkpoint $acc
    else:
      check false
