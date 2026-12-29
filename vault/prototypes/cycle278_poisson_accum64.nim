import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib
import std/math

func dotFluid64[T: SomeFloat](mask: openArray[uint8]; a, b: openArray[T]): T =
  var sum = 0.0
  for c in 0 ..< a.len:
    if mask[c] == cellFluid: sum += float64(a[c]) * float64(b[c])
  T(sum)

proc cgSolveOp64*[T: SomeFloat; Op](g: GridDims; mask: openArray[uint8]; rhs: openArray[T]; x: var openArray[T];
                                  tol: T; maxIter: int; s: var CgScratch[T]; op: var Op): CgResult[T] =
  ## Conjugate gradient for (A + E) x = rhs on fluid cells, where A is `applyPoisson` and E is a
  ## user operator supplied statically through `Op` (no closures, no allocations):
  ##   proc applyExtra(op: var Op; x: openArray[T]; y: var openArray[T])   # y += E x (fluid cells only)
  ## E must be symmetric positive semi-definite on the fluid cells (e.g. a sum of low-rank terms
  ## Jt M^-1 J). Optionally `Op` may provide
  ##   proc constantNullSpace(op: Op): bool
  ## returning false when E x 1 != 0, which makes the system non-singular even without a Dirichlet
  ## cell (no mean removal). Without that proc, constants are assumed to stay in the null space of E
  ## exactly as for `cgSolve`. With `NoExtraOp` the iteration is bitwise identical to `cgSolve`.
  mixin applyExtra, constantNullSpace
  let n = g.cellCount
  var singular = not g.hasDirichlet(mask)
  when compiles(constantNullSpace(op)):
    if singular and not constantNullSpace(op): singular = false
  for c in 0 ..< n:
    if mask[c] != cellFluid: x[c] = T(0)
  applyPoisson(g, mask, x, s.q)
  applyExtra(op, x, s.q)
  for c in 0 ..< n:
    s.r[c] = (if mask[c] == cellFluid: rhs[c] - s.q[c] else: T(0))
  var bMean = T(0)
  if singular:
    var cnt = 0
    for c in 0 ..< n:
      if mask[c] == cellFluid:
        bMean += rhs[c]
        inc cnt
    if cnt > 0: bMean /= T(cnt)
    removeFluidMean(mask, s.r)
  var bn = T(0)
  var bn64 = 0.0
  for c in 0 ..< n:
    if mask[c] == cellFluid:
      let b = float64(rhs[c] - bMean)
      bn64 += b * b
  bn = T(sqrt(bn64))
  var rr = dotFluid64(mask, s.r, s.r)
  if bn == T(0) or sqrt(rr) <= tol * bn:
    return CgResult[T](iterations: 0, relResidual: (if bn == T(0): T(0) else: sqrt(rr) / bn))
  for c in 0 ..< n: s.d[c] = s.r[c]
  var it = 0
  while it < maxIter:
    applyPoisson(g, mask, s.d, s.q)
    applyExtra(op, s.d, s.q)
    let dq = dotFluid64(mask, s.d, s.q)
    if dq <= T(0): break
    let a = rr / dq
    for c in 0 ..< n:
      if mask[c] == cellFluid:
        x[c] += a * s.d[c]
        s.r[c] -= a * s.q[c]
    if singular: removeFluidMean(mask, s.r)
    let rr2 = dotFluid64(mask, s.r, s.r)
    inc it
    if sqrt(rr2) <= tol * bn:
      rr = rr2
      break
    let beta = rr2 / rr
    for c in 0 ..< n:
      s.d[c] = (if mask[c] == cellFluid: s.r[c] + beta * s.d[c] else: T(0))
    rr = rr2
  if singular: removeFluidMean(mask, x)
  CgResult[T](iterations: it, relResidual: sqrt(rr) / bn)
