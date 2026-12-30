## MAC Grid Poisson 3D: matrix-free pressure projection on a staggered (MAC) grid.
##
## Generic over `T: SomeFloat`. Cells carry a kind mask (fluid / solid / open).
## Face velocities live on a staggered grid:
##   u: (nx+1) * ny * nz, index (k*ny + j)*(nx+1) + i   (face between cells i-1 and i)
##   v: nx * (ny+1) * nz, index (k*(ny+1) + j)*nx + i
##   w: nx * ny * (nz+1), index (k*ny + j)*nx + i
## On a periodic axis the last face aliases the first and both are kept equal.
## The operator is A = -h^2 * Laplacian (7-point), restricted to fluid cells:
## solid neighbours are Neumann (dropped), open neighbours / open domain sides are
## Dirichlet p = 0. Dot products are summed in fixed cell order (deterministic).

import std/math

const
  cellFluid* = 0'u8
  cellSolid* = 1'u8
  cellOpen* = 2'u8

type
  GridDims* = object
    nx*, ny*, nz*: int
    periodic*: array[3, bool]       ## per axis x, y, z
    openSide*: array[6, bool]       ## -x, +x, -y, +y, -z, +z: Dirichlet p = 0 outside (ignored on periodic axes)

  CgScratch*[T: SomeFloat] = object
    r*, d*, q*: seq[T]
    stencil: seq[uint16]
    stencilMask: seq[uint8]
    stencilDims: GridDims
    stencilValid: bool

  CgResult*[T: SomeFloat] = object
    iterations*: int
    relResidual*: T

func cellCount*(g: GridDims): int = g.nx * g.ny * g.nz
func uCount*(g: GridDims): int = (g.nx + 1) * g.ny * g.nz
func vCount*(g: GridDims): int = g.nx * (g.ny + 1) * g.nz
func wCount*(g: GridDims): int = g.nx * g.ny * (g.nz + 1)
func cellIndex*(g: GridDims; i, j, k: int): int {.inline.} = (k * g.ny + j) * g.nx + i
func uIndex*(g: GridDims; i, j, k: int): int {.inline.} = (k * g.ny + j) * (g.nx + 1) + i
func vIndex*(g: GridDims; i, j, k: int): int {.inline.} = (k * (g.ny + 1) + j) * g.nx + i
func wIndex*(g: GridDims; i, j, k: int): int {.inline.} = (k * g.ny + j) * g.nx + i

proc initCgScratch*[T: SomeFloat](g: GridDims): CgScratch[T] =
  let n = g.cellCount
  CgScratch[T](r: newSeq[T](n), d: newSeq[T](n), q: newSeq[T](n))

func dims3(g: GridDims): array[3, int] {.inline.} = [g.nx, g.ny, g.nz]

func neighborKind(g: GridDims; mask: openArray[uint8]; i, j, k, axis, dir: int; nb: var int): uint8 {.inline.} =
  ## Kind of the neighbour across one face. nb receives its cell index (or -1 outside the domain).
  var c = [i, j, k]
  c[axis] += dir
  let n = g.dims3[axis]
  if c[axis] < 0 or c[axis] >= n:
    if g.periodic[axis]:
      c[axis] = (c[axis] + n) mod n
    else:
      nb = -1
      return (if g.openSide[2 * axis + (if dir > 0: 1 else: 0)]: cellOpen else: cellSolid)
  nb = g.cellIndex(c[0], c[1], c[2])
  mask[nb]

func cellNeighborAt*(g: GridDims; c, i, j, k, axis, dir: int): int {.inline.} =
  ## Neighbor of cell c whose decoded coordinates are (i, j, k).
  ## axis is in 0..2 and dir is -1 or +1. Returns -1 outside a nonperiodic domain.
  var q, n, stride: int
  case axis
  of 0: q = i; n = g.nx; stride = 1
  of 1: q = j; n = g.ny; stride = g.nx
  else: q = k; n = g.nz; stride = g.nx * g.ny
  let t = q + dir
  if t < 0:
    return (if g.periodic[axis]: c + (n - 1) * stride else: -1)
  if t >= n:
    return (if g.periodic[axis]: c - (n - 1) * stride else: -1)
  c + dir * stride

func faceNeighborAt*(g: GridDims; a: int; q: array[3, int]; b, dir: int): int {.inline.} =
  ## Neighbor of a face of component a, including the extra nonperiodic normal
  ## face and the periodic normal seam. b is in 0..2 and dir is -1 or +1.
  var r = q
  r[b] += dir
  let n = (if b == 0: g.nx elif b == 1: g.ny else: g.nz)
  if r[b] < 0 or r[b] >= n + (if b == a: 1 else: 0) or (b == a and g.periodic[b] and r[b] == n):
    if g.periodic[b]:
      if r[b] < 0: r[b] = n - 1
      elif r[b] >= n: r[b] = 0
    else:
      return -1
  case a
  of 0: g.uIndex(r[0], r[1], r[2])
  of 1: g.vIndex(r[0], r[1], r[2])
  else: g.wIndex(r[0], r[1], r[2])

func hasDirichlet*(g: GridDims; mask: openArray[uint8]): bool =
  ## True when any fluid cell touches an open cell or an open domain side (no null space).
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        if mask[g.cellIndex(i, j, k)] != cellFluid: continue
        for axis in 0 .. 2:
          for dir in [-1, 1]:
            var nb = 0
            if g.neighborKind(mask, i, j, k, axis, dir, nb) == cellOpen: return true
  false

proc applyPoisson*[T: SomeFloat](g: GridDims; mask: openArray[uint8]; x: openArray[T]; y: var openArray[T]) =
  ## y = A x on fluid cells (A = -h^2 Laplacian with Neumann solids, Dirichlet opens); y = 0 elsewhere.
  ## Interior cells (all six neighbours inside the domain) take a direct-offset fast path that adds
  ## the neighbours in the same order (-x, +x, -y, +y, -z, +z) as the general path, so results are
  ## bitwise identical; boundary cells use the general neighbour lookup (periodic wrap, open sides).
  let sy = g.nx
  let sz = g.nx * g.ny
  for k in 0 ..< g.nz:
    let kIn = k > 0 and k < g.nz - 1
    for j in 0 ..< g.ny:
      let jkIn = kIn and j > 0 and j < g.ny - 1
      for i in 0 ..< g.nx:
        let c = g.cellIndex(i, j, k)
        if mask[c] != cellFluid:
          y[c] = T(0)
          continue
        var diag = T(0)
        var s = T(0)
        if jkIn and i > 0 and i < g.nx - 1:
          for off in [-1, 1, -sy, sy, -sz, sz]:
            let kind = mask[c + off]
            if kind == cellSolid: continue
            diag += T(1)
            if kind == cellFluid: s += x[c + off]
        else:
          for axis in 0 .. 2:
            for dir in [-1, 1]:
              var nb = 0
              let kind = g.neighborKind(mask, i, j, k, axis, dir, nb)
              if kind == cellSolid: continue
              diag += T(1)
              if kind == cellFluid: s += x[nb]
        y[c] = diag * x[c] - s

proc preparePoissonStencil[T: SomeFloat](g: GridDims; mask: openArray[uint8]; s: var CgScratch[T]) =
  let n = g.cellCount
  if s.stencilValid and s.stencilDims == g and s.stencil.len == n and s.stencilMask.len == mask.len:
    var same = true
    for c in 0 ..< mask.len:
      if s.stencilMask[c] != mask[c]:
        same = false
        break
    if same: return
  s.stencilValid = false
  s.stencil.setLen(n)
  s.stencilMask.setLen(mask.len)
  for c in 0 ..< mask.len: s.stencilMask[c] = mask[c]
  s.stencilDims = g
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        let c = g.cellIndex(i, j, k)
        var code = 0'u16
        if mask[c] == cellFluid:
          code = code or 512'u16
          let interior = i > 0 and i < g.nx - 1 and j > 0 and j < g.ny - 1 and k > 0 and k < g.nz - 1
          if interior: code = code or 1024'u16
          var diag = 0
          for axis in 0 .. 2:
            for di in 0 .. 1:
              var nb = 0
              let kind = g.neighborKind(mask, i, j, k, axis, (if di == 0: -1 else: 1), nb)
              if kind != cellSolid: inc diag
              if kind == cellFluid: code = code or (1'u16 shl (2 * axis + di))
          code = code or (uint16(diag) shl 6)
        s.stencil[c] = code
  s.stencilValid = true

when defined(cgReferenceKernels):
  proc applyPoissonPreparedReference[T: SomeFloat](g: GridDims; mask: openArray[uint8]; x: openArray[T];
                                          y: var openArray[T]; s: CgScratch[T]) {.inline.} =
    let sy = g.nx
    let sz = g.nx * g.ny
    let n = g.cellCount
    for c in 0 ..< n:
      let code = s.stencil[c]
      if (code and 512'u16) == 0:
        y[c] = T(0)
        continue
      if (code and 1024'u16) != 0:
        var sum = T(0)
        if (code and 63'u16) == 63'u16:
          sum += x[c - 1]
          sum += x[c + 1]
          sum += x[c - sy]
          sum += x[c + sy]
          sum += x[c - sz]
          sum += x[c + sz]
        else:
          if (code and 1'u16) != 0: sum += x[c - 1]
          if (code and 2'u16) != 0: sum += x[c + 1]
          if (code and 4'u16) != 0: sum += x[c - sy]
          if (code and 8'u16) != 0: sum += x[c + sy]
          if (code and 16'u16) != 0: sum += x[c - sz]
          if (code and 32'u16) != 0: sum += x[c + sz]
        let diag = int((code shr 6) and 7'u16)
        y[c] = T(diag) * x[c] - sum
      else:
        let i = c mod g.nx
        let j = (c div g.nx) mod g.ny
        let k = c div sz
        var diag = T(0)
        var sum = T(0)
        for axis in 0 .. 2:
          for dir in [-1, 1]:
            var nb = 0
            let kind = g.neighborKind(mask, i, j, k, axis, dir, nb)
            if kind == cellSolid: continue
            diag += T(1)
            if kind == cellFluid: sum += x[nb]
        y[c] = diag * x[c] - sum

proc applyPoissonPrepared[T: SomeFloat; fused: static bool = false](
    g: GridDims; mask: openArray[uint8]; x: openArray[T];
    y: var openArray[T]; s: CgScratch[T]): T {.inline.} =
  when defined(cgReferenceKernels):
    applyPoissonPreparedReference(g, mask, x, y, s)
    when fused:
      var acc = T(0)
      for c in 0 ..< x.len:
        if mask[c] == cellFluid: acc += x[c] * y[c]
      return acc
  else:
    let sy = g.nx
    let sz = g.nx * g.ny
    let n = g.cellCount
    var ix, iy, iz = 0
    var acc = T(0)
    for c in 0 ..< n:
      let code = s.stencil[c]
      if (code and 512'u16) == 0:
        y[c] = T(0)
      else:
        if (code and 1024'u16) != 0:
          var sum = T(0)
          if (code and 63'u16) == 63'u16:
            sum += x[c - 1]
            sum += x[c + 1]
            sum += x[c - sy]
            sum += x[c + sy]
            sum += x[c - sz]
            sum += x[c + sz]
          else:
            if (code and 1'u16) != 0: sum += x[c - 1]
            if (code and 2'u16) != 0: sum += x[c + 1]
            if (code and 4'u16) != 0: sum += x[c - sy]
            if (code and 8'u16) != 0: sum += x[c + sy]
            if (code and 16'u16) != 0: sum += x[c - sz]
            if (code and 32'u16) != 0: sum += x[c + sz]
          let diag = int((code shr 6) and 7'u16)
          y[c] = T(diag) * x[c] - sum
        else:
          let diag = T(int((code shr 6) and 7'u16))
          var sum = T(0)
          template addNeighbor(axis: static int; di: static int) =
            const bit = 1'u16 shl (2 * axis + di)
            if (code and bit) != 0:
              let stride = (if axis == 0: 1 elif axis == 1: sy else: sz)
              let coord = (if axis == 0: ix elif axis == 1: iy else: iz)
              let dim = (if axis == 0: g.nx elif axis == 1: g.ny else: g.nz)
              var nb: int
              if di == 0:
                nb = (if coord > 0: c - stride else: c + (dim - 1) * stride)
              else:
                nb = (if coord + 1 < dim: c + stride else: c - (dim - 1) * stride)
              sum += x[nb]
          addNeighbor(0, 0)
          addNeighbor(0, 1)
          addNeighbor(1, 0)
          addNeighbor(1, 1)
          addNeighbor(2, 0)
          addNeighbor(2, 1)
          y[c] = diag * x[c] - sum
        when fused:
          acc += x[c] * y[c]
      inc ix
      if ix == g.nx:
        ix = 0
        inc iy
        if iy == g.ny:
          iy = 0
          inc iz
    when fused:
      return acc

proc applyPoissonCached*[T: SomeFloat](g: GridDims; mask: openArray[uint8]; x: openArray[T];
                                       y: var openArray[T]; s: var CgScratch[T]) =
  ## Same operator as applyPoisson, reusing a stencil derived from the mask and dimensions.
  ## The standalone call validates the cache on every invocation.
  when defined(cgReferenceKernels):
    applyPoisson(g, mask, x, y)
  else:
    preparePoissonStencil(g, mask, s)
    discard applyPoissonPrepared[T, false](g, mask, x, y, s)

func dotFluid[T: SomeFloat](mask: openArray[uint8]; a, b: openArray[T]): T {.inline.} =
  for c in 0 ..< a.len:
    if mask[c] == cellFluid: result += a[c] * b[c]

proc removeFluidMean*[T: SomeFloat](mask: openArray[uint8]; x: var openArray[T]) =
  ## Subtracts the mean over fluid cells (keeps vectors in range(A) when A is singular).
  var s = T(0)
  var n = 0
  for c in 0 ..< x.len:
    if mask[c] == cellFluid:
      s += x[c]
      inc n
  if n == 0: return
  let m = s / T(n)
  for c in 0 ..< x.len:
    if mask[c] == cellFluid: x[c] -= m

proc cgSolve*[T: SomeFloat](g: GridDims; mask: openArray[uint8]; rhs: openArray[T]; x: var openArray[T];
                            tol: T; maxIter: int; s: var CgScratch[T]): CgResult[T] =
  ## Conjugate gradient for A x = rhs on fluid cells, warm-started from x. rhs is used as given
  ## except that, without a Dirichlet cell, its fluid mean is removed internally (pure Neumann).
  ## Converges when ||r|| <= tol * ||b||. Allocates nothing.
  let n = g.cellCount
  let singular = not g.hasDirichlet(mask)
  for c in 0 ..< n:
    if mask[c] != cellFluid: x[c] = T(0)
  when defined(cgReferenceKernels):
    applyPoisson(g, mask, x, s.q)
  else:
    if maxIter > 0 and s.stencilValid:
      preparePoissonStencil(g, mask, s)
      discard applyPoissonPrepared[T, false](g, mask, x, s.q, s)
    else:
      # Preserve the lazy-cache behavior required by existing Slice 71 tests.
      applyPoisson(g, mask, x, s.q)
  let initialStencilPrepared = not defined(cgReferenceKernels) and maxIter > 0 and s.stencilValid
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
  for c in 0 ..< n:
    if mask[c] == cellFluid:
      let b = rhs[c] - bMean
      bn += b * b
  bn = sqrt(bn)
  var rr = dotFluid(mask, s.r, s.r)
  if bn == T(0) or sqrt(rr) <= tol * bn:
    return CgResult[T](iterations: 0, relResidual: (if bn == T(0): T(0) else: sqrt(rr) / bn))
  for c in 0 ..< n: s.d[c] = s.r[c]
  var it = 0
  when not defined(cgReferenceKernels):
    if maxIter > 0 and not initialStencilPrepared:
      preparePoissonStencil(g, mask, s)
  while it < maxIter:
    var dq = T(0)
    when defined(cgReferenceKernels):
      applyPoisson(g, mask, s.d, s.q)
      dq = dotFluid(mask, s.d, s.q)
    else:
      dq = applyPoissonPrepared[T, true](g, mask, s.d, s.q, s)
    if dq <= T(0): break
    let a = rr / dq
    var rr2 = T(0)
    when defined(cgReferenceKernels):
      for c in 0 ..< n:
        if mask[c] == cellFluid:
          x[c] += a * s.d[c]
          s.r[c] -= a * s.q[c]
      if singular: removeFluidMean(mask, s.r)
      rr2 = dotFluid(mask, s.r, s.r)
    else:
      if not singular:
        var acc = T(0)
        for c in 0 ..< n:
          if mask[c] == cellFluid:
            x[c] += a * s.d[c]
            let nv = s.r[c] - a * s.q[c]
            s.r[c] = nv
            acc += nv * nv
        rr2 = acc
      else:
        for c in 0 ..< n:
          if mask[c] == cellFluid:
            x[c] += a * s.d[c]
            s.r[c] -= a * s.q[c]
        removeFluidMean(mask, s.r)
        rr2 = dotFluid(mask, s.r, s.r)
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

type
  NoExtraOp* = object
    ## Operator hook that adds nothing; `cgSolveOp(..., NoExtraOp)` reproduces `cgSolve` bitwise.

proc applyExtra*[T: SomeFloat](op: var NoExtraOp; x: openArray[T]; y: var openArray[T]) {.inline.} =
  discard

proc cgSolveOp*[T: SomeFloat; Op](g: GridDims; mask: openArray[uint8]; rhs: openArray[T]; x: var openArray[T];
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
  when defined(cgReferenceKernels):
    applyPoisson(g, mask, x, s.q)
  else:
    if maxIter > 0 and s.stencilValid:
      preparePoissonStencil(g, mask, s)
      discard applyPoissonPrepared[T, false](g, mask, x, s.q, s)
    else:
      # Preserve the lazy-cache behavior required by existing Slice 71 tests.
      applyPoisson(g, mask, x, s.q)
  let initialStencilPrepared = not defined(cgReferenceKernels) and maxIter > 0 and s.stencilValid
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
  for c in 0 ..< n:
    if mask[c] == cellFluid:
      let b = rhs[c] - bMean
      bn += b * b
  bn = sqrt(bn)
  var rr = dotFluid(mask, s.r, s.r)
  if bn == T(0) or sqrt(rr) <= tol * bn:
    return CgResult[T](iterations: 0, relResidual: (if bn == T(0): T(0) else: sqrt(rr) / bn))
  for c in 0 ..< n: s.d[c] = s.r[c]
  var it = 0
  when not defined(cgReferenceKernels):
    if maxIter > 0 and not initialStencilPrepared:
      preparePoissonStencil(g, mask, s)
  while it < maxIter:
    var dq = T(0)
    when defined(cgReferenceKernels):
      applyPoisson(g, mask, s.d, s.q)
      applyExtra(op, s.d, s.q)
      dq = dotFluid(mask, s.d, s.q)
    else:
      when Op is NoExtraOp:
        dq = applyPoissonPrepared[T, true](g, mask, s.d, s.q, s)
      else:
        discard applyPoissonPrepared[T, false](g, mask, s.d, s.q, s)
        applyExtra(op, s.d, s.q)
        dq = dotFluid(mask, s.d, s.q)
    if dq <= T(0): break
    let a = rr / dq
    var rr2 = T(0)
    when defined(cgReferenceKernels):
      for c in 0 ..< n:
        if mask[c] == cellFluid:
          x[c] += a * s.d[c]
          s.r[c] -= a * s.q[c]
      if singular: removeFluidMean(mask, s.r)
      rr2 = dotFluid(mask, s.r, s.r)
    else:
      if not singular:
        var acc = T(0)
        for c in 0 ..< n:
          if mask[c] == cellFluid:
            x[c] += a * s.d[c]
            let nv = s.r[c] - a * s.q[c]
            s.r[c] = nv
            acc += nv * nv
        rr2 = acc
      else:
        for c in 0 ..< n:
          if mask[c] == cellFluid:
            x[c] += a * s.d[c]
            s.r[c] -= a * s.q[c]
        removeFluidMean(mask, s.r)
        rr2 = dotFluid(mask, s.r, s.r)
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

proc divergenceMac*[T: SomeFloat](g: GridDims; h: T; u, v, w: openArray[T]; divOut: var openArray[T]) =
  ## Cell-centred divergence of the face velocity field.
  let ih = T(1) / h
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        divOut[g.cellIndex(i, j, k)] =
          (u[g.uIndex(i + 1, j, k)] - u[g.uIndex(i, j, k)] +
           v[g.vIndex(i, j + 1, k)] - v[g.vIndex(i, j, k)] +
           w[g.wIndex(i, j, k + 1)] - w[g.wIndex(i, j, k)]) * ih

func maxAbsDivergence*[T: SomeFloat](g: GridDims; mask: openArray[uint8]; h: T; u, v, w: openArray[T]): T =
  ## max |div u| over fluid cells.
  let ih = T(1) / h
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        if mask[g.cellIndex(i, j, k)] != cellFluid: continue
        let d = (u[g.uIndex(i + 1, j, k)] - u[g.uIndex(i, j, k)] +
                 v[g.vIndex(i, j + 1, k)] - v[g.vIndex(i, j, k)] +
                 w[g.wIndex(i, j, k + 1)] - w[g.wIndex(i, j, k)]) * ih
        result = max(result, abs(d))

func facePressureDiff[T: SomeFloat](g: GridDims; mask: openArray[uint8]; p: openArray[T];
                                     i, j, k, axis: int; ok: var bool): T {.inline.} =
  ## p(upper) - p(lower) across the face whose upper cell is (i,j,k) along axis.
  ## ok = false when the face touches a solid (velocity is prescribed there) or no fluid.
  let n = g.dims3[axis]
  let c = [i, j, k]
  if c[axis] >= n:
    var lc = c
    lc[axis] = n - 1
    if g.periodic[axis]:
      ok = false        # aliased face handled by its periodic twin
      return T(0)
    let li = g.cellIndex(lc[0], lc[1], lc[2])
    ok = g.openSide[2 * axis + 1] and mask[li] == cellFluid
    return (if ok: -p[li] else: T(0))
  var lower = 0
  let kl = g.neighborKind(mask, i, j, k, axis, -1, lower)
  let upper = g.cellIndex(i, j, k)
  let ku = mask[upper]
  if kl == cellSolid or ku == cellSolid or (kl != cellFluid and ku != cellFluid):
    ok = false
    return T(0)
  ok = true
  let pu = (if ku == cellFluid: p[upper] else: T(0))
  let pl = (if kl == cellFluid and lower >= 0: p[lower] else: T(0))
  pu - pl

proc subtractGradientMac*[T: SomeFloat](g: GridDims; mask: openArray[uint8]; h, scale: T; p: openArray[T];
                                        u, v, w: var openArray[T]) =
  ## u -= scale * grad(p) on every face between two non-solid cells with at least one fluid cell.
  ## Faces touching a solid keep their (prescribed) value. Periodic twin faces are kept equal.
  let f = scale / h
  var ok = false
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 .. g.nx:
        let dp = facePressureDiff(g, mask, p, i, j, k, 0, ok)
        if ok: u[g.uIndex(i, j, k)] -= f * dp
      if g.periodic[0]: u[g.uIndex(g.nx, j, k)] = u[g.uIndex(0, j, k)]
  for k in 0 ..< g.nz:
    for j in 0 .. g.ny:
      for i in 0 ..< g.nx:
        let dp = facePressureDiff(g, mask, p, i, j, k, 1, ok)
        if ok: v[g.vIndex(i, j, k)] -= f * dp
    if g.periodic[1]:
      for i in 0 ..< g.nx: v[g.vIndex(i, g.ny, k)] = v[g.vIndex(i, 0, k)]
  for k in 0 .. g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        let dp = facePressureDiff(g, mask, p, i, j, k, 2, ok)
        if ok: w[g.wIndex(i, j, k)] -= f * dp
  if g.periodic[2]:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx: w[g.wIndex(i, j, g.nz)] = w[g.wIndex(i, j, 0)]

proc projectMac*[T: SomeFloat](g: GridDims; mask: openArray[uint8]; h, dt: T; u, v, w: var openArray[T];
                               p: var openArray[T]; rhsScratch: var openArray[T]; tol: T; maxIter: int;
                               s: var CgScratch[T]): CgResult[T] =
  ## Pressure projection: solve A p = -h^2 div(u) / dt (p warm-started), then u -= dt grad p.
  divergenceMac(g, h, u, v, w, rhsScratch)
  let f = -h * h / dt
  for c in 0 ..< g.cellCount:
    rhsScratch[c] = (if mask[c] == cellFluid: f * rhsScratch[c] else: T(0))
  result = cgSolve(g, mask, rhsScratch, p, tol, maxIter, s)
  subtractGradientMac(g, mask, h, dt, p, u, v, w)

# ---------------------------------------------------------------- v1.2.0: inhomogeneous Dirichlet values

iterator ghostFaces(g: GridDims; mask: openArray[uint8]): tuple[axis, face, liquid: int; lowerIsLiquid: bool] =
  ## Every unique face whose two sides are fluid and open, in increasing cell index and axis order.
  ## The face index uses the same canonical side as subtractGradientMac.
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        let c = g.cellIndex(i, j, k)
        for axis in 0 .. 2:
          var lower = -1
          let kl = g.neighborKind(mask, i, j, k, axis, -1, lower)
          let ku = mask[c]
          var fi = 0
          case axis
          of 0: fi = g.uIndex(i, j, k)
          of 1: fi = g.vIndex(i, j, k)
          else: fi = g.wIndex(i, j, k)
          if kl == cellFluid and ku == cellOpen:
            yield (axis, fi, lower, true)
          elif kl == cellOpen and ku == cellFluid:
            yield (axis, fi, c, false)
          if ku == cellFluid and not g.periodic[axis] and g.openSide[2 * axis + 1]:
            let q = [i, j, k]
            if q[axis] == g.dims3[axis] - 1:
              var hi = 0
              case axis
              of 0: hi = g.uIndex(i + 1, j, k)
              of 1: hi = g.vIndex(i, j + 1, k)
              else: hi = g.wIndex(i, j, k + 1)
              yield (axis, hi, c, true)

proc addGhostPressureRhs*[T: SomeFloat](g: GridDims; mask: openArray[uint8];
    gx, gy, gz: openArray[T]; rhs: var openArray[T]) =
  ## Adds the prescribed Dirichlet pressure on every fluid-open face to that fluid cell's right-hand
  ## side. gx, gy, gz use the staggered layout of u, v, w. Allocates nothing.
  for (axis, fi, liquid, _) in ghostFaces(g, mask):
    let pg = (case axis
      of 0: gx[fi]
      of 1: gy[fi]
      else: gz[fi])
    if pg != T(0): rhs[liquid] += pg

proc subtractGradientMacGhost*[T: SomeFloat](g: GridDims; mask: openArray[uint8];
    h, scale: T; p: openArray[T]; gx, gy, gz: openArray[T];
    u, v, w: var openArray[T]) =
  ## subtractGradientMac followed by the inhomogeneous Dirichlet correction. A zero ghost field
  ## reproduces subtractGradientMac exactly. Allocates nothing.
  subtractGradientMac(g, mask, h, scale, p, u, v, w)
  let f = scale / h
  for (axis, fi, _, lowerIsLiquid) in ghostFaces(g, mask):
    var pg = T(0)
    case axis
    of 0: pg = gx[fi]
    of 1: pg = gy[fi]
    else: pg = gz[fi]
    if pg == T(0): continue
    case axis
    of 0:
      if lowerIsLiquid: u[fi] -= f * pg else: u[fi] += f * pg
    of 1:
      if lowerIsLiquid: v[fi] -= f * pg else: v[fi] += f * pg
    else:
      if lowerIsLiquid: w[fi] -= f * pg else: w[fi] += f * pg
  if g.periodic[0]:
    for k in 0 ..< g.nz:
      for j in 0 ..< g.ny: u[g.uIndex(g.nx, j, k)] = u[g.uIndex(0, j, k)]
  if g.periodic[1]:
    for k in 0 ..< g.nz:
      for i in 0 ..< g.nx: v[g.vIndex(i, g.ny, k)] = v[g.vIndex(i, 0, k)]
  if g.periodic[2]:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx: w[g.wIndex(i, j, g.nz)] = w[g.wIndex(i, j, 0)]

func finite64(x: float64): bool {.inline.} = x == x and x != Inf and x != NegInf

proc maxAbsDivergenceChecked*[T: SomeFloat](g: GridDims; mask: openArray[uint8];
    h: T; u, v, w: openArray[T]): float64 =
  ## Maximum absolute divergence over fluid cells, accumulated in float64. Returns infinity when
  ## any velocity on a fluid cell is not finite. Allocates nothing.
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        if mask[g.cellIndex(i, j, k)] != cellFluid: continue
        let vals = [float64(u[g.uIndex(i + 1, j, k)]), float64(u[g.uIndex(i, j, k)]),
                    float64(v[g.vIndex(i, j + 1, k)]), float64(v[g.vIndex(i, j, k)]),
                    float64(w[g.wIndex(i, j, k + 1)]), float64(w[g.wIndex(i, j, k)])]
        for x in vals:
          if not finite64(x): return Inf
        let d = ((vals[0] - vals[1]) + (vals[2] - vals[3]) + (vals[4] - vals[5])) / float64(h)
        if not finite64(d): return Inf
        result = max(result, abs(d))

proc trueResidualOp*[T: SomeFloat; Op](g: GridDims; mask: openArray[uint8];
    rhs, x: openArray[T]; scratch: var openArray[T]; op: var Op): float64 =
  ## Recomputed ||rhs - (A + E) x|| / ||rhs|| in float64 accumulation. For a pure Neumann system the
  ## fluid mean of rhs is removed as in cgSolveOp. Returns the absolute numerator when rhs is zero
  ## and infinity for non-finite values. Allocates nothing.
  mixin applyExtra, constantNullSpace
  let n = g.cellCount
  var singular = not g.hasDirichlet(mask)
  when compiles(constantNullSpace(op)):
    if singular and not constantNullSpace(op): singular = false
  applyPoisson(g, mask, x, scratch)
  applyExtra(op, x, scratch)
  var bMean = 0.0
  if singular:
    var cnt = 0
    for c in 0 ..< n:
      if mask[c] == cellFluid:
        bMean += float64(rhs[c])
        inc cnt
    if cnt > 0: bMean /= float64(cnt)
  var rr = 0.0
  var bb = 0.0
  for c in 0 ..< n:
    if mask[c] != cellFluid: continue
    let b = float64(rhs[c]) - bMean
    let r = b - float64(scratch[c])
    if not finite64(r) or not finite64(b) or not finite64(float64(x[c])): return Inf
    rr += r * r
    bb += b * b
  if not finite64(rr) or not finite64(bb): return Inf
  if bb == 0.0: sqrt(rr) else: sqrt(rr) / sqrt(bb)
