## Conservative unsplit volume-of-fluid transport on a 3-D staggered (MAC) grid.
##
## Cells: (k*ny + j)*nx + i.
##   u: (nx+1)*ny*nz,   index (k*ny + j)*(nx+1) + i
##   v: nx*(ny+1)*nz,   index (k*(ny+1) + j)*nx + i
##   w: nx*ny*(nz+1),   index (k*ny + j)*nx + i
## Each face lies between cell i-1 and cell i along its axis. On a periodic axis the last face
## aliases the first; the first is used. solid: 0 free, 1 static solid, 2 movable solid.
## The signed ledger (m^3) holds volume exchanged with movable solids and round-off deficits:
## h^3 * sum(C) + ledger is conserved. Invalid input changes nothing; on a runtime failure the
## caller owns rollback. Nothing allocates after initVofScratch3D.

import std/math

type
  VofGrid3D* = object
    nx*, ny*, nz*: int
    periodic*: array[3, bool]
  VofScheme* = enum
    vsDonorCell, vsCompressive
  VofSweptMode* = enum
    vsmScaled,          ## 1.0.x behaviour: delta = v_in*dt/h*C for both signs
    vsmCapacityInflow   ## leading (v_in > 0) inflow unscaled, capacity overflow redistributed; trailing drain v_in*dt/h*C
  VofStatus* = enum
    vsOk, vsInvalidInput, vsNoCapacity, vsBoundsError
  VofSweptFace*[T: SomeFloat] = object
    cell*: int32
    inwardVelocity*: T       ## positive: solid moves into this cell
  VofReport* = object
    status*: VofStatus
    redistributed*: float64  ## m^3
  VofScratch3D*[T: SomeFloat] = object
    dims: array[3, int]
    flux: array[3, seq[T]]
    outgoing, net: seq[T]
    queue, mark: seq[int32]
    stamp: int32

func finiteV[T: SomeFloat](x: T): bool {.inline.} =
  x == x and x != T(Inf) and x != T(NegInf)

func dimsV(g: VofGrid3D): array[3, int] {.inline.} = [g.nx, g.ny, g.nz]
func coordsV(g: VofGrid3D; c: int): array[3, int] {.inline.} =
  [c mod g.nx, (c div g.nx) mod g.ny, c div (g.nx * g.ny)]

func neighborV(g: VofGrid3D; c, axis, dir: int): int {.inline.} =
  ## Strided neighbour; -1 outside a closed side.
  let i = c mod g.nx
  let j = (c div g.nx) mod g.ny
  let k = c div (g.nx * g.ny)
  let q = (case axis
    of 0: i
    of 1: j
    else: k)
  let n = (case axis
    of 0: g.nx
    of 1: g.ny
    else: g.nz)
  let stride = (case axis
    of 0: 1
    of 1: g.nx
    else: g.nx * g.ny)
  let t = q + dir
  if t < 0:
    if g.periodic[axis]: return c + (n - 1) * stride
    return -1
  if t >= n:
    if g.periodic[axis]: return c - (n - 1) * stride
    return -1
  c + dir * stride

iterator uniqueFaces(g: VofGrid3D): tuple[axis, face, lo, hi: int] =
  for c in 0 ..< g.nx * g.ny * g.nz:
    let i = c mod g.nx
    let j = (c div g.nx) mod g.ny
    let k = c div (g.nx * g.ny)
    let lo = g.neighborV(c, 0, -1)
    if lo >= 0: yield (0, (k * g.ny + j) * (g.nx + 1) + i, lo, c)
    let lo1 = g.neighborV(c, 1, -1)
    if lo1 >= 0: yield (1, (k * (g.ny + 1) + j) * g.nx + i, lo1, c)
    let lo2 = g.neighborV(c, 2, -1)
    if lo2 >= 0: yield (2, (k * g.ny + j) * g.nx + i, lo2, c)

func validGridV(g: VofGrid3D): bool =
  if g.nx < 1 or g.ny < 1 or g.nz < 1: return false
  # Cell indices are stored as int32.
  let nx = int64(g.nx)
  let ny = int64(g.ny)
  let nz = int64(g.nz)
  if nx > int64(high(int32)) or ny > int64(high(int32)) or nz > int64(high(int32)): return false
  if nx * ny > int64(high(int32)): return false
  nx * ny * nz <= int64(high(int32))

proc initVofScratch3D*[T: SomeFloat](g: VofGrid3D): VofScratch3D[T] =
  ## Allocates all scratch storage for a grid. Raises ValueError for invalid dimensions.
  if not g.validGridV:
    raise newException(ValueError, "initVofScratch3D: invalid grid dimensions")
  let n = g.nx * g.ny * g.nz
  result.dims = g.dimsV
  result.flux = [newSeq[T]((g.nx + 1) * g.ny * g.nz),
                 newSeq[T](g.nx * (g.ny + 1) * g.nz),
                 newSeq[T](g.nx * g.ny * (g.nz + 1))]
  result.outgoing = newSeq[T](n)
  result.net = newSeq[T](n)
  result.queue = newSeq[int32](n)
  result.mark = newSeq[int32](n)

proc placeVof3D*[T: SomeFloat](g: VofGrid3D; solid: openArray[uint8];
    C: var openArray[T]; start: int; amount: T; s: var VofScratch3D[T]): T =
  ## Places a non-negative amount (cell-fraction units) by breadth-first search from start,
  ## filling free cells to capacity. Traverses movable solids, never static solids.
  ## Returns the unplaced amount. Invalid input returns amount unchanged.
  result = amount
  if not g.validGridV or s.dims != g.dimsV: return
  let n = g.nx * g.ny * g.nz
  if solid.len != n or C.len != n or start < 0 or start >= n: return
  if not finiteV(amount) or amount <= T(0): return
  if s.stamp == high(int32):
    for x in s.mark.mitems: x = 0
    s.stamp = 0
  inc s.stamp
  var head = 0
  var tail = 1
  s.queue[0] = int32(start)
  s.mark[start] = s.stamp
  while head < tail and result > T(0):
    let c = int(s.queue[head])
    inc head
    if solid[c] == 0 and C[c] < T(1):
      let put = min(result, T(1) - C[c])
      C[c] += put
      if C[c] > T(1): C[c] = T(1)
      result -= put
      if result < T(0): result = T(0)
    # The starting cell may itself be a newly created static solid; it still seeds the search.
    if solid[c] == 1 and head != 1: continue
    for dir in 0 ..< 6:
      let q = g.neighborV(c, dir div 2, (if dir mod 2 == 0: -1 else: 1))
      if q >= 0 and s.mark[q] != s.stamp and solid[q] != 1:
        s.mark[q] = s.stamp
        s.queue[tail] = int32(q)
        inc tail

proc transportVof3D*[T: SomeFloat](g: VofGrid3D; h, dt: T;
    u, v, w: openArray[T]; solid: openArray[uint8]; C: var openArray[T];
    ledger: var float64; swept: openArray[VofSweptFace[T]];
    scheme: VofScheme; s: var VofScratch3D[T]; sweptMode = vsmScaled): VofReport =
  ## Advances fractions by dt with donor-cell or compressive fluxes, then exchanges swept volume
  ## with movable solids and repairs bounds conservatively. Returns a status instead of raising.
  if not g.validGridV or s.dims != g.dimsV:
    return VofReport(status: vsInvalidInput)
  let n = g.nx * g.ny * g.nz
  if C.len != n or solid.len != n or u.len != (g.nx + 1) * g.ny * g.nz or
     v.len != g.nx * (g.ny + 1) * g.nz or w.len != g.nx * g.ny * (g.nz + 1):
    return VofReport(status: vsInvalidInput)
  if not finiteV(h) or not finiteV(dt) or h <= T(0) or dt < T(0) or not finiteV(ledger):
    return VofReport(status: vsInvalidInput)
  let cellVol = float64(h) * float64(h) * float64(h)
  if not finiteV(cellVol) or cellVol <= 0.0:
    return VofReport(status: vsInvalidInput)
  for c in 0 ..< n:
    if solid[c] > 2 or not finiteV(C[c]) or C[c] < T(0) or C[c] > T(1):
      return VofReport(status: vsInvalidInput)
    if solid[c] != 0 and C[c] != T(0):
      return VofReport(status: vsInvalidInput)
  for x in u:
    if not finiteV(x): return VofReport(status: vsInvalidInput)
  for x in v:
    if not finiteV(x): return VofReport(status: vsInvalidInput)
  for x in w:
    if not finiteV(x): return VofReport(status: vsInvalidInput)
  for sw in swept:
    if sw.cell < 0 or int(sw.cell) >= n or not finiteV(sw.inwardVelocity):
      return VofReport(status: vsInvalidInput)
    if solid[int(sw.cell)] != 0:
      return VofReport(status: vsInvalidInput)

  for c in 0 ..< n:
    s.outgoing[c] = T(0)
    s.net[c] = T(0)
  for (a, fi, lo, hi) in g.uniqueFaces:
    s.flux[a][fi] = T(0)
    if solid[lo] != 0 or solid[hi] != 0: continue
    var vel = T(0)
    case a
    of 0: vel = u[fi]
    of 1: vel = v[fi]
    else: vel = w[fi]
    if vel == T(0): continue
    let donor = (if vel > T(0): lo else: hi)
    let dir = (if vel > T(0): T(1) else: T(-1))
    let lam = abs(vel) * dt / h
    let cd = C[donor]
    var amount = lam * cd
    if scheme == vsCompressive and cd > T(0) and cd < T(1) and lam <= T(1):
      var grad: array[3, T]
      for b in 0 .. 2:
        let minus = g.neighborV(donor, b, -1)
        let plus = g.neighborV(donor, b, 1)
        let vm = (if minus >= 0 and solid[minus] == 0: C[minus] else: cd)
        let vp = (if plus >= 0 and solid[plus] == 0: C[plus] else: cd)
        grad[b] = vp - vm
      var dom = 0
      for b in 1 .. 2:
        if abs(grad[b]) > abs(grad[dom]): dom = b
      let forward = dir * grad[a]
      if dom == a and abs(forward) > T(0.1):
        if forward > T(0): amount = min(cd, lam)
        else: amount = max(T(0), cd - (T(1) - lam))
    if not finiteV(amount):
      # Fluxes beyond float range cannot be represented; nothing in C has changed yet.
      return VofReport(status: vsInvalidInput)
    s.flux[a][fi] = dir * amount
    s.outgoing[donor] += amount
    if not finiteV(s.outgoing[donor]):
      return VofReport(status: vsInvalidInput)

  for (a, fi, lo, hi) in g.uniqueFaces:
    var fl = s.flux[a][fi]
    if fl == T(0): continue
    let donor = (if fl > T(0): lo else: hi)
    if s.outgoing[donor] > C[donor] and s.outgoing[donor] > T(0):
      fl = fl * (C[donor] / s.outgoing[donor])
    s.net[lo] -= fl
    s.net[hi] += fl
  for c in 0 ..< n:
    if solid[c] == 0: C[c] += s.net[c]

  for sw in swept:
    let c = int(sw.cell)
    let before = C[c]
    var delta = (if sweptMode == vsmCapacityInflow and sw.inwardVelocity > T(0): sw.inwardVelocity * dt / h
                 else: sw.inwardVelocity * dt / h * before)
    if not finiteV(delta):
      return VofReport(status: vsBoundsError)
    if delta < -before: delta = -before
    C[c] = before + delta
    ledger -= (float64(C[c]) - float64(before)) * cellVol

  let eps = (when T is float32: T(2e-6) elif T is float64: T(1e-13) else: T(1e-13))
  for c in 0 ..< n:
    if C[c] > T(1):
      let excess = C[c] - T(1)
      C[c] = T(1)
      let rem = placeVof3D(g, solid, C, c, excess, s)
      result.redistributed += float64(excess - rem) * cellVol
      if rem > T(0) and rem <= eps:
        # Round-off excess in a completely filled domain remains in the signed ledger.
        ledger += float64(rem) * cellVol
      elif rem > T(0):
        result.status = vsNoCapacity
        return
    elif C[c] < T(0):
      if C[c] >= -eps:
        ledger += float64(C[c]) * cellVol
        C[c] = T(0)
      else:
        result.status = vsBoundsError
        return
