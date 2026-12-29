## Cycle 277 probe library: multi-step 3D free-surface VOF liquid on the existing MAC widgets.
## Standalone research code; z is up. rho_f = 1.
import std/[math, strformat]
import cycle278_poisson_accum64 as p64
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib
import cg/universal_rigid_face_coupling_nim/src/rigid_face_coupling_lib
import cg/universal_union_find_nim/src/union_find_lib

type
  GhostMode* = enum
    gmZero, gmOwn, gmAverage, gmLocal, gmGibou, gmHybrid, gmAdaptive

  Op*[T] = object
    bc*: ptr BodyCoupling[T]
    scale*: T
    extraDiag*: seq[T]
    sealedLabel*: seq[int32]
    sealedCount*: seq[int]

  Sim*[T: SomeFloat] = ref object
    d*: GridDims
    n*: array[3, int]
    h*, g*: T
    C*, C2*, p*, rhs*, surf*, dv*: seq[T]
    mask*, solid*, prevSolid*: seq[uint8]
    u*, old*, hat*, ghost*, flux*, theta*: array[3, seq[T]]
    valid*: array[3, seq[uint8]]
    sc*: CgScratch[T]
    uf*: UnionFind
    op*: Op[T]
    mode*: GhostMode
    compressive*, macc*, advect*: bool
    threshold*: T
    t*: float64
    steps*, iters*, lastIters*, maxIters*, sealed*: int
    excessVol*: float64
    bodyOn*, kinematic*, fixedBody*: bool
    bx*, bz*, bw*, bh*: T      ## body centre and full size; body spans all y
    bv*: array[6, T]
    ratio*: T
    bc*: BodyCoupling[T]
    bodyCorr*: int             ## 0 none, 1 hydrostatic face extrapolation
    displace*: int             ## displacement strategy
    wallHits*: int
    queue*, mark*: seq[int]
    stamp*: int
    cfl*: T
    lastResidual*: T
    ledger*: T
    predictor*: int
    projDiv*: float64
    redistributed*: float64
    liquidImpulse*: array[3, T]

proc applyExtra*[T: SomeFloat](op: var Op[T]; x: openArray[T]; y: var openArray[T]) =
  if op.bc != nil:
    applyLowRank(op.bc[], x, op.scale, y)
  if op.extraDiag.len > 0:
    for c in 0 ..< x.len:
      if op.extraDiag[c] != 0: y[c] += op.extraDiag[c] * x[c]
  if op.sealedCount.len > 0:
    for s in 0 ..< op.sealedCount.len:
      var sum = T(0)
      for c in 0 ..< x.len:
        if op.sealedLabel[c] == int32(s): sum += x[c]
      let m = sum / T(op.sealedCount[s])
      for c in 0 ..< x.len:
        if op.sealedLabel[c] == int32(s): y[c] += m

func ci*[T](s: Sim[T]; i, j, k: int): int {.inline.} = (k * s.n[1] + j) * s.n[0] + i
func co*[T](s: Sim[T]; c: int): array[3, int] {.inline.} =
  [c mod s.n[0], (c div s.n[0]) mod s.n[1], c div (s.n[0] * s.n[1])]

func fiq[T](s: Sim[T]; q: array[3, int]; a: int): int {.inline.} =
  case a
  of 0: (q[2] * s.n[1] + q[1]) * (s.n[0] + 1) + q[0]
  of 1: (q[2] * (s.n[1] + 1) + q[1]) * s.n[0] + q[0]
  else: (q[2] * s.n[1] + q[1]) * s.n[0] + q[0]

func lf*[T](s: Sim[T]; c, a: int): int {.inline.} = s.fiq(s.co(c), a)
func uf2*[T](s: Sim[T]; c, a: int): int {.inline.} =
  var q = s.co(c)
  q[a] += 1
  if s.d.periodic[a] and q[a] == s.n[a]: q[a] = 0
  s.fiq(q, a)

func nb*[T](s: Sim[T]; c, a, dir: int): int {.inline.} =
  var q = s.co(c)
  q[a] += dir
  if q[a] < 0 or q[a] >= s.n[a]:
    if s.d.periodic[a]: q[a] = (q[a] + s.n[a]) mod s.n[a]
    else: return -1
  s.ci(q[0], q[1], q[2])

func sync*[T](s: Sim[T]; a: int) =
  ## Copy periodic alias from the first face to the last face.
  if not s.d.periodic[a]: return
  for c in 0 ..< s.C.len:
    var q = s.co(c)
    if q[a] == 0:
      let f0 = s.fiq(q, a)
      q[a] = s.n[a]
      s.u[a][s.fiq(q, a)] = s.u[a][f0]

proc newSim*[T: SomeFloat](nx, ny, nz: int; h: float64; px = false; py = true): Sim[T] =
  var d = GridDims(nx: nx, ny: ny, nz: nz)
  d.periodic = [px, py and ny > 1, false]
  let n = nx * ny * nz
  result = Sim[T](d: d, n: [nx, ny, nz], h: T(h), g: T(9.81),
    C: newSeq[T](n), C2: newSeq[T](n), p: newSeq[T](n), rhs: newSeq[T](n),
    surf: newSeq[T](n), dv: newSeq[T](n), mask: newSeq[uint8](n),
    solid: newSeq[uint8](n), prevSolid: newSeq[uint8](n),
    sc: initCgScratch[T](d), uf: initUnionFind(n), mode: gmAdaptive,
    compressive: true, advect: true, threshold: T(1e-4), cfl: T(0.4),
    mark: newSeq[int](n), queue: newSeq[int](n))
  for a, cnt in [d.uCount, d.vCount, d.wCount]:
    result.u[a] = newSeq[T](cnt)
    result.old[a] = newSeq[T](cnt)
    result.hat[a] = newSeq[T](cnt)
    result.ghost[a] = newSeq[T](cnt)
    result.flux[a] = newSeq[T](cnt)
    result.theta[a] = newSeq[T](cnt)
    result.valid[a] = newSeq[uint8](cnt)

proc fillHeight*[T](s: Sim[T]; eta: seq[float64]) =
  for k in 0 ..< s.n[2]:
    for j in 0 ..< s.n[1]:
      for i in 0 ..< s.n[0]:
        let c = s.ci(i, j, k)
        if s.solid[c] == 0:
          s.C[c] = T(clamp((eta[j * s.n[0] + i] - float64(k) * float64(s.h)) / float64(s.h), 0.0, 1.0))

proc depth*[T](s: Sim[T]; i: int; j = 0): float64 =
  for k in 0 ..< s.n[2]: result += float64(s.C[s.ci(i,j,k)]) * float64(s.h)

proc volume*[T](s: Sim[T]): float64 =
  for c in s.C: result += float64(c)
  result *= float64(s.h) * float64(s.h) * float64(s.h)

proc totalVolume*[T](s: Sim[T]): float64 =
  s.volume() + float64(s.ledger) * float64(s.h)^3

proc classify*[T](s: Sim[T]) =
  for c in 0 ..< s.C.len:
    s.mask[c] = (if s.solid[c] != 0: cellSolid elif s.C[c] > s.threshold: cellFluid else: cellOpen)
  # contiguous vertical runs
  for j in 0 ..< s.n[1]:
    for i in 0 ..< s.n[0]:
      var k = 0
      while k < s.n[2]:
        let c = s.ci(i,j,k)
        if s.mask[c] != cellFluid:
          inc k
          continue
        var e = k
        while e + 1 < s.n[2] and s.mask[s.ci(i,j,e+1)] == cellFluid: inc e
        let top = s.ci(i,j,e)
        var surface = (T(e) + s.C[top]) * s.h
        # include a sub-threshold film directly above the run only if present
        let up = s.nb(top, 2, 1)
        if up >= 0 and s.mask[up] == cellOpen and s.C[top] >= T(0.999):
          surface += s.C[up] * s.h
        for q in k .. e: s.surf[s.ci(i,j,q)] = surface
        k = e + 1

iterator faces*[T](s: Sim[T]): tuple[a, f, lo, hi: int] =
  ## Every unique internal face with its lower and upper cell.
  for c in 0 ..< s.C.len:
    for a in 0 .. 2:
      let lo = s.nb(c, a, -1)
      if lo >= 0:
        yield (a, s.lf(c, a), lo, c)

proc placeVolume*[T](s: Sim[T]; start: int; amount: T): T =
  ## Breadth-first placement into non-solid cells with free capacity. Returns unplaced amount.
  result = amount
  inc s.stamp
  var head = 0
  var tail = 0
  s.queue[tail] = start; inc tail
  s.mark[start] = s.stamp
  while head < tail and result > T(0):
    let c = s.queue[head]; inc head
    if s.solid[c] == 0 and s.C[c] < T(1):
      let put = min(result, T(1) - s.C[c])
      s.C[c] += put
      result -= put
      if result < T(0): result = T(0)
    for dir in 0 ..< 6:
      let a = dir div 2
      let sgn = (if dir mod 2 == 0: -1 else: 1)
      let q = s.nb(c, a, sgn)
      if q >= 0 and s.mark[q] != s.stamp and s.solid[q] == 0:
        s.mark[q] = s.stamp
        s.queue[tail] = q; inc tail
        if s.solid[q] == 0 and s.C[q] < T(1):
          # enqueue all; stop condition below avoids scanning the whole domain when possible
          discard

proc placeAroundBody*[T](s: Sim[T]; start: int; amount: T): T =
  ## Like placeVolume but also crosses the moving body, so liquid can leave a cavity on its far side.
  result = amount
  inc s.stamp
  var head = 0
  var tail = 0
  s.queue[tail] = start; inc tail
  s.mark[start] = s.stamp
  while head < tail and result > T(0):
    let c = s.queue[head]; inc head
    if s.solid[c] == 0 and s.C[c] < T(1):
      let put = min(result, T(1) - s.C[c])
      s.C[c] += put
      result -= put
      if result < T(0): result = T(0)
    for dir in 0 ..< 6:
      let q = s.nb(c, dir div 2, (if dir mod 2 == 0: -1 else: 1))
      if q >= 0 and s.mark[q] != s.stamp and s.solid[q] != 1:
        s.mark[q] = s.stamp
        s.queue[tail] = q; inc tail

proc transport*[T](s: Sim[T]; dt: T) =
  ## Unsplit conservative face fluxes. Positive flux goes from lower to upper cell.
  var outgoing = newSeq[T](s.C.len)
  for a in 0 .. 2:
    for f in 0 ..< s.flux[a].len: s.flux[a][f] = T(0)
  for (a, f, lo, hi) in s.faces:
    if s.solid[lo] != 0 or s.solid[hi] != 0: continue
    let vel = s.u[a][f]
    if vel == T(0): continue
    let donor = (if vel > 0: lo else: hi)
    let recv = (if vel > 0: hi else: lo)
    let dir = (if vel > 0: 1 else: -1)
    let lam = abs(vel) * dt / s.h
    let cd = s.C[donor]
    var amount = lam * cd
    if s.compressive and cd > T(0) and cd < T(1):
      var grad: array[3, T]
      for b in 0 .. 2:
        var minus = s.nb(donor, b, -1)
        var plus = s.nb(donor, b, 1)
        let vm = (if minus >= 0 and s.solid[minus] == 0: s.C[minus] else: cd)
        let vp = (if plus >= 0 and s.solid[plus] == 0: s.C[plus] else: cd)
        grad[b] = vp - vm
      var dom = 0
      for b in 1 .. 2:
        if abs(grad[b]) > abs(grad[dom]): dom = b
      let forward = T(dir) * (s.C[recv] - cd) * T(0) + T(dir) * grad[a]
      if dom == a and abs(forward) > T(0.1) and lam <= T(1):
        if forward > 0: amount = min(cd, lam)
        else: amount = max(T(0), cd - (T(1) - lam))
    elif s.compressive and lam > T(1):
      amount = lam * cd
    s.flux[a][f] = T(dir) * amount
    outgoing[donor] += amount
  for (a, f, lo, hi) in s.faces:
    let fl = s.flux[a][f]
    if fl == 0: continue
    let donor = (if fl > 0: lo else: hi)
    if outgoing[donor] > s.C[donor] and outgoing[donor] > 0:
      s.flux[a][f] = fl * (max(T(0), s.C[donor]) / outgoing[donor])
  for c in 0 ..< s.C.len: s.C2[c] = T(0)
  for (a, f, lo, hi) in s.faces:
    let fl = s.flux[a][f]
    if fl != 0:
      s.C2[lo] -= fl
      s.C2[hi] += fl
  for c in 0 ..< s.C.len:
    if s.solid[c] == 0: s.C[c] += s.C2[c]
  if s.bodyOn and s.displace == 3 and not s.fixedBody:
    # Account for the volume swept by moving body faces. The opposite amount is
    # held in a body ledger and exchanged back when the raster changes.
    for cf in s.bc.faces:
      let c = int(cf.cell)
      let a = int(cf.axis)
      let entering = -T(cf.sign) * faceVelocity(cf, s.bv) * dt / s.h
      let cc = clamp(s.C[c], T(0), T(1))
      var delta = entering * cc
      if delta < -cc: delta = -cc
      s.C[c] += delta
      s.ledger -= delta
  let eps = (when T is float32: T(2e-6) else: T(1e-13))
  for c in 0 ..< s.C.len:
    if s.C[c] < T(0):
      if s.C[c] >= -eps:
        # transfer the tiny deficit from a neighbour with liquid, preserving volume
        var need = -s.C[c]
        s.C[c] = T(0)
        var done = false
        for dir in 0 ..< 6:
          let q = s.nb(c, dir div 2, (if dir mod 2 == 0: -1 else: 1))
          if q >= 0 and s.solid[q] == 0 and s.C[q] >= need:
            s.C[q] -= need
            done = true
            break
        if not done: s.C[c] = -need
    elif s.C[c] > T(1):
      let ex = s.C[c] - T(1)
      s.C[c] = T(1)
      s.excessVol += float64(ex)
      let rem = s.placeAroundBody(c, ex)
      if rem > eps:
        raise newException(ValueError, "transport: excess liquid cannot be placed")
      if rem > T(0):
        s.C[c] += rem

proc components*[T](s: Sim[T]): int =
  ## Count sealed liquid components using union-find reset in place.
  for c in 0 ..< s.C.len:
    s.uf.parent[c] = int32(c)
    s.uf.rank[c] = 0
  for (a, f, lo, hi) in s.faces:
    if s.mask[lo] == cellFluid and s.mask[hi] == cellFluid:
      discard s.uf.unite(int32(lo), int32(hi))
  var hasAir = newSeq[bool](s.C.len)
  var roots = newSeq[bool](s.C.len)
  for c in 0 ..< s.C.len:
    if s.mask[c] != cellFluid: continue
    let r = int(s.uf.find(int32(c)))
    roots[r] = true
    for dir in 0 ..< 6:
      let q = s.nb(c, dir div 2, (if dir mod 2 == 0: -1 else: 1))
      if q >= 0 and s.mask[q] == cellOpen: hasAir[r] = true
  s.op.sealedCount.setLen(0)
  var labels = newSeq[int32](s.C.len)
  var any = false
  for c in 0 ..< s.C.len: labels[c] = -1
  var rootLabel = newSeq[int32](s.C.len)
  for c in 0 ..< s.C.len:
    if s.mask[c] == cellFluid:
      let r = int(s.uf.find(int32(c)))
      if not hasAir[r]:
        if not any or true: discard
  # second pass with explicit tracking
  var assigned = newSeq[bool](s.C.len)
  for c in 0 ..< s.C.len:
    if s.mask[c] != cellFluid: continue
    let r = int(s.uf.find(int32(c)))
    if not hasAir[r]:
      if not assigned[r]:
        assigned[r] = true
        rootLabel[r] = int32(s.op.sealedCount.len)
        s.op.sealedCount.add(0)
      labels[c] = rootLabel[r]
      inc s.op.sealedCount[int(labels[c])]
  discard any
  discard roots
  result = s.op.sealedCount.len
  s.op.sealedLabel = labels
  s.sealed = result

proc setGhosts*[T](s: Sim[T]) =
  if s.mode == gmGibou:
    s.op.extraDiag = newSeq[T](s.C.len)
  else:
    s.op.extraDiag.setLen(0)
  for a in 0 .. 2:
    for f in 0 ..< s.ghost[a].len:
      s.ghost[a][f] = T(0)
      s.theta[a][f] = T(1)
  for (a, f, lo, hi) in s.faces:
    let ml = s.mask[lo]
    let mh = s.mask[hi]
    if not ((ml == cellFluid and mh == cellOpen) or (ml == cellOpen and mh == cellFluid)): continue
    let l = (if ml == cellFluid: lo else: hi)
    let air = (if ml == cellFluid: hi else: lo)
    let zl = (T(s.co(l)[2]) + T(0.5)) * s.h
    let za = (T(s.co(air)[2]) + T(0.5)) * s.h
    case s.mode
    of gmZero:
      s.ghost[a][f] = T(0)
    of gmOwn:
      s.ghost[a][f] = s.g * (s.surf[l] - za)
    of gmAverage:
      var surface = s.surf[l]
      if a != 2:
        # average with the free surface of the adjacent air column, if that column has liquid beneath
        var k = s.co(air)[2] - 1
        let q = s.co(air)
        while k >= 0:
          let c = s.ci(q[0], q[1], k)
          if s.mask[c] == cellFluid:
            surface = T(0.5) * (surface + s.surf[c])
            break
          if s.mask[c] == cellSolid: break
          dec k
      s.ghost[a][f] = s.g * (surface - za)
    of gmLocal:
      if a == 2:
        s.ghost[a][f] = s.g * (s.surf[l] - za)
      else:
        # local interface: pressure at the liquid cell is hydrostatic relative to its own surface,
        # but the lateral air value tapers to zero above that surface.
        let localSurface = min(s.surf[l], zl + T(0.5) * s.h)
        s.ghost[a][f] = s.g * (localSurface - za)
    of gmHybrid:
      if a == 2 and l == lo:
        s.ghost[a][f] = s.g * (s.surf[l] - za)
      else:
        s.ghost[a][f] = T(0)
    of gmAdaptive:
      s.ghost[a][f] = T(0)
      if a == 2 and l == lo:
        s.ghost[a][f] = s.g * (s.surf[l] - za)
      elif a != 2:
        # Mildly sloping free surface: neighbouring column has a nearby surface elevation.
        var below = s.nb(air, 2, -1)
        var distance = 1
        while below >= 0 and distance <= 2:
          if s.mask[below] == cellFluid:
            if abs(s.surf[l] - s.surf[below]) <= T(1.5) * s.h:
              s.ghost[a][f] = s.g * (s.surf[l] - za)
            break
          if s.mask[below] == cellSolid: break
          below = s.nb(below, 2, -1)
          inc distance
    of gmGibou:
      var th: T
      if a == 2 and l == lo:
        th = (s.surf[l] - zl) / s.h
      elif a == 2 and l == hi:
        # underside of a liquid run
        th = T(0.5)
      else:
        let denom = s.C[l] - s.C[air]
        th = (if denom > T(0): (s.C[l] - T(0.5)) / denom else: T(0.5))
      th = clamp(th, T(0.1), T(1))
      s.theta[a][f] = th
      s.op.extraDiag[l] += T(1) / th - T(1)

proc buildBody*[T](s: Sim[T]) =
  s.bc.clearFaces()
  if not s.bodyOn: return
  s.bc.area = s.h * s.h
  for c in 0 ..< s.C.len:
    if s.mask[c] != cellFluid: continue
    for dir in 0 ..< 6:
      let a = dir div 2
      let sgn = (if dir mod 2 == 0: -1 else: 1)
      let q = s.nb(c, a, sgn)
      if q >= 0 and s.solid[q] == 2:
        let p = s.co(c)
        var r = [(T(p[0]) + T(0.5))*s.h - s.bx, T(0), (T(p[2]) + T(0.5))*s.h - s.bz]
        r[a] += T(0.5) * T(sgn) * s.h
        s.bc.addFace(c, a, sgn, r)
  let mass = s.ratio * s.bw * s.bh * T(s.n[1]) * s.h
  let inv = (if s.kinematic or s.fixedBody: T(0) else: T(1) / mass)
  s.bc.invMass = inv
  s.bc.invInertiaWorld = default(array[9, T])

func bodyFace*[T](s: Sim[T]; cf: CouplingFace[T]): int =
  let c = int(cf.cell)
  let a = int(cf.axis)
  if cf.sign > 0: s.uf2(c, a) else: s.lf(c, a)


type
  DiagState* = object
    strategy*: string
    retries*, warmRetries*, coldRetries*, failed*, spikes*, solved*: int
    maxTrue*, maxReported*, maxDivRatio*: float64

var diag*: DiagState
var previousDt*: float64

proc trueResidual*[T](s: Sim[T]; x: seq[T]): tuple[l2, maxAbs: float64; cell: int] =
  ## Poisson residual evaluated in float64 (dam and lake probes have no rigid bodies).
  var rr, bb = 0.0
  result.cell = -1
  for c in 0 ..< x.len:
    if s.mask[c] != cellFluid: continue
    var ax = 0.0
    for dir in 0 ..< 6:
      let q = s.nb(c, dir div 2, (if dir mod 2 == 0: -1 else: 1))
      if q < 0 or s.mask[q] == cellSolid: continue
      ax += float64(x[c])
      if s.mask[q] == cellFluid: ax -= float64(x[q])
    let r = float64(s.rhs[c]) - ax
    rr += r*r
    bb += float64(s.rhs[c])*float64(s.rhs[c])
    if abs(r) > result.maxAbs or r != r:
      result.maxAbs = (if r != r: Inf else: abs(r))
      result.cell = c
  result.l2 = (if bb > 0: sqrt(rr/bb) else: sqrt(rr))

proc trialDivergence*[T](s: Sim[T]; dt: T; x: seq[T]): tuple[maxAbs: float64; cell: int] =
  var u = s.u
  subtractGradientMac(s.d, s.mask, s.h, dt, x, u[0], u[1], u[2])
  for (a, f, lo, hi) in s.faces:
    if s.mask[lo] == cellFluid and s.mask[hi] == cellOpen:
      u[a][f] -= dt / s.h * s.ghost[a][f]
    elif s.mask[hi] == cellFluid and s.mask[lo] == cellOpen:
      u[a][f] += dt / s.h * s.ghost[a][f]
  for c in 0 ..< s.C.len:
    if s.mask[c] != cellFluid: continue
    var dv = 0.0
    for a in 0 .. 2:
      dv += float64(u[a][s.uf2(c,a)]) - float64(u[a][s.lf(c,a)])
    dv = abs(dv / float64(s.h))
    if dv != dv or dv == Inf: return (Inf, c)
    if dv > result.maxAbs: result = (dv, c)

proc promoted*[T](s: Sim[T]): tuple[x: seq[T], res: CgResult[float64]] =
  var x = newSeq[float64](s.p.len)
  var b = newSeq[float64](s.p.len)
  for c in 0 ..< x.len: b[c] = float64(s.rhs[c])
  var sc = initCgScratch[float64](s.d)
  var op = NoExtraOp()
  let r = cgSolveOp(s.d, s.mask, b, x, 1e-10, 3000, sc, op)
  result.x = newSeq[T](x.len)
  for c in 0 ..< x.len: result.x[c] = T(x[c])
  result.res = r

proc acc64*[T](s: Sim[T]; x: var seq[T]; tol: T): CgResult[T] =
  p64.cgSolveOp64(s.d, s.mask, s.rhs, x, tol, 3000, s.sc, s.op)

proc divergenceLimit*(T: typedesc[SomeFloat]): float64 =
  (when T is float32: 1e-2 else: 1e-5)

proc report*[T](s: Sim[T]; dt: T; name: string; x: seq[T]; r: CgResult[T]) =
  let tr = s.trueResidual(x)
  let dv = s.trialDivergence(dt, x)
  var pmax = 0.0
  for v in x: pmax = max(pmax, abs(float64(v)))
  echo &"  {name}: iters={r.iterations} reported={float64(r.relResidual):.4e} trueL2={tr.l2:.4e} maxTrue={tr.maxAbs:.4e} div={dv.maxAbs:.4e} worstCell={dv.cell} pmax={pmax:.4e}"

proc solveDiagnostic*[T](s: Sim[T]; dt, tol: T): CgResult[T] =
  inc diag.solved
  let warm = s.p
  if diag.strategy == "prevent" or diag.strategy == "preventboth":
    if previousDt > 0 and (float64(dt) / previousDt < 0.5 or float64(dt) / previousDt > 2.0):
      for c in 0 ..< s.p.len: s.p[c] = T(0)
    # Merge tiny measurement remainders into the preceding step is not possible here.
  previousDt = float64(dt)
  if diag.strategy == "cold":
    for c in 0 ..< s.p.len: s.p[c] = T(0)
  if diag.strategy == "acc64":
    result = s.acc64(s.p, tol)
  else:
    result = cgSolveOp(s.d, s.mask, s.rhs, s.p, tol, 3000, s.sc, s.op)
  if diag.strategy == "trace":
    for which in 0..1:
      var mx = 0.0
      var mc = -1
      for c in 0 ..< s.p.len:
        let val = (if which == 0: abs(float64(warm[c])) else: abs(float64(s.p[c])))
        if val > mx: mx=val; mc=c
      if mx > 100 and mc >= 0:
        var neigh = ""
        for dir in 0..<6:
          let q=s.nb(mc,dir div 2,(if dir mod 2 == 0: -1 else: 1))
          neigh.add " " & (if q<0: "wall" else: $s.mask[q])
        echo &"trace step={s.steps+1} which={which} dt={float64(dt):.6e} cell={s.co(mc)} p={float64((if which==0: warm[mc] else: s.p[mc])):.5e} rhs={float64(s.rhs[mc]):.5e} C={float64(s.C[mc]):.5f} mask={s.mask[mc]} neighbors={neigh} div={s.trialDivergence(dt,s.p).maxAbs:.4e}"
  let tr = s.trueResidual(s.p)
  let dv = s.trialDivergence(dt, s.p)
  if tr.l2 > diag.maxTrue: diag.maxTrue = tr.l2
  let lim = divergenceLimit(T)
  if dv.maxAbs / lim > diag.maxDivRatio: diag.maxDivRatio = dv.maxAbs / lim
  let bad = not (dv.maxAbs <= lim)
  if bad or dv.maxAbs > 1.0:
    inc diag.spikes
  if diag.strategy == "diagnose" and (bad or s.steps == 0):
    let utr = s.trueResidual(warm)
    echo &"diagnostic T={$T} step={s.steps+1} t={s.t:.5f} dt={float64(dt):.5f} sealed={s.sealed} warmTrueL2={utr.l2:.4e}"
    s.report(dt, "original", s.p, result)
    var neighbors = ""
    if dv.cell >= 0:
      let c = dv.cell
      for dir in 0 ..< 6:
        let q = s.nb(c, dir div 2, (if dir mod 2 == 0: -1 else: 1))
        neighbors.add &" {dir}:" & (if q < 0: "wall" else: $s.mask[q])
      echo &"  worst cell index coords={s.co(c)} C={float64(s.C[c]):.6f} rhs={float64(s.rhs[c]):.6e} warmP={float64(warm[c]):.6e} p={float64(s.p[c]):.6e} neighbors(-x,+x,-y,+y,-z,+z){neighbors}"
      # Count large local errors and enclosed or weakly connected liquid.
      var large = 0
      for c2 in 0 ..< s.C.len:
        discard
    var x = s.p
    var r = cgSolveOp(s.d, s.mask, s.rhs, x, tol, 3000, s.sc, s.op)
    s.report(dt, "warm restart", x, r)
    for c in 0 ..< x.len: x[c] = warm[c]
    r = s.acc64(x, tol)
    s.report(dt, "f64 accumulation warm", x, r)
    for c in 0 ..< x.len: x[c] = T(0)
    r = cgSolveOp(s.d, s.mask, s.rhs, x, tol, 3000, s.sc, s.op)
    s.report(dt, "cold restart", x, r)
    for c in 0 ..< x.len: x[c] = T(0)
    r = s.acc64(x, tol)
    s.report(dt, "f64 accumulation cold", x, r)
    let pr = s.promoted()
    s.report(dt, "promoted f64 solve", pr.x, CgResult[T](iterations: pr.res.iterations, relResidual: T(pr.res.relResidual)))
  if (diag.strategy == "retry" or diag.strategy == "preventboth") and bad:
    inc diag.retries
    inc diag.warmRetries
    var r = cgSolveOp(s.d, s.mask, s.rhs, s.p, tol, 3000, s.sc, s.op)
    result.iterations += r.iterations
    result.relResidual = r.relResidual
    var d2 = s.trialDivergence(dt, s.p).maxAbs
    echo &"retry T={$T} step={s.steps+1} initialDiv={dv.maxAbs:.4e} reported={float64(result.relResidual):.4e} trueL2={tr.l2:.4e} warmRetryDiv={d2:.4e}"
    if not (d2 <= lim):
      inc diag.coldRetries
      for c in 0 ..< s.p.len: s.p[c] = T(0)
      r = cgSolveOp(s.d, s.mask, s.rhs, s.p, tol, 3000, s.sc, s.op)
      result.iterations += r.iterations
      result.relResidual = r.relResidual
      d2 = s.trialDivergence(dt, s.p).maxAbs
      echo &"  coldRetryDiv={d2:.4e}"
    if not (d2 <= lim):
      inc diag.failed
      let pr = s.promoted()
      s.p = pr.x
      result.iterations += pr.res.iterations
      result.relResidual = T(pr.res.relResidual)
      d2 = s.trialDivergence(dt, s.p).maxAbs
      echo &"  promotedDiv={d2:.4e}"
      if not (d2 <= lim):
        raise newException(ValueError, "pressure projection failed")


proc project*[T](s: Sim[T]; dt: T; gravity = true) =
  s.classify()
  s.buildBody()
  var active = 0
  for m in s.mask:
    if m == cellFluid: inc active
  if active == 0:
    for c in 0 ..< s.p.len: s.p[c] = T(0)
    s.lastIters = 0
    return
  if gravity:
    for (a, f, lo, hi) in s.faces:
      if a == 2 and (s.mask[lo] == cellFluid or s.mask[hi] == cellFluid) and
         s.mask[lo] != cellSolid and s.mask[hi] != cellSolid:
        s.u[a][f] -= s.g * dt
  for cf in s.bc.faces:
    s.u[int(cf.axis)][s.bodyFace(cf)] = faceVelocity(cf, s.bv)
  for k in 0 ..< s.n[2]:
    for j in 0 ..< s.n[1]:
      if not s.d.periodic[0]:
        s.u[0][s.d.uIndex(0,j,k)] = T(0)
        s.u[0][s.d.uIndex(s.n[0],j,k)] = T(0)
  for a in 0 .. 2: s.sync(a)
  divergenceMac(s.d, s.h, s.u[0], s.u[1], s.u[2], s.dv)
  for c in 0 ..< s.C.len:
    s.rhs[c] = (if s.mask[c] == cellFluid: -s.h*s.h/dt*s.dv[c] else: T(0))
  s.setGhosts()
  for (a, f, lo, hi) in s.faces:
    if s.mask[lo] == cellFluid and s.mask[hi] == cellOpen:
      s.rhs[lo] += s.ghost[a][f]
    elif s.mask[hi] == cellFluid and s.mask[lo] == cellOpen:
      s.rhs[hi] += s.ghost[a][f]

  var corr = T(0) # additional vertical body acceleration from face-pressure correction
  if s.bodyOn and s.bodyCorr >= 1 and gravity and not s.kinematic and not s.fixedBody:
    var force = T(0)
    for cf in s.bc.faces:
      if cf.axis == 2:
        # hydrostatic extrapolation from liquid centre to the body face
        let dp = -s.g * (T(0.5) * T(cf.sign) * s.h)
        force += dp * s.bc.area * T(cf.sign)
    if s.bodyCorr == 2 and s.bc.faces.len > 0:
      # Replace voxel buoyancy by analytic buoyancy estimated from adjacent free columns.
      var level = T(0)
      var count = 0
      for dir in [-1, 1]:
        var i = int(floor(s.bx / s.h))
        while i >= 0 and i < s.n[0]:
          let ix = (T(i) + T(0.5)) * s.h
          if abs(ix - s.bx) >= T(0.5)*s.bw + s.h:
            var top = T(0)
            for k in 0 ..< s.n[2]:
              let c = s.ci(i, 0, k)
              if s.mask[c] == cellFluid: top = s.surf[c]
            level += top
            inc count
            break
          i += dir
      if count > 0:
        level /= T(count)
        let analytic = clamp((level - (s.bz - T(0.5)*s.bh)) / s.bh, T(0), T(1)) * s.bw*s.bh*T(s.n[1])*s.h
        var voxel = T(0)
        for c in 0 ..< s.C.len:
          if s.solid[c] == 2:
            let k = s.co(c)[2]
            voxel += clamp((level - T(k)*s.h)/s.h, T(0), T(1)) * s.h*s.h*s.h
        force += s.g * (analytic - voxel)
    corr = force * s.bc.invMass
    let dv = corr * dt
    var extra = newSeq[T](s.C.len)
    var uu: array[6, T]
    uu[2] = dv
    s.bc.scatterJT(uu, T(1), extra)
    for c in 0 ..< s.C.len:
      s.rhs[c] -= extra[c] / (s.h * dt)

  let nsealed = s.components()
  let dirichlet = s.d.hasDirichlet(s.mask)
  if nsealed > 0:
    for c in 0 ..< s.C.len: discard
    # Preserve compatibility is not required by the penalty; subtract each sealed mean.
    for q in 0 ..< nsealed:
      var sum = T(0)
      for c in 0 ..< s.C.len:
        if s.op.sealedLabel[c] == int32(q): sum += s.rhs[c]
      let m = sum / T(s.op.sealedCount[q])
      for c in 0 ..< s.C.len:
        if s.op.sealedLabel[c] == int32(q): s.rhs[c] -= m
    if not dirichlet:
      # whole domain sealed: use the widget's existing pure Neumann handling
      s.op.sealedCount.setLen(0)

  s.op.bc = (if s.bodyOn and s.bc.faces.len > 0: addr s.bc else: nil)
  s.op.scale = T(1) / s.h
  let tol = (when T is float32: T(1e-5) else: T(1e-10))
  let res = s.solveDiagnostic(dt, tol)
  s.op.bc = nil
  s.lastIters = res.iterations
  s.lastResidual = res.relResidual
  s.iters += res.iterations
  s.maxIters = max(s.maxIters, res.iterations)
  subtractGradientMac(s.d, s.mask, s.h, dt, s.p, s.u[0], s.u[1], s.u[2])
  for (a, f, lo, hi) in s.faces:
    if (s.mask[lo] == cellFluid and s.mask[hi] == cellOpen) or
       (s.mask[hi] == cellFluid and s.mask[lo] == cellOpen):
      if s.mode == gmGibou:
        let pl = (if s.mask[lo] == cellFluid: s.p[lo] else: T(0))
        let ph = (if s.mask[hi] == cellFluid: s.p[hi] else: T(0))
        # replace the existing unweighted gradient by the weighted one
        s.u[a][f] -= dt / s.h * (ph - pl) * (T(1) / s.theta[a][f] - T(1))
      else:
        let gp = s.ghost[a][f]
        if s.mask[lo] == cellFluid: s.u[a][f] -= dt / s.h * gp
        else: s.u[a][f] += dt / s.h * gp
  if s.bodyOn and not s.kinematic and not s.fixedBody:
    let jp = s.bc.gatherWrench(s.p)
    s.bv[0] += dt * s.bc.invMass * jp[0]
    s.bv[1] += dt * s.bc.invMass * jp[1]
    s.bv[2] += dt * (s.bc.invMass * jp[2] + corr)
  for cf in s.bc.faces:
    s.u[int(cf.axis)][s.bodyFace(cf)] = faceVelocity(cf, s.bv)
  for a in 0 .. 2: s.sync(a)
  let dd = float64(maxAbsDivergence(s.d, s.mask, s.h, s.u[0], s.u[1], s.u[2]))
  if dd == dd:
    s.projDiv = max(s.projDiv, dd)
  else:
    s.projDiv = Inf

proc faceNeighbors[T](s: Sim[T]; a, f: int): array[6, int] =
  ## Faces of the same component adjacent in the grid.
  result = [-1,-1,-1,-1,-1,-1]
  var q: array[3,int]
  case a
  of 0: q = [f mod (s.n[0]+1), (f div (s.n[0]+1)) mod s.n[1], f div ((s.n[0]+1)*s.n[1])]
  of 1: q = [f mod s.n[0], (f div s.n[0]) mod (s.n[1]+1), f div (s.n[0]*(s.n[1]+1))]
  else: q = [f mod s.n[0], (f div s.n[0]) mod s.n[1], f div (s.n[0]*s.n[1])]
  for dir in 0 ..< 6:
    let b = dir div 2
    var r = q
    r[b] += (if dir mod 2 == 0: -1 else: 1)
    if s.d.periodic[b]:
      if b == a:
        if r[b] < 0: r[b] = s.n[b] - 1
        elif r[b] >= s.n[b]: r[b] = 0
      else:
        r[b] = (r[b] + s.n[b]) mod s.n[b]
    let count = s.n[b] + (if b == a: 1 else: 0)
    if r[b] >= 0 and r[b] < count:
      result[dir] = s.fiq(r, a)

proc extrapolate*[T](s: Sim[T]; layers = 3) =
  for a in 0 .. 2:
    var q = newSeq[int](s.u[a].len)
    var dist = newSeq[int](s.u[a].len)
    var head, tail: int
    for f in 0 ..< s.u[a].len:
      dist[f] = -1
    for (aa, f, lo, hi) in s.faces:
      if aa != a: continue
      if s.mask[lo] == cellFluid or s.mask[hi] == cellFluid:
        if s.solid[lo] != 1 and s.solid[hi] != 1:
          dist[f] = 0
          q[tail] = f; inc tail
    while head < tail:
      let f = q[head]; inc head
      if dist[f] >= layers: continue
      # process one layer at a time: use averaging over previously known faces when reaching this face
      let ns = s.faceNeighbors(a, f)
      for r in ns:
        if r >= 0 and dist[r] == -1:
          # skip outer boundary faces
          dist[r] = dist[f] + 1
          q[tail] = r; inc tail
    # compute values layer by layer
    for idx in 0 ..< tail:
      let f = q[idx]
      if dist[f] <= 0: continue
      var sum = T(0)
      var cnt = 0
      for r in s.faceNeighbors(a, f):
        if r >= 0 and dist[r] == dist[f] - 1:
          sum += s.u[a][r]; inc cnt
      if cnt > 0: s.u[a][f] = sum / T(cnt)
    for f in 0 ..< s.u[a].len:
      if dist[f] == -1: s.u[a][f] = T(0)
  # enforce closed walls
  for c in 0 ..< s.C.len:
    let q = s.co(c)
    for a in 0 .. 2:
      if not s.d.periodic[a]:
        if q[a] == 0: s.u[a][s.lf(c,a)] = T(0)
        if q[a] == s.n[a]-1: s.u[a][s.uf2(c,a)] = T(0)
      let lo = s.nb(c,a,-1)
      if lo >= 0 and (s.solid[c] == 1 or s.solid[lo] == 1):
        s.u[a][s.lf(c,a)] = T(0)
  for a in 0 .. 2: s.sync(a)
  # periodic y with ny=1 should remain zero
  if s.n[1] == 1:
    for f in 0 ..< s.u[1].len: s.u[1][f] = T(0)

proc sampleComp*[T](s: Sim[T]; arr: openArray[T]; a: int; x: array[3,T]): T =
  ## x in grid units (cell centres at integer + 1/2).
  var base: array[3,int]
  var fr: array[3,T]
  var size: array[3,int]
  for b in 0 .. 2:
    let p = x[b] - (if b == a: T(0) else: T(0.5))
    size[b] = s.n[b] + (if b == a: 1 else: 0)
    let fl = floor(p)
    base[b] = int(fl)
    fr[b] = p - fl
  result = T(0)
  for corner in 0 ..< 8:
    var q: array[3,int]
    var w = T(1)
    for b in 0 .. 2:
      let bit = (corner shr b) and 1
      w *= (if bit == 1: fr[b] else: T(1) - fr[b])
      var v = base[b] + bit
      if s.d.periodic[b]:
        v = ((v mod s.n[b]) + s.n[b]) mod s.n[b]
      else:
        v = clamp(v, 0, size[b]-1)
      q[b] = v
    if w != T(0):
      result += w * arr[s.fiq(q,a)]

proc sampleVel*[T](s: Sim[T]; x: array[3,T]): array[3,T] =
  for a in 0 .. 2:
    result[a] = s.sampleComp(s.old[a], a, x)

proc advectVel*[T](s: Sim[T]; dt: T) =
  for a in 0 .. 2:
    for f in 0 ..< s.u[a].len: s.old[a][f] = s.u[a][f]
  let scale = dt / s.h
  for a in 0 .. 2:
    if a == 1 and s.n[1] == 1: continue
    var size = s.n
    size[a] += 1
    for k in 0 ..< size[2]:
      for j in 0 ..< size[1]:
        for i in 0 ..< size[0]:
          let q = [i,j,k]
          let f = s.fiq(q,a)
          var x = [T(i)+T(0.5), T(j)+T(0.5), T(k)+T(0.5)]
          x[a] -= T(0.5)
          let v0 = s.sampleVel(x)
          var xm: array[3,T]
          for b in 0 .. 2: xm[b] = x[b] - T(0.5)*scale*v0[b]
          let vm = s.sampleVel(xm)
          var xb: array[3,T]
          for b in 0 .. 2: xb[b] = x[b] - scale*vm[b]
          s.hat[a][f] = s.sampleComp(s.old[a], a, xb)
  for a in 0 .. 2:
    if a == 1 and s.n[1] == 1: continue
    if not s.macc:
      swap(s.u[a], s.hat[a])
    else:
      var size = s.n
      size[a] += 1
      for k in 0 ..< size[2]:
        for j in 0 ..< size[1]:
          for i in 0 ..< size[0]:
            let q = [i,j,k]
            let f = s.fiq(q,a)
            var x = [T(i)+T(0.5), T(j)+T(0.5), T(k)+T(0.5)]
            x[a] -= T(0.5)
            let v0 = s.sampleVel(x)
            var xf: array[3,T]
            for b in 0 .. 2: xf[b] = x[b] + scale*v0[b]
            let back = s.sampleComp(s.hat[a], a, xf)
            var val = s.hat[a][f] + T(0.5)*(s.old[a][f] - back)
            # limit to local neighbours of the starting point
            var mn = s.old[a][f]
            var mx = mn
            for r in s.faceNeighbors(a,f):
              if r >= 0:
                mn = min(mn, s.old[a][r]); mx = max(mx, s.old[a][r])
            val = clamp(val, mn - abs(mx-mn), mx + abs(mx-mn))
            s.u[a][f] = val
  for (a,f,lo,hi) in s.faces: discard
  for c in 0 ..< s.C.len:
    let q = s.co(c)
    for a in 0 .. 2:
      if not s.d.periodic[a]:
        if q[a] == 0: s.u[a][s.lf(c,a)] = T(0)
        if q[a] == s.n[a]-1: s.u[a][s.uf2(c,a)] = T(0)
  for a in 0 .. 2: s.sync(a)

proc maxSpeed*[T](s: Sim[T]): float64 =
  for a in 0 .. 2:
    for x in s.u[a]:
      if x != x: return Inf
      result = max(result, abs(float64(x)))

proc energy*[T](s: Sim[T]): tuple[total, ke, pe, cz: float64] =
  var ke, pe, vol = 0.0
  for k in 0 ..< s.n[2]:
    for j in 0 ..< s.n[1]:
      for i in 0 ..< s.n[0]:
        let c = s.ci(i,j,k)
        let cc = float64(s.C[c])
        if cc <= 0: continue
        var v2 = 0.0
        for a in 0 .. 2:
          let v = 0.5 * float64(s.u[a][s.lf(c,a)] + s.u[a][s.uf2(c,a)])
          v2 += v*v
        ke += 0.5 * cc * v2
        # exact centroid of a cell filled from its bottom
        pe += cc * float64(s.g) * (float64(k) + 0.5*cc) * float64(s.h)
        vol += cc
  let dv = float64(s.h)^3
  result = ((ke+pe)*dv, ke*dv, pe*dv, (if vol > 0: pe/vol/float64(s.g) else: 0.0))

proc takeLiquid*[T](s: Sim[T]; start: int; amount: T): T =
  ## Remove liquid from the free surface of the connected liquid to fill an uncovered underwater cell.
  result = amount
  inc s.stamp
  var head = 0
  var tail = 0
  s.queue[tail] = start; inc tail
  s.mark[start] = s.stamp
  # Prefer surface cells; fall back to any liquid cell if none found.
  for pass in 0 .. 1:
    if pass == 0:
      head = 0
    for idx in 0 ..< 0: discard
    if pass == 1:
      for idx in 0 ..< tail:
        if result <= T(0): break
        let c = s.queue[idx]
        if c != start and s.solid[c] == 0 and s.C[c] > T(0):
          let get = min(result, s.C[c])
          s.C[c] -= get
          result -= get
      break
    while head < tail and result > T(0):
      let c = s.queue[head]; inc head
      if c != start and s.solid[c] == 0 and s.C[c] > T(0):
        let up = s.nb(c,2,1)
        let isSurface = up < 0 or s.solid[up] != 0 or s.C[up] <= s.threshold
        if isSurface:
          let get = min(result, s.C[c])
          s.C[c] -= get
          result -= get
          if result <= T(0): break
      for dir in 0 ..< 6:
        let q = s.nb(c, dir div 2, (if dir mod 2 == 0: -1 else: 1))
        if q >= 0 and s.mark[q] != s.stamp and (s.solid[q] == 2 or (s.solid[q] == 0 and s.C[q] > s.threshold)):
          s.mark[q] = s.stamp
          s.queue[tail] = q; inc tail
  if result < T(0): result = T(0)

proc rasterBody*[T](s: Sim[T]; initialize = false) =
  if not s.bodyOn: return
  var covered, uncovered: seq[int]
  for c in 0 ..< s.C.len:
    s.prevSolid[c] = s.solid[c]
    if s.solid[c] == 1: continue
    let q = s.co(c)
    let x = (T(q[0])+T(0.5))*s.h
    let z = (T(q[2])+T(0.5))*s.h
    let inside = abs(x-s.bx) < T(0.5)*s.bw and abs(z-s.bz) < T(0.5)*s.bh
    s.solid[c] = (if inside: 2'u8 else: 0'u8)
    if s.prevSolid[c] != 2 and s.solid[c] == 2: covered.add(c)
    if s.prevSolid[c] == 2 and s.solid[c] != 2: uncovered.add(c)
  var pending = T(0)
  for c in covered:
    pending += s.C[c]
    s.C[c] = T(0)
  if initialize:
    # initial insertion: record volume change by redistributing
    discard
  s.redistributed += float64(pending) * float64(s.h)^3
  if s.displace == 3 and (covered.len > 0 or uncovered.len > 0 or s.ledger != T(0)):
    pending += s.ledger
    s.ledger = T(0)
  if s.displace != 0:
    for c in uncovered:
      s.C[c] = T(0)
      # Estimate local water level from horizontal neighbours outside the body.
      let q = s.co(c)
      var level = -Inf
      var found = false
      for dir in [-1, 1]:
        var i = q[0] + dir
        while i >= 0 and i < s.n[0] and s.solid[s.ci(i,q[1],0)] == 2:
          i += dir
        # Columns can be partly covered vertically; search for a column outside the body.
        i = q[0] + dir
        var col = -1
        while i >= 0 and i < s.n[0]:
          if s.solid[s.ci(i,q[1],q[2])] == 0:
            var anyBody = false
            for k in 0 ..< s.n[2]:
              if s.solid[s.ci(i,q[1],k)] == 2: anyBody = true
            if not anyBody:
              col = i
              break
          i += dir
        if col >= 0:
          var top = 0.0
          for k in 0 ..< s.n[2]:
            let cc = s.ci(col,q[1],k)
            if s.C[cc] > s.threshold:
              top = (float64(k) + float64(s.C[cc])) * float64(s.h)
          if not found or top > level:
            # use maximum; bodies themselves are excluded
            level = top
          found = true
      if found:
        let target = T(clamp((level - float64(q[2])*float64(s.h))/float64(s.h), 0.0, 1.0))
        if target > T(0):
          let give = min(max(pending, T(0)), target)
          s.C[c] += give
          pending -= give
          if s.displace >= 2 and target - s.C[c] > T(0):
            let need = target - s.C[c]
            let rem = s.takeLiquid(c, need)
            s.C[c] += need - rem
  if pending > T(0):
    # place displaced liquid starting beside the body, crossing only the body itself
    var start = -1
    if covered.len > 0: start = covered[0]
    elif uncovered.len > 0: start = uncovered[0]
    if start < 0 and s.displace == 3:
      for c in 0 ..< s.C.len:
        if s.solid[c] == 0 and s.C[c] > s.threshold:
          start = c
          break
    if start >= 0:
      let rem = s.placeAroundBody(start, pending)
      if rem > T(1e-4):
        raise newException(ValueError, "body displacement: no capacity")
  elif pending < T(0) and s.displace == 3:
    var need = -pending
    # Take compensating liquid from surface cells, scanning from the top downward.
    for k in countdown(s.n[2]-1, 0):
      for j in 0 ..< s.n[1]:
        for i in 0 ..< s.n[0]:
          if need <= T(0): break
          let c = s.ci(i,j,k)
          if s.solid[c] == 0 and s.C[c] > T(0):
            let up = s.nb(c,2,1)
            if up < 0 or s.C[up] <= s.threshold or s.solid[up] != 0:
              let get = min(need, s.C[c])
              s.C[c] -= get
              need -= get
    if need > T(0): s.ledger = -need

proc contain*[T](s: Sim[T]) =
  if not s.bodyOn: return
  for a in [0,2]:
    let lo = (if a == 0: s.bx else: s.bz)
    let half = T(0.5) * (if a == 0: s.bw else: s.bh)
    let upper = T(s.n[a]) * s.h
    var p = lo
    var hit = false
    if p - half < T(0):
      p = half
      if s.bv[a] < 0: s.bv[a] = T(0)
      hit = true
    elif p + half > upper:
      p = upper - half
      if s.bv[a] > 0: s.bv[a] = T(0)
      hit = true
    if hit: inc s.wallHits
    if a == 0: s.bx = p else: s.bz = p

proc step*[T](s: Sim[T]; dt: T) =
  if s.bodyOn and not s.fixedBody:
    if not s.kinematic:
      s.bv[2] -= s.g * dt
    var predicted = T(0)
    if not s.kinematic and s.predictor != 0:
      var level = T(0)
      level = T(0.5) * T(s.depth(0) + s.depth(s.n[0]-1))
      # outside columns; left and right ends are used only as reference for flat-pool tests
      var frac = clamp((level - (s.bz - T(0.5)*s.bh)) / s.bh, T(0), T(1))
      if s.predictor == 1:
        # legacy Slice 68 predictor treats every voxel of the body as submerged
        frac = T(1)
      let q = frac / s.ratio
      predicted = -s.g * dt * ((T(1) - q) / (T(1) + T(0.5)*q) - T(1))
    s.bv[2] += predicted
    s.bx += s.bv[0] * dt
    s.bz += s.bv[2] * dt
    s.bv[2] -= predicted
    # the predictor sign above: gravity applied negative; acceleration -g*(1-q)/(...)
    s.contain()
    s.rasterBody()
  s.classify()
  if s.advect:
    s.extrapolate()
    s.advectVel(dt)
  s.project(dt)
  s.extrapolate()
  # keep prescribed body-face velocities out of liquid transport: transport skips solid faces
  s.transport(dt)
  s.classify()
  if s.bodyOn and not s.kinematic and not s.fixedBody:
    s.contain()
  s.t += float64(dt)
  inc s.steps

proc chooseDt*[T](s: Sim[T]; remaining: float64; maxDt = 0.01): T =
  var wave = 0.0
  for i in 0 ..< s.n[0]:
    wave = max(wave, s.depth(i))
  let speed = max(s.maxSpeed(), max(abs(float64(s.bv[0])), abs(float64(s.bv[2]))))
  let sp = max(speed, 0.5 * sqrt(float64(s.g) * wave))
  var dt = maxDt
  if sp > 1e-12: dt = min(dt, float64(s.cfl) * float64(s.h) / sp)
  dt = min(dt, remaining)
  result = T(dt)
