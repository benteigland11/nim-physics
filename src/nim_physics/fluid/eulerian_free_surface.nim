## Slice 70 — included by eulerian_grid.nim. Free-surface liquid on the Eulerian world path.

template fsOf(f: untyped): untyped = f.freeSurface

func fsFinite[T: SomeFloat](x: T): bool {.inline.} = isFiniteBits(x)
func fsFinite3[T: SomeFloat](x: Vec3[T]): bool {.inline.} = allFinite3(x.x, x.y, x.z)

func fsCo[T](f: EulerianFluid[T]; c: int): array[3, int] {.inline.} =
  [c mod f.dims.nx, (c div f.dims.nx) mod f.dims.ny, c div (f.dims.nx * f.dims.ny)]

func fsNb[T](f: EulerianFluid[T]; c, axis, dir: int): int {.inline.} =
  when defined(cgReferenceKernels):
    let i = c mod f.dims.nx
    let j = (c div f.dims.nx) mod f.dims.ny
    let k = c div (f.dims.nx * f.dims.ny)
    var q, n, stride: int
    case axis
    of 0: q = i; n = f.dims.nx; stride = 1
    of 1: q = j; n = f.dims.ny; stride = f.dims.nx
    else: q = k; n = f.dims.nz; stride = f.dims.nx * f.dims.ny
    let t = q + dir
    if t < 0:
      return (if f.dims.periodic[axis]: c + (n - 1) * stride else: -1)
    if t >= n:
      return (if f.dims.periodic[axis]: c - (n - 1) * stride else: -1)
    c + dir * stride
  else:
    let i = c mod f.dims.nx
    let j = (c div f.dims.nx) mod f.dims.ny
    let k = c div (f.dims.nx * f.dims.ny)
    mg.cellNeighborAt(f.dims, c, i, j, k, axis, dir)

func fsLowFace[T](f: EulerianFluid[T]; c, axis: int): int {.inline.} =
  ## Lower face of cell c; for a periodic seam this is the canonical first face.
  let q = f.fsCo(c)
  f.compIdx(axis, q[0], q[1], q[2])

func fsCellFromCoord[T](f: EulerianFluid[T]; q: array[3, int]): int {.inline.} =
  (q[2] * f.dims.ny + q[1]) * f.dims.nx + q[0]

func fsVol[T](f: EulerianFluid[T]): float64 {.inline.} =
  let h = float64(f.cfg.h)
  h * h * h

func fsAxis(g: array[3, float64]): int =
  if g[0] != 0.0: 0 elif g[1] != 0.0: 1 elif g[2] != 0.0: 2 else: 2

func fsUp*[T: SomeFloat](gravity: Vec3[T]): tuple[axis, dir: int] =
  ## Vertical axis and the direction of increasing elevation.
  let g = [float64(gravity.x), float64(gravity.y), float64(gravity.z)]
  let a = fsAxis(g)
  (a, (if g[a] > 0.0: -1 else: 1))

func fsHorizontal*(axis: int): tuple[a, b: int] =
  case axis
  of 0: (1, 2)
  of 1: (0, 2)
  else: (0, 1)

func fsLevelIndex[T](f: EulerianFluid[T]; c: int; axis, dir: int): int {.inline.} =
  let q = f.fsCo(c)[axis]
  if dir > 0: q else: f.n3[axis] - 1 - q

func fsColumnCell[T](f: EulerianFluid[T]; c, axis, dir, level: int): int =
  var q = f.fsCo(c)
  q[axis] = (if dir > 0: level else: f.n3[axis] - 1 - level)
  f.fsCellFromCoord(q)

func fsUnit[T](axis: int; sign = 1.0): Vec3[T] =
  case axis
  of 0: vec3(T(sign), T(0), T(0))
  of 1: vec3(T(sign) * T(0), T(sign), T(0))
  else: vec3(T(0), T(0), T(sign))

func fsSet[T](v: var Vec3[T]; axis: int; x: T) {.inline.} =
  case axis
  of 0: v.x = x
  of 1: v.y = x
  else: v.z = x

func eulerianFreeSurfaceEnabled*[T: SomeFloat](f: EulerianFluid[T]): bool =
  f.freeSurface.enabled

proc fsRequire[T](f: EulerianFluid[T]) =
  if not f.freeSurface.enabled:
    raise newException(ValueError, "Eulerian free-surface mode is not enabled")

proc fsFail[T](f: EulerianFluid[T]; field: cstring; fault = nfOutOfRange) {.noinline, noreturn.} =
  raiseNumerical(numericalDiagnostic(fault, npPostStep, nsEulerian, f.freeSurface.fluidIndex, field))

func fsConfigValid*[T: SomeFloat](cfg: FreeSurfaceConfig[T]): bool =
  isFiniteBits(cfg.cfl) and cfg.cfl > T(0) and cfg.cfl <= T(0.5) and
    isFiniteBits(cfg.activeThreshold) and cfg.activeThreshold > T(0) and cfg.activeThreshold < T(0.5) and
    cfg.extrapolationLayers >= 1 and cfg.extrapolationLayers <= 8 and
    isFiniteBits(cfg.containToleranceCells)

func freeSurfaceSupportIssue*[T: SomeFloat](f: EulerianFluid[T]; gravity: Vec3[T]; checkGravity = true): cstring =
  ## Returns the name of the first unsupported setting, or nil.
  if not fsConfigValid(f.freeSurface.config): return cstring("freeSurface.config")
  for s in 0 .. 5:
    if f.cfg.boundary[s] == ebOpen: return cstring("freeSurface.boundary")
  for x in f.userCellKind:
    if x == mg.cellOpen: return cstring("freeSurface.boundary")
  if f.cfg.nu != T(0): return cstring("freeSurface.viscosity")
  if f.cfg.vorticityEps != T(0): return cstring("freeSurface.vorticity")
  if f.cfg.buoyAlpha != T(0) or f.cfg.buoyBeta != T(0): return cstring("freeSurface.smoke")
  for c in 0 ..< f.density.len:
    if f.density[c] != T(0): return cstring("freeSurface.smoke")
  if not fsFinite3(f.cfg.origin): return cstring("freeSurface.origin")
  if not isFiniteBits(f.cfg.cflMax) or f.cfg.maxSubsteps < 1 or f.cfg.cgMaxIter < 1:
    return cstring("freeSurface.config")
  if f.twoWay.len > 0:
    let rho = f.cfg.fluidDensity
    if not isFiniteBits(rho) or rho <= T(0): return cstring("freeSurface.fluidDensity")
  if checkGravity:
    if not fsFinite3(gravity): return cstring("freeSurface.gravity")
    var count = 0
    for a in 0 .. 2:
      if vc(gravity, a) != T(0):
        inc count
        if f.dims.periodic[a]: return cstring("freeSurface.gravity")
    if count > 1: return cstring("freeSurface.gravity")
  nil

func fsStateIssue*[T: SomeFloat](f: EulerianFluid[T]; post: bool): tuple[fault: NumericalFault, field: cstring] =
  template s: untyped = f.freeSurface
  if not s.enabled: return (nfNone, nil)
  if firstBad(s.c) >= 0: return (nfNonFinite, cstring("freeSurface.c"))
  if not isFiniteBits(s.ledger): return (nfNonFinite, cstring("freeSurface.ledger"))
  if not isFiniteBits(s.initialVolume) or not isFiniteBits(s.addedVolume) or
     not isFiniteBits(s.displaced) or not isFiniteBits(s.redistributed) or hasNonFinite(s.stats):
    return (nfNonFinite, cstring("freeSurface.volume"))
  if post:
    for c in 0 ..< s.c.len:
      if s.c[c] < T(0) or s.c[c] > T(1) or (f.cellKind[c] == mg.cellSolid and s.c[c] != T(0)):
        return (nfOutOfRange, cstring("freeSurface.volume"))
  (nfNone, nil)

proc fsClassify*[T: SomeFloat](f: var EulerianFluid[T]) =
  ## Solid > active liquid > air. Preserves solids already present in the current cells.
  let thr = f.freeSurface.config.activeThreshold
  var active = 0
  for c in 0 ..< f.cellKind.len:
    let solid = f.freeSurface.solid[c] != 0 or f.cellKind[c] == mg.cellSolid
    if solid:
      f.cellKind[c] = mg.cellSolid
      if f.freeSurface.solid[c] == 0:
        f.freeSurface.solid[c] = (if f.userCellKind[c] == mg.cellSolid: 1'u8 else: 2'u8)
    elif f.freeSurface.c[c] > thr:
      f.cellKind[c] = mg.cellFluid
      inc active
    else:
      f.cellKind[c] = mg.cellOpen
  f.freeSurface.stats.activeCells = active

proc fsSurfaces*[T: SomeFloat](f: var EulerianFluid[T]; gravity: Vec3[T]) =
  ## Assigns to every active-liquid cell the surface elevation of its contiguous vertical run.
  let (axis, dir) = fsUp(gravity)
  let n = f.n3[axis]
  let h = f.cfg.h
  for c in 0 ..< f.cellKind.len: f.freeSurface.surface[c] = T(0)
  for c0 in 0 ..< f.cellKind.len:
    if f.fsLevelIndex(c0, axis, dir) != 0: continue
    var k = 0
    while k < n:
      let c = f.fsColumnCell(c0, axis, dir, k)
      if f.cellKind[c] != mg.cellFluid:
        inc k
        continue
      var e = k
      while e + 1 < n and f.cellKind[f.fsColumnCell(c0, axis, dir, e + 1)] == mg.cellFluid:
        inc e
      let top = f.fsColumnCell(c0, axis, dir, e)
      var surface = (T(e) + f.freeSurface.c[top]) * h
      if f.freeSurface.c[top] >= T(0.999) and e + 1 < n:
        let up = f.fsColumnCell(c0, axis, dir, e + 1)
        if f.cellKind[up] == mg.cellOpen:
          surface += f.freeSurface.c[up] * h
      for q in k .. e:
        f.freeSurface.surface[f.fsColumnCell(c0, axis, dir, q)] = surface
      k = e + 1

proc fsCopy[X](dst: var seq[X]; src: seq[X]) =
  if dst.len != src.len: dst.setLen(src.len)
  for i in 0 ..< src.len: dst[i] = src[i]

proc fsRefreshStats[T](f: var EulerianFluid[T]) =
  var sum = 0.0
  for x in f.freeSurface.c: sum += float64(x)
  let lv = sum * f.fsVol
  template s: untyped = f.freeSurface
  s.stats.liquidVolume = T(lv)
  s.stats.ledgerVolume = T(s.ledger)
  s.stats.totalVolume = T(lv + s.ledger)
  s.stats.initialVolume = T(s.initialVolume)
  s.stats.addedVolume = T(s.addedVolume)
  s.stats.displacedVolume = T(s.displaced)
  s.stats.redistributedVolume = T(s.redistributed)

proc fsEncodeSolids*[T: SomeFloat](f: var EulerianFluid[T]) =
  ## Derives the solid mask from the current effective cells and the owners supplied by the caller.
  for c in 0 ..< f.cellKind.len:
    if f.cellKind[c] == mg.cellSolid:
      if f.userCellKind[c] == mg.cellSolid:
        f.freeSurface.solid[c] = 1
      elif f.solidOwner.len == f.cellKind.len and f.solidOwner[c] >= 0:
        f.freeSurface.solid[c] = 2
      else:
        let v = f.solidVel[c]
        # A caller-prescribed moving solid is movable; a stationary world body is encoded by the world.
        f.freeSurface.solid[c] = (if v.x != T(0) or v.y != T(0) or v.z != T(0): 2'u8 else: 2'u8)
    else:
      f.freeSurface.solid[c] = 0

proc fsSaveBackup*[T: SomeFloat](f: var EulerianFluid[T]) =
  template s: untyped = f.freeSurface
  template b: untyped = f.freeSurface.backup[0]
  fsCopy(b.u, f.u); fsCopy(b.v, f.v); fsCopy(b.w, f.w); fsCopy(b.p, f.p)
  fsCopy(b.density, f.density); fsCopy(b.temperature, f.temperature)
  fsCopy(b.c, s.c); fsCopy(b.cellKind, f.cellKind)
  fsCopy(b.solid, s.solid); fsCopy(b.prevSolid, s.prevSolid)
  fsCopy(b.owner, f.solidOwner); fsCopy(b.solidVel, f.solidVel)
  fsCopy(b.prevKeys, s.prevKeys); fsCopy(b.keys, s.keys)
  b.rasterValid = s.rasterValid; b.hasInitial = s.hasInitial; b.hasProjection = s.hasProjection
  b.ledger = s.ledger; b.initialVolume = s.initialVolume; b.addedVolume = s.addedVolume
  b.displaced = s.displaced; b.redistributed = s.redistributed; b.anchor = s.anchor
  b.previousDt = s.previousDt; b.time = f.time; b.gravity = s.gravity; b.stats = s.stats
  fsCopy(b.bodies, s.bodies)
  fsCopy(f.freeSurfaceBodies, f.twoWay)
  fsCopy(b.faceVel, f.faceVel)
  b.valid = true

proc fsRestoreBackup*[T: SomeFloat](f: var EulerianFluid[T]) =
  template s: untyped = f.freeSurface
  template b: untyped = f.freeSurface.backup[0]
  if not b.valid: return
  fsCopy(f.u, b.u); fsCopy(f.v, b.v); fsCopy(f.w, b.w); fsCopy(f.p, b.p)
  fsCopy(f.density, b.density); fsCopy(f.temperature, b.temperature)
  fsCopy(s.c, b.c); fsCopy(f.cellKind, b.cellKind)
  fsCopy(s.solid, b.solid); fsCopy(s.prevSolid, b.prevSolid)
  fsCopy(f.solidOwner, b.owner); fsCopy(f.solidVel, b.solidVel)
  fsCopy(s.prevKeys, b.prevKeys); fsCopy(s.keys, b.keys)
  s.rasterValid = b.rasterValid; s.hasInitial = b.hasInitial; s.hasProjection = b.hasProjection
  s.ledger = b.ledger; s.initialVolume = b.initialVolume; s.addedVolume = b.addedVolume
  s.displaced = b.displaced; s.redistributed = b.redistributed; s.anchor = b.anchor
  s.previousDt = b.previousDt; s.gravity = b.gravity; s.stats = b.stats
  f.time = b.time
  fsCopy(s.bodies, b.bodies)
  fsCopy(f.twoWay, f.freeSurfaceBodies)
  fsCopy(f.faceVel, b.faceVel)
  b.valid = false
  f.buildFaceMasks()
  if f.twoWay.len > 0:
    f.buildTwoWayCouplings()
    fsCopy(f.twoWay, f.freeSurfaceBodies)

proc fsSyncBodies*[T: SomeFloat](f: var EulerianFluid[T]) =
  ## Aligns persistent per-body free-surface records with the current two-way registrations.
  if not f.freeSurface.enabled: return
  var same = f.freeSurface.bodies.len == f.twoWay.len
  if same:
    for b in 0 ..< f.twoWay.len:
      if f.freeSurface.bodies[b].key != f.twoWay[b].key:
        same = false
        break
  if same: return
  var next = newSeq[FreeSurfaceBodyState[T]](f.twoWay.len)
  for b in 0 ..< f.twoWay.len:
    next[b] = FreeSurfaceBodyState[T](key: f.twoWay[b].key)
    for old in f.freeSurface.bodies:
      if old.key == f.twoWay[b].key:
        next[b] = old
        break
  f.freeSurface.bodies = next
  let n = f.twoWay.len
  f.freeSurfaceBodies.setLen(n)
  f.freeSurface.savedBody.setLen(n)
  f.freeSurface.trialBody.setLen(n)
  f.freeSurface.wrench.setLen(n)

proc enableEulerianFreeSurface*[T: SomeFloat](f: var EulerianFluid[T]; cfg: FreeSurfaceConfig[T]) =
  if not fsConfigValid(cfg):
    raise newException(ValueError, "enableEulerianFreeSurface: invalid free-surface configuration")
  let wasEnabled = f.freeSurface.enabled
  let oldCfg = f.freeSurface.config
  f.freeSurface.config = cfg
  let issue = f.freeSurfaceSupportIssue(zeroVec3[T](), checkGravity = false)
  if issue != nil:
    f.freeSurface.config = oldCfg
    raise newException(ValueError, "enableEulerianFreeSurface: unsupported setting " & $issue)
  if wasEnabled:
    f.freeSurface.hasProjection = false
    for c in 0 ..< f.p.len: f.p[c] = T(0)
    f.fsClassify()
    return
  let d = f.dims
  let nc = d.cellCount
  let counts = [d.uCount, d.vCount, d.wCount]
  template s: untyped = f.freeSurface
  s = EulerianFreeSurface[T](enabled: true, config: cfg, anchor: -1, fluidIndex: -1)
  s.c = newSeq[T](nc)
  s.solid = newSeq[uint8](nc); s.prevSolid = newSeq[uint8](nc)
  s.keys = newSeq[uint64](nc); s.prevKeys = newSeq[uint64](nc)
  for a in 0 .. 2:
    s.ghost[a] = newSeq[T](counts[a])
    s.saved[a] = newSeq[T](counts[a])
    s.layers[a] = newSeq[int8](counts[a])
    s.faceQueue[a] = newSeq[int32](counts[a])
  s.surface = newSeq[T](nc); s.residual = newSeq[T](nc)
  s.trialPressure = newSeq[T](nc)
  s.column = newSeq[int32](nc)
  s.labels = newSeq[int32](nc); s.queue = newSeq[int32](nc); s.mark = newSeq[int32](nc)
  s.covered = newSeq[int32](nc); s.uncovered = newSeq[int32](nc)
  s.vof = initVofScratch3D[T](VofGrid3D(nx: d.nx, ny: d.ny, nz: d.nz, periodic: d.periodic))
  s.marine = newSeq[MarineScratch[T]](1)
  s.fillMask = newSeq[uint8](nc)
  s.backup = newSeq[FreeSurfaceBackup[T]](1)
  f.ensureTwoWayStorage()
  for c in 0 ..< nc:
    if f.cellKind[c] == mg.cellSolid or f.userCellKind[c] == mg.cellSolid:
      f.cellKind[c] = mg.cellSolid
      if f.userCellKind[c] == mg.cellSolid:
        s.solid[c] = 1
      else:
        s.solid[c] = 2
    if f.cellKind[c] == mg.cellSolid: f.solidOwner[c] = -1
  for c in 0 ..< nc: f.p[c] = T(0)
  f.fsClassify()
  f.fsSyncBodies()
  f.fsSaveBackup()
  f.freeSurface.backup[0].valid = false
  f.fsRefreshStats()

proc disableEulerianFreeSurface*[T: SomeFloat](f: var EulerianFluid[T]) =
  if not f.freeSurface.enabled: return
  f.freeSurface = EulerianFreeSurface[T]()
  f.freeSurfaceBodies = @[]
  f.resetCellsFromUser()
  for c in 0 ..< f.solidOwner.len: f.solidOwner[c] = -1
  for b in 0 ..< f.twoWay.len:
    f.twoWay[b].vVox = T(-1)
    f.twoWay[b].cells = 0
  f.prevValid = false
  f.buildFaceMasks()

func fsBlocked[T](f: EulerianFluid[T]; c: int; mask: bool): bool {.inline.} =
  f.userCellKind[c] == mg.cellSolid or f.cellKind[c] == mg.cellSolid or
    f.freeSurface.solid[c] != 0 or (mask and f.freeSurface.fillMask[c] != 0)

proc fsCheckFill[T](f: EulerianFluid[T]; sphere: bool; a, b: Vec3[T]; radius: T) =
  f.fsRequire()
  if not fsFinite3(a):
    raise newException(ValueError, "Eulerian liquid fill: non-finite coordinates")
  if sphere:
    if not isFiniteBits(radius) or radius <= T(0):
      raise newException(ValueError, "Eulerian liquid fill: radius must be finite and > 0")
  else:
    if not fsFinite3(b):
      raise newException(ValueError, "Eulerian liquid fill: non-finite coordinates")
    for q in 0 .. 2:
      if vc(a, q) > vc(b, q):
        raise newException(ValueError, "Eulerian liquid fill: lo must not exceed hi")

proc fsFill*[T: SomeFloat](f: var EulerianFluid[T]; sphere: bool; lo, hi: Vec3[T]; radius: T;
                          useMask = false) =
  f.fsCheckFill(sphere, lo, hi, radius)
  let h = float64(f.cfg.h)
  var bl, bh: array[3, float64]
  for a in 0 .. 2:
    if sphere:
      bl[a] = float64(vc(lo, a)) - float64(radius)
      bh[a] = float64(vc(lo, a)) + float64(radius)
    else:
      bl[a] = float64(vc(lo, a))
      bh[a] = float64(vc(hi, a))
  var increase = 0.0
  for c in 0 ..< f.freeSurface.c.len:
    if f.fsBlocked(c, useMask): continue
    let q = f.fsCo(c)
    var x0, x1: array[3, float64]
    var overlap = 1.0
    var miss = false
    for a in 0 .. 2:
      x0[a] = float64(vc(f.cfg.origin, a)) + float64(q[a]) * h
      x1[a] = x0[a] + h
      let ol = max(0.0, min(x1[a], bh[a]) - max(x0[a], bl[a]))
      if ol <= 0.0:
        miss = true
        break
      overlap *= ol / h
    if miss: continue
    var value = T(min(1.0, overlap))
    if sphere:
      let r2 = float64(radius) * float64(radius)
      var near = 0.0
      var far = 0.0
      for a in 0 .. 2:
        let ct = float64(vc(lo, a))
        let dn = (if ct < x0[a]: x0[a] - ct elif ct > x1[a]: ct - x1[a] else: 0.0)
        let df = max(abs(ct - x0[a]), abs(ct - x1[a]))
        near += dn * dn
        far += df * df
      if near >= r2: value = T(0)
      elif far <= r2: value = T(1)
      else:
        var cnt = 0
        for k in 0 ..< 6:
          let z = x0[2] + (float64(k) + 0.5) / 6.0 * h - float64(lo.z)
          for j in 0 ..< 6:
            let y = x0[1] + (float64(j) + 0.5) / 6.0 * h - float64(lo.y)
            for i in 0 ..< 6:
              let x = x0[0] + (float64(i) + 0.5) / 6.0 * h - float64(lo.x)
              if x*x + y*y + z*z <= r2: inc cnt
        value = T(float64(cnt) / 216.0)
    let before = f.freeSurface.c[c]
    if value > before:
      f.freeSurface.c[c] = value
      increase += (float64(value) - float64(before)) * f.fsVol
  if increase > 0.0:
    if not f.freeSurface.hasInitial:
      f.freeSurface.initialVolume = increase
      f.freeSurface.hasInitial = true
    else:
      f.freeSurface.addedVolume += increase
  f.freeSurface.hasProjection = false
  for c in 0 ..< f.p.len: f.p[c] = T(0)
  f.fsClassify()
  f.fsRefreshStats()

proc fillEulerianLiquidBox*[T: SomeFloat](f: var EulerianFluid[T]; lo, hi: Vec3[T]) =
  f.fsFill(false, lo, hi, T(0))

proc fillEulerianLiquidSphere*[T: SomeFloat](f: var EulerianFluid[T]; center: Vec3[T]; radius: T) =
  f.fsFill(true, center, center, radius)

proc setEulerianLiquidFractions*[T: SomeFloat](f: var EulerianFluid[T]; fractions: openArray[T]) =
  f.fsRequire()
  if fractions.len != f.freeSurface.c.len:
    raise newException(ValueError, "setEulerianLiquidFractions: wrong number of fractions")
  for c in 0 ..< fractions.len:
    let x = fractions[c]
    if not isFiniteBits(x) or x < T(0) or x > T(1):
      raise newException(ValueError, "setEulerianLiquidFractions: fractions must be finite and in [0, 1]")
    if x != T(0) and f.fsBlocked(c, false):
      raise newException(ValueError, "setEulerianLiquidFractions: liquid in a solid cell")
  var sum = 0.0
  for c in 0 ..< fractions.len:
    f.freeSurface.c[c] = fractions[c]
    sum += float64(fractions[c])
  template s: untyped = f.freeSurface
  s.ledger = 0.0
  s.anchor = -1
  s.initialVolume = sum * f.fsVol
  s.addedVolume = 0.0
  s.hasInitial = s.initialVolume > 0.0
  s.hasProjection = false
  for c in 0 ..< f.p.len: f.p[c] = T(0)
  f.fsClassify()
  f.fsRefreshStats()

proc clearEulerianLiquid*[T: SomeFloat](f: var EulerianFluid[T]) =
  f.fsRequire()
  template s: untyped = f.freeSurface
  for c in 0 ..< s.c.len: s.c[c] = T(0)
  s.ledger = 0.0; s.initialVolume = 0.0; s.addedVolume = 0.0
  s.displaced = 0.0; s.redistributed = 0.0
  s.hasInitial = false; s.anchor = -1; s.hasProjection = false
  s.stats = FreeSurfaceStats[T]()
  for c in 0 ..< f.p.len: f.p[c] = T(0)
  f.fsClassify()
  f.fsRefreshStats()

func eulerianLiquidVolume*[T: SomeFloat](f: EulerianFluid[T]): T =
  if not f.freeSurface.enabled: return T(0)
  var sum = 0.0
  for x in f.freeSurface.c: sum += float64(x)
  T(sum * f.fsVol + f.freeSurface.ledger)

func eulerianLiquidFraction*[T: SomeFloat](f: EulerianFluid[T]; x: Vec3[T]): T =
  if not f.freeSurface.enabled or not fsFinite3(x): return T(0)
  var q: array[3, int]
  for a in 0 .. 2:
    let g = floor((float64(vc(x, a)) - float64(vc(f.cfg.origin, a))) / float64(f.cfg.h))
    if g < 0.0 or g >= float64(f.n3[a]): return T(0)
    q[a] = int(g)
  f.freeSurface.c[f.fsCellFromCoord(q)]

func eulerianLiquidDepth*[T: SomeFloat](f: EulerianFluid[T]; i, j: int; gravity: Vec3[T]): T =
  if not f.freeSurface.enabled: return T(0)
  if not fsFinite3(gravity):
    raise newException(ValueError, "eulerianLiquidDepth: non-finite gravity")
  let (axis, _) = fsUp(gravity)
  let (a, b) = fsHorizontal(axis)
  if i < 0 or j < 0 or i >= f.n3[a] or j >= f.n3[b]:
    raise newException(ValueError, "eulerianLiquidDepth: column index out of range")
  var q: array[3, int]
  q[a] = i; q[b] = j
  var sum = 0.0
  for k in 0 ..< f.n3[axis]:
    q[axis] = k
    sum += float64(f.freeSurface.c[f.fsCellFromCoord(q)])
  T(sum * float64(f.cfg.h))

func eulerianFreeSurfaceStats*[T: SomeFloat](f: EulerianFluid[T]): FreeSurfaceStats[T] =
  if f.freeSurface.enabled: f.freeSurface.stats else: FreeSurfaceStats[T]()

proc fsCheckDt[T](dt: T) =
  if not isFiniteBits(dt) or dt <= T(0):
    raise newException(ValueError, "Eulerian free surface: dt must be finite and > 0")

func fsGrid[T](f: EulerianFluid[T]): VofGrid3D {.inline.} =
  VofGrid3D(nx: f.dims.nx, ny: f.dims.ny, nz: f.dims.nz, periodic: f.dims.periodic)

proc fsPlace[T](f: var EulerianFluid[T]; start: int; amount: float64) =
  ## Places a positive volume (m^3), failing if it cannot all be placed.
  if amount <= 0.0: return
  let cv = f.fsVol
  if start < 0:
    f.fsFail(cstring("freeSurface.volume"))
  let cells = T(amount / cv)
  let rem = placeVof3D(f.fsGrid, f.freeSurface.solid, f.freeSurface.c, start, cells, f.freeSurface.vof)
  f.freeSurface.redistributed += float64(cells - rem) * cv
  if rem > T(0):
    let eps = (when T is float32: 2e-6 else: 1e-13)
    if float64(rem) <= eps:
      f.freeSurface.ledger += float64(rem) * cv
    else:
      f.fsFail(cstring("freeSurface.volume"))

proc fsNextStamp[T](f: var EulerianFluid[T]) =
  if f.freeSurface.stamp == high(int32):
    for x in f.freeSurface.mark.mitems: x = 0
    f.freeSurface.stamp = 0
  inc f.freeSurface.stamp

func fsIsSurface[T](f: EulerianFluid[T]; c, axis, dir: int): bool =
  ## The cell above a surface cell is outside the domain, solid, or not active liquid.
  if f.fsLevelIndex(c, axis, dir) == f.n3[axis] - 1: return true
  let up = f.fsNb(c, axis, dir)
  up < 0 or f.freeSurface.solid[up] != 0 or f.freeSurface.c[up] <= f.freeSurface.config.activeThreshold

proc fsStoreHistory*[T: SomeFloat](f: var EulerianFluid[T]) =
  for c in 0 ..< f.freeSurface.solid.len:
    f.freeSurface.prevSolid[c] = f.freeSurface.solid[c]
    f.freeSurface.prevKeys[c] = f.freeSurface.keys[c]
  f.freeSurface.rasterValid = true

func fsHighestRun[T](f: EulerianFluid[T]; c0, axis, dir: int): tuple[found: bool, level: T] =
  let n = f.n3[axis]
  let thr = f.freeSurface.config.activeThreshold
  for k in countdown(n - 1, 0):
    let c = f.fsColumnCell(c0, axis, dir, k)
    if f.freeSurface.solid[c] == 0 and f.freeSurface.c[c] > thr:
      var level = (T(k) + f.freeSurface.c[c]) * f.cfg.h
      if f.freeSurface.c[c] >= T(0.999) and k + 1 < n:
        let up = f.fsColumnCell(c0, axis, dir, k + 1)
        if f.freeSurface.solid[up] == 0 and f.freeSurface.c[up] <= thr:
          level += f.freeSurface.c[up] * f.cfg.h
      return (true, level)
  (false, T(0))

proc fsColumnMovable[T](f: EulerianFluid[T]; c, axis: int): bool =
  for k in 0 ..< f.n3[axis]:
    if f.freeSurface.solid[f.fsColumnCell(c, axis, 1, k)] == 2: return true
  false

proc fsReconcile*[T: SomeFloat](f: var EulerianFluid[T]; gravity: Vec3[T]) =
  ## Conservatively moves liquid when occupancy changes and returns the swept ledger to the grid.
  let cv = f.fsVol
  let h = f.cfg.h
  let thr = f.freeSurface.config.activeThreshold
  let (axis, dir) = fsUp(gravity)
  let (ha, hb) = fsHorizontal(axis)
  let nc = f.freeSurface.c.len
  template s: untyped = f.freeSurface
  s.coveredCount = 0
  s.uncoveredCount = 0
  var pending = 0.0
  var newly = 0.0
  for c in 0 ..< nc:
    let prev = (if s.rasterValid: s.prevSolid[c] else: 0'u8)
    let now = s.solid[c]
    if now != 0 and prev == 0:
      s.covered[s.coveredCount] = int32(c)
      inc s.coveredCount
      if s.c[c] != T(0):
        newly += float64(s.c[c]) * cv
        s.c[c] = T(0)
    elif now == 0 and prev != 0:
      s.uncovered[s.uncoveredCount] = int32(c)
      inc s.uncoveredCount
    elif now != 0 and s.c[c] != T(0):
      newly += float64(s.c[c]) * cv
      s.c[c] = T(0)
  pending = newly + s.ledger
  s.ledger = 0.0
  s.displaced += newly
  if s.coveredCount == 0 and s.uncoveredCount == 0 and pending == 0.0:
    f.fsStoreHistory()
    f.fsClassify()
    return

  for idx in 0 ..< s.uncoveredCount:
    let c = int(s.uncovered[idx])
    var found = false
    var level = T(0)
    for d in 0 ..< 4:
      let a = (if d < 2: ha else: hb)
      let sg = (if d mod 2 == 0: -1 else: 1)
      var q = c
      for _ in 1 ..< f.n3[a] + 1:
        q = f.fsNb(q, a, sg)
        if q < 0 or q == c: break
        if not f.fsColumnMovable(q, axis):
          let top = f.fsHighestRun(q, axis, dir)
          if top.found:
            if not found or top.level > level: level = top.level
            found = true
          break
    if not found: continue
    let k = f.fsLevelIndex(c, axis, dir)
    let target = clamp((level - T(k) * h) / h, T(0), T(1))
    if target <= T(0): continue
    if pending > 0.0:
      let give = min(pending, float64(target) * cv)
      let before = s.c[c]
      s.c[c] = T(float64(before) + give / cv)
      if s.c[c] > T(1): s.c[c] = T(1)
      pending -= (float64(s.c[c]) - float64(before)) * cv
      s.redistributed += abs((float64(s.c[c]) - float64(before)) * cv)
    var need = target - s.c[c]
    if need <= T(0): continue

    f.fsNextStamp()
    var tail = 1
    s.queue[0] = int32(c)
    s.mark[c] = s.stamp
    var head = 0
    for pass in 0 .. 1:
      if pass == 0:
        while head < tail and need > T(0):
          let p = int(s.queue[head]); inc head
          if p != c and s.solid[p] == 0 and s.c[p] > T(0) and f.fsIsSurface(p, axis, dir):
            let get = min(need, s.c[p])
            s.c[p] -= get
            s.c[c] += get
            need -= get
            s.redistributed += float64(get) * cv
          for d in 0 ..< 6:
            let q = f.fsNb(p, d div 2, (if d mod 2 == 0: -1 else: 1))
            if q >= 0 and s.mark[q] != s.stamp and
               (s.solid[q] == 2 or (s.solid[q] == 0 and s.c[q] > thr)):
              s.mark[q] = s.stamp
              s.queue[tail] = int32(q)
              inc tail
      else:
        for t in 0 ..< tail:
          if need <= T(0): break
          let p = int(s.queue[t])
          if p != c and s.solid[p] == 0 and s.c[p] > T(0):
            let get = min(need, s.c[p])
            s.c[p] -= get
            s.c[c] += get
            need -= get
            s.redistributed += float64(get) * cv
      if need <= T(0): break
    if s.c[c] > T(1):
      # Rounding of accumulated transfers: keep the tiny excess in the ledger path.
      pending += (float64(s.c[c]) - 1.0) * cv
      s.c[c] = T(1)

  if pending != 0.0:
    var start = -1
    if s.coveredCount > 0: start = int(s.covered[0])
    elif s.uncoveredCount > 0: start = int(s.uncovered[0])
    elif s.anchor >= 0 and s.anchor < nc: start = s.anchor
    else:
      for c in 0 ..< nc:
        if s.solid[c] == 0 and s.c[c] > thr:
          start = c
          break
    if pending > 0.0:
      f.fsPlace(start, pending)
    else:
      if start < 0: f.fsFail(cstring("freeSurface.volume"))
      f.fsNextStamp()
      var tail = 1
      var head = 0
      s.queue[0] = int32(start)
      s.mark[start] = s.stamp
      while head < tail:
        let p = int(s.queue[head]); inc head
        for d in 0 ..< 6:
          let q = f.fsNb(p, d div 2, (if d mod 2 == 0: -1 else: 1))
          if q >= 0 and s.mark[q] != s.stamp and s.solid[q] != 1:
            s.mark[q] = s.stamp
            s.queue[tail] = int32(q)
            inc tail
      var need = -pending
      let n = f.n3[axis]
      for pass in 0 .. 1:
        for level in countdown(n - 1, 0):
          if need <= 0.0: break
          let na = f.n3[ha]
          let nb = f.n3[hb]
          for j in 0 ..< nb:
            if need <= 0.0: break
            for i in 0 ..< na:
              if need <= 0.0: break
              var q: array[3, int]
              q[ha] = i; q[hb] = j
              q[axis] = (if dir > 0: level else: n - 1 - level)
              let c = f.fsCellFromCoord(q)
              if s.mark[c] != s.stamp or s.solid[c] != 0 or s.c[c] <= T(0): continue
              if pass == 0 and not f.fsIsSurface(c, axis, dir): continue
              let before = s.c[c]
              let take = min(need / cv, float64(before))
              var after = T(float64(before) - take)
              if after < T(0): after = T(0)
              s.c[c] = after
              let actual = (float64(before) - float64(after)) * cv
              need -= actual
              s.redistributed += actual
        if need <= 0.0: break
      # A sub-resolution remainder can occur when the removed amount is smaller than one ulp.
      let eps = (when T is float32: 2e-6 elif T is float64: 1e-13 else: 1e-13)
      if need > 0.0:
        if need <= eps * cv:
          s.ledger = -need
        else:
          f.fsFail(cstring("freeSurface.volume"))
      elif need < 0.0:
        s.ledger = -need

  for c in 0 ..< nc:
    if s.solid[c] != 0 and s.c[c] != T(0):
      f.fsFail(cstring("freeSurface.volume"))
  f.fsStoreHistory()
  f.fsClassify()

func fsFlat[T](f: EulerianFluid[T]; a: int; gravity: Vec3[T]): bool {.inline.} =
  f.n3[a] == 1 and (fsUp(gravity).axis != a or
    (gravity.x == T(0) and gravity.y == T(0) and gravity.z == T(0)))

func fsFaceCoords[T](f: EulerianFluid[T]; a, fi: int): array[3, int] {.inline.} =
  let d = f.compDims(a)
  [fi mod d[0], (fi div d[0]) mod d[1], fi div (d[0] * d[1])]

func fsFaceNeighbor[T](f: EulerianFluid[T]; a: int; q: array[3, int]; b, dir: int): int {.inline.} =
  when defined(cgReferenceKernels):
    var r = q
    r[b] += dir
    let n = f.n3[b]
    if r[b] < 0 or r[b] >= n + (if b == a: 1 else: 0) or (b == a and f.dims.periodic[b] and r[b] == n):
      if f.dims.periodic[b]:
        if r[b] < 0: r[b] = n - 1
        elif r[b] >= n: r[b] = 0
      else:
        return -1
    f.compIdx(a, r[0], r[1], r[2])
  else:
    mg.faceNeighborAt(f.dims, a, q, b, dir)

proc fsFixed[T](f: var EulerianFluid[T]; gravity: Vec3[T]; bodies: openArray[BodyCoupling[T]];
               vel: openArray[array[6, T]]) =
  f.buildFaceMasks()
  f.applyFixedFaces()
  for a in 0 .. 2:
    if f.fsFlat(a, gravity):
      for fi in 0 ..< compArr(f, a).len:
        compArr(f, a)[fi] = T(0)
  if bodies.len > 0: f.setCoupledFaces(bodies, vel)
  f.syncAliases()

proc fsExtrapolate[T](f: var EulerianFluid[T]; gravity: Vec3[T]) =
  ## Extends each velocity component into air, one layer at a time.
  let layers = f.freeSurface.config.extrapolationLayers
  for a in 0 .. 2:
    template layer: untyped = f.freeSurface.layers[a]
    template queue: untyped = f.freeSurface.faceQueue[a]
    for fi in 0 ..< layer.len: layer[fi] = -1
    var head = 0
    var tail = 0
    when defined(cgReferenceKernels):
      for c in 0 ..< f.cellKind.len:
        let lo = f.fsNb(c, a, -1)
        if lo < 0: continue
        if f.cellKind[c] == mg.cellSolid or f.cellKind[lo] == mg.cellSolid: continue
        if f.cellKind[c] == mg.cellFluid or f.cellKind[lo] == mg.cellFluid:
          let fi = f.fsLowFace(c, a)
          layer[fi] = 0
          queue[tail] = int32(fi)
          inc tail
    else:
      var c = 0
      for z in 0 ..< f.dims.nz:
        for y in 0 ..< f.dims.ny:
          for x in 0 ..< f.dims.nx:
            let lo = mg.cellNeighborAt(f.dims, c, x, y, z, a, -1)
            if lo >= 0 and f.cellKind[c] != mg.cellSolid and f.cellKind[lo] != mg.cellSolid:
              if f.cellKind[c] == mg.cellFluid or f.cellKind[lo] == mg.cellFluid:
                let fi = f.fsLowFace(c, a)
                layer[fi] = 0
                queue[tail] = int32(fi)
                inc tail
            inc c
    while head < tail:
      let fi = int(queue[head]); inc head
      if int(layer[fi]) >= layers: continue
      let q = f.fsFaceCoords(a, fi)
      for d in 0 ..< 6:
        let r = (when defined(cgReferenceKernels): f.fsFaceNeighbor(a, q, d div 2, (if d mod 2 == 0: -1 else: 1))
        else: mg.faceNeighborAt(f.dims, a, q, d div 2, (if d mod 2 == 0: -1 else: 1)))
        if r >= 0 and layer[r] == -1:
          if f.fmask[a][r] != fmUnknown: continue
          layer[r] = layer[fi] + 1
          queue[tail] = int32(r)
          inc tail
    for idx in 0 ..< tail:
      let fi = int(queue[idx])
      if layer[fi] <= 0: continue
      let q = f.fsFaceCoords(a, fi)
      var sum = T(0)
      var cnt = 0
      for d in 0 ..< 6:
        let r = (when defined(cgReferenceKernels): f.fsFaceNeighbor(a, q, d div 2, (if d mod 2 == 0: -1 else: 1))
        else: mg.faceNeighborAt(f.dims, a, q, d div 2, (if d mod 2 == 0: -1 else: 1)))
        if r >= 0 and layer[r] == layer[fi] - 1:
          sum += compArr(f, a)[r]
          inc cnt
      if cnt > 0: compArr(f, a)[fi] = sum / T(cnt)
    for fi in 0 ..< layer.len:
      if layer[fi] == -1 and f.fmask[a][fi] == fmUnknown:
        compArr(f, a)[fi] = T(0)
    if f.fsFlat(a, gravity):
      for fi in 0 ..< layer.len: compArr(f, a)[fi] = T(0)
  f.syncAliases()

proc fsAdvect[T](f: var EulerianFluid[T]; dt: T; gravity: Vec3[T]) =
  var any = false
  for a in 0 .. 2:
    for fi in 0 ..< f.old[a].len:
      let x = compArr(f, a)[fi]
      f.old[a][fi] = x
      if x != T(0): any = true
  if not any: return
  let s = dt / f.cfg.h
  for a in 0 .. 2:
    if f.fsFlat(a, gravity): continue
    let cd = f.compDims(a)
    for k in 0 ..< cd[2]:
      for j in 0 ..< cd[1]:
        for i in 0 ..< cd[0]:
          let fi = f.compIdx(a, i, j, k)
          if f.fmask[a][fi] != fmUnknown:
            f.hat[a][fi] = f.old[a][fi]
            continue
          let xb = f.traceBack(facePos[T](a, i, j, k), s)
          var mn, mx: T
          f.hat[a][fi] = sampleCompCore[T, false](f, f.old[a], a, xb, mn, mx)
    for fi in 0 ..< f.hat[a].len: compArr(f, a)[fi] = f.hat[a][fi]
  f.syncAliases()

proc fsComponents[T](f: var EulerianFluid[T]) =
  template s: untyped = f.freeSurface
  let nc = f.cellKind.len
  for c in 0 ..< nc: s.labels[c] = -1
  var label = 0
  var sealed = 0
  for c0 in 0 ..< nc:
    if f.cellKind[c0] != mg.cellFluid or s.labels[c0] >= 0: continue
    var head = 0
    var tail = 1
    s.queue[0] = int32(c0)
    s.labels[c0] = int32(label)
    var touchesAir = false
    while head < tail:
      let c = int(s.queue[head]); inc head
      when not defined(cgReferenceKernels):
        let co = f.fsCo(c)
      for d in 0 ..< 6:
        let q = (when defined(cgReferenceKernels): f.fsNb(c, d div 2, (if d mod 2 == 0: -1 else: 1))
          else: mg.cellNeighborAt(f.dims, c, co[0], co[1], co[2], d div 2, (if d mod 2 == 0: -1 else: 1)))
        if q < 0: continue
        if f.cellKind[q] == mg.cellOpen: touchesAir = true
        elif f.cellKind[q] == mg.cellFluid and s.labels[q] < 0:
          s.labels[q] = int32(label)
          s.queue[tail] = int32(q)
          inc tail
    if not touchesAir: inc sealed
    inc label
  s.stats.sealedComponents = sealed
  if sealed > 0 and not (sealed == 1 and label == 1):
    f.fsFail(cstring("freeSurface.sealed"))

proc fsGhosts[T](f: var EulerianFluid[T]; gravity: Vec3[T]) =
  for a in 0 .. 2:
    for fi in 0 ..< f.freeSurface.ghost[a].len: f.freeSurface.ghost[a][fi] = T(0)
  let gm = length(gravity)
  if gm == T(0): return
  f.fsSurfaces(gravity)
  let (axis, dir) = fsUp(gravity)
  let h = f.cfg.h
  for c in 0 ..< f.cellKind.len:
    for a in 0 .. 2:
      let lo = f.fsNb(c, a, -1)
      if lo < 0: continue
      let kl = f.cellKind[lo]
      let kh = f.cellKind[c]
      if not ((kl == mg.cellFluid and kh == mg.cellOpen) or (kl == mg.cellOpen and kh == mg.cellFluid)):
        continue
      let l = (if kl == mg.cellFluid: lo else: c)
      let air = (if kl == mg.cellFluid: c else: lo)
      let fi = f.fsLowFace(c, a)
      if a == axis:
        if f.fsNb(l, axis, dir) == air and
           f.fsLevelIndex(air, axis, dir) == f.fsLevelIndex(l, axis, dir) + 1:
          let ea = (T(f.fsLevelIndex(air, axis, dir)) + T(0.5)) * h
          f.freeSurface.ghost[a][fi] = -gm * (ea - f.freeSurface.surface[l])
      else:
        var below = air
        for _ in 0 ..< 2:
          if f.fsLevelIndex(below, axis, dir) == 0: break
          below = f.fsNb(below, axis, -dir)
          if below < 0 or f.cellKind[below] == mg.cellSolid: break
          if f.cellKind[below] == mg.cellFluid:
            if abs(f.freeSurface.surface[l] - f.freeSurface.surface[below]) <= T(1.5) * h:
              let ea = (T(f.fsLevelIndex(air, axis, dir)) + T(0.5)) * h
              f.freeSurface.ghost[a][fi] = -gm * (ea - f.freeSurface.surface[l])
            break

proc fsApplyGravity[T](f: var EulerianFluid[T]; dt: T; gravity: Vec3[T]) =
  for c in 0 ..< f.cellKind.len:
    for a in 0 .. 2:
      let g = vc(gravity, a)
      if g == T(0): continue
      let lo = f.fsNb(c, a, -1)
      if lo < 0: continue
      if f.cellKind[c] == mg.cellSolid or f.cellKind[lo] == mg.cellSolid: continue
      if f.cellKind[c] == mg.cellFluid or f.cellKind[lo] == mg.cellFluid:
        compArr(f, a)[f.fsLowFace(c, a)] += dt * g
  for a in 0 .. 2:
    if f.fsFlat(a, gravity):
      for fi in 0 ..< compArr(f, a).len: compArr(f, a)[fi] = T(0)
  f.syncAliases()

proc fsZeroAir[T](f: var EulerianFluid[T]) =
  for c in 0 ..< f.p.len: f.p[c] = T(0)
  for a in 0 .. 2:
    for fi in 0 ..< compArr(f, a).len:
      if f.fmask[a][fi] == fmUnknown: compArr(f, a)[fi] = T(0)
  f.syncAliases()

type
  FsCorrection = enum
    fsCorrNone, fsCorrFace, fsCorrWorld

proc fsFaceCorrection[T](f: EulerianFluid[T]; bc: BodyCoupling[T]; gravity: Vec3[T]): array[6, T] =
  let h = f.cfg.h
  let rho = f.cfg.fluidDensity
  for cf in bc.faces:
    let a = int(cf.axis)
    let sg = T(cf.sign)
    let force = rho * (vc(gravity, a) * sg) * h * T(0.5) * bc.area * sg
    let fv = fsUnit[T](a, float64(force))
    result[a] += force
    let r = vec3(cf.r[0], cf.r[1], cf.r[2])
    let tq = cross(r, fv)
    result[3] += tq.x; result[4] += tq.y; result[5] += tq.z

proc fsProjection[T](f: var EulerianFluid[T]; dt: T; bodies: var openArray[BodyCoupling[T]];
                    vel: var openArray[array[6, T]]; gravity: Vec3[T]; mode: FsCorrection;
                    applyGravity = true) =
  let h = f.cfg.h
  let rho = f.cfg.fluidDensity
  let nb = bodies.len
  f.fsClassify()
  f.fsFixed(gravity, bodies, vel)
  var faces = 0
  for b in 0 ..< nb: faces += bodies[b].faces.len
  f.freeSurface.stats.couplingFaces = faces
  if f.freeSurface.stats.activeCells == 0:
    f.fsZeroAir()
    for b in 0 ..< f.freeSurface.bodies.len:
      f.freeSurface.bodies[b].correction = default(array[6, T])
    return
  f.fsComponents()
  if mode == fsCorrWorld:
    # The world records corrections; geometry was prepared by the world hook.
    discard
  if applyGravity: f.fsApplyGravity(dt, gravity)
  if nb > 0: f.setCoupledFaces(bodies, vel)

  if f.freeSurface.wrench.len < nb:
    f.freeSurface.wrench.setLen(nb)
    f.freeSurface.savedBody.setLen(nb)
    f.freeSurface.trialBody.setLen(nb)

  f.fsGhosts(gravity)
  divergenceMac(f.dims, h, f.u, f.v, f.w, f.rhs)
  let scale = -h * h / dt
  for c in 0 ..< f.rhs.len:
    f.rhs[c] = (if f.cellKind[c] == mg.cellFluid: scale * f.rhs[c] else: T(0))
  addGhostPressureRhs(f.dims, f.cellKind, f.freeSurface.ghost[0], f.freeSurface.ghost[1],
                      f.freeSurface.ghost[2], f.rhs)

  let zeroG = gravity.x == T(0) and gravity.y == T(0) and gravity.z == T(0)
  var allClosed = true
  var dynamicFaces = false
  for b in 0 ..< nb:
    f.freeSurface.wrench[b] = default(array[6, T])
    if mode != fsCorrNone and not zeroG and bodies[b].faces.len > 0:
      var wr = f.fsFaceCorrection(bodies[b], gravity)
      if mode == fsCorrWorld and f.freeSurface.config.buoyancyCorrection and b < f.freeSurface.bodies.len:
        for q in 0 .. 5: wr[q] += f.freeSurface.bodies[b].voxelCorrection[q]
      f.freeSurface.wrench[b] = wr
      let inv = bodies[b].applyInvMass(wr)
      # M^-1 W is an acceleration; the velocity impulse is dt times it.
      # Equivalent to scatterJT(dt * M^-1 W, 1/(h*dt)) as in the Note 277 prototype.
      bodies[b].scatterJT(inv, -dt / (h * dt), f.rhs)
    if mode == fsCorrWorld and b < f.freeSurface.bodies.len:
      f.freeSurface.bodies[b].correction = f.freeSurface.wrench[b]
    if bodies[b].faces.len > 0:
      dynamicFaces = true
      if mode == fsCorrWorld and b < f.twoWay.len:
        if not f.twoWay[b].closed: allClosed = false
      elif not faceSetLooksClosed(bodies[b]):
        allClosed = false

  var nonZero = false
  for c in 0 ..< f.rhs.len:
    if f.cellKind[c] != mg.cellFluid:
      f.rhs[c] = T(0)
    if not isFiniteBits(f.rhs[c]):
      f.fsFail(cstring("freeSurface.pressure"), nfNonFinite)
    if f.rhs[c] != T(0): nonZero = true

  let nullSpace = not dynamicFaces or allClosed
  if f.freeSurface.stats.sealedComponents == 1 and nullSpace:
    var sum = 0.0
    var absSum = 0.0
    for c in 0 ..< f.rhs.len:
      if f.cellKind[c] == mg.cellFluid:
        sum += float64(f.rhs[c])
        absSum += abs(float64(f.rhs[c]))
    let tau = (when T is float32: 1e-5 else: 1e-10)
    if abs(sum) > tau * max(absSum, float64(h) * float64(h) / float64(dt)):
      f.fsFail(cstring("freeSurface.sealed"))

  # Save intermediate velocities. Every trial starts from this state.
  var uSaved = 0.0
  for a in 0 .. 2:
    for fi in 0 ..< f.freeSurface.saved[a].len:
      let x = compArr(f, a)[fi]
      f.freeSurface.saved[a][fi] = x
      if not isFiniteBits(x): f.fsFail(cstring("freeSurface.pressure"), nfNonFinite)
      uSaved = max(uSaved, abs(float64(x)))
  for b in 0 ..< nb: f.freeSurface.savedBody[b] = vel[b]

  var cold = not f.freeSurface.hasProjection
  if not cold:
    let ratio = float64(dt) / float64(f.freeSurface.previousDt)
    if ratio < 0.5 or ratio > 2.0: cold = true
  if cold:
    for c in 0 ..< f.p.len: f.p[c] = T(0)

  let eps = (when T is float32: 1.1920928955078125e-7 else: 2.220446049250313e-16)
  let base = (when T is float32: 1e-2 else: 1e-5)
  let limit = max(base, 32.0 * eps * max(1.0, uSaved) / float64(h))

  var accepted = false
  for attempt in 0 .. 2:
    if attempt > 0:
      inc f.freeSurface.stats.pressureRetries
      for a in 0 .. 2:
        for fi in 0 ..< f.freeSurface.saved[a].len:
          compArr(f, a)[fi] = f.freeSurface.saved[a][fi]
      for b in 0 ..< nb: vel[b] = f.freeSurface.savedBody[b]
      if attempt == 2 or not allFinite(f.p):
        for c in 0 ..< f.p.len: f.p[c] = T(0)
    var op = CoupledOp[T](bodies: (if nb > 0: cast[ptr UncheckedArray[BodyCoupling[T]]](addr bodies[0]) else: nil),
                          n: nb, scale: rho / h, allClosed: nullSpace)
    if not nonZero:
      for c in 0 ..< f.p.len: f.p[c] = T(0)
    else:
      let res = cgSolveOp(f.dims, f.cellKind, f.rhs, f.p, f.cfg.cgTol, f.cfg.cgMaxIter, f.cg, op)
      f.stats.cgIters += res.iterations
      if res.iterations >= f.cfg.cgMaxIter: inc f.stats.cgMaxHits
    var ok = allFinite(f.p)
    if ok:
      subtractGradientMacGhost(f.dims, f.cellKind, h, dt, f.p, f.freeSurface.ghost[0],
                               f.freeSurface.ghost[1], f.freeSurface.ghost[2], f.u, f.v, f.w)
      for a in 0 .. 2:
        if f.fsFlat(a, gravity):
          for fi in 0 ..< compArr(f, a).len: compArr(f, a)[fi] = T(0)
      for b in 0 ..< nb:
        var nv = f.freeSurface.savedBody[b]
        if bodies[b].faces.len > 0:
          let jp = bodies[b].gatherWrench(f.p)
          var wr: array[6, T]
          for q in 0 .. 5: wr[q] = rho * jp[q] + f.freeSurface.wrench[b][q]
          let du = bodies[b].applyInvMass(wr)
          for q in 0 .. 5: nv[q] += dt * du[q]
        vel[b] = nv
        for q in 0 .. 5:
          if not isFiniteBits(nv[q]): ok = false
      if nb > 0: f.setCoupledFaces(bodies, vel)
      f.syncAliases()
      if ok:
        for a in 0 .. 2:
          if firstBad(compArr(f, a)) >= 0: ok = false
    var dv = Inf
    if ok:
      dv = maxAbsDivergenceChecked(f.dims, f.cellKind, h, f.u, f.v, f.w)
      if dv <= limit: accepted = true
    if accepted:
      f.freeSurface.hasProjection = true
      f.freeSurface.previousDt = dt
      f.freeSurface.stats.projectedDivergence = max(f.freeSurface.stats.projectedDivergence, T(dv))
      f.freeSurface.divergenceRatio = max(f.freeSurface.divergenceRatio, dv / limit)
      let tr = trueResidualOp(f.dims, f.cellKind, f.rhs, f.p, f.freeSurface.residual, op)
      f.freeSurface.stats.trueResidual = T(tr)
      break
  if not accepted:
    # Restore intermediate velocities; the outer transaction restores the whole fluid.
    for a in 0 .. 2:
      for fi in 0 ..< f.freeSurface.saved[a].len:
        compArr(f, a)[fi] = f.freeSurface.saved[a][fi]
    for b in 0 ..< nb: vel[b] = f.freeSurface.savedBody[b]
    f.fsFail(cstring("freeSurface.pressure"))

proc fsRebuildCouplings[T](f: var EulerianFluid[T]) =
  if f.twoWay.len > 0:
    f.buildTwoWayCouplings()

proc fsTransport[T](f: var EulerianFluid[T]; dt: T) =
  f.freeSurface.swept.setLen(0)
  # Every unique face between a movable solid and a free cell exchanges swept volume.
  for c in 0 ..< f.cellKind.len:
    for a in 0 .. 2:
      let lo = f.fsNb(c, a, -1)
      if lo < 0: continue
      let sl = f.freeSurface.solid[lo]
      let sh = f.freeSurface.solid[c]
      if (sl == 2 and sh == 0) or (sh == 2 and sl == 0):
        let fi = f.fsLowFace(c, a)
        var v = T(0)
        case a
        of 0: v = f.u[fi]
        of 1: v = f.v[fi]
        else: v = f.w[fi]
        if sl == 2:
          f.freeSurface.swept.add VofSweptFace[T](cell: int32(c), inwardVelocity: v)
        else:
          f.freeSurface.swept.add VofSweptFace[T](cell: int32(lo), inwardVelocity: -v)

  let rep = transportVof3D(f.fsGrid, f.cfg.h, dt, f.u, f.v, f.w, f.freeSurface.solid,
                           f.freeSurface.c, f.freeSurface.ledger, f.freeSurface.swept,
                           (if f.freeSurface.config.compressive: vsCompressive else: vsDonorCell),
                           f.freeSurface.vof,
                           (if f.freeSurface.config.legacySweptScaling: vsmScaled else: vsmCapacityInflow))
  f.freeSurface.redistributed += rep.redistributed
  case rep.status
  of vsOk: discard
  of vsNoCapacity, vsBoundsError: f.fsFail(cstring("freeSurface.volume"))
  of vsInvalidInput: f.fsFail(cstring("freeSurface.volume"), nfNonFinite)
  for sw in f.freeSurface.swept:
    if sw.inwardVelocity != T(0) and f.freeSurface.c[int(sw.cell)] > T(0):
      f.freeSurface.anchor = int(sw.cell)
      break

proc transportEulerianLiquid*[T: SomeFloat](f: var EulerianFluid[T]; dt: T) =
  ## Prescribed-velocity transport only, using the current velocities and solids.
  f.fsRequire()
  fsCheckDt(dt)
  f.fsSaveBackup()
  try:
    f.fsTransport(dt)
    f.fsClassify()
    f.fsRefreshStats()
    f.freeSurface.backup[0].valid = false
  except NumericalError:
    f.fsRestoreBackup()
    raise

proc fsResetCallStats[T](f: var EulerianFluid[T]) =
  f.stats.substeps = 0; f.stats.cgIters = 0; f.stats.viscIters = 0; f.stats.cgMaxHits = 0
  f.freeSurface.stats.pressureRetries = 0
  f.freeSurface.divergenceRatio = 0.0
  f.freeSurface.stats.projectedDivergence = T(0)
  f.freeSurface.stats.wallContacts = 0

proc projectFreeSurfaceCoupled*[T: SomeFloat](f: var EulerianFluid[T]; dt: T;
    bodies: var openArray[BodyCoupling[T]]; vel: var openArray[array[6, T]];
    gravity: Vec3[T]) =
  ## Classifies the current liquid and projects once, applying gravity to the fluid only.
  f.fsRequire()
  fsCheckDt(dt)
  if vel.len != bodies.len:
    raise newException(ValueError, "projectFreeSurfaceCoupled: vel and bodies must have the same length")
  let issue = f.freeSurfaceSupportIssue(gravity)
  if issue != nil:
    raiseNumerical(numericalDiagnostic(nfOutOfRange, npApi, nsEulerian, f.freeSurface.fluidIndex, issue))
  for b in 0 ..< bodies.len:
    for cf in bodies[b].faces:
      if cf.cell < 0 or int(cf.cell) >= f.cellKind.len or cf.axis < 0 or cf.axis > 2:
        raise newException(ValueError, "projectFreeSurfaceCoupled: invalid coupling face")
    for q in 0 .. 5:
      if not isFiniteBits(vel[b][q]):
        raise newException(ValueError, "projectFreeSurfaceCoupled: non-finite body velocity")
  f.fsSaveBackup()
  try:
    f.freeSurface.stats.pressureRetries = 0
    f.freeSurface.divergenceRatio = 0.0
    f.freeSurface.stats.projectedDivergence = T(0)
    var mode = fsCorrFace
    if f.freeSurface.worldCoupled and bodies.len > 0 and bodies.len == f.couplings.len:
      var same = true
      for b in 0 ..< bodies.len:
        if bodies[b].faces.len != f.couplings[b].faces.len:
          same = false
        elif bodies[b].faces.len > 0:
          if cast[pointer](unsafeAddr bodies[b].faces[0]) != cast[pointer](unsafeAddr f.couplings[b].faces[0]):
            same = false
      if same: mode = fsCorrWorld
    f.fsProjection(dt, bodies, vel, gravity, mode)
    f.freeSurface.backup[0].valid = false
  except NumericalError:
    f.fsRestoreBackup()
    raise

proc fsProjectPublic[T](f: var EulerianFluid[T]) =
  ## Public unit-dt projection on the free-surface classification, without gravity.
  var noBodies: seq[BodyCoupling[T]] = @[]
  var noVel: seq[array[6, T]] = @[]
  let issue = f.freeSurfaceSupportIssue(f.freeSurface.gravity)
  if issue != nil:
    raiseNumerical(numericalDiagnostic(nfOutOfRange, npApi, nsEulerian, f.freeSurface.fluidIndex, issue))
  f.fsSaveBackup()
  try:
    f.fsProjection(T(1), noBodies.toOpenArray(0, -1), noVel.toOpenArray(0, -1),
                   f.freeSurface.gravity, fsCorrNone, applyGravity = false)
    for c in 0 ..< f.p.len: f.p[c] = T(0)
    f.freeSurface.hasProjection = false
    f.freeSurface.backup[0].valid = false
  except NumericalError:
    f.fsRestoreBackup()
    raise

proc fsCfl[T](f: var EulerianFluid[T]; gravity: Vec3[T]): float64 =
  let (axis, dir) = fsUp(gravity)
  var thick = 0.0
  for c0 in 0 ..< f.freeSurface.c.len:
    if f.fsLevelIndex(c0, axis, dir) != 0: continue
    var sum = 0.0
    for k in 0 ..< f.n3[axis]:
      sum += float64(f.freeSurface.c[f.fsColumnCell(c0, axis, dir, k)])
    thick = max(thick, sum)
  var u = 0.5 * sqrt(float64(length(gravity)) * thick * float64(f.cfg.h))
  for a in 0 .. 2:
    for fi in 0 ..< compArr(f, a).len:
      # Layer >= 0 includes active-liquid faces and the extrapolated air band.
      if f.freeSurface.layers[a][fi] >= 0:
        let x = abs(float64(compArr(f, a)[fi]))
        if x != x: return 0.0
        u = max(u, x)
  u = max(u, float64(f.freeSurface.movingSpeed))
  if u == 0.0: return Inf
  float64(min(f.freeSurface.config.cfl, f.cfg.cflMax)) * float64(f.cfg.h) / u

proc fsStepCore[T](f: var EulerianFluid[T]; total: T; gravity: Vec3[T]; coupled: bool) =
  let mode = (if f.freeSurface.worldCoupled: fsCorrWorld else: fsCorrFace)
  f.fsReconcile(gravity)
  f.freeSurface.gravity = gravity
  f.buildFaceMasks()
  for b in 0 ..< f.freeSurface.bodies.len:
    f.freeSurface.bodies[b].pressureAcc = default(array[6, float64])
    f.freeSurface.bodies[b].correctionAcc = default(array[6, float64])

  var remaining = float64(total)
  var used = 0
  while remaining > 0.0:
    if used > 0 and f.freeSurface.ledger != 0.0:
      f.fsReconcile(gravity)
    f.fsClassify()
    f.buildFaceMasks()
    # Classify extrapolation band before measuring CFL, without changing velocities:
    # save velocities, extrapolate a measurement copy is unnecessary; extrapolate and restore.
    for a in 0 .. 2:
      fsCopy(f.freeSurface.saved[a], compArr(f, a))
    f.fsExtrapolate(gravity)
    let dtLim = f.fsCfl(gravity)
    for a in 0 .. 2:
      for fi in 0 ..< f.freeSurface.saved[a].len:
        compArr(f, a)[fi] = f.freeSurface.saved[a][fi]
    var n = 1
    if remaining > dtLim:
      let ratio = ceil(remaining / dtLim)
      if ratio != ratio or ratio > float64(f.cfg.maxSubsteps):
        f.fsFail(cstring("freeSurface.cfl"))
      n = int(ratio)
    if used + n > f.cfg.maxSubsteps:
      f.fsFail(cstring("freeSurface.cfl"))
    var dt = T(remaining / float64(n))
    if n == 1: dt = T(remaining)
    # Avoid exceeding the limit through upward rounding to T.
    if float64(dt) > dtLim and n > 1:
      dt = T(remaining / float64(n)) 
    if not isFiniteBits(dt) or dt <= T(0):
      f.fsFail(cstring("freeSurface.cfl"))

    let nb = (if coupled: f.twoWay.len else: 0)
    if coupled and nb > 0:
      f.buildTwoWayCouplings()
      if f.velScratch.len != nb: f.velScratch.setLen(nb)
      for b in 0 ..< nb: f.velScratch[b] = f.twoWay[b].vel

    f.fsExtrapolate(gravity)
    f.fsAdvect(dt, gravity)
    if nb > 0:
      f.fsFixed(gravity, f.couplings.toOpenArray(0, nb - 1), f.velScratch.toOpenArray(0, nb - 1))
    else:
      f.buildFaceMasks()
      f.applyFixedFaces()
      for a in 0 .. 2:
        if f.fsFlat(a, gravity):
          for fi in 0 ..< compArr(f, a).len: compArr(f, a)[fi] = T(0)
    f.fsClassify()
    if nb > 0:
      f.buildTwoWayCouplings()
      f.fsProjection(dt, f.couplings.toOpenArray(0, nb - 1), f.velScratch.toOpenArray(0, nb - 1),
                     gravity, mode)
      for b in 0 ..< nb:
        f.twoWay[b].vel = f.velScratch[b]
        f.faceVel[b] = f.velScratch[b]
        var jp: array[6, T]
        if f.freeSurface.stats.activeCells > 0 and f.couplings[b].faces.len > 0:
          jp = f.couplings[b].gatherWrench(f.p)
        for q in 0 .. 5:
          f.freeSurface.bodies[b].pressureAcc[q] += float64(dt) * float64(f.cfg.fluidDensity) * float64(jp[q])
          f.freeSurface.bodies[b].correctionAcc[q] += float64(dt) * float64(f.freeSurface.bodies[b].correction[q])
    else:
      var emptyBodies: seq[BodyCoupling[T]]
      var emptyVel: seq[array[6, T]]
      discard emptyBodies
      discard emptyVel
      f.fsProjection(dt, f.couplings.toOpenArray(0, -1), f.velScratch.toOpenArray(0, -1),
                     gravity, fsCorrNone)
    f.fsExtrapolate(gravity)
    f.fsTransport(dt)
    f.fsClassify()
    f.time += dt
    inc used
    if n == 1:
      remaining = 0.0
    else:
      remaining -= float64(dt)
  f.fsStoreHistory()
  f.buildFaceMasks()
  if coupled and f.twoWay.len > 0:
    f.buildTwoWayCouplings()
    var faces = 0
    for b in 0 ..< f.twoWay.len:
      faces += f.couplings[b].faces.len
      let inv = 1.0 / float64(total)
      var pr, co: array[6, T]
      for q in 0 .. 5:
        pr[q] = T(f.freeSurface.bodies[b].pressureAcc[q] * inv)
        co[q] = T(f.freeSurface.bodies[b].correctionAcc[q] * inv)
      f.freeSurface.bodies[b].meanPressure[0] = pr[0]
      f.freeSurface.bodies[b].meanPressure = pr
      f.freeSurface.bodies[b].meanCorrection = co
      f.twoWay[b].force = vec3(pr[0] + co[0], pr[1] + co[1], pr[2] + co[2])
      f.twoWay[b].torque = vec3(pr[3] + co[3], pr[4] + co[4], pr[5] + co[5])
    f.freeSurface.stats.couplingFaces = faces
  f.stats.substeps = used
  f.stats.maxSpeed = f.maxFaceSpeed()
  f.stats.maxDivergenceH = f.freeSurface.stats.projectedDivergence * f.cfg.h
  f.fsRefreshStats()
  let issue = f.fsStateIssue(true)
  if issue.fault != nfNone:
    f.fsFail(issue.field, issue.fault)

proc fsRaiseRestored[T](f: var EulerianFluid[T]; d: NumericalDiagnostic) {.noinline, noreturn.} =
  f.fsRestoreBackup()
  var dd = d
  dd.rollback = nrRestored
  raiseNumerical(dd)

proc fsRun[T](f: var EulerianFluid[T]; total: T; gravity: Vec3[T]; coupled, userOnly, worldTx: bool) =
  fsCheckDt(total)
  let nb = f.twoWay.len
  if coupled and nb > 0: f.fsSyncBodies()
  var savedStats = f.stats
  if not worldTx: f.fsSaveBackup()
  try:
    let issue = f.freeSurfaceSupportIssue(gravity)
    if issue != nil:
      raiseNumerical(numericalDiagnostic(nfOutOfRange, npPreStep, nsEulerian, f.freeSurface.fluidIndex, issue))
    let stateIssue = f.fsStateIssue(false)
    if stateIssue.fault != nfNone:
      raiseNumerical(numericalDiagnostic(stateIssue.fault, npPreStep, nsEulerian, f.freeSurface.fluidIndex, stateIssue.field))
    if userOnly:
      f.resetCellsFromUser()
      for c in 0 ..< f.solidOwner.len: f.solidOwner[c] = -1
      for c in 0 ..< f.freeSurface.keys.len: f.freeSurface.keys[c] = 0
      f.freeSurface.movingSpeed = T(0)
      f.freeSurface.worldCoupled = false
    if not worldTx:
      for c in 0 ..< f.cellKind.len:
        if f.cellKind[c] != mg.cellSolid:
          f.freeSurface.solid[c] = 0
        elif f.userCellKind[c] == mg.cellSolid:
          f.freeSurface.solid[c] = 1
        else:
          f.freeSurface.solid[c] = 2
      if userOnly:
        for c in 0 ..< f.cellKind.len:
          f.freeSurface.solid[c] = (if f.userCellKind[c] == mg.cellSolid: 1'u8 else: 0'u8)
    if not worldTx: f.fsResetCallStats()
    f.fsStepCore(total, gravity, coupled)
    if not worldTx: f.freeSurface.backup[0].valid = false
  except NumericalError as e:
    if worldTx:
      raise e
    let d = e.diagnostic
    f.stats = savedStats
    f.fsRaiseRestored(d)

proc fsDispatch*[T: SomeFloat](f: var EulerianFluid[T]; total: T; gravity: Vec3[T]; kind: int) =
  ## kind 0: standalone user solids; 1: caller-supplied solids; 2: caller-supplied two-way solids.
  if kind == 0:
    f.fsRun(total, gravity, false, true, false)
  elif kind == 1:
    f.fsRun(total, gravity, false, false, false)
  else:
    f.fsRun(total, gravity, true, false, false)

proc fsWorldRun*[T: SomeFloat](f: var EulerianFluid[T]; total: T; gravity: Vec3[T]) =
  f.fsRun(total, gravity, f.twoWay.len > 0 and f.cfg.couplesRigidBodies, false, true)

proc fsHash[T](h: var StateHasher; f: EulerianFluid[T]) =
  if not f.freeSurface.enabled: return
  template s: untyped = f.freeSurface
  h.updateUint64(0x53373046524545'u64)
  h.update(s.config.cfl); h.update(s.config.activeThreshold)
  h.updateUint64(uint64(s.config.extrapolationLayers))
  h.updateUint64(uint64(ord(s.config.compressive)))
  h.updateUint64(uint64(ord(s.config.buoyancyCorrection)))
  h.updateUint64(uint64(ord(s.config.containBodies)))
  h.updateUint64(uint64(ord(s.config.wallMode)))
  h.updateUint64(uint64(ord(s.config.legacySweptScaling)))
  for x in s.c: h.update(x)
  for x in s.prevSolid: h.updateUint64(uint64(x))
  for x in s.prevKeys: h.updateUint64(x)
  h.updateUint64(uint64(ord(s.rasterValid)))
  h.update(s.ledger)
  h.updateUint64(uint64(cast[uint32](int32(s.anchor))))
  h.update(s.initialVolume); h.update(s.addedVolume)
  h.update(s.displaced); h.update(s.redistributed)
  h.update(s.previousDt)
  h.update(s.gravity)
  for b in s.bodies: h.updateUint64(uint64(ord(b.wet)))
