## Slice 70 — included by world.nim. World integration of free-surface liquid.

func fsIndex[T](w: PhysicsWorld[T]; fh: EulerianHandle): int =
  result = int(fh)
  if result < 0 or result >= w.eulerianFluids.len:
    raise newException(ValueError, "Eulerian free surface: invalid Eulerian handle")

func fsBodyIndex[T](w: PhysicsWorld[T]; body: BodyHandle): int =
  result = int(w.arena.denseIndex(body))
  if result < 0:
    raise newException(ValueError, "Eulerian free surface: invalid body handle")

proc fsPartCount[T](w: PhysicsWorld[T]; ib: int): int {.inline.} =
  case w.arena.sims[ib].colliderKind
  of ckConvex: 1
  of ckCompound:
    let ci = int(w.arena.sims[ib].staticColliderIdx)
    if ci >= 0 and ci < w.compounds.len: w.compounds[ci].children.len else: 0
  else: 0

proc fsPartShape[T](w: PhysicsWorld[T]; ib, ci: int): ptr ConvexShape[T] {.inline.} =
  if w.arena.sims[ib].colliderKind == ckConvex:
    result = cast[ptr ConvexShape[T]](unsafeAddr w.arena.sims[ib].shape)
  else:
    let c = int(w.arena.sims[ib].staticColliderIdx)
    result = cast[ptr ConvexShape[T]](unsafeAddr w.compounds[c].children[ci].shape)

proc fsPartPose[T](w: PhysicsWorld[T]; ib, ci: int): tuple[pos: Vec3[T], rot: Quat[T]] {.inline.} =
  let (bp, br, _) = liveBodyPoseForRod(w, ib)
  if w.arena.sims[ib].colliderKind == ckConvex: return (bp, br)
  let c = int(w.arena.sims[ib].staticColliderIdx)
  let xf = w.compounds[c].children[ci].localXf
  (bp + rotate(br, xf.translation), normalize(br * xf.rotation))

func fsAxisUnit[T](a: int; sign: T): Vec3[T] {.inline.} =
  case a
  of 0: vec3(sign, T(0), T(0))
  of 1: vec3(T(0), sign, T(0))
  else: vec3(T(0), T(0), sign)

func fsComp[T](v: Vec3[T]; a: int): T {.inline.} =
  case a
  of 0: v.x
  of 1: v.y
  else: v.z

proc fsAssign[T](v: var Vec3[T]; a: int; x: T) {.inline.} =
  case a
  of 0: v.x = x
  of 1: v.y = x
  else: v.z = x

proc fsSupport[T](shape: ConvexShape[T]; pos: Vec3[T]; rot: Quat[T]; a: int; sign: T): T {.inline.} =
  let d = rotate(conj(rot), fsAxisUnit[T](a, sign))
  fsComp(pos + rotate(rot, supportLocal(shape, d)), a)

proc fsShapeAabb[T](shape: ConvexShape[T]; pos: Vec3[T]; rot: Quat[T]): tuple[lo, hi: array[3, T]] =
  for a in 0 .. 2:
    result.lo[a] = fsSupport(shape, pos, rot, a, T(-1))
    result.hi[a] = fsSupport(shape, pos, rot, a, T(1))

proc fsBodyAabb[T](w: PhysicsWorld[T]; ib: int): tuple[lo, hi: array[3, T]] =
  for a in 0 .. 2:
    result.lo[a] = T(Inf)
    result.hi[a] = T(-Inf)
  let n = w.fsPartCount(ib)
  for ci in 0 ..< n:
    block:
      let fsShapePtr = w.fsPartShape(ib, ci)
      let fsPose = w.fsPartPose(ib, ci)
      let cp = fsPose.pos
      let cr = fsPose.rot
      template sh: ConvexShape[T] = fsShapePtr[]
      let bb = fsShapeAabb(sh, cp, cr)
      for a in 0 .. 2:
        result.lo[a] = min(result.lo[a], bb.lo[a])
        result.hi[a] = max(result.hi[a], bb.hi[a])
  if n == 0:
    let (bp, _, _) = liveBodyPoseForRod(w, ib)
    for a in 0 .. 2:
      result.lo[a] = fsComp(bp, a)
      result.hi[a] = fsComp(bp, a)

func fsGridCoord[T](f: EulerianFluid[T]; x: T; a: int): int =
  let n = [f.dims.nx, f.dims.ny, f.dims.nz][a]
  let g = floor((float64(x) - float64(fsComp(f.cfg.origin, a))) / float64(f.cfg.h))
  if f.dims.periodic[a]:
    if g != g or abs(g) > 1e15: return 0
    var m = g - floor(g / float64(n)) * float64(n)
    if m < 0: m += float64(n)
    return clamp(int(m), 0, n - 1)
  if g <= 0: return 0
  if g >= float64(n - 1): return n - 1
  int(g)

func fsCellQ[T](f: EulerianFluid[T]; q: array[3, int]): int {.inline.} =
  (q[2] * f.dims.ny + q[1]) * f.dims.nx + q[0]

func fsQCell[T](f: EulerianFluid[T]; c: int): array[3, int] {.inline.} =
  [c mod f.dims.nx, (c div f.dims.nx) mod f.dims.ny, c div (f.dims.nx * f.dims.ny)]

proc fsGeometryKind[T](sh: ConvexShape[T]): FreeSurfaceGeometryKind =
  case sh.kind
  of skSphere: fgSphere
  of skBox:
    if sh.convexRadius > T(0): fgSampled else: fgHull
  of skCapsule: fgSampled
  of skConvexHull:
    if sh.convexRadius <= T(0) and sh.vertices.len >= 4 and sh.vertices.len <= MaxHullVerts and
       sh.hullTris.len > 0 and sh.hullTris.len <= MaxHullFaces and 3 * sh.hullTris.len <= MaxFaceIndices:
      fgHull
    else: fgSampled

proc fsAddGeometry[T](f: var EulerianFluid[T]; sh: ConvexShape[T]; key: uint64; ci: int): int =
  var g = FreeSurfaceGeometry[T](kind: fsGeometryKind(sh), hullIndex: -1)
  if g.kind == fgHull:
    g.hullIndex = f.freeSurface.hulls.len
    if sh.kind == skBox:
      f.freeSurface.hulls.add makeBoxHull(sh.halfExtents.x, sh.halfExtents.y, sh.halfExtents.z)
    else:
      var vs = newSeq[MarVec3[T]](sh.vertices.len)
      for i, v in sh.vertices: vs[i] = marVec3(v.x, v.y, v.z)
      f.freeSurface.hulls.add makeHullFromTris(vs, sh.hullTris)
  result = f.freeSurface.geometry.len
  f.freeSurface.geometry.add g
  f.freeSurface.geometryKeys.add key
  f.freeSurface.geometryChild.add int32(ci)

proc fsPrepareGeometry[T](w: var PhysicsWorld[T]; fi: int) =
  ## Rebuilds geometry caches for registered bodies (registration, enabling or unregistration only).
  template f: untyped = w.eulerianFluids[fi]
  f.freeSurface.hulls.setLen(0)
  f.freeSurface.geometry.setLen(0)
  f.freeSurface.geometryKeys.setLen(0)
  f.freeSurface.geometryChild.setLen(0)
  for b in 0 ..< f.twoWay.len:
    let key = f.twoWay[b].key
    let ib = int(w.arena.denseIndex(twoWayHandle(key)))
    if ib < 0: continue
    for ci in 0 ..< w.fsPartCount(ib):
      if w.arena.sims[ib].colliderKind == ckConvex:
        discard fsAddGeometry(f, w.arena.sims[ib].shape, key, ci)
      else:
        let c = int(w.arena.sims[ib].staticColliderIdx)
        discard fsAddGeometry(f, w.compounds[c].children[ci].shape, key, ci)
  f.freeSurface.backup[0].worldBodies.setLen(f.twoWay.len)

proc fsEnsureGeometry[T](w: var PhysicsWorld[T]; fi: int) =
  ## Deleted bodies can leave cache entries; only missing registered bodies require rebuilding.
  template f: untyped = w.eulerianFluids[fi]
  for b in 0 ..< f.twoWay.len:
    let key = f.twoWay[b].key
    let ib = int(w.arena.denseIndex(twoWayHandle(key)))
    if ib < 0: continue
    let n = w.fsPartCount(ib)
    if n == 0: continue
    var found = false
    for g in 0 ..< f.freeSurface.geometryKeys.len:
      if f.freeSurface.geometryKeys[g] == key:
        found = true
        break
    if not found:
      w.fsPrepareGeometry(fi)
      return

func fsElevationCoord[T](f: EulerianFluid[T]; elevation: T; axis: int; dir: int): T =
  if dir > 0: fsComp(f.cfg.origin, axis) + elevation
  else: fsComp(f.cfg.origin, axis) + T([f.dims.nx, f.dims.ny, f.dims.nz][axis]) * f.cfg.h - elevation

proc fsColumnTop[T](f: EulerianFluid[T]; q0: array[3, int]; axis, dir: int): tuple[found: bool, level: T] =
  let n = [f.dims.nx, f.dims.ny, f.dims.nz][axis]
  let thr = f.freeSurface.config.activeThreshold
  var q = q0
  for k in countdown(n - 1, 0):
    q[axis] = (if dir > 0: k else: n - 1 - k)
    let c = f.fsCellQ(q)
    if f.cellKind[c] != cellSolid and f.freeSurface.c[c] > thr:
      var level = (T(k) + f.freeSurface.c[c]) * f.cfg.h
      if f.freeSurface.c[c] >= T(0.999) and k + 1 < n:
        q[axis] = (if dir > 0: k + 1 else: n - 2 - k)
        let up = f.fsCellQ(q)
        if f.cellKind[up] != cellSolid and f.freeSurface.c[up] <= thr:
          level += f.freeSurface.c[up] * f.cfg.h
      return (true, level)
  (false, T(0))

proc fsSealedDomain[T](f: EulerianFluid[T]): bool =
  var active = false
  let n = [f.dims.nx, f.dims.ny, f.dims.nz]
  let thr = f.freeSurface.config.activeThreshold
  for c in 0 ..< f.cellKind.len:
    if f.cellKind[c] == cellSolid or f.freeSurface.c[c] <= thr: continue
    active = true
    let q = f.fsQCell(c)
    for d in 0 ..< 6:
      let a = d div 2
      var r = q
      r[a] += (if d mod 2 == 0: -1 else: 1)
      if r[a] < 0 or r[a] >= n[a]:
        if not f.dims.periodic[a]: continue
        r[a] = (r[a] + n[a]) mod n[a]
      let t = f.fsCellQ(r)
      if f.cellKind[t] != cellSolid and f.freeSurface.c[t] <= thr: return false
  active

proc fsLocalLevel[T](w: PhysicsWorld[T]; fi, ib: int): tuple[found: bool, level: T] =
  ## Local surface elevation (m above the floor) around a body.
  template f: untyped = w.eulerianFluids[fi]
  let gravity = w.cfg.gravity
  let (axis, dir) = fsUp(gravity)
  let (ha, hb) = fsHorizontal(axis)
  let n = [f.dims.nx, f.dims.ny, f.dims.nz]
  if f.freeSurface.stats.sealedComponents > 0 and f.fsSealedDomain():
    return (true, T(n[axis]) * f.cfg.h)
  let (com, _, _) = liveBodyPoseForRod(w, ib)
  let bb = w.fsBodyAabb(ib)
  var start: array[3, int]
  for a in 0 .. 2: start[a] = f.fsGridCoord(fsComp(com, a), a)
  var sum = T(0)
  var count = 0
  for d in 0 ..< 4:
    let a = (if d < 2: ha else: hb)
    let sg = (if d mod 2 == 0: -1 else: 1)
    var q = start
    for step in 1 .. n[a]:
      var raw = start[a] + sg * step
      var idx = raw
      if idx < 0 or idx >= n[a]:
        if not f.dims.periodic[a]: break
        idx = ((idx mod n[a]) + n[a]) mod n[a]
      let center = fsComp(f.cfg.origin, a) + (T(raw) + T(0.5)) * f.cfg.h
      let beyond = (if sg < 0: center < bb.lo[a] else: center > bb.hi[a])
      if not beyond: continue
      q[a] = idx
      let top = f.fsColumnTop(q, axis, dir)
      if top.found:
        sum += top.level
        inc count
      break
  if count > 0: return (true, sum / T(count))

  # Fallback: active liquid cells touching this body's owned cells.
  let key = twoWayKey(w.arena.sims[ib].handle)
  var owner = -1
  for b in 0 ..< f.twoWay.len:
    if f.twoWay[b].key == key: owner = b
  if owner >= 0 and f.solidOwner.len == f.cellKind.len:
    for cf in f.couplings[owner].faces:
      let c = int(cf.cell)
      if f.cellKind[c] != cellSolid and f.freeSurface.c[c] > f.freeSurface.config.activeThreshold:
        let top = f.fsColumnTop(f.fsQCell(c), axis, dir)
        if top.found:
          sum += top.level
          inc count
  if count > 0: return (true, sum / T(count))
  (false, T(0))

proc fsSampledSubmerged[T](sh: ConvexShape[T]; pos: Vec3[T]; rot: Quat[T];
                           axis, dir: int; plane: T): SubmergedProps[T] =
  ## Midpoint vertical lines over the horizontal bounding box of a convex shape.
  let bb = fsShapeAabb(sh, pos, rot)
  let (ha, hb) = fsHorizontal(axis)
  let la = float64(bb.hi[ha]) - float64(bb.lo[ha])
  let lb = float64(bb.hi[hb]) - float64(bb.lo[hb])
  let lv = float64(bb.hi[axis]) - float64(bb.lo[axis])
  if la <= 0.0 or lb <= 0.0 or lv <= 0.0: return
  const m = 12
  let area = la * lb / float64(m * m)
  var vol = 0.0
  var mom = [0.0, 0.0, 0.0]
  template point(a, b, v: float64): Vec3[T] =
    block:
      var p = vec3(T(0), T(0), T(0))
      fsAssign(p, ha, T(a))
      fsAssign(p, hb, T(b))
      fsAssign(p, axis, T(v))
      p
  for i in 0 ..< m:
    let a = float64(bb.lo[ha]) + (float64(i) + 0.5) * la / float64(m)
    for j in 0 ..< m:
      let b = float64(bb.lo[hb]) + (float64(j) + 0.5) * lb / float64(m)
      var l = float64(bb.lo[axis])
      var r = float64(bb.hi[axis])
      for _ in 0 ..< 40:
        let m1 = l + (r - l) / 3.0
        let m2 = r - (r - l) / 3.0
        if convexShapeSdfWorld(sh, pos, rot, point(a, b, m1)).phi <
           convexShapeSdfWorld(sh, pos, rot, point(a, b, m2)).phi:
          r = m2
        else:
          l = m1
      let mid = 0.5 * (l + r)
      if convexShapeSdfWorld(sh, pos, rot, point(a, b, mid)).phi > T(0): continue
      var lo = float64(bb.lo[axis])
      if convexShapeSdfWorld(sh, pos, rot, point(a, b, lo)).phi > T(0):
        var inside = mid
        for _ in 0 ..< 40:
          let mm = 0.5 * (lo + inside)
          if convexShapeSdfWorld(sh, pos, rot, point(a, b, mm)).phi <= T(0): inside = mm
          else: lo = mm
        lo = inside
      var hi = float64(bb.hi[axis])
      if convexShapeSdfWorld(sh, pos, rot, point(a, b, hi)).phi > T(0):
        var inside = mid
        for _ in 0 ..< 40:
          let mm = 0.5 * (hi + inside)
          if convexShapeSdfWorld(sh, pos, rot, point(a, b, mm)).phi <= T(0): inside = mm
          else: hi = mm
        hi = inside
      if dir > 0: hi = min(hi, float64(plane))
      else: lo = max(lo, float64(plane))
      if hi > lo:
        let v = (hi - lo) * area
        vol += v
        mom[ha] += v * a
        mom[hb] += v * b
        mom[axis] += v * 0.5 * (lo + hi)
  if vol > 0.0:
    result.volume = T(vol)
    result.cb = marVec3(T(mom[0] / vol), T(mom[1] / vol), T(mom[2] / vol))


proc fsSubmergedWith[T](w: PhysicsWorld[T]; fi, ib: int; level: T;
                        scratch: var MarineScratch[T]): tuple[volume: T, center: Vec3[T]] =
  ## Geometric submerged volume. Overlapping children of a compound body are counted separately.
  template f: untyped = w.eulerianFluids[fi]
  let (axis, dir) = fsUp(w.cfg.gravity)
  let plane = f.fsElevationCoord(level, axis, dir)
  let normal = fsAxisUnit[T](axis, T(dir))
  let nPlane = marVec3(normal.x, normal.y, normal.z)
  let dPlane = T(dir) * plane
  let key = twoWayKey(w.arena.sims[ib].handle)
  var acc = default(SubmergedProps[T])
  var first = true
  for ci in 0 ..< w.fsPartCount(ib):
    block:
      let fsShapePtr = w.fsPartShape(ib, ci)
      let fsPose = w.fsPartPose(ib, ci)
      let cp = fsPose.pos
      let cr = fsPose.rot
      template sh: ConvexShape[T] = fsShapePtr[]
      var part = default(SubmergedProps[T])
      let kind = fsGeometryKind(sh)
      case kind
      of fgSphere:
        part = computeAnalyticSphereSubmergedProps(marVec3(cp.x, cp.y, cp.z), sh.radius, nPlane, dPlane)
      of fgHull:
        var hi = -1
        for g in 0 ..< f.freeSurface.geometry.len:
          if f.freeSurface.geometryKeys[g] == key and f.freeSurface.geometryChild[g] == int32(ci) and
             f.freeSurface.geometry[g].kind == fgHull:
            hi = f.freeSurface.geometry[g].hullIndex
            break
        let q = marQuat(cr.x, cr.y, cr.z, cr.w)
        let p = marVec3(cp.x, cp.y, cp.z)
        if hi >= 0:
          part = computeSubmergedProps(f.freeSurface.hulls[hi], q, p, nPlane, dPlane, scratch)
        else:
          # Unregistered bodies queried by the public API have no registration-time cache.
          var tmp = newSeq[HullMesh[T]](1)
          if sh.kind == skBox:
            tmp[0] = makeBoxHull(sh.halfExtents.x, sh.halfExtents.y, sh.halfExtents.z)
          else:
            var vs = newSeq[MarVec3[T]](sh.vertices.len)
            for i, v in sh.vertices: vs[i] = marVec3(v.x, v.y, v.z)
            tmp[0] = makeHullFromTris(vs, sh.hullTris)
          part = computeSubmergedProps(tmp[0], q, p, nPlane, dPlane, scratch)
      of fgSampled:
        part = fsSampledSubmerged(sh, cp, cr, axis, dir, plane)
      if part.volume > T(0):
        if first:
          acc = part
          first = false
        else:
          acc = combineSubmergedProps(acc, part)
  if acc.volume <= T(0):
    let (com, _, _) = liveBodyPoseForRod(w, ib)
    return (T(0), com)
  (acc.volume, vec3(acc.cb.x, acc.cb.y, acc.cb.z))

func eulerianSubmergedVolume*[T: SomeFloat](w: PhysicsWorld[T]; fh: EulerianHandle;
                                            body: BodyHandle): tuple[volume: T, center: Vec3[T]] =
  ## Geometric volume of any body below the local liquid surface, and that volume's centre.
  ## Overlapping compound children are counted separately.
  let fi = w.fsIndex(fh)
  let ib = w.fsBodyIndex(body)
  let (com, _, _) = liveBodyPoseForRod(w, ib)
  if not w.eulerianFluids[fi].freeSurface.enabled: return (T(0), com)
  let lv = w.fsLocalLevel(fi, ib)
  if not lv.found: return (T(0), com)
  var scratch = newSeq[MarineScratch[T]](1)
  fsSubmergedWith(w, fi, ib, lv.level, scratch[0])

func eulerianFluidCorrectionWrench*[T: SomeFloat](w: PhysicsWorld[T]; fh: EulerianHandle;
                                                  body: BodyHandle): tuple[force, torque: Vec3[T]] =
  ## Correction portion of the mean free-surface wrench during the last fluid call.
  let fi = w.fsIndex(fh)
  discard w.fsBodyIndex(body)
  let key = twoWayKey(body)
  if w.eulerianFluids[fi].freeSurface.enabled:
    for b in w.eulerianFluids[fi].freeSurface.bodies:
      if b.key == key:
        let c = b.meanCorrection
        return (vec3(c[0], c[1], c[2]), vec3(c[3], c[4], c[5]))
  (zeroVec3[T](), zeroVec3[T]())

proc fsMarkShape[T](f: var EulerianFluid[T]; shape: ConvexShape[T]; cp, bp: Vec3[T]; cr: Quat[T];
                    linV, angV: Vec3[T]; code: uint8; key: uint64; owner: int32; fillOnly = false) =
  let bb = fsShapeAabb(shape, cp, cr)
  let n = [f.dims.nx, f.dims.ny, f.dims.nz]
  var lo, hi: array[3, int]
  for a in 0 .. 2:
    let l = floor((float64(bb.lo[a]) - float64(fsComp(f.cfg.origin, a))) / float64(f.cfg.h))
    let u = floor((float64(bb.hi[a]) - float64(fsComp(f.cfg.origin, a))) / float64(f.cfg.h))
    if u < 0.0 or l >= float64(n[a]) or l != l or u != u: return
    lo[a] = int(max(0.0, l))
    hi[a] = int(min(float64(n[a] - 1), u))
  for k in lo[2] .. hi[2]:
    for j in lo[1] .. hi[1]:
      for i in lo[0] .. hi[0]:
        let c = f.dims.cellIndex(i, j, k)
        if f.userCellKind[c] == cellSolid: continue
        if owner >= 0 and f.cellKind[c] == cellSolid and not fillOnly: continue
        let x = f.cellCenter(i, j, k)
        if convexShapeSdfWorld(shape, cp, cr, x).phi < T(0):
          if fillOnly:
            f.freeSurface.fillMask[c] = 1
          else:
            f.cellKind[c] = cellSolid
            f.solidVel[c] = linV + cross(angV, x - bp)
            f.density[c] = T(0)
            f.freeSurface.solid[c] = code
            f.freeSurface.keys[c] = key + 1'u64
            f.solidOwner[c] = owner

proc fsIsWall[T](w: PhysicsWorld[T]; fi, ib: int): bool =
  ## Slice 73: generated wall bodies lie outside the domain and are never rasterized.
  let s = w.eulerianFluids[fi].freeSurface
  if not s.hasWalls: return false
  for k in s.wallKeys:
    if k != 0'u64 and int(w.arena.denseIndex(twoWayHandle(k))) == ib: return true
  false

proc fsRasterBody[T](w: var PhysicsWorld[T]; fi, ib: int; owner: int32; fillOnly = false): T =
  template f: untyped = w.eulerianFluids[fi]
  let kind = w.arena.sims[ib].kind
  let moving = kind == btDynamic or kind == btKinematic
  let linV = (if moving: w.arena.states[ib].linVel else: zeroVec3[T]())
  let angV = (if moving: w.arena.states[ib].angVel else: zeroVec3[T]())
  let (bp, _, _) = liveBodyPoseForRod(w, ib)
  let key = twoWayKey(w.arena.sims[ib].handle)
  let code = (if moving: 2'u8 else: 1'u8)
  var radius = T(0)
  for ci in 0 ..< w.fsPartCount(ib):
    block:
      let fsShapePtr = w.fsPartShape(ib, ci)
      let fsPose = w.fsPartPose(ib, ci)
      let cp = fsPose.pos
      let cr = fsPose.rot
      template sh: ConvexShape[T] = fsShapePtr[]
      f.fsMarkShape(sh, cp, bp, cr, linV, angV, code, key, owner, fillOnly)
      radius = max(radius, length(cp - bp) + granularShapeBound(sh))
  if moving:
    result = length(linV) + length(angV) * radius

proc fsRasterize[T](w: var PhysicsWorld[T]; fi: int) =
  template f: untyped = w.eulerianFluids[fi]
  let nB = w.arena.len
  f.resetCellsFromUser()
  f.ensureTwoWayStorage()
  if f.denseToTwoWay.len != nB: f.denseToTwoWay.setLen(nB)
  for i in 0 ..< nB: f.denseToTwoWay[i] = -1
  let two = (if f.cfg.couplesRigidBodies: f.twoWay.len else: 0)
  for b in 0 ..< two:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d >= 0 and f.denseToTwoWay[d] < 0: f.denseToTwoWay[d] = int32(b)
  for c in 0 ..< f.cellKind.len:
    f.solidOwner[c] = -1
    f.freeSurface.keys[c] = 0
    f.freeSurface.solid[c] = (if f.userCellKind[c] == cellSolid: 1'u8 else: 0'u8)
  var speed = T(0)
  if f.cfg.couplesRigidBodies:
    for ib in 0 ..< nB:
      if w.arena.sims[ib].isSensor or f.denseToTwoWay[ib] >= 0 or w.fsIsWall(fi, ib): continue
      speed = max(speed, w.fsRasterBody(fi, ib, -1))
    for b in 0 ..< two:
      let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
      if d < 0: continue
      speed = max(speed, w.fsRasterBody(fi, d, int32(b)))
  f.freeSurface.movingSpeed = speed

proc fsMinWidth[T](w: PhysicsWorld[T]; ib: int): T =
  ## Lower bound on the body's minimum width over all orientations (exact for spheres, boxes and
  ## capsules; 0 for hulls and compounds, which are then never rejected by the width guard).
  if w.arena.sims[ib].colliderKind != ckConvex: return T(0)
  let sh = w.arena.sims[ib].shape
  case sh.kind
  of skSphere: T(2) * (sh.radius + sh.convexRadius)
  of skBox: T(2) * (min(sh.halfExtents.x, min(sh.halfExtents.y, sh.halfExtents.z)) + sh.convexRadius)
  of skCapsule: T(2) * (sh.capsuleRadius + sh.convexRadius)
  of skConvexHull: T(0)

proc fsContain[T](w: var PhysicsWorld[T]; fi: int) =
  template f: untyped = w.eulerianFluids[fi]
  if not f.freeSurface.config.containBodies or not f.cfg.couplesRigidBodies: return
  # Slice 75 (Note 299 F1): with contact walls the clamp only recovers genuine escapes; small overshoots
  # are left to the soft wall contacts (the full clamp fought them and made resting bodies chatter).
  let escapeOnly = f.freeSurface.config.wallMode == fwContact and f.freeSurface.hasWalls and
                   f.freeSurface.config.containToleranceCells >= T(0)
  let tau = max(f.freeSurface.config.containToleranceCells, T(0)) * f.cfg.h
  for b in 0 ..< f.twoWay.len:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d < 0 or w.arena.sims[d].kind != btDynamic: continue
    let n = [f.dims.nx, f.dims.ny, f.dims.nz]
    for a in 0 .. 2:
      if f.dims.periodic[a]: continue
      let bb = w.fsBodyAabb(d)
      let lo = fsComp(f.cfg.origin, a)
      let hi = lo + T(n[a]) * f.cfg.h
      if bb.hi[a] - bb.lo[a] > hi - lo:
        # Slice 73: fail only when the body cannot fit in any orientation; otherwise centre it on
        # this axis and leave orientation to the wall contacts.
        if w.fsMinWidth(d) > hi - lo:
          raiseNumerical(numericalDiagnostic(nfOutOfRange, npPostStep, nsEulerian, fi, cstring("freeSurface.wall")))
        let centre = T(0.5) * (lo + hi) - T(0.5) * (bb.lo[a] + bb.hi[a])
        if w.arena.isSleeping(d): w.wakeIslandOf(d)
        fsAssign(w.arena.sims[d].pos, a, fsComp(w.arena.sims[d].pos, a) + centre)
        inc f.freeSurface.stats.wallContacts
        continue
      var shift = T(0)
      if bb.lo[a] < lo:
        shift = lo - bb.lo[a]
      elif bb.hi[a] > hi:
        shift = hi - bb.hi[a]
      if escapeOnly and abs(shift) <= tau: continue
      if shift != T(0):
        if w.arena.isSleeping(d): w.wakeIslandOf(d)
        fsAssign(w.arena.states[d].deltaPos, a, fsComp(w.arena.states[d].deltaPos, a) + shift)
        # If rounding leaves a residual penetration, correct the committed base position as well.
        let now = w.fsBodyAabb(d)
        if now.lo[a] < lo or now.hi[a] > hi:
          let fix = (if now.lo[a] < lo: lo - now.lo[a] else: hi - now.hi[a])
          fsAssign(w.arena.sims[d].pos, a, fsComp(w.arena.sims[d].pos, a) + fix)
        let v = fsComp(w.arena.states[d].linVel, a)
        if (shift > T(0) and v < T(0)) or (shift < T(0) and v > T(0)):
          fsAssign(w.arena.states[d].linVel, a, T(0))
        inc f.freeSurface.stats.wallContacts
      elif not escapeOnly:
        if bb.lo[a] == lo and fsComp(w.arena.states[d].linVel, a) < T(0):
          fsAssign(w.arena.states[d].linVel, a, T(0))
        elif bb.hi[a] == hi and fsComp(w.arena.states[d].linVel, a) > T(0):
          fsAssign(w.arena.states[d].linVel, a, T(0))

proc fsPredict[T](w: var PhysicsWorld[T]; fi: int; h: T) =
  template f: untyped = w.eulerianFluids[fi]
  w.fsEnsureGeometry(fi)
  let rho = f.cfg.fluidDensity
  let angular = f.freeSurface.config.angularPredictor and f.freeSurface.config.wallMode == fwContact and
                f.freeSurface.config.containToleranceCells >= T(0)
  for b in 0 ..< f.twoWay.len:
    f.twoWay[b].preOn = false
    f.twoWay[b].preDv = zeroVec3[T]()
    let rec = b < f.freeSurface.bodies.len and f.freeSurface.bodies[b].key == f.twoWay[b].key
    if rec:
      f.freeSurface.bodies[b].preDwOn = false
      f.freeSurface.bodies[b].preDw = default(array[3, T])
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d < 0 or w.arena.sims[d].kind != btDynamic or w.arena.isSleeping(d):
      if rec: f.freeSurface.bodies[b].prevKickW = default(array[3, T])
      continue
    let lv = w.fsLocalLevel(fi, d)
    if not lv.found: continue
    let sub = fsSubmergedWith(w, fi, d, lv.level, f.freeSurface.marine[0])
    if sub.volume == T(0): continue
    let q = rho * sub.volume * w.arena.states[d].invMass
    let gs = w.arena.sims[d].gravityScale
    let aF = (gs - q) / (T(1) + T(0.5) * q)
    let dv = (w.cfg.gravity * (aF - gs)) * h
    w.arena.states[d].linVel = w.arena.states[d].linVel + dv
    f.twoWay[b].preDv = dv
    f.twoWay[b].preOn = true
    if angular and rec:
      # Slice 75 (Note 299 F2): the contact solve sees the expected fluid angular kick; the fluid hook
      # removes it again before the coupled solve, as for preDv. Bodies heavier than the displaced liquid
      # (q <= 1) use the full kick; lighter ones keep the linear term's added-mass guard 1/(1 + 0.5 q).
      let k = f.freeSurface.bodies[b].prevKickW
      let r = (if q <= T(1): T(1) else: T(1) / (T(1) + T(0.5) * q))
      let dw = vec3(k[0] * r, k[1] * r, k[2] * r)
      w.arena.states[d].angVel = w.arena.states[d].angVel + dw
      f.freeSurface.bodies[b].preDw = [dw.x, dw.y, dw.z]
      f.freeSurface.bodies[b].preDwOn = true

proc fsPrepareCorrections[T](w: var PhysicsWorld[T]; fi: int) =
  template f: untyped = w.eulerianFluids[fi]
  let g = w.cfg.gravity
  let (axis, dir) = fsUp(g)
  let h = f.cfg.h
  let rho = f.cfg.fluidDensity
  for b in 0 ..< f.twoWay.len:
    f.freeSurface.bodies[b].voxelCorrection = default(array[6, T])
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d < 0 or not f.freeSurface.config.buoyancyCorrection: continue
    if g.x == T(0) and g.y == T(0) and g.z == T(0): continue
    let lv = w.fsLocalLevel(fi, d)
    if not lv.found: continue
    let geo = fsSubmergedWith(w, fi, d, lv.level, f.freeSurface.marine[0])
    var vv = 0.0
    var vm = [0.0, 0.0, 0.0]
    for c in 0 ..< f.cellKind.len:
      if f.cellKind[c] != cellSolid or f.solidOwner[c] != int32(b): continue
      let q = f.fsQCell(c)
      let k = (if dir > 0: q[axis] else: [f.dims.nx, f.dims.ny, f.dims.nz][axis] - 1 - q[axis])
      let frac = clamp((float64(lv.level) - float64(k) * float64(h)) / float64(h), 0.0, 1.0)
      if frac <= 0.0: continue
      let vol = frac * float64(h) * float64(h) * float64(h)
      let cc = f.cellCenter(q[0], q[1], q[2])
      let elev = (float64(k) + 0.5 * frac) * float64(h)
      for a in 0 .. 2:
        let x = (if a == axis: float64(f.fsElevationCoord(T(elev), axis, dir)) else: float64(fsComp(cc, a)))
        vm[a] += vol * x
      vv += vol
    let com = f.twoWay[b].com
    let fg = g * (-rho * geo.volume)
    let fv = g * (-rho * T(vv))
    var tq = cross(geo.center - com, fg)
    if vv > 0.0:
      let cvox = vec3(T(vm[0] / vv), T(vm[1] / vv), T(vm[2] / vv))
      tq = tq - cross(cvox - com, fv)
    let force = fg - fv
    f.freeSurface.bodies[b].voxelCorrection = [force.x, force.y, force.z, tq.x, tq.y, tq.z]

proc fsBodyWet[T](f: EulerianFluid[T]; b: int): tuple[wet: bool, speed: T] =
  if f.solidOwner.len != f.cellKind.len: return
  let n = [f.dims.nx, f.dims.ny, f.dims.nz]
  for c in 0 ..< f.cellKind.len:
    if f.cellKind[c] != cellSolid or f.solidOwner[c] != int32(b): continue
    let q = f.fsQCell(c)
    for d in 0 ..< 6:
      let a = d div 2
      var r = q
      r[a] += (if d mod 2 == 0: -1 else: 1)
      if r[a] < 0 or r[a] >= n[a]:
        if not f.dims.periodic[a]: continue
        r[a] = (r[a] + n[a]) mod n[a]
      let t = f.fsCellQ(r)
      if f.cellKind[t] == cellFluid:
        result.wet = true
        let v = f.sampleVelocity(f.cellCenter(r[0], r[1], r[2]))
        result.speed = max(result.speed, length(v))

proc fsWorldCore[T](w: var PhysicsWorld[T]; fi: int; h: T) =
  template f: untyped = w.eulerianFluids[fi]
  let issue = f.freeSurfaceSupportIssue(w.cfg.gravity)
  if issue != nil:
    raiseNumerical(numericalDiagnostic(nfOutOfRange, npPreStep, nsEulerian, fi, issue))
  w.fsContain(fi)
  let two = (if f.cfg.couplesRigidBodies: f.twoWay.len else: 0)
  for b in 0 ..< f.twoWay.len:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d >= 0 and f.twoWay[b].preOn:
      w.arena.states[d].linVel = w.arena.states[d].linVel - f.twoWay[b].preDv
    f.twoWay[b].preOn = false
    f.twoWay[b].preDv = zeroVec3[T]()
    if b < f.freeSurface.bodies.len and f.freeSurface.bodies[b].preDwOn:
      let p = f.freeSurface.bodies[b].preDw
      if d >= 0: w.arena.states[d].angVel = w.arena.states[d].angVel - vec3(p[0], p[1], p[2])
      f.freeSurface.bodies[b].preDwOn = false
      f.freeSurface.bodies[b].preDw = default(array[3, T])

  w.fsRasterize(fi)
  f.freeSurface.worldCoupled = true
  for b in 0 ..< two:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d < 0:
      f.couplings[b].invMass = T(0)
      for q in 0 .. 8: f.couplings[b].invInertiaWorld[q] = T(0)
      f.twoWay[b].vel = default(array[6, T])
      f.faceVel[b] = default(array[6, T])
      continue
    let (bp, _, _) = liveBodyPoseForRod(w, d)
    f.twoWay[b].com = bp
    f.couplings[b].invMass = w.arena.states[d].invMass
    let m = w.arena.sims[d].invInertiaWorld
    for r in 0 .. 2:
      for c in 0 .. 2:
        f.couplings[b].invInertiaWorld[3*r+c] = (if r == 0: m.cols[c].x elif r == 1: m.cols[c].y else: m.cols[c].z)
    let lv = w.arena.states[d].linVel
    let av = w.arena.states[d].angVel
    f.twoWay[b].vel = [lv.x, lv.y, lv.z, av.x, av.y, av.z]
    f.faceVel[b] = f.twoWay[b].vel
    f.preVel[b] = f.twoWay[b].vel

  # Reconcile occupancy before computing corrections on the resulting liquid surface.
  f.fsReconcile(w.cfg.gravity)
  if two > 0:
    f.buildTwoWayCouplings()
    w.fsPrepareCorrections(fi)

  f.fsWorldRun(h, w.cfg.gravity)

  let wakeThr = w.sleepCfg.maxMovement * h
  for b in 0 ..< two:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d < 0:
      f.freeSurface.bodies[b].wet = false
      f.freeSurface.bodies[b].prevKickW = default(array[3, T])
      continue
    let wet = f.fsBodyWet(b)
    let old = f.preVel[b]
    let nv = f.twoWay[b].vel
    let dv = vec3(nv[0] - old[0], nv[1] - old[1], nv[2] - old[2])
    let dw = vec3(nv[3] - old[3], nv[4] - old[4], nv[5] - old[5])
    if w.arena.isSleeping(d):
      let rad = granularShapeBound(w.arena.sims[d].shape)
      let newContact = not f.freeSurface.bodies[b].wet and wet.wet and wet.speed > w.sleepCfg.maxMovement
      if length(dv) + length(dw) * rad > wakeThr or newContact:
        w.wakeIslandOf(d)
      else:
        f.twoWay[b].vel = old
        f.freeSurface.bodies[b].wet = wet.wet
        f.freeSurface.bodies[b].prevKickW = default(array[3, T])
        continue
    w.arena.states[d].linVel = vec3(nv[0], nv[1], nv[2])
    w.arena.states[d].angVel = vec3(nv[3], nv[4], nv[5])
    f.freeSurface.bodies[b].wet = wet.wet
    f.freeSurface.bodies[b].prevKickW = [dw.x, dw.y, dw.z]

  w.fsContain(fi)
  f.fsStoreHistory()

const fsWallUserData = 0x4E50_4653_5741_4C4C'u64  ## "NPFSWALL" xor fluid index
const fsWallLayer = 0x8000_0000'u32

proc fsDestroyWalls[T](w: var PhysicsWorld[T]; fi: int) =
  template s: untyped = w.eulerianFluids[fi].freeSurface
  for k in 0 .. 5:
    if s.wallKeys[k] != 0'u64:
      discard w.destroyBody(twoWayHandle(s.wallKeys[k]))
      s.wallKeys[k] = 0'u64
  s.hasWalls = false

proc fsCreateWalls[T](w: var PhysicsWorld[T]; fi: int) =
  ## One static box per closed face; inner face exactly on the domain face. Half-thickness is half
  ## the largest domain extent (no body that fits the domain can tunnel through or reach around it).
  template f: untyped = w.eulerianFluids[fi]
  if f.freeSurface.hasWalls or not f.freeSurface.config.containBodies or
     f.freeSurface.config.wallMode != fwContact or not f.cfg.couplesRigidBodies: return
  let n = [f.dims.nx, f.dims.ny, f.dims.nz]
  var lo, hi: array[3, T]
  var big = T(0)
  for a in 0 .. 2:
    lo[a] = fsComp(f.cfg.origin, a)
    hi[a] = lo[a] + T(n[a]) * f.cfg.h
    big = max(big, hi[a] - lo[a])
  let t = max(T(2) * f.cfg.h, T(0.5) * big)
  for a in 0 .. 2:
    if f.dims.periodic[a]: continue
    for side in 0 .. 1:
      var he, c: array[3, T]
      for b in 0 .. 2:
        if b == a:
          he[b] = t
          c[b] = (if side == 0: lo[b] - t else: hi[b] + t)
        else:
          he[b] = T(0.5) * (hi[b] - lo[b]) + T(2) * t
          c[b] = T(0.5) * (lo[b] + hi[b])
      let hnd = w.createStaticBox(vec3(he[0], he[1], he[2]), vec3(c[0], c[1], c[2]),
                                  friction = T(0.5), restitution = T(0),
                                  userData = fsWallUserData xor uint64(fi),
                                  collisionLayer = fsWallLayer)
      f.freeSurface.wallKeys[2 * a + side] = twoWayKey(hnd)
      f.freeSurface.hasWalls = true

proc stepFreeSurfaceWorld[T](w: var PhysicsWorld[T]; fi: int; h: T) =
  template f: untyped = w.eulerianFluids[fi]
  if not w.numerical.freeSurfaceFault.isOk: return
  # Slice 73: walls are created lazily on the first step, after all user bodies registered so far
  # (so body-registration order relative to setEulerianFreeSurface does not change the result).
  w.fsCreateWalls(fi)
  f.fsSyncBodies()
  w.fsEnsureGeometry(fi)
  f.freeSurface.fluidIndex = fi
  # Retain predictor values for rollback even after the hook removes them.
  let savedStats = f.stats
  f.fsSaveBackup()
  if f.freeSurface.backup[0].worldBodies.len != f.twoWay.len:
    f.freeSurface.backup[0].worldBodies.setLen(f.twoWay.len)
  for b in 0 ..< f.twoWay.len:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    template bk: untyped = f.freeSurface.backup[0].worldBodies[b]
    bk.index = d
    if d >= 0:
      bk.pos = w.arena.sims[d].pos
      bk.deltaPos = w.arena.states[d].deltaPos
      bk.deltaRot = w.arena.states[d].deltaRotVec
      bk.linVel = w.arena.states[d].linVel
      bk.angVel = w.arena.states[d].angVel
      bk.flags = w.arena.states[d].flags
  f.stats.substeps = 0; f.stats.cgIters = 0; f.stats.viscIters = 0; f.stats.cgMaxHits = 0
  f.freeSurface.stats.pressureRetries = 0
  f.freeSurface.divergenceRatio = 0.0
  f.freeSurface.stats.projectedDivergence = T(0)
  f.freeSurface.stats.wallContacts = 0
  var fault = default(NumericalDiagnostic)
  try:
    w.fsWorldCore(fi, h)
  except NumericalError as e:
    fault = e.diagnostic
  if fault.isOk:
    f.freeSurface.backup[0].valid = false
    return

  # Restore registered bodies to the fluid-hook entry state, without the predictor.
  for b in 0 ..< f.freeSurface.backup[0].worldBodies.len:
    let bk = f.freeSurface.backup[0].worldBodies[b]
    let d = bk.index
    if d >= 0 and d < w.arena.len:
      w.arena.sims[d].pos = bk.pos
      w.arena.states[d].deltaPos = bk.deltaPos
      w.arena.states[d].deltaRotVec = bk.deltaRot
      w.arena.states[d].linVel = bk.linVel
      w.arena.states[d].angVel = bk.angVel
      w.arena.states[d].flags = bk.flags
      if b < f.freeSurfaceBodies.len and f.freeSurfaceBodies[b].preOn:
        w.arena.states[d].linVel = w.arena.states[d].linVel - f.freeSurfaceBodies[b].preDv
      if b < f.freeSurface.backup[0].bodies.len and f.freeSurface.backup[0].bodies[b].preDwOn:
        let p = f.freeSurface.backup[0].bodies[b].preDw
        w.arena.states[d].angVel = w.arena.states[d].angVel - vec3(p[0], p[1], p[2])
  f.fsRestoreBackup()
  f.stats = savedStats
  for b in 0 ..< f.twoWay.len:
    f.twoWay[b].preOn = false
    f.twoWay[b].preDv = zeroVec3[T]()
  for b in 0 ..< f.freeSurface.bodies.len:
    f.freeSurface.bodies[b].preDwOn = false
    f.freeSurface.bodies[b].preDw = default(array[3, T])
  fault.rollback = nrRestored
  w.numerical.freeSurfaceFault = fault
  w.numerical.last = fault
  w.numerical.latched = true
  if w.numerical.cfg.policy == npStrict:
    raiseNumerical(fault)

proc setEulerianFreeSurface*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle;
                                           cfg: FreeSurfaceConfig[T]) =
  let fi = w.fsIndex(fh)
  template f: untyped = w.eulerianFluids[fi]
  if not fsConfigValid(cfg):
    raise newException(ValueError, "setEulerianFreeSurface: invalid free-surface configuration")
  let old = f.freeSurface.config
  f.freeSurface.config = cfg
  let issue = f.freeSurfaceSupportIssue(w.cfg.gravity)
  f.freeSurface.config = old
  if issue != nil:
    raise newException(ValueError, "setEulerianFreeSurface: unsupported setting " & $issue)
  w.fsDestroyWalls(fi)
  f.enableEulerianFreeSurface(cfg)
  f.freeSurface.fluidIndex = fi
  f.freeSurface.gravity = w.cfg.gravity
  w.fsPrepareGeometry(fi)

proc disableEulerianFreeSurface*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle) =
  let fi = w.fsIndex(fh)
  w.fsDestroyWalls(fi)
  w.eulerianFluids[fi].disableEulerianFreeSurface()

proc eulerianWallBodies*[T: SomeFloat](w: PhysicsWorld[T]; fh: EulerianHandle): array[6, BodyHandle] =
  ## Slice 73: static wall bodies generated for the closed faces (order -x, +x, -y, +y, -z, +z).
  ## Open or periodic faces, and `wallMode = fwClampOnly`, give the invalid handle.
  let fi = w.fsIndex(fh)
  let s = w.eulerianFluids[fi].freeSurface
  for k in 0 .. 5:
    result[k] = (if s.wallKeys[k] != 0'u64: twoWayHandle(s.wallKeys[k]) else: InvalidBodyHandle)

proc fsWorldFill[T](w: var PhysicsWorld[T]; fh: EulerianHandle; sphere: bool; lo, hi: Vec3[T]; radius: T) =
  let fi = w.fsIndex(fh)
  template f: untyped = w.eulerianFluids[fi]
  if not f.freeSurface.enabled:
    raise newException(ValueError, "Eulerian free-surface mode is not enabled")
  for c in 0 ..< f.freeSurface.fillMask.len: f.freeSurface.fillMask[c] = 0
  if f.cfg.couplesRigidBodies:
    var valid = true
    # Invalid geometry is rejected by the fill itself; skip raster work only if needed.
    for a in 0 .. 2:
      if not isFiniteBits(fsComp(lo, a)) or not isFiniteBits(fsComp(hi, a)): valid = false
    if valid:
      for ib in 0 ..< w.arena.len:
        if w.arena.sims[ib].isSensor or w.fsIsWall(fi, ib): continue
        discard w.fsRasterBody(fi, ib, -1, true)
  try:
    f.fsFill(sphere, lo, hi, radius, true)
  finally:
    for c in 0 ..< f.freeSurface.fillMask.len: f.freeSurface.fillMask[c] = 0

proc fillEulerianLiquid*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle; lo, hi: Vec3[T]) =
  w.fsWorldFill(fh, false, lo, hi, T(0))

proc fillEulerianLiquidSphere*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle;
                                             center: Vec3[T]; radius: T) =
  w.fsWorldFill(fh, true, center, center, radius)
