## Cycle 181 (Slot 1) Live Prototype:
##   1. Impact-clustered radial Voronoi seed generation (Mueller et al. 2013) + uniform & plane-slice modes
##   2. Exact 3D convex polyhedron half-space clipping (canonical-edge cache + 2D Andrew's monotone chain in Duff ONB)
##   3. Multi-generation recursive fracture (maxGeneration, minFragmentMass, minFragmentVolume, spawn cooldown)
##   4. BrittleFractureSystem[T] coupled to live PhysicsWorld[T].step() and stepParallel():
##      - Scene 1: Projectile vs Brittle Wall (substeps=1 direct vs substeps=4 hitEvent fallback, radial clustering,
##                 conservation of mass/CoM/P/L/energy, skinInset=0 vs 0.001 comparison)
##      - Scene 2: Falling Glass Slab onto Static Floor (multi-generation gen 0 -> gen 1 -> gen 2 + cooldown debounce)
##      - Scene 3: Sub-threshold / Griffith-gated non-fracture + zero steady-state allocations (-d:nimAllocStats)
##      - Scene 4: S == T1 == T4 == T8 bitwise worldStateHash determinism across f64 & f32, --mm:arc & --mm:orc

import std/[math, algorithm, tables, strformat]
import nim_physics

# ---------------------------------------------------------------------------
# Deterministic SplitMix64 PRNG
# ---------------------------------------------------------------------------
type
  SplitMix64* = object
    state*: uint64

func initSplitMix64*(seed: uint64): SplitMix64 {.inline.} =
  SplitMix64(state: seed)

func nextU64*(rng: var SplitMix64): uint64 {.inline.} =
  rng.state += 0x9E3779B97F4A7C15'u64
  var z = rng.state
  z = (z xor (z shr 30)) * 0xBF58476D1CE4E5B9'u64
  z = (z xor (z shr 27)) * 0x94D049BB133111EB'u64
  z xor (z shr 31)

func nextUnitFloat*[T: SomeFloat](rng: var SplitMix64): T {.inline.} =
  let u = float64(rng.nextU64() shr 11) * (1.0 / 9007199254740992.0)
  T(u)

func childSeed*(parentSeed: uint64; childIdx: int): uint64 {.inline.} =
  var r = initSplitMix64(parentSeed xor (uint64(childIdx + 1) * 0x9E3779B97F4A7C15'u64))
  r.nextU64()

# ---------------------------------------------------------------------------
# Convex Polyhedron Representation & Half-Space Clipping
# ---------------------------------------------------------------------------
type
  PolyFace* = object
    verts*: seq[int32] ## Outward-CCW vertex indices

  ConvexPolyhedron*[T: SomeFloat] = object
    verts*: seq[Vec3[T]]
    faces*: seq[PolyFace]

  FractureSeedMode* = enum
    fsmUniform
    fsmImpactRadial
    fsmPlaneSlice

  FractureFragment*[T: SomeFloat] = object
    poly*: ConvexPolyhedron[T]       ## Vertices in fragment's principal-axis CoM frame
    hullTris*: seq[array[3, int32]]  ## Fan-triangulated faces for skConvexHull
    mass*: T
    volume*: T
    surfaceArea*: T
    localCom*: Vec3[T]               ## CoM in parent local frame
    principalInertia*: Vec3[T]
    principalRot*: Quat[T]           ## Principal-axis rotation relative to parent local frame

func makeBoxPolyhedron*[T: SomeFloat](hx, hy, hz: T): ConvexPolyhedron[T] =
  result.verts = @[
    vec3(-hx, -hy, -hz), # 0
    vec3( hx, -hy, -hz), # 1
    vec3( hx,  hy, -hz), # 2
    vec3(-hx,  hy, -hz), # 3
    vec3(-hx, -hy,  hz), # 4
    vec3( hx, -hy,  hz), # 5
    vec3( hx,  hy,  hz), # 6
    vec3(-hx,  hy,  hz), # 7
  ]
  result.faces = @[
    PolyFace(verts: @[0'i32, 3'i32, 2'i32, 1'i32]), # -Z
    PolyFace(verts: @[4'i32, 5'i32, 6'i32, 7'i32]), # +Z
    PolyFace(verts: @[0'i32, 1'i32, 5'i32, 4'i32]), # -Y
    PolyFace(verts: @[3'i32, 7'i32, 6'i32, 2'i32]), # +Y
    PolyFace(verts: @[0'i32, 4'i32, 7'i32, 3'i32]), # -X
    PolyFace(verts: @[1'i32, 2'i32, 6'i32, 5'i32]), # +X
  ]

func polyExtent*[T: SomeFloat](p: ConvexPolyhedron[T]): T =
  if p.verts.len == 0: return T(1)
  var mn = p.verts[0]
  var mx = p.verts[0]
  for i in 1 ..< p.verts.len:
    let v = p.verts[i]
    mn = vec3(min(mn.x, v.x), min(mn.y, v.y), min(mn.z, v.z))
    mx = vec3(max(mx.x, v.x), max(mx.y, v.y), max(mx.z, v.z))
  max(length(mx - mn), T(1e-6))

func polyAabb*[T: SomeFloat](p: ConvexPolyhedron[T]): tuple[mn, mx: Vec3[T]] =
  var mn = p.verts[0]
  var mx = p.verts[0]
  for i in 1 ..< p.verts.len:
    let v = p.verts[i]
    mn = vec3(min(mn.x, v.x), min(mn.y, v.y), min(mn.z, v.z))
    mx = vec3(max(mx.x, v.x), max(mx.y, v.y), max(mx.z, v.z))
  (mn, mx)

func pointInsidePoly*[T: SomeFloat](p: ConvexPolyhedron[T]; pt: Vec3[T]; margin: T = T(0)): bool =
  for f in p.faces:
    if f.verts.len < 3: continue
    let a = p.verts[f.verts[0]]
    let b = p.verts[f.verts[1]]
    let c = p.verts[f.verts[2]]
    let n = cross(b - a, c - a)
    let nLen = length(n)
    if nLen <= T(0): continue
    if dot(n, pt - a) > -margin * nLen:
      return false
  true

func compactPoly*[T: SomeFloat](p: ConvexPolyhedron[T]): ConvexPolyhedron[T] =
  var mapIdx = newSeq[int32](p.verts.len)
  for i in 0 ..< mapIdx.len: mapIdx[i] = -1'i32
  for f in p.faces:
    if f.verts.len < 3: continue
    var nf = PolyFace(verts: newSeqOfCap[int32](f.verts.len))
    for vi in f.verts:
      if mapIdx[vi] < 0:
        mapIdx[vi] = int32(result.verts.len)
        result.verts.add(p.verts[vi])
      nf.verts.add(mapIdx[vi])
    result.faces.add(nf)

func cross2d[T: SomeFloat](o, a, b: tuple[x, y: T]): T {.inline.} =
  (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x)

func clipHalfSpace*[T: SomeFloat](p: ConvexPolyhedron[T]; nRaw: Vec3[T]; dRaw: T): ConvexPolyhedron[T] =
  if p.verts.len < 4 or p.faces.len < 4:
    return ConvexPolyhedron[T]()
  let nLen = length(nRaw)
  if nLen <= T(0): return p
  let n = nRaw * (T(1) / nLen)
  let d = dRaw / nLen
  let scale = polyExtent(p)
  let tol = when T is float64: T(1e-11) * scale else: T(1e-5) * scale

  var dists = newSeq[T](p.verts.len)
  var cls = newSeq[int8](p.verts.len)
  var nIn = 0
  var nOut = 0
  for i in 0 ..< p.verts.len:
    let s = dot(n, p.verts[i]) - d
    dists[i] = s
    if s < -tol:
      cls[i] = -1
      inc nIn
    elif s > tol:
      cls[i] = 1
      inc nOut
    else:
      cls[i] = 0

  if nOut == 0: return p
  if nIn == 0: return ConvexPolyhedron[T]()

  var outVerts = p.verts
  var edgeCache = initTable[uint64, int32](32)
  var capSet = initTable[int32, bool](16)

  proc getEdgeCross(u, v: int32): int32 =
    let a = min(u, v)
    let b = max(u, v)
    let key = (uint64(uint32(a)) shl 32) or uint64(uint32(b))
    if edgeCache.hasKey(key):
      return edgeCache[key]
    let sa = dists[a]
    let sb = dists[b]
    let denom = sa - sb
    let t = if abs(denom) > T(0): clamp(sa / denom, T(0), T(1)) else: T(0.5)
    let pt = p.verts[a] + (p.verts[b] - p.verts[a]) * t
    let idx = int32(outVerts.len)
    outVerts.add(pt)
    edgeCache[key] = idx
    idx

  var outFaces = newSeqOfCap[PolyFace](p.faces.len + 1)
  for f in p.faces:
    let m = f.verts.len
    if m < 3: continue
    var poly = newSeqOfCap[int32](m + 2)
    for i in 0 ..< m:
      let u = f.verts[i]
      let v = f.verts[(i + 1) mod m]
      let cu = cls[u]
      let cv = cls[v]
      if cu <= 0:
        if poly.len == 0 or poly[^1] != u:
          poly.add(u)
        if cu == 0:
          capSet[u] = true
      if (cu < 0 and cv > 0) or (cu > 0 and cv < 0):
        let mid = getEdgeCross(u, v)
        if poly.len == 0 or poly[^1] != mid:
          poly.add(mid)
        capSet[mid] = true
    if poly.len >= 2 and poly[0] == poly[^1]:
      poly.setLen(poly.len - 1)
    if poly.len >= 3:
      var allOn = true
      for vi in poly:
        if vi < int32(cls.len) and cls[vi] < 0:
          allOn = false
          break
      if not allOn:
        outFaces.add(PolyFace(verts: poly))

  if capSet.len >= 3:
    let (uAxis, vAxis) = duffOnb(n)
    type Pt2 = object
      x, y: T
      idx: int32
    var pts = newSeqOfCap[Pt2](capSet.len)
    var origin = zeroVec3[T]()
    for vi in capSet.keys:
      origin = origin + outVerts[vi]
    origin = origin * (T(1) / T(capSet.len))
    for vi in capSet.keys:
      let rel = outVerts[vi] - origin
      pts.add(Pt2(x: dot(rel, uAxis), y: dot(rel, vAxis), idx: vi))
    pts.sort(proc(a, b: Pt2): int =
      if a.x < b.x: -1
      elif a.x > b.x: 1
      elif a.y < b.y: -1
      elif a.y > b.y: 1
      else: 0
    )
    var uniq = newSeqOfCap[Pt2](pts.len)
    let ptTol2 = (tol * T(10)) * (tol * T(10))
    for pt in pts:
      var dup = false
      for q in uniq:
        let dx = pt.x - q.x
        let dy = pt.y - q.y
        if dx * dx + dy * dy <= ptTol2:
          dup = true
          break
      if not dup:
        uniq.add(pt)

    if uniq.len >= 3:
      let colTol = tol * scale * T(1e-2)
      var lower = newSeqOfCap[Pt2](uniq.len)
      for pt in uniq:
        while lower.len >= 2 and cross2d((lower[^2].x, lower[^2].y), (lower[^1].x, lower[^1].y), (pt.x, pt.y)) <= colTol:
          discard lower.pop()
        lower.add(pt)
      var upper = newSeqOfCap[Pt2](uniq.len)
      for i in countdown(uniq.len - 1, 0):
        let pt = uniq[i]
        while upper.len >= 2 and cross2d((upper[^2].x, upper[^2].y), (upper[^1].x, upper[^1].y), (pt.x, pt.y)) <= colTol:
          discard upper.pop()
        upper.add(pt)
      discard lower.pop()
      discard upper.pop()
      var capVerts = newSeqOfCap[int32](lower.len + upper.len)
      for pt in lower: capVerts.add(pt.idx)
      for pt in upper: capVerts.add(pt.idx)
      if capVerts.len >= 3:
        let a = outVerts[capVerts[0]]
        let b = outVerts[capVerts[1]]
        let c = outVerts[capVerts[2]]
        if dot(cross(b - a, c - a), n) < T(0):
          capVerts.reverse()
        outFaces.add(PolyFace(verts: capVerts))

  compactPoly(ConvexPolyhedron[T](verts: outVerts, faces: outFaces))

func verifyPolyhedronEuler*[T: SomeFloat](p: ConvexPolyhedron[T]): bool =
  if p.verts.len < 4 or p.faces.len < 4: return false
  var edges = initTable[uint64, int](p.faces.len * 3)
  for f in p.faces:
    let m = f.verts.len
    if m < 3: return false
    for i in 0 ..< m:
      let u = f.verts[i]
      let v = f.verts[(i + 1) mod m]
      if u == v: return false
      let key = (uint64(uint32(min(u, v))) shl 32) or uint64(uint32(max(u, v)))
      edges[key] = edges.getOrDefault(key, 0) + 1
  for cnt in edges.values:
    if cnt != 2: return false
  let chi = p.verts.len - edges.len + p.faces.len
  chi == 2

func polySurfaceArea*[T: SomeFloat](p: ConvexPolyhedron[T]): T =
  result = T(0)
  for f in p.faces:
    if f.verts.len < 3: continue
    let v0 = p.verts[f.verts[0]]
    for j in 1 ..< f.verts.len - 1:
      result += T(0.5) * length(cross(p.verts[f.verts[j]] - v0, p.verts[f.verts[j + 1]] - v0))

func triangulateFaces*(p: ConvexPolyhedron): seq[array[3, int32]] =
  for f in p.faces:
    if f.verts.len < 3: continue
    let v0 = f.verts[0]
    for j in 1 ..< f.verts.len - 1:
      result.add([v0, f.verts[j], f.verts[j + 1]])

# ---------------------------------------------------------------------------
# Seed Generation: Uniform, Impact-Clustered Radial (Mueller et al. 2013), Plane-Slice
# ---------------------------------------------------------------------------
func generateVoronoiSeeds*[T: SomeFloat](
  poly: ConvexPolyhedron[T];
  count: int;
  mode: FractureSeedMode;
  impactLocal: Vec3[T];
  impactNormalLocal: Vec3[T];
  radialExponent: T;
  seed: uint64;
): seq[Vec3[T]] =
  var rng = initSplitMix64(seed)
  let (mn, mx) = polyAabb(poly)
  let ext = mx - mn
  let rMax = max(length(ext), T(1e-4))
  let margin = rMax * T(1e-4)
  result = newSeqOfCap[Vec3[T]](count)

  case mode
  of fsmUniform:
    var tries = 0
    while result.len < count and tries < count * 64:
      inc tries
      let pt = vec3(
        mn.x + rng.nextUnitFloat[:T]() * ext.x,
        mn.y + rng.nextUnitFloat[:T]() * ext.y,
        mn.z + rng.nextUnitFloat[:T]() * ext.z,
      )
      if pointInsidePoly(poly, pt, margin):
        result.add(pt)

  of fsmImpactRadial:
    let center = vec3(
      clamp(impactLocal.x, mn.x, mx.x),
      clamp(impactLocal.y, mn.y, mx.y),
      clamp(impactLocal.z, mn.z, mx.z),
    )
    let alpha = max(radialExponent, T(1.0))
    let nRadial = max(2, (count * 3) div 4)
    var tries = 0
    while result.len < nRadial and tries < count * 128:
      inc tries
      let u = rng.nextUnitFloat[:T]()
      let r = rMax * pow(u, alpha)
      let z = T(2) * rng.nextUnitFloat[:T]() - T(1)
      let phi = T(2.0 * PI) * rng.nextUnitFloat[:T]()
      let s = sqrt(max(T(0), T(1) - z * z))
      let dir = vec3(s * cos(phi), s * sin(phi), z)
      let pt = center + dir * r
      if pointInsidePoly(poly, pt, margin):
        result.add(pt)
    while result.len < count and tries < count * 192:
      inc tries
      let pt = vec3(
        mn.x + rng.nextUnitFloat[:T]() * ext.x,
        mn.y + rng.nextUnitFloat[:T]() * ext.y,
        mn.z + rng.nextUnitFloat[:T]() * ext.z,
      )
      if pointInsidePoly(poly, pt, margin):
        result.add(pt)

  of fsmPlaneSlice:
    let nLen = length(impactNormalLocal)
    let n = if nLen > T(1e-6): impactNormalLocal * (T(1) / nLen) else: vec3(T(1), T(0), T(0))
    let c = vec3(
      clamp(impactLocal.x, mn.x + margin, mx.x - margin),
      clamp(impactLocal.y, mn.y + margin, mx.y - margin),
      clamp(impactLocal.z, mn.z + margin, mx.z - margin),
    )
    let step = rMax * T(0.15)
    for k in 0 ..< max(2, count):
      let frac = (T(k) - T(count - 1) * T(0.5))
      result.add(c + n * (frac * step))

# ---------------------------------------------------------------------------
# Bounded 3D Voronoi Fracture with Rycroft (2009) 4*R_max^2 Early Termination
# ---------------------------------------------------------------------------
func voronoiFracture*[T: SomeFloat](
  parentPoly: ConvexPolyhedron[T];
  density: T;
  seeds: openArray[Vec3[T]];
  minFragVolume: T = T(1e-7);
): tuple[fragments: seq[FractureFragment[T]], crackArea: T, allEulerOk: bool] =
  let K = seeds.len
  result.allEulerOk = true
  if K < 2: return
  let parentArea = polySurfaceArea(parentPoly)
  var fragAreaSum = T(0)
  var order = newSeq[tuple[d2: T, idx: int]](K)

  for i in 0 ..< K:
    let si = seeds[i]
    for j in 0 ..< K:
      order[j] = (lengthSq(seeds[j] - si), j)
    order.sort(proc(a, b: tuple[d2: T, idx: int]): int =
      if a.d2 < b.d2: -1 elif a.d2 > b.d2: 1 else: cmp(a.idx, b.idx)
    )
    var cell = parentPoly
    for k in 1 ..< K:
      if cell.verts.len < 4: break
      let j = order[k].idx
      let d2 = order[k].d2
      if d2 <= T(0): continue
      var rMax2 = T(0)
      for v in cell.verts:
        let rv2 = lengthSq(v - si)
        if rv2 > rMax2: rMax2 = rv2
      if d2 > T(4.0001) * rMax2:
        break
      let sj = seeds[j]
      let n = sj - si
      let mid = (si + sj) * T(0.5)
      cell = clipHalfSpace(cell, n, dot(n, mid))

    if cell.verts.len < 4 or cell.faces.len < 4:
      continue
    if not verifyPolyhedronEuler(cell):
      result.allEulerOk = false
    let tris = triangulateFaces(cell)
    let mp = polyhedralMassProperties(cell.verts, tris, density)
    let vol = mp.mass / max(density, T(1e-12))
    if vol < minFragVolume or mp.mass <= T(0):
      continue
    let area = polySurfaceArea(cell)
    fragAreaSum += area

    let qPrinInv = conj(mp.principalRot)
    var centered = ConvexPolyhedron[T](
      verts: newSeq[Vec3[T]](cell.verts.len),
      faces: cell.faces,
    )
    for vi in 0 ..< cell.verts.len:
      centered.verts[vi] = rotate(qPrinInv, cell.verts[vi] - mp.com)

    result.fragments.add(FractureFragment[T](
      poly: centered,
      hullTris: tris,
      mass: mp.mass,
      volume: vol,
      surfaceArea: area,
      localCom: mp.com,
      principalInertia: mp.principalInertia,
      principalRot: mp.principalRot,
    ))

  result.crackArea = max(T(0), T(0.5) * (fragAreaSum - parentArea))

# ---------------------------------------------------------------------------
# Momentum-Conserving Energy-Bounded Blast Projection (collinear-safe I_parent^-1)
# ---------------------------------------------------------------------------
func projectMomentumConservingBlast*[T: SomeFloat](
  masses: openArray[T];
  rWorld: openArray[Vec3[T]];
  inertiaWorld: openArray[Mat3[T]];
  rawDeltaV: openArray[Vec3[T]];
  maxBlastEnergy: T;
  outDeltaV: var seq[Vec3[T]];
  outDeltaW: var seq[Vec3[T]];
) =
  let n = masses.len
  outDeltaV.setLen(n)
  outDeltaW.setLen(n)
  if n < 2 or maxBlastEnergy <= T(0):
    for i in 0 ..< n:
      outDeltaV[i] = zeroVec3[T]()
      outDeltaW[i] = zeroVec3[T]()
    return

  var mTot = T(0)
  var pRaw = zeroVec3[T]()
  var lRaw = zeroVec3[T]()
  var iParent = zeroMat3[T]()
  for i in 0 ..< n:
    let m = masses[i]
    let r = rWorld[i]
    mTot += m
    pRaw = pRaw + rawDeltaV[i] * m
    lRaw = lRaw + cross(r, rawDeltaV[i] * m)
    let r2 = lengthSq(r)
    let steiner = Mat3[T](cols: [
      vec3(m * (r2 - r.x * r.x), -m * r.y * r.x, -m * r.z * r.x),
      vec3(-m * r.x * r.y, m * (r2 - r.y * r.y), -m * r.z * r.y),
      vec3(-m * r.x * r.z, -m * r.y * r.z, m * (r2 - r.z * r.z)),
    ])
    iParent = iParent + inertiaWorld[i] + steiner

  let vBar = pRaw * (T(1) / mTot)
  let detI = dot(iParent.cols[0], cross(iParent.cols[1], iParent.cols[2]))
  let wBar = if abs(detI) > T(1e-30): inverse(iParent) * lRaw else: zeroVec3[T]()

  var kinE = T(0)
  for i in 0 ..< n:
    let dv = rawDeltaV[i] - vBar - cross(wBar, rWorld[i])
    let dw = -wBar
    outDeltaV[i] = dv
    outDeltaW[i] = dw
    kinE += T(0.5) * masses[i] * lengthSq(dv) + T(0.5) * dot(dw, inertiaWorld[i] * dw)

  if kinE > maxBlastEnergy and kinE > T(0):
    let s = sqrt(maxBlastEnergy / kinE)
    for i in 0 ..< n:
      outDeltaV[i] = outDeltaV[i] * s
      outDeltaW[i] = outDeltaW[i] * s

# ---------------------------------------------------------------------------
# BrittleFractureSystem[T] (World Coupling Prototype)
# ---------------------------------------------------------------------------
type
  FracturableConfig*[T: SomeFloat] = object
    impulseThreshold*: T
    griffithGc*: T
    density*: T
    fragmentCount*: int32
    seedMode*: FractureSeedMode
    radialExponent*: T
    blastFraction*: T
    maxBlastSpeed*: T
    maxGeneration*: int32
    minFragmentMass*: T
    minFragmentVolume*: T
    cooldownSteps*: int32
    skinInset*: T
    rngSeed*: uint64

  FracturableBody*[T: SomeFloat] = object
    handle*: BodyHandle
    poly*: ConvexPolyhedron[T]
    cfg*: FracturableConfig[T]
    generation*: int32
    cooldown*: int32
    alive*: bool

  FractureEvent*[T: SomeFloat] = object
    parentHandle*: BodyHandle
    generation*: int32
    impactPoint*: Vec3[T]
    impactNormal*: Vec3[T]
    totalImpulse*: T
    availableEnergy*: T
    griffithEnergy*: T
    crackArea*: T
    allEulerOk*: bool
    childCount*: int32
    children*: seq[BodyHandle]

  BrittleFractureSystem*[T: SomeFloat] = object
    enabled*: bool
    useHitEventFallback*: bool ## Workaround for substeps>1 pt.normalImpulse wipe before Slice 46 frameNormalImpulse
    bodies*: seq[FracturableBody[T]]
    lastEvents*: seq[FractureEvent[T]]
    impulseAccum: seq[T]
    domImpulse: seq[T]
    domPoint: seq[Vec3[T]]
    domNormal: seq[Vec3[T]]
    domApproach: seq[T]
    triggerList: seq[int32]

proc initBrittleFractureSystem*[T: SomeFloat](useHitEventFallback: bool = true): BrittleFractureSystem[T] =
  result.enabled = true
  result.useHitEventFallback = useHitEventFallback
  result.bodies = newSeqOfCap[FracturableBody[T]](32)
  result.lastEvents = newSeqOfCap[FractureEvent[T]](4)
  result.impulseAccum = newSeqOfCap[T](32)
  result.domImpulse = newSeqOfCap[T](32)
  result.domPoint = newSeqOfCap[Vec3[T]](32)
  result.domNormal = newSeqOfCap[Vec3[T]](32)
  result.domApproach = newSeqOfCap[T](32)
  result.triggerList = newSeqOfCap[int32](8)

proc registerFracturable*[T: SomeFloat](
  sys: var BrittleFractureSystem[T];
  h: BodyHandle;
  poly: ConvexPolyhedron[T];
  cfg: FracturableConfig[T];
  generation: int32 = 0;
  cooldown: int32 = 0;
) =
  sys.bodies.add(FracturableBody[T](
    handle: h,
    poly: poly,
    cfg: cfg,
    generation: generation,
    cooldown: cooldown,
    alive: true,
  ))

proc findFracturableIdx[T: SomeFloat](sys: BrittleFractureSystem[T]; h: BodyHandle): int {.inline.} =
  for i in 0 ..< sys.bodies.len:
    if sys.bodies[i].alive and sys.bodies[i].handle == h:
      return i
  -1

proc computeSystemMomentumAndEnergy[T: SomeFloat](
  w: PhysicsWorld[T];
  handles: openArray[BodyHandle];
): tuple[mass: T, com: Vec3[T], P: Vec3[T], L: Vec3[T], ke: T] =
  var mTot = T(0)
  var comSum = zeroVec3[T]()
  var pTot = zeroVec3[T]()
  var lTot = zeroVec3[T]()
  var keTot = T(0)
  for h in handles:
    if not w.arena.isAlive(h): continue
    let di = int(w.arena.denseIndex(h))
    let invM = w.arena.sims[di].invMass
    if invM <= T(0): continue
    let m = T(1) / invM
    let pos = w.arena.sims[di].pos
    let rot = w.arena.sims[di].rot
    let invIB = w.arena.sims[di].invInertiaBody
    let lv = w.arena.states[di].linVel
    let av = w.arena.states[di].angVel
    mTot += m
    comSum = comSum + pos * m
    pTot = pTot + lv * m
    let rMat = toMat3(rot)
    let iBody = vec3(
      if invIB.x > T(0): T(1) / invIB.x else: T(0),
      if invIB.y > T(0): T(1) / invIB.y else: T(0),
      if invIB.z > T(0): T(1) / invIB.z else: T(0),
    )
    let iWorld = rMat * diagonalInertia(iBody.x, iBody.y, iBody.z) * transpose(rMat)
    lTot = lTot + cross(pos, lv * m) + iWorld * av
    keTot += T(0.5) * m * lengthSq(lv) + T(0.5) * dot(av, iWorld * av)
  let com = if mTot > T(0): comSum * (T(1) / mTot) else: zeroVec3[T]()
  (mTot, com, pTot, lTot, keTot)

proc processFractures*[T: SomeFloat](
  w: var PhysicsWorld[T];
  sys: var BrittleFractureSystem[T];
  checkConservation: bool = false;
  outMaxDm: ptr T = nil;
  outMaxDp: ptr T = nil;
  outMaxDl: ptr T = nil;
) =
  sys.lastEvents.setLen(0)
  if not sys.enabled or sys.bodies.len == 0:
    return

  let nB = sys.bodies.len
  sys.impulseAccum.setLen(nB)
  sys.domImpulse.setLen(nB)
  sys.domPoint.setLen(nB)
  sys.domNormal.setLen(nB)
  sys.domApproach.setLen(nB)
  sys.triggerList.setLen(0)

  for i in 0 ..< nB:
    sys.impulseAccum[i] = T(0)
    sys.domImpulse[i] = T(-1)
    sys.domPoint[i] = zeroVec3[T]()
    sys.domNormal[i] = zeroVec3[T]()
    sys.domApproach[i] = T(0)
    if sys.bodies[i].alive and sys.bodies[i].cooldown > 0:
      dec sys.bodies[i].cooldown

  for i in 0 ..< w.lastActiveContacts.len:
    let ce = w.lastActiveContacts[i]
    if ce.isSensor or ce.totalNormalImpulse <= T(0): continue
    let idxA = sys.findFracturableIdx(ce.bodyA)
    if idxA >= 0 and sys.bodies[idxA].cooldown == 0:
      sys.impulseAccum[idxA] += ce.totalNormalImpulse
      if ce.totalNormalImpulse > sys.domImpulse[idxA]:
        sys.domImpulse[idxA] = ce.totalNormalImpulse
        sys.domPoint[idxA] = ce.point
        sys.domNormal[idxA] = -ce.normal
    let idxB = sys.findFracturableIdx(ce.bodyB)
    if idxB >= 0 and sys.bodies[idxB].cooldown == 0:
      sys.impulseAccum[idxB] += ce.totalNormalImpulse
      if ce.totalNormalImpulse > sys.domImpulse[idxB]:
        sys.domImpulse[idxB] = ce.totalNormalImpulse
        sys.domPoint[idxB] = ce.point
        sys.domNormal[idxB] = ce.normal

  for i in 0 ..< w.lastContactEvents.hitEvents.len:
    let he = w.lastContactEvents.hitEvents[i]
    let idxA = sys.findFracturableIdx(he.bodyA)
    let idxB = sys.findFracturableIdx(he.bodyB)
    # Effective impulse estimate from pre-solve approachSpeed when substeps>1 wipes pt.normalImpulse
    var jEst = he.totalNormalImpulse
    if sys.useHitEventFallback and jEst <= T(0) and he.approachSpeed > T(0):
      if w.arena.isAlive(he.bodyA) and w.arena.isAlive(he.bodyB):
        let da = int(w.arena.denseIndex(he.bodyA))
        let db = int(w.arena.denseIndex(he.bodyB))
        let invSum = w.arena.sims[da].invMass + w.arena.sims[db].invMass
        if invSum > T(0):
          let mEff = T(1) / invSum
          let eRest = max(w.arena.sims[da].restitution, w.arena.sims[db].restitution)
          jEst = (T(1) + eRest) * mEff * he.approachSpeed
    if idxA >= 0 and sys.bodies[idxA].cooldown == 0:
      if he.approachSpeed > sys.domApproach[idxA]:
        sys.domApproach[idxA] = he.approachSpeed
      if sys.useHitEventFallback and he.totalNormalImpulse <= T(0) and jEst > T(0):
        sys.impulseAccum[idxA] += jEst
        if jEst > sys.domImpulse[idxA]:
          sys.domImpulse[idxA] = jEst
          sys.domPoint[idxA] = he.point
          sys.domNormal[idxA] = -he.normal
    if idxB >= 0 and sys.bodies[idxB].cooldown == 0:
      if he.approachSpeed > sys.domApproach[idxB]:
        sys.domApproach[idxB] = he.approachSpeed
      if sys.useHitEventFallback and he.totalNormalImpulse <= T(0) and jEst > T(0):
        sys.impulseAccum[idxB] += jEst
        if jEst > sys.domImpulse[idxB]:
          sys.domImpulse[idxB] = jEst
          sys.domPoint[idxB] = he.point
          sys.domNormal[idxB] = he.normal

  for i in 0 ..< nB:
    if not sys.bodies[i].alive: continue
    if sys.bodies[i].cooldown > 0: continue
    if sys.bodies[i].generation > sys.bodies[i].cfg.maxGeneration: continue
    if not w.arena.isAlive(sys.bodies[i].handle):
      sys.bodies[i].alive = false
      continue
    if sys.impulseAccum[i] >= sys.bodies[i].cfg.impulseThreshold:
      sys.triggerList.add(int32(i))

  if sys.triggerList.len == 0:
    return

  for ti in 0 ..< sys.triggerList.len:
    let bi = int(sys.triggerList[ti])
    let fb = sys.bodies[bi]
    if not w.arena.isAlive(fb.handle): continue
    let di = int(w.arena.denseIndex(fb.handle))
    let pPos = w.arena.sims[di].pos
    let pRot = w.arena.sims[di].rot
    let pLinVel = w.arena.states[di].linVel
    let pAngVel = w.arena.states[di].angVel
    let pInvM = w.arena.sims[di].invMass
    let pMass = if pInvM > T(0): T(1) / pInvM else: T(0)
    let pRest = w.arena.sims[di].restitution
    let pFric = w.arena.sims[di].friction
    let pLinDamp = w.arena.sims[di].linDamping
    let pAngDamp = w.arena.sims[di].angDamping
    let pGravScale = w.arena.sims[di].gravityScale
    let pLayer = w.arena.sims[di].collisionLayer
    let pMask = w.arena.sims[di].collisionMask
    let pCcd = w.arena.metas[di].ccdEnabled
    if pMass < fb.cfg.minFragmentMass * T(2):
      continue

    let impactPtW = sys.domPoint[bi]
    let impactNW = sys.domNormal[bi]
    let impactLocal = rotate(conj(pRot), impactPtW - pPos)
    let impactNLocal = rotate(conj(pRot), impactNW)

    let seeds = generateVoronoiSeeds(
      fb.poly,
      int(fb.cfg.fragmentCount),
      fb.cfg.seedMode,
      impactLocal,
      impactNLocal,
      fb.cfg.radialExponent,
      fb.cfg.rngSeed,
    )
    let (frags, crackArea, allEulerOk) = voronoiFracture(fb.poly, fb.cfg.density, seeds, fb.cfg.minFragmentVolume)
    if frags.len < 2:
      continue

    let jTot = sys.impulseAccum[bi]
    let vApp = sys.domApproach[bi]
    let eAvail =
      if vApp > T(0):
        T(0.5) * jTot * vApp / (T(1) + pRest)
      else:
        T(0.5) * jTot * jTot / max(pMass, T(1e-9))
    let eGriffith = fb.cfg.griffithGc * crackArea
    if fb.cfg.griffithGc > T(0) and eAvail < eGriffith:
      continue

    var beforeSnap: tuple[mass: T, com: Vec3[T], P: Vec3[T], L: Vec3[T], ke: T]
    if checkConservation:
      beforeSnap = computeSystemMomentumAndEnergy(w, [fb.handle])

    let nf = frags.len
    var fMasses = newSeq[T](nf)
    var rWorld = newSeq[Vec3[T]](nf)
    var iWorldArr = newSeq[Mat3[T]](nf)
    var rawDv = newSeq[Vec3[T]](nf)
    for k in 0 ..< nf:
      fMasses[k] = frags[k].mass
      let rW = rotate(pRot, frags[k].localCom)
      rWorld[k] = rW
      let qW = normalize(pRot * frags[k].principalRot)
      let rMat = toMat3(qW)
      let pi = frags[k].principalInertia
      iWorldArr[k] = rMat * diagonalInertia(pi.x, pi.y, pi.z) * transpose(rMat)
      let outDir = (pPos + rW) - impactPtW
      let dLen = length(outDir)
      let uDir = if dLen > T(1e-6): outDir * (T(1) / dLen) else: impactNW
      rawDv[k] = uDir * fb.cfg.maxBlastSpeed

    let surplusE = max(T(0), eAvail - eGriffith) * clamp(fb.cfg.blastFraction, T(0), T(0.5))
    var blastDv, blastDw: seq[Vec3[T]]
    projectMomentumConservingBlast(fMasses, rWorld, iWorldArr, rawDv, surplusE, blastDv, blastDw)

    discard w.destroyBody(fb.handle)
    sys.bodies[bi].alive = false

    var childHandles = newSeqOfCap[BodyHandle](nf)
    for k in 0 ..< nf:
      var verts = frags[k].poly.verts
      if fb.cfg.skinInset > T(0):
        let s = T(1) - fb.cfg.skinInset
        for vi in 0 ..< verts.len:
          verts[vi] = verts[vi] * s
      let cPos = pPos + rWorld[k]
      let cRot = normalize(pRot * frags[k].principalRot)
      let cLinVel = pLinVel + cross(pAngVel, rWorld[k]) + blastDv[k]
      let cAngVel = pAngVel + blastDw[k]
      var def = defaultBodyDef[T](
        convexHullShape(verts, frags[k].hullTris, T(0)),
        btDynamic,
        pos = cPos,
        rot = cRot,
        mass = frags[k].mass,
      )
      def.linVel = cLinVel
      def.angVel = cAngVel
      def.friction = pFric
      def.restitution = pRest
      def.linDamping = pLinDamp
      def.angDamping = pAngDamp
      def.gravityScale = pGravScale
      def.collisionLayer = pLayer
      def.collisionMask = pMask
      def.ccdEnabled = pCcd
      let ch = w.createBody(def)
      childHandles.add(ch)

      if fb.generation + 1 <= fb.cfg.maxGeneration and frags[k].mass >= fb.cfg.minFragmentMass * T(2):
        var childCfg = fb.cfg
        childCfg.rngSeed = childSeed(fb.cfg.rngSeed, k)
        let massRatio = frags[k].mass / max(pMass, T(1e-9))
        childCfg.impulseThreshold = fb.cfg.impulseThreshold * pow(massRatio, T(2.0 / 3.0))
        childCfg.fragmentCount = max(3'i32, fb.cfg.fragmentCount div 2)
        sys.registerFracturable(ch, frags[k].poly, childCfg, fb.generation + 1, fb.cfg.cooldownSteps)

    if checkConservation:
      let afterSnap = computeSystemMomentumAndEnergy(w, childHandles)
      let dM = abs(afterSnap.mass - beforeSnap.mass) / max(beforeSnap.mass, T(1e-12))
      let dP = length(afterSnap.P - beforeSnap.P) / max(length(beforeSnap.P), T(1))
      let dL = length(afterSnap.L - beforeSnap.L) / max(length(beforeSnap.L), T(1))
      if outMaxDm != nil and dM > outMaxDm[]: outMaxDm[] = dM
      if outMaxDp != nil and dP > outMaxDp[]: outMaxDp[] = dP
      if outMaxDl != nil and dL > outMaxDl[]: outMaxDl[] = dL

    sys.lastEvents.add(FractureEvent[T](
      parentHandle: fb.handle,
      generation: fb.generation,
      impactPoint: impactPtW,
      impactNormal: impactNW,
      totalImpulse: jTot,
      availableEnergy: eAvail,
      griffithEnergy: eGriffith,
      crackArea: crackArea,
      allEulerOk: allEulerOk,
      childCount: int32(childHandles.len),
      children: childHandles,
    ))

# ---------------------------------------------------------------------------
# End-to-End Verification Scenarios
# ---------------------------------------------------------------------------
proc runScene1ProjectileVsWall[T: SomeFloat](
  precName: string;
  substeps: int;
  skinInset: T = T(0.001);
  useFallback: bool = true;
  useParallel: bool = false;
  numThreads: int = 1;
  quiet: bool = false;
): uint64 =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = substeps
  cfg.hitEventThreshold = T(0.5)
  var w = initWorld[T](cfg)
  var fsys = initBrittleFractureSystem[T](useHitEventFallback = useFallback)

  let hx = T(0.2); let hy = T(1.0); let hz = T(1.0)
  let wallPoly = makeBoxPolyhedron(hx, hy, hz)
  let wallTris = triangulateFaces(wallPoly)
  let wallDensity = T(2400.0)
  let wallMass = wallDensity * T(8) * hx * hy * hz
  var wallDef = defaultBodyDef[T](
    convexHullShape(wallPoly.verts, wallTris, T(0)),
    btDynamic,
    pos = vec3(T(0), T(0), T(0)),
    mass = wallMass,
  )
  wallDef.restitution = T(0.2)
  wallDef.linVel = vec3(T(0), T(0.1), T(-0.05))
  wallDef.angVel = vec3(T(0.05), T(-0.03), T(0.02))
  let wallH = w.createBody(wallDef)

  fsys.registerFracturable(wallH, wallPoly, FracturableConfig[T](
    impulseThreshold: T(40.0),
    griffithGc: T(80.0),
    density: wallDensity,
    fragmentCount: 16,
    seedMode: fsmImpactRadial,
    radialExponent: T(2.0),
    blastFraction: T(0.15),
    maxBlastSpeed: T(3.0),
    maxGeneration: 0,
    minFragmentMass: T(5.0),
    minFragmentVolume: T(1e-5),
    cooldownSteps: 4,
    skinInset: skinInset,
    rngSeed: 0xC181_0001'u64,
  ))

  var ballDef = defaultBodyDef[T](
    sphereShape(T(0.25)),
    btDynamic,
    pos = vec3(T(-0.65), T(0.15), T(-0.10)),
    mass = T(50.0),
  )
  ballDef.linVel = vec3(T(30.0), T(0), T(0))
  ballDef.restitution = T(0.2)
  discard w.createBody(ballDef)

  var pool: ForkJoinPool
  if useParallel:
    pool = initForkJoinPool(numThreads)

  let dt = T(1.0 / 60.0)
  var maxDm = T(0); var maxDp = T(0); var maxDl = T(0)
  var fracStep = -1
  var fracEvt: FractureEvent[T]
  var nearMeanVol = T(0); var farMeanVol = T(0)

  for step in 0 ..< 70:
    if useParallel:
      w.stepParallel(dt, pool)
    else:
      w.step(dt)
    processFractures(w, fsys, checkConservation = true, addr maxDm, addr maxDp, addr maxDl)
    if fsys.lastEvents.len > 0 and fracStep < 0:
      fracStep = step
      fracEvt = fsys.lastEvents[0]
      type DistVol = tuple[d: T, vol: T]
      var dv = newSeq[DistVol]()
      for ch in fracEvt.children:
        let di = int(w.arena.denseIndex(ch))
        let pos = w.arena.sims[di].pos
        let mass = T(1) / w.arena.sims[di].invMass
        dv.add((length(pos - fracEvt.impactPoint), mass / wallDensity))
      dv.sort(proc(a, b: DistVol): int =
        if a.d < b.d: -1 elif a.d > b.d: 1 else: 0
      )
      let kCheck = min(4, dv.len div 2)
      for i in 0 ..< kCheck:
        nearMeanVol += dv[i].vol
        farMeanVol += dv[dv.len - 1 - i].vol
      if kCheck > 0:
        nearMeanVol = nearMeanVol / T(kCheck)
        farMeanVol = farMeanVol / T(kCheck)

  var maxSpeed = T(0)
  var anyNaN = false
  for i in 0 ..< w.arena.len:
    let spd = length(w.arena.states[i].linVel)
    if classify(spd) in {fcNan, fcInf, fcNegInf}: anyNaN = true
    if spd > maxSpeed: maxSpeed = spd

  result = worldStateHash(w)
  if not quiet:
    echo fmt"[{precName}] Scene1 (sub={substeps}, inset={skinInset:.3f}, fb={useFallback}): fracStep={fracStep} frags={fracEvt.childCount} J={fracEvt.totalImpulse:.1f} E_av={fracEvt.availableEnergy:.1f}J E_Gc={fracEvt.griffithEnergy:.1f}J A_cr={fracEvt.crackArea:.2f}m2"
    echo fmt"         radial: near4={nearMeanVol:.4f} far4={farMeanVol:.4f} ({farMeanVol/max(nearMeanVol, T(1e-9)):.2f}x) dM={maxDm:.2e} dP={maxDp:.2e} dL={maxDl:.2e} euler={fracEvt.allEulerOk} postMaxSpd={maxSpeed:.2f}m/s NaN={anyNaN}"

proc runScene2FallingGlassSlab[T: SomeFloat](precName: string) =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 1
  cfg.hitEventThreshold = T(0.5)
  var w = initWorld[T](cfg)
  var fsys = initBrittleFractureSystem[T](useHitEventFallback = true)

  discard w.createBody(defaultBodyDef[T](
    boxShape(vec3(T(20), T(0.5), T(20))),
    btStatic,
    pos = vec3(T(0), T(-0.5), T(0)),
  ))

  let hx = T(0.6); let hy = T(0.08); let hz = T(0.6)
  let slabPoly = makeBoxPolyhedron(hx, hy, hz)
  let slabTris = triangulateFaces(slabPoly)
  let rho = T(2500.0)
  let mass = rho * T(8) * hx * hy * hz
  var slabDef = defaultBodyDef[T](
    convexHullShape(slabPoly.verts, slabTris, T(0)),
    btDynamic,
    pos = vec3(T(0), T(4.0), T(0)),
    rot = quatFromAxisAngle(normalize(vec3(T(1), T(0), T(0.3))), T(0.25)),
    mass = mass,
  )
  slabDef.restitution = T(0.15)
  let slabH = w.createBody(slabDef)

  fsys.registerFracturable(slabH, slabPoly, FracturableConfig[T](
    impulseThreshold: T(500.0),
    griffithGc: T(10.0),
    density: rho,
    fragmentCount: 10,
    seedMode: fsmImpactRadial,
    radialExponent: T(1.8),
    blastFraction: T(0.08),
    maxBlastSpeed: T(1.5),
    maxGeneration: 1, # gen 0 -> gen 1 -> gen 2
    minFragmentMass: T(4.0),
    minFragmentVolume: T(1e-5),
    cooldownSteps: 5,
    skinInset: T(0.001),
    rngSeed: 0xC181_0002'u64,
  ))

  var gen0Events = 0; var gen1Events = 0
  var gen0Step = -1; var firstGen1Step = -1
  var allEuler = true
  let dt = T(1.0 / 60.0)

  for step in 0 ..< 140:
    if step == 85:
      # Drop a 40 kg steel hammer onto settled gen-1 glass shards
      var hDef = defaultBodyDef[T](
        sphereShape(T(0.35)),
        btDynamic,
        pos = vec3(T(0.0), T(2.5), T(0.0)),
        mass = T(40.0),
      )
      hDef.linVel = vec3(T(0), T(-14.0), T(0))
      discard w.createBody(hDef)
    w.step(dt)
    processFractures(w, fsys)
    for ev in fsys.lastEvents:
      if not ev.allEulerOk: allEuler = false
      if ev.generation == 0:
        inc gen0Events
        gen0Step = step
      elif ev.generation == 1:
        inc gen1Events
        if firstGen1Step < 0: firstGen1Step = step

  echo fmt"[{precName}] Scene2 FallingGlass (sub=1): gen0={gen0Events} (step={gen0Step}) gen1={gen1Events} (firstStep={firstGen1Step}, delta={firstGen1Step - gen0Step}>=cooldown=5) euler={allEuler} bodies={w.arena.len}"

proc runScene3ZeroAllocSubThreshold[T: SomeFloat](precName: string; useBoxParent: bool) =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  var w = initWorld[T](cfg)
  var fsys = initBrittleFractureSystem[T](useHitEventFallback = true)

  discard w.createBody(defaultBodyDef[T](
    boxShape(vec3(T(10), T(0.5), T(10))),
    btStatic,
    pos = vec3(T(0), T(-0.5), T(0)),
  ))

  let poly = makeBoxPolyhedron(T(0.5), T(0.5), T(0.5))
  let tris = triangulateFaces(poly)
  let shape = if useBoxParent: boxShape(vec3(T(0.5), T(0.5), T(0.5))) else: convexHullShape(poly.verts, tris, T(0))
  let h = w.createBody(defaultBodyDef[T](shape, btDynamic, pos = vec3(T(0), T(0.52), T(0)), mass = T(100.0)))
  fsys.registerFracturable(h, poly, FracturableConfig[T](
    impulseThreshold: T(5000.0),
    griffithGc: T(100.0),
    density: T(100.0),
    fragmentCount: 8,
    seedMode: fsmUniform,
    radialExponent: T(1.5),
    blastFraction: T(0.1),
    maxBlastSpeed: T(1.0),
    maxGeneration: 0,
    minFragmentMass: T(1.0),
    minFragmentVolume: T(1e-5),
    cooldownSteps: 4,
    skinInset: T(0),
    rngSeed: 0xC181_0003'u64,
  ))

  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 20:
    w.step(dt)
    processFractures(w, fsys)

  when defined(nimAllocStats):
    let s0 = getAllocStats()
  var anyFrac = false
  for _ in 0 ..< 200:
    w.step(dt)
    processFractures(w, fsys)
    if fsys.lastEvents.len > 0: anyFrac = true
  when defined(nimAllocStats):
    let s1 = getAllocStats()
    let label = if useBoxParent: "boxShape" else: "skConvexHull"
    echo fmt"[{precName}] Scene3 SteadyState ({label}, 200 steps): anyFrac={anyFrac} allocDelta={s1 - s0}"
  else:
    echo fmt"[{precName}] Scene3 SteadyState (200 steps): anyFrac={anyFrac}"

proc runScene4Determinism[T: SomeFloat](precName: string) =
  let hS  = runScene1ProjectileVsWall[T](precName, substeps = 1, skinInset = T(0.0), useFallback = false, useParallel = false, quiet = false)
  let hT1 = runScene1ProjectileVsWall[T](precName, substeps = 1, skinInset = T(0.0), useFallback = false, useParallel = true, numThreads = 1, quiet = true)
  let hT4 = runScene1ProjectileVsWall[T](precName, substeps = 1, skinInset = T(0.0), useFallback = false, useParallel = true, numThreads = 4, quiet = true)
  let hT8 = runScene1ProjectileVsWall[T](precName, substeps = 1, skinInset = T(0.0), useFallback = false, useParallel = true, numThreads = 8, quiet = true)
  let eq = (hS == hT1) and (hS == hT4) and (hS == hT8)
  echo fmt"[{precName}] Scene4 Determinism (sub=1, SHATTERED): S=0x{hS:016x} T1=0x{hT1:016x} T4=0x{hT4:016x} T8=0x{hT8:016x} PARITY={eq}"
  doAssert eq, "Determinism mismatch!"

when isMainModule:
  echo "=== Cycle 181 (Slot 1) Brittle Fracture World Coupling Prototype ==="
  # Scene 1a (inset=0.0, exact conservation + S==T1==T4==T8), 1b (inset=0.001), 1c (substeps=4 trap)
  runScene4Determinism[float64]("f64")
  discard runScene1ProjectileVsWall[float64]("f64", substeps = 1, skinInset = 0.001, useFallback = false)
  discard runScene1ProjectileVsWall[float64]("f64", substeps = 4, skinInset = 0.0,   useFallback = false)
  runScene2FallingGlassSlab[float64]("f64")
  runScene3ZeroAllocSubThreshold[float64]("f64", useBoxParent = true)
  runScene3ZeroAllocSubThreshold[float64]("f64", useBoxParent = false)
  echo "---"
  runScene4Determinism[float32]("f32")
  discard runScene1ProjectileVsWall[float32]("f32", substeps = 1, skinInset = 0.001'f32, useFallback = false)
  discard runScene1ProjectileVsWall[float32]("f32", substeps = 4, skinInset = 0.0'f32,   useFallback = false)
  runScene2FallingGlassSlab[float32]("f32")
  runScene3ZeroAllocSubThreshold[float32]("f32", useBoxParent = true)
  runScene3ZeroAllocSubThreshold[float32]("f32", useBoxParent = false)
