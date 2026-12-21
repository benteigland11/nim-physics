## Pure-Nim, zero-dependency 3D Dynamic BVH-Accelerated Radiative View-Factor Engine
## parameterized over `T: SomeFloat` (`float32` & `float64`).
##
## Features:
## - 4D Quasi-Monte-Carlo samplers: SplitMix64 PRNG, 4D Halton (bases 2,3,5,7 with
##   Cranley-Patterson shift), and 4D Roberts R4 generalized golden ratio lattice.
## - Duff et al. (2017) branchless ONB for Malley cosine-weighted hemisphere sampling.
## - Patch primitives: single-sided Quad, single-sided Disc, exterior & inward Sphere.
## - Fixed-stack zero-allocation BVH ray traversal + Sinkhorn-Knopp reciprocity/closure
##   projection + Gebhart-Oppenheim gray-body exchange matrix W & ambient vector w_a.
## - Pose-dirty caching for moving/occluding enclosures.

import std/math

type
  VfVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  VfQuat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  VfTransform*[T: SomeFloat] = object
    translation*: VfVec3[T]
    rotation*: VfQuat[T]

  VfAabb*[T: SomeFloat] = object
    min*, max*: VfVec3[T]

  QmcSamplerKind* = enum
    qskPrng, qskHalton4D, qskRobertsR4

  RadiativePatchKind* = enum
    rpkQuad, rpkDisc, rpkSphere

  RadiativePatch*[T: SomeFloat] = object
    kind*: RadiativePatchKind
    groupId*: int32
    worldXform*, lastXform*: VfTransform[T]
    hx*, hy*, radius*, area*, emissivity*: T
    inwardFacing*: bool

  VfBvhNode[T: SomeFloat] = object
    bounds: VfAabb[T]
    left, right, patchIdx: int32

  RadiativeScratch* = object
    s64*, a64*, d*, e64*, rSqrt*, sa*: seq[float64]
    mMat*, lMat*, rhs*, sol*: seq[float64]

  DynamicViewFactorEnclosure*[T: SomeFloat] = object
    patches*: seq[RadiativePatch[T]]
    nodes: seq[VfBvhNode[T]]
    rootNode: int32
    sampler*: QmcSamplerKind
    raysPerPatch*: int
    closedEnclosure*: bool
    posEps*, rotEps*: T
    rawF*, symS*, wMat*, wAmb*, areasBuf*, epsBuf*: seq[T]
    scratch*: RadiativeScratch
    refreshCount*, cacheHitCount*: int

func vfVec3*[T: SomeFloat](x, y, z: T): VfVec3[T] {.inline.} =
  VfVec3[T](x: x, y: y, z: z)

func vfIdentityQuat*[T: SomeFloat](): VfQuat[T] {.inline.} =
  VfQuat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func vfQuatFromAxisAngle*[T: SomeFloat](axis: VfVec3[T]; angle: T): VfQuat[T] {.inline.} =
  let half = angle * T(0.5)
  let s = sin(half)
  let n = sqrt(axis.x * axis.x + axis.y * axis.y + axis.z * axis.z)
  let invN = if n > T(1e-12): T(1) / n else: T(0)
  VfQuat[T](x: axis.x * invN * s, y: axis.y * invN * s, z: axis.z * invN * s, w: cos(half))

func `+`[T: SomeFloat](a, b: VfVec3[T]): VfVec3[T] {.inline.} =
  VfVec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`[T: SomeFloat](a, b: VfVec3[T]): VfVec3[T] {.inline.} =
  VfVec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `*`[T: SomeFloat](a: VfVec3[T]; s: T): VfVec3[T] {.inline.} =
  VfVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func `-`[T: SomeFloat](a: VfVec3[T]): VfVec3[T] {.inline.} =
  VfVec3[T](x: -a.x, y: -a.y, z: -a.z)

func dot[T: SomeFloat](a, b: VfVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func dotQ[T: SomeFloat](a, b: VfQuat[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w

func lengthSq[T: SomeFloat](a: VfVec3[T]): T {.inline.} =
  dot(a, a)

func normalize[T: SomeFloat](a: VfVec3[T]): VfVec3[T] {.inline.} =
  let l = sqrt(lengthSq(a))
  if l > T(1e-15): a * (T(1) / l) else: vfVec3(T(0), T(0), T(1))

func conj[T: SomeFloat](q: VfQuat[T]): VfQuat[T] {.inline.} =
  VfQuat[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)

func rotate[T: SomeFloat](q: VfQuat[T]; v: VfVec3[T]): VfVec3[T] {.inline.} =
  let tx = T(2) * (q.y * v.z - q.z * v.y)
  let ty = T(2) * (q.z * v.x - q.x * v.z)
  let tz = T(2) * (q.x * v.y - q.y * v.x)
  VfVec3[T](
    x: v.x + q.w * tx + (q.y * tz - q.z * ty),
    y: v.y + q.w * ty + (q.z * tx - q.x * tz),
    z: v.z + q.w * tz + (q.x * ty - q.y * tx),
  )

func duffOnb[T: SomeFloat](n: VfVec3[T]): tuple[t1, t2: VfVec3[T]] {.inline.} =
  let s = if n.z < T(0): T(-1) else: T(1)
  let a = T(-1) / (s + n.z)
  let b = n.x * n.y * a
  (vfVec3(T(1) + s * n.x * n.x * a, s * b, -s * n.x),
   vfVec3(b, s + n.y * n.y * a, -n.y))

func splitMix64(state: var uint64): uint64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func u64ToUnit(x: uint64): float64 {.inline.} =
  float64(x shr 11) * (1.0 / 9007199254740992.0)

func radicalInverse(idx, base: int): float64 {.inline.} =
  let invBase = 1.0 / float64(base)
  var invBaseN = invBase
  var n = idx
  var res = 0.0
  while n > 0:
    res += float64(n mod base) * invBaseN
    n = n div base
    invBaseN *= invBase
  res

func frac1(x: float64): float64 {.inline.} =
  x - floor(x)

const
  R4A0 = 0.8566748838545029
  R4A1 = 0.7338918566271260
  R4A2 = 0.6287067210378087
  R4A3 = 0.5385972572236101

func initQuadPatch*[T: SomeFloat](
  hx, hy, emissivity: T;
  worldXform: VfTransform[T];
  groupId: int32 = 0'i32;
): RadiativePatch[T] =
  RadiativePatch[T](
    kind: rpkQuad, groupId: groupId, worldXform: worldXform,
    lastXform: VfTransform[T](translation: vfVec3(T(1e20), T(1e20), T(1e20)), rotation: vfIdentityQuat[T]()),
    hx: hx, hy: hy, radius: T(0), area: T(4) * hx * hy,
    emissivity: clamp(emissivity, T(0), T(1)), inwardFacing: false,
  )

func initDiscPatch*[T: SomeFloat](
  radius, emissivity: T;
  worldXform: VfTransform[T];
  groupId: int32 = 0'i32;
): RadiativePatch[T] =
  RadiativePatch[T](
    kind: rpkDisc, groupId: groupId, worldXform: worldXform,
    lastXform: VfTransform[T](translation: vfVec3(T(1e20), T(1e20), T(1e20)), rotation: vfIdentityQuat[T]()),
    hx: radius, hy: radius, radius: radius, area: T(PI) * radius * radius,
    emissivity: clamp(emissivity, T(0), T(1)), inwardFacing: false,
  )

func initSpherePatch*[T: SomeFloat](
  radius, emissivity: T;
  worldXform: VfTransform[T];
  inwardFacing: bool = false;
  groupId: int32 = 0'i32;
): RadiativePatch[T] =
  RadiativePatch[T](
    kind: rpkSphere, groupId: groupId, worldXform: worldXform,
    lastXform: VfTransform[T](translation: vfVec3(T(1e20), T(1e20), T(1e20)), rotation: vfIdentityQuat[T]()),
    hx: radius, hy: radius, radius: radius, area: T(4.0 * PI) * radius * radius,
    emissivity: clamp(emissivity, T(0), T(1)), inwardFacing: inwardFacing,
  )

func patchAabb*[T: SomeFloat](p: RadiativePatch[T]): VfAabb[T] {.inline.} =
  let pad = T(1e-4)
  if p.kind == rpkSphere:
    let r = vfVec3(p.radius + pad, p.radius + pad, p.radius + pad)
    return VfAabb[T](min: p.worldXform.translation - r, max: p.worldXform.translation + r)
  let ex = if p.kind == rpkQuad: p.hx else: p.radius
  let ey = if p.kind == rpkQuad: p.hy else: p.radius
  let u = rotate(p.worldXform.rotation, vfVec3(ex, T(0), T(0)))
  let v = rotate(p.worldXform.rotation, vfVec3(T(0), ey, T(0)))
  let n = rotate(p.worldXform.rotation, vfVec3(T(0), T(0), pad))
  let ext = vfVec3(abs(u.x) + abs(v.x) + abs(n.x), abs(u.y) + abs(v.y) + abs(n.y), abs(u.z) + abs(v.z) + abs(n.z))
  VfAabb[T](min: p.worldXform.translation - ext, max: p.worldXform.translation + ext)

func mergeAabb[T: SomeFloat](a, b: VfAabb[T]): VfAabb[T] {.inline.} =
  VfAabb[T](
    min: vfVec3(min(a.min.x, b.min.x), min(a.min.y, b.min.y), min(a.min.z, b.min.z)),
    max: vfVec3(max(a.max.x, b.max.x), max(a.max.y, b.max.y), max(a.max.z, b.max.z)),
  )

func rayAabb[T: SomeFloat](o, d: VfVec3[T]; b: VfAabb[T]; maxFrac: T): tuple[hit: bool, t: T] {.inline.} =
  var tmin = T(0); var tmax = maxFrac
  template slab(ov, dv, b0, b1: T) =
    if dv == T(0):
      if ov < b0 or ov > b1: return (false, maxFrac)
    else:
      let invD = T(1) / dv
      var t0 = (b0 - ov) * invD
      var t1 = (b1 - ov) * invD
      if t0 > t1: swap(t0, t1)
      if t0 > tmin: tmin = t0
      if t1 < tmax: tmax = t1
      if tmin > tmax: return (false, maxFrac)
  slab(o.x, d.x, b.min.x, b.max.x)
  slab(o.y, d.y, b.min.y, b.max.y)
  slab(o.z, d.z, b.min.z, b.max.z)
  if tmin <= tmax and tmax >= T(0) and tmin <= maxFrac: (true, max(T(0), tmin))
  else: (false, maxFrac)

func intersectPatch*[T: SomeFloat](p: RadiativePatch[T]; orig, dir: VfVec3[T]; tMin, tMax: T): tuple[hit: bool, t: T] {.inline.} =
  case p.kind
  of rpkQuad, rpkDisc:
    let invR = conj(p.worldXform.rotation)
    let oL = rotate(invR, orig - p.worldXform.translation)
    let dL = rotate(invR, dir)
    if dL.z >= T(-1e-12): return (false, tMax)
    let t = -oL.z / dL.z
    if t <= tMin or t >= tMax: return (false, tMax)
    let px = oL.x + dL.x * t
    let py = oL.y + dL.y * t
    if p.kind == rpkQuad:
      if abs(px) <= p.hx and abs(py) <= p.hy: return (true, t)
    else:
      if px * px + py * py <= p.radius * p.radius: return (true, t)
    (false, tMax)
  of rpkSphere:
    let a = dot(dir, dir)
    if a <= T(1e-24): return (false, tMax)
    let m = orig - p.worldXform.translation
    let b = dot(m, dir)
    let c = dot(m, m) - p.radius * p.radius
    let disc = b * b - a * c
    if disc < T(0): return (false, tMax)
    let sd = sqrt(disc)
    let t = if p.inwardFacing: (-b + sd) / a else: (-b - sd) / a
    if t > tMin and t < tMax: (true, t) else: (false, tMax)

func buildBvhRec[T: SomeFloat](
  nodes: var seq[VfBvhNode[T]];
  indices: var seq[int32];
  aabbs: openArray[VfAabb[T]];
  lo, hi: int;
): int32 =
  let nodeIdx = int32(nodes.len)
  nodes.add(VfBvhNode[T](left: -1'i32, right: -1'i32, patchIdx: -1'i32))
  if hi - lo == 1:
    let pi = indices[lo]
    nodes[nodeIdx].bounds = aabbs[int(pi)]
    nodes[nodeIdx].patchIdx = pi
    return nodeIdx
  var box = aabbs[int(indices[lo])]
  for k in (lo + 1) ..< hi:
    box = mergeAabb(box, aabbs[int(indices[k])])
  nodes[nodeIdx].bounds = box
  let ex = box.max.x - box.min.x
  let ey = box.max.y - box.min.y
  let ez = box.max.z - box.min.z
  let axis = if ex >= ey and ex >= ez: 0 elif ey >= ez: 1 else: 2
  for i in (lo + 1) ..< hi:
    let key = indices[i]
    let kv =
      if axis == 0: aabbs[int(key)].min.x + aabbs[int(key)].max.x
      elif axis == 1: aabbs[int(key)].min.y + aabbs[int(key)].max.y
      else: aabbs[int(key)].min.z + aabbs[int(key)].max.z
    var j = i - 1
    while j >= lo:
      let jv =
        if axis == 0: aabbs[int(indices[j])].min.x + aabbs[int(indices[j])].max.x
        elif axis == 1: aabbs[int(indices[j])].min.y + aabbs[int(indices[j])].max.y
        else: aabbs[int(indices[j])].min.z + aabbs[int(indices[j])].max.z
      if jv <= kv: break
      indices[j + 1] = indices[j]
      dec j
    indices[j + 1] = key
  let mid = (lo + hi) div 2
  let l = buildBvhRec(nodes, indices, aabbs, lo, mid)
  let r = buildBvhRec(nodes, indices, aabbs, mid, hi)
  nodes[nodeIdx].left = l
  nodes[nodeIdx].right = r
  nodeIdx

func ensureScratch(sc: var RadiativeScratch; n: int) =
  let n2 = n * n
  if sc.s64.len < n2: sc.s64.setLen(n2)
  if sc.a64.len < n: sc.a64.setLen(n)
  if sc.d.len < n: sc.d.setLen(n)
  if sc.e64.len < n: sc.e64.setLen(n)
  if sc.rSqrt.len < n: sc.rSqrt.setLen(n)
  if sc.sa.len < n: sc.sa.setLen(n)
  if sc.mMat.len < n2: sc.mMat.setLen(n2)
  if sc.lMat.len < n2: sc.lMat.setLen(n2)
  if sc.rhs.len < n: sc.rhs.setLen(n)
  if sc.sol.len < n: sc.sol.setLen(n)

func projectSymmetricViewFactors*[T: SomeFloat](
  areas, rawF: openArray[T];
  n: int;
  closedEnclosure: bool;
  outS: var seq[T];
  sc: var RadiativeScratch;
  maxIters: int = 500;
  tol: float64 = 1e-13;
): tuple[iters: int, maxClosureErr: float64] =
  if outS.len < n * n: outS.setLen(n * n)
  if n <= 0: return (0, 0.0)
  ensureScratch(sc, n)
  for i in 0 ..< n: sc.a64[i] = max(0.0, float64(areas[i]))
  for i in 0 ..< n:
    for j in i ..< n:
      let sij = 0.5 * (sc.a64[i] * max(0.0, float64(rawF[i * n + j])) +
                       sc.a64[j] * max(0.0, float64(rawF[j * n + i])))
      sc.s64[i * n + j] = sij; sc.s64[j * n + i] = sij
  var it = 0; var maxErr = 0.0
  for iter in 0 ..< maxIters:
    it = iter + 1; maxErr = 0.0; var anyScale = false
    for i in 0 ..< n:
      var rs = 0.0
      for j in 0 ..< n: rs += sc.s64[i * n + j]
      if sc.a64[i] <= 0.0 or rs <= 0.0: sc.d[i] = 1.0
      elif closedEnclosure:
        let err = abs(rs - sc.a64[i]) / sc.a64[i]
        if err > maxErr: maxErr = err
        sc.d[i] = sqrt(sc.a64[i] / rs); anyScale = true
      else:
        if rs > sc.a64[i]:
          let err = (rs - sc.a64[i]) / sc.a64[i]
          if err > maxErr: maxErr = err
          sc.d[i] = sqrt(sc.a64[i] / rs); anyScale = true
        else: sc.d[i] = 1.0
    if not anyScale or maxErr <= tol: break
    for i in 0 ..< n:
      let di = sc.d[i]
      for j in i ..< n:
        let v = di * sc.s64[i * n + j] * sc.d[j]
        sc.s64[i * n + j] = v; sc.s64[j * n + i] = v
  for k in 0 ..< n * n: outS[k] = T(sc.s64[k])
  (it, maxErr)

func buildGrayBodyExchangeMatrix*[T: SomeFloat](
  areas, emissivity, symS: openArray[T];
  n: int;
  outW, outWa: var seq[T];
  sc: var RadiativeScratch;
): bool =
  if outW.len < n * n: outW.setLen(n * n)
  if outWa.len < n: outWa.setLen(n)
  if n <= 0: return true
  ensureScratch(sc, n)
  for i in 0 ..< n:
    sc.a64[i] = max(0.0, float64(areas[i]))
    sc.e64[i] = clamp(float64(emissivity[i]), 0.0, 1.0)
    sc.rSqrt[i] = sqrt(max(0.0, 1.0 - sc.e64[i]))
    var rs = 0.0
    for j in 0 ..< n: rs += max(0.0, float64(symS[i * n + j]))
    sc.sa[i] = max(0.0, sc.a64[i] - rs)
  for i in 0 ..< n:
    for j in 0 ..< n:
      let sij = max(0.0, float64(symS[i * n + j]))
      sc.mMat[i * n + j] = (if i == j: sc.a64[i] else: 0.0) - sc.rSqrt[i] * sij * sc.rSqrt[j]
      sc.lMat[i * n + j] = 0.0
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = sc.mMat[i * n + j]
      for k in 0 ..< j: s -= sc.lMat[i * n + k] * sc.lMat[j * n + k]
      if i == j:
        if s <= 1e-30: return false
        sc.lMat[i * n + j] = sqrt(s)
      else:
        sc.lMat[i * n + j] = s / sc.lMat[j * n + j]
  template solveChol() =
    for i in 0 ..< n:
      var s = sc.rhs[i]
      for k in 0 ..< i: s -= sc.lMat[i * n + k] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]
    for i in countdown(n - 1, 0):
      var s = sc.sol[i]
      for k in (i + 1) ..< n: s -= sc.lMat[k * n + i] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]
  for j in 0 ..< n:
    for i in 0 ..< n: sc.rhs[i] = sc.rSqrt[i] * max(0.0, float64(symS[i * n + j]))
    solveChol()
    for i in 0 ..< n:
      var corr = 0.0
      for k in 0 ..< n: corr += max(0.0, float64(symS[i * n + k])) * sc.rSqrt[k] * sc.sol[k]
      outW[i * n + j] = T(max(0.0, sc.e64[i] * (max(0.0, float64(symS[i * n + j])) + corr) * sc.e64[j]))
  for i in 0 ..< n:
    outW[i * n + i] = T(0)
    for j in (i + 1) ..< n:
      let avg = T(0.5) * (outW[i * n + j] + outW[j * n + i])
      outW[i * n + j] = avg; outW[j * n + i] = avg
  for i in 0 ..< n: sc.rhs[i] = sc.rSqrt[i] * sc.sa[i]
  solveChol()
  for i in 0 ..< n:
    var corr = 0.0
    for k in 0 ..< n: corr += max(0.0, float64(symS[i * n + k])) * sc.rSqrt[k] * sc.sol[k]
    outWa[i] = T(max(0.0, sc.e64[i] * (sc.sa[i] + corr)))
  true

func initDynamicViewFactorEnclosure*[T: SomeFloat](
  patches: openArray[RadiativePatch[T]];
  closedEnclosure: bool = false;
  raysPerPatch: int = 1024;
  sampler: QmcSamplerKind = qskRobertsR4;
  posEps: T = T(1e-6);
  rotEps: T = T(1e-6);
): DynamicViewFactorEnclosure[T] =
  let n = patches.len
  result.patches = @patches
  result.sampler = sampler
  result.raysPerPatch = max(1, raysPerPatch)
  result.closedEnclosure = closedEnclosure
  result.posEps = posEps
  result.rotEps = rotEps
  result.rootNode = -1'i32
  result.rawF = newSeq[T](n * n)
  result.symS = newSeq[T](n * n)
  result.wMat = newSeq[T](n * n)
  result.wAmb = newSeq[T](n)
  result.areasBuf = newSeq[T](n)
  result.epsBuf = newSeq[T](n)
  ensureScratch(result.scratch, n)

func refreshEnclosure*[T: SomeFloat](
  enc: var DynamicViewFactorEnclosure[T];
  forceRefresh: bool = false;
): bool =
  let n = enc.patches.len
  if n == 0: return false
  var dirty = forceRefresh or enc.rootNode < 0'i32
  let posEps2 = enc.posEps * enc.posEps
  for i in 0 ..< n:
    let dp = lengthSq(enc.patches[i].worldXform.translation - enc.patches[i].lastXform.translation)
    let dq = abs(dotQ(enc.patches[i].worldXform.rotation, enc.patches[i].lastXform.rotation))
    if dp > posEps2 or (T(1) - dq) > enc.rotEps:
      dirty = true
      enc.patches[i].lastXform = enc.patches[i].worldXform
  if not dirty:
    inc enc.cacheHitCount
    return false
  inc enc.refreshCount
  var aabbs = newSeq[VfAabb[T]](n)
  var idxs = newSeq[int32](n)
  for i in 0 ..< n:
    aabbs[i] = patchAabb(enc.patches[i])
    idxs[i] = int32(i)
  enc.nodes.setLen(0)
  enc.rootNode = buildBvhRec(enc.nodes, idxs, aabbs, 0, n)

  for k in 0 ..< n * n: enc.rawF[k] = T(0)
  let nRays = max(1, enc.raysPerPatch)
  let invN = T(1) / T(nRays)
  let epsOrg = when T is float32: T(1e-4) else: T(1e-7)
  let tMax = T(1e6)

  for i in 0 ..< n:
    let pi = enc.patches[i]
    let selfCanHit = pi.kind == rpkSphere and pi.inwardFacing
    var rng = uint64(i + 1) * 0x9e3779b97f4a7c15'u64 xor 0xbf58476d1ce4e5b9'u64
    var shSeed =
      if enc.sampler == qskHalton4D: uint64(i + 1) * 0x9e3779b97f4a7c15'u64
      else: uint64(i + 1) * 0x517cc1b727220a95'u64
    let sh0 = u64ToUnit(splitMix64(shSeed))
    let sh1 = u64ToUnit(splitMix64(shSeed))
    let sh2 = u64ToUnit(splitMix64(shSeed))
    let sh3 = u64ToUnit(splitMix64(shSeed))

    for r in 0 ..< nRays:
      var u0, u1, u2, u3: float64
      case enc.sampler
      of qskPrng:
        u0 = u64ToUnit(splitMix64(rng)); u1 = u64ToUnit(splitMix64(rng))
        u2 = u64ToUnit(splitMix64(rng)); u3 = u64ToUnit(splitMix64(rng))
      of qskHalton4D:
        let k = r + 1
        u0 = frac1(radicalInverse(k, 2) + sh0); u1 = frac1(radicalInverse(k, 3) + sh1)
        u2 = frac1(radicalInverse(k, 5) + sh2); u3 = frac1(radicalInverse(k, 7) + sh3)
      of qskRobertsR4:
        let kf = float64(r + 1)
        u0 = frac1(sh0 + kf * R4A0); u1 = frac1(sh1 + kf * R4A1)
        u2 = frac1(sh2 + kf * R4A2); u3 = frac1(sh3 + kf * R4A3)

      var orig, nrm: VfVec3[T]
      case pi.kind
      of rpkQuad:
        let lx = T((2.0 * u0 - 1.0) * float64(pi.hx))
        let ly = T((2.0 * u1 - 1.0) * float64(pi.hy))
        orig = pi.worldXform.translation + rotate(pi.worldXform.rotation, vfVec3(lx, ly, T(0)))
        nrm = normalize(rotate(pi.worldXform.rotation, vfVec3(T(0), T(0), T(1))))
      of rpkDisc:
        let rd = sqrt(max(0.0, u0)) * float64(pi.radius)
        let phi = 2.0 * PI * u1
        orig = pi.worldXform.translation + rotate(pi.worldXform.rotation, vfVec3(T(rd * cos(phi)), T(rd * sin(phi)), T(0)))
        nrm = normalize(rotate(pi.worldXform.rotation, vfVec3(T(0), T(0), T(1))))
      of rpkSphere:
        let z = 1.0 - 2.0 * u0
        let rr = sqrt(max(0.0, 1.0 - z * z))
        let phi = 2.0 * PI * u1
        let dUnit = vfVec3(T(rr * cos(phi)), T(rr * sin(phi)), T(z))
        orig = pi.worldXform.translation + dUnit * pi.radius
        nrm = if pi.inwardFacing: -dUnit else: dUnit

      let rad = sqrt(max(0.0, u2))
      let ang = 2.0 * PI * u3
      let (t1, t2) = duffOnb(nrm)
      let dir = normalize(t1 * T(rad * cos(ang)) + t2 * T(rad * sin(ang)) + nrm * T(sqrt(max(0.0, 1.0 - u2))))
      let rayOrig = orig + nrm * epsOrg

      var curMax = tMax
      var bestHit = -1'i32
      let rootT = rayAabb(rayOrig, dir, enc.nodes[enc.rootNode].bounds, curMax)
      if rootT.hit:
        var stack: array[64, tuple[idx: int32, dist: T]]
        var sp = 1
        stack[0] = (enc.rootNode, rootT.t)
        while sp > 0:
          dec sp
          let top = stack[sp]
          if top.dist > curMax: continue
          let nd = enc.nodes[top.idx]
          if nd.patchIdx >= 0'i32:
            if nd.patchIdx != int32(i) or selfCanHit:
              let h = intersectPatch(enc.patches[int(nd.patchIdx)], rayOrig, dir, T(0), curMax)
              if h.hit:
                bestHit = nd.patchIdx
                curMax = h.t
          else:
            let hl = rayAabb(rayOrig, dir, enc.nodes[nd.left].bounds, curMax)
            let hr = rayAabb(rayOrig, dir, enc.nodes[nd.right].bounds, curMax)
            if hl.hit and hr.hit and sp + 2 <= 64:
              if hl.t <= hr.t:
                stack[sp] = (nd.right, hr.t); inc sp
                stack[sp] = (nd.left, hl.t); inc sp
              else:
                stack[sp] = (nd.left, hl.t); inc sp
                stack[sp] = (nd.right, hr.t); inc sp
            elif hl.hit and sp < 64:
              stack[sp] = (nd.left, hl.t); inc sp
            elif hr.hit and sp < 64:
              stack[sp] = (nd.right, hr.t); inc sp
      if bestHit >= 0'i32:
        enc.rawF[i * n + int(bestHit)] += invN

  for i in 0 ..< n:
    enc.areasBuf[i] = enc.patches[i].area
    enc.epsBuf[i] = enc.patches[i].emissivity
  discard projectSymmetricViewFactors(enc.areasBuf, enc.rawF, n, enc.closedEnclosure, enc.symS, enc.scratch)
  discard buildGrayBodyExchangeMatrix(enc.areasBuf, enc.epsBuf, enc.symS, n, enc.wMat, enc.wAmb, enc.scratch)
  true

func viewFactorMatrix*[T: SomeFloat](enc: DynamicViewFactorEnclosure[T]): seq[T] =
  let n = enc.patches.len
  result = newSeq[T](n * n)
  for i in 0 ..< n:
    let ai = enc.patches[i].area
    if ai > T(0):
      let invA = T(1) / ai
      for j in 0 ..< n:
        result[i * n + j] = enc.symS[i * n + j] * invA
