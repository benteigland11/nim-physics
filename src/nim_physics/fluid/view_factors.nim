## Dynamic BVH-Accelerated Radiative View-Factor Engine F_ij(q(t))
## parameterized over `T: SomeFloat` (`float32` & `float64`).
##
## Features:
## - 4D Quasi-Monte-Carlo samplers: SplitMix64 PRNG, 4D Halton (bases 2,3,5,7 with
##   Cranley-Patterson shift), and 4D Roberts R4 generalized golden ratio lattice.
## - Duff et al. (2017) branchless ONB (via `universal-onb3d-nim`) for Malley
##   cosine-weighted hemisphere sampling.
## - Patch primitives: single-sided Quad, single-sided Disc, and exterior/inward Sphere.
## - Zero-allocation ordered closest-first BVH raycast (`raycastNoAlloc`) +
##   zero-allocation Sinkhorn-Knopp & Gebhart-Oppenheim Cholesky projection.
## - Deterministic parallel-over-patches tracing via `ForkJoinPool` (S == T1 == T4 == T8).
## - Pose-dirty caching with configurable translational/rotational tolerances.

import std/math
import ../math/[vec3, quat, transform, aabb]
import ../collision/[broadphase, queries]
import ../parallel/pool
import ./rheology
import ../../../cg/universal_onb3d_nim/src/onb3d_lib

type
  QmcSamplerKind* = enum
    qskPrng,      ## SplitMix64 deterministic pseudo-random Monte Carlo
    qskHalton4D,  ## 4D Halton (bases 2, 3, 5, 7) with per-patch Cranley-Patterson shift
    qskRobertsR4  ## 4D Roberts (2018) generalized golden ratio Kronecker lattice

  RadiativePatchKind* = enum
    rpkQuad,      ## Planar rectangle in local XY ([-hx, hx] x [-hy, hy]), emitting normal +Z
    rpkDisc,      ## Planar disc in local XY (radius), emitting normal +Z
    rpkSphere     ## Sphere of radius (inwardFacing = false: exterior; true: concave inner wall)

  RadiativePatch*[T: SomeFloat] = object
    kind*: RadiativePatchKind
    thermalKind*: uint8
    thermalOwn*, thermalSub*: int32
    localXform*, worldXform*, lastXform*: Transform[T]
    hx*, hy*, radius*, area*, emissivity*: T
    inwardFacing*: bool
    proxy*: ProxyId

  DynamicRadiativeEnclosure*[T: SomeFloat] = object
    patches*: seq[RadiativePatch[T]]
    bvh*: DynamicBvh[T]
    sampler*: QmcSamplerKind
    raysPerPatch*: int
    closedEnclosure*: bool
    posEps*, rotEps*: T
    rawF*, symS*, wMat*, wAmb*, areasBuf*, epsBuf*: seq[T]
    scratch*: RadiativeEnclosureScratch
    refreshCount*, cacheHitCount*: int

# Roberts (2018) R4 Kronecker lattice constants: phi_4^5 = phi_4 + 1
const
  R4Alpha0 = 0.8566748838545029
  R4Alpha1 = 0.7338918566271260
  R4Alpha2 = 0.6287067210378087
  R4Alpha3 = 0.5385972572236101

func vfSplitMix64(state: var uint64): uint64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func vfU64ToUnit(x: uint64): float64 {.inline.} =
  float64(x shr 11) * (1.0 / 9007199254740992.0)

func vfRadicalInverse(idx: int; base: int): float64 {.inline.} =
  let invBase = 1.0 / float64(base)
  var invBaseN = invBase
  var n = idx
  var res = 0.0
  while n > 0:
    let d = n mod base
    res += float64(d) * invBaseN
    n = n div base
    invBaseN *= invBase
  res

func vfFrac1(x: float64): float64 {.inline.} =
  x - floor(x)

func vfBuildOnb[T: SomeFloat](n: Vec3[T]): tuple[t1, t2: Vec3[T]] {.inline.} =
  let (o1, o2) = duffOnb(onbVec3(n.x, n.y, n.z))
  (vec3(o1.x, o1.y, o1.z), vec3(o2.x, o2.y, o2.z))

func patchArea*[T: SomeFloat](p: RadiativePatch[T]): T {.inline.} =
  case p.kind
  of rpkQuad: T(4) * p.hx * p.hy
  of rpkDisc: T(PI) * p.radius * p.radius
  of rpkSphere: T(4.0 * PI) * p.radius * p.radius

func initQuadPatch*[T: SomeFloat](
  hx, hy, emissivity: T;
  worldXform: Transform[T] = identityTransform[T]();
  thermalKind: uint8 = 0'u8;
  thermalOwn: int32 = -1'i32;
  thermalSub: int32 = 0'i32;
  localXform: Transform[T] = identityTransform[T]();
): RadiativePatch[T] =
  RadiativePatch[T](
    kind: rpkQuad,
    thermalKind: thermalKind,
    thermalOwn: thermalOwn,
    thermalSub: thermalSub,
    localXform: localXform,
    worldXform: worldXform,
    lastXform: Transform[T](translation: vec3(T(1e20), T(1e20), T(1e20)), rotation: identityQuat[T]()),
    hx: hx,
    hy: hy,
    radius: T(0),
    area: T(4) * hx * hy,
    emissivity: clamp(emissivity, T(0), T(1)),
    inwardFacing: false,
    proxy: ProxyId(NullNode),
  )

func initDiscPatch*[T: SomeFloat](
  radius, emissivity: T;
  worldXform: Transform[T] = identityTransform[T]();
  thermalKind: uint8 = 0'u8;
  thermalOwn: int32 = -1'i32;
  thermalSub: int32 = 0'i32;
  localXform: Transform[T] = identityTransform[T]();
): RadiativePatch[T] =
  RadiativePatch[T](
    kind: rpkDisc,
    thermalKind: thermalKind,
    thermalOwn: thermalOwn,
    thermalSub: thermalSub,
    localXform: localXform,
    worldXform: worldXform,
    lastXform: Transform[T](translation: vec3(T(1e20), T(1e20), T(1e20)), rotation: identityQuat[T]()),
    hx: radius,
    hy: radius,
    radius: radius,
    area: T(PI) * radius * radius,
    emissivity: clamp(emissivity, T(0), T(1)),
    inwardFacing: false,
    proxy: ProxyId(NullNode),
  )

func initSpherePatch*[T: SomeFloat](
  radius, emissivity: T;
  worldXform: Transform[T] = identityTransform[T]();
  inwardFacing: bool = false;
  thermalKind: uint8 = 0'u8;
  thermalOwn: int32 = -1'i32;
  thermalSub: int32 = 0'i32;
  localXform: Transform[T] = identityTransform[T]();
): RadiativePatch[T] =
  RadiativePatch[T](
    kind: rpkSphere,
    thermalKind: thermalKind,
    thermalOwn: thermalOwn,
    thermalSub: thermalSub,
    localXform: localXform,
    worldXform: worldXform,
    lastXform: Transform[T](translation: vec3(T(1e20), T(1e20), T(1e20)), rotation: identityQuat[T]()),
    hx: radius,
    hy: radius,
    radius: radius,
    area: T(4.0 * PI) * radius * radius,
    emissivity: clamp(emissivity, T(0), T(1)),
    inwardFacing: inwardFacing,
    proxy: ProxyId(NullNode),
  )

func patchAabb*[T: SomeFloat](p: RadiativePatch[T]): Aabb[T] {.inline.} =
  let pad = T(1e-4)
  if p.kind == rpkSphere:
    let r = vec3(p.radius + pad, p.radius + pad, p.radius + pad)
    return Aabb[T](min: p.worldXform.translation - r, max: p.worldXform.translation + r)
  let ex = if p.kind == rpkQuad: p.hx else: p.radius
  let ey = if p.kind == rpkQuad: p.hy else: p.radius
  let u = rotate(p.worldXform.rotation, vec3(ex, T(0), T(0)))
  let v = rotate(p.worldXform.rotation, vec3(T(0), ey, T(0)))
  let n = rotate(p.worldXform.rotation, vec3(T(0), T(0), pad))
  let ext = vec3(
    abs(u.x) + abs(v.x) + abs(n.x),
    abs(u.y) + abs(v.y) + abs(n.y),
    abs(u.z) + abs(v.z) + abs(n.z),
  )
  Aabb[T](min: p.worldXform.translation - ext, max: p.worldXform.translation + ext)

func intersectPatch*[T: SomeFloat](
  p: RadiativePatch[T];
  orig, dir: Vec3[T];
  tMin, tMax: T;
): tuple[hit: bool, t: T] {.inline.} =
  case p.kind
  of rpkQuad, rpkDisc:
    let invR = conj(p.worldXform.rotation)
    let oL = rotate(invR, orig - p.worldXform.translation)
    let dL = rotate(invR, dir)
    if dL.z >= T(-1e-12):
      return (false, tMax)
    let t = -oL.z / dL.z
    if t <= tMin or t >= tMax:
      return (false, tMax)
    let px = oL.x + dL.x * t
    let py = oL.y + dL.y * t
    if p.kind == rpkQuad:
      if abs(px) <= p.hx and abs(py) <= p.hy:
        return (true, t)
    else:
      if px * px + py * py <= p.radius * p.radius:
        return (true, t)
    (false, tMax)
  of rpkSphere:
    let h = raycastSphereSurface(orig, dir, p.worldXform.translation, p.radius, tMax, p.inwardFacing)
    if h.hit and h.fraction > tMin and h.fraction < tMax:
      return (true, h.fraction)
    (false, tMax)

proc initDynamicRadiativeEnclosure*[T: SomeFloat](
  patches: openArray[RadiativePatch[T]];
  closedEnclosure: bool = false;
  raysPerPatch: int = 1024;
  sampler: QmcSamplerKind = qskRobertsR4;
  posEps: T = T(1e-6);
  rotEps: T = T(1e-6);
): DynamicRadiativeEnclosure[T] =
  let n = patches.len
  result.patches = @patches
  result.sampler = sampler
  result.raysPerPatch = max(1, raysPerPatch)
  result.closedEnclosure = closedEnclosure
  result.posEps = posEps
  result.rotEps = rotEps
  result.bvh = initDynamicBvh[T](max(16, n * 2), fatMargin = T(1e-3))
  for i in 0 ..< n:
    if result.patches[i].area <= T(0):
      result.patches[i].area = patchArea(result.patches[i])
    result.patches[i].proxy = result.bvh.insert(int32(i), patchAabb(result.patches[i]))
    result.patches[i].lastXform = Transform[T](
      translation: vec3(T(1e20), T(1e20), T(1e20)),
      rotation: identityQuat[T](),
    )
  result.rawF = newSeq[T](n * n)
  result.symS = newSeq[T](n * n)
  result.wMat = newSeq[T](n * n)
  result.wAmb = newSeq[T](n)
  result.areasBuf = newSeq[T](n)
  result.epsBuf = newSeq[T](n)
  ensureEnclosureScratch(result.scratch, n)

type
  VfPatchHitCtx[T: SomeFloat] = object
    patches: ptr UncheckedArray[RadiativePatch[T]]
    orig, dir: Vec3[T]
    selfIdx: int32
    selfCanHit: bool
    bestHit: int32
    bestT: T

  VfTraceTaskCtx[T: SomeFloat] = object
    enc: ptr DynamicRadiativeEnclosure[T]
    n: int
    nRays: int
    invN: T
    epsOrg: T
    tMax: T

proc vfPatchHitCb[T: SomeFloat](uid: int32; curMax: T; p: pointer): T {.nimcall, gcsafe.} =
  let ctx = cast[ptr VfPatchHitCtx[T]](p)
  if uid == ctx.selfIdx and not ctx.selfCanHit:
    return curMax
  let h = intersectPatch(ctx.patches[int(uid)], ctx.orig, ctx.dir, T(0), curMax)
  if h.hit:
    ctx.bestHit = uid
    ctx.bestT = h.t
    return h.t
  curMax

proc vfTracePatchRange[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.nimcall, gcsafe.} =
  let tc = cast[ptr VfTraceTaskCtx[T]](ctxPtr)
  let enc = tc.enc
  let n = tc.n
  let nRays = tc.nRays
  let invN = tc.invN
  let epsOrg = tc.epsOrg
  let tMax = tc.tMax
  let patchesPtr = cast[ptr UncheckedArray[RadiativePatch[T]]](addr enc[].patches[0])

  for i in startIdx ..< endIdx:
    let pi = enc[].patches[i]
    let selfCanHit = pi.kind == rpkSphere and pi.inwardFacing
    var rng = uint64(i + 1) * 0x9e3779b97f4a7c15'u64 xor 0xbf58476d1ce4e5b9'u64
    var shSeed =
      if enc[].sampler == qskHalton4D:
        uint64(i + 1) * 0x9e3779b97f4a7c15'u64
      else:
        uint64(i + 1) * 0x517cc1b727220a95'u64
    let sh0 = vfU64ToUnit(vfSplitMix64(shSeed))
    let sh1 = vfU64ToUnit(vfSplitMix64(shSeed))
    let sh2 = vfU64ToUnit(vfSplitMix64(shSeed))
    let sh3 = vfU64ToUnit(vfSplitMix64(shSeed))

    for r in 0 ..< nRays:
      var u0, u1, u2, u3: float64
      case enc[].sampler
      of qskPrng:
        u0 = vfU64ToUnit(vfSplitMix64(rng))
        u1 = vfU64ToUnit(vfSplitMix64(rng))
        u2 = vfU64ToUnit(vfSplitMix64(rng))
        u3 = vfU64ToUnit(vfSplitMix64(rng))
      of qskHalton4D:
        let k = r + 1
        u0 = vfFrac1(vfRadicalInverse(k, 2) + sh0)
        u1 = vfFrac1(vfRadicalInverse(k, 3) + sh1)
        u2 = vfFrac1(vfRadicalInverse(k, 5) + sh2)
        u3 = vfFrac1(vfRadicalInverse(k, 7) + sh3)
      of qskRobertsR4:
        let kf = float64(r + 1)
        u0 = vfFrac1(sh0 + kf * R4Alpha0)
        u1 = vfFrac1(sh1 + kf * R4Alpha1)
        u2 = vfFrac1(sh2 + kf * R4Alpha2)
        u3 = vfFrac1(sh3 + kf * R4Alpha3)

      var orig, nrm: Vec3[T]
      case pi.kind
      of rpkQuad:
        let lx = T((2.0 * u0 - 1.0) * float64(pi.hx))
        let ly = T((2.0 * u1 - 1.0) * float64(pi.hy))
        orig = pi.worldXform.translation + rotate(pi.worldXform.rotation, vec3(lx, ly, T(0)))
        nrm = normalize(rotate(pi.worldXform.rotation, vec3(T(0), T(0), T(1))))
      of rpkDisc:
        let rd = sqrt(max(0.0, u0)) * float64(pi.radius)
        let phi = 2.0 * PI * u1
        let lx = T(rd * cos(phi))
        let ly = T(rd * sin(phi))
        orig = pi.worldXform.translation + rotate(pi.worldXform.rotation, vec3(lx, ly, T(0)))
        nrm = normalize(rotate(pi.worldXform.rotation, vec3(T(0), T(0), T(1))))
      of rpkSphere:
        let z = 1.0 - 2.0 * u0
        let rr = sqrt(max(0.0, 1.0 - z * z))
        let phi = 2.0 * PI * u1
        let dUnit = vec3(T(rr * cos(phi)), T(rr * sin(phi)), T(z))
        orig = pi.worldXform.translation + dUnit * pi.radius
        nrm = if pi.inwardFacing: -dUnit else: dUnit

      # Malley cosine-weighted hemisphere sampling using Duff ONB
      let rad = sqrt(max(0.0, u2))
      let ang = 2.0 * PI * u3
      let (t1, t2) = vfBuildOnb(nrm)
      let dir = normalize(t1 * T(rad * cos(ang)) + t2 * T(rad * sin(ang)) + nrm * T(sqrt(max(0.0, 1.0 - u2))))
      let rayOrig = orig + nrm * epsOrg

      var hitCtx = VfPatchHitCtx[T](
        patches: patchesPtr,
        orig: rayOrig,
        dir: dir,
        selfIdx: int32(i),
        selfCanHit: selfCanHit,
        bestHit: -1'i32,
        bestT: tMax,
      )
      raycastNoAlloc(enc[].bvh, rayOrig, dir, tMax, vfPatchHitCb[T], addr hitCtx)
      if hitCtx.bestHit >= 0:
        enc[].rawF[i * n + int(hitCtx.bestHit)] += invN

proc refreshDynamicRadiativeEnclosure*[T: SomeFloat](
  enc: var DynamicRadiativeEnclosure[T];
  pool: ptr ForkJoinPool = nil;
  forceRefresh: bool = false;
  maxSinkhornIters: int = 500;
  sinkhornTol: float64 = 1e-13;
): bool =
  ## Checks patch pose dirtiness, updates BVH proxies, and (if dirty or forceRefresh)
  ## traces 4D QMC cosine-weighted hemisphere rays, projects symmetric Sinkhorn-Knopp S,
  ## and builds gray-body Gebhart-Oppenheim exchange matrix W and ambient vector w_a.
  ## Returns true if a refresh occurred, false on a pose-dirty cache hit.
  let n = enc.patches.len
  if n == 0:
    return false
  var dirty = forceRefresh
  let posEps2 = enc.posEps * enc.posEps
  for i in 0 ..< n:
    let dp = lengthSq(enc.patches[i].worldXform.translation - enc.patches[i].lastXform.translation)
    let dq = abs(dot(enc.patches[i].worldXform.rotation, enc.patches[i].lastXform.rotation))
    if dp > posEps2 or (T(1) - dq) > enc.rotEps:
      dirty = true
      let disp = enc.patches[i].worldXform.translation - enc.patches[i].lastXform.translation
      discard enc.bvh.update(enc.patches[i].proxy, patchAabb(enc.patches[i]), disp)
      enc.patches[i].lastXform = enc.patches[i].worldXform
  if not dirty:
    inc enc.cacheHitCount
    return false

  inc enc.refreshCount
  if enc.rawF.len < n * n: enc.rawF.setLen(n * n)
  if enc.symS.len < n * n: enc.symS.setLen(n * n)
  if enc.wMat.len < n * n: enc.wMat.setLen(n * n)
  if enc.wAmb.len < n: enc.wAmb.setLen(n)
  if enc.areasBuf.len < n: enc.areasBuf.setLen(n)
  if enc.epsBuf.len < n: enc.epsBuf.setLen(n)
  for k in 0 ..< n * n:
    enc.rawF[k] = T(0)

  let nRays = max(1, enc.raysPerPatch)
  var taskCtx = VfTraceTaskCtx[T](
    enc: addr enc,
    n: n,
    nRays: nRays,
    invN: T(1) / T(nRays),
    epsOrg: when T is float32: T(1e-4) else: T(1e-7),
    tMax: T(1e6),
  )
  if pool != nil and pool[].threadCount() > 1 and n > 1:
    pool[].parallelFor(n, 1, vfTracePatchRange[T], addr taskCtx)
  else:
    vfTracePatchRange[T](0, n, addr taskCtx)

  for i in 0 ..< n:
    enc.areasBuf[i] = enc.patches[i].area
    enc.epsBuf[i] = enc.patches[i].emissivity
  discard projectSymmetricViewFactorsZeroAlloc(
    enc.areasBuf.toOpenArray(0, n - 1), enc.rawF, n, enc.closedEnclosure,
    enc.symS, enc.scratch, maxSinkhornIters, sinkhornTol,
  )
  discard buildGrayBodyExchangeMatrixZeroAlloc(
    enc.areasBuf.toOpenArray(0, n - 1), enc.epsBuf.toOpenArray(0, n - 1),
    enc.symS, n, enc.wMat, enc.wAmb, enc.scratch,
  )
  true

func viewFactorMatrix*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): seq[T] =
  ## Returns the projected reciprocity-consistent view-factor matrix F_ij = symS_ij / A_i.
  let n = enc.patches.len
  result = newSeq[T](n * n)
  for i in 0 ..< n:
    let ai = enc.patches[i].area
    if ai > T(0):
      let invA = T(1) / ai
      for j in 0 ..< n:
        result[i * n + j] = enc.symS[i * n + j] * invA

func exchangeMatrix*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): seq[T] {.inline.} =
  ## Returns the symmetrized Gebhart-Oppenheim gray-body exchange matrix W (n x n).
  enc.wMat

func ambientExchange*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): seq[T] {.inline.} =
  ## Returns the open-enclosure ambient exchange vector w_a (n).
  enc.wAmb
