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
    rpkSphere,    ## Sphere of radius (inwardFacing = false: exterior; true: concave inner wall)
    rpkTriangle   ## Slice 28: deformable CCW world-space triangle patch (v0, v1, v2)

  RadiativePatch*[T: SomeFloat] = object
    kind*: RadiativePatchKind
    thermalKind*: uint8
    thermalOwn*, thermalSub*: int32
    localXform*, worldXform*, lastXform*: Transform[T]
    hx*, hy*, radius*, area*, emissivity*: T
    inwardFacing*: bool
    proxy*: ProxyId
    # Slice 28: rpkTriangle deformable patch state
    v0*, v1*, v2*: Vec3[T]
    lastV0*, lastV1*, lastV2*: Vec3[T]
    nrm*: Vec3[T]
    lastArea*: T
    vertIdx*: array[3, int32]  ## [-1, -1, -1] unless bound to SoftBody vertices
    active*: bool              ## false when area <= MinActiveRadiativePatchArea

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
    # Slice 28: deformable triangles & participating media
    areaEps*: T                ## Relative area dirty threshold (default 1e-2)
    mediaKappa*: T             ## Uniform gray kappa_a (0 = vacuum)
    mZones*: int               ## Fluid zone count (default 1 when participating)
    voxelGrid*: ptr VoxelMediaGrid[T]
    mediaDirty*: bool
    rawSsg*, rawSa*, symSsg*, symSa*: seq[T]
    outSG*, outGG*, outGA*: seq[T]
    teleErrBuf*: seq[float64]
    hottelScratch*: HottelZoneScratch
    maxTelescopingErr*: float64

  VoxelMediaGrid*[T: SomeFloat] = object
    nx*, ny*, nz*, mZones*: int
    bMin*, bMax*, invCell*: Vec3[T]
    kappa*: seq[T]
    zoneId*: seq[int32]
    countBuf*: seq[int32]
    alphaSumBuf*: seq[T]
    prevKappaBuf*: seq[T]
    prevKappaValid*: bool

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
  of rpkTriangle: T(0.5) * length(cross(p.v1 - p.v0, p.v2 - p.v0))

func updateTrianglePatchGeom*[T: SomeFloat](p: var RadiativePatch[T]; v0, v1, v2: Vec3[T]) {.inline.} =
  ## Recomputes centroid, area, unit CCW normal and active flag of an rpkTriangle patch.
  p.v0 = v0; p.v1 = v1; p.v2 = v2
  let cr = cross(v1 - v0, v2 - v0)
  let crLen = length(cr)
  let a = T(0.5) * crLen
  p.worldXform.translation = (v0 + v1 + v2) * T(1.0 / 3.0)
  if float64(a) > MinActiveRadiativePatchArea:
    p.area = a
    p.nrm = cr * (T(1) / crLen)
    p.active = true
  else:
    p.area = T(0)
    p.nrm = vec3(T(0), T(0), T(1))
    p.active = false

func initTrianglePatch*[T: SomeFloat](
  v0, v1, v2: Vec3[T];
  emissivity: T;
  thermalKind: uint8 = 0'u8;
  thermalOwn: int32 = -1'i32;
  thermalSub: int32 = 0'i32;
  vertIdx: array[3, int32] = [-1'i32, -1'i32, -1'i32];
): RadiativePatch[T] =
  ## Slice 28: single-sided CCW triangle patch with outward normal (v1-v0) x (v2-v0).
  result = RadiativePatch[T](
    kind: rpkTriangle,
    thermalKind: thermalKind,
    thermalOwn: thermalOwn,
    thermalSub: thermalSub,
    localXform: identityTransform[T](),
    worldXform: identityTransform[T](),
    lastXform: Transform[T](translation: vec3(T(1e20), T(1e20), T(1e20)), rotation: identityQuat[T]()),
    emissivity: clamp(emissivity, T(0), T(1)),
    inwardFacing: false,
    proxy: ProxyId(NullNode),
    vertIdx: vertIdx,
    lastArea: T(-1),
  )
  let far = vec3(T(1e20), T(1e20), T(1e20))
  result.lastV0 = far; result.lastV1 = far; result.lastV2 = far
  updateTrianglePatchGeom(result, v0, v1, v2)

func vfComp[T: SomeFloat](v: Vec3[T]; k: int): T {.inline.} =
  if k == 0: v.x elif k == 1: v.y else: v.z

func intersectTriWatertight*[T: SomeFloat](v0, v1, v2, orig, dir: Vec3[T]; tMin, tMax: T): tuple[hit: bool, t: T] {.inline.} =
  ## Woop, Benthin & Wald (2013) watertight ray-triangle intersection.
  ## Front faces only: hits iff the CCW triangle faces the ray (dir . n < 0).
  ## Edge functions are evaluated in float64 for both float32 and float64.
  let ax = abs(dir.x); let ay = abs(dir.y); let az = abs(dir.z)
  var kz = if ax >= ay and ax >= az: 0 elif ay >= az: 1 else: 2
  var kx = kz + 1; if kx == 3: kx = 0
  var ky = kx + 1; if ky == 3: ky = 0
  let dz = vfComp(dir, kz)
  if dz == T(0): return (false, tMax)
  if dz < T(0): swap(kx, ky)
  let invDz = T(1) / dz
  let sx = vfComp(dir, kx) * invDz
  let sy = vfComp(dir, ky) * invDz
  let sz = invDz
  let a = v0 - orig
  let b = v1 - orig
  let c = v2 - orig
  let az0 = vfComp(a, kz); let bz0 = vfComp(b, kz); let cz0 = vfComp(c, kz)
  let ax0 = vfComp(a, kx) - sx * az0
  let ay0 = vfComp(a, ky) - sy * az0
  let bx0 = vfComp(b, kx) - sx * bz0
  let by0 = vfComp(b, ky) - sy * bz0
  let cx0 = vfComp(c, kx) - sx * cz0
  let cy0 = vfComp(c, ky) - sy * cz0
  let u = float64(cx0) * float64(by0) - float64(cy0) * float64(bx0)
  let v = float64(ax0) * float64(cy0) - float64(ay0) * float64(cx0)
  let w = float64(bx0) * float64(ay0) - float64(by0) * float64(ax0)
  if u < 0.0 or v < 0.0 or w < 0.0:
    return (false, tMax)
  let det = u + v + w
  if det <= 1e-30: return (false, tMax)
  let tScaled = u * float64(az0) + v * float64(bz0) + w * float64(cz0)
  let t = T((tScaled * float64(sz)) / det)
  if t > tMin and t < tMax: return (true, t)
  (false, tMax)

func sampleTriBary*[T: SomeFloat](u0, u1: float64; sampler: QmcSamplerKind): tuple[b0, b1, b2: float64] {.inline.} =
  ## Sampler-matched uniform triangle mapping: Heitz (2019) for Halton4D,
  ## Turk (1990) sqrt(u0) for RobertsR4 / PRNG.
  if sampler == qskHalton4D:
    var b1 = 0.5 * u0
    var b2 = 0.5 * u1
    let offset = b2 - b1
    if offset > 0.0: b2 += offset
    else: b1 -= offset
    (max(0.0, 1.0 - b1 - b2), b1, b2)
  else:
    let sq = sqrt(max(0.0, u0))
    (1.0 - sq, sq * (1.0 - u1), sq * u1)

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
  if p.kind == rpkTriangle:
    return Aabb[T](
      min: vec3(min(p.v0.x, min(p.v1.x, p.v2.x)) - pad, min(p.v0.y, min(p.v1.y, p.v2.y)) - pad, min(p.v0.z, min(p.v1.z, p.v2.z)) - pad),
      max: vec3(max(p.v0.x, max(p.v1.x, p.v2.x)) + pad, max(p.v0.y, max(p.v1.y, p.v2.y)) + pad, max(p.v0.z, max(p.v1.z, p.v2.z)) + pad))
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
  of rpkTriangle:
    if not p.active:
      return (false, tMax)
    return intersectTriWatertight(p.v0, p.v1, p.v2, orig, dir, tMin, tMax)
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
  result.areaEps = T(1e-2)
  result.mZones = 1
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
    skipInactive: bool
    participating: bool
    mZones: int
    uniformKappa: T
    teleErr: ptr UncheckedArray[float64]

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


# ==============================================================================
# Build Slice 28 (Notes 109 & 111): Voxel Media Grid & 3D Amanatides-Woo DDA
# ==============================================================================

const MaxParticipatingZones* = 64  ## Stack-resident per-ray zone accumulation capacity

proc initVoxelMediaGrid*[T: SomeFloat](nx, ny, nz, mZones: int; bMin, bMax: Vec3[T]): VoxelMediaGrid[T] =
  ## Allocates a heterogeneous voxel extinction grid (kappa = 0, zone 0 everywhere).
  result.nx = max(1, nx); result.ny = max(1, ny); result.nz = max(1, nz)
  result.mZones = max(1, mZones)
  result.bMin = bMin
  result.bMax = bMax
  let ext = bMax - bMin
  result.invCell = vec3(T(result.nx) / ext.x, T(result.ny) / ext.y, T(result.nz) / ext.z)
  let nc = result.nx * result.ny * result.nz
  result.kappa = newSeq[T](nc)
  result.zoneId = newSeq[int32](nc)
  result.countBuf = newSeq[int32](nc)
  result.alphaSumBuf = newSeq[T](nc)
  result.prevKappaBuf = newSeq[T](nc)
  result.prevKappaValid = false

proc markVoxelMediaDirty*[T: SomeFloat](enc: var DynamicRadiativeEnclosure[T]) {.inline.} =
  ## Marks the participating-media grid as changed so the next refresh re-traces.
  enc.mediaDirty = true

func voxelCellIndex*[T: SomeFloat](g: VoxelMediaGrid[T]; p: Vec3[T]): int {.inline.} =
  let ix = clamp(int(floor((p.x - g.bMin.x) * g.invCell.x)), 0, g.nx - 1)
  let iy = clamp(int(floor((p.y - g.bMin.y) * g.invCell.y)), 0, g.ny - 1)
  let iz = clamp(int(floor((p.z - g.bMin.z) * g.invCell.z)), 0, g.nz - 1)
  (iz * g.ny + iy) * g.nx + ix

proc ddaAccumulateRay*[T: SomeFloat](
  g: VoxelMediaGrid[T]; orig, dir: Vec3[T]; tHit: T;
  zoneAlpha: ptr UncheckedArray[float64]; mZones: int;
): tuple[trans: float64, sumAlpha: float64, tauTotal: float64] {.inline.} =
  ## Amanatides-Woo (1987) 3D DDA march from orig to tHit through the voxel grid.
  ## Accumulates exact telescoping segment absorptances
  ## dAlpha_k = exp(-tau_cum) * absorptanceSafe(dTau_k) into zoneAlpha[zone].
  let invDx = if abs(dir.x) > T(1e-12): T(1) / dir.x else: T(1e12)
  let invDy = if abs(dir.y) > T(1e-12): T(1) / dir.y else: T(1e12)
  let invDz = if abs(dir.z) > T(1e-12): T(1) / dir.z else: T(1e12)
  let tx1 = (g.bMin.x - orig.x) * invDx
  let tx2 = (g.bMax.x - orig.x) * invDx
  var t0 = max(T(0), min(tx1, tx2))
  var t1 = min(tHit, max(tx1, tx2))
  let ty1 = (g.bMin.y - orig.y) * invDy
  let ty2 = (g.bMax.y - orig.y) * invDy
  t0 = max(t0, min(ty1, ty2))
  t1 = min(t1, max(ty1, ty2))
  let tz1 = (g.bMin.z - orig.z) * invDz
  let tz2 = (g.bMax.z - orig.z) * invDz
  t0 = max(t0, min(tz1, tz2))
  t1 = min(t1, max(tz1, tz2))
  if t1 <= t0:
    return (1.0, 0.0, 0.0)
  let p0 = orig + dir * t0
  var ix = clamp(int(floor((p0.x - g.bMin.x) * g.invCell.x)), 0, g.nx - 1)
  var iy = clamp(int(floor((p0.y - g.bMin.y) * g.invCell.y)), 0, g.ny - 1)
  var iz = clamp(int(floor((p0.z - g.bMin.z) * g.invCell.z)), 0, g.nz - 1)
  let stepX = if dir.x >= T(0): 1 else: -1
  let stepY = if dir.y >= T(0): 1 else: -1
  let stepZ = if dir.z >= T(0): 1 else: -1
  let cellX = T(1) / g.invCell.x
  let cellY = T(1) / g.invCell.y
  let cellZ = T(1) / g.invCell.z
  let nbx = g.bMin.x + T(ix + (if stepX > 0: 1 else: 0)) * cellX
  let nby = g.bMin.y + T(iy + (if stepY > 0: 1 else: 0)) * cellY
  let nbz = g.bMin.z + T(iz + (if stepZ > 0: 1 else: 0)) * cellZ
  var tMaxX = if abs(dir.x) > T(1e-12): t0 + (nbx - p0.x) * invDx else: T(1e30)
  var tMaxY = if abs(dir.y) > T(1e-12): t0 + (nby - p0.y) * invDy else: T(1e30)
  var tMaxZ = if abs(dir.z) > T(1e-12): t0 + (nbz - p0.z) * invDz else: T(1e30)
  let tDeltaX = if abs(dir.x) > T(1e-12): cellX * abs(invDx) else: T(1e30)
  let tDeltaY = if abs(dir.y) > T(1e-12): cellY * abs(invDy) else: T(1e30)
  let tDeltaZ = if abs(dir.z) > T(1e-12): cellZ * abs(invDz) else: T(1e30)
  var tCur = t0
  var tauCum = 0.0
  var alphaSum = 0.0
  while tCur < t1:
    let tNext = min(t1, min(tMaxX, min(tMaxY, tMaxZ)))
    let ds = tNext - tCur
    if ds > T(0):
      let cIdx = (iz * g.ny + iy) * g.nx + ix
      let kap = g.kappa[cIdx]
      if kap > T(0):
        let dTau = float64(kap) * float64(ds)
        let segAbs = exp(-tauCum) * float64(absorptanceSafe(dTau))
        let zid = int(g.zoneId[cIdx])
        if zoneAlpha != nil and zid >= 0 and zid < mZones:
          zoneAlpha[zid] += segAbs
        alphaSum += segAbs
        tauCum += dTau
    tCur = tNext
    if tCur >= t1: break
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX
      tMaxX += tDeltaX
      if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY
      tMaxY += tDeltaY
      if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ
      tMaxZ += tDeltaZ
      if iz < 0 or iz >= g.nz: break
  (exp(-tauCum), alphaSum, tauCum)

func enclosureParticipating*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool {.inline.} =
  ## True if the enclosure carries participating media (uniform kappa or voxel grid).
  enc.mediaKappa > T(0) or enc.voxelGrid != nil

func enclosureHasTriangles*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool {.inline.} =
  for p in enc.patches:
    if p.kind == rpkTriangle: return true
  false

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
    if tc.skipInactive and not pi.active:
      continue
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
      of rpkTriangle:
        let (b0, b1, b2) = sampleTriBary[T](u0, u1, enc[].sampler)
        orig = pi.v0 * T(b0) + pi.v1 * T(b1) + pi.v2 * T(b2)
        nrm = pi.nrm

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
      if not tc.participating:
        if hitCtx.bestHit >= 0:
          enc[].rawF[i * n + int(hitCtx.bestHit)] += invN
      else:
        # Slice 28 participating-media Beer-Lambert trace (exchange-area weights A_i / N)
        let mz = tc.mZones
        var zAlpha: array[MaxParticipatingZones, float64]
        for g in 0 ..< mz: zAlpha[g] = 0.0
        let wRay = float64(pi.area) * float64(invN)
        let tEnd = if hitCtx.bestHit >= 0: hitCtx.bestT else: tMax
        var trans = 1.0
        var sumAlpha = 0.0
        if enc[].voxelGrid != nil:
          let res = ddaAccumulateRay(enc[].voxelGrid[], rayOrig, dir, tEnd,
                                     cast[ptr UncheckedArray[float64]](addr zAlpha[0]), mz)
          trans = res.trans
          sumAlpha = res.sumAlpha
        elif tc.uniformKappa > T(0) and hitCtx.bestHit >= 0:
          let tau = float64(tc.uniformKappa) * float64(hitCtx.bestT)
          sumAlpha = float64(absorptanceSafe(tau))
          trans = exp(-tau)
          if mz > 0: zAlpha[0] += sumAlpha
        let tele = abs(sumAlpha + trans - 1.0)
        if tele > tc.teleErr[i]: tc.teleErr[i] = tele
        let ai = float64(pi.area)
        if hitCtx.bestHit >= 0:
          enc[].rawF[i * n + int(hitCtx.bestHit)] += T(ai * trans * float64(invN))
        else:
          enc[].rawSa[i] += T(wRay * trans)
        for g in 0 ..< mz:
          enc[].rawSsg[i * mz + g] += T(wRay * zAlpha[g])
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
  let participating = enclosureParticipating(enc)
  let hasTris = enclosureHasTriangles(enc)
  if not hasTris and not participating:
    # Slice 27 vacuum pose-dirty path (bit-identical)
    for i in 0 ..< n:
      let dp = lengthSq(enc.patches[i].worldXform.translation - enc.patches[i].lastXform.translation)
      let dq = abs(dot(enc.patches[i].worldXform.rotation, enc.patches[i].lastXform.rotation))
      if dp > posEps2 or (T(1) - dq) > enc.rotEps:
        dirty = true
        let disp = enc.patches[i].worldXform.translation - enc.patches[i].lastXform.translation
        discard enc.bvh.update(enc.patches[i].proxy, patchAabb(enc.patches[i]), disp)
        enc.patches[i].lastXform = enc.patches[i].worldXform
  else:
    # Slice 28: detect dirtiness without mutating cached state (trap 3)
    if enc.mediaDirty: dirty = true
    for i in 0 ..< n:
      let p = enc.patches[i]
      if p.kind == rpkTriangle:
        let dv = max(lengthSq(p.v0 - p.lastV0), max(lengthSq(p.v1 - p.lastV1), lengthSq(p.v2 - p.lastV2)))
        let aEps = if enc.areaEps > T(0): enc.areaEps else: T(1e-2)
        if dv > posEps2 or abs(p.area - p.lastArea) > aEps * max(p.area, p.lastArea):
          dirty = true
      else:
        let dp = lengthSq(p.worldXform.translation - p.lastXform.translation)
        let dq = abs(dot(p.worldXform.rotation, p.lastXform.rotation))
        if dp > posEps2 or (T(1) - dq) > enc.rotEps:
          dirty = true
  if not dirty:
    inc enc.cacheHitCount
    return false
  if hasTris or participating:
    # Refresh fires: update BVH proxies and cached geometry for ALL patches
    for i in 0 ..< n:
      let disp = enc.patches[i].worldXform.translation - enc.patches[i].lastXform.translation
      discard enc.bvh.update(enc.patches[i].proxy, patchAabb(enc.patches[i]), disp)
      enc.patches[i].lastXform = enc.patches[i].worldXform
      if enc.patches[i].kind == rpkTriangle:
        enc.patches[i].lastV0 = enc.patches[i].v0
        enc.patches[i].lastV1 = enc.patches[i].v1
        enc.patches[i].lastV2 = enc.patches[i].v2
        enc.patches[i].lastArea = enc.patches[i].area
    enc.mediaDirty = false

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
  let mz = if participating: min(MaxParticipatingZones, max(1, enc.mZones)) else: 0
  if hasTris:
    for i in 0 ..< n:
      if enc.patches[i].kind != rpkTriangle:
        enc.patches[i].active = float64(enc.patches[i].area) > MinActiveRadiativePatchArea
  if participating:
    if enc.rawSsg.len < n * mz: enc.rawSsg.setLen(n * mz)
    if enc.rawSa.len < n: enc.rawSa.setLen(n)
    if enc.teleErrBuf.len < n: enc.teleErrBuf.setLen(n)
    for k in 0 ..< n * mz: enc.rawSsg[k] = T(0)
    for i in 0 ..< n:
      enc.rawSa[i] = T(0)
      enc.teleErrBuf[i] = 0.0
  var taskCtx = VfTraceTaskCtx[T](
    enc: addr enc,
    n: n,
    nRays: nRays,
    invN: T(1) / T(nRays),
    epsOrg: when T is float32: T(1e-4) else: T(1e-7),
    tMax: T(1e6),
    skipInactive: hasTris,
    participating: participating,
    mZones: mz,
    uniformKappa: enc.mediaKappa,
    teleErr: if participating: cast[ptr UncheckedArray[float64]](addr enc.teleErrBuf[0]) else: nil,
  )
  if pool != nil and pool[].threadCount() > 1 and n > 1:
    pool[].parallelFor(n, 1, vfTracePatchRange[T], addr taskCtx)
  else:
    vfTracePatchRange[T](0, n, addr taskCtx)

  for i in 0 ..< n:
    enc.areasBuf[i] = enc.patches[i].area
    enc.epsBuf[i] = enc.patches[i].emissivity
  if not participating:
    discard projectSymmetricViewFactorsZeroAlloc(
      enc.areasBuf.toOpenArray(0, n - 1), enc.rawF, n, enc.closedEnclosure,
      enc.symS, enc.scratch, maxSinkhornIters, sinkhornTol,
    )
    discard buildGrayBodyExchangeMatrixZeroAlloc(
      enc.areasBuf.toOpenArray(0, n - 1), enc.epsBuf.toOpenArray(0, n - 1),
      enc.symS, n, enc.wMat, enc.wAmb, enc.scratch,
    )
  else:
    # Participating path: rawF holds exchange areas (A_i-weighted), project closure
    # jointly over surfaces, fluid zones and ambient, then Hottel-Gebhart.
    enc.maxTelescopingErr = 0.0
    for i in 0 ..< n:
      enc.maxTelescopingErr = max(enc.maxTelescopingErr, enc.teleErrBuf[i])
    if enc.symSsg.len < n * mz: enc.symSsg.setLen(n * mz)
    if enc.symSa.len < n: enc.symSa.setLen(n)
    discard projectParticipatingClosureZeroAlloc(
      enc.areasBuf.toOpenArray(0, n - 1), enc.rawF, enc.rawSsg, enc.rawSa, n, mz,
      enc.closedEnclosure, enc.symS, enc.symSsg, enc.symSa, enc.hottelScratch,
      maxSinkhornIters, sinkhornTol,
    )
    discard buildHottelGebhartZeroAlloc(
      enc.areasBuf.toOpenArray(0, n - 1), enc.epsBuf.toOpenArray(0, n - 1),
      enc.symS, enc.symSsg, enc.symSa, n, mz,
      enc.wMat, enc.outSG, enc.outGG, enc.wAmb, enc.outGA, enc.hottelScratch,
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
