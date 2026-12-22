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

  MicrofacetNdfKind* = enum
    mnkGgx,       ## Slice 32/33: GGX (Trowbridge-Reitz) microfacet NDF
    mnkBeckmann   ## Slice 32/33: Beckmann microfacet NDF

  FresnelModelKind* = enum
    fmkConstant,   ## Default (Slice 30/32): constant hemispherical specularReflectivity
    fmkDielectric, ## Slice 33: exact unpolarized dielectric Fresnel (n = fresnelEta)
    fmkConductor,  ## Slice 33: exact overflow-free unpolarized conductor Fresnel (n, k)
    fmkSchlick     ## Slice 33: Schlick approximation with F0 = specularReflectivity

  RadiativePatchKind* = enum
    rpkQuad,      ## Planar rectangle in local XY ([-hx, hx] x [-hy, hy]), emitting normal +Z
    rpkDisc,      ## Planar disc in local XY (radius), emitting normal +Z
    rpkSphere,    ## Sphere of radius (inwardFacing = false: exterior; true: concave inner wall)
    rpkTriangle   ## Slice 28: deformable CCW world-space triangle patch (v0, v1, v2)

  SpectralBandOptics*[T: SomeFloat] = object
    fresnelKind*: FresnelModelKind
    eta*, k*, rho0*, epsBase*: T

  SootFoulingOptics*[T: SomeFloat] = object
    kappaRef*, lambdaRefUm*, alphaDisp*, sootEta*, sootK*: T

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
    specularReflectivity*: T  ## Slice 30: mirror reflectivity rho_s in [0, 1 - eps] (or F0 for fmkSchlick)
    specularRoughness*: T             ## Slice 32/33: microfacet roughness alpha_x in [0, 1] (<= 1e-4 = exact mirror)
    specularRoughnessY*: T            ## Slice 33: anisotropic alpha_y (<= 0 = isotropic fallback alpha_y = alpha_x)
    tangentLocal*: Vec3[T]            ## Slice 33: local brush tangent (zero = default (1, 0, 0))
    anisoAngle*: T                    ## Slice 33: in-plane brush rotation angle [rad] (default 0)
    microfacetNdf*: MicrofacetNdfKind = mnkGgx ## Slice 32/33: GGX or Beckmann microfacet NDF
    fresnelKind*: FresnelModelKind = fmkConstant ## Slice 33: physical Fresnel model
    fresnelEta*: T             ## Slice 33: real refractive index n
    fresnelK*: T               ## Slice 33: extinction coefficient k (for fmkConductor)
    # Slice 34: per-band spectral Fresnel & Beer-Lambert soot fouling optics
    hasSpectralOptics*: bool
    spectralBands*: array[MaxWsggBands, SpectralBandOptics[T]]
    sootFoulThickness*, lastSootFoulThickness*: T
    sootFoulOptics*: SootFoulingOptics[T]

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
    mediaKappaCont*: T  ## Slice 32: uniform band-0-inclusive continuum absorption kappa_cont [1/m]
    mZones*: int               ## Fluid zone count (default 1 when participating)
    voxelGrid*: ptr VoxelMediaGrid[T]
    mediaDirty*: bool
    rawSsg*, rawSa*, symSsg*, symSa*: seq[T]
    outSG*, outGG*, outGA*: seq[T]
    teleErrBuf*: seq[float64]
    hottelScratch*: HottelZoneScratch
    maxTelescopingErr*: float64
    # Slice 30: WSGGM multi-band & specular-diffuse reflection (allocated only when active)
    wsgg*: WsggModel[T]
    specularWeightCut*: float64 = 1e-13
    maxSpecularBounces*: int = 10000
    wMatBands*, wAmbBands*, outSGBands*, outGGBands*, outGABands*, selfAbsBands*: seq[T]
    # Internal zero-alloc work buffers for specular/multi-band path
    rhoSBuf*, rawSsBands*, rawSgBands*, rawScatBands*, rawSaBands*, remRBuf*, saPlusScatBuf*: seq[T]
    symSsBand*, bandW*, bandWa*, bandSG*, bandGG*, bandGA*, bandSelf*: seq[T]
    cEffBuf*: seq[T]  ## Slice 33: per-patch Kirchhoff hemispherical effective non-specular factor (1 - rho_eff)
    # Slice 34: fouling dirty threshold & per-band spectral Kirchhoff/Fresnel buffers
    foulDirtyEps*: T
    cEffBandsBuf*, epsBandsBuf*, rhoSBandsBuf*: seq[T]

  VoxelMediaGrid*[T: SomeFloat] = object
    nx*, ny*, nz*, mZones*: int
    bMin*, bMax*, invCell*: Vec3[T]
    kappa*: seq[T]
    zoneId*: seq[int32]
    countBuf*: seq[int32]
    alphaSumBuf*: seq[T]
    prevKappaBuf*: seq[T]
    prevKappaValid*: bool
    sigmaScat*: seq[T]  ## Slice 30: transport scattering sigma_s*(1-g) (1/m); empty means 0
    # Slice 32: lazily allocated continuum absorption (soot + particle cloud) & dual-channel dirty raster buffers
    kappaCont*: seq[T]
    prevKappaContBuf*: seq[T]
    prevSigmaScatBuf*: seq[T]
    sootSumBuf*: seq[T]
    partSumBuf*: seq[T]
    tempSumBuf*: seq[T]
    prevContValid*: bool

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
  result.specularWeightCut = 1e-13
  result.maxSpecularBounces = 10000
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
  let nCells = g.nx * g.ny * g.nz
  let hasCont = g.kappaCont.len >= nCells
  var tCur = t0
  var tauCum = 0.0
  var alphaSum = 0.0
  while tCur < t1:
    let tNext = min(t1, min(tMaxX, min(tMaxY, tMaxZ)))
    let ds = tNext - tCur
    if ds > T(0):
      let cIdx = (iz * g.ny + iy) * g.nx + ix
      let kap = if hasCont: g.kappa[cIdx] + g.kappaCont[cIdx] else: g.kappa[cIdx]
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
  ## True if the enclosure carries participating media (uniform kappa, continuum kappaCont, or voxel grid).
  enc.mediaKappa > T(0) or enc.mediaKappaCont > T(0) or enc.voxelGrid != nil

func enclosureHasTriangles*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool {.inline.} =
  for p in enc.patches:
    if p.kind == rpkTriangle: return true
  false

func enclosureHasFresnel*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool {.inline.} =
  ## Slice 33: true if any patch uses a physical Fresnel model (fresnelKind != fmkConstant).
  for p in enc.patches:
    if p.fresnelKind != fmkConstant: return true
  false

func enclosureHasAniso*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool {.inline.} =
  ## Slice 33: true if any patch uses anisotropic roughness or explicit tangent/brush orientation.
  for p in enc.patches:
    if p.specularRoughnessY > T(0) or lengthSq(p.tangentLocal) > T(0) or p.anisoAngle != T(0):
      return true
  false

func defaultSootFoulingOptics*[T: SomeFloat](): SootFoulingOptics[T] {.inline.} =
  SootFoulingOptics[T](
    kappaRef: T(1.0e6),
    lambdaRefUm: T(1.0),
    alphaDisp: T(1.0),
    sootEta: T(1.75),
    sootK: T(0.65),
  )

func enclosureHasSpectral*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool {.inline.} =
  ## Slice 34: true if any patch has per-band spectral optics or active soot fouling thickness.
  for p in enc.patches:
    if p.hasSpectralOptics or p.sootFoulThickness > T(0): return true
  false

func enclosureHasSpecular*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool {.inline.} =
  ## Slice 30/33/34: true if any patch has non-zero specular reflectivity, Fresnel, or spectral/fouling optics.
  for p in enc.patches:
    if p.specularReflectivity > T(0) or p.fresnelKind != fmkConstant or
       p.hasSpectralOptics or p.sootFoulThickness > T(0):
      return true
  false

func enclosureIsMultiBand*[T: SomeFloat](enc: DynamicRadiativeEnclosure[T]): bool {.inline.} =
  ## Slice 30: true if WSGGM multi-band spectral model is active (nAbsBands > 0).
  enc.wsgg.nAbsBands > 0

func patchHitNormal[T: SomeFloat](p: RadiativePatch[T]; hitPt: Vec3[T]): Vec3[T] {.inline.} =
  case p.kind
  of rpkQuad, rpkDisc:
    normalize(rotate(p.worldXform.rotation, vec3(T(0), T(0), T(1))))
  of rpkTriangle:
    p.nrm
  of rpkSphere:
    let d = normalize(hitPt - p.worldXform.translation)
    if p.inwardFacing: -d else: d

proc ddaAccumulateRayMultiBandScatter*[T: SomeFloat](
  g: VoxelMediaGrid[T];
  orig, dir: Vec3[T];
  tMax: T;
  kBands: array[MaxWsggBands, float64];
  nAbsBands: int;
  bandTrans: var array[MaxWsggBands, float64];
  bandZoneAbs: var array[MaxWsggBands, array[MaxParticipatingZones, float64]];
  bandScat: var array[MaxWsggBands, float64];
) {.inline.} =
  ## Slice 30: Zero-alloc single-pass 3D Amanatides-Woo DDA across all J+1 bands with exact
  ## absorption vs out-scattering split. Updates bandTrans in-place (for chained specular segments),
  ## deposits kappa_a/kappa_e * segExt into bandZoneAbs[b][z], and sigma_tr/kappa_e * segExt into bandScat[b].
  let nB = max(1, nAbsBands + 1)
  if g.nx <= 0 or g.ny <= 0 or g.nz <= 0 or tMax <= T(0): return
  var tEnter = 0.0
  var tExit = float64(tMax)
  template slabAxis(o, d, bMn, bMx: float64) =
    if abs(d) < 1e-15:
      if o < bMn or o > bMx: return
    else:
      let invD = 1.0 / d
      var t0 = (bMn - o) * invD
      var t1 = (bMx - o) * invD
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
      if tEnter >= tExit: return
  slabAxis(float64(orig.x), float64(dir.x), float64(g.bMin.x), float64(g.bMax.x))
  slabAxis(float64(orig.y), float64(dir.y), float64(g.bMin.y), float64(g.bMax.y))
  slabAxis(float64(orig.z), float64(dir.z), float64(g.bMin.z), float64(g.bMax.z))
  if tExit <= tEnter: return

  let epsStart = tEnter + 1e-9 * max(1.0, tExit - tEnter)
  let p0x = float64(orig.x) + epsStart * float64(dir.x)
  let p0y = float64(orig.y) + epsStart * float64(dir.y)
  let p0z = float64(orig.z) + epsStart * float64(dir.z)
  var ix = clamp(int(floor((p0x - float64(g.bMin.x)) * float64(g.invCell.x))), 0, g.nx - 1)
  var iy = clamp(int(floor((p0y - float64(g.bMin.y)) * float64(g.invCell.y))), 0, g.ny - 1)
  var iz = clamp(int(floor((p0z - float64(g.bMin.z)) * float64(g.invCell.z))), 0, g.nz - 1)
  let dx = float64(dir.x); let dy = float64(dir.y); let dz = float64(dir.z)
  let cellX = 1.0 / float64(g.invCell.x)
  let cellY = 1.0 / float64(g.invCell.y)
  let cellZ = 1.0 / float64(g.invCell.z)
  let stepX = if dx > 0.0: 1 elif dx < 0.0: -1 else: 0
  let stepY = if dy > 0.0: 1 elif dy < 0.0: -1 else: 0
  let stepZ = if dz > 0.0: 1 elif dz < 0.0: -1 else: 0
  var tMaxX = if stepX != 0: ((float64(g.bMin.x) + float64(ix + (if stepX > 0: 1 else: 0)) * cellX) - float64(orig.x)) / dx else: Inf
  var tMaxY = if stepY != 0: ((float64(g.bMin.y) + float64(iy + (if stepY > 0: 1 else: 0)) * cellY) - float64(orig.y)) / dy else: Inf
  var tMaxZ = if stepZ != 0: ((float64(g.bMin.z) + float64(iz + (if stepZ > 0: 1 else: 0)) * cellZ) - float64(orig.z)) / dz else: Inf
  let tDeltaX = if stepX != 0: abs(cellX / dx) else: Inf
  let tDeltaY = if stepY != 0: abs(cellY / dy) else: Inf
  let tDeltaZ = if stepZ != 0: abs(cellZ / dz) else: Inf
  let nCells = g.nx * g.ny * g.nz
  let hasCont = g.kappaCont.len >= nCells
  let hasScat = g.sigmaScat.len >= nCells
  var tCur = tEnter
  let maxSteps = g.nx + g.ny + g.nz + 8
  for _ in 0 ..< maxSteps:
    let tNext = min(tExit, min(tMaxX, min(tMaxY, tMaxZ)))
    let ds = tNext - tCur
    if ds > 0.0:
      let cIdx = (iz * g.ny + iy) * g.nx + ix
      let pWc = max(0.0, float64(g.kappa[cIdx]))
      let kCont = if hasCont: max(0.0, float64(g.kappaCont[cIdx])) else: 0.0
      let sigTr = if hasScat: max(0.0, float64(g.sigmaScat[cIdx])) else: 0.0
      if pWc > 0.0 or kCont > 0.0 or sigTr > 0.0:
        let z = clamp(int(g.zoneId[cIdx]), 0, MaxParticipatingZones - 1)
        for b in 0 ..< nB:
          let tr = bandTrans[b]
          if tr <= 0.0: continue
          let ka = if hasCont: kBands[b] * pWc + kCont else: kBands[b] * pWc
          let ke = ka + sigTr
          if ke <= 0.0: continue
          let aSeg = absorptanceSafe(ke * ds)
          let segExt = tr * aSeg
          bandTrans[b] = max(0.0, tr - segExt)
          if sigTr <= 0.0:
            bandZoneAbs[b][z] += segExt
          elif ka <= 0.0:
            bandScat[b] += segExt
          else:
            let fracAbs = ka / ke
            bandZoneAbs[b][z] += segExt * fracAbs
            bandScat[b] += segExt * (1.0 - fracAbs)
    tCur = tNext
    if tCur >= tExit - 1e-12: break
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX
      if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY
      if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ
      if iz < 0 or iz >= g.nz: break


# ==============================================================================
# Slice 32: Rough-Specular GGX & Beckmann VNDF + Heitz (2016) Multi-Scat Walk
# ==============================================================================

func vfRoughU01(state: var uint64): float64 {.inline.} =
  ## Open interval (0, 1) uniform variate to avoid log(0) / erfinv(+-1).
  (float64(vfSplitMix64(state) shr 11) + 0.5) * (1.0 / 9007199254740992.0)

func smithLambdaGgx*(mu, alpha: float64): float64 {.inline.} =
  ## Smith masking-shadowing Lambda(mu, alpha) for isotropic GGX microfacets.
  let a = max(1e-6, alpha)
  let m = max(1e-12, abs(mu))
  let m2 = m * m
  let t2 = (1.0 - m2) / m2
  0.5 * (sqrt(1.0 + a * a * t2) - 1.0)

func smithLambdaBeckmann*(mu, alpha: float64): float64 {.inline.} =
  ## Exact non-negative Smith masking-shadowing Lambda(mu, alpha) for isotropic Beckmann microfacets.
  let a = max(1e-6, alpha)
  let m = max(1e-12, abs(mu))
  let sinT = sqrt(max(0.0, 1.0 - m * m))
  let aParam = m / (a * max(sinT, 1e-12))
  if aParam >= 6.0: return 0.0
  let invA = 1.0 / aParam
  let e = exp(-aParam * aParam)
  max(0.0, 0.5 * (e * invA / sqrt(PI) - erfc(aParam)))

func erfinvApprox*(xIn: float64): float64 {.inline.} =
  ## Winitzki (2008) + 2 Halley refinements -> < 1e-15 accuracy over (-1, 1).
  let x = clamp(xIn, -0.999999999999999, 0.999999999999999)
  let s = if x < 0.0: -1.0 else: 1.0
  let ax = abs(x)
  let ln1 = ln(1.0 - ax * ax)
  const aW = 0.147
  let t = 2.0 / (PI * aW) + 0.5 * ln1
  var y = s * sqrt(max(0.0, sqrt(t * t - ln1 / aW) - t))
  const c = 2.0 / sqrt(PI)
  for _ in 0 ..< 2:
    let f = erf(y) - x
    let fp = c * exp(-y * y)
    let u = f / max(fp, 1e-300)
    y -= u / (1.0 + y * u)
  y

func sampleGgxVndfLocal*(woLocal: Vec3[float64]; alpha, u1, u2: float64): Vec3[float64] {.inline.} =
  ## Dupuy & Benyoub (2023) spherical-cap GGX VNDF — accepts true signed woLocal.z in (-1, 1].
  let a = max(1e-6, alpha)
  let vh = normalize(vec3(a * woLocal.x, a * woLocal.y, woLocal.z))
  let phi = 2.0 * PI * u1
  let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
  let sinT = sqrt(clamp(1.0 - z * z, 0.0, 1.0))
  let c = vec3(sinT * cos(phi), sinT * sin(phi), z)
  let h = c + vh
  normalize(vec3(a * h.x, a * h.y, max(0.0, h.z)))

func sampleBeckmannVndfLocal*(woLocal: Vec3[float64]; alpha, u1, u2: float64): Vec3[float64] {.inline.} =
  ## Horizon-singularity-free Beckmann slope VNDF (Heitz 2014/2016) — accepts signed woLocal.z.
  let a = max(1e-6, alpha)
  let vh = normalize(vec3(a * woLocal.x, a * woLocal.y, woLocal.z))
  let cosT = vh.z
  let sinT = sqrt(max(0.0, 1.0 - cosT * cosT))
  let phiV = if sinT > 1e-12: arctan2(vh.y, vh.x) else: 0.0
  const sqrtPi = sqrt(PI)
  let tMax = if sinT > 1e-12: cosT / sinT else: 1e12
  let iMax =
    if sinT <= 1e-12: sqrtPi * max(0.0, cosT)
    else: 0.5 * sqrtPi * cosT * (1.0 + erf(tMax)) + 0.5 * sinT * exp(-tMax * tMax)
  let target = clamp(u1, 1e-15, 1.0 - 1e-15) * max(iMax, 1e-30)
  var sx: float64
  if sinT <= 1e-12:
    sx = erfinvApprox(2.0 * u1 - 1.0)
  else:
    var lo = -6.0
    var hi = min(6.0, tMax)
    if lo > hi: lo = hi - 12.0
    for _ in 0 ..< 16:
      let mid = 0.5 * (lo + hi)
      let val = 0.5 * sqrtPi * cosT * (1.0 + erf(mid)) + 0.5 * sinT * exp(-mid * mid)
      if val < target: lo = mid else: hi = mid
    var t = 0.5 * (lo + hi)
    for _ in 0 ..< 4:
      let val = 0.5 * sqrtPi * cosT * (1.0 + erf(t)) + 0.5 * sinT * exp(-t * t)
      let der = max(1e-30, (cosT - sinT * t) * exp(-t * t))
      t = clamp(t - (val - target) / der, lo, hi)
    sx = t
  let sy = erfinvApprox(2.0 * clamp(u2, 1e-15, 1.0 - 1e-15) - 1.0)
  let cP = cos(phiV); let sP = sin(phiV)
  let rx = cP * sx - sP * sy
  let ry = sP * sx + cP * sy
  normalize(vec3(-a * rx, -a * ry, 1.0))

func sampleHeitzMicroWalkLocal*(
  woLocalIn: Vec3[float64];
  alpha: float64;
  ndf: MicrofacetNdfKind;
  rng: var uint64;
  maxMicroBounces: int = 32;
): tuple[wiLocal: Vec3[float64], bounces: int] {.inline.} =
  ## Heitz et al. (2016) exact Smith multiple-scattering micro-walk in height CDF coordinate c in (0, 1].
  let a = max(1e-6, alpha)
  var wo = woLocalIn
  if wo.z <= 1e-12:
    wo = normalize(vec3(wo.x, wo.y, 1e-12))
  var d = vec3(-wo.x, -wo.y, -wo.z) # downward into microsurface
  var c = 1.0
  var bounces = 0
  for step in 0 ..< maxMicroBounces:
    let uH = vfRoughU01(rng)
    if d.z > 0.0:
      let lam = if ndf == mnkGgx: smithLambdaGgx(d.z, a) else: smithLambdaBeckmann(d.z, a)
      if lam <= 1e-15:
        return (normalize(d), bounces)
      let pEsc = pow(c, lam)
      if uH < pEsc:
        return (normalize(d), bounces)
      c = min(1.0, c / pow(max(uH, 1e-300), 1.0 / lam))
    else:
      let lam = if ndf == mnkGgx: smithLambdaGgx(-d.z, a) else: smithLambdaBeckmann(-d.z, a)
      c = max(1e-300, c * pow(uH, 1.0 / (1.0 + lam)))
    let u1 = vfRoughU01(rng)
    let u2 = vfRoughU01(rng)
    let v = vec3(-d.x, -d.y, -d.z) # true signed v.z
    let h = if ndf == mnkGgx: sampleGgxVndfLocal(v, a, u1, u2) else: sampleBeckmannVndfLocal(v, a, u1, u2)
    let dh = dot(d, h)
    d = normalize(d - h * (2.0 * dh))
    inc bounces
  if d.z <= 1e-9: d = normalize(vec3(d.x, d.y, max(1e-6, abs(d.z))))
  (d, bounces)

# ---------------------------------------------------------------------------
# Slice 33: Overflow-Free Physical Fresnel, Anisotropic Micro-Walk & Covariant Tangent Frames
# ---------------------------------------------------------------------------

func evalFresnelExact*[T: SomeFloat](
  kind: FresnelModelKind; mu, f0, eta, k: T
): tuple[refl, eps: T] {.inline.} =
  ## Slice 34 (Trap 5): Kahan sign-branched + strictly positive-numerator cancellation-free Fresnel.
  ## Preserves full float32/float64 precision for far-IR metals (k >> eta) and exact eps + refl == 1.
  let c = clamp(mu, T(0), T(1))
  case kind
  of fmkConstant:
    let r = clamp(f0, T(0), T(1))
    return (r, T(1) - r)
  of fmkSchlick:
    let om = T(1) - c
    let om2 = om * om
    let r = clamp(f0 + (T(1) - f0) * om2 * om2 * om, T(0), T(1))
    return (r, T(1) - r)
  of fmkDielectric, fmkConductor:
    let n = max(eta, T(1e-6))
    let kk = if kind == fmkDielectric: T(0) else: max(k, T(0))
    let c2 = c * c
    let s2 = max(T(0), T(1) - c2)
    let u = n * n - kk * kk - s2
    let v = T(2) * n * kk
    let r = hypot(u, v)
    var p: T
    if u >= T(0):
      p = sqrt(max(T(0), T(0.5) * (r + u)))
    else:
      let q = sqrt(max(T(0), T(0.5) * (r - u)))
      p = if q > T(0): v / (T(2) * q) else: T(0)
    if p <= T(0) or c <= T(0):
      return (T(1), T(0))
    let twoPc = T(2) * p * c
    let epsS = (T(2) * twoPc) / max(r + twoPc + c2, T(1e-30))
    let m2 = n * n + kk * kk
    let scale = max(T(1), m2)
    let rPlusS2 = (r + s2) / scale
    let m4OverS = m2 * (m2 / scale)
    let twoPcRp = twoPc * rPlusS2
    let epsP = (T(2) * twoPcRp) / max(m4OverS * c2 + r / scale + twoPcRp, T(1e-30))
    let eps = clamp(T(0.5) * (epsS + epsP), T(0), T(1))
    (T(1) - eps, eps)

func evalFresnelF64*(kind: FresnelModelKind; mu, f0, eta, k: float64): float64 {.inline.} =
  ## Overflow-free, cancellation-free unpolarized physical Fresnel reflectance in [0, 1].
  evalFresnelExact[float64](kind, mu, f0, eta, k).refl

func evalSootFouledOptics*(
  rSub, rSoot, mu, kappaFoul, deltaS: float64
): tuple[refl, eps: float64] {.inline.} =
  ## Slice 34 (Trap 10): Beer-Lambert spectral soot-fouling optics with exact Kirchhoff preservation.
  if deltaS <= 0.0 or kappaFoul <= 0.0:
    let r = clamp(rSub, 0.0, 1.0)
    return (r, 1.0 - r)
  let beta = exp(-2.0 * kappaFoul * deltaS / max(mu, 0.15))
  let rEff = clamp(rSoot + (rSub - rSoot) * beta, 0.0, 1.0)
  (rEff, 1.0 - rEff)

func evalPatchBandKappaFoul[T: SomeFloat](p: RadiativePatch[T]; repLambdaUm: float64): float64 {.inline.} =
  let kRef = float64(p.sootFoulOptics.kappaRef)
  if kRef <= 0.0: return 0.0
  let lRef = if float64(p.sootFoulOptics.lambdaRefUm) > 0.0: float64(p.sootFoulOptics.lambdaRefUm) else: 1.0
  let lam = if repLambdaUm > 0.0: repLambdaUm else: lRef
  let alpha = if float64(p.sootFoulOptics.alphaDisp) > 0.0: float64(p.sootFoulOptics.alphaDisp) else: 1.0
  kRef * pow(lRef / lam, alpha)

func evalPatchBandFresnelF64[T: SomeFloat](
  p: RadiativePatch[T]; b: int; mu, repLambdaUm: float64
): float64 {.inline.} =
  let rSub =
    if p.hasSpectralOptics:
      let bo = p.spectralBands[b]
      evalFresnelExact[float64](bo.fresnelKind, mu, float64(bo.rho0), float64(bo.eta), float64(bo.k)).refl
    else:
      evalFresnelExact[float64](p.fresnelKind, mu, float64(p.specularReflectivity), float64(p.fresnelEta), float64(p.fresnelK)).refl
  if p.sootFoulThickness > T(0) and p.sootFoulOptics.kappaRef > T(0):
    let sEta = if float64(p.sootFoulOptics.sootEta) > 0.0: float64(p.sootFoulOptics.sootEta) else: 1.75
    let sK = if float64(p.sootFoulOptics.sootK) >= 0.0: float64(p.sootFoulOptics.sootK) else: 0.65
    let rSoot = evalFresnelExact[float64](fmkConductor, mu, 0.0, sEta, sK).refl
    let kappaB = evalPatchBandKappaFoul(p, repLambdaUm)
    return evalSootFouledOptics(rSub, rSoot, mu, kappaB, float64(p.sootFoulThickness)).refl
  rSub

func smithLambdaAniso*(w: Vec3[float64]; ax, ay: float64; ndf: MicrofacetNdfKind): float64 {.inline.} =
  ## Exact pole-safe anisotropic Smith masking-shadowing Lambda(w, ax, ay).
  let axSafe = max(1e-6, ax)
  let aySafe = max(1e-6, ay)
  let t2 = (axSafe * w.x) * (axSafe * w.x) + (aySafe * w.y) * (aySafe * w.y)
  if t2 <= 1e-30: return 0.0
  let wz = abs(w.z)
  if wz <= 1e-12: return 1e12
  case ndf
  of mnkGgx:
    0.5 * (sqrt(1.0 + t2 / (wz * wz)) - 1.0)
  of mnkBeckmann:
    let aParam = wz / sqrt(t2)
    if aParam >= 6.0: return 0.0
    let invA = 1.0 / aParam
    max(0.0, 0.5 * (exp(-aParam * aParam) * invA / sqrt(PI) - erfc(aParam)))

func sampleVndfAnisoLocal*(
  woLocal: Vec3[float64];
  ax, ay: float64;
  ndf: MicrofacetNdfKind;
  u1, u2: float64;
): Vec3[float64] {.inline.} =
  ## Anisotropic Dupuy-Benyoub (2023) GGX spherical-cap & Heitz (2014/2016) Beckmann VNDF.
  let axSafe = max(1e-6, ax)
  let aySafe = max(1e-6, ay)
  let vh = normalize(vec3(axSafe * woLocal.x, aySafe * woLocal.y, woLocal.z))
  case ndf
  of mnkGgx:
    let phi = 2.0 * PI * u1
    let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
    let sinT = sqrt(clamp(1.0 - z * z, 0.0, 1.0))
    let c = vec3(sinT * cos(phi), sinT * sin(phi), z)
    let h = c + vh
    return normalize(vec3(axSafe * h.x, aySafe * h.y, max(0.0, h.z)))
  of mnkBeckmann:
    let cosT = vh.z
    let sinT = sqrt(max(0.0, 1.0 - cosT * cosT))
    let phiV = if sinT > 1e-12: arctan2(vh.y, vh.x) else: 0.0
    const sqrtPi = sqrt(PI)
    let tMax = if sinT > 1e-12: cosT / sinT else: 1e12
    let iMax =
      if sinT <= 1e-12: sqrtPi * max(0.0, cosT)
      else: 0.5 * sqrtPi * cosT * (1.0 + erf(tMax)) + 0.5 * sinT * exp(-tMax * tMax)
    let target = clamp(u1, 1e-15, 1.0 - 1e-15) * max(iMax, 1e-30)
    var sx: float64
    if sinT <= 1e-12:
      sx = erfinvApprox(2.0 * u1 - 1.0)
    else:
      var lo = -6.0
      var hi = min(6.0, tMax)
      if lo > hi: lo = hi - 12.0
      for _ in 0 ..< 16:
        let mid = 0.5 * (lo + hi)
        let val = 0.5 * sqrtPi * cosT * (1.0 + erf(mid)) + 0.5 * sinT * exp(-mid * mid)
        if val < target: lo = mid else: hi = mid
      var t = 0.5 * (lo + hi)
      for _ in 0 ..< 4:
        let val = 0.5 * sqrtPi * cosT * (1.0 + erf(t)) + 0.5 * sinT * exp(-t * t)
        let der = max(1e-30, (cosT - sinT * t) * exp(-t * t))
        t = clamp(t - (val - target) / der, lo, hi)
      sx = t
    let sy = erfinvApprox(2.0 * clamp(u2, 1e-15, 1.0 - 1e-15) - 1.0)
    let cP = cos(phiV); let sP = sin(phiV)
    let rx = cP * sx - sP * sy
    let ry = sP * sx + cP * sy
    return normalize(vec3(-axSafe * rx, -aySafe * ry, 1.0))

func sampleAnisoFresnelMicroWalkLocal*(
  woLocalIn: Vec3[float64];
  ax, ay: float64;
  ndf: MicrofacetNdfKind;
  fKind: FresnelModelKind;
  rhoS, eta, k: float64;
  rng: var uint64;
  maxMicroBounces: int = 64;
): tuple[wiLocal: Vec3[float64], fresnelWeight: float64, bounces: int] {.inline.} =
  ## Heitz et al. (2016) anisotropic Smith multiple-scattering micro-walk with
  ## multiplicative per-bounce Fresnel survival weight (downward rays never escape).
  let axSafe = max(1e-6, ax)
  let aySafe = max(1e-6, ay)
  var wo = woLocalIn
  if wo.z <= 1e-12:
    wo = normalize(vec3(wo.x, wo.y, 1e-12))
  var d = vec3(-wo.x, -wo.y, -wo.z)
  var c = 1.0
  var fWeight = 1.0
  var bounces = 0
  for _ in 0 ..< maxMicroBounces:
    let uH = vfRoughU01(rng)
    if d.z > 0.0:
      let lam = smithLambdaAniso(d, axSafe, aySafe, ndf)
      if lam <= 1e-15:
        return (normalize(d), fWeight, bounces)
      let pEsc = if lam > 1e11: 0.0 else: pow(c, lam)
      if uH < pEsc:
        return (normalize(d), fWeight, bounces)
      c = if lam > 1e11: c else: min(1.0, c / pow(max(uH, 1e-300), 1.0 / lam))
    else:
      # Downward ray inside microsurface never escapes; always intersects a lower facet
      let lam = smithLambdaAniso(vec3(-d.x, -d.y, -d.z), axSafe, aySafe, ndf)
      c = if lam > 1e11: 0.0 else: max(1e-300, c * pow(uH, 1.0 / (1.0 + lam)))
    let u1 = vfRoughU01(rng)
    let u2 = vfRoughU01(rng)
    let v = vec3(-d.x, -d.y, -d.z)
    let h = sampleVndfAnisoLocal(v, axSafe, aySafe, ndf, u1, u2)
    let cosM = max(0.0, dot(v, h))
    if fKind != fmkConstant:
      fWeight *= evalFresnelF64(fKind, cosM, rhoS, eta, k)
    let dh = dot(d, h)
    d = normalize(d - h * (2.0 * dh))
    inc bounces
  if d.z <= 1e-9: d = normalize(vec3(d.x, d.y, max(1e-6, abs(d.z))))
  (d, fWeight, bounces)

proc sampleAnisoSpectralMicroWalkLocal[T: SomeFloat](
  woLocal: Vec3[float64];
  ax, ay: float64;
  ndf: MicrofacetNdfKind;
  p: RadiativePatch[T];
  nB: int;
  repLambdaUm: array[MaxWsggBands, float64];
  rng: var uint64;
  maxMicroBounces: int = 32;
): tuple[wiLocal: Vec3[float64], fresnelWeights: array[MaxWsggBands, float64], bounces: int] {.inline.} =
  ## Slice 34: Shared-geometry single-pass multi-band anisotropic GGX/Beckmann micro-walk.
  let axSafe = max(1e-6, ax)
  let aySafe = max(1e-6, ay)
  var wo = woLocal
  if wo.z <= 1e-12:
    wo = normalize(vec3(wo.x, wo.y, 1e-12))
  var d = vec3(-wo.x, -wo.y, -wo.z)
  var c = 1.0
  var fWeights: array[MaxWsggBands, float64]
  for b in 0 ..< nB: fWeights[b] = 1.0
  var bounces = 0
  for _ in 0 ..< maxMicroBounces:
    let uH = vfRoughU01(rng)
    if d.z > 0.0:
      let lam = smithLambdaAniso(d, axSafe, aySafe, ndf)
      if lam <= 1e-15:
        return (normalize(d), fWeights, bounces)
      let pEsc = if lam > 1e11: 0.0 else: pow(c, lam)
      if uH < pEsc:
        return (normalize(d), fWeights, bounces)
      c = if lam > 1e11: c else: min(1.0, c / pow(max(uH, 1e-300), 1.0 / lam))
    else:
      let lam = smithLambdaAniso(vec3(-d.x, -d.y, -d.z), axSafe, aySafe, ndf)
      c = if lam > 1e11: 0.0 else: max(1e-300, c * pow(uH, 1.0 / (1.0 + lam)))
    let u1 = vfRoughU01(rng)
    let u2 = vfRoughU01(rng)
    let v = vec3(-d.x, -d.y, -d.z)
    let h = sampleVndfAnisoLocal(v, axSafe, aySafe, ndf, u1, u2)
    let cosM = max(0.0, dot(v, h))
    for b in 0 ..< nB:
      fWeights[b] *= evalPatchBandFresnelF64(p, b, cosM, repLambdaUm[b])
    let dh = dot(d, h)
    d = normalize(d - h * (2.0 * dh))
    inc bounces
  if d.z <= 1e-9: d = normalize(vec3(d.x, d.y, max(1e-6, abs(d.z))))
  (d, fWeights, bounces)

func patchAnchoredFrame*[T: SomeFloat](
  p: RadiativePatch[T];
  nrm: Vec3[T];
): tuple[uAx, vAx: Vec3[T]] {.inline.} =
  ## Rigid-body covariant tangent frame across all 4 RadiativePatchKind variants.
  var u: Vec3[T]
  if p.kind == rpkTriangle:
    let e1 = p.v1 - p.v0
    u = e1 - nrm * dot(e1, nrm)
    if lengthSq(u) <= T(1e-12):
      let e2 = p.v2 - p.v0
      u = e2 - nrm * dot(e2, nrm)
  else:
    let tLoc = if lengthSq(p.tangentLocal) > T(1e-12): p.tangentLocal else: vec3(T(1), T(0), T(0))
    var tW = rotate(p.worldXform.rotation, tLoc)
    u = tW - nrm * dot(tW, nrm)
    if lengthSq(u) <= T(1e-12):
      tW = rotate(p.worldXform.rotation, vec3(T(0), T(1), T(0)))
      u = tW - nrm * dot(tW, nrm)
  var uAx, vAx: Vec3[T]
  if lengthSq(u) <= T(1e-12):
    let (b1, b2) = vfBuildOnb(nrm)
    uAx = b1
    vAx = b2
  else:
    uAx = normalize(u)
    vAx = cross(nrm, uAx)
  if p.anisoAngle != T(0):
    let ca = T(cos(float64(p.anisoAngle)))
    let sa = T(sin(float64(p.anisoAngle)))
    let uRot = normalize(uAx * ca + vAx * sa)
    return (uRot, cross(nrm, uRot))
  (uAx, vAx)

type
  VfSpecTraceTaskCtx[T: SomeFloat] = object
    enc: ptr DynamicRadiativeEnclosure[T]
    n: int
    nRays: int
    invN: float64
    epsOrg: T
    tMax: T
    skipInactive: bool
    nAbsBands: int
    mZones: int
    kBands: array[MaxWsggBands, float64]
    uniformPwc: float64
    uniformKCont: float64
    weightCut: float64
    maxBounces: int
    hasFresnel: bool
    hasAniso: bool
    hasSpectral: bool
    repLambdaUm: array[MaxWsggBands, float64]
    teleErr: ptr UncheckedArray[float64]

proc vfTraceSpecMultiBandRange[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.nimcall, gcsafe.} =
  let tc = cast[ptr VfSpecTraceTaskCtx[T]](ctxPtr)
  let enc = tc.enc
  let n = tc.n
  let m = tc.mZones
  let nB = tc.nAbsBands + 1
  let nRays = tc.nRays
  let invN = tc.invN
  let epsOrg = tc.epsOrg
  let tMax = tc.tMax
  let patchesPtr = cast[ptr UncheckedArray[RadiativePatch[T]]](addr enc[].patches[0])

  for i in startIdx ..< endIdx:
    let pi = enc[].patches[i]
    if tc.skipInactive and not pi.active:
      continue
    let ai = float64(pi.area)
    if ai <= MinActiveRadiativePatchArea:
      continue
    let wRay = ai * invN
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
    var locTele = 0.0
    var cSum = 0.0
    var cSumBands: array[MaxWsggBands, float64]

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

      let rad = sqrt(max(0.0, u2))
      let ang = 2.0 * PI * u3
      let lx = rad * cos(ang)
      let ly = rad * sin(ang)
      let lz = sqrt(max(0.0, 1.0 - u2))
      var t1, t2: Vec3[T]
      if tc.hasFresnel or tc.hasAniso or tc.hasSpectral:
        let fr = patchAnchoredFrame(pi, nrm)
        t1 = fr.uAx; t2 = fr.vAx
      else:
        let fr = vfBuildOnb(nrm)
        t1 = fr.t1; t2 = fr.t2
      var curDir = normalize(t1 * T(lx) + t2 * T(ly) + nrm * T(lz))
      var curOrig = orig + nrm * epsOrg
      var curSelfIdx = int32(i)
      var curSelfCanHit = pi.kind == rpkSphere and pi.inwardFacing

      var bandTrans: array[MaxWsggBands, float64]
      var bandZoneAbs: array[MaxWsggBands, array[MaxParticipatingZones, float64]]
      var bandScat: array[MaxWsggBands, float64]
      var bandSurfTerm: array[MaxWsggBands, float64]
      var bandAmb: array[MaxWsggBands, float64]
      var roughRng = 0'u64
      var w0 = 1.0
      var w0Bands: array[MaxWsggBands, float64]
      if tc.hasSpectral:
        let axI = float64(pi.specularRoughness)
        let ayI = if pi.specularRoughnessY > T(0): float64(pi.specularRoughnessY) else: axI
        if max(axI, ayI) <= 1e-4:
          let mu0 = max(1e-12, lz)
          for b in 0 ..< nB:
            let r0b = evalPatchBandFresnelF64(pi, b, mu0, tc.repLambdaUm[b])
            w0Bands[b] = clamp(1.0 - r0b, 0.0, 1.0)
        else:
          roughRng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor (uint64(r + 1) * 0xbf58476d1ce4e5b9'u64)
          let mw0 = sampleAnisoSpectralMicroWalkLocal(
            vec3(lx, ly, max(1e-12, lz)), axI, ayI, pi.microfacetNdf,
            pi, nB, tc.repLambdaUm, roughRng
          )
          for b in 0 ..< nB:
            w0Bands[b] = clamp(1.0 - mw0.fresnelWeights[b], 0.0, 1.0)
        for b in 0 ..< nB:
          cSumBands[b] += w0Bands[b]
          bandTrans[b] = w0Bands[b]
      else:
        if tc.hasFresnel:
          if pi.fresnelKind == fmkConstant:
            w0 = clamp(1.0 - float64(pi.specularReflectivity), 0.0, 1.0)
          else:
            let axI = float64(pi.specularRoughness)
            let ayI = if pi.specularRoughnessY > T(0): float64(pi.specularRoughnessY) else: axI
            if max(axI, ayI) <= 1e-4:
              w0 = 1.0 - evalFresnelF64(pi.fresnelKind, max(1e-12, lz), float64(pi.specularReflectivity), float64(pi.fresnelEta), float64(pi.fresnelK))
            else:
              roughRng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor (uint64(r + 1) * 0xbf58476d1ce4e5b9'u64)
              let mw0 = sampleAnisoFresnelMicroWalkLocal(
                vec3(lx, ly, max(1e-12, lz)), axI, ayI, pi.microfacetNdf,
                pi.fresnelKind, float64(pi.specularReflectivity), float64(pi.fresnelEta), float64(pi.fresnelK), roughRng
              )
              w0 = clamp(1.0 - mw0.fresnelWeight, 0.0, 1.0)
          cSum += w0
        for b in 0 ..< nB:
          w0Bands[b] = w0
          bandTrans[b] = w0

      for bounce in 0 ..< tc.maxBounces:
        var maxW = 0.0
        for b in 0 ..< nB:
          if bandTrans[b] > maxW: maxW = bandTrans[b]
        if maxW <= tc.weightCut: break

        var hitCtx = VfPatchHitCtx[T](
          patches: patchesPtr,
          orig: curOrig,
          dir: curDir,
          selfIdx: curSelfIdx,
          selfCanHit: curSelfCanHit,
          bestHit: -1'i32,
          bestT: tMax,
        )
        raycastNoAlloc(enc[].bvh, curOrig, curDir, tMax, vfPatchHitCb[T], addr hitCtx)
        let segT = if hitCtx.bestHit >= 0'i32: hitCtx.bestT else: tMax
        if enc[].voxelGrid != nil:
          ddaAccumulateRayMultiBandScatter(
            enc[].voxelGrid[], curOrig, curDir, segT,
            tc.kBands, tc.nAbsBands, bandTrans, bandZoneAbs, bandScat
          )
        elif (tc.uniformPwc > 0.0 or tc.uniformKCont > 0.0) and hitCtx.bestHit >= 0'i32:
          for b in 0 ..< nB:
            let tr = bandTrans[b]
            if tr <= 0.0: continue
            let ka = if tc.uniformKCont > 0.0: tc.kBands[b] * tc.uniformPwc + tc.uniformKCont else: tc.kBands[b] * tc.uniformPwc
            if ka <= 0.0: continue
            let segAbs = tr * absorptanceSafe(ka * float64(segT))
            bandTrans[b] = max(0.0, tr - segAbs)
            bandZoneAbs[b][0] += segAbs

        if hitCtx.bestHit < 0'i32:
          for b in 0 ..< nB:
            bandAmb[b] += bandTrans[b]
            bandTrans[b] = 0.0
          break

        let j = int(hitCtx.bestHit)
        if tc.hasSpectral:
          # Slice 34: Shared-geometry multi-band spectral Fresnel & soot-fouled microfacet bounce
          let pj = enc[].patches[j]
          let hitPt = curOrig + curDir * hitCtx.bestT
          let nrmJ = patchHitNormal(pj, hitPt)
          let (uAx, vAx) = patchAnchoredFrame(pj, nrmJ)
          let woW = -curDir
          let woL = vec3(
            float64(dot(woW, uAx)),
            float64(dot(woW, vAx)),
            max(1e-12, float64(dot(woW, nrmJ)))
          )
          let axJ = float64(pj.specularRoughness)
          let ayJ = if pj.specularRoughnessY > T(0): float64(pj.specularRoughnessY) else: axJ
          var rsBand: array[MaxWsggBands, float64]
          var nextDir: Vec3[T]
          if max(axJ, ayJ) <= 1e-4:
            for b in 0 ..< nB:
              rsBand[b] = evalPatchBandFresnelF64(pj, b, woL.z, tc.repLambdaUm[b])
            nextDir = normalize(curDir - nrmJ * (T(2) * dot(curDir, nrmJ)))
          else:
            if roughRng == 0'u64:
              roughRng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor (uint64(r + 1) * 0xbf58476d1ce4e5b9'u64)
            let mw = sampleAnisoSpectralMicroWalkLocal(
              woL, axJ, ayJ, pj.microfacetNdf, pj, nB, tc.repLambdaUm, roughRng
            )
            rsBand = mw.fresnelWeights
            nextDir = normalize(uAx * T(mw.wiLocal.x) + vAx * T(mw.wiLocal.y) + nrmJ * T(mw.wiLocal.z))
          var maxRs = 0.0
          for b in 0 ..< nB:
            let rsB = clamp(rsBand[b], 0.0, 1.0)
            if rsB > maxRs: maxRs = rsB
            let tr = bandTrans[b]
            if tr > 0.0:
              let cJb = max(0.0, 1.0 - rsB)
              let dep = tr * cJb
              enc[].rawSsBands[b * n * n + i * n + j] += T(wRay * dep)
              bandSurfTerm[b] += dep
              bandTrans[b] = tr * rsB
          if maxRs <= 0.0: break
          curDir = nextDir
          curOrig = hitPt + nrmJ * epsOrg
          curSelfIdx = hitCtx.bestHit
          curSelfCanHit = pj.kind == rpkSphere and pj.inwardFacing
        elif not tc.hasFresnel and not tc.hasAniso:
          # Untouched Slice 30/32 path for 100% bit-exact regression
          let rsJ = clamp(float64(enc[].patches[j].specularReflectivity), 0.0, 1.0)
          let cJ = max(0.0, 1.0 - rsJ)
          for b in 0 ..< nB:
            let tr = bandTrans[b]
            if tr > 0.0:
              enc[].rawSsBands[b * n * n + i * n + j] += T(wRay * tr)
              bandSurfTerm[b] += cJ * tr
              bandTrans[b] = tr * rsJ
          if rsJ <= 0.0: break

          let hitPt = curOrig + curDir * hitCtx.bestT
          let nrmJ = patchHitNormal(enc[].patches[j], hitPt)
          let alphaJ = float64(enc[].patches[j].specularRoughness)
          if alphaJ <= 1e-4:
            curDir = normalize(curDir - nrmJ * (T(2) * dot(curDir, nrmJ)))
          else:
            if roughRng == 0'u64:
              roughRng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor (uint64(r + 1) * 0xbf58476d1ce4e5b9'u64)
            let (uAx, vAx) = vfBuildOnb(nrmJ)
            let woW = -curDir
            let woL = vec3(
              float64(dot(woW, uAx)),
              float64(dot(woW, vAx)),
              max(1e-12, float64(dot(woW, nrmJ)))
            )
            let mw = sampleHeitzMicroWalkLocal(woL, alphaJ, enc[].patches[j].microfacetNdf, roughRng)
            curDir = normalize(uAx * T(mw.wiLocal.x) + vAx * T(mw.wiLocal.y) + nrmJ * T(mw.wiLocal.z))
          curOrig = hitPt + nrmJ * epsOrg
          curSelfIdx = hitCtx.bestHit
          curSelfCanHit = enc[].patches[j].kind == rpkSphere and enc[].patches[j].inwardFacing
        else:
          # Slice 33: Anisotropic & Fresnel microfacet path with covariant patch-anchored frames
          let pj = enc[].patches[j]
          let hitPt = curOrig + curDir * hitCtx.bestT
          let nrmJ = patchHitNormal(pj, hitPt)
          let (uAx, vAx) = patchAnchoredFrame(pj, nrmJ)
          let woW = -curDir
          let woL = vec3(
            float64(dot(woW, uAx)),
            float64(dot(woW, vAx)),
            max(1e-12, float64(dot(woW, nrmJ)))
          )
          let axJ = float64(pj.specularRoughness)
          let ayJ = if pj.specularRoughnessY > T(0): float64(pj.specularRoughnessY) else: axJ
          var rsJ: float64
          var nextDir: Vec3[T]
          if max(axJ, ayJ) <= 1e-4:
            rsJ = evalFresnelF64(pj.fresnelKind, woL.z, float64(pj.specularReflectivity), float64(pj.fresnelEta), float64(pj.fresnelK))
            nextDir = normalize(curDir - nrmJ * (T(2) * dot(curDir, nrmJ)))
          else:
            if roughRng == 0'u64:
              roughRng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor (uint64(r + 1) * 0xbf58476d1ce4e5b9'u64)
            let mw = sampleAnisoFresnelMicroWalkLocal(
              woL, axJ, ayJ, pj.microfacetNdf, pj.fresnelKind,
              float64(pj.specularReflectivity), float64(pj.fresnelEta), float64(pj.fresnelK), roughRng
            )
            rsJ = if pj.fresnelKind == fmkConstant: clamp(float64(pj.specularReflectivity), 0.0, 1.0) else: mw.fresnelWeight
            nextDir = normalize(uAx * T(mw.wiLocal.x) + vAx * T(mw.wiLocal.y) + nrmJ * T(mw.wiLocal.z))
          let cJ = max(0.0, 1.0 - rsJ)
          for b in 0 ..< nB:
            let tr = bandTrans[b]
            if tr > 0.0:
              if tc.hasFresnel:
                let dep = tr * cJ
                enc[].rawSsBands[b * n * n + i * n + j] += T(wRay * dep)
                bandSurfTerm[b] += dep
              else:
                enc[].rawSsBands[b * n * n + i * n + j] += T(wRay * tr)
                bandSurfTerm[b] += cJ * tr
              bandTrans[b] = tr * rsJ
          if rsJ <= 0.0: break
          curDir = nextDir
          curOrig = hitPt + nrmJ * epsOrg
          curSelfIdx = hitCtx.bestHit
          curSelfCanHit = pj.kind == rpkSphere and pj.inwardFacing

      for b in 0 ..< nB:
        var zSum = 0.0
        for z in 0 ..< m:
          enc[].rawSgBands[b * n * m + i * m + z] += T(wRay * bandZoneAbs[b][z])
          zSum += bandZoneAbs[b][z]
        enc[].rawScatBands[b * n + i] += T(wRay * bandScat[b])
        enc[].rawSaBands[b * n + i] += T(wRay * bandAmb[b])
        let tele = abs(bandSurfTerm[b] + zSum + bandScat[b] + bandAmb[b] + bandTrans[b] - w0Bands[b])
        if tele > locTele: locTele = tele
    if tc.hasSpectral:
      for b in 0 ..< nB:
        enc[].cEffBandsBuf[b * n + i] = T(cSumBands[b] * invN)
    elif tc.hasFresnel:
      enc[].cEffBuf[i] = T(cSum * invN)
    if tc.teleErr != nil:
      tc.teleErr[i] = locTele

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
  let isMultiBand = enclosureIsMultiBand(enc)
  let hasSpec = enclosureHasSpecular(enc)
  let hasFresnel = enclosureHasFresnel(enc)
  let hasAniso = enclosureHasAniso(enc)
  let hasSpectral = enclosureHasSpectral(enc)
  let useSlice30 = isMultiBand or hasSpec or hasSpectral
  if not hasTris and not participating and not useSlice30:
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
      let fEps = if enc.foulDirtyEps > T(0): enc.foulDirtyEps else: T(1e-7)
      if abs(p.sootFoulThickness - p.lastSootFoulThickness) > fEps:
        dirty = true
  if not dirty:
    inc enc.cacheHitCount
    return false
  if hasTris or participating or useSlice30:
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
      enc.patches[i].lastSootFoulThickness = enc.patches[i].sootFoulThickness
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
  if useSlice30:
    let nAbs = if isMultiBand: enc.wsgg.nAbsBands else: 0
    let nB = nAbs + 1
    let mz = if participating or isMultiBand: min(MaxParticipatingZones, max(1, enc.mZones)) else: 1
    if enc.rhoSBuf.len < n: enc.rhoSBuf.setLen(n)
    if enc.rawSsBands.len < nB * n * n: enc.rawSsBands.setLen(nB * n * n)
    if enc.rawSgBands.len < nB * n * mz: enc.rawSgBands.setLen(nB * n * mz)
    if enc.rawScatBands.len < nB * n: enc.rawScatBands.setLen(nB * n)
    if enc.rawSaBands.len < nB * n: enc.rawSaBands.setLen(nB * n)
    if enc.remRBuf.len < n: enc.remRBuf.setLen(n)
    if enc.saPlusScatBuf.len < n: enc.saPlusScatBuf.setLen(n)
    if enc.symSsBand.len < n * n: enc.symSsBand.setLen(n * n)
    if enc.bandW.len < n * n: enc.bandW.setLen(n * n)
    if enc.bandWa.len < n: enc.bandWa.setLen(n)
    if enc.bandSG.len < n * mz: enc.bandSG.setLen(n * mz)
    if enc.bandGG.len < mz * mz: enc.bandGG.setLen(mz * mz)
    if enc.bandGA.len < mz: enc.bandGA.setLen(mz)
    if enc.bandSelf.len < n: enc.bandSelf.setLen(n)
    if enc.wMatBands.len < nB * n * n: enc.wMatBands.setLen(nB * n * n)
    if enc.wAmbBands.len < nB * n: enc.wAmbBands.setLen(nB * n)
    if enc.outSGBands.len < nB * n * mz: enc.outSGBands.setLen(nB * n * mz)
    if enc.outGGBands.len < nB * mz * mz: enc.outGGBands.setLen(nB * mz * mz)
    if enc.outGABands.len < nB * mz: enc.outGABands.setLen(nB * mz)
    if enc.selfAbsBands.len < nB * n: enc.selfAbsBands.setLen(nB * n)
    if enc.teleErrBuf.len < n: enc.teleErrBuf.setLen(n)
    if hasSpectral:
      if enc.cEffBandsBuf.len < nB * n: enc.cEffBandsBuf.setLen(nB * n)
      if enc.epsBandsBuf.len < nB * n: enc.epsBandsBuf.setLen(nB * n)
      if enc.rhoSBandsBuf.len < nB * n: enc.rhoSBandsBuf.setLen(nB * n)
      for k in 0 ..< nB * n: enc.cEffBandsBuf[k] = T(0)
    elif hasFresnel:
      if enc.cEffBuf.len < n: enc.cEffBuf.setLen(n)
      for i in 0 ..< n: enc.cEffBuf[i] = T(0)
    for k in 0 ..< nB * n * n: enc.rawSsBands[k] = T(0)
    for k in 0 ..< nB * n * mz: enc.rawSgBands[k] = T(0)
    for k in 0 ..< nB * n:
      enc.rawScatBands[k] = T(0)
      enc.rawSaBands[k] = T(0)
    for i in 0 ..< n:
      enc.teleErrBuf[i] = 0.0
      if hasTris and enc.patches[i].kind != rpkTriangle:
        enc.patches[i].active = float64(enc.patches[i].area) > MinActiveRadiativePatchArea
    var kBands: array[MaxWsggBands, float64]
    if isMultiBand:
      for b in 0 ..< nB: kBands[b] = float64(enc.wsgg.kBand[b])
    else:
      kBands[0] = 1.0
    let uniPwc =
      if enc.voxelGrid != nil: 0.0
      elif isMultiBand:
        if enc.mediaKappa > T(0): float64(enc.mediaKappa) else: float64(enc.wsgg.pWcDefault)
      else:
        float64(enc.mediaKappa)
    var sCtx = VfSpecTraceTaskCtx[T](
      enc: addr enc,
      n: n,
      nRays: nRays,
      invN: 1.0 / float64(nRays),
      epsOrg: when T is float32: T(1e-4) else: T(1e-7),
      tMax: T(1e6),
      skipInactive: hasTris,
      nAbsBands: nAbs,
      mZones: mz,
      kBands: kBands,
      uniformPwc: uniPwc,
      uniformKCont: if enc.voxelGrid != nil: 0.0 else: max(0.0, float64(enc.mediaKappaCont)),
      weightCut: if enc.specularWeightCut > 0.0: enc.specularWeightCut else: 1e-13,
      maxBounces: if enc.maxSpecularBounces > 0: enc.maxSpecularBounces else: 10000,
      hasFresnel: hasFresnel,
      hasAniso: hasAniso,
      hasSpectral: hasSpectral,
      repLambdaUm: enc.wsgg.repLambdaUm,
      teleErr: cast[ptr UncheckedArray[float64]](addr enc.teleErrBuf[0]),
    )
    if pool != nil and pool[].threadCount() > 1 and n > 1:
      pool[].parallelFor(n, 1, vfTraceSpecMultiBandRange[T], addr sCtx)
    else:
      vfTraceSpecMultiBandRange[T](0, n, addr sCtx)

    enc.maxTelescopingErr = 0.0
    for i in 0 ..< n:
      enc.areasBuf[i] = enc.patches[i].area
      if hasSpectral:
        let cI = clamp(float64(enc.cEffBandsBuf[i]), 0.0, 1.0)
        enc.rhoSBuf[i] = T(clamp(1.0 - cI, 0.0, 1.0))
        enc.epsBuf[i] = enc.patches[i].emissivity
      elif hasFresnel:
        let cI = clamp(float64(enc.cEffBuf[i]), 0.0, 1.0)
        enc.rhoSBuf[i] = T(clamp(1.0 - cI, 0.0, 1.0))
        if enc.patches[i].fresnelKind == fmkConstant:
          enc.epsBuf[i] = T(min(float64(enc.patches[i].emissivity), cI))
        else:
          enc.epsBuf[i] = T(clamp(float64(enc.patches[i].emissivity), 0.0, 1.0) * cI)
      else:
        enc.epsBuf[i] = enc.patches[i].emissivity
        enc.rhoSBuf[i] = enc.patches[i].specularReflectivity
      if enc.teleErrBuf[i] > enc.maxTelescopingErr:
        enc.maxTelescopingErr = enc.teleErrBuf[i]

    if hasSpectral:
      # Slice 34 (Trap 4): per-band cEffBandsBuf normalization & per-band eps/rhoS buffers
      for b in 0 ..< nB:
        let ssOff = b * n * n
        let sgOff = b * n * mz
        let saOff = b * n
        for i in 0 ..< n:
          let cI = clamp(float64(enc.cEffBandsBuf[saOff + i]), 0.0, 1.0)
          enc.rhoSBandsBuf[saOff + i] = T(clamp(1.0 - cI, 0.0, 1.0))
          let fouled = enc.patches[i].sootFoulThickness > T(0) and enc.patches[i].sootFoulOptics.kappaRef > T(0)
          if enc.patches[i].hasSpectralOptics:
            let bo = enc.patches[i].spectralBands[b]
            if fouled:
              enc.epsBandsBuf[saOff + i] = T(cI)
            elif bo.fresnelKind == fmkConstant:
              enc.epsBandsBuf[saOff + i] = T(min(float64(bo.epsBase), cI))
            else:
              enc.epsBandsBuf[saOff + i] = T(clamp(float64(bo.epsBase), 0.0, 1.0) * cI)
          else:
            if fouled:
              enc.epsBandsBuf[saOff + i] = T(cI)
            elif enc.patches[i].fresnelKind == fmkConstant:
              enc.epsBandsBuf[saOff + i] = T(min(float64(enc.patches[i].emissivity), cI))
            else:
              enc.epsBandsBuf[saOff + i] = T(clamp(float64(enc.patches[i].emissivity), 0.0, 1.0) * cI)
          for j in 0 ..< n:
            let cJ = clamp(float64(enc.cEffBandsBuf[saOff + j]), 0.0, 1.0)
            let idx = ssOff + i * n + j
            if cI > 1e-12 and cJ > 1e-12:
              enc.rawSsBands[idx] = T(float64(enc.rawSsBands[idx]) / (cI * cJ))
            else:
              enc.rawSsBands[idx] = T(0)
          if cI > 1e-12:
            for z in 0 ..< mz:
              enc.rawSgBands[sgOff + i * mz + z] = T(float64(enc.rawSgBands[sgOff + i * mz + z]) / cI)
            enc.rawScatBands[saOff + i] = T(float64(enc.rawScatBands[saOff + i]) / cI)
            enc.rawSaBands[saOff + i] = T(float64(enc.rawSaBands[saOff + i]) / cI)
          else:
            for z in 0 ..< mz:
              enc.rawSgBands[sgOff + i * mz + z] = T(0)
            enc.rawScatBands[saOff + i] = T(0)
            enc.rawSaBands[saOff + i] = T(0)
    elif hasFresnel:
      # Trap 6 deterministic post-pass: normalize Kirchhoff-weighted raw arrays by cEff
      for b in 0 ..< nB:
        let ssOff = b * n * n
        let sgOff = b * n * mz
        let saOff = b * n
        for i in 0 ..< n:
          let cI = float64(enc.cEffBuf[i])
          for j in 0 ..< n:
            let cJ = float64(enc.cEffBuf[j])
            let idx = ssOff + i * n + j
            if cI > 1e-12 and cJ > 1e-12:
              enc.rawSsBands[idx] = T(float64(enc.rawSsBands[idx]) / (cI * cJ))
            else:
              enc.rawSsBands[idx] = T(0)
          if cI > 1e-12:
            for z in 0 ..< mz:
              enc.rawSgBands[sgOff + i * mz + z] = T(float64(enc.rawSgBands[sgOff + i * mz + z]) / cI)
            enc.rawScatBands[saOff + i] = T(float64(enc.rawScatBands[saOff + i]) / cI)
            enc.rawSaBands[saOff + i] = T(float64(enc.rawSaBands[saOff + i]) / cI)
          else:
            for z in 0 ..< mz:
              enc.rawSgBands[sgOff + i * mz + z] = T(0)
            enc.rawScatBands[saOff + i] = T(0)
            enc.rawSaBands[saOff + i] = T(0)

    for b in 0 ..< nB:
      let ssOff = b * n * n
      let sgOff = b * n * mz
      let saOff = b * n
      for i in 0 ..< n:
        var sgSum = 0.0
        for z in 0 ..< mz:
          sgSum += float64(enc.rawSgBands[sgOff + i * mz + z])
        let saScat = float64(enc.rawSaBands[saOff + i]) + float64(enc.rawScatBands[saOff + i])
        enc.saPlusScatBuf[i] = T(saScat)
        enc.remRBuf[i] = T(sgSum + saScat)
      if hasSpectral:
        discard projectSpecularWeightedSinkhornZeroAlloc(
          enc.areasBuf.toOpenArray(0, n - 1),
          enc.rhoSBandsBuf.toOpenArray(saOff, saOff + n - 1),
          enc.rawSsBands.toOpenArray(ssOff, ssOff + n * n - 1),
          enc.remRBuf.toOpenArray(0, n - 1),
          n, enc.closedEnclosure, enc.symSsBand, enc.hottelScratch,
          maxSinkhornIters, sinkhornTol,
        )
        discard buildSpecularHottelExchangeZeroAlloc(
          enc.areasBuf.toOpenArray(0, n - 1),
          enc.epsBandsBuf.toOpenArray(saOff, saOff + n - 1),
          enc.rhoSBandsBuf.toOpenArray(saOff, saOff + n - 1),
          enc.symSsBand.toOpenArray(0, n * n - 1),
          enc.rawSgBands.toOpenArray(sgOff, sgOff + n * mz - 1),
          enc.rawSaBands.toOpenArray(saOff, saOff + n - 1),
          n, mz,
          enc.bandW, enc.bandWa, enc.bandSG, enc.bandGG, enc.bandGA, enc.bandSelf,
          enc.hottelScratch,
        )
      else:
        discard projectSpecularWeightedSinkhornZeroAlloc(
          enc.areasBuf.toOpenArray(0, n - 1),
          enc.rhoSBuf.toOpenArray(0, n - 1),
          enc.rawSsBands.toOpenArray(ssOff, ssOff + n * n - 1),
          enc.remRBuf.toOpenArray(0, n - 1),
          n, enc.closedEnclosure, enc.symSsBand, enc.hottelScratch,
          maxSinkhornIters, sinkhornTol,
        )
        discard buildSpecularHottelExchangeZeroAlloc(
          enc.areasBuf.toOpenArray(0, n - 1),
          enc.epsBuf.toOpenArray(0, n - 1),
          enc.rhoSBuf.toOpenArray(0, n - 1),
          enc.symSsBand.toOpenArray(0, n * n - 1),
          enc.rawSgBands.toOpenArray(sgOff, sgOff + n * mz - 1),
          enc.rawSaBands.toOpenArray(saOff, saOff + n - 1),
          n, mz,
          enc.bandW, enc.bandWa, enc.bandSG, enc.bandGG, enc.bandGA, enc.bandSelf,
          enc.hottelScratch,
        )
      for k in 0 ..< n * n: enc.wMatBands[ssOff + k] = enc.bandW[k]
      for k in 0 ..< n:
        enc.wAmbBands[saOff + k] = enc.bandWa[k]
        enc.selfAbsBands[saOff + k] = enc.bandSelf[k]
      for k in 0 ..< n * mz: enc.outSGBands[sgOff + k] = enc.bandSG[k]
      for k in 0 ..< mz * mz: enc.outGGBands[b * mz * mz + k] = enc.bandGG[k]
      for k in 0 ..< mz: enc.outGABands[b * mz + k] = enc.bandGA[k]
      if b == 0 and not isMultiBand:
        for k in 0 ..< n * n:
          enc.symS[k] = enc.symSsBand[k]
          enc.wMat[k] = enc.bandW[k]
        for k in 0 ..< n: enc.wAmb[k] = enc.bandWa[k]
        if enc.outSG.len < n * mz: enc.outSG.setLen(n * mz)
        if enc.outGG.len < mz * mz: enc.outGG.setLen(mz * mz)
        if enc.outGA.len < mz: enc.outGA.setLen(mz)
        for k in 0 ..< n * mz: enc.outSG[k] = enc.bandSG[k]
        for k in 0 ..< mz * mz: enc.outGG[k] = enc.bandGG[k]
        for k in 0 ..< mz: enc.outGA[k] = enc.bandGA[k]
    if isMultiBand:
      # Populate legacy wMat/wAmb with band-0 clear exchange as non-zero diagnostic fallback
      for k in 0 ..< n * n: enc.wMat[k] = enc.wMatBands[k]
      for k in 0 ..< n: enc.wAmb[k] = enc.wAmbBands[k]
    return true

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
    uniformKappa: if enc.mediaKappaCont > T(0): enc.mediaKappa + enc.mediaKappaCont else: enc.mediaKappa,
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
