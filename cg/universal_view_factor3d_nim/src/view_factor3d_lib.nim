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

  MicrofacetNdfKind* = enum
    mnkGgx, mnkBeckmann

  FresnelModelKind* = enum
    fmkConstant, fmkDielectric, fmkConductor, fmkSchlick

  RadiativePatchKind* = enum
    rpkQuad, rpkDisc, rpkSphere, rpkTriangle

  RadiativePatch*[T: SomeFloat] = object
    kind*: RadiativePatchKind
    groupId*: int32
    worldXform*, lastXform*: VfTransform[T]
    hx*, hy*, radius*, area*, emissivity*: T
    inwardFacing*: bool
    v0*, v1*, v2*: VfVec3[T]
    lastV0*, lastV1*, lastV2*: VfVec3[T]
    nrm*: VfVec3[T]
    lastArea*: T
    active*: bool
    specularReflectivity*: T
    specularRoughness*: T
    specularRoughnessY*: T
    tangentLocal*: VfVec3[T]
    anisoAngle*: T
    microfacetNdf*: MicrofacetNdfKind
    fresnelKind*: FresnelModelKind
    fresnelEta*: T
    fresnelK*: T

  VoxelMediaGrid*[T: SomeFloat] = object
    nx*, ny*, nz*, mZones*: int
    bMin*, bMax*, invCell*: VfVec3[T]
    kappa*: seq[T]
    zoneId*: seq[int32]
    sigmaScat*: seq[T]
    kappaCont*, prevKappaContBuf*, prevSigmaScatBuf*, sootSumBuf*, partSumBuf*, tempSumBuf*: seq[T]
    prevContValid*: bool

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
    areaEps*: T
    mediaKappa*: T
    mediaKappaCont*: T
    mZones*: int
    voxelGrid*: ptr VoxelMediaGrid[T]
    mediaDirty*: bool
    rawSsg*, rawSa*: seq[T]
    maxTelescopingErr*: float64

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

func cross[T: SomeFloat](a, b: VfVec3[T]): VfVec3[T] {.inline.} =
  VfVec3[T](x: a.y * b.z - a.z * b.y, y: a.z * b.x - a.x * b.z, z: a.x * b.y - a.y * b.x)

func absorptanceSafe*[T: SomeFloat](tau: T): T {.inline.} =
  if tau <= T(0): return T(0)
  let x = float64(tau)
  if x < 0.25:
    let res = x * (1.0 - x * (0.5 - x * (1.0/6.0 - x * (1.0/24.0 -
              x * (1.0/120.0 - x * (1.0/720.0 - x * (1.0/5040.0 -
              x * (1.0/40320.0 - x * (1.0/362880.0 - x * (1.0/3628800.0 -
              x * (1.0/39916800.0 - x * (1.0/479001600.0))))))))))))
    return T(res)
  T(1.0 - exp(-x))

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

proc updateTrianglePatchGeom*[T: SomeFloat](p: var RadiativePatch[T]; v0, v1, v2: VfVec3[T]; minActiveArea: float64 = 1e-12) {.inline.} =
  p.v0 = v0; p.v1 = v1; p.v2 = v2
  let c = cross(v1 - v0, v2 - v0)
  let len2 = float64(dot(c, c))
  if len2 > 1e-24:
    let l = sqrt(len2)
    p.area = T(0.5 * l)
    p.nrm = c * T(1.0 / l)
    p.active = (0.5 * l) > minActiveArea
  else:
    p.area = T(0)
    p.nrm = vfVec3(T(0), T(0), T(1))
    p.active = false

func initTrianglePatch*[T: SomeFloat](
  v0, v1, v2: VfVec3[T];
  emissivity: T;
  groupId: int32 = 0'i32;
): RadiativePatch[T] =
  result = RadiativePatch[T](
    kind: rpkTriangle, groupId: groupId,
    worldXform: VfTransform[T](translation: vfVec3(T(0), T(0), T(0)), rotation: vfIdentityQuat[T]()),
    lastXform: VfTransform[T](translation: vfVec3(T(1e20), T(1e20), T(1e20)), rotation: vfIdentityQuat[T]()),
    emissivity: clamp(emissivity, T(0), T(1)),
    inwardFacing: false,
    lastArea: T(-1),
  )
  let far = vfVec3(T(1e20), T(1e20), T(1e20))
  result.lastV0 = far; result.lastV1 = far; result.lastV2 = far
  updateTrianglePatchGeom(result, v0, v1, v2)

func vfComp[T: SomeFloat](v: VfVec3[T]; k: int): T {.inline.} =
  if k == 0: v.x elif k == 1: v.y else: v.z

func intersectTriWatertight*[T: SomeFloat](v0, v1, v2, orig, dir: VfVec3[T]; tMin, tMax: T): tuple[hit: bool, t: T] {.inline.} =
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
  let a = v0 - orig; let b = v1 - orig; let c = v2 - orig
  let az0 = vfComp(a, kz); let bz0 = vfComp(b, kz); let cz0 = vfComp(c, kz)
  let ax0 = vfComp(a, kx) - sx * az0; let ay0 = vfComp(a, ky) - sy * az0
  let bx0 = vfComp(b, kx) - sx * bz0; let by0 = vfComp(b, ky) - sy * bz0
  let cx0 = vfComp(c, kx) - sx * cz0; let cy0 = vfComp(c, ky) - sy * cz0
  let u = float64(cx0) * float64(by0) - float64(cy0) * float64(bx0)
  let v = float64(ax0) * float64(cy0) - float64(ay0) * float64(cx0)
  let w = float64(bx0) * float64(ay0) - float64(by0) * float64(ax0)
  if u < 0.0 or v < 0.0 or w < 0.0: return (false, tMax)
  let det = u + v + w
  if det <= 1e-30: return (false, tMax)
  let tScaled = u * float64(az0) + v * float64(bz0) + w * float64(cz0)
  let t = T((tScaled * float64(sz)) / det)
  if t > tMin and t < tMax: (true, t) else: (false, tMax)

func sampleTriBary*[T: SomeFloat](u0, u1: float64; sampler: QmcSamplerKind): tuple[b0, b1, b2: float64] {.inline.} =
  if sampler == qskHalton4D:
    var b1 = 0.5 * u0; var b2 = 0.5 * u1
    let offset = b2 - b1
    if offset > 0.0: b2 += offset else: b1 -= offset
    (max(0.0, 1.0 - b1 - b2), b1, b2)
  else:
    let sq = sqrt(max(0.0, u0))
    (1.0 - sq, sq * (1.0 - u1), sq * u1)

proc initVoxelMediaGrid*[T: SomeFloat](nx, ny, nz, mZones: int; bMin, bMax: VfVec3[T]): VoxelMediaGrid[T] =
  result.nx = max(1, nx); result.ny = max(1, ny); result.nz = max(1, nz)
  result.mZones = max(1, mZones)
  result.bMin = bMin; result.bMax = bMax
  let ext = bMax - bMin
  result.invCell = vfVec3(T(result.nx) / ext.x, T(result.ny) / ext.y, T(result.nz) / ext.z)
  let nc = result.nx * result.ny * result.nz
  result.kappa = newSeq[T](nc)
  result.zoneId = newSeq[int32](nc)

proc ddaAccumulateRay*[T: SomeFloat](
  g: VoxelMediaGrid[T]; orig, dir: VfVec3[T]; tHit: T;
  zoneAlpha: var openArray[float64]; mZones: int;
): tuple[trans: float64, sumAlpha: float64, tauTotal: float64] {.inline.} =
  let invDx = if abs(dir.x) > T(1e-12): T(1) / dir.x else: T(1e12)
  let invDy = if abs(dir.y) > T(1e-12): T(1) / dir.y else: T(1e12)
  let invDz = if abs(dir.z) > T(1e-12): T(1) / dir.z else: T(1e12)
  let tx1 = (g.bMin.x - orig.x) * invDx; let tx2 = (g.bMax.x - orig.x) * invDx
  var t0 = max(T(0), min(tx1, tx2)); var t1 = min(tHit, max(tx1, tx2))
  let ty1 = (g.bMin.y - orig.y) * invDy; let ty2 = (g.bMax.y - orig.y) * invDy
  t0 = max(t0, min(ty1, ty2)); t1 = min(t1, max(ty1, ty2))
  let tz1 = (g.bMin.z - orig.z) * invDz; let tz2 = (g.bMax.z - orig.z) * invDz
  t0 = max(t0, min(tz1, tz2)); t1 = min(t1, max(tz1, tz2))
  if t1 <= t0: return (1.0, 0.0, 0.0)
  let p0 = orig + dir * t0
  var ix = clamp(int(floor((p0.x - g.bMin.x) * g.invCell.x)), 0, g.nx - 1)
  var iy = clamp(int(floor((p0.y - g.bMin.y) * g.invCell.y)), 0, g.ny - 1)
  var iz = clamp(int(floor((p0.z - g.bMin.z) * g.invCell.z)), 0, g.nz - 1)
  let stepX = if dir.x >= T(0): 1 else: -1
  let stepY = if dir.y >= T(0): 1 else: -1
  let stepZ = if dir.z >= T(0): 1 else: -1
  let cellX = T(1) / g.invCell.x; let cellY = T(1) / g.invCell.y; let cellZ = T(1) / g.invCell.z
  let nbx = g.bMin.x + T(ix + (if stepX > 0: 1 else: 0)) * cellX
  let nby = g.bMin.y + T(iy + (if stepY > 0: 1 else: 0)) * cellY
  let nbz = g.bMin.z + T(iz + (if stepZ > 0: 1 else: 0)) * cellZ
  var tMaxX = if abs(dir.x) > T(1e-12): t0 + (nbx - p0.x) * invDx else: T(1e30)
  var tMaxY = if abs(dir.y) > T(1e-12): t0 + (nby - p0.y) * invDy else: T(1e30)
  var tMaxZ = if abs(dir.z) > T(1e-12): t0 + (nbz - p0.z) * invDz else: T(1e30)
  let tDeltaX = if abs(dir.x) > T(1e-12): cellX * abs(invDx) else: T(1e30)
  let tDeltaY = if abs(dir.y) > T(1e-12): cellY * abs(invDy) else: T(1e30)
  let tDeltaZ = if abs(dir.z) > T(1e-12): cellZ * abs(invDz) else: T(1e30)
  var tCur = t0; var tauCum = 0.0; var alphaSum = 0.0
  while tCur < t1:
    let tNext = min(t1, min(tMaxX, min(tMaxY, tMaxZ)))
    let ds = tNext - tCur
    if ds > T(0):
      let cIdx = (iz * g.ny + iy) * g.nx + ix
      let kap = if g.kappaCont.len >= g.nx * g.ny * g.nz: g.kappa[cIdx] + g.kappaCont[cIdx] else: g.kappa[cIdx]
      if kap > T(0):
        let dTau = float64(kap) * float64(ds)
        let segAbs = exp(-tauCum) * float64(absorptanceSafe(dTau))
        let zid = int(g.zoneId[cIdx])
        if zid >= 0 and zid < mZones and zid < zoneAlpha.len:
          zoneAlpha[zid] += segAbs
        alphaSum += segAbs
        tauCum += dTau
    tCur = tNext
    if tCur >= t1: break
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX
      if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY
      if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ
      if iz < 0 or iz >= g.nz: break
  (exp(-tauCum), alphaSum, tauCum)

func patchAabb*[T: SomeFloat](p: RadiativePatch[T]): VfAabb[T] {.inline.} =
  let pad = T(1e-4)
  if p.kind == rpkTriangle:
    return VfAabb[T](
      min: vfVec3(min(p.v0.x, min(p.v1.x, p.v2.x)) - pad,
                  min(p.v0.y, min(p.v1.y, p.v2.y)) - pad,
                  min(p.v0.z, min(p.v1.z, p.v2.z)) - pad),
      max: vfVec3(max(p.v0.x, max(p.v1.x, p.v2.x)) + pad,
                  max(p.v0.y, max(p.v1.y, p.v2.y)) + pad,
                  max(p.v0.z, max(p.v1.z, p.v2.z)) + pad),
    )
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
  of rpkTriangle:
    if not p.active: return (false, tMax)
    intersectTriWatertight(p.v0, p.v1, p.v2, orig, dir, tMin, tMax)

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
  let areaEps = if enc.areaEps > T(0): enc.areaEps else: T(1e-2)
  for i in 0 ..< n:
    if enc.patches[i].kind == rpkTriangle:
      let d0 = lengthSq(enc.patches[i].v0 - enc.patches[i].lastV0)
      let d1 = lengthSq(enc.patches[i].v1 - enc.patches[i].lastV1)
      let d2 = lengthSq(enc.patches[i].v2 - enc.patches[i].lastV2)
      let aPrev = enc.patches[i].lastArea
      let aDiff = if aPrev > T(0): abs(enc.patches[i].area - aPrev) / aPrev else: T(1)
      if d0 > posEps2 or d1 > posEps2 or d2 > posEps2 or aDiff > areaEps:
        dirty = true
        enc.patches[i].lastV0 = enc.patches[i].v0
        enc.patches[i].lastV1 = enc.patches[i].v1
        enc.patches[i].lastV2 = enc.patches[i].v2
        enc.patches[i].lastArea = enc.patches[i].area
    else:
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
    if pi.kind == rpkTriangle and not pi.active: continue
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
      of rpkTriangle:
        let (b0, b1, b2) = sampleTriBary[T](u0, u1, enc.sampler)
        orig = pi.v0 * T(b0) + pi.v1 * T(b1) + pi.v2 * T(b2)
        nrm = pi.nrm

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


# ==============================================================================
# v1.2.0 (Slice 30): Multi-Band Scattering DDA & Specular-Diffuse Helpers
# ==============================================================================

const
  VfMaxWsggBands* = 5
  VfMaxParticipatingZones* = 64

func vfAbsorptanceSafe(tau: float64): float64 {.inline.} =
  if tau <= 0.0: return 0.0
  if tau < 0.25:
    return tau * (1.0 - tau * (0.5 - tau * (1.0/6.0 - tau * (1.0/24.0 -
           tau * (1.0/120.0 - tau * (1.0/720.0 - tau * (1.0/5040.0)))))))
  1.0 - exp(-tau)

func enclosureHasFresnel*[T: SomeFloat](enc: DynamicViewFactorEnclosure[T]): bool {.inline.} =
  for p in enc.patches:
    if p.fresnelKind != fmkConstant: return true
  false

func enclosureHasSpecular*[T: SomeFloat](enc: DynamicViewFactorEnclosure[T]): bool {.inline.} =
  ## True if any patch in the enclosure has non-zero specular reflectivity rho_s or a Fresnel model.
  for p in enc.patches:
    if p.specularReflectivity > T(0) or p.fresnelKind != fmkConstant: return true
  false

proc ddaAccumulateRayMultiBandScatter*[T: SomeFloat](
  g: VoxelMediaGrid[T];
  orig, dir: VfVec3[T];
  tMax: T;
  kBands: array[VfMaxWsggBands, float64];
  nAbsBands: int;
  bandTrans: var array[VfMaxWsggBands, float64];
  bandZoneAbs: var array[VfMaxWsggBands, array[VfMaxParticipatingZones, float64]];
  bandScat: var array[VfMaxWsggBands, float64];
) {.inline.} =
  ## Zero-alloc single-pass 3D Amanatides-Woo DDA across J+1 spectral bands with
  ## exact absorption vs out-scattering split (pure scattering deposits 0.0 gas heating).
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
  for _ in 0 ..< g.nx + g.ny + g.nz + 8:
    let tNext = min(tExit, min(tMaxX, min(tMaxY, tMaxZ)))
    let ds = tNext - tCur
    if ds > 0.0:
      let cIdx = (iz * g.ny + iy) * g.nx + ix
      let pWc = max(0.0, float64(g.kappa[cIdx]))
      let kCont = if hasCont: max(0.0, float64(g.kappaCont[cIdx])) else: 0.0
      let sigTr = if hasScat: max(0.0, float64(g.sigmaScat[cIdx])) else: 0.0
      if pWc > 0.0 or kCont > 0.0 or sigTr > 0.0:
        let z = clamp(int(g.zoneId[cIdx]), 0, VfMaxParticipatingZones - 1)
        for b in 0 ..< nB:
          let tr = bandTrans[b]
          if tr <= 0.0: continue
          let ka = if hasCont: kBands[b] * pWc + kCont else: kBands[b] * pWc
          let ke = ka + sigTr
          if ke <= 0.0: continue
          let segExt = tr * vfAbsorptanceSafe(ke * ds)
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

func reflectSpecularDir*[T: SomeFloat](dir, normal: VfVec3[T]): VfVec3[T] {.inline.} =
  ## Exact mirror reflection r = d - 2*(d . n)*n normalized.
  let dn = dir.x * normal.x + dir.y * normal.y + dir.z * normal.z
  let rx = dir.x - T(2) * dn * normal.x
  let ry = dir.y - T(2) * dn * normal.y
  let rz = dir.z - T(2) * dn * normal.z
  let invL = T(1) / max(sqrt(rx * rx + ry * ry + rz * rz), T(1e-12))
  VfVec3[T](x: rx * invL, y: ry * invL, z: rz * invL)


# ==============================================================================
# v1.3.0: Rough-Specular GGX & Beckmann VNDF + Heitz (2016) Multi-Scat Walk
# ==============================================================================

func vfRoughU01(state: var uint64): float64 {.inline.} =
  (float64(splitMix64(state) shr 11) + 0.5) * (1.0 / 9007199254740992.0)

func smithLambdaGgx*(mu, alpha: float64): float64 {.inline.} =
  let a = max(1e-6, alpha)
  let m = max(1e-12, abs(mu))
  let m2 = m * m
  0.5 * (sqrt(1.0 + a * a * (1.0 - m2) / m2) - 1.0)

func smithLambdaBeckmann*(mu, alpha: float64): float64 {.inline.} =
  let a = max(1e-6, alpha)
  let m = max(1e-12, abs(mu))
  let sinT = sqrt(max(0.0, 1.0 - m * m))
  let aParam = m / (a * max(sinT, 1e-12))
  if aParam >= 6.0: return 0.0
  max(0.0, 0.5 * (exp(-aParam * aParam) / (aParam * sqrt(PI)) - erfc(aParam)))

func erfinvApprox*(xIn: float64): float64 {.inline.} =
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

func sampleGgxVndfLocal*(woLocal: VfVec3[float64]; alpha, u1, u2: float64): VfVec3[float64] {.inline.} =
  let a = max(1e-6, alpha)
  let vh = normalize(vfVec3(a * woLocal.x, a * woLocal.y, woLocal.z))
  let phi = 2.0 * PI * u1
  let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
  let sinT = sqrt(clamp(1.0 - z * z, 0.0, 1.0))
  let c = vfVec3(sinT * cos(phi), sinT * sin(phi), z)
  let h = c + vh
  normalize(vfVec3(a * h.x, a * h.y, max(0.0, h.z)))

func sampleBeckmannVndfLocal*(woLocal: VfVec3[float64]; alpha, u1, u2: float64): VfVec3[float64] {.inline.} =
  let a = max(1e-6, alpha)
  let vh = normalize(vfVec3(a * woLocal.x, a * woLocal.y, woLocal.z))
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
  normalize(vfVec3(-a * rx, -a * ry, 1.0))

func sampleHeitzMicroWalkLocal*(
  woLocalIn: VfVec3[float64];
  alpha: float64;
  ndf: MicrofacetNdfKind;
  rng: var uint64;
  maxMicroBounces: int = 32;
): tuple[wiLocal: VfVec3[float64], bounces: int] {.inline.} =
  let a = max(1e-6, alpha)
  var wo = woLocalIn
  if wo.z <= 1e-12:
    wo = normalize(vfVec3(wo.x, wo.y, 1e-12))
  var d = vfVec3(-wo.x, -wo.y, -wo.z)
  var c = 1.0
  var bounces = 0
  for _ in 0 ..< maxMicroBounces:
    let uH = vfRoughU01(rng)
    if d.z > 0.0:
      let lam = if ndf == mnkGgx: smithLambdaGgx(d.z, a) else: smithLambdaBeckmann(d.z, a)
      if lam <= 1e-15: return (normalize(d), bounces)
      if uH < pow(c, lam): return (normalize(d), bounces)
      c = min(1.0, c / pow(max(uH, 1e-300), 1.0 / lam))
    else:
      let lam = if ndf == mnkGgx: smithLambdaGgx(-d.z, a) else: smithLambdaBeckmann(-d.z, a)
      c = max(1e-300, c * pow(uH, 1.0 / (1.0 + lam)))
    let u1 = vfRoughU01(rng); let u2 = vfRoughU01(rng)
    let v = vfVec3(-d.x, -d.y, -d.z)
    let h = if ndf == mnkGgx: sampleGgxVndfLocal(v, a, u1, u2) else: sampleBeckmannVndfLocal(v, a, u1, u2)
    let dh = dot(d, h)
    d = normalize(d - h * (2.0 * dh))
    inc bounces
  if d.z <= 1e-9: d = normalize(vfVec3(d.x, d.y, max(1e-6, abs(d.z))))
  (d, bounces)


func evalFresnelExact*[T: SomeFloat](
  kind: FresnelModelKind; mu, f0, eta, k: T
): tuple[refl, eps: T] {.inline.} =
  ## Kahan sign-branched + strictly positive-numerator cancellation-free Fresnel.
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

func smithLambdaAniso*(w: VfVec3[float64]; ax, ay: float64; ndf: MicrofacetNdfKind): float64 {.inline.} =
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
  woLocal: VfVec3[float64];
  ax, ay: float64;
  ndf: MicrofacetNdfKind;
  u1, u2: float64;
): VfVec3[float64] {.inline.} =
  let axSafe = max(1e-6, ax)
  let aySafe = max(1e-6, ay)
  let vh = normalize(vfVec3(axSafe * woLocal.x, aySafe * woLocal.y, woLocal.z))
  case ndf
  of mnkGgx:
    let phi = 2.0 * PI * u1
    let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
    let sinT = sqrt(clamp(1.0 - z * z, 0.0, 1.0))
    let c = vfVec3(sinT * cos(phi), sinT * sin(phi), z)
    let h = c + vh
    return normalize(vfVec3(axSafe * h.x, aySafe * h.y, max(0.0, h.z)))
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
    return normalize(vfVec3(-axSafe * rx, -aySafe * ry, 1.0))

func sampleAnisoFresnelMicroWalkLocal*(
  woLocalIn: VfVec3[float64];
  ax, ay: float64;
  ndf: MicrofacetNdfKind;
  fKind: FresnelModelKind;
  rhoS, eta, k: float64;
  rng: var uint64;
  maxMicroBounces: int = 64;
): tuple[wiLocal: VfVec3[float64], fresnelWeight: float64, bounces: int] {.inline.} =
  let axSafe = max(1e-6, ax)
  let aySafe = max(1e-6, ay)
  var wo = woLocalIn
  if wo.z <= 1e-12:
    wo = normalize(vfVec3(wo.x, wo.y, 1e-12))
  var d = vfVec3(-wo.x, -wo.y, -wo.z)
  var c = 1.0
  var fWeight = 1.0
  var bounces = 0
  for _ in 0 ..< maxMicroBounces:
    let uH = vfRoughU01(rng)
    if d.z > 0.0:
      let lam = smithLambdaAniso(d, axSafe, aySafe, ndf)
      if lam <= 1e-15: return (normalize(d), fWeight, bounces)
      let pEsc = if lam > 1e11: 0.0 else: pow(c, lam)
      if uH < pEsc: return (normalize(d), fWeight, bounces)
      c = if lam > 1e11: c else: min(1.0, c / pow(max(uH, 1e-300), 1.0 / lam))
    else:
      let lam = smithLambdaAniso(vfVec3(-d.x, -d.y, -d.z), axSafe, aySafe, ndf)
      c = if lam > 1e11: 0.0 else: max(1e-300, c * pow(uH, 1.0 / (1.0 + lam)))
    let u1 = vfRoughU01(rng); let u2 = vfRoughU01(rng)
    let v = vfVec3(-d.x, -d.y, -d.z)
    let h = sampleVndfAnisoLocal(v, axSafe, aySafe, ndf, u1, u2)
    let cosM = max(0.0, dot(v, h))
    if fKind != fmkConstant:
      fWeight *= evalFresnelF64(fKind, cosM, rhoS, eta, k)
    let dh = dot(d, h)
    d = normalize(d - h * (2.0 * dh))
    inc bounces
  if d.z <= 1e-9: d = normalize(vfVec3(d.x, d.y, max(1e-6, abs(d.z))))
  (d, fWeight, bounces)

func patchAnchoredFrame*[T: SomeFloat](
  p: RadiativePatch[T];
  nrm: VfVec3[T];
): tuple[uAx, vAx: VfVec3[T]] {.inline.} =
  var u: VfVec3[T]
  if p.kind == rpkTriangle:
    let e1 = p.v1 - p.v0
    u = e1 - nrm * dot(e1, nrm)
    if lengthSq(u) <= T(1e-12):
      let e2 = p.v2 - p.v0
      u = e2 - nrm * dot(e2, nrm)
  else:
    let tLoc = if lengthSq(p.tangentLocal) > T(1e-12): p.tangentLocal else: vfVec3(T(1), T(0), T(0))
    var tW = rotate(p.worldXform.rotation, tLoc)
    u = tW - nrm * dot(tW, nrm)
    if lengthSq(u) <= T(1e-12):
      tW = rotate(p.worldXform.rotation, vfVec3(T(0), T(1), T(0)))
      u = tW - nrm * dot(tW, nrm)
  var uAx, vAx: VfVec3[T]
  if lengthSq(u) <= T(1e-12):
    let (b1, b2) = duffOnb(nrm)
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


# ==============================================================================
# Slice 34: Per-Band Spectral Fresnel, Soot Fouling & Multi-Band Micro-Walk
# ==============================================================================

const MaxSpectralBands* = 5

type
  SpectralBandOptics*[T: SomeFloat] = object
    fresnelKind*: FresnelModelKind
    eta*, k*, rho0*, epsBase*: T

  SootFoulingOptics*[T: SomeFloat] = object
    kappaRef*, lambdaRefUm*, alphaDisp*, sootEta*, sootK*: T

func defaultSootFoulingOptics*[T: SomeFloat](): SootFoulingOptics[T] {.inline.} =
  SootFoulingOptics[T](
    kappaRef: T(1.0e6),
    lambdaRefUm: T(1.0),
    alphaDisp: T(1.0),
    sootEta: T(1.75),
    sootK: T(0.65),
  )

func evalSootFouledOptics*(
  rSub, rSoot, mu, kappaFoul, deltaS: float64
): tuple[refl, eps: float64] {.inline.} =
  ## Beer-Lambert spectral soot-fouling optics with exact Kirchhoff preservation.
  if deltaS <= 0.0 or kappaFoul <= 0.0:
    let r = clamp(rSub, 0.0, 1.0)
    return (r, 1.0 - r)
  let beta = exp(-2.0 * kappaFoul * deltaS / max(mu, 0.15))
  let rEff = clamp(rSoot + (rSub - rSoot) * beta, 0.0, 1.0)
  (rEff, 1.0 - rEff)

proc sampleAnisoSpectralMicroWalkLocal*[T: SomeFloat](
  woLocal: VfVec3[float64];
  ax, ay: float64;
  ndf: MicrofacetNdfKind;
  bands: openArray[SpectralBandOptics[T]];
  rng: var uint64;
  maxMicroBounces: int = 32;
): tuple[wiLocal: VfVec3[float64], fresnelWeights: array[MaxSpectralBands, float64], bounces: int] {.inline.} =
  ## Shared-geometry single-pass multi-band anisotropic GGX/Beckmann micro-walk.
  let nB = min(MaxSpectralBands, bands.len)
  let axSafe = max(1e-6, ax)
  let aySafe = max(1e-6, ay)
  var wo = woLocal
  if wo.z <= 1e-12:
    wo = normalize(vfVec3(wo.x, wo.y, 1e-12))
  var d = vfVec3(-wo.x, -wo.y, -wo.z)
  var c = 1.0
  var fWeights: array[MaxSpectralBands, float64]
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
      let lam = smithLambdaAniso(vfVec3(-d.x, -d.y, -d.z), axSafe, aySafe, ndf)
      c = if lam > 1e11: 0.0 else: max(1e-300, c * pow(uH, 1.0 / (1.0 + lam)))
    let u1 = vfRoughU01(rng)
    let u2 = vfRoughU01(rng)
    let v = vfVec3(-d.x, -d.y, -d.z)
    let h = sampleVndfAnisoLocal(v, axSafe, aySafe, ndf, u1, u2)
    let cosM = max(0.0, dot(v, h))
    for b in 0 ..< nB:
      let bo = bands[b]
      fWeights[b] *= evalFresnelExact[float64](bo.fresnelKind, cosM, float64(bo.rho0), float64(bo.eta), float64(bo.k)).refl
    let dh = dot(d, h)
    d = normalize(d - h * (2.0 * dh))
    inc bounces
  if d.z <= 1e-9: d = normalize(vfVec3(d.x, d.y, max(1e-6, abs(d.z))))
  (d, fWeights, bounces)
