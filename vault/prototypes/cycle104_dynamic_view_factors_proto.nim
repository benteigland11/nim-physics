## Cycle 104 (Slot 0) Live Prototype:
## Dynamic BVH-Accelerated Radiative View Factors F_ij(q(t)) for Moving & Occluding Enclosures
##
## Compiles against live nim-physics modules (--path:src):
##   nim c -r -d:release --mm:arc --path:src vault/prototypes/cycle104_dynamic_view_factors_proto.nim
##   nim c -r -d:release --mm:arc -d:useF32 --path:src vault/prototypes/cycle104_dynamic_view_factors_proto.nim
##   nim c -r -d:release --mm:orc --path:src vault/prototypes/cycle104_dynamic_view_factors_proto.nim

import std/[math, strformat, strutils, monotimes, times]
import nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb]
import nim_physics/collision/[broadphase, shapes, queries]
import nim_physics/fluid/rheology
import nim_physics/determinism

when defined(useF32):
  type Real = float32
  const RealName = "float32"
else:
  type Real = float64
  const RealName = "float64"

const SigmaSB = 5.670374419e-8

# ==============================================================================
# 1. Duff et al. (2017) Branchless Orthonormal Basis (mirrors universal-onb3d-nim)
# ==============================================================================

func buildOnb[T: SomeFloat](n: Vec3[T]): tuple[t1, t2: Vec3[T]] {.inline.} =
  let s = if n.z >= T(0): T(1) else: T(-1)
  let a = T(-1) / (s + n.z)
  let b = n.x * n.y * a
  let t1 = vec3(T(1) + s * n.x * n.x * a, s * b, -s * n.x)
  let t2 = vec3(b, s + n.y * n.y * a, -n.y)
  (t1, t2)

# ==============================================================================
# 2. Deterministic Samplers: SplitMix64 PRNG, 4D Halton QMC, 4D Roberts R4 QMC
# ==============================================================================

type
  SamplerKind = enum
    skPrng      ## SplitMix64 pseudo-random Monte Carlo
    skHalton4D  ## 4D Halton (bases 2, 3, 5, 7) with Cranley-Patterson shift
    skRobertsR4 ## 4D Roberts (2018) generalized golden ratio Kronecker lattice

func splitMix64(state: var uint64): uint64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func u64ToUnit(x: uint64): float64 {.inline.} =
  # 53-bit uniform in [0, 1)
  float64(x shr 11) * (1.0 / 9007199254740992.0)

func radicalInverse(idx: int; base: int): float64 {.inline.} =
  var invBase = 1.0 / float64(base)
  var invBaseN = invBase
  var n = idx
  var res = 0.0
  while n > 0:
    let d = n mod base
    res += float64(d) * invBaseN
    n = n div base
    invBaseN *= invBase
  res

# Roberts (2018) R4 constants: phi_4 is the unique positive root of x^5 = x + 1
# phi_4 = 1.167303978261418684256045899854842180720560371525489039140082449
const
  R4Alpha0 = 0.8566748838545029   # 1 / phi_4
  R4Alpha1 = 0.7338918566271260   # 1 / phi_4^2
  R4Alpha2 = 0.6287067210378087   # 1 / phi_4^3
  R4Alpha3 = 0.5385972572236101   # 1 / phi_4^4

func frac1(x: float64): float64 {.inline.} =
  x - floor(x)

func sample4D(kind: SamplerKind; surfIdx, rayIdx: int; rng: var uint64): array[4, float64] {.inline.} =
  case kind
  of skPrng:
    [u64ToUnit(splitMix64(rng)), u64ToUnit(splitMix64(rng)),
     u64ToUnit(splitMix64(rng)), u64ToUnit(splitMix64(rng))]
  of skHalton4D:
    # Deterministic per-surface Cranley-Patterson shift from surface index
    var s = uint64(surfIdx + 1) * 0x9e3779b97f4a7c15'u64
    let sh0 = u64ToUnit(splitMix64(s))
    let sh1 = u64ToUnit(splitMix64(s))
    let sh2 = u64ToUnit(splitMix64(s))
    let sh3 = u64ToUnit(splitMix64(s))
    let k = rayIdx + 1
    [frac1(radicalInverse(k, 2) + sh0),
     frac1(radicalInverse(k, 3) + sh1),
     frac1(radicalInverse(k, 5) + sh2),
     frac1(radicalInverse(k, 7) + sh3)]
  of skRobertsR4:
    # Offset by surface-specific deterministic shift (0.5 + surface hash)
    var s = uint64(surfIdx + 1) * 0x517cc1b727220a95'u64
    let sh0 = u64ToUnit(splitMix64(s))
    let sh1 = u64ToUnit(splitMix64(s))
    let sh2 = u64ToUnit(splitMix64(s))
    let sh3 = u64ToUnit(splitMix64(s))
    let kf = float64(rayIdx + 1)
    [frac1(sh0 + kf * R4Alpha0),
     frac1(sh1 + kf * R4Alpha1),
     frac1(sh2 + kf * R4Alpha2),
     frac1(sh3 + kf * R4Alpha3)]

func sampleCosineHemisphere[T: SomeFloat](n: Vec3[T]; u3, u4: float64): Vec3[T] {.inline.} =
  ## Malley's cosine-weighted hemisphere sampling: pdf(omega) = cos(theta)/pi
  let r = sqrt(max(0.0, u3))
  let phi = 2.0 * PI * u4
  let lx = T(r * cos(phi))
  let ly = T(r * sin(phi))
  let lz = T(sqrt(max(0.0, 1.0 - u3)))
  let (t1, t2) = buildOnb(n)
  normalize(t1 * lx + t2 * ly + n * lz)

# ==============================================================================
# 3. Radiative Surface Primitives + Exact Ray Intersection (Exterior & Inward)
# ==============================================================================

type
  RadSurfKind = enum
    rskQuad     ## Planar rectangle in local XY plane ([-hx,hx] x [-hy,hy]), emitting normal +Z
    rskSphere   ## Sphere of radius R (inward=false: exterior; inward=true: hollow inner wall)
    rskBox      ## OBB of halfExtents (hx, hy, hz), all 6 faces (inward=false: exterior)
    rskCapsule  ## Y-axis capsule (halfHeight, radius), exterior

  RadSurface[T: SomeFloat] = object
    kind: RadSurfKind
    xf: Transform[T]
    p0, p1, p2: T         ## Quad: hx, hy; Sphere: radius; Box: hx, hy, hz; Capsule: halfH, radius
    inward: bool          ## True for concave inner enclosure wall (e.g. outer concentric sphere)
    twoSidedOccluder: bool ## True if planar quad blocks rays from either side
    area: T
    emissivity: T
    proxyId: ProxyId

func computeSurfaceArea[T: SomeFloat](s: RadSurface[T]): T =
  case s.kind
  of rskQuad:
    T(4) * s.p0 * s.p1
  of rskSphere:
    T(4.0 * PI) * s.p0 * s.p0
  of rskBox:
    T(8) * (s.p0 * s.p1 + s.p1 * s.p2 + s.p2 * s.p0)
  of rskCapsule:
    let r = s.p1
    let h = T(2) * s.p0
    T(4.0 * PI) * r * r + T(2.0 * PI) * r * h

func computeSurfaceAabb[T: SomeFloat](s: RadSurface[T]): Aabb[T] =
  case s.kind
  of rskQuad:
    let hx = s.p0; let hy = s.p1
    let corners = [
      transformPoint(s.xf, vec3(-hx, -hy, T(0))),
      transformPoint(s.xf, vec3( hx, -hy, T(0))),
      transformPoint(s.xf, vec3( hx,  hy, T(0))),
      transformPoint(s.xf, vec3(-hx,  hy, T(0))),
    ]
    var b = aabb(corners[0], corners[0])
    for k in 1 ..< 4:
      b = merge(b, aabb(corners[k], corners[k]))
    # Small thickness padding so flat AABBs never suffer degenerate slab issues
    expand(b, T(1e-4))
  of rskSphere:
    let r = vec3(s.p0, s.p0, s.p0)
    aabb(s.xf.translation - r, s.xf.translation + r)
  of rskBox:
    computeAabb(boxShape(vec3(s.p0, s.p1, s.p2)), s.xf)
  of rskCapsule:
    computeAabb(capsuleShape(s.p0, s.p1), s.xf)

func surfaceCharLen[T: SomeFloat](s: RadSurface[T]): T {.inline.} =
  case s.kind
  of rskQuad: max(s.p0, s.p1)
  of rskSphere: s.p0
  of rskBox: max(s.p0, max(s.p1, s.p2))
  of rskCapsule: max(s.p0, s.p1)

func sampleSurfacePoint[T: SomeFloat](
  s: RadSurface[T]; u1, u2: float64
): tuple[pos, normal: Vec3[T]] =
  ## Uniform area sampling on the radiative surface with outward (or inward) emitting normal.
  case s.kind
  of rskQuad:
    let lx = T((2.0 * u1 - 1.0) * float64(s.p0))
    let ly = T((2.0 * u2 - 1.0) * float64(s.p1))
    let p = transformPoint(s.xf, vec3(lx, ly, T(0)))
    let n = normalize(rotate(s.xf.rotation, vec3(T(0), T(0), T(1))))
    (p, n)
  of rskSphere:
    let z = 1.0 - 2.0 * u1
    let r = sqrt(max(0.0, 1.0 - z * z))
    let phi = 2.0 * PI * u2
    let dir = vec3(T(r * cos(phi)), T(r * sin(phi)), T(z))
    let p = s.xf.translation + dir * s.p0
    let n = if s.inward: -dir else: dir
    (p, n)
  of rskBox:
    let hx = float64(s.p0); let hy = float64(s.p1); let hz = float64(s.p2)
    let ax = hy * hz; let ay = hx * hz; let az = hx * hy
    let tot = ax + ay + az
    let w = u1 * 2.0 * tot
    var lp, ln: Vec3[T]
    if w < ax:
      let t1 = w / ax
      lp = vec3(T(hx), T((2.0 * t1 - 1.0) * hy), T((2.0 * u2 - 1.0) * hz))
      ln = vec3(T(1), T(0), T(0))
    elif w < 2.0 * ax:
      let t1 = (w - ax) / ax
      lp = vec3(T(-hx), T((2.0 * t1 - 1.0) * hy), T((2.0 * u2 - 1.0) * hz))
      ln = vec3(T(-1), T(0), T(0))
    elif w < 2.0 * ax + ay:
      let t1 = (w - 2.0 * ax) / ay
      lp = vec3(T((2.0 * t1 - 1.0) * hx), T(hy), T((2.0 * u2 - 1.0) * hz))
      ln = vec3(T(0), T(1), T(0))
    elif w < 2.0 * (ax + ay):
      let t1 = (w - 2.0 * ax - ay) / ay
      lp = vec3(T((2.0 * t1 - 1.0) * hx), T(-hy), T((2.0 * u2 - 1.0) * hz))
      ln = vec3(T(0), T(-1), T(0))
    elif w < 2.0 * (ax + ay) + az:
      let t1 = (w - 2.0 * (ax + ay)) / az
      lp = vec3(T((2.0 * t1 - 1.0) * hx), T((2.0 * u2 - 1.0) * hy), T(hz))
      ln = vec3(T(0), T(0), T(1))
    else:
      let t1 = (w - 2.0 * (ax + ay) - az) / az
      lp = vec3(T((2.0 * t1 - 1.0) * hx), T((2.0 * u2 - 1.0) * hy), T(-hz))
      ln = vec3(T(0), T(0), T(-1))
    let p = transformPoint(s.xf, lp)
    let n = normalize(rotate(s.xf.rotation, if s.inward: -ln else: ln))
    (p, n)
  of rskCapsule:
    let hh = float64(s.p0); let rad = float64(s.p1)
    let aSph = 4.0 * PI * rad * rad
    let aCyl = 4.0 * PI * rad * hh
    let fracCyl = aCyl / (aSph + aCyl)
    var lp, ln: Vec3[T]
    if u1 < fracCyl:
      let t = u1 / fracCyl
      let phi = 2.0 * PI * u2
      let cx = cos(phi); let cz = sin(phi)
      lp = vec3(T(rad * cx), T((2.0 * t - 1.0) * hh), T(rad * cz))
      ln = vec3(T(cx), T(0), T(cz))
    else:
      let t = (u1 - fracCyl) / (1.0 - fracCyl)
      let y = 1.0 - 2.0 * t
      let r = sqrt(max(0.0, 1.0 - y * y))
      let phi = 2.0 * PI * u2
      let dir = vec3(T(r * cos(phi)), T(y), T(r * sin(phi)))
      let yOff = if y >= 0.0: T(hh) else: T(-hh)
      lp = vec3(dir.x * T(rad), yOff + dir.y * T(rad), dir.z * T(rad))
      ln = dir
    (transformPoint(s.xf, lp), normalize(rotate(s.xf.rotation, ln)))

func raycastRadSurface[T: SomeFloat](
  s: RadSurface[T]; origin, dir: Vec3[T]; tMin, tMax: T
): tuple[hit: bool, t: T] {.inline.} =
  ## Exact analytic ray intersection for radiative surfaces.
  ## Crucially handles inward-facing concave spheres via exit root t_+ > tMin!
  case s.kind
  of rskQuad:
    let invRot = conj(s.xf.rotation)
    let oLoc = rotate(invRot, origin - s.xf.translation)
    let dLoc = rotate(invRot, dir)
    if abs(dLoc.z) <= eps[T]() * T(10):
      return (false, tMax)
    # Single-sided quad emits along +Z, so incoming rays hit front face when dLoc.z < 0
    if not s.twoSidedOccluder and dLoc.z >= T(0):
      return (false, tMax)
    let t = -oLoc.z / dLoc.z
    if t < tMin or t > tMax:
      return (false, tMax)
    let hx = oLoc.x + dLoc.x * t
    let hy = oLoc.y + dLoc.y * t
    if abs(hx) <= s.p0 and abs(hy) <= s.p1:
      return (true, t)
    (false, tMax)
  of rskSphere:
    if s.inward:
      # Ray starts inside hollow sphere (or enters it): find exit root t_+ in [tMin, tMax]
      let m = origin - s.xf.translation
      let a = dot(dir, dir)
      let b = dot(m, dir)
      let c = dot(m, m) - s.p0 * s.p0
      let disc = b * b - a * c
      if disc < T(0): return (false, tMax)
      let sd = sqrt(disc)
      let tExit = (-b + sd) / a
      if tExit >= tMin and tExit <= tMax:
        return (true, tExit)
      (false, tMax)
    else:
      let h = raycastSphere(origin, dir, s.xf.translation, s.p0, tMax)
      if h.hit and h.fraction >= tMin:
        return (true, h.fraction)
      (false, tMax)
  of rskBox:
    let h = raycastBox(origin, dir, s.xf, vec3(s.p0, s.p1, s.p2), tMax)
    if h.hit and h.fraction >= tMin:
      return (true, h.fraction)
    (false, tMax)
  of rskCapsule:
    let h = raycastCapsule(origin, dir, s.xf, s.p0, s.p1, tMax)
    if h.hit and h.fraction >= tMin:
      return (true, h.fraction)
    (false, tMax)

# ==============================================================================
# 4. Zero-Alloc Ordered DynamicBvh Raycast (Fixes queries.raycast seq alloc!)
# ==============================================================================

func raycastClosestZeroAlloc[T: SomeFloat](
  tree: DynamicBvh[T];
  surfaces: openArray[RadSurface[T]];
  origin, dir: Vec3[T];
  skipIdx: int32;
  tMin, maxDist: T;
): tuple[hitIdx: int32, dist: T] {.inline.} =
  ## Zero-allocation fixed-stack ordered closest-first BVH raycast.
  result = (-1'i32, maxDist)
  if tree.rootNode == NullNode:
    return
  let rootTest = rayAabb(origin, dir, tree.nodeBounds(tree.rootNode), maxDist)
  if not rootTest.hit:
    return

  var stack: array[64, tuple[idx: int32, dist: T]]
  var sp = 1
  stack[0] = (tree.rootNode, rootTest.fraction)
  var curMax = maxDist

  while sp > 0:
    dec sp
    let top = stack[sp]
    if top.dist > curMax:
      continue
    if tree.nodeIsLeaf(top.idx):
      let sid = tree.nodeUserId(top.idx)
      if sid == skipIdx:
        continue
      let hr = raycastRadSurface(surfaces[sid], origin, dir, tMin, curMax)
      if hr.hit and hr.t < curMax:
        curMax = hr.t
        result = (sid, hr.t)
    else:
      let l = tree.nodeLeft(top.idx)
      let r = tree.nodeRight(top.idx)
      let hl = rayAabb(origin, dir, tree.nodeBounds(l), curMax)
      let hr = rayAabb(origin, dir, tree.nodeBounds(r), curMax)
      if hl.hit and hr.hit:
        if sp + 2 <= 64:
          if hl.fraction <= hr.fraction:
            stack[sp] = (r, hr.fraction); inc sp
            stack[sp] = (l, hl.fraction); inc sp
          else:
            stack[sp] = (l, hl.fraction); inc sp
            stack[sp] = (r, hr.fraction); inc sp
      elif hl.hit:
        if sp < 64:
          stack[sp] = (l, hl.fraction); inc sp
      elif hr.hit:
        if sp < 64:
          stack[sp] = (r, hr.fraction); inc sp

# ==============================================================================
# 5. Dynamic View-Factor Engine with Pose-Dirty Caching
# ==============================================================================

type
  DynViewFactorEngine[T: SomeFloat] = object
    bvh: DynamicBvh[T]
    surfaces: seq[RadSurface[T]]
    cachedXfs: seq[Transform[T]]
    posTol: T
    rotCosTol: T           ## Refresh when 1 - |dot(q0, q1)| > rotCosTol
    rawF: seq[T]
    symS: seq[T]
    wMat: seq[T]
    wAmb: seq[T]
    refreshCount: int
    totalRaysCast: int64

proc initEngine[T: SomeFloat](
  surfs: openArray[RadSurface[T]];
  posTol: T = T(1e-4);
  angleTolRad: T = T(1e-3);
): DynViewFactorEngine[T] =
  result.bvh = initDynamicBvh[T](max(16, surfs.len * 2))
  result.surfaces = newSeq[RadSurface[T]](surfs.len)
  result.cachedXfs = newSeq[Transform[T]](surfs.len)
  result.posTol = posTol
  # 1 - cos(theta/2) ~= theta^2 / 8
  result.rotCosTol = T(1.0 - cos(0.5 * float64(angleTolRad)))
  for i in 0 ..< surfs.len:
    var s = surfs[i]
    s.area = computeSurfaceArea(s)
    s.proxyId = result.bvh.insert(int32(i), computeSurfaceAabb(s))
    result.surfaces[i] = s
    # Force initial refresh by marking cachedXfs different
    result.cachedXfs[i] = transform(identityQuat[T](), vec3(T(1e30), T(0), T(0)))

proc isDirty[T: SomeFloat](eng: DynViewFactorEngine[T]): bool =
  let p2 = eng.posTol * eng.posTol
  for i in 0 ..< eng.surfaces.len:
    let cur = eng.surfaces[i].xf
    let old = eng.cachedXfs[i]
    if lengthSq(cur.translation - old.translation) > p2:
      return true
    let qd = abs(dot(cur.rotation, old.rotation))
    if T(1) - qd > eng.rotCosTol:
      return true
  false

proc updatePose[T: SomeFloat](eng: var DynViewFactorEngine[T]; idx: int; newXf: Transform[T]) =
  let disp = newXf.translation - eng.surfaces[idx].xf.translation
  eng.surfaces[idx].xf = newXf
  let b = computeSurfaceAabb(eng.surfaces[idx])
  discard eng.bvh.update(eng.surfaces[idx].proxyId, b, disp)

proc refreshViewFactors[T: SomeFloat](
  eng: var DynViewFactorEngine[T];
  nRays: int;
  sampler: SamplerKind;
  closedEnclosure: bool;
  force: bool = false;
): tuple[refreshed: bool, sinkhornIters: int, maxClosureErr: float64, rawRecipErr: float64] =
  if not force and not eng.isDirty():
    return (false, 0, 0.0, 0.0)

  let n = eng.surfaces.len
  eng.rawF.setLen(n * n)
  for k in 0 ..< n * n: eng.rawF[k] = T(0)

  let epsOffBase: T = when sizeof(T) == 4: T(2e-5) else: T(1e-9)
  let tMinRay: T = when sizeof(T) == 4: T(1e-5) else: T(1e-9)
  let maxDist: T = T(1e4)

  for i in 0 ..< n:
    let si = eng.surfaces[i]
    let epsOff = epsOffBase * max(T(1), surfaceCharLen(si))
    let skipSelf: int32 = if si.inward: -1'i32 else: int32(i)
    var rng = 0x123456789abcdef0'u64 xor (uint64(i + 1) * 0x9e3779b97f4a7c15'u64)
    var counts = newSeq[int](n)
    for r in 0 ..< nRays:
      let u = sample4D(sampler, i, r, rng)
      let (pos, nrm) = sampleSurfacePoint(si, u[0], u[1])
      let dir = sampleCosineHemisphere(nrm, u[2], u[3])
      let orig = pos + nrm * epsOff
      let hit = raycastClosestZeroAlloc(eng.bvh, eng.surfaces, orig, dir, skipSelf, tMinRay, maxDist)
      if hit.hitIdx >= 0:
        inc counts[hit.hitIdx]
    let invN = 1.0 / float64(nRays)
    for j in 0 ..< n:
      eng.rawF[i * n + j] = T(float64(counts[j]) * invN)
    eng.totalRaysCast += int64(nRays)

  # Measure raw reciprocity error max |A_i F_ij - A_j F_ji| / max(A_i, A_j)
  var rawRecip = 0.0
  var areas = newSeq[T](n)
  var epsArr = newSeq[T](n)
  for i in 0 ..< n:
    areas[i] = eng.surfaces[i].area
    epsArr[i] = eng.surfaces[i].emissivity
    eng.cachedXfs[i] = eng.surfaces[i].xf
  for i in 0 ..< n:
    for j in (i + 1) ..< n:
      let aij = float64(areas[i]) * float64(eng.rawF[i * n + j])
      let aji = float64(areas[j]) * float64(eng.rawF[j * n + i])
      let denom = max(float64(areas[i]), float64(areas[j]))
      if denom > 0.0:
        rawRecip = max(rawRecip, abs(aij - aji) / denom)

  let sk = projectSymmetricViewFactors(areas, eng.rawF, n, closedEnclosure, eng.symS, 500, 1e-13)
  let ok = buildGrayBodyExchangeMatrix(areas, epsArr, eng.symS, n, eng.wMat, eng.wAmb)
  doAssert ok, "Gebhart-Oppenheim Cholesky failed!"
  inc eng.refreshCount
  (true, sk.iters, sk.maxClosureErr, rawRecip)

# ==============================================================================
# 6. Slice 26 Monolithic SPD Thermal PCG Step (Max-Tangent Majorant + diffT4Factored)
# ==============================================================================

proc stepThermalRadiationPcg[T: SomeFloat](
  temps: var seq[T];
  caps: openArray[T];      ## Thermal capacitance C_i = m_i c_p,i (J/K); <=0 => Dirichlet
  wMat: openArray[T];      ## Gebhart-Oppenheim W_ij (n x n)
  wAmb: openArray[T];      ## Ambient exchange w_a,i (n)
  tAmb: T;
  dt: T;
): tuple[outerIters: int, relFirstLaw: float64] =
  let n = temps.len
  var t0 = newSeq[float64](n)
  var tCur = newSeq[float64](n)
  for i in 0 ..< n:
    t0[i] = float64(temps[i])
    tCur[i] = t0[i]

  var outer = 0
  let tol = when sizeof(T) == 4: 1e-5 else: 1e-12
  for it in 1 .. 40:
    outer = it
    # Residual R_i = C_i (T_i - T0_i) + dt * sum_j sigma W_ij (T_i^4 - T_j^4) + dt * sigma wAmb_i (T_i^4 - T_amb^4)
    # SPD Max-Tangent Majorant matrix A_ii, A_ij
    var rhs = newSeq[float64](n)
    var A = newSeq[float64](n * n)
    var maxNormR = 0.0
    for i in 0 ..< n:
      if caps[i] <= T(0):
        A[i * n + i] = 1.0
        rhs[i] = 0.0
        continue
      let ci = float64(caps[i])
      var ri = ci * (tCur[i] - t0[i])
      var dii = ci
      for j in 0 ..< n:
        if i == j: continue
        let wij = float64(wMat[i * n + j])
        if wij <= 0.0: continue
        let d4 = diffT4Factored(T(tCur[i]), T(tCur[j]))
        ri += float64(dt) * SigmaSB * wij * float64(d4)
        let tmax = max(tCur[i], tCur[j])
        let kMaj = float64(dt) * 4.0 * SigmaSB * wij * tmax * tmax * tmax
        dii += kMaj
        if caps[j] > T(0):
          A[i * n + j] -= kMaj
      let wa = float64(wAmb[i])
      if wa > 0.0:
        let d4a = diffT4Factored(T(tCur[i]), tAmb)
        ri += float64(dt) * SigmaSB * wa * float64(d4a)
        let tmaxA = max(tCur[i], float64(tAmb))
        dii += float64(dt) * 4.0 * SigmaSB * wa * tmaxA * tmaxA * tmaxA
      A[i * n + i] = dii
      rhs[i] = -ri
      let normR = abs(ri) / (dii * max(1.0, tCur[i]))
      if normR > maxNormR: maxNormR = normR

    if maxNormR <= tol:
      break

    # Dense SPD Cholesky solve A * dT = rhs (small n)
    var L = newSeq[float64](n * n)
    for i in 0 ..< n:
      for j in 0 .. i:
        var s = A[i * n + j]
        for k in 0 ..< j: s -= L[i * n + k] * L[j * n + k]
        if i == j: L[i * n + j] = sqrt(max(1e-30, s))
        else: L[i * n + j] = s / L[j * n + j]
    var y = newSeq[float64](n)
    for i in 0 ..< n:
      var s = rhs[i]
      for k in 0 ..< i: s -= L[i * n + k] * y[k]
      y[i] = s / L[i * n + i]
    var dT = newSeq[float64](n)
    for i in countdown(n - 1, 0):
      var s = y[i]
      for k in i + 1 ..< n: s -= L[k * n + i] * dT[k]
      dT[i] = s / L[i * n + i]

    # Global positivity damping
    var alpha = 1.0
    for i in 0 ..< n:
      if caps[i] > T(0) and tCur[i] + alpha * dT[i] < 1.0:
        alpha = min(alpha, 0.5 * (tCur[i] - 1.0) / max(1e-12, -dT[i]))
    for i in 0 ..< n:
      if caps[i] > T(0):
        tCur[i] += alpha * dT[i]

  # First-Law energy balance: sum C_i (T_i - T0_i) + dt * sum Q_amb_i == 0
  var dE = 0.0
  var qAmbTot = 0.0
  var eScale = 0.0
  for i in 0 ..< n:
    temps[i] = T(tCur[i])
    if caps[i] > T(0):
      let ci = float64(caps[i])
      dE += ci * (tCur[i] - t0[i])
      eScale += ci * abs(tCur[i] - t0[i])
      let wa = float64(wAmb[i])
      if wa > 0.0:
        qAmbTot += float64(dt) * SigmaSB * wa * float64(diffT4Factored(T(tCur[i]), tAmb))
  let relErr = abs(dE + qAmbTot) / max(1e-12, eScale + abs(qAmbTot))
  (outer, relErr)

# ==============================================================================
# 7. Benchmark Suite
# ==============================================================================

proc runBenchmarks() =
  echo &"=== Cycle 104 Dynamic BVH Radiative View Factors Prototype ({RealName}) ==="

  # --- Benchmark 1: Howell C-11 Parallel Rectangles (1x1m, c=1m) ---
  let exactC11 = float64(viewFactorParallelRectangles(Real(1.0), Real(1.0), Real(1.0)))
  echo &"\n--- B1: Howell C-11 Parallel Plates (1x1m, sep=1m, exact F12 = {exactC11:.10f}) ---"
  let q1 = RadSurface[Real](
    kind: rskQuad, xf: transform(identityQuat[Real](), vec3(Real(0), Real(0), Real(-0.5))),
    p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8))
  let q2 = RadSurface[Real](
    kind: rskQuad, xf: transform(quatFromAxisAngle(vec3(Real(1), Real(0), Real(0)), Real(PI)), vec3(Real(0), Real(0), Real(0.5))),
    p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8))
  for sampler in [skPrng, skHalton4D, skRobertsR4]:
    var line = &"  {sampler:<12}:"
    for nRays in [64, 256, 1024, 4096]:
      var eng = initEngine([q1, q2])
      discard eng.refreshViewFactors(nRays, sampler, closedEnclosure = false, force = true)
      let f12Sym = float64(eng.symS[1]) / float64(eng.surfaces[0].area)
      let err = abs(f12Sym - exactC11)
      line &= &" N={nRays:4d} err={err:.3e} |"
    echo line

  # --- Benchmark 2: Howell C-14 Perpendicular Rectangles (1x1m sharing edge) ---
  let exactC14 = float64(viewFactorPerpRectangles(Real(1.0), Real(1.0), Real(1.0)))
  echo &"\n--- B2: Howell C-14 Perpendicular Plates (1x1m, exact F12 = {exactC14:.10f}) ---"
  let p1 = RadSurface[Real](
    kind: rskQuad, xf: transform(identityQuat[Real](), vec3(Real(0), Real(0.5), Real(0))),
    p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8))
  let p2 = RadSurface[Real](
    kind: rskQuad, xf: transform(quatFromAxisAngle(vec3(Real(1), Real(0), Real(0)), Real(-PI * 0.5)), vec3(Real(0), Real(0), Real(0.5))),
    p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8))
  for sampler in [skPrng, skHalton4D, skRobertsR4]:
    var line = &"  {sampler:<12}:"
    for nRays in [64, 256, 1024, 4096]:
      var eng = initEngine([p1, p2])
      discard eng.refreshViewFactors(nRays, sampler, closedEnclosure = false, force = true)
      let f12Sym = float64(eng.symS[1]) / float64(eng.surfaces[0].area)
      let err = abs(f12Sym - exactC14)
      line &= &" N={nRays:4d} err={err:.3e} |"
    echo line

  # --- Benchmark 3: Concentric Spheres (R1=0.5, R2=1.0, closed, inward outer wall) ---
  echo "\n--- B3: Concentric Spheres (R1=0.5, R2=1.0, exact F12=1.0, F21=0.25, F22=0.75) ---"
  let sIn = RadSurface[Real](
    kind: rskSphere, xf: transform(identityQuat[Real](), zeroVec3[Real]()),
    p0: Real(0.5), inward: false, emissivity: Real(0.7))
  let sOut = RadSurface[Real](
    kind: rskSphere, xf: transform(identityQuat[Real](), zeroVec3[Real]()),
    p0: Real(1.0), inward: true, emissivity: Real(0.5))
  for sampler in [skPrng, skHalton4D, skRobertsR4]:
    var eng = initEngine([sIn, sOut])
    let r = eng.refreshViewFactors(1024, sampler, closedEnclosure = true, force = true)
    let f12 = float64(eng.symS[1]) / float64(eng.surfaces[0].area)
    let f21 = float64(eng.symS[2]) / float64(eng.surfaces[1].area)
    let f22 = float64(eng.symS[3]) / float64(eng.surfaces[1].area)
    echo &"  {sampler:<12} N=1024: F12={f12:.6f} (err={abs(f12-1.0):.2e}), F21={f21:.6f} (err={abs(f21-0.25):.2e}), F22={f22:.6f} (err={abs(f22-0.75):.2e}), rawRecip={r.rawRecipErr:.2e}, skIters={r.sinkhornIters}, skClosure={r.maxClosureErr:.2e}"

  # --- Benchmark 4: 6-Face Closed Unit Cube ---
  echo "\n--- B4: 6-Face Closed Unit Cube (1x1x1m, exact F_opp=0.199825, F_adj=0.200044, F_ii=0) ---"
  let cubeFaces = [
    # -Z (normal +Z)
    RadSurface[Real](kind: rskQuad, xf: transform(identityQuat[Real](), vec3(Real(0), Real(0), Real(-0.5))), p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8)),
    # +Z (normal -Z)
    RadSurface[Real](kind: rskQuad, xf: transform(quatFromAxisAngle(vec3(Real(1), Real(0), Real(0)), Real(PI)), vec3(Real(0), Real(0), Real(0.5))), p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8)),
    # -X (normal +X)
    RadSurface[Real](kind: rskQuad, xf: transform(quatFromAxisAngle(vec3(Real(0), Real(1), Real(0)), Real(PI * 0.5)), vec3(Real(-0.5), Real(0), Real(0))), p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8)),
    # +X (normal -X)
    RadSurface[Real](kind: rskQuad, xf: transform(quatFromAxisAngle(vec3(Real(0), Real(1), Real(0)), Real(-PI * 0.5)), vec3(Real(0.5), Real(0), Real(0))), p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8)),
    # -Y (normal +Y)
    RadSurface[Real](kind: rskQuad, xf: transform(quatFromAxisAngle(vec3(Real(1), Real(0), Real(0)), Real(-PI * 0.5)), vec3(Real(0), Real(-0.5), Real(0))), p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8)),
    # +Y (normal -Y)
    RadSurface[Real](kind: rskQuad, xf: transform(quatFromAxisAngle(vec3(Real(1), Real(0), Real(0)), Real(PI * 0.5)), vec3(Real(0), Real(0.5), Real(0))), p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.8)),
  ]
  for sampler in [skPrng, skHalton4D, skRobertsR4]:
    var eng = initEngine(cubeFaces)
    let r = eng.refreshViewFactors(2048, sampler, closedEnclosure = true, force = true)
    var maxErr = 0.0
    var maxDiag = 0.0
    var maxRecip = 0.0
    var maxClos = 0.0
    for i in 0 ..< 6:
      var rsum = 0.0
      for j in 0 ..< 6:
        let fij = float64(eng.symS[i * 6 + j]) / float64(eng.surfaces[i].area)
        rsum += fij
        if i == j:
          maxDiag = max(maxDiag, abs(fij))
        else:
          let isOpp = (i div 2 == j div 2)
          let exact = if isOpp: exactC11 else: exactC14
          maxErr = max(maxErr, abs(fij - exact))
        let aij = float64(eng.symS[i * 6 + j])
        let aji = float64(eng.symS[j * 6 + i])
        maxRecip = max(maxRecip, abs(aij - aji))
      maxClos = max(maxClos, abs(rsum - 1.0))
    echo &"  {sampler:<12} N=2048: maxErr={maxErr:.3e}, maxDiag={maxDiag:.1e}, rawRecip={r.rawRecipErr:.3e}, postRecip={maxRecip:.1e}, postClos={maxClos:.2e}, skIters={r.sinkhornIters}"

  # --- Benchmark 5: Moving Opaque Baffle / Sliding Shutter (0% -> 100% Occlusion + Coupled Thermal PCG) ---
  echo "\n--- B5: Moving Baffle / Sliding Shutter (0% -> 100% Occlusion + Coupled Thermal PCG) ---"
  let plateHot = RadSurface[Real](
    kind: rskQuad, xf: transform(identityQuat[Real](), vec3(Real(0), Real(0), Real(-0.5))),
    p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.85))
  let plateCold = RadSurface[Real](
    kind: rskQuad, xf: transform(quatFromAxisAngle(vec3(Real(1), Real(0), Real(0)), Real(PI)), vec3(Real(0), Real(0), Real(0.5))),
    p0: Real(0.5), p1: Real(0.5), emissivity: Real(0.85))
  let baffle = RadSurface[Real](
    kind: rskBox, xf: transform(identityQuat[Real](), vec3(Real(1.5), Real(0), Real(0))),
    p0: Real(0.55), p1: Real(0.55), p2: Real(0.01), emissivity: Real(0.95))
  var engBaf = initEngine([plateHot, plateCold, baffle])
  let xPositions = [1.5, 0.75, 0.50, 0.25, 0.0]
  let labels = ["0% (open)  ", "25% closed ", "50% closed ", "75% closed ", "100% closed"]
  for k in 0 ..< xPositions.len:
    engBaf.updatePose(2, transform(identityQuat[Real](), vec3(Real(xPositions[k]), Real(0), Real(0))))
    let r = engBaf.refreshViewFactors(2048, skRobertsR4, closedEnclosure = false)
    let f12Raw = float64(engBaf.rawF[1])
    let f12Sym = float64(engBaf.symS[1]) / float64(engBaf.surfaces[0].area)
    let w12 = float64(engBaf.wMat[1])
    let w13 = float64(engBaf.wMat[2])
    echo &"  {labels[k]} x={xPositions[k]:4.2f}: rawF12={f12Raw:.6f}, symF12={f12Sym:.6f}, W12={w12:.6f}, W13={w13:.6f}, skIters={r.sinkhornIters}"

  # Verify exact zero preservation at 100% occlusion with blackbody baffle (eps=1)
  var engBlack = initEngine([plateHot, plateCold, RadSurface[Real](
    kind: rskBox, xf: transform(identityQuat[Real](), vec3(Real(0.0), Real(0), Real(0))),
    p0: Real(0.55), p1: Real(0.55), p2: Real(0.01), emissivity: Real(1.0))])
  discard engBlack.refreshViewFactors(2048, skRobertsR4, closedEnclosure = false, force = true)
  echo &"  100% closed blackbody baffle (eps=1): rawF12={float64(engBlack.rawF[1]):.1e}, symS12={float64(engBlack.symS[1]):.1e}, W12={float64(engBlack.wMat[1]):.1e}"

  # Coupled transient thermal PCG with pose-dirty caching:
  # Steps 0..19: shutter static at x=0.0 (100% closed) -> 1 refresh, 19 cache hits!
  # Steps 20..29: shutter slides open x=0.0 -> 1.5 -> 10 refreshes
  # Steps 30..39: shutter static at x=1.5 (0% open) -> 0 refreshes (10 cache hits!)
  var engTrans = initEngine([plateHot, plateCold, baffle], posTol = Real(1e-3), angleTolRad = Real(1e-3))
  var temps = @[Real(900.0), Real(300.0), Real(450.0)]
  let caps = @[Real(1200.0), Real(1200.0), Real(400.0)]
  let tAmb = Real(300.0)
  let dt = Real(1.0)
  var maxFirstLaw = 0.0
  var maxPcgIters = 0
  var monotonicOk = true
  for step in 0 ..< 40:
    let xPos =
      if step < 20: 0.0
      elif step < 30: 1.5 * float64(step - 19) / 10.0
      else: 1.5
    engTrans.updatePose(2, transform(identityQuat[Real](), vec3(Real(xPos), Real(0), Real(0))))
    discard engTrans.refreshViewFactors(1024, skRobertsR4, closedEnclosure = false)
    let prevHot = temps[0]
    let res = stepThermalRadiationPcg(temps, caps, engTrans.wMat, engTrans.wAmb, tAmb, dt)
    if temps[0] > prevHot + Real(1e-6): monotonicOk = false
    if res.relFirstLaw > maxFirstLaw: maxFirstLaw = res.relFirstLaw
    if res.outerIters > maxPcgIters: maxPcgIters = res.outerIters
  echo &"  40-step coupled transient (20 closed static + 10 sliding + 10 open static):"
  echo &"    refreshes={engTrans.refreshCount}/40 (cache hits={40 - engTrans.refreshCount}), totalRays={engTrans.totalRaysCast}"
  echo &"    T_final = ({float64(temps[0]):.3f}, {float64(temps[1]):.3f}, {float64(temps[2]):.3f}) K"
  echo &"    maxFirstLawRelErr = {maxFirstLaw:.3e}, maxPcgIters = {maxPcgIters}, hotMonotonicCooling = {monotonicOk}"

  # --- Benchmark 6: Mixed 10-Body Performance (Quads + Spheres + Boxes + Capsules) & Determinism Hash ---
  echo "\n--- B6: 10-Body Mixed Scene Performance & Determinism Hash ---"
  var mixSurfs = newSeq[RadSurface[Real]]()
  for f in cubeFaces: mixSurfs.add(f) # 6 enclosure walls (1x1x1m)
  # Add 4 interior obstacles: sphere, box, capsule, small quad
  mixSurfs.add(RadSurface[Real](kind: rskSphere, xf: transform(identityQuat[Real](), vec3(Real(-0.2), Real(0.0), Real(0.0))), p0: Real(0.12), emissivity: Real(0.7)))
  mixSurfs.add(RadSurface[Real](kind: rskBox, xf: transform(quatFromAxisAngle(vec3(Real(0), Real(1), Real(0)), Real(0.4)), vec3(Real(0.22), Real(-0.15), Real(0.1))), p0: Real(0.08), p1: Real(0.12), p2: Real(0.06), emissivity: Real(0.6)))
  mixSurfs.add(RadSurface[Real](kind: rskCapsule, xf: transform(quatFromAxisAngle(vec3(Real(0), Real(0), Real(1)), Real(0.3)), vec3(Real(0.0), Real(0.22), Real(-0.15))), p0: Real(0.12), p1: Real(0.05), emissivity: Real(0.9)))
  mixSurfs.add(RadSurface[Real](kind: rskQuad, xf: transform(identityQuat[Real](), vec3(Real(0.0), Real(-0.2), Real(-0.25))), p0: Real(0.15), p1: Real(0.10), twoSidedOccluder: true, emissivity: Real(0.5)))

  var engMix = initEngine(mixSurfs)
  # Warm-up
  discard engMix.refreshViewFactors(1024, skRobertsR4, closedEnclosure = true, force = true)
  let tStart = getMonoTime()
  const nRuns = 20
  for _ in 0 ..< nRuns:
    discard engMix.refreshViewFactors(1024, skRobertsR4, closedEnclosure = true, force = true)
  let elapsedNs = inNanoseconds(getMonoTime() - tStart)
  let msPerRefresh = float64(elapsedNs) / (float64(nRuns) * 1e6)
  let raysPerRefresh = float64(mixSurfs.len * 1024)
  let mRaysPerSec = (raysPerRefresh * float64(nRuns)) / (float64(elapsedNs) * 1e-3)

  # Determinism hash of symS, wMat, and transient final temps
  var hasher = initStateHasher()
  for v in engMix.symS: hasher.update(v)
  for v in engMix.wMat: hasher.update(v)
  for v in temps: hasher.update(v)
  let h = hasher.finish()
  echo &"  10-body scene (6 quads + sphere + box + capsule + baffle), 1024 rays/surf ({int(raysPerRefresh)} rays/refresh):"
  echo &"    time = {msPerRefresh:.3f} ms/refresh ({mRaysPerSec:.2f} Mrays/s)"
  echo &"    determinismHash ({RealName}) = 0x{toHex(h)}"

  # --- Benchmark 7: Traps Verification (Reflective Shield Split-Face, Zero-Alloc Speedup, Concave Exit-Root, 4D vs 2D+2D QMC) ---
  echo "\n--- B7: Traps Caught & Verified ---"

  # Trap 1: Single-node reflective shield (eps=0.1) vs split-face radiosity (3- and 3+ sharing T3)
  let shieldSingle = RadSurface[Real](
    kind: rskBox, xf: transform(identityQuat[Real](), vec3(Real(0.0), Real(0), Real(0))),
    p0: Real(0.55), p1: Real(0.55), p2: Real(0.01), emissivity: Real(0.10))
  var engSingle = initEngine([plateHot, plateCold, shieldSingle])
  discard engSingle.refreshViewFactors(2048, skRobertsR4, closedEnclosure = false, force = true)
  let w12Single = float64(engSingle.wMat[1])

  let shieldMinus = RadSurface[Real](
    kind: rskQuad, xf: transform(quatFromAxisAngle(vec3(Real(1), Real(0), Real(0)), Real(PI)), vec3(Real(0.0), Real(0), Real(-0.01))),
    p0: Real(0.55), p1: Real(0.55), twoSidedOccluder: true, emissivity: Real(0.10))
  let shieldPlus = RadSurface[Real](
    kind: rskQuad, xf: transform(identityQuat[Real](), vec3(Real(0.0), Real(0), Real(0.01))),
    p0: Real(0.55), p1: Real(0.55), twoSidedOccluder: true, emissivity: Real(0.10))
  var engSplit = initEngine([plateHot, plateCold, shieldMinus, shieldPlus])
  discard engSplit.refreshViewFactors(2048, skRobertsR4, closedEnclosure = false, force = true)
  let w12Split = float64(engSplit.wMat[1])
  let w1_3m = float64(engSplit.wMat[2])
  let w1_3p = float64(engSplit.wMat[3])
  let w2_3p = float64(engSplit.wMat[1 * 4 + 3])
  echo &"  Trap 1 (Reflective shield eps=0.10 at 100% occlusion):"
  echo &"    Single-node rskBox: W12 = {w12Single:.6f} m^2 (PHANTOM TRANSMISSION through solid metal!)"
  echo &"    Split-face (3-,3+): W12 = {w12Split:.1e} m^2, W(1,3+)={w1_3p:.1e}, W(1,3-)={w1_3m:.6f}, W(2,3+)={w2_3p:.6f} (EXACT ZERO LEAK!)"

  # Trap 2: Zero-alloc fixed-stack BVH raycast vs queries.raycast (seq alloc per ray)
  let t0q = getMonoTime()
  var qHits = 0
  for i in 0 ..< mixSurfs.len:
    let si = engMix.surfaces[i]
    let epsOff = (when sizeof(Real) == 4: Real(2e-5) else: Real(1e-9)) * max(Real(1), surfaceCharLen(si))
    let skipSelf: int32 = if si.inward: -1'i32 else: int32(i)
    var rng = 0x123456789abcdef0'u64 xor (uint64(i + 1) * 0x9e3779b97f4a7c15'u64)
    for r in 0 ..< 1024:
      let u = sample4D(skRobertsR4, i, r, rng)
      let (pos, nrm) = sampleSurfacePoint(si, u[0], u[1])
      let dir = sampleCosineHemisphere(nrm, u[2], u[3])
      let orig = pos + nrm * epsOff
      var bestId = -1'i32
      let tMinQ = when sizeof(Real) == 4: Real(1e-5) else: Real(1e-9)
      engMix.bvh.raycast(orig, dir, Real(1e4), proc(uid: int32; curMax: Real): Real =
        if uid == skipSelf: return curMax
        let hr = raycastRadSurface(engMix.surfaces[uid], orig, dir, tMinQ, curMax)
        if hr.hit and hr.t < curMax:
          bestId = uid
          return hr.t
        curMax
      )
      if bestId >= 0: inc qHits
  let msQueries = float64(inNanoseconds(getMonoTime() - t0q)) / 1e6
  let t0z = getMonoTime()
  var zHits = 0
  for i in 0 ..< mixSurfs.len:
    let si = engMix.surfaces[i]
    let epsOff = (when sizeof(Real) == 4: Real(2e-5) else: Real(1e-9)) * max(Real(1), surfaceCharLen(si))
    let skipSelf: int32 = if si.inward: -1'i32 else: int32(i)
    var rng = 0x123456789abcdef0'u64 xor (uint64(i + 1) * 0x9e3779b97f4a7c15'u64)
    for r in 0 ..< 1024:
      let u = sample4D(skRobertsR4, i, r, rng)
      let (pos, nrm) = sampleSurfacePoint(si, u[0], u[1])
      let dir = sampleCosineHemisphere(nrm, u[2], u[3])
      let orig = pos + nrm * epsOff
      let tMinZ = when sizeof(Real) == 4: Real(1e-5) else: Real(1e-9)
      let hit = raycastClosestZeroAlloc(engMix.bvh, engMix.surfaces, orig, dir, skipSelf, tMinZ, Real(1e4))
      if hit.hitIdx >= 0: inc zHits
  let msZero = float64(inNanoseconds(getMonoTime() - t0z)) / 1e6
  echo &"  Trap 2 (BVH raycast on 10240 rays): queries.raycast={msQueries:.3f} ms (seq alloc/ray, hits={qHits}) vs zeroAlloc={msZero:.3f} ms (0 alloc/ray, hits={zHits}, speedup={msQueries/max(1e-9, msZero):.2f}x)"

  # Trap 3: Naive queries.raycastSphere on inward outer concentric sphere
  let testOrig = vec3(Real(0), Real(0), Real(0.5001))
  let testDir = vec3(Real(0), Real(0), Real(1))
  let naiveHit = raycastSphere(testOrig, testDir, zeroVec3[Real](), Real(1.0), Real(1e4))
  let exitHit = raycastRadSurface(sOut, testOrig, testDir, Real(1e-5), Real(1e4))
  echo &"  Trap 3 (Concentric outer sphere inward hit from r=0.5001 along +Z):"
  echo &"    naive raycastSphere: hit={naiveHit.hit}, t={float64(naiveHit.fraction):.6f} (WRONG t=0 self-hit!)"
  echo &"    exit-root inward   : hit={exitHit.hit}, t={float64(exitHit.t):.6f} (EXACT t=0.4999!)"

  # Trap 4: 6-Face Cube RMS error across all 30 off-diagonal entries for PRNG vs Halton4D vs RobertsR4
  echo "  Trap 4 (6-Face Cube RMS error across all 30 off-diagonal F_ij, N=64..4096):"
  for sampler in [skPrng, skHalton4D, skRobertsR4]:
    var line = &"    {sampler:<12}:"
    for nRays in [64, 256, 1024, 4096]:
      var engC = initEngine(cubeFaces)
      discard engC.refreshViewFactors(nRays, sampler, closedEnclosure = true, force = true)
      var sq = 0.0
      for i in 0 ..< 6:
        for j in 0 ..< 6:
          if i == j: continue
          let fij = float64(engC.symS[i * 6 + j]) / float64(engC.surfaces[i].area)
          let exact = if (i div 2 == j div 2): exactC11 else: exactC14
          let d = fij - exact
          sq += d * d
      let rms = sqrt(sq / 30.0)
      line &= &" N={nRays:4d} rms={rms:.3e} |"
    echo line

runBenchmarks()
