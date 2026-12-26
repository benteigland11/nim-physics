## Pure-Nim, zero-dependency generic 3D barycentric Akinci deformable surface
## sampling and canonical reaction reduction over `T: SomeFloat`.
##
## Features:
## - Automatic exterior surface triangle extraction from tetrahedral meshes
## - Barycentric surface sample construction (triangle centroid or surface vertex)
## - Configurable inward-normal hydrodynamic inset (e.g. 0.5 * spacing for solids, 0.0 for shells)
## - O(N) spatial-hash Akinci et al. (2012) effective boundary mass `Psi_b` (Wendland C2)
## - Exact shared-vertex generalized inverse mass evaluation & canonical barycentric
##   reaction distribution (exact linear momentum conservation)

import std/[math, algorithm]

type
  FcVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  DeformableSampleKind* = enum
    dskTriCentroid
    dskVertex

  DeformableSurfaceBinding*[T: SomeFloat] = object
    kind*: DeformableSampleKind
    triVerts*: seq[array[3, int32]]
    baryWeights*: seq[array[3, T]]
    restPsi*: seq[T]
    insetDistance*: T

  FcContactReaction*[T: SomeFloat] = object
    sampleIdx*: int32
    impulse*: FcVec3[T]

func fcVec3*[T: SomeFloat](x, y, z: T): FcVec3[T] {.inline.} =
  FcVec3[T](x: x, y: y, z: z)

func zeroFcVec3*[T: SomeFloat](): FcVec3[T] {.inline.} =
  FcVec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: FcVec3[T]): FcVec3[T] {.inline.} =
  FcVec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: FcVec3[T]): FcVec3[T] {.inline.} =
  FcVec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `-`*[T: SomeFloat](a: FcVec3[T]): FcVec3[T] {.inline.} =
  FcVec3[T](x: -a.x, y: -a.y, z: -a.z)

func `*`*[T: SomeFloat](a: FcVec3[T]; s: T): FcVec3[T] {.inline.} =
  FcVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func dot*[T: SomeFloat](a, b: FcVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: FcVec3[T]): FcVec3[T] {.inline.} =
  FcVec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func lengthSq*[T: SomeFloat](a: FcVec3[T]): T {.inline.} =
  dot(a, a)

func length*[T: SomeFloat](a: FcVec3[T]): T {.inline.} =
  sqrt(lengthSq(a))

func evalWendlandC2*[T: SomeFloat](r, h: T): T {.inline.} =
  ## Normalized 3D Wendland C2 kernel W(r, h) with compact support [0, h].
  if r >= h or h <= T(0):
    return T(0)
  let q = r / h
  let u = T(1) - q
  let u2 = u * u
  let c = T(21) / (T(2) * T(PI) * h * h * h)
  c * u2 * u2 * (T(1) + T(4) * q)

func nextPow2Fc(x: int): int {.inline.} =
  var p = 64
  while p < x:
    p = p shl 1
  p

func hashCellFc(ix, iy, iz: int32; mask: uint32): int {.inline.} =
  let h = (uint32(ix) * 73856093'u32) xor
          (uint32(iy) * 19349663'u32) xor
          (uint32(iz) * 83492791'u32)
  int(h and mask)

func computeAkinciPsiWendland*[T: SomeFloat](
  pts: openArray[FcVec3[T]];
  supportRadius: T;
  restDensity: T;
): seq[T] =
  ## O(N) power-of-two spatial hash computation of Akinci et al. (2012)
  ## effective boundary particle mass: Psi_b = restDensity / sum_l W(|x_b - x_l|, h).
  let n = pts.len
  result = newSeq[T](n)
  if n == 0 or supportRadius <= T(0):
    return
  let invH = T(1) / supportRadius
  let h2 = supportRadius * supportRadius
  let tSize = nextPow2Fc(max(256, n * 2))
  let mask = uint32(tSize - 1)
  var cellStarts = newSeq[int32](tSize + 1)
  var cellIdx = newSeq[int32](n)
  var entries = newSeq[int32](n)

  for i in 0 ..< n:
    let hc = hashCellFc(
      int32(floor(pts[i].x * invH)),
      int32(floor(pts[i].y * invH)),
      int32(floor(pts[i].z * invH)),
      mask,
    )
    cellIdx[i] = int32(hc)
    inc cellStarts[hc]

  var sum = 0'i32
  for c in 0 ..< tSize:
    let cnt = cellStarts[c]
    cellStarts[c] = sum
    sum += cnt
  cellStarts[tSize] = sum

  var cursor = cellStarts
  for i in 0 ..< n:
    let hc = int(cellIdx[i])
    entries[cursor[hc]] = int32(i)
    inc cursor[hc]

  for i in 0 ..< n:
    let pi = pts[i]
    let cx = int32(floor(pi.x * invH))
    let cy = int32(floor(pi.y * invH))
    let cz = int32(floor(pi.z * invH))
    var seenBuckets: array[27, int32]
    var nSeen = 0
    var wSum = T(0)
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellFc(cx + dx, cy + dy, cz + dz, mask))
          var dup = false
          for s in 0 ..< nSeen:
            if seenBuckets[s] == hc:
              dup = true
              break
          if dup:
            continue
          seenBuckets[nSeen] = hc
          inc nSeen
          for k in int(cellStarts[hc]) ..< int(cellStarts[hc + 1]):
            let j = int(entries[k])
            let d2 = lengthSq(pi - pts[j])
            if d2 < h2:
              wSum += evalWendlandC2(sqrt(d2), supportRadius)
    if wSum > T(0):
      result[i] = restDensity / wSum

func extractTetBoundaryTris*(tets: openArray[array[4, int32]]): seq[array[3, int32]] =
  ## Extracts exterior boundary surface triangles from a tetrahedral mesh (faces shared
  ## by exactly one tetrahedron).
  let nTets = tets.len
  if nTets == 0:
    return @[]
  type FaceKey = object
    k0, k1, k2: int32
    tri: array[3, int32]
  var faces = newSeqOfCap[FaceKey](nTets * 4)
  const localFaces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]]
  for ti in 0 ..< nTets:
    let v = tets[ti]
    for lf in localFaces:
      let a = v[lf[0]]
      let b = v[lf[1]]
      let c = v[lf[2]]
      var s0 = a; var s1 = b; var s2 = c
      if s0 > s1: swap(s0, s1)
      if s1 > s2: swap(s1, s2)
      if s0 > s1: swap(s0, s1)
      faces.add(FaceKey(k0: s0, k1: s1, k2: s2, tri: [a, b, c]))
  faces.sort(proc(x, y: FaceKey): int =
    if x.k0 != y.k0: return cmp(x.k0, y.k0)
    if x.k1 != y.k1: return cmp(x.k1, y.k1)
    cmp(x.k2, y.k2)
  )
  result = @[]
  var i = 0
  while i < faces.len:
    var j = i + 1
    while j < faces.len and
          faces[j].k0 == faces[i].k0 and
          faces[j].k1 == faces[i].k1 and
          faces[j].k2 == faces[i].k2:
      inc j
    if j - i == 1:
      result.add(faces[i].tri)
    i = j

func computeCentroid[T: SomeFloat](verts: openArray[FcVec3[T]]): FcVec3[T] {.inline.} =
  if verts.len == 0:
    return zeroFcVec3[T]()
  var acc = zeroFcVec3[T]()
  for p in verts:
    acc = acc + p
  acc * (T(1) / T(verts.len))

func triInsetOffset[T: SomeFloat](p0, p1, p2, centroid: FcVec3[T]; inset: T): FcVec3[T] {.inline.} =
  if inset <= T(0):
    return zeroFcVec3[T]()
  let nRaw = cross(p1 - p0, p2 - p0)
  let nLen = length(nRaw)
  let epsN = when T is float32: T(1e-7) else: T(1e-12)
  if nLen <= epsN:
    return zeroFcVec3[T]()
  var nUnit = nRaw * (T(1) / nLen)
  let mid = (p0 + p1 + p2) * (T(1) / T(3))
  if dot(nUnit, mid - centroid) < T(0):
    nUnit = -nUnit
  -nUnit * inset

func buildDeformableSurfaceBinding*[T: SomeFloat](
  verts: openArray[FcVec3[T]];
  surfaceTris: openArray[array[3, int32]];
  supportRadius: T;
  restDensity: T;
  kind: DeformableSampleKind = dskTriCentroid;
  insetDistance: T = T(0);
): DeformableSurfaceBinding[T] =
  ## Builds a barycentric Akinci surface binding from vertex positions and surface triangles.
  result.kind = kind
  result.insetDistance = max(T(0), insetDistance)
  let centroid = computeCentroid(verts)
  var restPts: seq[FcVec3[T]] = @[]

  case kind
  of dskTriCentroid:
    let third = T(1) / T(3)
    result.triVerts.setLen(surfaceTris.len)
    result.baryWeights.setLen(surfaceTris.len)
    restPts.setLen(surfaceTris.len)
    for t in 0 ..< surfaceTris.len:
      let tr = surfaceTris[t]
      result.triVerts[t] = tr
      result.baryWeights[t] = [third, third, third]
      let p0 = verts[tr[0]]
      let p1 = verts[tr[1]]
      let p2 = verts[tr[2]]
      restPts[t] = (p0 + p1 + p2) * third + triInsetOffset(p0, p1, p2, centroid, result.insetDistance)
  of dskVertex:
    var seen = newSeq[bool](verts.len)
    var sVerts: seq[int32] = @[]
    for tr in surfaceTris:
      for k in 0 ..< 3:
        let vi = int(tr[k])
        if vi >= 0 and vi < seen.len and not seen[vi]:
          seen[vi] = true
          sVerts.add(tr[k])
    result.triVerts.setLen(sVerts.len)
    result.baryWeights.setLen(sVerts.len)
    restPts.setLen(sVerts.len)
    for i in 0 ..< sVerts.len:
      let vi = sVerts[i]
      result.triVerts[i] = [vi, vi, vi]
      result.baryWeights[i] = [T(1), T(0), T(0)]
      var p = verts[vi]
      if result.insetDistance > T(0):
        let d = p - centroid
        let dl = length(d)
        if dl > result.insetDistance:
          p = p - d * (result.insetDistance / dl)
      restPts[i] = p

  result.restPsi = computeAkinciPsiWendland(restPts, supportRadius, restDensity)

func updateDeformableSamplePositions*[T: SomeFloat](
  binding: DeformableSurfaceBinding[T];
  verts: openArray[FcVec3[T]];
  outPositions: var seq[FcVec3[T]];
) =
  ## Recomputes world-space boundary sample positions from current deformed vertex positions.
  ## Zero steady-state allocations when `outPositions` is pre-sized.
  let n = binding.triVerts.len
  if outPositions.len != n:
    outPositions.setLen(n)
  let inset = binding.insetDistance
  let centroid = if inset > T(0): computeCentroid(verts) else: zeroFcVec3[T]()
  for i in 0 ..< n:
    let tr = binding.triVerts[i]
    let bw = binding.baryWeights[i]
    let p0 = verts[tr[0]]
    let p1 = verts[tr[1]]
    let p2 = verts[tr[2]]
    var pos = p0 * bw[0] + p1 * bw[1] + p2 * bw[2]
    if inset > T(0):
      if binding.kind == dskTriCentroid:
        pos = pos + triInsetOffset(p0, p1, p2, centroid, inset)
      else:
        let d = pos - centroid
        let dl = length(d)
        if dl > inset:
          pos = pos - d * (inset / dl)
    outPositions[i] = pos

func computeSharedVertexInvMass*[T: SomeFloat](
  binding: DeformableSurfaceBinding[T];
  invMass: openArray[T];
  sampleIndices: openArray[int32];
  sampleGrads: openArray[FcVec3[T]];
  maxStackVerts: static[int] = 32;
): T =
  ## Evaluates exact shared-vertex generalized inverse mass:
  ##   S = sum_{unique vertex v} invMass[v] * || sum_{s touching v} (-w_{s,v} * g_s) ||^2
  ## using a stack buffer for up to `maxStackVerts` unique vertices (zero heap allocations).
  var tVert: array[maxStackVerts, int32]
  var tGrad: array[maxStackVerts, FcVec3[T]]
  var nTouched = 0
  var sumG = T(0)
  let count = min(sampleIndices.len, sampleGrads.len)
  for k in 0 ..< count:
    let si = int(sampleIndices[k])
    let g = sampleGrads[k]
    let tr = binding.triVerts[si]
    let bw = binding.baryWeights[si]
    for m in 0 ..< 3:
      let wv = bw[m]
      if wv <= T(0): continue
      let vi = tr[m]
      let im = invMass[vi]
      if im <= T(0): continue
      let gv = g * (-wv)
      var found = -1
      for t in 0 ..< nTouched:
        if tVert[t] == vi:
          found = t
          break
      if found >= 0:
        tGrad[found] = tGrad[found] + gv
      elif nTouched < maxStackVerts:
        tVert[nTouched] = vi
        tGrad[nTouched] = gv
        inc nTouched
      else:
        sumG += im * lengthSq(gv)
  for t in 0 ..< nTouched:
    sumG += invMass[tVert[t]] * lengthSq(tGrad[t])
  sumG

func applyCanonicalBarycentricReactions*[T: SomeFloat](
  binding: DeformableSurfaceBinding[T];
  invMass: openArray[T];
  reactions: openArray[FcContactReaction[T]];
  vertexPos: var openArray[FcVec3[T]];
) =
  ## Applies a canonical sequence of positional impulses at barycentric surface samples
  ## directly to vertex positions, conserving total linear momentum exactly.
  for r in reactions:
    let si = int(r.sampleIdx)
    let tr = binding.triVerts[si]
    let bw = binding.baryWeights[si]
    for m in 0 ..< 3:
      let wv = bw[m]
      if wv > T(0):
        let vi = tr[m]
        let im = invMass[vi]
        if im > T(0):
          vertexPos[vi] = vertexPos[vi] + r.impulse * (wv * im)

func evalCohesionC*[T: SomeFloat](r, h: T): T {.inline.} =
  ## Akinci, Akinci & Teschner (2013) Eq. (1) 3D spline cohesion kernel `C(r, h)`.
  ## Returns 0 for `r <= 0` or `r >= h`.
  if r >= h or r <= T(0):
    return T(0)
  let h3 = h * h * h
  let h6 = h3 * h3
  let h9 = h6 * h3
  let norm = T(32) / (T(PI) * h9)
  let d = h - r
  let d3r3 = (d * d * d) * (r * r * r)
  if T(2) * r > h:
    norm * d3r3
  else:
    norm * (T(2) * d3r3 - h6 / T(64))

func evalAdhesionA*[T: SomeFloat](r, h: T): T {.inline.} =
  ## Akinci, Akinci & Teschner (2013) Eq. (7) 3D fluid-solid adhesion kernel `A(r, h)`.
  ## Non-zero on `(h/2, h)`; returns 0 otherwise.
  if r >= h or T(2) * r <= h:
    return T(0)
  let inner = -(T(4) * r * r) / h + T(6) * r - T(2) * h
  if inner <= T(0):
    return T(0)
  let h325 = pow(h, T(3.25))
  (T(0.007) / h325) * pow(inner, T(0.25))

func computeBoundaryViscosityImpulse*[T: SomeFloat](
  xib, vib: FcVec3[T];
  gradW: FcVec3[T];
  h, dt, nuB, fluidMass, psiB, rhoFluid, rho0, wPair: T;
  neighborCount: int = 1;
): FcVec3[T] {.inline.} =
  ## Central Monaghan-Cleary / Akinci (2012) fluid-solid boundary viscosity impulse on the fluid particle.
  ## Collinear with `xib` (via `gradW`), so applying `+J` to fluid at `x_i` and `-J` to solid at `x_b`
  ## conserves both linear and angular momentum identically. Clamped for unconditional passivity.
  let r2 = dot(xib, xib)
  if nuB <= T(0) or r2 <= T(1e-24) or r2 >= h * h:
    return zeroFcVec3[T]()
  let r = sqrt(r2)
  let eps2 = T(0.01) * h * h
  let vDotX = dot(vib, xib)
  let coeff = dt * nuB * fluidMass * psiB * (T(2) * h / (rhoFluid + rho0)) / (r2 + eps2)
  var jVisc = gradW * (coeff * vDotX)
  if wPair > T(0):
    let invR = T(1) / r
    let eHat = xib * invR
    let maxJ = abs(dot(vib, eHat)) / (wPair * T(max(1, neighborCount)))
    let jLen = length(jVisc)
    if jLen > maxJ and jLen > T(1e-24):
      jVisc = jVisc * (maxJ / jLen)
  jVisc

# =============================================================================
# v1.2.0: Persistent Soft-Articulation Warm-Starting & Unified Multiphase XSPH
# =============================================================================

type
  SaWarmEntry*[T: SomeFloat] = object
    key*: uint64          ## Canonical (aIdx<<48)|(lIdx<<36)|(sIdx<<24)|(vIdx&0xFFFFFF)
    normal*: FcVec3[T]
    jn*, jt1*, jt2*: T

func packSaWarmKey*(aIdx, lIdx, sIdx, vIdx: int): uint64 {.inline.} =
  ## Canonical 64-bit lexicographical contact key for O(C_prev + C_curr) sorted merge.
  (uint64(aIdx and 0xFFFF) shl 48) or
  (uint64(lIdx and 0xFFF) shl 36) or
  (uint64(sIdx and 0xFFF) shl 24) or
  uint64(vIdx and 0xFFFFFF)

func duffOnbFc*[T: SomeFloat](n: FcVec3[T]): tuple[t1, t2: FcVec3[T]] {.inline.} =
  ## Duff et al. (2017) branchless orthonormal basis for unit normal `n`.
  let s = if n.z >= T(0): T(1) else: T(-1)
  let a = T(-1) / (s + n.z)
  let b = n.x * n.y * a
  let t1 = fcVec3(T(1) + s * n.x * n.x * a, s * b, -s * n.x)
  let t2 = fcVec3(b, s + n.y * n.y * a, -n.y)
  (t1, t2)

func computeHertzCappedBiasRate*[T: SomeFloat](
  baumgarte, subDt, maxBiasRate: T
): T {.inline.} =
  ## Computes Hertz-capped Baumgarte bias rate: `min(baumgarte / subDt, maxBiasRate)`.
  if baumgarte <= T(0) or subDt <= T(0):
    return T(0)
  let rawRate = baumgarte / subDt
  if maxBiasRate > T(0): min(rawRate, maxBiasRate) else: rawRate

func computeWarmDtRatio*[T: SomeFloat](
  subDt, prevSubDt: T; useDtRatio: bool = true
): T {.inline.} =
  ## Clamped CFL substep ratio `clamp(subDt / prevSubDt, 0.25, 2.0)` for impulse scaling.
  if useDtRatio and prevSubDt > T(1e-9) and subDt > T(0):
    clamp(subDt / prevSubDt, T(0.25), T(2.0))
  else:
    T(1)

func mergeSaWarmEntry*[T: SomeFloat](
  prev: openArray[SaWarmEntry[T]];
  cursor: var int;
  key: uint64;
  currNormal: FcVec3[T];
  fric, effWsScale: T;
  isBounce: bool;
): tuple[matched: bool; jn, jt1, jt2: T] {.inline.} =
  ## Advances `cursor` monotonically through sorted `prev` in O(1) amortized time,
  ## applies Duff (2017) ONB tangent reprojection + Coulomb disk clamping, and
  ## skips warm-starting on elastic bounces (`isBounce == true`).
  let n = prev.len
  while cursor < n and prev[cursor].key < key:
    inc cursor
  if cursor < n and prev[cursor].key == key:
    let e = prev[cursor]
    if (not isBounce) and dot(e.normal, currNormal) > T(0.5):
      let jn = max(T(0), e.jn * effWsScale)
      let (pt1, pt2) = duffOnbFc(e.normal)
      let jtWorld = pt1 * (e.jt1 * effWsScale) + pt2 * (e.jt2 * effWsScale)
      let (ct1, ct2) = duffOnbFc(currNormal)
      var jt1 = dot(jtWorld, ct1)
      var jt2 = dot(jtWorld, ct2)
      let maxJt = fric * jn
      let jtLen = sqrt(jt1 * jt1 + jt2 * jt2)
      if jtLen > maxJt and jtLen > T(1e-24):
        let sc = maxJt / jtLen
        jt1 *= sc
        jt2 *= sc
      return (true, jn, jt1, jt2)
  (false, T(0), T(0), T(0))

func computeUnifiedMpXsphCohesionDv*[T: SomeFloat](
  xij, vji: FcVec3[T];
  mi, mj, ci, cj, phiI, phiJ, vol0, wVal, gammaIJ, h, subDt: T;
): FcVec3[T] {.inline.} =
  ## Pairwise Cleary harmonic-mean multiphase XSPH + symmetric Akinci (2013) cohesion
  ## velocity increment on particle i due to neighbor j. Conserves linear momentum
  ## `m_i * dv_i + m_j * dv_j = 0` across arbitrary density ratios.
  var dv = zeroFcVec3[T]()
  if ci > T(0) and cj > T(0) and (mi + mj) > T(1e-24) and (phiI + phiJ) > T(1e-24):
    let cIJ = (T(2) * ci * cj) / (ci + cj)
    let s = cIJ * (T(2) * mj / (mi + mj)) * (T(2) * vol0 / (phiI + phiJ)) * wVal
    dv = dv + vji * s
  if gammaIJ != T(0):
    let r2 = dot(xij, xij)
    let normEps = when T is float32: T(1e-6) else: T(1e-12)
    if r2 > normEps * normEps and r2 < h * h:
      let r = sqrt(r2)
      let cVal = evalCohesionC(r, h)
      if cVal != T(0):
        let sc = -gammaIJ * mj * cVal * subDt / r
        dv = dv + xij * sc
  dv


# ============================================================================
# Slice 20: Dense SPD Cholesky, 6x6 Block Cholesky & Coupled Thermal / Granular
# ============================================================================

proc factorDenseCholeskyFc*[T: SomeFloat](
  a: openArray[T]; n: int; lOut: var seq[T]
): bool =
  ## In-place dense lower-triangular Cholesky factorization L * L^T = A (row-major n x n)
  ## for SPD matrices such as articulated CRBA effective mass matrices M_eff.
  if lOut.len < n * n:
    lOut.setLen(n * n)
  for idx in 0 ..< n * n:
    lOut[idx] = T(0)
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = a[i * n + j]
      for k in 0 ..< j:
        s -= lOut[i * n + k] * lOut[j * n + k]
      if i == j:
        if s <= T(1e-24):
          return false
        lOut[i * n + j] = sqrt(s)
      else:
        lOut[i * n + j] = s / lOut[j * n + j]
  true

proc solveDenseCholeskyFc*[T: SomeFloat](
  l: openArray[T]; n: int; rhs: openArray[T]; xOut: var seq[T]
) =
  ## Solves (L * L^T) * x = rhs via forward + backward substitution.
  if xOut.len < n:
    xOut.setLen(n)
  for i in 0 ..< n:
    var s = rhs[i]
    for k in 0 ..< i:
      s -= l[i * n + k] * xOut[k]
    xOut[i] = s / l[i * n + i]
  for i in countdown(n - 1, 0):
    var s = xOut[i]
    for k in i + 1 ..< n:
      s -= l[k * n + i] * xOut[k]
    xOut[i] = s / l[i * n + i]

func clearyPairThermalCoeffFc*[T: SomeFloat](
  mI, mJ, rhoI, rhoJ, kI, kJ, rDotGradW, r2, h: T
): T {.inline.} =
  ## Symmetric Cleary-Monaghan (1999) pairwise thermal conductance coefficient
  ## G_ij >= 0 (W/K) for implicit Delta-T PCG heat transfer between fluid and solid nodes.
  let s = kI + kJ
  if s <= T(0) or kI <= T(0) or kJ <= T(0) or rhoI <= T(0) or rhoJ <= T(0):
    return T(0)
  let kHarm = T(4) * kI * kJ / s
  let denom = r2 + T(0.01) * h * h
  let g = (mI * mJ) / (rhoI * rhoJ) * kHarm * (-rDotGradW) / denom
  if g > T(0): g else: T(0)

func evalDynamicBoundaryGranularPairFc*[T: SomeFloat](
  dx, dy, dz: T;
  relDx, relDy, relDz: T;
  wFluid, wSolid, dGrain, muStatic, muKinetic: T;
): tuple[hasContact: bool; dpFx, dpFy, dpFz, dpSx, dpSy, dpSz: T] {.inline.} =
  ## Momentum-conserving Macklin (2014) Eq. (23)-(24) pairwise hard-sphere contact +
  ## static/kinetic Coulomb tangential friction between a fluid grain and a dynamic
  ## solid boundary particle. Satisfies dp_F / wFluid + dp_S / wSolid = 0.
  let d2 = dGrain * dGrain
  let r2 = dx * dx + dy * dy + dz * dz
  if r2 <= T(1e-20) or r2 >= d2:
    return (false, T(0), T(0), T(0), T(0), T(0), T(0))
  let wSum = wFluid + wSolid
  if wSum <= T(1e-24):
    return (false, T(0), T(0), T(0), T(0), T(0), T(0))
  let dist = sqrt(r2)
  let invDist = T(1) / dist
  let nx = dx * invDist; let ny = dy * invDist; let nz = dz * invDist
  let pen = dGrain - dist
  let dpn = pen / wSum
  let fracF = wFluid / wSum
  let fracS = wSolid / wSum
  var dpFx = nx * (wFluid * dpn); var dpFy = ny * (wFluid * dpn); var dpFz = nz * (wFluid * dpn)
  var dpSx = -nx * (wSolid * dpn); var dpSy = -ny * (wSolid * dpn); var dpSz = -nz * (wSolid * dpn)
  let rn = relDx * nx + relDy * ny + relDz * nz
  let tx = relDx - rn * nx; let ty = relDy - rn * ny; let tz = relDz - rn * nz
  let tLen = sqrt(tx * tx + ty * ty + tz * tz)
  if tLen > T(1e-12) and muStatic > T(0):
    if tLen < muStatic * pen:
      dpFx -= tx * fracF; dpFy -= ty * fracF; dpFz -= tz * fracF
      dpSx += tx * fracS; dpSy += ty * fracS; dpSz += tz * fracS
    else:
      let sc = min(muKinetic * pen / tLen, T(1))
      dpFx -= tx * (sc * fracF); dpFy -= ty * (sc * fracF); dpFz -= tz * (sc * fracF)
      dpSx += tx * (sc * fracS); dpSy += ty * (sc * fracS); dpSz += tz * (sc * fracS)
  (true, dpFx, dpFy, dpFz, dpSx, dpSy, dpSz)

# ============================================================================
# Dynamic-Boundary Unity Gradient Masking & CSS Marangoni Reaction (v1.4.0)
# ============================================================================

type
  FcSymMat3*[T: SomeFloat] = object
    xx*, xy*, xz*, yy*, yz*, zz*: T

func mulFcSymMat3Vec3*[T: SomeFloat](m: FcSymMat3[T]; v: FcVec3[T]): FcVec3[T] {.inline.} =
  fcVec3(
    m.xx * v.x + m.xy * v.y + m.xz * v.z,
    m.xy * v.x + m.yy * v.y + m.yz * v.z,
    m.xz * v.x + m.yz * v.y + m.zz * v.z,
  )

func evalDynamicBoundaryGrad1Mask*[T: SomeFloat](
  fluidPos: FcVec3[T];
  dbPos: openArray[FcVec3[T]];
  dbPsi: openArray[T];
  rho0Ref, h: T;
): FcVec3[T] {.inline.} =
  ## Accumulates geometric dynamic-boundary contribution sum_b (psi_b / rho0Ref) * gradW_ib
  ## using Wendland C2 so solid-adjacent fluid particles have masked surface delta_i -> 0.
  let invRho0 = T(1) / max(rho0Ref, T(1e-30))
  let h2 = h * h
  let invH = T(1) / h
  let cGradW = T(-210.0) / (T(16.0) * T(PI) * h * h * h * h * h)
  var acc = zeroFcVec3[T]()
  for b in 0 ..< dbPos.len:
    let d = fluidPos - dbPos[b]
    let r2 = dot(d, d)
    if r2 < h2 and r2 > T(1e-24):
      let omq = T(1) - sqrt(r2) * invH
      let gs = cGradW * (omq * omq * omq) * (dbPsi[b] * invRho0)
      acc = acc + d * gs
  acc

func evalCoupledMarangoniPairImpulse*[T: SomeFloat](
  piI: FcSymMat3[T];
  gradWib: FcVec3[T];
  massFluid, rhoFluid, psiSolid, dt: T;
): tuple[impFluid, impSolid: FcVec3[T]] {.inline.} =
  ## Evaluates exact equal-and-opposite fluid-solid CSS Marangoni pair impulse
  ## (impFluid + impSolid == 0 identically) for canonical ascending-i reduction.
  let invRho2 = T(1) / max(rhoFluid * rhoFluid, T(1e-30))
  let p = mulFcSymMat3Vec3(piI, gradWib)
  let impF = p * (massFluid * psiSolid * invRho2 * dt)
  (impF, -impF)

# ============================================================================
# Volume-Weighted CSS Wall Impulse, Monolithic Darcy Diagonal & Two-Way Porous
# Rigid Drag (GS + Per-Body Count-Scaled Jacobi) (v1.5.0)
# ============================================================================

func evalCoupledMarangoniVolumeImpulse*[T: SomeFloat](
  piI: FcSymMat3[T];
  gradWib: FcVec3[T];
  volFluid, psiSolid, rho0Ref, dt: T;
): tuple[impFluid, impSolid: FcVec3[T]] {.inline.} =
  ## Density-ratio-invariant volume-weighted fluid-solid CSS pair impulse
  ## J_F = V_i * (psi_b / rho0Ref) * Pi_i * gradW_ib * dt, J_S = -J_F.
  let vb = psiSolid / max(rho0Ref, T(1e-30))
  let p = mulFcSymMat3Vec3(piI, gradWib)
  let impF = p * (volFluid * vb * dt)
  (impF, -impF)

func addMonolithicDarcyDiagonal*[T: SomeFloat](
  diagBlock: var FcSymMat3[T]; massFluid, dt, alphaD: T
) {.inline.} =
  ## Adds isotropic monolithic Darcy diagonal +m_i * dt * alpha_D to a 3x3 fluid SPD block.
  if alphaD > T(0) and dt > T(0) and massFluid > T(0):
    let d = massFluid * dt * alphaD
    diagBlock.xx += d
    diagBlock.yy += d
    diagBlock.zz += d

func evalPorousRigidDarcyImpulse*[T: SomeFloat](
  vFluid, vBodyPoint, rArm: FcVec3[T];
  massFluid, invMassBody, invInertiaIso: T;
  dt, alphaD, betaF: T;
  perBodyCount: int32 = 1'i32;
): tuple[impFluid, impSolid, angImpSolid: FcVec3[T]] {.inline.} =
  ## Exact Citardauq two-way porous Darcy-Forchheimer impulse between fluid particle i
  ## and a dynamic porous rigid body B (perBodyCount = 1 for GS, N_B for count-scaled Jacobi).
  ## Satisfies impFluid + impSolid == 0 and monotonic kinetic energy dissipation.
  let u0 = vFluid - vBodyPoint
  let s0 = length(u0)
  if s0 <= T(1e-20) or dt <= T(0) or (alphaD <= T(0) and betaF <= T(0)) or massFluid <= T(0):
    return (zeroFcVec3[T](), zeroFcVec3[T](), zeroFcVec3[T]())
  let uh = u0 * (T(1) / s0)
  let rxu = cross(rArm, uh)
  let wB = invMassBody + invInertiaIso * dot(rxu, rxu)
  let invMf = T(1) / massFluid
  let scaleN = T(max(1'i32, perBodyCount))
  let wEff = invMf + scaleN * wB
  let sw = massFluid * wEff
  let a = T(1) + dt * max(T(0), alphaD) * sw
  let b = dt * max(T(0), betaF) * sw
  let s1 = if b <= T(0): s0 / a else: (T(2) * s0) / (a + sqrt(a * a + T(4) * b * s0))
  let impF = uh * ((s1 - s0) / wEff)
  let impS = -impF
  (impF, impS, cross(rArm, impS))

# ============================================================================
# v1.6.0: Coupled TL-CSS Wall Reaction, Heterogeneous Static Thermal Walls,
#         and Two-Way Porous SoftBody & Articulation Darcy-Forchheimer Drag
# ============================================================================

func evalCoupledTripleLineWallReaction*[T: SomeFloat](
  fTlFluid, xFluid, xBodyCom: FcVec3[T];
  vb, wIb, wSum, dt: T;
): tuple[impSolid, angImpSolid: FcVec3[T]] {.inline.} =
  ## Equal-and-opposite dynamic wall reaction impulse for TL-CSS wetting with lever arm at xFluid
  ## so both linear and angular momentum conserve to machine precision.
  if wSum <= T(0) or dt <= T(0) or vb <= T(0) or wIb <= T(0):
    return (zeroFcVec3[T](), zeroFcVec3[T]())
  let wFrac = (vb * wIb) / wSum
  let impS = fTlFluid * (-dt * wFrac)
  (impS, cross(xFluid - xBodyCom, impS))

func evalPorousSoftDarcyImpulse*[T: SomeFloat](
  vFluid: FcVec3[T];
  vVerts: array[3, FcVec3[T]];
  bary: array[3, T];
  invMassVerts: array[3, T];
  vertCounts: array[3, int32];
  massFluid, dt, alphaD, betaF: T;
  useJacobi: bool = false;
): tuple[impFluid: FcVec3[T], vertImp: array[3, FcVec3[T]]] {.inline.} =
  ## Two-way porous Darcy-Forchheimer impulse between fluid particle i and a soft-body triangle.
  ## Respects pinned vertices (invMassVerts[k] == 0) and supports GS (useJacobi = false) and
  ## per-vertex-N_v Jacobi (useJacobi = true) with strict kinetic energy dissipation.
  var zArr = [zeroFcVec3[T](), zeroFcVec3[T](), zeroFcVec3[T]()]
  if dt <= T(0) or (alphaD <= T(0) and betaF <= T(0)) or massFluid <= T(0):
    return (zeroFcVec3[T](), zArr)
  var vB = zeroFcVec3[T]()
  var wSoft = T(0)
  for k in 0 ..< 3:
    vB = vB + vVerts[k] * bary[k]
    if invMassVerts[k] > T(0) and bary[k] > T(0):
      let nv = if useJacobi: T(max(1'i32, vertCounts[k])) else: T(1)
      wSoft += nv * invMassVerts[k] * bary[k] * bary[k]
  let u0 = vFluid - vB
  let s0 = length(u0)
  if s0 <= T(1e-20):
    return (zeroFcVec3[T](), zArr)
  let invMf = T(1) / massFluid
  let wEff = invMf + wSoft
  let sw = massFluid * wEff
  let a = T(1) + dt * max(T(0), alphaD) * sw
  let b = dt * max(T(0), betaF) * sw
  let s1 = if b <= T(0): s0 / a else: (T(2) * s0) / (a + sqrt(a * a + T(4) * b * s0))
  let impF = u0 * ((s1 - s0) / (s0 * wEff))
  let impS = -impF
  for k in 0 ..< 3:
    if invMassVerts[k] > T(0) and bary[k] > T(0):
      zArr[k] = impS * bary[k]
  (impF, zArr)

func evalPorousArtLinkDarcyImpulse*[T: SomeFloat](
  vFluid, vLinkPoint: FcVec3[T];
  massFluid, kArtScalar, dt, alphaD, betaF: T;
  perArtCount: int32 = 1'i32;
): tuple[impFluid, impSolid: FcVec3[T]] {.inline.} =
  ## Exact Citardauq two-way porous Darcy-Forchheimer impulse between fluid particle i and
  ## an articulation link with directional ABA inverse inertia kArtScalar = w_e^T K_ll w_e.
  let u0 = vFluid - vLinkPoint
  let s0 = length(u0)
  if s0 <= T(1e-20) or dt <= T(0) or (alphaD <= T(0) and betaF <= T(0)) or massFluid <= T(0):
    return (zeroFcVec3[T](), zeroFcVec3[T]())
  let invMf = T(1) / massFluid
  let scaleN = T(max(1'i32, perArtCount))
  let wEff = invMf + scaleN * max(T(0), kArtScalar)
  let sw = massFluid * wEff
  let a = T(1) + dt * max(T(0), alphaD) * sw
  let b = dt * max(T(0), betaF) * sw
  let s1 = if b <= T(0): s0 / a else: (T(2) * s0) / (a + sqrt(a * a + T(4) * b * s0))
  let impF = u0 * ((s1 - s0) / (s0 * wEff))
  (impF, -impF)

# ==============================================================================
# v1.7.0: Solid-Solid Thermal Contact Conduction, Pair Aggregation &
#         Monolithic Implicit Backward-Euler Solid Thermal Step
# ==============================================================================

type
  FcThermalContactKind* = enum
    fcTccNone
    fcTccConstant
    fcTccCmyPlastic
    fcTccHertzElastic

  FcThermalContactModel*[T: SomeFloat] = object
    kind*: FcThermalContactKind
    constantConductance*: T
    roughnessRms*: T
    asperitySlope*: T
    microhardness*: T
    apparentArea*: T
    effectiveRadius*: T
    effectiveModulus*: T

  FcFrictionHeatPartitionKind* = enum
    fcFhpNone
    fcFhpEqual
    fcFhpConductivity
    fcFhpCharron
    fcFhpBlokPeclet

  FcFrictionHeatModel*[T: SomeFloat] = object
    kind*: FcFrictionHeatPartitionKind
    efficiency*: T
    contactRadius*: T

  FcSolidThermalNode*[T: SomeFloat] = object
    temperature*: T
    heatCapacity*: T       ## C = m * c_p (J/K); <= 0 => isothermal reservoir
    conductivity*: T       ## k (W/(m*K))
    thermalEffusivity*: T  ## e = sqrt(k * rho * c_p) (J/(m^2*K*sqrt(s)))
    heatSourceW*: T        ## Internal volumetric heat source Q_s (W)

  FcSolidThermalEdge*[T: SomeFloat] = object
    nodeA*, nodeB*: int32
    normalForceN*: T
    conductance*: T
    frictionEnergyJ*: T
    sweepSpeedA*: T
    sweepSpeedB*: T

func evalFcSolidContactConductance*[T: SomeFloat](
  m: FcThermalContactModel[T]; kA, kB, normalForceN: T
): T {.inline.} =
  if m.kind == fcTccNone or normalForceN <= T(0):
    return T(0)
  if m.kind == fcTccConstant:
    return max(T(0), m.constantConductance)
  if kA <= T(0) or kB <= T(0):
    return T(0)
  let ks = (T(2) * kA * kB) / (kA + kB)
  case m.kind
  of fcTccCmyPlastic:
    if m.roughnessRms <= T(0) or m.asperitySlope <= T(0) or m.microhardness <= T(0) or m.apparentArea <= T(0):
      return T(0)
    let ratio = normalForceN / (m.apparentArea * m.microhardness)
    if ratio <= T(0): return T(0)
    T(1.25) * ks * (m.asperitySlope / m.roughnessRms) * m.apparentArea * pow(ratio, T(0.95))
  of fcTccHertzElastic:
    if m.effectiveRadius <= T(0) or m.effectiveModulus <= T(0):
      return T(0)
    let aH = cbrt((T(0.75) * normalForceN * m.effectiveRadius) / m.effectiveModulus)
    T(2) * ks * aH
  else:
    T(0)

proc aggregateSolidThermalEdges*[T: SomeFloat](
  rawEdges: openArray[tuple[a, b: int32, normalForceN: T]];
  nodes: openArray[FcSolidThermalNode[T]];
  model: FcThermalContactModel[T];
  outEdges: var seq[FcSolidThermalEdge[T]];
) =
  ## Canonical pair-aggregated solid-solid thermal contact edges (manifold-point-count invariant).
  outEdges.setLen(0)
  for e in rawEdges:
    if e.a == e.b or e.normalForceN <= T(0): continue
    let lo = min(e.a, e.b); let hi = max(e.a, e.b)
    var found = -1
    for idx in 0 ..< outEdges.len:
      if outEdges[idx].nodeA == lo and outEdges[idx].nodeB == hi:
        found = idx; break
    if found >= 0:
      outEdges[found].normalForceN += e.normalForceN
    else:
      outEdges.add(FcSolidThermalEdge[T](nodeA: lo, nodeB: hi, normalForceN: e.normalForceN, conductance: T(0)))
  # Canonical ascending (nodeA, nodeB) insertion sort
  for i in 1 ..< outEdges.len:
    let cur = outEdges[i]
    var j = i - 1
    while j >= 0 and (outEdges[j].nodeA > cur.nodeA or (outEdges[j].nodeA == cur.nodeA and outEdges[j].nodeB > cur.nodeB)):
      outEdges[j + 1] = outEdges[j]
      dec j
    outEdges[j + 1] = cur
  for i in 0 ..< outEdges.len:
    let a = outEdges[i].nodeA; let b = outEdges[i].nodeB
    outEdges[i].conductance = evalFcSolidContactConductance(
      model, nodes[a].conductivity, nodes[b].conductivity, outEdges[i].normalForceN)

proc stepImplicitSolidThermalNetwork*[T: SomeFloat](
  nodes: var seq[FcSolidThermalNode[T]];
  edges: openArray[FcSolidThermalEdge[T]];
  dt: T;
  maxIters: int = 128;
  tol: T = T(0);
) =
  ## Monolithic SPD implicit backward-Euler PCG solver for finite-capacity + isothermal solid
  ## thermal nodes with internal heat sources Q_s and pair-aggregated contact conductances.
  let n = nodes.len
  if n == 0 or dt <= T(0): return
  var diag = newSeq[T](n)
  var rhs = newSeq[T](n)
  var x = newSeq[T](n)
  for i in 0 ..< n:
    x[i] = nodes[i].temperature
    if nodes[i].heatCapacity > T(0):
      diag[i] = nodes[i].heatCapacity
      rhs[i] = nodes[i].heatCapacity * nodes[i].temperature + dt * nodes[i].heatSourceW
    else:
      diag[i] = T(1)
      rhs[i] = nodes[i].temperature
  for e in edges:
    if e.conductance <= T(0): continue
    let gDt = dt * e.conductance
    let dynA = nodes[e.nodeA].heatCapacity > T(0)
    let dynB = nodes[e.nodeB].heatCapacity > T(0)
    if dynA and dynB:
      diag[e.nodeA] += gDt; diag[e.nodeB] += gDt
    elif dynA:
      diag[e.nodeA] += gDt; rhs[e.nodeA] += gDt * nodes[e.nodeB].temperature
    elif dynB:
      diag[e.nodeB] += gDt; rhs[e.nodeB] += gDt * nodes[e.nodeA].temperature
  template spmv(v, av: untyped) =
    for i in 0 ..< n: av[i] = diag[i] * v[i]
    for e in edges:
      if e.conductance <= T(0): continue
      if nodes[e.nodeA].heatCapacity > T(0) and nodes[e.nodeB].heatCapacity > T(0):
        let gDt = dt * e.conductance
        av[e.nodeA] -= gDt * v[e.nodeB]
        av[e.nodeB] -= gDt * v[e.nodeA]
  var r = newSeq[T](n); var z = newSeq[T](n); var p = newSeq[T](n); var ap = newSeq[T](n)
  spmv(x, ap)
  var bNorm2 = T(0); var rz = T(0)
  for i in 0 ..< n:
    r[i] = rhs[i] - ap[i]
    bNorm2 += rhs[i] * rhs[i]
    z[i] = r[i] / max(diag[i], T(1e-30))
    p[i] = z[i]
    rz += r[i] * z[i]
  let effTol = if tol > T(0): tol else: (when T is float32: T(1e-6) else: T(1e-13))
  let stop2 = effTol * effTol * max(bNorm2, T(1))
  for _ in 0 ..< maxIters:
    var r2 = T(0)
    for i in 0 ..< n: r2 += r[i] * r[i]
    if r2 <= stop2: break
    spmv(p, ap)
    var pAp = T(0)
    for i in 0 ..< n: pAp += p[i] * ap[i]
    if pAp <= T(1e-30): break
    let alpha = rz / pAp
    var rzNew = T(0)
    for i in 0 ..< n:
      x[i] += alpha * p[i]
      r[i] -= alpha * ap[i]
      z[i] = r[i] / max(diag[i], T(1e-30))
      rzNew += r[i] * z[i]
    let beta = rzNew / max(rz, T(1e-30))
    for i in 0 ..< n: p[i] = z[i] + beta * p[i]
    rz = rzNew
  for i in 0 ..< n:
    if nodes[i].heatCapacity > T(0):
      nodes[i].temperature = x[i]

# ==============================================================================
# v1.8.0: Frictional Heating Partitioning (Blok / Charron / Conductivity),
#         Pair-Aggregated Friction Energy & Coupled Dry/Wet Implicit Thermal Step
# ==============================================================================

func defaultFcFrictionHeatModel*[T: SomeFloat](): FcFrictionHeatModel[T] {.inline.} =
  FcFrictionHeatModel[T](kind: fcFhpNone, efficiency: T(1), contactRadius: T(0.01))

func evalFcFrictionHeatPartition*[T: SomeFloat](
  m: FcFrictionHeatModel[T]; kA, kB, eA, eB, vA, vB: T
): T {.inline.} =
  case m.kind
  of fcFhpNone, fcFhpEqual: T(0.5)
  of fcFhpConductivity:
    let ka = max(T(0), kA); let kb = max(T(0), kB)
    let s = ka + kb
    if s > T(1e-30): ka / s else: T(0.5)
  of fcFhpCharron:
    let ea = max(T(0), eA); let eb = max(T(0), eB)
    let s = ea + eb
    if s > T(1e-30): ea / s else: T(0.5)
  of fcFhpBlokPeclet:
    let a = max(T(0), m.contactRadius)
    let c2pi = T(2.0 / PI)
    let ka = max(T(0), kA); let kb = max(T(0), kB)
    let ea = max(T(0), eA); let eb = max(T(0), eB)
    let rA = sqrt(ka * ka + c2pi * abs(vA) * a * ea * ea)
    let rB = sqrt(kb * kb + c2pi * abs(vB) * a * eb * eb)
    let s = rA + rB
    if s > T(1e-30): rA / s else: T(0.5)

proc aggregateSolidThermalEdgesWithFriction*[T: SomeFloat](
  rawEdges: openArray[tuple[a, b: int32, normalForceN, frictionEnergyJ, sweepSpeedA, sweepSpeedB: T]];
  nodes: openArray[FcSolidThermalNode[T]];
  model: FcThermalContactModel[T];
  outEdges: var seq[FcSolidThermalEdge[T]];
) =
  ## Canonical pair-aggregated solid-solid thermal contact edges with exact
  ## node-swap-invariant sweep speeds and single per-pair non-negative energy clamp.
  outEdges.setLen(0)
  for e in rawEdges:
    if e.a == e.b or (e.normalForceN <= T(0) and e.frictionEnergyJ == T(0)): continue
    let swapped = e.a > e.b
    let lo = if swapped: e.b else: e.a
    let hi = if swapped: e.a else: e.b
    let sA = if swapped: e.sweepSpeedB else: e.sweepSpeedA
    let sB = if swapped: e.sweepSpeedA else: e.sweepSpeedB
    var found = -1
    for idx in 0 ..< outEdges.len:
      if outEdges[idx].nodeA == lo and outEdges[idx].nodeB == hi:
        found = idx; break
    if found >= 0:
      let prevE = abs(outEdges[found].frictionEnergyJ)
      let addE = abs(e.frictionEnergyJ)
      let wTot = prevE + addE
      if wTot > T(1e-30):
        outEdges[found].sweepSpeedA = (prevE * outEdges[found].sweepSpeedA + addE * sA) / wTot
        outEdges[found].sweepSpeedB = (prevE * outEdges[found].sweepSpeedB + addE * sB) / wTot
      outEdges[found].normalForceN += max(T(0), e.normalForceN)
      outEdges[found].frictionEnergyJ += e.frictionEnergyJ
    else:
      outEdges.add(FcSolidThermalEdge[T](
        nodeA: lo, nodeB: hi, normalForceN: max(T(0), e.normalForceN), conductance: T(0),
        frictionEnergyJ: e.frictionEnergyJ, sweepSpeedA: sA, sweepSpeedB: sB,
      ))
  for i in 1 ..< outEdges.len:
    let cur = outEdges[i]
    var j = i - 1
    while j >= 0 and (outEdges[j].nodeA > cur.nodeA or (outEdges[j].nodeA == cur.nodeA and outEdges[j].nodeB > cur.nodeB)):
      outEdges[j + 1] = outEdges[j]
      dec j
    outEdges[j + 1] = cur
  for i in 0 ..< outEdges.len:
    let a = outEdges[i].nodeA; let b = outEdges[i].nodeB
    outEdges[i].frictionEnergyJ = max(T(0), outEdges[i].frictionEnergyJ)
    outEdges[i].conductance = evalFcSolidContactConductance(
      model, nodes[a].conductivity, nodes[b].conductivity, outEdges[i].normalForceN)

proc stepImplicitSolidThermalNetworkWithFriction*[T: SomeFloat](
  nodes: var seq[FcSolidThermalNode[T]];
  edges: openArray[FcSolidThermalEdge[T]];
  fhm: FcFrictionHeatModel[T];
  dt: T;
  maxIters: int = 128;
  tol: T = T(0);
) =
  ## Monolithic SPD implicit backward-Euler PCG solver injecting partitioned frictional
  ## heat beta_A * eta * Q_f and (1 - beta_A) * eta * Q_f even when contact conductance is 0.
  let n = nodes.len
  if n == 0 or dt <= T(0): return
  var rhsBoost = newSeq[T](n)
  let eta = clamp(fhm.efficiency, T(0), T(1))
  if fhm.kind != fcFhpNone and eta > T(0):
    for e in edges:
      let qTot = eta * max(T(0), e.frictionEnergyJ)
      if qTot <= T(0): continue
      let betaA = evalFcFrictionHeatPartition(
        fhm, nodes[e.nodeA].conductivity, nodes[e.nodeB].conductivity,
        nodes[e.nodeA].thermalEffusivity, nodes[e.nodeB].thermalEffusivity,
        e.sweepSpeedA, e.sweepSpeedB,
      )
      if nodes[e.nodeA].heatCapacity > T(0):
        rhsBoost[e.nodeA] += betaA * qTot
      if nodes[e.nodeB].heatCapacity > T(0):
        rhsBoost[e.nodeB] += (T(1) - betaA) * qTot
  var savedQ = newSeq[T](n)
  for i in 0 ..< n:
    savedQ[i] = nodes[i].heatSourceW
    nodes[i].heatSourceW += rhsBoost[i] / dt
  stepImplicitSolidThermalNetwork(nodes, edges, dt, maxIters, tol)
  for i in 0 ..< n:
    nodes[i].heatSourceW = savedQ[i]

# ==============================================================================
# Build Slice 26: Monolithic SPD Gray-Body Radiative + Soft-Body Discrete
# Enthalpy PCG, mu(T_int) & Passive Archard Wear Helpers
# ==============================================================================

const FcStefanBoltzmannSigma* = 5.670374419e-8

type
  FcRadiativeEdge*[T: SomeFloat] = object
    nodeA*, nodeB*: int32
    wRad*: T  ## Symmetric Gebhart-Oppenheim exchange area W_ij >= 0 (m^2)

  FcThermalSofteningKind* = enum
    fcTsmNone, fcTsmGlassLogSigmoid, fcTsmLinearClamped

  FcThermalSofteningModel*[T: SomeFloat] = object
    kind*: FcThermalSofteningKind
    phiMin*, phiMax*, tGlass*, tempWidth*, tRef*, alphaE*: T

func fcDiffT4Factored*[T: SomeFloat](ta, tb: T): T {.inline.} =
  (ta - tb) * (ta + tb) * (ta * ta + tb * tb)

func fcSafeSigmoid[T: SomeFloat](x: T): T {.inline.} =
  let xc = clamp(x, T(-40), T(40))
  if xc >= T(0):
    let e = exp(-xc)
    e / (T(1) + e)
  else:
    let e = exp(xc)
    T(1) / (T(1) + e)

func evalFcStiffnessScale*[T: SomeFloat](m: FcThermalSofteningModel[T]; temp: T): T =
  if m.kind == fcTsmNone: return T(1)
  let lo = max(m.phiMin, T(1e-6))
  let hi = max(m.phiMax, lo)
  case m.kind
  of fcTsmNone: T(1)
  of fcTsmGlassLogSigmoid:
    let tw = max(m.tempWidth, T(1e-6))
    let s = fcSafeSigmoid((temp - m.tGlass) / tw)
    exp(ln(lo) + (ln(hi) - ln(lo)) * s)
  of fcTsmLinearClamped:
    clamp(T(1) - m.alphaE * (temp - m.tRef), lo, hi)

func evalFcStiffnessDeriv*[T: SomeFloat](m: FcThermalSofteningModel[T]; temp: T): T =
  if m.kind == fcTsmNone: return T(0)
  let lo = max(m.phiMin, T(1e-6))
  let hi = max(m.phiMax, lo)
  case m.kind
  of fcTsmNone: T(0)
  of fcTsmGlassLogSigmoid:
    let tw = max(m.tempWidth, T(1e-6))
    let s = fcSafeSigmoid((temp - m.tGlass) / tw)
    let phi = exp(ln(lo) + (ln(hi) - ln(lo)) * s)
    -phi * (ln(hi) - ln(lo)) * s * (T(1) - s) / tw
  of fcTsmLinearClamped:
    let raw = T(1) - m.alphaE * (temp - m.tRef)
    if raw <= lo or raw >= hi: T(0) else: -m.alphaE

func evalFcArchardWearVolume*[T: SomeFloat](wearCoeff, frictionEnergyJ, muEff, hardness0, phiT: T): T {.inline.} =
  if wearCoeff <= T(0) or frictionEnergyJ <= T(0) or muEff <= T(1e-12) or hardness0 <= T(0):
    return T(0)
  wearCoeff * (frictionEnergyJ / muEff) / max(hardness0 * max(phiT, T(1e-6)), T(1e-30))

proc stepMonolithicRadiativeEnthalpyPcg*[T: SomeFloat](
  nodes: var seq[FcSolidThermalNode[T]];
  condEdges: openArray[FcSolidThermalEdge[T]];
  radEdges: openArray[FcRadiativeEdge[T]];
  radAmbW: openArray[T];
  tAmb: T;
  softModels: openArray[FcThermalSofteningModel[T]];
  softW0: openArray[T];
  dt: T;
  maxPicard: int = 48;
  maxPcgIters: int = 64;
): tuple[picardIters: int, maxRelRes: T] =
  ## Monolithic SPD Picard-PCG solver coupling linear contact conduction,
  ## gray-body Gebhart-Oppenheim radiation (Symmetric Max-Tangent Majorant),
  ## and energy-consistent soft-body thermal softening enthalpy (phi(T)-phi(T0))*W0.
  let n = nodes.len
  if n == 0 or dt <= T(0):
    return (0, T(0))
  let sigma = T(FcStefanBoltzmannSigma)
  var t0 = newSeq[T](n)
  var tStar = newSeq[T](n)
  var phi0 = newSeq[T](n)
  for i in 0 ..< n:
    t0[i] = nodes[i].temperature
    tStar[i] = nodes[i].temperature
    phi0[i] = if i < softModels.len: evalFcStiffnessScale(softModels[i], t0[i]) else: T(1)
  var baseDiag = newSeq[T](n)
  var diag = newSeq[T](n)
  var rhs = newSeq[T](n)
  var deltaT = newSeq[T](n)
  var r = newSeq[T](n)
  var z = newSeq[T](n)
  var p = newSeq[T](n)
  var ap = newSeq[T](n)
  var radDtG = newSeq[T](radEdges.len)
  let picTol = when T is float32: T(1e-6) else: T(1e-13)
  var picUsed = 0
  var lastRel = T(0)

  for pic in 0 ..< maxPicard:
    picUsed = pic + 1
    for i in 0 ..< n:
      let cI = nodes[i].heatCapacity
      if cI <= T(0):
        baseDiag[i] = T(1); diag[i] = T(1); rhs[i] = T(0)
        continue
      let ti = tStar[i]
      var dB = cI
      var bI = -cI * (ti - t0[i]) + dt * nodes[i].heatSourceW
      if i < softW0.len and softW0[i] > T(0) and i < softModels.len and softModels[i].kind != fcTsmNone:
        let phiI = evalFcStiffnessScale(softModels[i], ti)
        let dPhiI = evalFcStiffnessDeriv(softModels[i], ti)
        dB = max(cI + dPhiI * softW0[i], T(0.5) * cI)
        bI -= (phiI - phi0[i]) * softW0[i]
      if i < radAmbW.len and radAmbW[i] > T(0):
        bI -= dt * sigma * radAmbW[i] * fcDiffT4Factored(ti, tAmb)
        dB += dt * T(4) * sigma * radAmbW[i] * ti * ti * ti
      baseDiag[i] = dB
      diag[i] = dB
      rhs[i] = bI

    for e in condEdges:
      if e.conductance <= T(0): continue
      let dtG = dt * e.conductance
      let a = int(e.nodeA); let b = int(e.nodeB)
      let flux = dtG * (tStar[a] - tStar[b])
      if nodes[a].heatCapacity > T(0): diag[a] += dtG; rhs[a] -= flux
      if nodes[b].heatCapacity > T(0): diag[b] += dtG; rhs[b] += flux

    for ei in 0 ..< radEdges.len:
      let e = radEdges[ei]
      if e.wRad <= T(0): radDtG[ei] = T(0); continue
      let a = int(e.nodeA); let b = int(e.nodeB)
      let flux = dt * sigma * e.wRad * fcDiffT4Factored(tStar[a], tStar[b])
      let dynA = nodes[a].heatCapacity > T(0)
      let dynB = nodes[b].heatCapacity > T(0)
      if dynA and dynB:
        let tMax = max(tStar[a], tStar[b])
        let dtGr = dt * T(4) * sigma * e.wRad * tMax * tMax * tMax
        radDtG[ei] = dtGr
        diag[a] += dtGr; diag[b] += dtGr
        rhs[a] -= flux; rhs[b] += flux
      elif dynA:
        let dtGr = dt * T(4) * sigma * e.wRad * tStar[a] * tStar[a] * tStar[a]
        radDtG[ei] = dtGr
        diag[a] += dtGr; rhs[a] -= flux
      elif dynB:
        let dtGr = dt * T(4) * sigma * e.wRad * tStar[b] * tStar[b] * tStar[b]
        radDtG[ei] = dtGr
        diag[b] += dtGr; rhs[b] += flux
      else:
        radDtG[ei] = T(0)

    lastRel = T(0)
    for i in 0 ..< n:
      if nodes[i].heatCapacity > T(0):
        let rel = abs(rhs[i]) / max(diag[i] * max(max(abs(tStar[i]), abs(t0[i])), T(1)), T(1e-30))
        if rel > lastRel: lastRel = rel
    if lastRel <= picTol:
      break

    var rz = T(0)
    for i in 0 ..< n:
      deltaT[i] = T(0)
      r[i] = rhs[i]
      z[i] = if nodes[i].heatCapacity > T(0): r[i] / max(diag[i], T(1e-30)) else: T(0)
      p[i] = z[i]
      rz += r[i] * z[i]
    for _ in 0 ..< maxPcgIters:
      if rz <= T(1e-30): break
      for i in 0 ..< n:
        ap[i] = if nodes[i].heatCapacity > T(0): baseDiag[i] * p[i] else: T(0)
      for e in condEdges:
        if e.conductance <= T(0): continue
        let dtG = dt * e.conductance
        let a = int(e.nodeA); let b = int(e.nodeB)
        if nodes[a].heatCapacity > T(0) and nodes[b].heatCapacity > T(0):
          let dP = dtG * (p[a] - p[b]); ap[a] += dP; ap[b] -= dP
        elif nodes[a].heatCapacity > T(0): ap[a] += dtG * p[a]
        elif nodes[b].heatCapacity > T(0): ap[b] += dtG * p[b]
      for ei in 0 ..< radEdges.len:
        let dtGr = radDtG[ei]
        if dtGr <= T(0): continue
        let a = int(radEdges[ei].nodeA); let b = int(radEdges[ei].nodeB)
        if nodes[a].heatCapacity > T(0) and nodes[b].heatCapacity > T(0):
          let dP = dtGr * (p[a] - p[b]); ap[a] += dP; ap[b] -= dP
        elif nodes[a].heatCapacity > T(0): ap[a] += dtGr * p[a]
        elif nodes[b].heatCapacity > T(0): ap[b] += dtGr * p[b]
      var pap = T(0)
      for i in 0 ..< n: pap += p[i] * ap[i]
      if pap <= T(1e-30): break
      let alpha = rz / pap
      var rzNew = T(0)
      for i in 0 ..< n:
        deltaT[i] += alpha * p[i]
        r[i] -= alpha * ap[i]
        z[i] = if nodes[i].heatCapacity > T(0): r[i] / max(diag[i], T(1e-30)) else: T(0)
        rzNew += r[i] * z[i]
      let beta = rzNew / rz
      for i in 0 ..< n: p[i] = z[i] + beta * p[i]
      rz = rzNew

    var damp = T(1)
    for i in 0 ..< n:
      if nodes[i].heatCapacity > T(0) and deltaT[i] < T(0):
        let maxDrop = T(0.5) * max(tStar[i], T(1e-6))
        if -deltaT[i] > maxDrop:
          damp = min(damp, maxDrop / (-deltaT[i]))
    for i in 0 ..< n:
      if nodes[i].heatCapacity > T(0):
        tStar[i] += damp * deltaT[i]

  for i in 0 ..< n:
    if nodes[i].heatCapacity > T(0):
      nodes[i].temperature = tStar[i]
  (picUsed, lastRel)


# --- Slice 27 (Notes 105-107): Split-Face Radiative Aggregation & Unified Helmholtz SNH Thermoelastic PCG ---

type
  FcThermoelasticMode* = enum
    fcThmDiscreteEnthalpy,
    fcThmHelmholtzThermoelastic

  FcThermalExpansionKind* = enum
    fcTexNone, fcTexIsotropicExp, fcTexIsotropicLinear

  FcThermalExpansionModel*[T: SomeFloat] = object
    kind*: FcThermalExpansionKind
    alphaL*, tRef*, minStretch*, maxStretch*: T

  FcSnhStrainSummary* = object
    sumVolDF*, sumVolDJ1*, sumVolDJ2*, totalVol*: float64

  FcSnhThermoEval* = object
    eEl*, dEdT*, d2EdT2*, uEl*, uComp*, dUCompdT*: float64

func evalFcThermalStretch*[T: SomeFloat](m: FcThermalExpansionModel[T]; temp: T): T {.inline.} =
  if m.kind == fcTexNone or m.alphaL == T(0): return T(1)
  let dT = temp - m.tRef
  let raw =
    if m.kind == fcTexIsotropicExp: T(exp(clamp(float64(m.alphaL) * float64(dT), -10.0, 10.0)))
    else: T(1) + m.alphaL * dT
  let lo = if m.minStretch > T(0): m.minStretch else: T(0.25)
  let hi = if m.maxStretch > lo: m.maxStretch else: T(4.0)
  clamp(raw, lo, hi)

func evalFcThermalStretchRate*[T: SomeFloat](m: FcThermalExpansionModel[T]; temp: float64): float64 {.inline.} =
  if m.kind == fcTexNone or m.alphaL == T(0): return 0.0
  let a = float64(m.alphaL)
  let dT = temp - float64(m.tRef)
  let lo = if m.minStretch > T(0): float64(m.minStretch) else: 0.25
  let hi = if m.maxStretch > T(lo): float64(m.maxStretch) else: 4.0
  if m.kind == fcTexIsotropicExp:
    let raw = exp(clamp(a * dT, -10.0, 10.0))
    if raw <= lo or raw >= hi: return 0.0
    a
  else:
    let raw = 1.0 + a * dT
    if raw <= lo or raw >= hi: return 0.0
    a / raw

func evalFcSnhThermoO1*[T: SomeFloat](
  sum: FcSnhStrainSummary;
  mu0, lam0, temp, phi, dPhi, d2Phi: float64;
  expModel: FcThermalExpansionModel[T];
  useMayerComp: bool = true;
): FcSnhThermoEval =
  if sum.totalVol <= 0.0 or mu0 <= 0.0 or lam0 <= 0.0: return FcSnhThermoEval()
  let gamma = 1.0 + mu0 / lam0
  let vTot = sum.totalVol
  let alphaEff = evalFcThermalStretchRate(expModel, temp)
  let theta = float64(evalFcThermalStretch(expModel, T(temp)))
  let s = 1.0 / theta; let r = s - 1.0; let u = s * s * s - 1.0
  let s2 = s * s; let s3 = s2 * s; let s6 = s3 * s3
  let w0 = 0.5 * mu0 * s2 * sum.sumVolDF + 0.5 * lam0 * s6 * sum.sumVolDJ2 +
           (lam0 * u - mu0) * s3 * sum.sumVolDJ1 + 0.5 * (lam0 * u * u - mu0 * r * r * (3.0 + 2.0 * r)) * vTot
  let virial0 = mu0 * s2 * sum.sumVolDF + 3.0 * lam0 * s6 * sum.sumVolDJ2 +
                3.0 * (lam0 * (2.0 * s3 - 1.0) - mu0) * s3 * sum.sumVolDJ1 + 3.0 * (lam0 * s3 * u - mu0 * s2 * r) * vTot
  let dW0dT = -alphaEff * virial0
  let sumF2 = sum.sumVolDF + 3.0 * vTot
  let sumJ2 = sum.sumVolDJ2 + 2.0 * sum.sumVolDJ1 + vTot
  let sumJ1 = sum.sumVolDJ1 + vTot
  let d2W0dT2 =
    if alphaEff != 0.0: alphaEff * alphaEff * (2.0 * mu0 * s2 * sumF2 + 9.0 * lam0 * (2.0 * s6 * sumJ2 - gamma * s3 * sumJ1))
    else: 0.0
  let eEl = phi * w0
  let dEdT = dPhi * w0 + phi * dW0dT
  let d2EdT2 = d2Phi * w0 + 2.0 * dPhi * dW0dT + phi * d2W0dT2
  var uComp = 0.0; var dUCompdT = 0.0
  if useMayerComp and expModel.kind != fcTexNone and expModel.alphaL != T(0):
    let kSnh = max(0.0, lam0 - mu0 / 3.0)
    let a = float64(expModel.alphaL)
    let cMayer = 9.0 * kSnh * vTot * a * a
    let tR = float64(expModel.tRef)
    uComp = 0.5 * cMayer * (temp * temp - tR * tR)
    dUCompdT = cMayer * temp
  FcSnhThermoEval(eEl: eEl, dEdT: dEdT, d2EdT2: d2EdT2, uEl: eEl - temp * dEdT, uComp: uComp, dUCompdT: dUCompdT)

proc aggregateRadiativePatches*[T: SomeFloat](
  patchSolidIds: openArray[int32];
  wMat, wAmb: openArray[T];
  nSolids: int;
  outEdges: var seq[FcRadiativeEdge[T]];
  outSolidAmbW: var seq[T];
) =
  ## Split-face-safe zero-alloc aggregation of patch-level W and w_a onto bulk solid thermal nodes.
  ## Accumulates += wAmb[i], skips same-solid self-pairs, and merges multi-patch pairs into canonical edges.
  let n = patchSolidIds.len
  outEdges.setLen(0)
  if outSolidAmbW.len < nSolids: outSolidAmbW.setLen(nSolids)
  for k in 0 ..< nSolids: outSolidAmbW[k] = T(0)
  for i in 0 ..< n:
    let sA = int(patchSolidIds[i])
    if sA >= 0 and sA < nSolids:
      outSolidAmbW[sA] += wAmb[i]
  for i in 0 ..< n:
    let sA = int(patchSolidIds[i])
    if sA < 0 or sA >= nSolids: continue
    for j in (i + 1) ..< n:
      let wij = wMat[i * n + j]
      if wij <= T(0): continue
      let sB = int(patchSolidIds[j])
      if sB < 0 or sB >= nSolids or sA == sB: continue
      let lo = int32(min(sA, sB)); let hi = int32(max(sA, sB))
      var found = false
      for ei in 0 ..< outEdges.len:
        if outEdges[ei].nodeA == lo and outEdges[ei].nodeB == hi:
          outEdges[ei].wRad += wij
          found = true
          break
      if not found:
        outEdges.add(FcRadiativeEdge[T](nodeA: lo, nodeB: hi, wRad: wij))

# --- v1.11.0: Participating-Media Fluid-Zone Radiative Edge Aggregation & Volume Weighting ---

type
  FcFluidWallRadEdge*[T: SomeFloat] = object
    solidNode*: int32
    zone*: int32
    wRad*: T

  FcFluidZoneRadEdge*[T: SomeFloat] = object
    zoneA*, zoneB*: int32
    wRad*: T

proc aggregateParticipatingRadEdges*[T: SomeFloat](
  patchSolidIds: openArray[int32];
  nSolids, mZones: int;
  outSG, outGG, outGA: openArray[T];
  outWallEdges: var seq[FcFluidWallRadEdge[T]];
  outZoneEdges: var seq[FcFluidZoneRadEdge[T]];
  outZoneAmb: var seq[T];
) =
  ## Aggregates per-patch Hottel-Gebhart SG (n x m), GG^refl (m x m), and GA^refl (m)
  ## total exchange areas into canonical solid-zone and zone-zone radiative edges.
  let n = patchSolidIds.len
  outWallEdges.setLen(0)
  outZoneEdges.setLen(0)
  if outZoneAmb.len < mZones: outZoneAmb.setLen(mZones)
  for g in 0 ..< mZones:
    outZoneAmb[g] = if g < outGA.len: max(T(0), outGA[g]) else: T(0)
  for i in 0 ..< n:
    let sId = int(patchSolidIds[i])
    if sId < 0 or sId >= nSolids: continue
    for g in 0 ..< mZones:
      let w = outSG[i * mZones + g]
      if w <= T(0): continue
      var found = false
      for ei in 0 ..< outWallEdges.len:
        if outWallEdges[ei].solidNode == int32(sId) and outWallEdges[ei].zone == int32(g):
          outWallEdges[ei].wRad += w
          found = true
          break
      if not found:
        outWallEdges.add(FcFluidWallRadEdge[T](solidNode: int32(sId), zone: int32(g), wRad: w))
  for g1 in 0 ..< mZones:
    for g2 in (g1 + 1) ..< mZones:
      let w = outGG[g1 * mZones + g2]
      if w > T(0):
        outZoneEdges.add(FcFluidZoneRadEdge[T](zoneA: int32(g1), zoneB: int32(g2), wRad: w))

proc evalVolumeWeightedZoneWeights*[T: SomeFloat](
  volumes: openArray[T];
  particleZones: openArray[int32];
  mZones: int;
  outWeights: var seq[T];
  outZoneVol: var seq[T];
) =
  ## Computes volume-weighted per-particle radiative distribution weights
  ## omega_p = V_p / sum_{q in m} V_q so each zone's weights sum strictly to 1.
  let np = volumes.len
  if outWeights.len < np: outWeights.setLen(np)
  if outZoneVol.len < mZones: outZoneVol.setLen(mZones)
  for g in 0 ..< mZones: outZoneVol[g] = T(0)
  for i in 0 ..< np:
    let z = int(particleZones[i])
    if z >= 0 and z < mZones and volumes[i] > T(0):
      outZoneVol[z] += volumes[i]
  for i in 0 ..< np:
    let z = int(particleZones[i])
    if z >= 0 and z < mZones and outZoneVol[z] > T(0) and volumes[i] > T(0):
      outWeights[i] = volumes[i] / outZoneVol[z]
    else:
      outWeights[i] = T(0)

# --- v1.12.0 (Slice 29): Conjugate Nukiyama Wall Boiling Positive Majorant & Zero-Alloc Vapor Voxel Rasterization ---

type
  FcBoilingRegime* = enum
    fcBrSubcooled, fcBrNucleate, fcBrTransition, fcBrFilm

  FcNukiyamaWallBoilingDef*[T: SomeFloat] = object
    enabled*: bool
    tSat*, rhoL*, rhoV*, muL*, muV*, cpL*, cpV*, kL*, kV*: T
    latentHeatVap*, sigma*, gravityMag*, cSf*, prExpN*, cZuber*, emissivityFilm*: T
    kNuc64*, qChf64*, dTChf64*, qMin64*, dTLeid64*, transExp64*, filmBase64*: float64

  FcVaporVoxelGrid*[T: SomeFloat] = object
    nx*, ny*, nz*: int
    bMin*, bMax*, invCell*: FcVec3[T]
    kappa*, alphaSumBuf*, prevKappaBuf*: seq[T]
    countBuf*: seq[int32]
    prevKappaValid*: bool

proc precomputeFcBoilingCurve*[T: SomeFloat](b: var FcNukiyamaWallBoilingDef[T]) =
  let rhoL = float64(b.rhoL); let rhoV = float64(b.rhoV)
  let muL = float64(b.muL); let muV = float64(b.muV)
  let cpL = float64(b.cpL); let cpV = float64(b.cpV)
  let kL = float64(b.kL); let kV = float64(b.kV)
  let lv = float64(b.latentHeatVap); let sig = float64(b.sigma)
  let g = float64(b.gravityMag); let cSf = float64(b.cSf)
  let n = float64(b.prExpN); let cZub = if b.cZuber > T(0): float64(b.cZuber) else: PI / 24.0
  let dRho = max(rhoL - rhoV, 1e-12)
  let prL = cpL * muL / max(kL, 1e-12)
  let cap = sqrt(g * dRho / max(sig, 1e-12))
  let rohsTerm = cpL / max(cSf * lv * pow(prL, n), 1e-30)
  b.kNuc64 = muL * lv * cap * (rohsTerm * rohsTerm * rohsTerm)
  b.qChf64 = cZub * lv * rhoV * pow(sig * g * dRho / max(rhoV * rhoV, 1e-30), 0.25)
  b.dTChf64 = cbrt(b.qChf64 / max(b.kNuc64, 1e-30))
  b.qMin64 = 0.09 * lv * rhoV * pow(sig * g * dRho / max((rhoL + rhoV) * (rhoL + rhoV), 1e-30), 0.25)
  b.dTLeid64 = 0.127 * (rhoV * lv / max(kV, 1e-12)) *
               pow(g * dRho / max(rhoL + rhoV, 1e-12), 2.0 / 3.0) *
               sqrt(sig / max(g * dRho, 1e-12)) *
               pow(muV / max(g * dRho, 1e-12), 1.0 / 3.0)
  if b.dTLeid64 <= b.dTChf64 * 1.1: b.dTLeid64 = b.dTChf64 * 2.5
  b.transExp64 = ln(b.qMin64 / max(b.qChf64, 1e-30)) / ln(b.dTLeid64 / max(b.dTChf64, 1e-30))
  let filmRef = pow(b.dTLeid64, 0.75) * pow(lv + 0.5 * cpV * b.dTLeid64, 0.25)
  b.filmBase64 = b.qMin64 / max(filmRef, 1e-30)

proc waterAtmFcNukiyamaWallBoiling*[T: SomeFloat](emissivityFilm: T = T(0)): FcNukiyamaWallBoilingDef[T] =
  result = FcNukiyamaWallBoilingDef[T](
    enabled: true, tSat: T(373.15), rhoL: T(958.4), rhoV: T(0.5977),
    muL: T(2.82e-4), muV: T(1.23e-5), cpL: T(4216.0), cpV: T(2080.0),
    kL: T(0.679), kV: T(0.025), latentHeatVap: T(2.257e6), sigma: T(0.0589),
    gravityMag: T(9.81), cSf: T(0.013), prExpN: T(1.0), cZuber: T(PI / 24.0), emissivityFilm: emissivityFilm,
  )
  precomputeFcBoilingCurve(result)

func evalFcNukiyamaWallFluxAndMajorant*[T: SomeFloat](
  b: FcNukiyamaWallBoilingDef[T]; tWall, aEff: T
): tuple[qPower, gMajorant: T, regime: FcBoilingRegime] {.inline.} =
  if not b.enabled or aEff <= T(0): return (T(0), T(0), fcBrSubcooled)
  let dT = float64(tWall) - float64(b.tSat)
  if dT <= 0.0: return (T(0), T(0), fcBrSubcooled)
  if dT <= b.dTChf64:
    let q = b.kNuc64 * dT * dT * dT
    let hSec = b.kNuc64 * dT * dT
    return (T(q) * aEff, T(max(hSec, abs(3.0 * hSec))) * aEff, fcBrNucleate)
  elif dT < b.dTLeid64:
    let q = b.qChf64 * pow(dT / b.dTChf64, b.transExp64)
    let hSec = q / dT
    return (T(q) * aEff, T(max(hSec, abs(b.transExp64 * hSec))) * aEff, fcBrTransition)
  else:
    let lv = float64(b.latentHeatVap); let cpV = float64(b.cpV)
    let hLat = lv + 0.5 * cpV * dT
    let qConv = b.filmBase64 * pow(dT, 0.75) * pow(hLat, 0.25)
    let dqConv = qConv * (0.75 / dT + 0.125 * cpV / hLat)
    var qRad = 0.0; var dqRad = 0.0
    if b.emissivityFilm > T(0):
      let ramp = min(1.0, (dT - b.dTLeid64) / max(0.2 * b.dTLeid64, 1.0))
      let eps = float64(b.emissivityFilm) * ramp
      let tw = float64(tWall); let ts = float64(b.tSat)
      qRad = eps * 5.670374419e-8 * (tw - ts) * (tw + ts) * (tw * tw + ts * ts)
      dqRad = 4.0 * eps * 5.670374419e-8 * tw * tw * tw
    let q = qConv + qRad
    return (T(q) * aEff, T(max(q / dT, abs(dqConv + dqRad))) * aEff, fcBrFilm)

proc initFcVaporVoxelGrid*[T: SomeFloat](nx, ny, nz: int; bMin, bMax: FcVec3[T]): FcVaporVoxelGrid[T] =
  result.nx = max(1, nx); result.ny = max(1, ny); result.nz = max(1, nz)
  result.bMin = bMin; result.bMax = bMax
  result.invCell = FcVec3[T](
    x: T(result.nx) / max(bMax.x - bMin.x, T(1e-12)),
    y: T(result.ny) / max(bMax.y - bMin.y, T(1e-12)),
    z: T(result.nz) / max(bMax.z - bMin.z, T(1e-12)),
  )
  let nc = result.nx * result.ny * result.nz
  result.kappa = newSeq[T](nc)
  result.alphaSumBuf = newSeq[T](nc)
  result.prevKappaBuf = newSeq[T](nc)
  result.countBuf = newSeq[int32](nc)
  result.prevKappaValid = false

proc rasterizeFcFluidVaporToVoxelGrid*[T: SomeFloat](
  g: var FcVaporVoxelGrid[T];
  positions: openArray[FcVec3[T]];
  alphaV: openArray[T];
  kappaLiquid, kappaVapor, kappaDirtyEps: T;
  mediaDirty: var bool;
): bool =
  ## Zero-alloc rasterization of per-particle void fraction alpha_v into VoxelGrid.kappa.
  ## Sets mediaDirty = true only on first call or when max_c |dKappa_c| > kappaDirtyEps.
  let nc = g.nx * g.ny * g.nz
  if g.countBuf.len < nc: g.countBuf.setLen(nc)
  if g.alphaSumBuf.len < nc: g.alphaSumBuf.setLen(nc)
  if g.prevKappaBuf.len < nc: g.prevKappaBuf.setLen(nc)
  for c in 0 ..< nc:
    g.countBuf[c] = 0'i32
    g.alphaSumBuf[c] = T(0)
  for i in 0 ..< positions.len:
    let p = positions[i]
    if p.x < g.bMin.x or p.y < g.bMin.y or p.z < g.bMin.z or
       p.x > g.bMax.x or p.y > g.bMax.y or p.z > g.bMax.z: continue
    let ix = clamp(int(floor((p.x - g.bMin.x) * g.invCell.x)), 0, g.nx - 1)
    let iy = clamp(int(floor((p.y - g.bMin.y) * g.invCell.y)), 0, g.ny - 1)
    let iz = clamp(int(floor((p.z - g.bMin.z) * g.invCell.z)), 0, g.nz - 1)
    let cIdx = (iz * g.ny + iy) * g.nx + ix
    inc g.countBuf[cIdx]
    g.alphaSumBuf[cIdx] += clamp(alphaV[i], T(0), T(1))
  var maxDk = T(0)
  for c in 0 ..< nc:
    let kNew = if g.countBuf[c] > 0'i32:
      let aBar = g.alphaSumBuf[c] / T(g.countBuf[c])
      max(T(0), (T(1) - aBar) * kappaLiquid + aBar * kappaVapor)
    else: T(0)
    let dk = abs(kNew - g.prevKappaBuf[c])
    if dk > maxDk: maxDk = dk
    g.kappa[c] = kNew
  if not g.prevKappaValid or maxDk > kappaDirtyEps:
    for c in 0 ..< nc: g.prevKappaBuf[c] = g.kappa[c]
    g.prevKappaValid = true
    mediaDirty = true
    return true
  false


# ==============================================================================
# v1.13.0 (Slice 30): Multi-Band WSGGM Radiative Edge & Positive-Majorant PCG
# ==============================================================================

const FcMaxWsggBands* = 5

type
  FcMultiBandRadEdge*[T: SomeFloat] = object
    nodeA*, nodeB*: int32
    wBand*: array[FcMaxWsggBands, T]

func evalFcMultiBandRadEdgeMajorant*(
  wBands, aA, aB, aM, daM: array[FcMaxWsggBands, float64];
  nBands: int;
  tA, tB, sigmaSB: float64;
  nonMonoHits: var int;
): tuple[gEff, flux: float64] {.inline.} =
  ## Collapses nBands spectral exchange areas into ONE non-negative SPD conductance gEff >= 0
  ## (Positive Majorant) and ONE exact antisymmetric radiative flux.
  let eA = sigmaSB * (tA * tA) * (tA * tA)
  let eB = sigmaSB * (tB * tB) * (tB * tB)
  let dT = tA - tB
  let tM = 0.5 * (tA + tB)
  let hGray = sigmaSB * (tA + tB) * (tA * tA + tB * tB)
  var gEff = 0.0
  var flux = 0.0
  if abs(dT) <= 1e-9:
    let tM3 = tM * tM * tM
    let tM4 = tM3 * tM
    for b in 0 ..< nBands:
      let w = wBands[b]
      if w <= 0.0: continue
      let hExact = sigmaSB * (4.0 * aM[b] * tM3 + daM[b] * tM4)
      let hPos = if hExact >= 0.0: hExact else:
        inc nonMonoHits
        max(0.0, aM[b] * hGray)
      gEff += w * hPos
      flux += w * (aA[b] * eA - aB[b] * eB)
  else:
    for b in 0 ..< nBands:
      let w = wBands[b]
      if w <= 0.0: continue
      let dE = aA[b] * eA - aB[b] * eB
      let hSec = dE / dT
      let hPos = if hSec >= 0.0: hSec else:
        inc nonMonoHits
        max(0.0, aM[b] * hGray)
      gEff += w * hPos
      flux += w * dE
  (gEff, flux)

proc assembleFcMultiBandRadEdgePcg*[T: SomeFloat](
  diag, rhs: var openArray[T];
  nodeA, nodeB: int;
  dt, gEff, flux: float64;
) {.inline.} =
  ## Conservative antisymmetric assembly of one collapsed multi-band radiative edge into PCG.
  let dtG = T(dt * gEff)
  let dtF = T(dt * flux)
  if nodeA >= 0 and nodeB >= 0:
    diag[nodeA] += dtG; diag[nodeB] += dtG
    rhs[nodeA] -= dtF; rhs[nodeB] += dtF
  elif nodeA >= 0:
    diag[nodeA] += dtG; rhs[nodeA] -= dtF
  elif nodeB >= 0:
    diag[nodeB] += dtG; rhs[nodeB] += dtF

# --- v1.14.0: Resolution-Independent, Energy-Budgeted Central Cavitation Collapse Impulse ---

func evalFcCavitationImpulseBudget*[T: SomeFloat](
  iAc, rMinEff, aEff, invMFluid, invMSolidMax, etaAcoustic, eAvail: T
): T {.inline.} =
  ## Energy-budgeted total collapse impulse J_tot = min((I_ac / r_min_eff) * A_eff, sqrt(2 * eta * E_avail / invM_sys)).
  if iAc <= T(0) or rMinEff <= T(0) or aEff <= T(0): return T(0)
  var jTot = (float64(iAc) / max(float64(rMinEff), 1e-12)) * float64(aEff)
  let invMSys = max(float64(invMFluid), 0.0) + max(float64(invMSolidMax), 0.0)
  let eAv = max(float64(eAvail), 0.0)
  if invMSys > 0.0:
    let jCap = sqrt(max(0.0, 2.0 * max(float64(etaAcoustic), 0.0) * eAv / invMSys))
    if jTot > jCap: jTot = jCap
  T(max(0.0, jTot))

proc distributeFcCentralCavitationImpulse*[T: SomeFloat](
  fluidPos: FcVec3[T];
  iAc, aEff, rFloor, h2, invMFluid, etaAcoustic, eAvail: T;
  bPos: openArray[FcVec3[T]];
  bPsi, bInvMass: openArray[T];
  outFluidImp: var FcVec3[T];
  outBoundaryImps: var openArray[FcVec3[T]];
): T =
  ## Two-pass resolution-independent central collapse impulse distribution.
  ## Exact linear & angular momentum conservation: outFluidImp + sum(outBoundaryImps) == 0.
  outFluidImp = zeroFcVec3[T]()
  let nb = min(bPos.len, min(bPsi.len, outBoundaryImps.len))
  for k in 0 ..< nb: outBoundaryImps[k] = zeroFcVec3[T]()
  if iAc <= T(0) or nb == 0: return T(0)
  var wSum = 0.0
  var rMinEff = 1e30
  var invMSolidMax = 0.0
  for k in 0 ..< nb:
    let dx = float64(bPos[k].x) - float64(fluidPos.x)
    let dy = float64(bPos[k].y) - float64(fluidPos.y)
    let dz = float64(bPos[k].z) - float64(fluidPos.z)
    let r2 = dx * dx + dy * dy + dz * dz
    if r2 < float64(h2) and r2 > 1e-24:
      let rEff = max(sqrt(r2), float64(rFloor))
      let wb = max(float64(bPsi[k]), 0.0) / rEff
      if wb > 0.0:
        wSum += wb
        if rEff < rMinEff: rMinEff = rEff
        if k < bInvMass.len and float64(bInvMass[k]) > invMSolidMax:
          invMSolidMax = float64(bInvMass[k])
  if wSum <= 0.0: return T(0)
  let jTot = evalFcCavitationImpulseBudget(iAc, T(rMinEff), aEff, invMFluid, T(invMSolidMax), etaAcoustic, eAvail)
  if jTot <= T(0): return T(0)
  for k in 0 ..< nb:
    let dx = float64(bPos[k].x) - float64(fluidPos.x)
    let dy = float64(bPos[k].y) - float64(fluidPos.y)
    let dz = float64(bPos[k].z) - float64(fluidPos.z)
    let r2 = dx * dx + dy * dy + dz * dz
    if r2 < float64(h2) and r2 > 1e-24:
      let dLen = sqrt(r2)
      let rEff = max(dLen, float64(rFloor))
      let wb = max(float64(bPsi[k]), 0.0) / rEff
      if wb > 0.0:
        let scale = float64(jTot) * (wb / wSum) / dLen
        let jv = FcVec3[T](x: T(dx * scale), y: T(dy * scale), z: T(dz * scale))
        outBoundaryImps[k] = jv
        outFluidImp = FcVec3[T](x: outFluidImp.x - jv.x, y: outFluidImp.y - jv.y, z: outFluidImp.z - jv.z)
  jTot


# ==============================================================================
# v1.15.0: Slice 32 Dual-Channel Soot/Cloud Dirty Gating & SPD Combustion Dual-Commit
# ==============================================================================

func checkFcDualChannelMediaDirty*[T: SomeFloat](
  kContNew, kContPrev, sigTrNew, sigTrPrev: openArray[T];
  dirtyEps: T;
  prevValid: bool;
): bool {.inline.} =
  ## Dual-channel dirty gate for soot + particle-cloud voxel rasterization:
  ## returns true on first rasterization or when max |dKappaCont| > dirtyEps or max |dSigmaScat| > dirtyEps.
  if not prevValid: return true
  let n = min(min(kContNew.len, kContPrev.len), min(sigTrNew.len, sigTrPrev.len))
  for c in 0 ..< n:
    if abs(kContNew[c] - kContPrev[c]) > dirtyEps or abs(sigTrNew[c] - sigTrPrev[c]) > dirtyEps:
      return true
  false

func commitFcCombustionHeatDual*[T: SomeFloat](
  bPicard: var T; qOutCommit: var T; combHeatJ: T
) {.inline.} =
  ## SPD-safe dual-commit of exothermic combustion heat Q_comb [J]:
  ## adds +Q_comb to Picard RHS bAcc and subtracts -Q_comb from post-Picard qOut,
  ## preserving matrix SPD and exact First-Law enthalpy conservation.
  if combHeatJ > T(0):
    bPicard += combHeatJ
    qOutCommit -= combHeatJ


# ==============================================================================
# v1.16.0: Slice 33 Schenke-Conservative Cavitation Solid-Angle Erosion Projection
# ==============================================================================

func computeFcSchenkeSolidAngleWeights*[T: SomeFloat](
  fluidPos: FcVec3[T];
  rFloor, h: T;
  bPos: openArray[FcVec3[T]];
  bPsi: openArray[T];
  outPhi: var openArray[T];
): T {.inline.} =
  ## Computes Schenke-conservative solid-angle weights phi_b = min(1, 1/sum(omega_b)) * omega_b
  ## where omega_b = psi_b^(2/3) / (4*pi*r_eff^2) for all nearby boundary samples (dynamic and static).
  ## Guarantees sum(phi_b) <= 1.0 unconditionally. Returns total projected fraction sum(phi_b).
  let nb = min(min(bPos.len, bPsi.len), outPhi.len)
  let h2 = float64(h) * float64(h)
  let rf = max(float64(rFloor), 1e-9)
  const invFourPi = 1.0 / (4.0 * PI)
  var omegaTot = 0.0
  for k in 0 ..< nb:
    outPhi[k] = T(0)
    let dx = float64(bPos[k].x) - float64(fluidPos.x)
    let dy = float64(bPos[k].y) - float64(fluidPos.y)
    let dz = float64(bPos[k].z) - float64(fluidPos.z)
    let r2 = dx * dx + dy * dy + dz * dz
    if r2 < h2 and r2 > 1e-24:
      let psi = max(float64(bPsi[k]), 0.0)
      if psi > 0.0:
        let rEff = max(sqrt(r2), rf)
        let om = pow(psi, 2.0 / 3.0) * invFourPi / (rEff * rEff)
        outPhi[k] = T(om)
        omegaTot += om
  if omegaTot <= 0.0:
    return T(0)
  let scale = min(1.0, 1.0 / omegaTot)
  var phiSum = 0.0
  for k in 0 ..< nb:
    if outPhi[k] > T(0):
      let p = float64(outPhi[k]) * scale
      outPhi[k] = T(p)
      phiSum += p
  T(phiSum)


# ==============================================================================
# Slice 34: Cold-Wall Soot Fouling Projection & Radiative Emissivity Sync
# ==============================================================================

type
  FcWallFoulPatch*[T: SomeFloat] = object
    center*: FcVec3[T]
    area*: T
    sootFoulThickness*: T

proc syncFcWallSootFouling*[T: SomeFloat](
  sbPos: openArray[FcVec3[T]];
  sbFoulVol: openArray[T];
  patches: var openArray[FcWallFoulPatch[T]];
) =
  ## Zero-alloc deterministic projection of deposited static-boundary soot volume
  ## onto nearest wall/radiative patches (sootFoulThickness = sum(V_foul) / area).
  let nP = patches.len
  let nB = min(sbPos.len, sbFoulVol.len)
  if nP == 0: return
  for pi in 0 ..< nP:
    patches[pi].sootFoulThickness = T(0)
  for b in 0 ..< nB:
    let vol = sbFoulVol[b]
    if vol <= T(0): continue
    let bp = sbPos[b]
    var bestP = -1
    var bestD2 = Inf
    for pi in 0 ..< nP:
      if patches[pi].area <= T(1e-12): continue
      let dx = float64(bp.x - patches[pi].center.x)
      let dy = float64(bp.y - patches[pi].center.y)
      let dz = float64(bp.z - patches[pi].center.z)
      let d2 = dx * dx + dy * dy + dz * dz
      if d2 < bestD2:
        bestD2 = d2
        bestP = pi
    if bestP >= 0:
      patches[bestP].sootFoulThickness =
        patches[bestP].sootFoulThickness + vol / max(patches[bestP].area, T(1e-12))


# ==============================================================================
# Slice 35 (v1.18.0): 3D Amanatides-Woo DDA Bubble-Cloud Acoustic Voxel Grid
# ==============================================================================

type
  FcAcousticVoxelGrid*[T: SomeFloat] = object
    nx*, ny*, nz*: int
    bMin*, bMax*, invDx*: FcVec3[T]
    alphaV*, r0Mean*, weightSum*: seq[T]

func initFcAcousticVoxelGrid*[T: SomeFloat](
  nx, ny, nz: int; bMin, bMax: FcVec3[T]
): FcAcousticVoxelGrid[T] =
  let n = max(nx, 0) * max(ny, 0) * max(nz, 0)
  FcAcousticVoxelGrid[T](
    nx: nx, ny: ny, nz: nz, bMin: bMin, bMax: bMax,
    invDx: FcVec3[T](
      x: T(max(nx, 1)) / max(bMax.x - bMin.x, T(1e-9)),
      y: T(max(ny, 1)) / max(bMax.y - bMin.y, T(1e-9)),
      z: T(max(nz, 1)) / max(bMax.z - bMin.z, T(1e-9)),
    ),
    alphaV: newSeq[T](n), r0Mean: newSeq[T](n), weightSum: newSeq[T](n),
  )

proc rasterizeFcBubbleCloudToAcousticGrid*[T: SomeFloat](
  g: var FcAcousticVoxelGrid[T];
  pos: openArray[FcVec3[T]];
  vaporFrac, bubbleR0: openArray[T];
) =
  let nCells = g.nx * g.ny * g.nz
  if nCells <= 0 or g.alphaV.len != nCells: return
  for cid in 0 ..< nCells:
    g.alphaV[cid] = T(0); g.r0Mean[cid] = T(0); g.weightSum[cid] = T(0)
  let nf = min(pos.len, vaporFrac.len)
  for i in 0 ..< nf:
    let p = pos[i]
    if p.x < g.bMin.x or p.x > g.bMax.x or p.y < g.bMin.y or p.y > g.bMax.y or p.z < g.bMin.z or p.z > g.bMax.z:
      continue
    let ix = clamp(int(floor(float64(p.x - g.bMin.x) * float64(g.invDx.x))), 0, g.nx - 1)
    let iy = clamp(int(floor(float64(p.y - g.bMin.y) * float64(g.invDx.y))), 0, g.ny - 1)
    let iz = clamp(int(floor(float64(p.z - g.bMin.z) * float64(g.invDx.z))), 0, g.nz - 1)
    let cid = (iz * g.ny + iy) * g.nx + ix
    let aV = max(vaporFrac[i], T(0))
    let r0 = if i < bubbleR0.len and bubbleR0[i] > T(0): bubbleR0[i] else: T(1e-4)
    g.alphaV[cid] = g.alphaV[cid] + aV
    g.r0Mean[cid] = g.r0Mean[cid] + aV * r0
    g.weightSum[cid] = g.weightSum[cid] + T(1)
  for cid in 0 ..< nCells:
    if g.weightSum[cid] > T(0):
      let aSum = g.alphaV[cid]
      g.r0Mean[cid] = if aSum > T(1e-18): g.r0Mean[cid] / aSum else: T(1e-4)
      g.alphaV[cid] = aSum / g.weightSum[cid]

func ddaFcAcousticPath*[T: SomeFloat](
  g: FcAcousticVoxelGrid[T];
  srcPos, probePos: FcVec3[T];
  cClean, rhoClean: float64;
  evalCell: proc(alphaV, r0: T): tuple[cPhase, alphaAtt, zProbe: float64] {.noSideEffect, gcsafe.};
): tuple[tauEff, ampTrans, zProbe: float64] =
  ## Zero-allocation 3D Amanatides-Woo DDA acoustic ray-marcher over FcAcousticVoxelGrid[T].
  let cL = max(cClean, 1.0)
  let rhoL = max(rhoClean, 1.0)
  let dx0 = float64(probePos.x) - float64(srcPos.x)
  let dy0 = float64(probePos.y) - float64(srcPos.y)
  let dz0 = float64(probePos.z) - float64(srcPos.z)
  let dist = sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0)
  if dist <= 1e-12 or g.nx <= 0 or g.ny <= 0 or g.nz <= 0:
    return (dist / cL, 1.0, rhoL * cL)
  let dirX = dx0 / dist; let dirY = dy0 / dist; let dirZ = dz0 / dist
  var tEnter = 0.0; var tExit = dist
  template clipAxis(o, d, b0, b1: float64) =
    if abs(d) < 1e-15:
      if o < b0 or o > b1: return (dist / cL, 1.0, rhoL * cL)
    else:
      var t0 = (b0 - o) / d; var t1 = (b1 - o) / d
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
  clipAxis(float64(srcPos.x), dirX, float64(g.bMin.x), float64(g.bMax.x))
  clipAxis(float64(srcPos.y), dirY, float64(g.bMin.y), float64(g.bMax.y))
  clipAxis(float64(srcPos.z), dirZ, float64(g.bMin.z), float64(g.bMax.z))
  if tExit <= tEnter:
    return (dist / cL, 1.0, rhoL * cL)
  var tauEff = (tEnter + (dist - tExit)) / cL
  var tauAtt = 0.0
  let pSX = float64(srcPos.x) + dirX * (tEnter + 1e-9 * (tExit - tEnter))
  let pSY = float64(srcPos.y) + dirY * (tEnter + 1e-9 * (tExit - tEnter))
  let pSZ = float64(srcPos.z) + dirZ * (tEnter + 1e-9 * (tExit - tEnter))
  let dx = (float64(g.bMax.x) - float64(g.bMin.x)) / float64(g.nx)
  let dy = (float64(g.bMax.y) - float64(g.bMin.y)) / float64(g.ny)
  let dz = (float64(g.bMax.z) - float64(g.bMin.z)) / float64(g.nz)
  var ix = clamp(int(floor((pSX - float64(g.bMin.x)) / dx)), 0, g.nx - 1)
  var iy = clamp(int(floor((pSY - float64(g.bMin.y)) / dy)), 0, g.ny - 1)
  var iz = clamp(int(floor((pSZ - float64(g.bMin.z)) / dz)), 0, g.nz - 1)
  let stepX = if dirX >= 0.0: 1 else: -1
  let stepY = if dirY >= 0.0: 1 else: -1
  let stepZ = if dirZ >= 0.0: 1 else: -1
  let tDeltaX = if abs(dirX) > 1e-15: dx / abs(dirX) else: 1e30
  let tDeltaY = if abs(dirY) > 1e-15: dy / abs(dirY) else: 1e30
  let tDeltaZ = if abs(dirZ) > 1e-15: dz / abs(dirZ) else: 1e30
  var tMaxX = if abs(dirX) > 1e-15: (float64(g.bMin.x) + float64(if stepX > 0: ix + 1 else: ix) * dx - float64(srcPos.x)) / dirX else: 1e30
  var tMaxY = if abs(dirY) > 1e-15: (float64(g.bMin.y) + float64(if stepY > 0: iy + 1 else: iy) * dy - float64(srcPos.y)) / dirY else: 1e30
  var tMaxZ = if abs(dirZ) > 1e-15: (float64(g.bMin.z) + float64(if stepZ > 0: iz + 1 else: iz) * dz - float64(srcPos.z)) / dirZ else: 1e30
  var tCur = tEnter
  for _ in 0 ..< (g.nx + g.ny + g.nz + 4):
    if tCur >= tExit - 1e-12: break
    let tNext = min(min(tMaxX, tMaxY), min(tMaxZ, tExit))
    let ds = max(tNext - tCur, 0.0)
    if ds > 0.0:
      let cid = (iz * g.ny + iy) * g.nx + ix
      if g.alphaV[cid] > T(0):
        let d = evalCell(g.alphaV[cid], if g.r0Mean[cid] > T(0): g.r0Mean[cid] else: T(1e-4))
        tauEff += ds / max(d.cPhase, 1.0)
        tauAtt += max(d.alphaAtt, 0.0) * ds
      else:
        tauEff += ds / cL
    tCur = tNext
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX; if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY; if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ; if iz < 0 or iz >= g.nz: break
  var zProbe = rhoL * cL
  let px = float64(probePos.x); let py = float64(probePos.y); let pz = float64(probePos.z)
  if px >= float64(g.bMin.x) and px <= float64(g.bMax.x) and
     py >= float64(g.bMin.y) and py <= float64(g.bMax.y) and
     pz >= float64(g.bMin.z) and pz <= float64(g.bMax.z):
    let pix = clamp(int(floor((px - float64(g.bMin.x)) / dx)), 0, g.nx - 1)
    let piy = clamp(int(floor((py - float64(g.bMin.y)) / dy)), 0, g.ny - 1)
    let piz = clamp(int(floor((pz - float64(g.bMin.z)) / dz)), 0, g.nz - 1)
    let pcid = (piz * g.ny + piy) * g.nx + pix
    if g.alphaV[pcid] > T(0):
      zProbe = evalCell(g.alphaV[pcid], if g.r0Mean[pcid] > T(0): g.r0Mean[pcid] else: T(1e-4)).zProbe
  (tauEff, exp(-clamp(tauAtt, 0.0, 700.0)), zProbe)

# ============================================================================
# Slice 36 (v1.19.0): Multi-Band Causal Acoustic Voxel Cache & Single-Pass DDA
# ============================================================================

const
  FcMaxAcousticBands* = 24

type
  FcMultiBandPathResult* = object
    nBands*: int
    tauArr*: array[FcMaxAcousticBands, float64]
    optDepth*: array[FcMaxAcousticBands, float64]
    ampTrans*: array[FcMaxAcousticBands, float64]
    zProbe*: array[FcMaxAcousticBands, float64]

  FcAcousticBandVoxelCache*[T: SomeFloat] = object
    nx*, ny*, nz*, nBands*: int
    bMin*, bMax*: FcVec3[T]
    cellActive*: seq[uint8]
    cArrBand*: seq[T]
    alphaBand*: seq[T]
    zBand*: seq[T]

func ensureFcAcousticBandVoxelCache*[T: SomeFloat](
  cache: var FcAcousticBandVoxelCache[T];
  nx, ny, nz, nBands: int;
  bMin, bMax: FcVec3[T];
) =
  let nCells = max(nx, 0) * max(ny, 0) * max(nz, 0)
  let nb = clamp(nBands, 0, FcMaxAcousticBands)
  let total = nCells * nb
  cache.nx = nx; cache.ny = ny; cache.nz = nz; cache.nBands = nb
  cache.bMin = bMin; cache.bMax = bMax
  if cache.cellActive.len != nCells: cache.cellActive.setLen(nCells)
  if cache.cArrBand.len != total: cache.cArrBand.setLen(total)
  if cache.alphaBand.len != total: cache.alphaBand.setLen(total)
  if cache.zBand.len != total: cache.zBand.setLen(total)

func ddaFcAcousticPathMultiBand*[T: SomeFloat](
  cache: FcAcousticBandVoxelCache[T];
  cL, rhoL: float64;
  srcPos, probePos: FcVec3[T];
  res: var FcMultiBandPathResult;
) =
  ## Single-pass 3D Amanatides-Woo DDA across all cached spectral bands.
  let cLSafe = max(cL, 1.0)
  let zL = max(rhoL, 1.0) * cLSafe
  let nb = cache.nBands
  res.nBands = nb
  let dxP = float64(probePos.x) - float64(srcPos.x)
  let dyP = float64(probePos.y) - float64(srcPos.y)
  let dzP = float64(probePos.z) - float64(srcPos.z)
  let dist = sqrt(dxP * dxP + dyP * dyP + dzP * dzP)
  let baseTau = dist / cLSafe
  if dist <= 1e-12 or cache.nx <= 0 or cache.ny <= 0 or cache.nz <= 0 or nb <= 0:
    for b in 0 ..< nb:
      res.tauArr[b] = baseTau; res.optDepth[b] = 0.0; res.ampTrans[b] = 1.0; res.zProbe[b] = zL
    return
  let dirX = dxP / dist; let dirY = dyP / dist; let dirZ = dzP / dist
  var tEnter = 0.0; var tExit = dist
  template clipAxis(o, d, b0, b1: float64) =
    if abs(d) < 1e-15:
      if o < b0 or o > b1:
        for b in 0 ..< nb:
          res.tauArr[b] = baseTau; res.optDepth[b] = 0.0; res.ampTrans[b] = 1.0; res.zProbe[b] = zL
        return
    else:
      var t0 = (b0 - o) / d; var t1 = (b1 - o) / d
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
  clipAxis(float64(srcPos.x), dirX, float64(cache.bMin.x), float64(cache.bMax.x))
  clipAxis(float64(srcPos.y), dirY, float64(cache.bMin.y), float64(cache.bMax.y))
  clipAxis(float64(srcPos.z), dirZ, float64(cache.bMin.z), float64(cache.bMax.z))
  if tExit <= tEnter:
    for b in 0 ..< nb:
      res.tauArr[b] = baseTau; res.optDepth[b] = 0.0; res.ampTrans[b] = 1.0; res.zProbe[b] = zL
    return
  let extTau = (tEnter + (dist - tExit)) / cLSafe
  for b in 0 ..< nb:
    res.tauArr[b] = extTau; res.optDepth[b] = 0.0; res.zProbe[b] = zL
  let dx = (float64(cache.bMax.x) - float64(cache.bMin.x)) / float64(cache.nx)
  let dy = (float64(cache.bMax.y) - float64(cache.bMin.y)) / float64(cache.ny)
  let dz = (float64(cache.bMax.z) - float64(cache.bMin.z)) / float64(cache.nz)
  let pSX = float64(srcPos.x) + dirX * (tEnter + 1e-9 * (tExit - tEnter))
  let pSY = float64(srcPos.y) + dirY * (tEnter + 1e-9 * (tExit - tEnter))
  let pSZ = float64(srcPos.z) + dirZ * (tEnter + 1e-9 * (tExit - tEnter))
  var ix = clamp(int(floor((pSX - float64(cache.bMin.x)) / dx)), 0, cache.nx - 1)
  var iy = clamp(int(floor((pSY - float64(cache.bMin.y)) / dy)), 0, cache.ny - 1)
  var iz = clamp(int(floor((pSZ - float64(cache.bMin.z)) / dz)), 0, cache.nz - 1)
  let stepX = if dirX >= 0.0: 1 else: -1
  let stepY = if dirY >= 0.0: 1 else: -1
  let stepZ = if dirZ >= 0.0: 1 else: -1
  let tDeltaX = if abs(dirX) > 1e-15: dx / abs(dirX) else: 1e30
  let tDeltaY = if abs(dirY) > 1e-15: dy / abs(dirY) else: 1e30
  let tDeltaZ = if abs(dirZ) > 1e-15: dz / abs(dirZ) else: 1e30
  var tMaxX = if abs(dirX) > 1e-15: (float64(cache.bMin.x) + float64(if stepX > 0: ix + 1 else: ix) * dx - float64(srcPos.x)) / dirX else: 1e30
  var tMaxY = if abs(dirY) > 1e-15: (float64(cache.bMin.y) + float64(if stepY > 0: iy + 1 else: iy) * dy - float64(srcPos.y)) / dirY else: 1e30
  var tMaxZ = if abs(dirZ) > 1e-15: (float64(cache.bMin.z) + float64(if stepZ > 0: iz + 1 else: iz) * dz - float64(srcPos.z)) / dirZ else: 1e30
  var tCurr = tEnter
  for _ in 0 ..< (cache.nx + cache.ny + cache.nz + 4):
    if tCurr >= tExit - 1e-12: break
    let tNext = min(min(tMaxX, tMaxY), min(tMaxZ, tExit))
    let ds = max(tNext - tCurr, 0.0)
    let cid = (iz * cache.ny + iy) * cache.nx + ix
    if cache.cellActive[cid] == 0'u8:
      let dTau = ds / cLSafe
      for b in 0 ..< nb: res.tauArr[b] += dTau
    else:
      let base = cid * nb
      for b in 0 ..< nb:
        res.tauArr[b] += ds / max(float64(cache.cArrBand[base + b]), 1.0)
        res.optDepth[b] += max(float64(cache.alphaBand[base + b]), 0.0) * ds
    tCurr = tNext
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      tMaxX += tDeltaX; ix += stepX; if ix < 0 or ix >= cache.nx: break
    elif tMaxY <= tMaxZ:
      tMaxY += tDeltaY; iy += stepY; if iy < 0 or iy >= cache.ny: break
    else:
      tMaxZ += tDeltaZ; iz += stepZ; if iz < 0 or iz >= cache.nz: break
  let px = float64(probePos.x); let py = float64(probePos.y); let pz = float64(probePos.z)
  if px >= float64(cache.bMin.x) and px <= float64(cache.bMax.x) and
     py >= float64(cache.bMin.y) and py <= float64(cache.bMax.y) and
     pz >= float64(cache.bMin.z) and pz <= float64(cache.bMax.z):
    let pix = clamp(int(floor((px - float64(cache.bMin.x)) / dx)), 0, cache.nx - 1)
    let piy = clamp(int(floor((py - float64(cache.bMin.y)) / dy)), 0, cache.ny - 1)
    let piz = clamp(int(floor((pz - float64(cache.bMin.z)) / dz)), 0, cache.nz - 1)
    let pcid = (piz * cache.ny + piy) * cache.nx + pix
    if cache.cellActive[pcid] != 0'u8:
      let pbase = pcid * nb
      for b in 0 ..< nb: res.zProbe[b] = float64(cache.zBand[pbase + b])
  for b in 0 ..< nb:
    res.ampTrans[b] = exp(-min(res.optDepth[b], 700.0))

# =============================================================================
# Slice 37 (v1.20.0): Volume-Averaged Cloud Attenuation & Folded Multi-Segment DDA
# =============================================================================

func computeMeanFcCloudBandAttenuation*[T: SomeFloat](
  cache: FcAcousticBandVoxelCache[T];
  mAttenOut: var openArray[float64];
) =
  ## Computes volume-averaged energy attenuation m_b = 2 * alpha_bar_b across
  ## all cells of the acoustic band voxel cache (zero allocations).
  let nb = min(cache.nBands, min(FcMaxAcousticBands, mAttenOut.len))
  for b in 0 ..< nb:
    mAttenOut[b] = 0.0
  let nCells = cache.nx * cache.ny * cache.nz
  if nCells <= 0 or nb <= 0:
    return
  for cid in 0 ..< nCells:
    if cache.cellActive[cid] != 0'u8:
      let base = cid * cache.nBands
      for b in 0 ..< nb:
        mAttenOut[b] += max(float64(cache.alphaBand[base + b]), 0.0)
  let scale = 2.0 / float64(nCells)
  for b in 0 ..< nb:
    mAttenOut[b] *= scale

func ddaFcAcousticPathMultiSegment*[T: SomeFloat](
  cache: FcAcousticBandVoxelCache[T];
  cL, rhoL: float64;
  pts: openArray[FcVec3[T]];
  nPts: int;
  res: var FcMultiBandPathResult;
) =
  ## Marches a piecewise-linear interior reflection path pts[0] -> pts[1] -> ... -> pts[nPts-1]
  ## through the heterogeneous multi-band bubble-cloud voxel cache, summing arrival
  ## times and optical depths across all legs and sampling zProbe at pts[nPts-1].
  let cLSafe = max(cL, 1.0)
  let zL = max(rhoL, 1.0) * cLSafe
  let nb = min(cache.nBands, FcMaxAcousticBands)
  res.nBands = nb
  for b in 0 ..< nb:
    res.tauArr[b] = 0.0
    res.optDepth[b] = 0.0
    res.ampTrans[b] = 1.0
    res.zProbe[b] = zL
  let nUse = min(nPts, pts.len)
  if nUse < 2 or nb <= 0:
    return
  var legRes: FcMultiBandPathResult
  for k in 0 ..< (nUse - 1):
    ddaFcAcousticPathMultiBand(cache, cLSafe, rhoL, pts[k], pts[k + 1], legRes)
    for b in 0 ..< nb:
      res.tauArr[b] += legRes.tauArr[b]
      res.optDepth[b] += legRes.optDepth[b]
      if k == nUse - 2:
        res.zProbe[b] = legRes.zProbe[b]
  for b in 0 ..< nb:
    res.ampTrans[b] = exp(-min(res.optDepth[b], 700.0))

# Slice 38 (v1.21.0): elastic-wall vibro-acoustic coupling helpers
func fcPanelRadiatedSelDensity*(rhoF, cF, stepRadiatedEnergy, volume: float64): float64 {.inline.} =
  ## Converts a panel's radiated energy increment into an equivalent diffuse
  ## sound-exposure energy density increment: rho*c^2 * E_rad / V.
  if volume <= 0.0 or stepRadiatedEnergy <= 0.0:
    return 0.0
  rhoF * cF * cF * stepRadiatedEnergy / volume

func fcMonopolePanelPressure*(rhoF, volumeAccel, dist, rMin: float64): float64 {.inline.} =
  ## Baffled (half-space) monopole pressure p = rho * Qddot / (2*pi*r).
  rhoF * volumeAccel / (2.0 * PI * max(dist, max(rMin, 1e-9)))

func computeMeanFcCloudBandAttenuationArrays*[T: SomeFloat](
  nx, ny, nz, nBands: int;
  cellActive: openArray[uint8];
  alphaBand: openArray[T];
  mAttenOut: var openArray[float64];
) =
  ## Array-based volume-averaged energy attenuation m_b = 2 * alpha_bar_b (zero allocations).
  let nb = min(nBands, min(FcMaxAcousticBands, mAttenOut.len))
  for b in 0 ..< nb:
    mAttenOut[b] = 0.0
  let nCells = nx * ny * nz
  if nCells <= 0 or nb <= 0:
    return
  for cid in 0 ..< nCells:
    if cellActive[cid] != 0'u8:
      let base = cid * nBands
      for b in 0 ..< nb:
        mAttenOut[b] += max(float64(alphaBand[base + b]), 0.0)
  let scale = 2.0 / float64(nCells)
  for b in 0 ..< nb:
    mAttenOut[b] *= scale
