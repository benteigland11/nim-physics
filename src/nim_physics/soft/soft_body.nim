## Layer 5: Local-Origin Soft-Body State & Lifecycle parameterized over `T: SomeFloat`.
##
## Stores vertex positions relative to `origin` (Jolt/XPBD local-origin convention)
## so simulations at 1e6+ m world coordinates preserve full float32/float64 precision.

import std/[math, algorithm]
import ../math/[vec3, mat3, aabb]
import ../determinism
import ../collision/broadphase
import ../parallel/hypergraph_color
import ../fluid/rheology
import ./mesh
import ./spatial_hash
import ./constraints
import ./xpbd_simd

type
  SoftBody*[T: SomeFloat] = object
    origin*: Vec3[T]
    localPos*: seq[Vec3[T]]
    prevLocalPos*: seq[Vec3[T]]
    vel*: seq[Vec3[T]]
    invMass*: seq[T]
    extAccel*: seq[Vec3[T]]
    vertexRadius*: T
    tets*: seq[TetRest[T]]
    edges*: seq[EdgeConstraint[T]]
    hinges*: seq[HingeConstraint[T]]
    lra*: seq[LraConstraint[T]]
    snhMu*: T
    snhLambda*: T
    snhGamma*: T
    tetColors*: HypergraphColorResult
    edgeColors*: HypergraphColorResult
    hingeColors*: HypergraphColorResult
    tris*: seq[array[3, int32]]
    surfEdges*: seq[array[2, int32]]
    tetWide4*: seq[TetRestWide4[T]]
    tetWide4ColorOffsets*: seq[int32]
    tetWide4TailStart*: seq[int32]
    tetWide4Dirty*: bool
    colorsDirty*: bool
    scratch*: SoftScratch[T]

  CcdVfHit*[T: SomeFloat] = object
    vi*: int32
    ti*: int32
    normal*: Vec3[T]
    bary*: array[3, T]

  CcdEeHit*[T: SomeFloat] = object
    pair*: BodyPair
    normal*: Vec3[T]
    s*: T
    t*: T

  SoftScratch*[T: SomeFloat] = object
    penAccum*: seq[T]
    penNormal*: seq[Vec3[T]]
    penMu*: seq[T]
    shGrid*: SpatialHash3D[T]
    shPairs*: seq[SpatialHashPair]
    shInitialized*: bool
    shCellSize*: T
    triBvh*: DynamicBvh[T]
    edgeBvh*: DynamicBvh[T]
    triProxies*: seq[ProxyId]
    edgeProxies*: seq[ProxyId]
    ccdBvhReady*: bool
    ccdBvhStack*: seq[int32]
    ccdTriCandidates*: seq[int32]
    ccdEdgePairs*: seq[BodyPair]
    ccdVfHits*: seq[CcdVfHit[T]]
    ccdVfRadixBuf*: seq[CcdVfHit[T]]
    ccdEeHits*: seq[CcdEeHit[T]]
    ccdEdgeRadixBuf*: seq[BodyPair]
    ccdThreadVfHits*: seq[seq[CcdVfHit[T]]]
    ccdThreadBvhStacks*: seq[seq[int32]]
    ccdThreadTriCands*: seq[seq[int32]]
    ccdThreadEdgePairs*: seq[seq[BodyPair]]
    ccdThreadEeHits*: seq[seq[CcdEeHit[T]]]

func vertexCount*[T: SomeFloat](sb: SoftBody[T]): int {.inline.} =
  sb.localPos.len

func worldPos*[T: SomeFloat](sb: SoftBody[T]; idx: int): Vec3[T] {.inline.} =
  sb.origin + sb.localPos[idx]

proc setWorldPos*[T: SomeFloat](sb: var SoftBody[T]; idx: int; p: Vec3[T]) {.inline.} =
  let lp = p - sb.origin
  sb.localPos[idx] = lp
  sb.prevLocalPos[idx] = lp

proc pinVertex*[T: SomeFloat](sb: var SoftBody[T]; idx: int) {.inline.} =
  sb.invMass[idx] = T(0)
  sb.vel[idx] = zeroVec3[T]()
  sb.colorsDirty = true

proc ensureColors*[T: SomeFloat](
  sb: var SoftBody[T];
  order: HypergraphOrder = coLargestFirst;
) =
  ## Computes vertex-disjoint hypergraph colorings for tets, edges, and hinges
  ## (masking pinned vertices with invMass <= 0 as -1 so they do not serialize buckets).
  if not sb.colorsDirty and
     sb.tetColors.colorOf.len == sb.tets.len and
     sb.edgeColors.colorOf.len == sb.edges.len and
     sb.hingeColors.colorOf.len == sb.hinges.len:
    return
  let n = sb.localPos.len
  template maskVert(v: int32): int32 =
    if int(v) >= 0 and int(v) < n and sb.invMass[int(v)] > T(0): v else: -1'i32

  if sb.tets.len > 0:
    var tetArr = newSeq[array[4, int32]](sb.tets.len)
    for i in 0 ..< sb.tets.len:
      tetArr[i] = [
        maskVert(sb.tets[i].v[0]),
        maskVert(sb.tets[i].v[1]),
        maskVert(sb.tets[i].v[2]),
        maskVert(sb.tets[i].v[3]),
      ]
    let csr = buildCsrFromFixedArity(tetArr)
    sb.tetColors = colorHypergraph(n, csr.offsets, csr.vertices, order)
  else:
    sb.tetColors = HypergraphColorResult()

  if sb.edges.len > 0:
    var edgeArr = newSeq[array[2, int32]](sb.edges.len)
    for i in 0 ..< sb.edges.len:
      edgeArr[i] = [maskVert(sb.edges[i].a), maskVert(sb.edges[i].b)]
    let csr = buildCsrFromFixedArity(edgeArr)
    sb.edgeColors = colorHypergraph(n, csr.offsets, csr.vertices, order)
  else:
    sb.edgeColors = HypergraphColorResult()

  if sb.hinges.len > 0:
    var hingeArr = newSeq[array[4, int32]](sb.hinges.len)
    for i in 0 ..< sb.hinges.len:
      hingeArr[i] = [
        maskVert(sb.hinges[i].p0),
        maskVert(sb.hinges[i].p1),
        maskVert(sb.hinges[i].p2),
        maskVert(sb.hinges[i].p3),
      ]
    let csr = buildCsrFromFixedArity(hingeArr)
    sb.hingeColors = colorHypergraph(n, csr.offsets, csr.vertices, order)
  else:
    sb.hingeColors = HypergraphColorResult()

  sb.colorsDirty = false
  sb.tetWide4Dirty = true

proc extractCanonicalSurfaceEdges*(tris: openArray[array[3, int32]]): seq[array[2, int32]] =
  ## Extracts deduplicated canonical surface edges (a < b) sorted lexicographically.
  if tris.len == 0:
    return @[]
  var raw = newSeqOfCap[array[2, int32]](tris.len * 3)
  for tri in tris:
    for k in 0 .. 2:
      let u = tri[k]
      let v = tri[(k + 1) mod 3]
      if u < v: raw.add([u, v])
      elif v < u: raw.add([v, u])
  raw.sort(proc(x, y: array[2, int32]): int =
    if x[0] != y[0]: cmp(x[0], y[0]) else: cmp(x[1], y[1])
  )
  result = newSeqOfCap[array[2, int32]](raw.len)
  for e in raw:
    if result.len == 0 or result[^1] != e:
      result.add(e)

proc setSurfaceTopology*[T: SomeFloat](
  sb: var SoftBody[T];
  tris: openArray[array[3, int32]];
) =
  ## Sets surface triangle topology and rebuilds canonical deduplicated surface edges.
  sb.tris = @tris
  sb.surfEdges = extractCanonicalSurfaceEdges(tris)
  sb.scratch.ccdBvhReady = false

proc packTetColorsWide4*[T: SomeFloat](sb: var SoftBody[T]) =
  ## Packs 4-tet AoSoA Wide-4 chunks aligned to sb.tetColors buckets when dirty.
  sb.ensureColors()
  if not sb.tetWide4Dirty and
     sb.tetWide4ColorOffsets.len == sb.tetColors.buckets.len + 1:
    return
  packTetBucketsWide4(
    sb.tets,
    sb.tetColors,
    sb.tetWide4,
    sb.tetWide4ColorOffsets,
    sb.tetWide4TailStart,
  )
  sb.tetWide4Dirty = false

proc clearExtAccel*[T: SomeFloat](sb: var SoftBody[T]) {.inline.} =
  for i in 0 ..< sb.extAccel.len:
    sb.extAccel[i] = zeroVec3[T]()

proc initTetSoftBody*[T: SomeFloat](
  mesh: TetMesh[T];
  density, youngsModulus, poissonRatio: T;
  vertexRadius: T = T(0.01);
): SoftBody[T] =
  ## Initializes a Stable Neo-Hookean tetrahedral soft body in local-origin coordinates.
  ## Computes centroid as initial `origin` for maximum floating-point precision.
  let n = mesh.verts.len
  doAssert n > 0 and mesh.tets.len > 0, "initTetSoftBody requires non-empty TetMesh"
  var centroid = zeroVec3[T]()
  for p in mesh.verts:
    centroid = centroid + p
  centroid = centroid * (T(1) / T(n))

  let (mu, lamEff, gamma) = lameParams(youngsModulus, poissonRatio)
  result.origin = centroid
  result.localPos = newSeq[Vec3[T]](n)
  result.prevLocalPos = newSeq[Vec3[T]](n)
  result.vel = newSeq[Vec3[T]](n)
  result.invMass = newSeq[T](n)
  result.extAccel = newSeq[Vec3[T]](n)
  result.vertexRadius = max(T(0), vertexRadius)
  result.snhMu = mu
  result.snhLambda = lamEff
  result.snhGamma = gamma

  for i in 0 ..< n:
    let lp = mesh.verts[i] - centroid
    result.localPos[i] = lp
    result.prevLocalPos[i] = lp

  var massAccum = newSeq[T](n)
  result.tets = newSeqOfCap[TetRest[T]](mesh.tets.len)
  for t in mesh.tets:
    let x0 = result.localPos[t[0]]
    let dm = mat3FromColumns(
      result.localPos[t[1]] - x0,
      result.localPos[t[2]] - x0,
      result.localPos[t[3]] - x0,
    )
    let vol = determinant(dm) / T(6)
    doAssert vol > T(0), "initTetSoftBody requires positively oriented non-degenerate tetrahedra"
    let tetMass = vol * density
    for k in 0 .. 3:
      massAccum[t[k]] += tetMass * T(0.25)
    result.tets.add TetRest[T](
      v: t,
      dmInv: inverse(dm),
      restVol: vol,
      alphaD: T(1) / (mu * vol),
      alphaH: T(1) / (lamEff * vol),
    )

  for i in 0 ..< n:
    if massAccum[i] > T(0):
      result.invMass[i] = T(1) / massAccum[i]

proc initClothSoftBody*[T: SomeFloat](
  mesh: ClothMesh[T];
  arealDensity: T;
  stretchCompliance: T = T(0);
  bendCompliance: T = T(1e-3);
  vertexRadius: T = T(0.01);
): SoftBody[T] =
  ## Initializes a cloth soft body with edge distance and interior hinge bending constraints.
  let n = mesh.verts.len
  doAssert n > 0 and mesh.tris.len > 0, "initClothSoftBody requires non-empty ClothMesh"
  var centroid = zeroVec3[T]()
  for p in mesh.verts:
    centroid = centroid + p
  centroid = centroid * (T(1) / T(n))

  result.origin = centroid
  result.localPos = newSeq[Vec3[T]](n)
  result.prevLocalPos = newSeq[Vec3[T]](n)
  result.vel = newSeq[Vec3[T]](n)
  result.invMass = newSeq[T](n)
  result.extAccel = newSeq[Vec3[T]](n)
  result.vertexRadius = max(T(0), vertexRadius)

  for i in 0 ..< n:
    let lp = mesh.verts[i] - centroid
    result.localPos[i] = lp
    result.prevLocalPos[i] = lp

  var massAccum = newSeq[T](n)
  for tri in mesh.tris:
    let p0 = result.localPos[tri[0]]
    let p1 = result.localPos[tri[1]]
    let p2 = result.localPos[tri[2]]
    let area = T(0.5) * length(cross(p1 - p0, p2 - p0))
    let triMass = area * arealDensity
    for k in 0 .. 2:
      massAccum[tri[k]] += triMass / T(3)

  for i in 0 ..< n:
    if massAccum[i] > T(0):
      result.invMass[i] = T(1) / massAccum[i]

  let (edges, hinges) = extractClothConstraints(mesh, stretchCompliance, bendCompliance)
  result.edges = edges
  result.hinges = hinges
  result.tris = mesh.tris
  result.surfEdges = extractCanonicalSurfaceEdges(mesh.tris)

proc recenterOrigin*[T: SomeFloat](sb: var SoftBody[T]) =
  ## Shifts `origin` to the current world centroid and adjusts `localPos` / `prevLocalPos`
  ## identically so world positions are preserved while local coordinates stay near zero.
  let n = sb.localPos.len
  if n == 0:
    return
  var mean = zeroVec3[T]()
  for p in sb.localPos:
    mean = mean + p
  mean = mean * (T(1) / T(n))
  sb.origin = sb.origin + mean
  for i in 0 ..< n:
    sb.localPos[i] = sb.localPos[i] - mean
    sb.prevLocalPos[i] = sb.prevLocalPos[i] - mean

func computeWorldAabb*[T: SomeFloat](sb: SoftBody[T]; pad: T = T(0)): Aabb[T] =
  let n = sb.localPos.len
  if n == 0:
    return aabb(sb.origin, sb.origin)
  let r = sb.vertexRadius + pad
  let rVec = vec3(r, r, r)
  var lo = sb.origin + sb.localPos[0]
  var hi = lo
  for i in 1 ..< n:
    let p = sb.origin + sb.localPos[i]
    lo = vec3(min(lo.x, p.x), min(lo.y, p.y), min(lo.z, p.z))
    hi = vec3(max(hi.x, p.x), max(hi.y, p.y), max(hi.z, p.z))
  aabb(lo - rVec, hi + rVec)

func totalVolume*[T: SomeFloat](sb: SoftBody[T]): T =
  result = T(0)
  for t in sb.tets:
    result += tetVolume(
      sb.localPos[t.v[0]],
      sb.localPos[t.v[1]],
      sb.localPos[t.v[2]],
      sb.localPos[t.v[3]],
    )

func hashSoftBody*[T: SomeFloat](sb: SoftBody[T]): uint64 =
  ## Deterministic 64-bit FNV-1a digest of soft-body state (origin, localPos, vel).
  var sh = initStateHasher()
  sh.update(sb.origin)
  for p in sb.localPos:
    sh.update(p)
  for v in sb.vel:
    sh.update(v)
  sh.finish()

func evalSoftBodyRefStrainEnergy*[T: SomeFloat](sb: SoftBody[T]): T =
  ## Reference Stable Neo-Hookean elastic strain energy W_0(F) at phi = 1, with W_0(I) = 0.
  let mu0 = sb.snhMu
  let lam0 = sb.snhLambda
  let gamma = sb.snhGamma
  if mu0 <= T(0) or lam0 <= T(0):
    return T(0)
  let restShift = mu0 * (T(3) + mu0 / lam0)
  var total = T(0)
  for i in 0 ..< sb.tets.len:
    let tet = sb.tets[i]
    let x0 = sb.localPos[tet.v[0]]
    let ds = mat3FromColumns(
      sb.localPos[tet.v[1]] - x0,
      sb.localPos[tet.v[2]] - x0,
      sb.localPos[tet.v[3]] - x0,
    )
    let f = ds * tet.dmInv
    let fSq = lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2))
    let dH = determinant(f) - gamma
    let eTet = T(0.5) * tet.restVol * (mu0 * fSq + lam0 * dH * dH - restShift)
    if eTet > T(0):
      total += eTet
  total

func computeSnhStrainSummary*[T: SomeFloat](sb: SoftBody[T]): SnhStrainSummary =
  ## Centered float64-accumulated volume-weighted SNH deformation invariants for O(1)
  ## Helmholtz thermoelastic evaluation inside the monolithic thermal PCG.
  for i in 0 ..< sb.tets.len:
    let tet = sb.tets[i]
    let x0 = sb.localPos[tet.v[0]]
    let ds = mat3FromColumns(
      sb.localPos[tet.v[1]] - x0,
      sb.localPos[tet.v[2]] - x0,
      sb.localPos[tet.v[3]] - x0,
    )
    let f = ds * tet.dmInv
    let f0 = f.col(0); let f1 = f.col(1); let f2 = f.col(2)
    let c0x = float64(f0.x); let c0y = float64(f0.y); let c0z = float64(f0.z)
    let c1x = float64(f1.x); let c1y = float64(f1.y); let c1z = float64(f1.z)
    let c2x = float64(f2.x); let c2y = float64(f2.y); let c2z = float64(f2.z)
    let fSq = (c0x*c0x + c0y*c0y + c0z*c0z) + (c1x*c1x + c1y*c1y + c1z*c1z) + (c2x*c2x + c2y*c2y + c2z*c2z)
    let detF =
      c0x * (c1y * c2z - c1z * c2y) -
      c1x * (c0y * c2z - c0z * c2y) +
      c2x * (c0y * c1z - c0z * c1y)
    let v0 = float64(tet.restVol)
    let dJ = detF - 1.0
    result.sumVolDF += v0 * (fSq - 3.0)
    result.sumVolDJ1 += v0 * dJ
    result.sumVolDJ2 += v0 * dJ * dJ
    result.totalVol += v0
