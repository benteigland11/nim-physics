## Layer 5: Soft-Body Mesh Topology & Builders parameterized over `T: SomeFloat`.
##
## Provides:
## - Tetrahedral mesh builder (`boxTetMesh`: 5-tet alternating Kuhn default, 6-tet option)
## - Cloth grid builder (`clothGrid`: alternating diagonals for isotropic stretch/bend)
## - Exact winding / degeneracy validation (`validateTetMesh`)
## - Isometric bending rank-1 cotangent vector computation (`computeIsometricQ`, Bergou et al. 2006)
## - Deterministic edge and interior hinge extraction

import std/[math, algorithm, tables]
import ../math/[vec3, mat3]

type
  TetMesh*[T: SomeFloat] = object
    verts*: seq[Vec3[T]]
    tets*: seq[array[4, int32]]

  ClothMesh*[T: SomeFloat] = object
    verts*: seq[Vec3[T]]
    tris*: seq[array[3, int32]]

  EdgeConstraint*[T: SomeFloat] = object
    a*, b*: int32
    restLen*: T
    compliance*: T

  HingeConstraint*[T: SomeFloat] = object
    ## Shared edge (p0, p1), opposite vertices p2 (tri 0) and p3 (tri 1).
    p0*, p1*, p2*, p3*: int32
    restAngle*: T
    compliance*: T
    isoK*: array[4, T]
    isoScale*: T
    isoValid*: bool

  LraConstraint*[T: SomeFloat] = object
    ## Long-Range Attachment tether from pinned anchor vertex to free vertex.
    anchor*, vertex*: int32
    maxDist*: T

  TetMeshValidation* = object
    valid*: bool
    tetCount*: int
    invertedCount*: int
    degenerateCount*: int
    minVolume*: float64
    totalVolume*: float64

func signedSixVol*[T: SomeFloat](a, b, c, d: Vec3[T]): T {.inline.} =
  dot(b - a, cross(c - a, d - a))

func tetVolume*[T: SomeFloat](a, b, c, d: Vec3[T]): T {.inline.} =
  signedSixVol(a, b, c, d) / T(6)

func gridVid(i, j, k, nx, ny: int): int32 {.inline.} =
  int32(i + (nx + 1) * (j + (ny + 1) * k))

proc boxTetMesh*[T: SomeFloat](
  nx, ny, nz: int;
  size: Vec3[T];
  origin: Vec3[T] = zeroVec3[T]();
  sixTet: bool = false;
): TetMesh[T] =
  ## Builds a positively oriented tetrahedral mesh filling [origin, origin + size].
  ## Defaults to the parity-alternating 5-tet Kuhn subdivision (minimum tet count,
  ## guaranteed conforming diagonal faces). Set `sixTet = true` for 6-tet Freudenthal.
  doAssert nx >= 1 and ny >= 1 and nz >= 1, "boxTetMesh requires nx, ny, nz >= 1"
  result.verts = newSeqOfCap[Vec3[T]]((nx + 1) * (ny + 1) * (nz + 1))
  for k in 0 .. nz:
    for j in 0 .. ny:
      for i in 0 .. nx:
        result.verts.add origin + vec3(
          size.x * T(i) / T(nx),
          size.y * T(j) / T(ny),
          size.z * T(k) / T(nz),
        )
  let tetsPerCell = if sixTet: 6 else: 5
  result.tets = newSeqOfCap[array[4, int32]](nx * ny * nz * tetsPerCell)
  for k in 0 ..< nz:
    for j in 0 ..< ny:
      for i in 0 ..< nx:
        let
          c000 = gridVid(i, j, k, nx, ny)
          c100 = gridVid(i + 1, j, k, nx, ny)
          c010 = gridVid(i, j + 1, k, nx, ny)
          c110 = gridVid(i + 1, j + 1, k, nx, ny)
          c001 = gridVid(i, j, k + 1, nx, ny)
          c101 = gridVid(i + 1, j, k + 1, nx, ny)
          c011 = gridVid(i, j + 1, k + 1, nx, ny)
          c111 = gridVid(i + 1, j + 1, k + 1, nx, ny)
        if sixTet:
          # Freudenthal 6-tet decomposition along main diagonal c000 -> c111
          result.tets.add [c000, c100, c110, c111]
          result.tets.add [c000, c110, c010, c111]
          result.tets.add [c000, c010, c011, c111]
          result.tets.add [c000, c011, c001, c111]
          result.tets.add [c000, c001, c101, c111]
          result.tets.add [c000, c101, c100, c111]
        elif ((i + j + k) and 1) == 0:
          result.tets.add [c000, c100, c010, c001]
          result.tets.add [c110, c100, c111, c010]
          result.tets.add [c101, c100, c001, c111]
          result.tets.add [c011, c010, c111, c001]
          result.tets.add [c100, c010, c111, c001]
        else:
          result.tets.add [c100, c110, c000, c101]
          result.tets.add [c010, c000, c110, c011]
          result.tets.add [c001, c000, c101, c011]
          result.tets.add [c111, c110, c011, c101]
          result.tets.add [c000, c110, c011, c101]

  for t in mitems(result.tets):
    if signedSixVol(result.verts[t[0]], result.verts[t[1]], result.verts[t[2]], result.verts[t[3]]) < T(0):
      swap(t[2], t[3])

proc validateTetMesh*[T: SomeFloat](m: TetMesh[T]; minVolEps: float64 = 1e-12): TetMeshValidation =
  result.tetCount = m.tets.len
  result.minVolume = high(float64)
  result.totalVolume = 0.0
  result.valid = m.tets.len > 0
  let nVerts = m.verts.len
  for t in m.tets:
    if t[0] < 0 or t[1] < 0 or t[2] < 0 or t[3] < 0 or
       int(t[0]) >= nVerts or int(t[1]) >= nVerts or int(t[2]) >= nVerts or int(t[3]) >= nVerts:
      result.valid = false
      inc result.degenerateCount
      continue
    let v = float64(tetVolume(m.verts[t[0]], m.verts[t[1]], m.verts[t[2]], m.verts[t[3]]))
    if v < result.minVolume:
      result.minVolume = v
    result.totalVolume += v
    if v < -minVolEps:
      inc result.invertedCount
      result.valid = false
    elif abs(v) <= minVolEps:
      inc result.degenerateCount
      result.valid = false
  if m.tets.len == 0:
    result.minVolume = 0.0

proc clothGrid*[T: SomeFloat](
  nx, nz: int;
  width, depth: T;
  origin: Vec3[T] = zeroVec3[T]();
): ClothMesh[T] =
  ## Builds a flat XZ cloth triangle mesh with alternating diagonals.
  doAssert nx >= 1 and nz >= 1, "clothGrid requires nx, nz >= 1"
  result.verts = newSeqOfCap[Vec3[T]]((nx + 1) * (nz + 1))
  for j in 0 .. nz:
    for i in 0 .. nx:
      result.verts.add origin + vec3(
        width * T(i) / T(nx),
        T(0),
        depth * T(j) / T(nz),
      )
  result.tris = newSeqOfCap[array[3, int32]](nx * nz * 2)
  for j in 0 ..< nz:
    for i in 0 ..< nx:
      let
        a = int32(i + (nx + 1) * j)
        b = int32(i + 1 + (nx + 1) * j)
        c = int32(i + 1 + (nx + 1) * (j + 1))
        d = int32(i + (nx + 1) * (j + 1))
      if ((i + j) and 1) == 0:
        result.tris.add [a, b, c]
        result.tris.add [a, c, d]
      else:
        result.tris.add [a, b, d]
        result.tris.add [b, c, d]

func cotAngle[T: SomeFloat](u, v: Vec3[T]): tuple[ok: bool, val: T] {.inline.} =
  let sinLen = length(cross(u, v))
  if sinLen <= T(1e-18):
    return (false, T(0))
  (true, dot(u, v) / sinLen)

func computeIsometricQ*[T: SomeFloat](
  p0, p1, p2, p3: Vec3[T]
): tuple[valid: bool, k: array[4, T], scale: T] =
  ## Computes Bergou et al. (2006) rank-1 isometric bending stencil for flat-rest cloth.
  ## Shared edge is (p0, p1); opposite wing vertices are p2 and p3.
  ## Energy E = 1/2 * scale^2 * ||sum_j k[j] * x_j||^2, where scale = sqrt(3 / (2 * (A0 + A1))).
  let
    e0 = p1 - p0
    e1 = p2 - p0
    e2 = p3 - p0
    e3 = p2 - p1
    e4 = p3 - p1
    area0 = T(0.5) * length(cross(e0, e1))
    area1 = T(0.5) * length(cross(e0, e2))
    areaSum = area0 + area1
  if areaSum <= T(1e-18):
    return (false, [T(0), T(0), T(0), T(0)], T(0))
  let
    (ok01, c01) = cotAngle(e0, e1)
    (ok02, c02) = cotAngle(e0, e2)
    (ok03, c03) = cotAngle(-e0, e3)
    (ok04, c04) = cotAngle(-e0, e4)
  if not (ok01 and ok02 and ok03 and ok04):
    return (false, [T(0), T(0), T(0), T(0)], T(0))
  let k = [
    c03 + c04,
    c01 + c02,
    -(c01 + c03),
    -(c02 + c04),
  ]
  let scale = sqrt(T(3) / (T(2) * areaSum))
  (true, k, scale)

func edgeKey(a, b: int32): (int32, int32) {.inline.} =
  if a < b: (a, b) else: (b, a)

func signedDihedralRestAngle[T: SomeFloat](p0, p1, p2, p3: Vec3[T]): T =
  let e = p1 - p0
  let eLenSq = lengthSq(e)
  if eLenSq <= T(1e-24): return T(0)
  let eHat = e * (T(1) / sqrt(eLenSq))
  let n1 = cross(e, p2 - p0)
  let n2 = cross(p3 - p0, e)
  let n1Sq = lengthSq(n1)
  let n2Sq = lengthSq(n2)
  if n1Sq <= T(1e-24) or n2Sq <= T(1e-24): return T(0)
  let n1Hat = n1 * (T(1) / sqrt(n1Sq))
  let n2Hat = n2 * (T(1) / sqrt(n2Sq))
  arctan2(dot(cross(n1Hat, n2Hat), eHat), dot(n1Hat, n2Hat))

proc extractClothConstraints*[T: SomeFloat](
  m: ClothMesh[T];
  stretchCompliance: T = T(0);
  bendCompliance: T = T(1e-3);
): tuple[edges: seq[EdgeConstraint[T]], hinges: seq[HingeConstraint[T]]] =
  ## Deterministically extracts unique triangle edges and interior hinges sorted by (a, b).
  var edgeMap = initTable[(int32, int32), seq[int32]]()
  for t in m.tris:
    for k in 0 .. 2:
      let a = t[k]
      let b = t[(k + 1) mod 3]
      let opp = t[(k + 2) mod 3]
      edgeMap.mgetOrPut(edgeKey(a, b), @[]).add opp

  var keys = newSeqOfCap[(int32, int32)](edgeMap.len)
  for k in edgeMap.keys:
    keys.add k
  keys.sort()

  result.edges = newSeqOfCap[EdgeConstraint[T]](keys.len)
  result.hinges = @[]
  for k in keys:
    let (a, b) = k
    let restLen = length(m.verts[b] - m.verts[a])
    result.edges.add EdgeConstraint[T](
      a: a,
      b: b,
      restLen: restLen,
      compliance: stretchCompliance,
    )
    let opps = edgeMap[k]
    if opps.len == 2:
      let c = opps[0]
      let d = opps[1]
      let p0 = m.verts[a]
      let p1 = m.verts[b]
      let p2 = m.verts[c]
      let p3 = m.verts[d]
      let iso = computeIsometricQ(p0, p1, p2, p3)
      let restAng = signedDihedralRestAngle(p0, p1, p2, p3)
      result.hinges.add HingeConstraint[T](
        p0: a,
        p1: b,
        p2: c,
        p3: d,
        restAngle: restAng,
        compliance: bendCompliance,
        isoK: iso.k,
        isoScale: iso.scale,
        isoValid: iso.valid,
      )
