## Zero-dependency generic 3D convex polyhedron half-space clipping, bounded 3D
## Voronoi fragmentation, exact Kallay signed-tetrahedron mass/inertia properties
## with principal-axis diagonalization, Griffith fracture surface energy, and
## 6-DoF zero-momentum blast projection.
##
## Parameterized over `T: SomeFloat` (`float32` and `float64`).

import std/[math, algorithm, tables]

type
  CfVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  CfQuat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  CfPolyFace* = object
    verts*: seq[int32]

  CfConvexPolyhedron*[T: SomeFloat] = object
    vertices*: seq[CfVec3[T]]
    faces*: seq[CfPolyFace]

  CfSeedMode* = enum
    cfsmUniform
    cfsmImpactRadial
    cfsmPlaneSlice

  CfVoronoiConfig*[T: SomeFloat] = object
    seedMode*: CfSeedMode
    fragmentCount*: int
    seed*: uint64
    impactLocal*: CfVec3[T]
    radialPower*: T
    radialFraction*: T
    sliceNormal*: CfVec3[T]
    density*: T
    minFragmentVolume*: T
    skinInset*: T

  CfMassProps*[T: SomeFloat] = object
    volume*: T
    mass*: T
    surfaceArea*: T
    com*: CfVec3[T]
    inertiaCom*: array[9, T]
    principalInertia*: CfVec3[T]
    principalRot*: CfQuat[T]

  CfFragment*[T: SomeFloat] = object
    poly*: CfConvexPolyhedron[T]
    hullTris*: seq[array[3, int32]]
    mass*: T
    volume*: T
    surfaceArea*: T
    localCom*: CfVec3[T]
    principalInertia*: CfVec3[T]
    principalRot*: CfQuat[T]

  CfFractureResult*[T: SomeFloat] = object
    fragments*: seq[CfFragment[T]]
    totalMass*: T
    totalVolume*: T
    crackArea*: T
    parentArea*: T

# ---------------------------------------------------------------------------
# Basic 3D Math Helpers
# ---------------------------------------------------------------------------

func cfVec3*[T: SomeFloat](x, y, z: T): CfVec3[T] {.inline.} =
  CfVec3[T](x: x, y: y, z: z)

func cfZeroVec3*[T: SomeFloat](): CfVec3[T] {.inline.} =
  CfVec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: CfVec3[T]): CfVec3[T] {.inline.} =
  CfVec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: CfVec3[T]): CfVec3[T] {.inline.} =
  CfVec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `-`*[T: SomeFloat](a: CfVec3[T]): CfVec3[T] {.inline.} =
  CfVec3[T](x: -a.x, y: -a.y, z: -a.z)

func `*`*[T: SomeFloat](a: CfVec3[T]; s: T): CfVec3[T] {.inline.} =
  CfVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func `*`*[T: SomeFloat](s: T; a: CfVec3[T]): CfVec3[T] {.inline.} =
  CfVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func cfDot*[T: SomeFloat](a, b: CfVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cfCross*[T: SomeFloat](a, b: CfVec3[T]): CfVec3[T] {.inline.} =
  CfVec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func cfLengthSq*[T: SomeFloat](a: CfVec3[T]): T {.inline.} =
  cfDot(a, a)

func cfLength*[T: SomeFloat](a: CfVec3[T]): T {.inline.} =
  sqrt(cfLengthSq(a))

func cfEps*[T: SomeFloat](): T {.inline.} =
  when T is float32: T(1e-6)
  else: T(1e-12)

func cfTryNormalize*[T: SomeFloat](a: CfVec3[T]): tuple[v: CfVec3[T], ok: bool] {.inline.} =
  let l2 = cfLengthSq(a)
  let tiny = when T is float32: T(1e-12) else: T(1e-24)
  if l2 > tiny:
    let invL = T(1) / sqrt(l2)
    (a * invL, true)
  else:
    (cfZeroVec3[T](), false)

func cfIdentityQuat*[T: SomeFloat](): CfQuat[T] {.inline.} =
  CfQuat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func cfNormalizeQuat*[T: SomeFloat](q: CfQuat[T]): CfQuat[T] {.inline.} =
  let n2 = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w
  if n2 <= T(0):
    return cfIdentityQuat[T]()
  let invN = T(1) / sqrt(n2)
  CfQuat[T](x: q.x * invN, y: q.y * invN, z: q.z * invN, w: q.w * invN)

func cfConjugateQuat*[T: SomeFloat](q: CfQuat[T]): CfQuat[T] {.inline.} =
  CfQuat[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)

func cfMulQuat*[T: SomeFloat](a, b: CfQuat[T]): CfQuat[T] {.inline.} =
  CfQuat[T](
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
  )

func cfRotateVec*[T: SomeFloat](q: CfQuat[T]; v: CfVec3[T]): CfVec3[T] {.inline.} =
  let qv = cfVec3(q.x, q.y, q.z)
  let t = cfCross(qv, v) * T(2)
  v + t * q.w + cfCross(qv, t)

func cfDuffOnb*[T: SomeFloat](n: CfVec3[T]): tuple[t1, t2: CfVec3[T]] {.inline.} =
  ## Duff et al. (2017) branchless orthonormal basis with right-handed orientation
  ## satisfying dot(cross(t1, t2), n) > 0.
  let s = if n.z >= T(0): T(1) else: T(-1)
  let a = T(-1) / (s + n.z)
  let b = n.x * n.y * a
  let b1 = cfVec3(T(1) + s * n.x * n.x * a, s * b, -s * n.x)
  let b2 = cfVec3(b, s + n.y * n.y * a, -n.y)
  if cfDot(cfCross(b1, b2), n) >= T(0):
    (b1, b2)
  else:
    (b2, b1)

func cfQuatFromMat3[T: SomeFloat](r: array[9, T]): CfQuat[T] =
  ## Converts a row-major 3x3 right-handed rotation matrix (det = +1) into a
  ## unit quaternion via Shepperd's method.
  let m00 = r[0]; let m01 = r[1]; let m02 = r[2]
  let m10 = r[3]; let m11 = r[4]; let m12 = r[5]
  let m20 = r[6]; let m21 = r[7]; let m22 = r[8]
  let tr = m00 + m11 + m22
  var q: CfQuat[T]
  if tr > T(0):
    let s = sqrt(tr + T(1)) * T(2)
    q = CfQuat[T](
      w: T(0.25) * s,
      x: (m21 - m12) / s,
      y: (m02 - m20) / s,
      z: (m10 - m01) / s,
    )
  elif m00 > m11 and m00 > m22:
    let s = sqrt(max(T(0), T(1) + m00 - m11 - m22)) * T(2)
    q = CfQuat[T](
      w: (m21 - m12) / s,
      x: T(0.25) * s,
      y: (m01 + m10) / s,
      z: (m02 + m20) / s,
    )
  elif m11 > m22:
    let s = sqrt(max(T(0), T(1) + m11 - m00 - m22)) * T(2)
    q = CfQuat[T](
      w: (m02 - m20) / s,
      x: (m01 + m10) / s,
      y: T(0.25) * s,
      z: (m12 + m21) / s,
    )
  else:
    let s = sqrt(max(T(0), T(1) + m22 - m00 - m11)) * T(2)
    q = CfQuat[T](
      w: (m10 - m01) / s,
      x: (m02 + m20) / s,
      y: (m12 + m21) / s,
      z: T(0.25) * s,
    )
  cfNormalizeQuat(q)

func cfJacobiEigenSym3[T: SomeFloat](
  sym: array[9, T]
): tuple[evals: CfVec3[T], rot: array[9, T]] =
  ## Cyclic Jacobi eigensolver for a 3x3 symmetric matrix `sym` (row-major).
  ## Returns eigenvalues and right-handed eigenvector matrix `rot` (columns are
  ## eigenvectors, det(rot) = +1) satisfying `rot^T * sym * rot = diag(evals)`.
  var a = sym
  var v: array[9, T] = [
    T(1), T(0), T(0),
    T(0), T(1), T(0),
    T(0), T(0), T(1),
  ]
  const pairs = [(0, 1), (0, 2), (1, 2)]
  let offTol = when T is float32: T(1e-7) else: T(1e-15)
  for iter in 0 ..< 24:
    var maxOff = T(0)
    for pairIdx in 0 ..< 3:
      let p = pairs[pairIdx][0]
      let q = pairs[pairIdx][1]
      let apq = a[p * 3 + q]
      if abs(apq) > maxOff:
        maxOff = abs(apq)
      if abs(apq) <= offTol:
        continue
      let app = a[p * 3 + p]
      let aqq = a[q * 3 + q]
      let tau = (aqq - app) / (T(2) * apq)
      let t =
        if tau >= T(0): T(1) / (tau + sqrt(T(1) + tau * tau))
        else: T(-1) / (-tau + sqrt(T(1) + tau * tau))
      let c = T(1) / sqrt(T(1) + t * t)
      let s = t * c
      a[p * 3 + p] = app - t * apq
      a[q * 3 + q] = aqq + t * apq
      a[p * 3 + q] = T(0)
      a[q * 3 + p] = T(0)
      for r in 0 ..< 3:
        if r != p and r != q:
          let arp = a[r * 3 + p]
          let arq = a[r * 3 + q]
          let nrp = c * arp - s * arq
          let nrq = s * arp + c * arq
          a[r * 3 + p] = nrp
          a[p * 3 + r] = nrp
          a[r * 3 + q] = nrq
          a[q * 3 + r] = nrq
      for r in 0 ..< 3:
        let vrp = v[r * 3 + p]
        let vrq = v[r * 3 + q]
        v[r * 3 + p] = c * vrp - s * vrq
        v[r * 3 + q] = s * vrp + c * vrq
    if maxOff <= offTol:
      break

  # Ensure det(v) = +1 (flip third column if reflection)
  let c0 = cfVec3(v[0], v[3], v[6])
  let c1 = cfVec3(v[1], v[4], v[7])
  let c2 = cfVec3(v[2], v[5], v[8])
  if cfDot(cfCross(c0, c1), c2) < T(0):
    v[2] = -v[2]
    v[5] = -v[5]
    v[8] = -v[8]

  let tiny = when T is float32: T(1e-12) else: T(1e-24)
  (
    evals: cfVec3(max(tiny, a[0]), max(tiny, a[4]), max(tiny, a[8])),
    rot: v,
  )

func splitMix64Next(state: var uint64): uint64 {.inline.} =
  state += 0x9E3779B97F4A7C15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xBF58476D1CE4E5B9'u64
  z = (z xor (z shr 27)) * 0x94D049BB133111EB'u64
  z xor (z shr 31)

func randFloat01[T: SomeFloat](state: var uint64): T {.inline.} =
  let u = splitMix64Next(state) shr 11
  T(float64(u) * (1.0 / 9007199254740992.0))

# ---------------------------------------------------------------------------
# Polyhedron Construction & Topology
# ---------------------------------------------------------------------------

func defaultVoronoiConfig*[T: SomeFloat](
  fragmentCount: int = 12;
  seed: uint64 = 0x51C346'u64;
  density: T = T(2500);
): CfVoronoiConfig[T] {.inline.} =
  CfVoronoiConfig[T](
    seedMode: cfsmImpactRadial,
    fragmentCount: max(2, fragmentCount),
    seed: seed,
    impactLocal: cfZeroVec3[T](),
    radialPower: T(2.0),
    radialFraction: T(0.75),
    sliceNormal: cfVec3(T(1), T(0), T(0)),
    density: density,
    minFragmentVolume: T(1e-6),
    skinInset: T(0),
  )

func makeBoxPolyhedron*[T: SomeFloat](halfExtents: CfVec3[T]): CfConvexPolyhedron[T] =
  ## Creates an exact watertight axis-aligned box polyhedron centered at origin
  ## with 8 vertices, 12 edges, and 6 CCW outward faces (Euler chi = 2).
  let hx = abs(halfExtents.x)
  let hy = abs(halfExtents.y)
  let hz = abs(halfExtents.z)
  result.vertices = @[
    cfVec3(-hx, -hy, -hz), # 0
    cfVec3( hx, -hy, -hz), # 1
    cfVec3( hx,  hy, -hz), # 2
    cfVec3(-hx,  hy, -hz), # 3
    cfVec3(-hx, -hy,  hz), # 4
    cfVec3( hx, -hy,  hz), # 5
    cfVec3( hx,  hy,  hz), # 6
    cfVec3(-hx,  hy,  hz), # 7
  ]
  result.faces = @[
    CfPolyFace(verts: @[0'i32, 3'i32, 2'i32, 1'i32]), # -Z
    CfPolyFace(verts: @[4'i32, 5'i32, 6'i32, 7'i32]), # +Z
    CfPolyFace(verts: @[0'i32, 1'i32, 5'i32, 4'i32]), # -Y
    CfPolyFace(verts: @[3'i32, 7'i32, 6'i32, 2'i32]), # +Y
    CfPolyFace(verts: @[0'i32, 4'i32, 7'i32, 3'i32]), # -X
    CfPolyFace(verts: @[1'i32, 2'i32, 6'i32, 5'i32]), # +X
  ]

func makeConvexPolyFromHull*[T: SomeFloat](
  vertices: openArray[CfVec3[T]];
  hullTris: openArray[array[3, int32]];
): CfConvexPolyhedron[T] =
  ## Reconstructs a clean polygonal convex polyhedron from a triangulated convex
  ## hull by merging coplanar triangles into CCW outward polygonal faces.
  result.vertices = @vertices
  if vertices.len < 4 or hullTris.len < 4:
    return

  var centroid = cfZeroVec3[T]()
  for i in 0 ..< vertices.len:
    centroid = centroid + vertices[i]
  centroid = centroid * (T(1) / T(vertices.len))

  type PlaneGroup = object
    normal: CfVec3[T]
    dist: T
    tris: seq[array[3, int32]]

  var groups: seq[PlaneGroup] = @[]
  let normDotTol = when T is float32: T(0.9998) else: T(0.999999)
  let distTol = when T is float32: T(1e-4) else: T(1e-9)

  for ti in 0 ..< hullTris.len:
    var tri = hullTris[ti]
    let a = vertices[int(tri[0])]
    let b = vertices[int(tri[1])]
    let c = vertices[int(tri[2])]
    var nRaw = cfCross(b - a, c - a)
    let (nUnit, ok) = cfTryNormalize(nRaw)
    if not ok:
      continue
    var n = nUnit
    if cfDot(n, a - centroid) < T(0):
      n = -n
      swap(tri[1], tri[2])
    let d = cfDot(n, a)
    var matched = -1
    for gi in 0 ..< groups.len:
      if cfDot(groups[gi].normal, n) >= normDotTol and abs(groups[gi].dist - d) <= distTol:
        matched = gi
        break
    if matched >= 0:
      groups[matched].tris.add(tri)
    else:
      groups.add(PlaneGroup(normal: n, dist: d, tris: @[tri]))

  # For each coplanar plane group, extract outer boundary directed edges
  for gi in 0 ..< groups.len:
    let g = groups[gi]
    var edgeCounts = initTable[(int32, int32), int]()
    for tri in g.tris:
      for e in 0 ..< 3:
        let u = tri[e]
        let v = tri[(e + 1) mod 3]
        edgeCounts[(u, v)] = edgeCounts.getOrDefault((u, v), 0) + 1
    var nextVert = initTable[int32, int32]()
    var startV = -1'i32
    for key, cnt in edgeCounts:
      let rev = (key[1], key[0])
      if cnt > edgeCounts.getOrDefault(rev, 0):
        nextVert[key[0]] = key[1]
        if startV < 0:
          startV = key[0]
    if startV < 0:
      continue
    var loop: seq[int32] = @[]
    var cur = startV
    for step in 0 ..< nextVert.len + 1:
      loop.add(cur)
      if not nextVert.hasKey(cur):
        break
      cur = nextVert[cur]
      if cur == startV:
        break
    if loop.len >= 3:
      result.faces.add(CfPolyFace(verts: loop))

func polyEulerCharacteristic*[T: SomeFloat](p: CfConvexPolyhedron[T]): int =
  ## Computes Euler characteristic chi = V - E + F over referenced vertices,
  ## unique undirected edges, and faces. Any closed convex 3D polyhedron has chi = 2.
  if p.faces.len == 0:
    return 0
  var usedVerts = initTable[int32, bool]()
  var edges = initTable[(int32, int32), bool]()
  for fi in 0 ..< p.faces.len:
    let fv = p.faces[fi].verts
    if fv.len < 3:
      continue
    for i in 0 ..< fv.len:
      let u = fv[i]
      let v = fv[(i + 1) mod fv.len]
      usedVerts[u] = true
      let key = if u < v: (u, v) else: (v, u)
      edges[key] = true
  usedVerts.len - edges.len + p.faces.len

func triangulatePolyhedron*[T: SomeFloat](p: CfConvexPolyhedron[T]): seq[array[3, int32]] =
  ## Fan-triangulates all convex polygonal faces into outward-CCW triangles.
  for fi in 0 ..< p.faces.len:
    let fv = p.faces[fi].verts
    if fv.len < 3:
      continue
    let v0 = fv[0]
    for k in 1 ..< fv.len - 1:
      result.add([v0, fv[k], fv[k + 1]])

# ---------------------------------------------------------------------------
# Exact Half-Space Clipping
# ---------------------------------------------------------------------------

func clipHalfSpace*[T: SomeFloat](
  p: CfConvexPolyhedron[T];
  nRaw: CfVec3[T];
  dRaw: T;
): CfConvexPolyhedron[T] =
  ## Clips convex polyhedron `p` to the half-space `dot(n, x) <= d`,
  ## preserving watertightness and Euler characteristic chi = 2 even on
  ## exact vertex, edge, and coplanar cuts.
  if p.vertices.len < 4 or p.faces.len < 4:
    return CfConvexPolyhedron[T]()

  let nLen = cfLength(nRaw)
  let tiny = when T is float32: T(1e-7) else: T(1e-14)
  if nLen <= tiny:
    return p
  let invN = T(1) / nLen
  let n = nRaw * invN
  let d = dRaw * invN

  # Scale-aware plane classification tolerance
  var maxCoord = T(1)
  for i in 0 ..< p.vertices.len:
    let v = p.vertices[i]
    maxCoord = max(maxCoord, max(abs(v.x), max(abs(v.y), abs(v.z))))
  let tol = (when T is float32: T(1e-5) else: T(1e-11)) * maxCoord

  var sd = newSeq[T](p.vertices.len)
  var hasInside = false
  var hasOutside = false
  for i in 0 ..< p.vertices.len:
    let s = cfDot(n, p.vertices[i]) - d
    sd[i] = s
    if s < -tol:
      hasInside = true
    elif s > tol:
      hasOutside = true

  if not hasOutside:
    return p
  if not hasInside:
    return CfConvexPolyhedron[T]()

  var newVerts: seq[CfVec3[T]] = @[]
  var oldToNew = newSeq[int32](p.vertices.len)
  for i in 0 ..< p.vertices.len:
    oldToNew[i] = -1'i32
  var edgeVertMap = initTable[(int32, int32), int32]()
  var isCapVert = initTable[int32, bool]()

  template mapOldVert(idx: int32): int32 =
    if oldToNew[int(idx)] < 0:
      let nv = int32(newVerts.len)
      newVerts.add(p.vertices[int(idx)])
      oldToNew[int(idx)] = nv
      if abs(sd[int(idx)]) <= tol:
        isCapVert[nv] = true
    oldToNew[int(idx)]

  template getEdgeIntersection(u, v: int32): int32 =
    let key = if u < v: (u, v) else: (v, u)
    if edgeVertMap.hasKey(key):
      edgeVertMap[key]
    else:
      let su = sd[int(u)]
      let sv = sd[int(v)]
      let denom = sv - su
      let t = if abs(denom) > tiny: clamp(-su / denom, T(0), T(1)) else: T(0.5)
      let pos = p.vertices[int(u)] + (p.vertices[int(v)] - p.vertices[int(u)]) * t
      let nv = int32(newVerts.len)
      newVerts.add(pos)
      edgeVertMap[key] = nv
      isCapVert[nv] = true
      nv

  var newFaces: seq[CfPolyFace] = @[]
  var usedCapVerts = initTable[int32, bool]()

  for fi in 0 ..< p.faces.len:
    let fv = p.faces[fi].verts
    if fv.len < 3:
      continue
    var clipped: seq[int32] = @[]
    var faceHasStrictlyInside = false
    for i in 0 ..< fv.len:
      let u = fv[i]
      let v = fv[(i + 1) mod fv.len]
      let su = sd[int(u)]
      let sv = sd[int(v)]
      if su < -tol:
        faceHasStrictlyInside = true
      if su <= tol:
        let nu = mapOldVert(u)
        if clipped.len == 0 or clipped[^1] != nu:
          clipped.add(nu)
      if (su < -tol and sv > tol) or (su > tol and sv < -tol):
        let ni = getEdgeIntersection(u, v)
        if clipped.len == 0 or clipped[^1] != ni:
          clipped.add(ni)
    if clipped.len >= 2 and clipped[0] == clipped[^1]:
      discard clipped.pop()
    if faceHasStrictlyInside and clipped.len >= 3:
      newFaces.add(CfPolyFace(verts: clipped))
      for vi in clipped:
        if isCapVert.hasKey(vi):
          usedCapVerts[vi] = true

  # Build the single CCW cap face on dot(n, x) = d
  if usedCapVerts.len >= 3:
    var capIds: seq[int32] = @[]
    var capCenter = cfZeroVec3[T]()
    for vi in usedCapVerts.keys:
      capIds.add(vi)
      capCenter = capCenter + newVerts[int(vi)]
    capCenter = capCenter * (T(1) / T(capIds.len))
    let (t1, t2) = cfDuffOnb(n)

    type CapItem = object
      id: int32
      ang: float64
      r2: float64
    var items = newSeqOfCap[CapItem](capIds.len)
    for id in capIds:
      let rel = newVerts[int(id)] - capCenter
      let x2 = float64(cfDot(rel, t1))
      let y2 = float64(cfDot(rel, t2))
      items.add(CapItem(id: id, ang: arctan2(y2, x2), r2: x2 * x2 + y2 * y2))
    items.sort(proc(a, b: CapItem): int =
      if a.ang < b.ang: -1
      elif a.ang > b.ang: 1
      elif a.r2 < b.r2: -1
      elif a.r2 > b.r2: 1
      else: cmp(a.id, b.id)
    )
    var capFace = newSeqOfCap[int32](items.len)
    for it in items:
      capFace.add(it.id)
    if capFace.len >= 3:
      newFaces.add(CfPolyFace(verts: capFace))

  if newFaces.len < 4:
    return CfConvexPolyhedron[T]()

  # Compact vertices so only vertices referenced by surviving faces remain
  var compactMap = newSeq[int32](newVerts.len)
  for i in 0 ..< compactMap.len:
    compactMap[i] = -1'i32
  var compactVerts: seq[CfVec3[T]] = @[]
  for fi in 0 ..< newFaces.len:
    for k in 0 ..< newFaces[fi].verts.len:
      let oldId = int(newFaces[fi].verts[k])
      if compactMap[oldId] < 0:
        compactMap[oldId] = int32(compactVerts.len)
        compactVerts.add(newVerts[oldId])
      newFaces[fi].verts[k] = compactMap[oldId]

  CfConvexPolyhedron[T](vertices: compactVerts, faces: newFaces)

# ---------------------------------------------------------------------------
# Exact Kallay Signed-Tetrahedron Mass Properties & Principal-Axis Frame
# ---------------------------------------------------------------------------

func polyMassProperties*[T: SomeFloat](
  p: CfConvexPolyhedron[T];
  density: T;
): CfMassProps[T] =
  ## Computes exact volume, mass, surface area, center of mass, inertia tensor
  ## about CoM, and principal-axis diagonalization via Kallay's signed-tetrahedron
  ## method shifted to `p.vertices[0]` for numerical stability.
  if p.vertices.len < 4 or p.faces.len < 4:
    result.principalRot = cfIdentityQuat[T]()
    return

  let refPt = p.vertices[0]
  var vol6 = T(0)
  var comAccum = cfZeroVec3[T]()
  var area = T(0)
  var cov: array[9, T] # covariance matrix relative to refPt

  for fi in 0 ..< p.faces.len:
    let fv = p.faces[fi].verts
    if fv.len < 3:
      continue
    let a = p.vertices[int(fv[0])] - refPt
    for k in 1 ..< fv.len - 1:
      let b = p.vertices[int(fv[k])] - refPt
      let c = p.vertices[int(fv[k + 1])] - refPt
      let cr = cfCross(b - a, c - a)
      area += T(0.5) * cfLength(cr)
      let det = cfDot(a, cfCross(b, c))
      vol6 += det
      comAccum = comAccum + (a + b + c) * det

      let w = det / T(120)
      let av = [a.x, a.y, a.z]
      let bv = [b.x, b.y, b.z]
      let cv = [c.x, c.y, c.z]
      for i in 0 ..< 3:
        for j in i ..< 3:
          let term =
            T(2) * (av[i] * av[j] + bv[i] * bv[j] + cv[i] * cv[j]) +
            av[i] * bv[j] + bv[i] * av[j] +
            av[i] * cv[j] + cv[i] * av[j] +
            bv[i] * cv[j] + cv[i] * bv[j]
          cov[i * 3 + j] += w * term

  cov[3] = cov[1]
  cov[6] = cov[2]
  cov[7] = cov[5]

  let volume = vol6 / T(6)
  if volume <= T(0):
    result.principalRot = cfIdentityQuat[T]()
    return

  let comRel = comAccum * (T(1) / (T(4) * vol6))
  let com = refPt + comRel
  let cr = [comRel.x, comRel.y, comRel.z]

  # Parallel-axis shift of covariance to CoM
  var covCom: array[9, T]
  for i in 0 ..< 3:
    for j in 0 ..< 3:
      covCom[i * 3 + j] = cov[i * 3 + j] - volume * cr[i] * cr[j]

  # Inertia tensor about CoM: I = density * (tr(C) * I_3 - C)
  let trC = covCom[0] + covCom[4] + covCom[8]
  var inertiaCom: array[9, T]
  for i in 0 ..< 3:
    for j in 0 ..< 3:
      let diag = if i == j: trC else: T(0)
      inertiaCom[i * 3 + j] = density * (diag - covCom[i * 3 + j])

  let eig = cfJacobiEigenSym3(inertiaCom)
  CfMassProps[T](
    volume: volume,
    mass: volume * density,
    surfaceArea: area,
    com: com,
    inertiaCom: inertiaCom,
    principalInertia: eig.evals,
    principalRot: cfQuatFromMat3(eig.rot),
  )

# ---------------------------------------------------------------------------
# Voronoi Seeding & Bounded 3D Tessellation
# ---------------------------------------------------------------------------

func polyAabb[T: SomeFloat](p: CfConvexPolyhedron[T]): tuple[minV, maxV: CfVec3[T]] =
  if p.vertices.len == 0:
    return (cfZeroVec3[T](), cfZeroVec3[T]())
  var mn = p.vertices[0]
  var mx = p.vertices[0]
  for i in 1 ..< p.vertices.len:
    let v = p.vertices[i]
    mn.x = min(mn.x, v.x); mn.y = min(mn.y, v.y); mn.z = min(mn.z, v.z)
    mx.x = max(mx.x, v.x); mx.y = max(mx.y, v.y); mx.z = max(mx.z, v.z)
  (mn, mx)

func polyFacePlanes[T: SomeFloat](
  p: CfConvexPolyhedron[T]
): seq[tuple[n: CfVec3[T], d: T]] =
  var centroid = cfZeroVec3[T]()
  for v in p.vertices:
    centroid = centroid + v
  if p.vertices.len > 0:
    centroid = centroid * (T(1) / T(p.vertices.len))
  for fi in 0 ..< p.faces.len:
    let fv = p.faces[fi].verts
    if fv.len < 3:
      continue
    let a = p.vertices[int(fv[0])]
    let b = p.vertices[int(fv[1])]
    let c = p.vertices[int(fv[2])]
    let (nUnit, ok) = cfTryNormalize(cfCross(b - a, c - a))
    if not ok:
      continue
    var n = nUnit
    if cfDot(n, a - centroid) < T(0):
      n = -n
    result.add((n: n, d: cfDot(n, a)))

func pointInsidePoly[T: SomeFloat](
  pt: CfVec3[T];
  planes: openArray[tuple[n: CfVec3[T], d: T]];
  margin: T = T(0);
): bool =
  for i in 0 ..< planes.len:
    if cfDot(planes[i].n, pt) > planes[i].d - margin:
      return false
  true

func generateVoronoiSeeds*[T: SomeFloat](
  p: CfConvexPolyhedron[T];
  cfg: CfVoronoiConfig[T];
): seq[CfVec3[T]] =
  ## Generates deterministic 3D Voronoi seed points inside convex polyhedron `p`
  ## supporting uniform, impact-radial power-law, and plane-slice cleavage modes.
  if p.vertices.len < 4 or p.faces.len < 4:
    return @[]

  let kCount = max(2, cfg.fragmentCount)
  let (mn, mx) = polyAabb(p)
  let ext = mx - mn
  let center = (mn + mx) * T(0.5)
  let diag = cfLength(ext)
  let planes = polyFacePlanes(p)
  let margin = diag * T(1e-4)

  if cfg.seedMode == cfsmPlaneSlice:
    let (nUnit, ok) = cfTryNormalize(cfg.sliceNormal)
    let n = if ok: nUnit else: cfVec3(T(1), T(0), T(0))
    let clampedOrigin = cfVec3(
      clamp(cfg.impactLocal.x, mn.x, mx.x),
      clamp(cfg.impactLocal.y, mn.y, mx.y),
      clamp(cfg.impactLocal.z, mn.z, mx.z),
    )
    let origin = if pointInsidePoly(clampedOrigin, planes, T(0)): clampedOrigin else: center
    let step = max(diag * T(0.1), T(1e-4))
    return @[origin - n * step, origin + n * step]

  var rng = if cfg.seed == 0'u64: 0x9E3779B97F4A7C15'u64 else: cfg.seed
  result = newSeqOfCap[CfVec3[T]](kCount)

  let kRadial =
    if cfg.seedMode == cfsmImpactRadial:
      clamp(int(round(float64(kCount) * float64(clamp(cfg.radialFraction, T(0), T(1))))), 1, kCount - 1)
    else:
      0

  let impactClamped = cfVec3(
    clamp(cfg.impactLocal.x, mn.x, mx.x),
    clamp(cfg.impactLocal.y, mn.y, mx.y),
    clamp(cfg.impactLocal.z, mn.z, mx.z),
  )
  let rMax = max(diag, T(1e-4))
  let power = max(T(1), cfg.radialPower)
  let minSepSq = (diag * T(1e-4)) * (diag * T(1e-4))

  # 1. Impact-radial power-law seeds
  var attempts = 0
  while result.len < kRadial and attempts < kRadial * 128:
    inc attempts
    let u = max(T(1e-4), randFloat01[T](rng))
    let r = rMax * pow(u, power)
    let z = T(2) * randFloat01[T](rng) - T(1)
    let phi = T(2) * T(PI) * randFloat01[T](rng)
    let sinT = sqrt(max(T(0), T(1) - z * z))
    let dir = cfVec3(sinT * cos(phi), sinT * sin(phi), z)
    let cand = impactClamped + dir * r
    if not pointInsidePoly(cand, planes, margin):
      continue
    var tooClose = false
    for existing in result:
      if cfLengthSq(cand - existing) < minSepSq:
        tooClose = true
        break
    if not tooClose:
      result.add(cand)

  # 2. Uniform AABB rejection-sampled seeds inside polyhedron
  attempts = 0
  while result.len < kCount and attempts < kCount * 128:
    inc attempts
    let cand = cfVec3(
      mn.x + ext.x * randFloat01[T](rng),
      mn.y + ext.y * randFloat01[T](rng),
      mn.z + ext.z * randFloat01[T](rng),
    )
    if not pointInsidePoly(cand, planes, margin):
      continue
    var tooClose = false
    for existing in result:
      if cfLengthSq(cand - existing) < minSepSq:
        tooClose = true
        break
    if not tooClose:
      result.add(cand)

  # Fallback if polyhedron is extremely thin/degenerate
  while result.len < kCount:
    let frac = T(result.len + 1) / T(kCount + 1)
    let jitter = cfVec3(
      (randFloat01[T](rng) - T(0.5)) * ext.x * T(0.05),
      (randFloat01[T](rng) - T(0.5)) * ext.y * T(0.05),
      (randFloat01[T](rng) - T(0.5)) * ext.z * T(0.05),
    )
    result.add(center * (T(1) - T(0.1) * frac) + impactClamped * (T(0.1) * frac) + jitter)

func voronoiFracturePolyhedron*[T: SomeFloat](
  p: CfConvexPolyhedron[T];
  cfg: CfVoronoiConfig[T];
): CfFractureResult[T] =
  ## Partitions convex polyhedron `p` into exact bounded 3D Voronoi cells,
  ## recenters each fragment into its principal-axis CoM frame, and computes
  ## exact mass properties and newly created one-sided crack surface area.
  if p.vertices.len < 4 or p.faces.len < 4:
    return

  let parentProps = polyMassProperties(p, cfg.density)
  result.parentArea = parentProps.surfaceArea
  if parentProps.volume <= T(0):
    return

  let seeds = generateVoronoiSeeds(p, cfg)
  if seeds.len < 2:
    return

  var sumFragArea = T(0)
  var neighborOrder = newSeq[tuple[d2: T, idx: int]](seeds.len - 1)

  for i in 0 ..< seeds.len:
    let si = seeds[i]
    var k = 0
    for j in 0 ..< seeds.len:
      if j == i:
        continue
      neighborOrder[k] = (d2: cfLengthSq(seeds[j] - si), idx: j)
      inc k
    neighborOrder.sort(proc(a, b: tuple[d2: T, idx: int]): int =
      if a.d2 < b.d2: -1
      elif a.d2 > b.d2: 1
      else: cmp(a.idx, b.idx)
    )

    var cell = p
    for ni in 0 ..< neighborOrder.len:
      let j = neighborOrder[ni].idx
      let delta = seeds[j] - si
      let (nUnit, ok) = cfTryNormalize(delta)
      if not ok:
        continue
      let mid = (si + seeds[j]) * T(0.5)
      let dPlane = cfDot(nUnit, mid) - cfg.skinInset
      # Fast AABB/vertex skip: if all vertices already satisfy dot(n, v) <= dPlane
      var needsClip = false
      for vi in 0 ..< cell.vertices.len:
        if cfDot(nUnit, cell.vertices[vi]) > dPlane:
          needsClip = true
          break
      if not needsClip:
        continue
      cell = clipHalfSpace(cell, nUnit, dPlane)
      if cell.faces.len < 4 or cell.vertices.len < 4:
        break

    if cell.faces.len < 4 or cell.vertices.len < 4:
      continue

    let props = polyMassProperties(cell, cfg.density)
    if props.volume < cfg.minFragmentVolume or props.mass <= T(0):
      continue

    # Recenter fragment into its principal-axis CoM local frame
    let invRot = cfConjugateQuat(props.principalRot)
    var localVerts = newSeq[CfVec3[T]](cell.vertices.len)
    for vi in 0 ..< cell.vertices.len:
      localVerts[vi] = cfRotateVec(invRot, cell.vertices[vi] - props.com)
    let localPoly = CfConvexPolyhedron[T](vertices: localVerts, faces: cell.faces)
    let tris = triangulatePolyhedron(localPoly)

    result.fragments.add(CfFragment[T](
      poly: localPoly,
      hullTris: tris,
      mass: props.mass,
      volume: props.volume,
      surfaceArea: props.surfaceArea,
      localCom: props.com,
      principalInertia: props.principalInertia,
      principalRot: props.principalRot,
    ))
    result.totalMass += props.mass
    result.totalVolume += props.volume
    sumFragArea += props.surfaceArea

  result.crackArea = max(T(0), T(0.5) * (sumFragArea - result.parentArea))

# ---------------------------------------------------------------------------
# Griffith Fracture Energy & Zero-Momentum 6-DoF Blast Projection
# ---------------------------------------------------------------------------

func griffithSurfaceEnergy*[T: SomeFloat](gc, crackArea: T): T {.inline.} =
  ## Required Griffith (1921) fracture surface energy E_G = G_c * A_crack.
  max(T(0), gc) * max(T(0), crackArea)

func availableImpactEnergy*[T: SomeFloat](
  totalImpulse, approachSpeed, parentMass, restitution: T
): T {.inline.} =
  ## Compression-phase available impact strain energy:
  ##   J * v_app / (2 * (1 + e))   when v_app > 0
  ##   J^2 / (2 * m_parent)        when v_app == 0 and m_parent > 0
  let j = max(T(0), totalImpulse)
  let vApp = max(T(0), approachSpeed)
  let e = clamp(restitution, T(0), T(1))
  if vApp > T(0):
    (j * vApp) / (T(2) * (T(1) + e))
  elif parentMass > T(0):
    (j * j) / (T(2) * parentMass)
  else:
    T(0)

func solve3x3Sym[T: SomeFloat](m: array[9, T]; rhs: CfVec3[T]): tuple[x: CfVec3[T], ok: bool] =
  ## Solves 3x3 linear system M * x = rhs via exact cofactor inverse.
  let a00 = m[0]; let a01 = m[1]; let a02 = m[2]
  let a10 = m[3]; let a11 = m[4]; let a12 = m[5]
  let a20 = m[6]; let a21 = m[7]; let a22 = m[8]

  let c00 = a11 * a22 - a12 * a21
  let c01 = -(a10 * a22 - a12 * a20)
  let c02 = a10 * a21 - a11 * a20
  let c10 = -(a01 * a22 - a02 * a21)
  let c11 = a00 * a22 - a02 * a20
  let c12 = -(a00 * a21 - a01 * a20)
  let c20 = a01 * a12 - a02 * a11
  let c21 = -(a00 * a12 - a02 * a10)
  let c22 = a00 * a11 - a01 * a10

  let det = a00 * c00 + a01 * c01 + a02 * c02
  let trScale = abs(a00) + abs(a11) + abs(a22)
  let detTol = (when T is float32: T(1e-10) else: T(1e-22)) * max(T(1), trScale * trScale * trScale)
  if abs(det) <= detTol:
    return (cfZeroVec3[T](), false)
  let invDet = T(1) / det
  # Adjugate is transpose of cofactor matrix (symmetric here)
  let x = (c00 * rhs.x + c10 * rhs.y + c20 * rhs.z) * invDet
  let y = (c01 * rhs.x + c11 * rhs.y + c21 * rhs.z) * invDet
  let z = (c02 * rhs.x + c12 * rhs.y + c22 * rhs.z) * invDet
  (cfVec3(x, y, z), true)

func projectZeroMomentumBlast*[T: SomeFloat](
  masses: openArray[T];
  relPos: openArray[CfVec3[T]];
  rawVel: openArray[CfVec3[T]];
  maxBlastEnergy: T = T(-1);
): seq[CfVec3[T]] =
  ## Projects raw fragment blast velocities `rawVel` onto the exact 6-DoF
  ## zero-momentum subspace:
  ##   sum_k m_k u_k = 0  and  sum_k m_k (r_k x u_k) = 0
  ## where `r_k` is the fragment CoM offset relative to the parent CoM.
  ## If `maxBlastEnergy >= 0`, uniformly scales `u_k` so total blast kinetic
  ## energy does not exceed `maxBlastEnergy` (preserving P = 0 and L = 0).
  let n = masses.len
  if n == 0 or relPos.len != n or rawVel.len != n:
    return @[]
  result = newSeq[CfVec3[T]](n)
  if n == 1:
    return result

  var totalMass = T(0)
  var pSum = cfZeroVec3[T]()
  for i in 0 ..< n:
    let m = max(T(0), masses[i])
    totalMass += m
    pSum = pSum + rawVel[i] * m
  if totalMass <= T(0):
    return result

  # 1. Remove net linear momentum
  let vMean = pSum * (T(1) / totalMass)
  for i in 0 ..< n:
    result[i] = rawVel[i] - vMean

  # 2. Compute mass-weighted centroid of relPos and orbital inertia about it
  var rMean = cfZeroVec3[T]()
  for i in 0 ..< n:
    rMean = rMean + relPos[i] * max(T(0), masses[i])
  rMean = rMean * (T(1) / totalMass)

  var iOrb: array[9, T]
  var lOrb = cfZeroVec3[T]()
  for i in 0 ..< n:
    let m = max(T(0), masses[i])
    let r = relPos[i] - rMean
    let r2 = cfLengthSq(r)
    iOrb[0] += m * (r2 - r.x * r.x)
    iOrb[1] += m * (-r.x * r.y)
    iOrb[2] += m * (-r.x * r.z)
    iOrb[3] += m * (-r.y * r.x)
    iOrb[4] += m * (r2 - r.y * r.y)
    iOrb[5] += m * (-r.y * r.z)
    iOrb[6] += m * (-r.z * r.x)
    iOrb[7] += m * (-r.z * r.y)
    iOrb[8] += m * (r2 - r.z * r.z)
    lOrb = lOrb + cfCross(r, result[i]) * m

  let (wCorr, ok) = solve3x3Sym(iOrb, lOrb)
  if ok:
    for i in 0 ..< n:
      let r = relPos[i] - rMean
      result[i] = result[i] - cfCross(wCorr, r)
  else:
    # Degenerate collinear/2-fragment fallback: project out transverse angular
    # component using regularized orbital inertia (add small ridge on trace).
    let tr = iOrb[0] + iOrb[4] + iOrb[8]
    if tr > T(0):
      let ridge = tr * (when T is float32: T(1e-5) else: T(1e-12))
      iOrb[0] += ridge
      iOrb[4] += ridge
      iOrb[8] += ridge
      let (wReg, okReg) = solve3x3Sym(iOrb, lOrb)
      if okReg:
        for i in 0 ..< n:
          let r = relPos[i] - rMean
          result[i] = result[i] - cfCross(wReg, r)

  # 3. Optional kinetic energy cap (uniform scaling preserves P=0 and L=0)
  if maxBlastEnergy >= T(0):
    var ke = T(0)
    for i in 0 ..< n:
      ke += T(0.5) * max(T(0), masses[i]) * cfLengthSq(result[i])
    if ke > maxBlastEnergy and ke > T(0):
      let scale = sqrt(maxBlastEnergy / ke)
      for i in 0 ..< n:
        result[i] = result[i] * scale
