## Layer 5: Local-Origin Soft-Body State & Lifecycle parameterized over `T: SomeFloat`.
##
## Stores vertex positions relative to `origin` (Jolt/XPBD local-origin convention)
## so simulations at 1e6+ m world coordinates preserve full float32/float64 precision.

import std/math
import ../math/[vec3, mat3, aabb]
import ../determinism
import ./mesh
import ./constraints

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
