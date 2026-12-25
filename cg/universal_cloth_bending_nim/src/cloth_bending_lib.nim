## Singularity-Free Signed-Atan2 Dihedral & Rank-1 Isometric Cloth Bending Constraints
## parameterized over `T: SomeFloat`.
##
## - `signedDihedralAngleAndGrad` & `solveDihedralBend`: Bridson (2003) / Tamstorf & Grinspun (2013),
##   free of `1/sqrt(1 - d^2)` flat-angle singularity.
## - `computeIsometricQ` & `solveIsometricBend`: Bergou et al. (2006) rank-1 isometric bending for flat-rest cloth.

import std/math

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  BendHinge*[T: SomeFloat] = object
    p0*, p1*, p2*, p3*: int32
    restAngle*: T
    compliance*: T
    isoK*: array[4, T]
    isoScale*: T
    isoValid*: bool

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func zeroVec3*[T: SomeFloat](): Vec3[T] {.inline.} =
  vec3(T(0), T(0), T(0))

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x + b.x, a.y + b.y, a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x - b.x, a.y - b.y, a.z - b.z)

func `-`*[T: SomeFloat](a: Vec3[T]): Vec3[T] {.inline.} =
  vec3(-a.x, -a.y, -a.z)

func `*`*[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} =
  vec3(a.x * s, a.y * s, a.z * s)

func dot*[T: SomeFloat](a, b: Vec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func lengthSq*[T: SomeFloat](a: Vec3[T]): T {.inline.} =
  dot(a, a)

func length*[T: SomeFloat](a: Vec3[T]): T {.inline.} =
  sqrt(lengthSq(a))

func cross*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)

func signedDihedralAngleAndGrad*[T: SomeFloat](
  p0, p1, p2, p3: Vec3[T]
): tuple[valid: bool, theta: T, g0, g1, g2, g3: Vec3[T]] {.inline.} =
  let e = p1 - p0
  let eLenSq = lengthSq(e)
  if eLenSq <= T(1e-24):
    return (false, T(0), zeroVec3[T](), zeroVec3[T](), zeroVec3[T](), zeroVec3[T]())
  let eLen = sqrt(eLenSq)
  let eHat = e * (T(1) / eLen)

  let a = p2 - p0
  let b = p3 - p0
  let n1 = cross(e, a)
  let n2 = cross(b, e)
  let n1Sq = lengthSq(n1)
  let n2Sq = lengthSq(n2)
  if n1Sq <= T(1e-24) or n2Sq <= T(1e-24):
    return (false, T(0), zeroVec3[T](), zeroVec3[T](), zeroVec3[T](), zeroVec3[T]())

  let n1Hat = n1 * (T(1) / sqrt(n1Sq))
  let n2Hat = n2 * (T(1) / sqrt(n2Sq))
  let sinT = dot(cross(n1Hat, n2Hat), eHat)
  let cosT = dot(n1Hat, n2Hat)
  let theta = arctan2(sinT, cosT)

  let g2 = n1 * (-eLen / n1Sq)
  let g3 = n2 * (-eLen / n2Sq)
  let u2 = dot(a, e) / eLenSq
  let u3 = dot(b, e) / eLenSq
  let g1 = g2 * (-u2) + g3 * (-u3)
  let g0 = g2 * (u2 - T(1)) + g3 * (u3 - T(1))
  (true, theta, g0, g1, g2, g3)

func cotAngle[T: SomeFloat](u, v: Vec3[T]): tuple[ok: bool, val: T] {.inline.} =
  let s = length(cross(u, v))
  if s <= T(1e-18):
    return (false, T(0))
  (true, dot(u, v) / s)

func computeIsometricQ*[T: SomeFloat](
  p0, p1, p2, p3: Vec3[T]
): tuple[valid: bool, k: array[4, T], scale: T] =
  let
    e0 = p1 - p0
    e1 = p2 - p0
    e2 = p3 - p0
    e3 = p2 - p1
    e4 = p3 - p1
    areaSum = T(0.5) * (length(cross(e0, e1)) + length(cross(e0, e2)))
  if areaSum <= T(1e-18):
    return (false, [T(0), T(0), T(0), T(0)], T(0))
  let
    (ok01, c01) = cotAngle(e0, e1)
    (ok02, c02) = cotAngle(e0, e2)
    (ok03, c03) = cotAngle(-e0, e3)
    (ok04, c04) = cotAngle(-e0, e4)
  if not (ok01 and ok02 and ok03 and ok04):
    return (false, [T(0), T(0), T(0), T(0)], T(0))
  let k = [c03 + c04, c01 + c02, -(c01 + c03), -(c02 + c04)]
  (true, k, sqrt(T(3) / (T(2) * areaSum)))

func initBendHinge*[T: SomeFloat](
  verts: openArray[Vec3[T]];
  p0, p1, p2, p3: int32;
  compliance: T = T(1e-3);
): BendHinge[T] =
  let dg = signedDihedralAngleAndGrad(verts[p0], verts[p1], verts[p2], verts[p3])
  let iso = computeIsometricQ(verts[p0], verts[p1], verts[p2], verts[p3])
  BendHinge[T](
    p0: p0, p1: p1, p2: p2, p3: p3,
    restAngle: dg.theta,
    compliance: compliance,
    isoK: iso.k,
    isoScale: iso.scale,
    isoValid: iso.valid,
  )

func solveDihedralBend*[T: SomeFloat; V](
  pos: var openArray[V];
  invMass: openArray[T];
  h: BendHinge[T];
  dtSub: T;
) {.inline.} =
  let p0 = pos[h.p0]
  let p1 = pos[h.p1]
  let p2 = pos[h.p2]
  let p3 = pos[h.p3]
  let dg = signedDihedralAngleAndGrad(
    vec3(T(p0.x), T(p0.y), T(p0.z)),
    vec3(T(p1.x), T(p1.y), T(p1.z)),
    vec3(T(p2.x), T(p2.y), T(p2.z)),
    vec3(T(p3.x), T(p3.y), T(p3.z)),
  )
  if not dg.valid:
    return
  let c = dg.theta - h.restAngle
  let w0 = invMass[h.p0]
  let w1 = invMass[h.p1]
  let w2 = invMass[h.p2]
  let w3 = invMass[h.p3]
  let denom = w0 * lengthSq(dg.g0) + w1 * lengthSq(dg.g1) + w2 * lengthSq(dg.g2) + w3 * lengthSq(dg.g3) +
              h.compliance / (dtSub * dtSub)
  if denom <= T(0) or classify(denom) in {fcNan, fcInf, fcNegInf}:
    return
  let dl = -c / denom
  let dp0 = dg.g0 * (w0 * dl)
  let dp1 = dg.g1 * (w1 * dl)
  let dp2 = dg.g2 * (w2 * dl)
  let dp3 = dg.g3 * (w3 * dl)
  pos[h.p0].x += dp0.x; pos[h.p0].y += dp0.y; pos[h.p0].z += dp0.z
  pos[h.p1].x += dp1.x; pos[h.p1].y += dp1.y; pos[h.p1].z += dp1.z
  pos[h.p2].x += dp2.x; pos[h.p2].y += dp2.y; pos[h.p2].z += dp2.z
  pos[h.p3].x += dp3.x; pos[h.p3].y += dp3.y; pos[h.p3].z += dp3.z

func solveIsometricBend*[T: SomeFloat; V](
  pos: var openArray[V];
  invMass: openArray[T];
  h: BendHinge[T];
  dtSub: T;
) {.inline.} =
  if not h.isoValid:
    return
  let idx = [h.p0, h.p1, h.p2, h.p3]
  var kv = zeroVec3[T]()
  for j in 0 .. 3:
    let pj = pos[idx[j]]
    let kj = h.isoK[j]
    kv.x += T(pj.x) * kj
    kv.y += T(pj.y) * kj
    kv.z += T(pj.z) * kj
  let nrm = length(kv)
  if nrm <= T(1e-20):
    return
  let u = kv * (T(1) / nrm)
  let c = h.isoScale * nrm
  let s2 = h.isoScale * h.isoScale
  var wSum = T(0)
  for j in 0 .. 3:
    wSum += invMass[idx[j]] * s2 * h.isoK[j] * h.isoK[j]
  let denom = wSum + h.compliance / (dtSub * dtSub)
  if denom <= T(0) or classify(denom) in {fcNan, fcInf, fcNegInf}:
    return
  let dl = -c / denom
  for j in 0 .. 3:
    let vi = idx[j]
    let scale = invMass[vi] * h.isoScale * h.isoK[j] * dl
    pos[vi].x += u.x * scale
    pos[vi].y += u.y * scale
    pos[vi].z += u.z * scale
