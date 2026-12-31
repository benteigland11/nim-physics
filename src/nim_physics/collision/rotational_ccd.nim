## Layer 2 — Rotational Swept Continuous Collision Detection (Q-APCA).
##
## Generic `T: SomeFloat` (`float32` and `float64`) zero-allocation 3D rotational
## swept CCD delegating `evalTransform`, `gjkClosestDirect`, `toiQApca`, and
## `sweptRotationalAabb` to Cartograph widget `universal-rotational-ccd3d-nim`
## v1.2.0 via zero-copy `mixin` bridge procs (zero hull `seq` copying).

import std/math
import ../math/[vec3, quat, transform, aabb]
import ./[shapes, gjk_epa]
from cg/universal_rotational_ccd3d_nim/src/rotational_ccd3d_lib as cgRccd import nil

type
  TriShape*[T: SomeFloat] = object
    verts*: array[3, Vec3[T]]
    convexRadius*: T

  RigidMotion*[T: SomeFloat] = object
    pos0*: Vec3[T]
    rot0*: Quat[T]
    disp*: Vec3[T]
    dTheta*: Vec3[T]
    localXf*: Transform[T]

  ToiStatus* = enum
    tsSeparated
    tsHit
    tsOverlapping
    tsMaxIter

  ToiResult*[T: SomeFloat] = object
    status*: ToiStatus
    toi*: T
    normal*: Vec3[T] ## Unit normal pointing A -> B at TOI
    pointA*, pointB*: Vec3[T]
    iterations*: int

static:
  doAssert ord(tsSeparated) == ord(cgRccd.tsSeparated)
  doAssert ord(tsHit) == ord(cgRccd.tsHit)
  doAssert ord(tsOverlapping) == ord(cgRccd.tsOverlapping)
  doAssert ord(tsMaxIter) == ord(cgRccd.tsMaxIter)
  doAssert sizeof(ToiResult[float32]) == sizeof(cgRccd.ToiResult[float32])
  doAssert sizeof(ToiResult[float64]) == sizeof(cgRccd.ToiResult[float64])
  doAssert sizeof(GjkResult[float32]) == sizeof(cgRccd.GjkResult[float32])
  doAssert sizeof(GjkResult[float64]) == sizeof(cgRccd.GjkResult[float64])

func toCgV[T: SomeFloat](v: Vec3[T]): cgRccd.Vec3[T] {.inline.} =
  cgRccd.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCgV[T: SomeFloat](v: cgRccd.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func fromCgXf[T: SomeFloat](xf: cgRccd.Transform[T]): Transform[T] {.inline.} =
  Transform[T](
    rotation: Quat[T](x: xf.rotation.x, y: xf.rotation.y, z: xf.rotation.z, w: xf.rotation.w),
    translation: fromCgV(xf.translation),
  )

func fromCgAabb[T: SomeFloat](a: cgRccd.Aabb[T]): Aabb[T] {.inline.} =
  Aabb[T](min: fromCgV(a.min), max: fromCgV(a.max))

func triShape*[T: SomeFloat](
  v0, v1, v2: Vec3[T];
  convexRadius: T = T(0);
): TriShape[T] {.inline.} =
  TriShape[T](verts: [v0, v1, v2], convexRadius: convexRadius)

func supportLocal*[T: SomeFloat](tri: TriShape[T]; dir: Vec3[T]): Vec3[T] {.inline.} =
  var best = tri.verts[0]
  var bestD = dot(best, dir)
  let d1 = dot(tri.verts[1], dir)
  if d1 > bestD:
    bestD = d1
    best = tri.verts[1]
  let d2 = dot(tri.verts[2], dir)
  if d2 > bestD:
    best = tri.verts[2]
  if tri.convexRadius > T(0):
    let (n, ok) = tryNormalize(dir)
    if ok:
      best = best + n * tri.convexRadius
  best

func supportWorld*[T: SomeFloat](
  tri: TriShape[T];
  xf: Transform[T];
  dir: Vec3[T];
  origin: Vec3[T] = zeroVec3[T]();
): Vec3[T] {.inline.} =
  let localDir = rotate(inverse(xf.rotation), dir)
  let localPt = supportLocal(tri, localDir)
  rotate(xf.rotation, localPt) + (xf.translation - origin)

func innerRadius*[T: SomeFloat](s: ConvexShape[T]): T {.inline.} =
  ## Conservative inscribed-sphere radius lower bound for CCD trigger threshold.
  case s.kind
  of skSphere:
    s.radius
  of skBox:
    min(s.halfExtents.x, min(s.halfExtents.y, s.halfExtents.z))
  of skCapsule:
    s.capsuleRadius
  of skConvexHull:
    if s.vertices.len == 0:
      return s.convexRadius
    var bMin = s.vertices[0]
    var bMax = s.vertices[0]
    for i in 1 ..< s.vertices.len:
      let v = s.vertices[i]
      bMin = vec3(min(bMin.x, v.x), min(bMin.y, v.y), min(bMin.z, v.z))
      bMax = vec3(max(bMax.x, v.x), max(bMax.y, v.y), max(bMax.z, v.z))
    let ext = bMax - bMin
    max(s.convexRadius, min(ext.x, min(ext.y, ext.z)) * T(0.25))

func evalTransform*[T: SomeFloat](m: RigidMotion[T]; t: T): Transform[T] {.inline.} =
  fromCgXf(cgRccd.bridgeEvalTransform[T, RigidMotion[T]](m, t))

func computeAxisRadius*[T: SomeFloat](
  s: ConvexShape[T];
  localXf: Transform[T];
  rot0: Quat[T];
  omegaDirWorld: Vec3[T];
): T =
  ## Exact maximum perpendicular distance from the rotation axis through the
  ## body COM for shape `s` placed at `localXf`.
  let u = rotate(conj(rot0), omegaDirWorld)
  let c = localXf.translation
  case s.kind
  of skSphere:
    length(cross(c, u)) + s.radius
  of skCapsule:
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfHeight, T(0)))
    max(length(cross(c + ay, u)), length(cross(c - ay, u))) + s.capsuleRadius
  of skBox:
    let ax = rotate(localXf.rotation, vec3(s.halfExtents.x, T(0), T(0)))
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfExtents.y, T(0)))
    let az = rotate(localXf.rotation, vec3(T(0), T(0), s.halfExtents.z))
    var bestSq = T(0)
    for sx in [-1, 1]:
      for sy in [-1, 1]:
        for sz in [-1, 1]:
          let p = c + ax * T(sx) + ay * T(sy) + az * T(sz)
          bestSq = max(bestSq, lengthSq(cross(p, u)))
    sqrt(bestSq)
  of skConvexHull:
    var bestSq = T(0)
    for v in s.vertices:
      bestSq = max(bestSq, lengthSq(cross(transformPoint(localXf, v), u)))
    sqrt(bestSq) + s.convexRadius

func computeAxisRadius*[T: SomeFloat](
  tri: TriShape[T];
  localXf: Transform[T];
  rot0: Quat[T];
  omegaDirWorld: Vec3[T];
): T {.inline.} =
  let u = rotate(conj(rot0), omegaDirWorld)
  var bestSq = T(0)
  for v in tri.verts:
    bestSq = max(bestSq, lengthSq(cross(transformPoint(localXf, v), u)))
  sqrt(bestSq) + tri.convexRadius

func coreAxisRadius*[T: SomeFloat](
  s: ConvexShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T];
): T =
  ## Axis radius of the shape's core (rounding shell removed); the rounded shell
  ## is rotation-invariant. Resolved by the widget's bridged toiQApca (mixin) for
  ## its rotational approach bound (universal-rotational-ccd3d-nim 1.3.0, Note 325).
  let full = computeAxisRadius(s, localXf, rot0, omegaDirWorld)
  case s.kind
  of skSphere: max(T(0), full - s.radius)
  of skCapsule: max(T(0), full - s.capsuleRadius)
  of skBox: full
  of skConvexHull: max(T(0), full - s.convexRadius)

func coreAxisRadius*[T: SomeFloat](
  tri: TriShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T];
): T {.inline.} =
  max(T(0), computeAxisRadius(tri, localXf, rot0, omegaDirWorld) - tri.convexRadius)

func computeAxisBounds*[T: SomeFloat](
  s: ConvexShape[T];
  localXf: Transform[T];
  rot0: Quat[T];
  omegaDirWorld: Vec3[T];
): tuple[zMin, zMax, rAxis: T] =
  ## Exact axial extent [zMin, zMax] and perpendicular radius rAxis around the
  ## rotation axis `omegaDirWorld` through the body COM.
  let u = rotate(conj(rot0), omegaDirWorld)
  let c = localXf.translation
  case s.kind
  of skSphere:
    let z = dot(c, u)
    (z - s.radius, z + s.radius, length(cross(c, u)) + s.radius)
  of skCapsule:
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfHeight, T(0)))
    let p0 = c - ay
    let p1 = c + ay
    let z0 = dot(p0, u)
    let z1 = dot(p1, u)
    (
      min(z0, z1) - s.capsuleRadius,
      max(z0, z1) + s.capsuleRadius,
      max(length(cross(p0, u)), length(cross(p1, u))) + s.capsuleRadius,
    )
  of skBox:
    let ax = rotate(localXf.rotation, vec3(s.halfExtents.x, T(0), T(0)))
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfExtents.y, T(0)))
    let az = rotate(localXf.rotation, vec3(T(0), T(0), s.halfExtents.z))
    var zMin = T(Inf)
    var zMax = -T(Inf)
    var rSq = T(0)
    for sx in [-1, 1]:
      for sy in [-1, 1]:
        for sz in [-1, 1]:
          let p = c + ax * T(sx) + ay * T(sy) + az * T(sz)
          let z = dot(p, u)
          if z < zMin: zMin = z
          if z > zMax: zMax = z
          rSq = max(rSq, lengthSq(cross(p, u)))
    (zMin, zMax, sqrt(rSq))
  of skConvexHull:
    if s.vertices.len == 0:
      let z = dot(c, u)
      return (z - s.convexRadius, z + s.convexRadius, length(cross(c, u)) + s.convexRadius)
    var zMin = T(Inf)
    var zMax = -T(Inf)
    var rSq = T(0)
    for v in s.vertices:
      let p = transformPoint(localXf, v)
      let z = dot(p, u)
      if z < zMin: zMin = z
      if z > zMax: zMax = z
      rSq = max(rSq, lengthSq(cross(p, u)))
    (zMin - s.convexRadius, zMax + s.convexRadius, sqrt(rSq) + s.convexRadius)

func sweptRotationalAabb32(s: ConvexShape[float32]; m: RigidMotion[float32]): Aabb[float32] {.inline.} =
  fromCgAabb(cgRccd.bridgeSweptRotationalAabb[float32, ConvexShape[float32], RigidMotion[float32]](s, m))

func sweptRotationalAabb64(s: ConvexShape[float64]; m: RigidMotion[float64]): Aabb[float64] {.inline.} =
  fromCgAabb(cgRccd.bridgeSweptRotationalAabb[float64, ConvexShape[float64], RigidMotion[float64]](s, m))

func sweptRotationalAabb*[T: SomeFloat](s: ConvexShape[T]; m: RigidMotion[T]): Aabb[T] {.inline.} =
  ## Conservative swept AABB for a shape undergoing combined translation `m.disp`
  ## and rotation `m.dTheta` over t in [0, 1].
  when T is float32: sweptRotationalAabb32(s, m)
  else: sweptRotationalAabb64(s, m)

proc gjkClosestDirectCC32(sA: ConvexShape[float32]; xfA: Transform[float32]; sB: ConvexShape[float32]; xfB: Transform[float32];
                          initialDir: Vec3[float32]; relTol, absTol: float32; maxIter: int): GjkResult[float32] {.inline, gcsafe.} =
  cast[GjkResult[float32]](cgRccd.bridgeGjkClosestDirect[float32, ConvexShape[float32], ConvexShape[float32], Transform[float32]](
    sA, xfA, sB, xfB, toCgV(initialDir), relTol, absTol, maxIter))
proc gjkClosestDirectCC64(sA: ConvexShape[float64]; xfA: Transform[float64]; sB: ConvexShape[float64]; xfB: Transform[float64];
                          initialDir: Vec3[float64]; relTol, absTol: float64; maxIter: int): GjkResult[float64] {.inline, gcsafe.} =
  cast[GjkResult[float64]](cgRccd.bridgeGjkClosestDirect[float64, ConvexShape[float64], ConvexShape[float64], Transform[float64]](
    sA, xfA, sB, xfB, toCgV(initialDir), relTol, absTol, maxIter))
proc gjkClosestDirectCT32(sA: ConvexShape[float32]; xfA: Transform[float32]; sB: TriShape[float32]; xfB: Transform[float32];
                          initialDir: Vec3[float32]; relTol, absTol: float32; maxIter: int): GjkResult[float32] {.inline, gcsafe.} =
  cast[GjkResult[float32]](cgRccd.bridgeGjkClosestDirect[float32, ConvexShape[float32], TriShape[float32], Transform[float32]](
    sA, xfA, sB, xfB, toCgV(initialDir), relTol, absTol, maxIter))
proc gjkClosestDirectCT64(sA: ConvexShape[float64]; xfA: Transform[float64]; sB: TriShape[float64]; xfB: Transform[float64];
                          initialDir: Vec3[float64]; relTol, absTol: float64; maxIter: int): GjkResult[float64] {.inline, gcsafe.} =
  cast[GjkResult[float64]](cgRccd.bridgeGjkClosestDirect[float64, ConvexShape[float64], TriShape[float64], Transform[float64]](
    sA, xfA, sB, xfB, toCgV(initialDir), relTol, absTol, maxIter))
proc gjkClosestDirectTC32(sA: TriShape[float32]; xfA: Transform[float32]; sB: ConvexShape[float32]; xfB: Transform[float32];
                          initialDir: Vec3[float32]; relTol, absTol: float32; maxIter: int): GjkResult[float32] {.inline, gcsafe.} =
  cast[GjkResult[float32]](cgRccd.bridgeGjkClosestDirect[float32, TriShape[float32], ConvexShape[float32], Transform[float32]](
    sA, xfA, sB, xfB, toCgV(initialDir), relTol, absTol, maxIter))
proc gjkClosestDirectTC64(sA: TriShape[float64]; xfA: Transform[float64]; sB: ConvexShape[float64]; xfB: Transform[float64];
                          initialDir: Vec3[float64]; relTol, absTol: float64; maxIter: int): GjkResult[float64] {.inline, gcsafe.} =
  cast[GjkResult[float64]](cgRccd.bridgeGjkClosestDirect[float64, TriShape[float64], ConvexShape[float64], Transform[float64]](
    sA, xfA, sB, xfB, toCgV(initialDir), relTol, absTol, maxIter))

proc gjkClosestDirect*[T: SomeFloat; SA, SB](
  sA: SA; xfA: Transform[T];
  sB: SB; xfB: Transform[T];
  initialDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T] {.gcsafe.} =
  ## Zero-allocation generic 3D GJK closest-points query.
  ## Normal points from A to B when separated.
  when SA is ConvexShape[float32] and SB is ConvexShape[float32]:
    gjkClosestDirectCC32(sA, xfA, sB, xfB, initialDir, relTol, absTol, maxIter)
  elif SA is ConvexShape[float64] and SB is ConvexShape[float64]:
    gjkClosestDirectCC64(sA, xfA, sB, xfB, initialDir, relTol, absTol, maxIter)
  elif SA is ConvexShape[float32] and SB is TriShape[float32]:
    gjkClosestDirectCT32(sA, xfA, sB, xfB, initialDir, relTol, absTol, maxIter)
  elif SA is ConvexShape[float64] and SB is TriShape[float64]:
    gjkClosestDirectCT64(sA, xfA, sB, xfB, initialDir, relTol, absTol, maxIter)
  elif SA is TriShape[float32] and SB is ConvexShape[float32]:
    gjkClosestDirectTC32(sA, xfA, sB, xfB, initialDir, relTol, absTol, maxIter)
  elif SA is TriShape[float64] and SB is ConvexShape[float64]:
    gjkClosestDirectTC64(sA, xfA, sB, xfB, initialDir, relTol, absTol, maxIter)
  else:
    cast[GjkResult[T]](cgRccd.bridgeGjkClosestDirect[T, SA, SB, Transform[T]](
      sA, xfA, sB, xfB, toCgV(initialDir), relTol, absTol, maxIter,
    ))

proc toiQApcaCC32(sA: ConvexShape[float32]; mA: RigidMotion[float32]; sB: ConvexShape[float32]; mB: RigidMotion[float32];
                  tMax, targetDist: float32; maxIter: int): ToiResult[float32] {.inline, gcsafe.} =
  cast[ToiResult[float32]](cgRccd.bridgeToiQApca[float32, ConvexShape[float32], ConvexShape[float32], RigidMotion[float32]](
    sA, mA, sB, mB, tMax, targetDist, maxIter))
proc toiQApcaCC64(sA: ConvexShape[float64]; mA: RigidMotion[float64]; sB: ConvexShape[float64]; mB: RigidMotion[float64];
                  tMax, targetDist: float64; maxIter: int): ToiResult[float64] {.inline, gcsafe.} =
  cast[ToiResult[float64]](cgRccd.bridgeToiQApca[float64, ConvexShape[float64], ConvexShape[float64], RigidMotion[float64]](
    sA, mA, sB, mB, tMax, targetDist, maxIter))
proc toiQApcaCT32(sA: ConvexShape[float32]; mA: RigidMotion[float32]; sB: TriShape[float32]; mB: RigidMotion[float32];
                  tMax, targetDist: float32; maxIter: int): ToiResult[float32] {.inline, gcsafe.} =
  cast[ToiResult[float32]](cgRccd.bridgeToiQApca[float32, ConvexShape[float32], TriShape[float32], RigidMotion[float32]](
    sA, mA, sB, mB, tMax, targetDist, maxIter))
proc toiQApcaCT64(sA: ConvexShape[float64]; mA: RigidMotion[float64]; sB: TriShape[float64]; mB: RigidMotion[float64];
                  tMax, targetDist: float64; maxIter: int): ToiResult[float64] {.inline, gcsafe.} =
  cast[ToiResult[float64]](cgRccd.bridgeToiQApca[float64, ConvexShape[float64], TriShape[float64], RigidMotion[float64]](
    sA, mA, sB, mB, tMax, targetDist, maxIter))
proc toiQApcaTC32(sA: TriShape[float32]; mA: RigidMotion[float32]; sB: ConvexShape[float32]; mB: RigidMotion[float32];
                  tMax, targetDist: float32; maxIter: int): ToiResult[float32] {.inline, gcsafe.} =
  cast[ToiResult[float32]](cgRccd.bridgeToiQApca[float32, TriShape[float32], ConvexShape[float32], RigidMotion[float32]](
    sA, mA, sB, mB, tMax, targetDist, maxIter))
proc toiQApcaTC64(sA: TriShape[float64]; mA: RigidMotion[float64]; sB: ConvexShape[float64]; mB: RigidMotion[float64];
                  tMax, targetDist: float64; maxIter: int): ToiResult[float64] {.inline, gcsafe.} =
  cast[ToiResult[float64]](cgRccd.bridgeToiQApca[float64, TriShape[float64], ConvexShape[float64], RigidMotion[float64]](
    sA, mA, sB, mB, tMax, targetDist, maxIter))

proc toiQApcaAbs[T: SomeFloat; SA, SB](
  sA: SA; mA: RigidMotion[T];
  sB: SB; mB: RigidMotion[T];
  tMax: T; targetDist: T; maxIter: int;
): ToiResult[T] {.gcsafe.} =
  when SA is ConvexShape[float32] and SB is ConvexShape[float32]:
    toiQApcaCC32(sA, mA, sB, mB, tMax, targetDist, maxIter)
  elif SA is ConvexShape[float64] and SB is ConvexShape[float64]:
    toiQApcaCC64(sA, mA, sB, mB, tMax, targetDist, maxIter)
  elif SA is ConvexShape[float32] and SB is TriShape[float32]:
    toiQApcaCT32(sA, mA, sB, mB, tMax, targetDist, maxIter)
  elif SA is ConvexShape[float64] and SB is TriShape[float64]:
    toiQApcaCT64(sA, mA, sB, mB, tMax, targetDist, maxIter)
  elif SA is TriShape[float32] and SB is ConvexShape[float32]:
    toiQApcaTC32(sA, mA, sB, mB, tMax, targetDist, maxIter)
  elif SA is TriShape[float64] and SB is ConvexShape[float64]:
    toiQApcaTC64(sA, mA, sB, mB, tMax, targetDist, maxIter)
  else:
    cast[ToiResult[T]](cgRccd.bridgeToiQApca[T, SA, SB, RigidMotion[T]](
      sA, mA, sB, mB, tMax, targetDist, maxIter,
    ))

proc toiQApca*[T: SomeFloat; SA, SB](
  sA: SA; mA: RigidMotion[T];
  sB: SB; mB: RigidMotion[T];
  tMax: T = T(1);
  targetDist: T = T(1e-4);
  maxIter: int = 64;
): ToiResult[T] {.gcsafe.} =
  ## Quadratic Axial-Projection Conservative Advancement (Q-APCA).
  ## Runs in B-relative coordinates: both motions are translated by -mB.pos0 (the
  ## sweep is translation-invariant; rotations act about each body's own pos0), and
  ## the witness points are translated back. This keeps GJK witness differences free
  ## of absolute-coordinate rounding: in float32 near |x| ~ 2 m a 1e-5 m gap otherwise
  ## carries normal noise of order 1e-2 (OQ-S81-6, Note 326).
  let o = mB.pos0
  var a = mA
  var b = mB
  a.pos0 = mA.pos0 - o
  b.pos0 = zeroVec3[T]()
  result = toiQApcaAbs(sA, a, sB, b, tMax, targetDist, maxIter)
  result.pointA = result.pointA + o
  result.pointB = result.pointB + o
