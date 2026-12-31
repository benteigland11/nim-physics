## Exact analytic narrowphase collision fast-paths and unified shape dispatcher
## parameterized over `T: SomeFloat`.
##
## Fast-paths:
## - Sphere-Sphere
## - Sphere-Capsule
## - Capsule-Capsule (exact segment-segment closest points, parallel-safe)
## - Sphere-Box (outside clamping + inside minimum-face escape)
## - Box-Box (15-axis SAT with Gregorius GDC 2015 face-over-edge bias,
##   Sutherland-Hodgman face clipping, edge-edge closest points, 4-pt reduction)
## - General Convex-Convex fallback via local-origin GJK + float64 EPA.

import std/math
import ../math/[scalar, vec3, mat3, quat, transform]
import ./shapes
import ./manifold
import ./gjk_epa
import ../numerical_validation

func closestPointsSegments*[T: SomeFloat](
  p1, q1, p2, q2: Vec3[T];
): tuple[c1, c2: Vec3[T], s, t: T] =
  ## Ericson RTCD §5.1.9 exact closest points between 3D segments [p1,q1] and [p2,q2].
  let d1 = q1 - p1
  let d2 = q2 - p2
  let r = p1 - p2
  let a = dot(d1, d1)
  let e = dot(d2, d2)
  let f = dot(d2, r)
  let tol = eps[T]() * eps[T]()

  var s = T(0)
  var t = T(0)

  if a <= tol and e <= tol:
    return (p1, p2, T(0), T(0))

  if a <= tol:
    s = T(0)
    t = clamp(f / e, T(0), T(1))
  else:
    let c = dot(d1, r)
    if e <= tol:
      t = T(0)
      s = clamp(-c / a, T(0), T(1))
    else:
      let b = dot(d1, d2)
      let denom = a * e - b * b
      if denom > tol:
        s = clamp((b * f - c * e) / denom, T(0), T(1))
      else:
        s = T(0)
      t = (b * s + f) / e
      if t < T(0):
        t = T(0)
        s = clamp(-c / a, T(0), T(1))
      elif t > T(1):
        t = T(1)
        s = clamp((b - c) / a, T(0), T(1))

  (p1 + d1 * s, p2 + d2 * t, s, t)

func makeSingleContact[T: SomeFloat](
  normal, worldA, worldB: Vec3[T];
  penetration: T;
  xfA, xfB: Transform[T];
  featureId: uint64 = 0'u64;
): ContactManifold[T] =
  result = ContactManifold[T](normal: normal, count: 1)
  let invA = inverse(xfA)
  let invB = inverse(xfB)
  result.points[0] = ContactPoint[T](
    worldA: worldA,
    worldB: worldB,
    localA: transformPoint(invA, worldA),
    localB: transformPoint(invB, worldB),
    penetration: penetration,
    featureId: featureId,
  )

func collideSphereSphere*[T: SomeFloat](
  rA: T; xfA: Transform[T];
  rB: T; xfB: Transform[T];
): ContactManifold[T] =
  let diff = xfB.translation - xfA.translation
  let distSq = lengthSq(diff)
  let rSum = rA + rB
  if distSq > rSum * rSum:
    return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)

  let dist = sqrt(distSq)
  let (n, ok) = tryNormalize(diff)
  let normal = if ok: n else: vec3(T(0), T(1), T(0))
  let depth = rSum - dist
  let wA = xfA.translation + normal * rA
  let wB = xfB.translation - normal * rB
  makeSingleContact(normal, wA, wB, depth, xfA, xfB, 1'u64)

func collideSphereCapsule*[T: SomeFloat](
  rA: T; xfA: Transform[T];
  halfHeightB, rB: T; xfB: Transform[T];
): ContactManifold[T] =
  let axisB = rotate(xfB.rotation, vec3(T(0), halfHeightB, T(0)))
  let b0 = xfB.translation - axisB
  let b1 = xfB.translation + axisB
  let seg = b1 - b0
  let segLenSq = lengthSq(seg)
  let t =
    if segLenSq > eps[T]() * eps[T]():
      clamp(dot(xfA.translation - b0, seg) / segLenSq, T(0), T(1))
    else:
      T(0.5)
  let closestB = b0 + seg * t
  let diff = closestB - xfA.translation
  let distSq = lengthSq(diff)
  let rSum = rA + rB
  if distSq > rSum * rSum:
    return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)

  let dist = sqrt(distSq)
  let (n, ok) = tryNormalize(diff)
  let normal = if ok: n else: vec3(T(0), T(1), T(0))
  let depth = rSum - dist
  let wA = xfA.translation + normal * rA
  let wB = closestB - normal * rB
  makeSingleContact(normal, wA, wB, depth, xfA, xfB, 2'u64)

func collideCapsuleCapsule*[T: SomeFloat](
  halfHeightA, rA: T; xfA: Transform[T];
  halfHeightB, rB: T; xfB: Transform[T];
): ContactManifold[T] =
  let axisA = rotate(xfA.rotation, vec3(T(0), halfHeightA, T(0)))
  let a0 = xfA.translation - axisA
  let a1 = xfA.translation + axisA
  let axisB = rotate(xfB.rotation, vec3(T(0), halfHeightB, T(0)))
  let b0 = xfB.translation - axisB
  let b1 = xfB.translation + axisB

  let (cA, cB, _, _) = closestPointsSegments(a0, a1, b0, b1)
  let diff = cB - cA
  let distSq = lengthSq(diff)
  let rSum = rA + rB
  if distSq > rSum * rSum:
    return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)

  let dist = sqrt(distSq)
  let (n, ok) = tryNormalize(diff)
  let normal =
    if ok:
      n
    else:
      # Coincident segments: pick deterministic axis perpendicular to segment A.
      let perp = cross(axisA, vec3(T(1), T(0), T(0)))
      let (p1, ok1) = tryNormalize(perp)
      if ok1: p1 else: vec3(T(0), T(0), T(1))

  let depth = rSum - dist
  let wA = cA + normal * rA
  let wB = cB - normal * rB
  makeSingleContact(normal, wA, wB, depth, xfA, xfB, 3'u64)

func collideSphereBox*[T: SomeFloat](
  rA: T; xfA: Transform[T];
  heB: Vec3[T]; xfB: Transform[T];
  margin: T = T(0);
): ContactManifold[T] =
  ## `margin` > 0 also reports a separated (speculative) contact up to that gap, with
  ## negative penetration and the exact analytic normal (Slice 81, Note 326).
  let invB = inverse(xfB)
  let centerInB = transformPoint(invB, xfA.translation)
  let clamped = vec3(
    clamp(centerInB.x, -heB.x, heB.x),
    clamp(centerInB.y, -heB.y, heB.y),
    clamp(centerInB.z, -heB.z, heB.z),
  )
  let deltaLocal = clamped - centerInB # points from sphere A toward box B
  let distSq = lengthSq(deltaLocal)

  let reach = rA + margin
  if distSq > reach * reach:
    return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)

  if distSq > eps[T]() * eps[T]():
    let dist = sqrt(distSq)
    let normalLocal = deltaLocal / dist
    let normalWorld = rotate(xfB.rotation, normalLocal)
    let depth = rA - dist
    let wB = transformPoint(xfB, clamped)
    let wA = xfA.translation + normalWorld * rA
    return makeSingleContact(normalWorld, wA, wB, depth, xfA, xfB, 4'u64)

  # Sphere center is inside box B: escape along shallowest face axis.
  let dx = heB.x - abs(centerInB.x)
  let dy = heB.y - abs(centerInB.y)
  let dz = heB.z - abs(centerInB.z)
  var normalLocal: Vec3[T]
  var facePtLocal = centerInB
  var faceDist: T

  if dx <= dy and dx <= dz:
    let sgn = if centerInB.x >= T(0): T(1) else: T(-1)
    # Outward box face normal is sgn * X; A->B normal points opposite (-sgn * X)
    normalLocal = vec3(-sgn, T(0), T(0))
    facePtLocal.x = sgn * heB.x
    faceDist = dx
  elif dy <= dz:
    let sgn = if centerInB.y >= T(0): T(1) else: T(-1)
    normalLocal = vec3(T(0), -sgn, T(0))
    facePtLocal.y = sgn * heB.y
    faceDist = dy
  else:
    let sgn = if centerInB.z >= T(0): T(1) else: T(-1)
    normalLocal = vec3(T(0), T(0), -sgn)
    facePtLocal.z = sgn * heB.z
    faceDist = dz

  let normalWorld = rotate(xfB.rotation, normalLocal)
  let depth = rA + faceDist
  let wB = transformPoint(xfB, facePtLocal)
  let wA = xfA.translation + normalWorld * rA
  makeSingleContact(normalWorld, wA, wB, depth, xfA, xfB, 5'u64)

func boxFaceVertsCCW[T: SomeFloat](
  he: Vec3[T];
  xf: Transform[T];
  axisIdx: int;
  sign: T;
): array[4, Vec3[T]] =
  ## Returns the 4 world-space vertices of box face `sign * localAxis[axisIdx]`
  ## in strict CCW order when viewed from outside the box (looking along -normal).
  let r = toMat3(xf.rotation)
  let ax = [r.cols[0], r.cols[1], r.cols[2]]
  let h = [he.x, he.y, he.z]
  let uIdx = (axisIdx + 1) mod 3
  let vIdx = (axisIdx + 2) mod 3
  let n = ax[axisIdx] * sign
  let u = ax[uIdx] * h[uIdx]
  # Ensure (u x v) points along n for CCW winding viewed from outside.
  let v = ax[vIdx] * (h[vIdx] * sign)
  let faceCenter = xf.translation + n * h[axisIdx]
  [
    faceCenter - u - v,
    faceCenter + u - v,
    faceCenter + u + v,
    faceCenter - u + v,
  ]

func boxSupportEdge[T: SomeFloat](
  he: Vec3[T];
  xf: Transform[T];
  axisIdx: int;
  dirWorld: Vec3[T];
): tuple[p0, p1: Vec3[T]] =
  ## Returns the endpoints of the box edge parallel to local `axisIdx` furthest in `dirWorld`.
  let r = toMat3(xf.rotation)
  let ax = [r.cols[0], r.cols[1], r.cols[2]]
  let h = [he.x, he.y, he.z]
  var mid = xf.translation
  for k in 0 .. 2:
    if k == axisIdx: continue
    let sgn = if dot(dirWorld, ax[k]) >= T(0): T(1) else: T(-1)
    mid = mid + ax[k] * (sgn * h[k])
  let halfEdge = ax[axisIdx] * h[axisIdx]
  (mid - halfEdge, mid + halfEdge)

func collideBoxBox*[T: SomeFloat](
  heA: Vec3[T]; xfA: Transform[T];
  heB: Vec3[T]; xfB: Transform[T];
): ContactManifold[T] =
  ## Exact 15-axis OBB-OBB SAT with Gregorius GDC 2015 face-over-edge bias,
  ## Sutherland-Hodgman face clipping for face contacts, and closest-segment
  ## points for edge-edge contacts.
  let rA = toMat3(xfA.rotation)
  let rB = toMat3(xfB.rotation)
  let axA = [rA.cols[0], rA.cols[1], rA.cols[2]]
  let axB = [rB.cols[0], rB.cols[1], rB.cols[2]]
  let hA = [heA.x, heA.y, heA.z]
  let hB = [heB.x, heB.y, heB.z]
  let dCenter = xfB.translation - xfA.translation

  # Precompute R[i][j] = dot(axA[i], axB[j]) and absR[i][j] + eps for parallel guard.
  var R: array[3, array[3, T]]
  var absR: array[3, array[3, T]]
  let parEps = T(1e-6)
  for i in 0 .. 2:
    for j in 0 .. 2:
      R[i][j] = dot(axA[i], axB[j])
      absR[i][j] = abs(R[i][j]) + parEps

  let tA = [dot(dCenter, axA[0]), dot(dCenter, axA[1]), dot(dCenter, axA[2])]

  var bestFacePen = T(1e30)
  var bestFaceAxis = -1 # 0..2: A's faces, 3..5: B's faces
  var bestFaceNormal = vec3(T(1), T(0), T(0))

  # 1. Face axes of A (0..2)
  for i in 0 .. 2:
    let ra = hA[i]
    let rb = hB[0] * absR[i][0] + hB[1] * absR[i][1] + hB[2] * absR[i][2]
    let pen = (ra + rb) - abs(tA[i])
    if pen < T(0):
      return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)
    if pen < bestFacePen:
      bestFacePen = pen
      bestFaceAxis = i
      bestFaceNormal = if tA[i] >= T(0): axA[i] else: -axA[i]

  # 2. Face axes of B (3..5)
  for j in 0 .. 2:
    let ra = hA[0] * absR[0][j] + hA[1] * absR[1][j] + hA[2] * absR[2][j]
    let rb = hB[j]
    let dist = dot(dCenter, axB[j])
    let pen = (ra + rb) - abs(dist)
    if pen < T(0):
      return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)
    if pen < bestFacePen:
      bestFacePen = pen
      bestFaceAxis = 3 + j
      bestFaceNormal = if dist >= T(0): axB[j] else: -axB[j]

  if bestFaceAxis < 0:
    recordBoxBoxFallback()
    return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)

  # 3. 9 Edge-edge cross axes Ai x Bj
  var bestEdgePen = T(1e30)
  var bestEdgeA = -1
  var bestEdgeB = -1
  var bestEdgeNormal = vec3(T(1), T(0), T(0))

  for i in 0 .. 2:
    for j in 0 .. 2:
      let crossAxis = cross(axA[i], axB[j])
      let lenSq = lengthSq(crossAxis)
      if lenSq <= T(1e-8):
        continue
      let invLen = T(1) / sqrt(lenSq)
      var axis = crossAxis * invLen
      if dot(axis, dCenter) < T(0):
        axis = -axis
      let ra =
        hA[0] * abs(dot(axA[0], axis)) +
        hA[1] * abs(dot(axA[1], axis)) +
        hA[2] * abs(dot(axA[2], axis))
      let rb =
        hB[0] * abs(dot(axB[0], axis)) +
        hB[1] * abs(dot(axB[1], axis)) +
        hB[2] * abs(dot(axB[2], axis))
      let pen = (ra + rb) - abs(dot(dCenter, axis))
      if pen < T(0):
        return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)
      if pen < bestEdgePen:
        bestEdgePen = pen
        bestEdgeA = i
        bestEdgeB = j
        bestEdgeNormal = axis

  # Gregorius GDC 2015 face-over-edge bias: prefer face contact unless edge penetration
  # is meaningfully smaller than face penetration.
  let edgeBiasRel = T(0.95)
  let edgeBiasAbs = when sizeof(T) == 4: T(1e-4) else: T(1e-8)

  if bestEdgeA >= 0 and bestEdgePen + edgeBiasAbs < edgeBiasRel * bestFacePen:
    # Edge-edge contact
    let (a0, a1) = boxSupportEdge(heA, xfA, bestEdgeA, bestEdgeNormal)
    let (b0, b1) = boxSupportEdge(heB, xfB, bestEdgeB, -bestEdgeNormal)
    let (cA, cB, _, _) = closestPointsSegments(a0, a1, b0, b1)
    let fid = packFeatureId(uint8(bestEdgeA), uint8(bestEdgeB), 0xff'u8, 0xff'u8)
    return makeSingleContact(bestEdgeNormal, cA, cB, bestEdgePen, xfA, xfB, fid)

  # Face contact: clip incident face against reference face side planes.
  let refIsA = bestFaceAxis < 3
  let refAxisIdx = if refIsA: bestFaceAxis else: bestFaceAxis - 3
  let refAxWorld = if refIsA: axA[refAxisIdx] else: axB[refAxisIdx]
  # Outward reference face normal points toward the incident box.
  let refNormal = if refIsA: bestFaceNormal else: -bestFaceNormal
  let refSign = if dot(refNormal, refAxWorld) >= T(0): T(1) else: T(-1)
  let refFaceId = uint8(refAxisIdx * 2 + (if refSign > T(0): 0 else: 1))

  # Find most anti-parallel face on the incident box.
  let incAx = if refIsA: axB else: axA
  var incAxisIdx = 0
  var minDot = T(1e30)
  var incSign = T(1)
  for k in 0 .. 2:
    let d = dot(incAx[k], refNormal)
    if d < minDot:
      minDot = d
      incAxisIdx = k
      incSign = T(1)
    if -d < minDot:
      minDot = -d
      incAxisIdx = k
      incSign = T(-1)
  let incFaceId = uint8(incAxisIdx * 2 + (if incSign > T(0): 0 else: 1))

  let refVerts =
    if refIsA: boxFaceVertsCCW(heA, xfA, refAxisIdx, refSign)
    else: boxFaceVertsCCW(heB, xfB, refAxisIdx, refSign)
  let incVerts =
    if refIsA: boxFaceVertsCCW(heB, xfB, incAxisIdx, incSign)
    else: boxFaceVertsCCW(heA, xfA, incAxisIdx, incSign)

  let tol = when sizeof(T) == 4: T(1e-4) else: T(1e-9)
  clipFacesToManifold(
    refVerts, incVerts, refNormal,
    xfA, xfB,
    refFaceId, incFaceId,
    maxDist = tol,
    flipNormal = not refIsA,
  )

proc collideShapes*[T: SomeFloat](
  a: ConvexShape[T]; xfA: Transform[T];
  b: ConvexShape[T]; xfB: Transform[T];
): ContactManifold[T] =
  ## Unified narrowphase dispatcher: analytic fast-paths first, with local-origin
  ## GJK + float64 EPA fallback for general convex pairs.
  case a.kind
  of skSphere:
    case b.kind
    of skSphere:
      return collideSphereSphere(a.radius, xfA, b.radius, xfB)
    of skCapsule:
      return collideSphereCapsule(a.radius, xfA, b.halfHeight, b.capsuleRadius, xfB)
    of skBox:
      return collideSphereBox(a.radius, xfA, b.halfExtents, xfB)
    of skConvexHull:
      discard
  of skCapsule:
    case b.kind
    of skSphere:
      var m = collideSphereCapsule(b.radius, xfB, a.halfHeight, a.capsuleRadius, xfA)
      if m.count > 0:
        m.normal = -m.normal
        for i in 0 ..< m.count:
          swap(m.points[i].worldA, m.points[i].worldB)
          swap(m.points[i].localA, m.points[i].localB)
      return m
    of skCapsule:
      return collideCapsuleCapsule(a.halfHeight, a.capsuleRadius, xfA, b.halfHeight, b.capsuleRadius, xfB)
    else:
      discard
  of skBox:
    case b.kind
    of skSphere:
      var m = collideSphereBox(b.radius, xfB, a.halfExtents, xfA)
      if m.count > 0:
        m.normal = -m.normal
        for i in 0 ..< m.count:
          swap(m.points[i].worldA, m.points[i].worldB)
          swap(m.points[i].localA, m.points[i].localB)
      return m
    of skBox:
      return collideBoxBox(a.halfExtents, xfA, b.halfExtents, xfB)
    else:
      discard
  of skConvexHull:
    discard

  let res = gjkEpaConvexMargin(a, xfA, b, xfB)
  if not res.hit:
    return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)
  makeSingleContact(res.normal, res.pointA, res.pointB, res.depth, xfA, xfB, 0x1000'u64)
