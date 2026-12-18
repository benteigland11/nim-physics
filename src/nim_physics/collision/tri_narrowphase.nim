## Zero-allocation Convex-vs-Triangle Narrowphase and Normal-Cone Multi-Manifold
## Clustering for StaticTriMesh and HeightField terrain parameterized over `T: SomeFloat`.
##
## Reuses:
## - `cg/universal_contact_manifold3d_nim` v1.1.0 (`clipPolygonAgainstPlaneInto`,
##   `clusterContactsByNormalInto`)
## - Stack-buffered zero-closure GJK + float64 EPA for `skConvexHull` vs triangle

import std/[fenv, math]
import ../math/[scalar, vec3, mat3, quat, transform, aabb]
import ./shapes
import ./manifold
import ./analytic
import ./static_bvh
import ./heightfield
from ../../../cg/universal_contact_manifold3d_nim/src/contact_manifold3d_lib as cm_w import nil

const
  MaxTerrainManifolds* = 4
  MaxCandidateTris* = 256
  MaxRawTriContacts* = 128
  DefaultClusterCosThreshold* = 0.9659258262890683 ## cos(15 deg)

type
  RawTriContact*[T: SomeFloat] = object
    worldTerrain*: Vec3[T]
    worldConvex*: Vec3[T]
    normal*: Vec3[T]     ## unit vector from terrain to convex
    penetration*: T
    featureId*: uint64

func toCmVec[T: SomeFloat](v: Vec3[T]): cm_w.Vec3[T] {.inline.} =
  cm_w.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCmVec[T: SomeFloat](v: cm_w.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func closestPointOnTriangle*[T: SomeFloat](
  p, a, b, c: Vec3[T];
): tuple[point: Vec3[T], region: int] {.inline, gcsafe.} =
  ## Ericson RTCD §5.1.5 exact closest point on triangle (a, b, c) with Voronoi region:
  ## 0=face, 1=edge01(ab), 2=edge12(bc), 3=edge20(ca), 4=v0(a), 5=v1(b), 6=v2(c).
  let ab = b - a
  let ac = c - a
  let ap = p - a
  let d1 = dot(ab, ap)
  let d2 = dot(ac, ap)
  if d1 <= T(0) and d2 <= T(0):
    return (a, 4)

  let bp = p - b
  let d3 = dot(ab, bp)
  let d4 = dot(ac, bp)
  if d3 >= T(0) and d4 <= d3:
    return (b, 5)

  let vc = d1 * d4 - d3 * d2
  if vc <= T(0) and d1 >= T(0) and d3 <= T(0):
    let v = d1 / (d1 - d3)
    return (a + ab * v, 1)

  let cp = p - c
  let d5 = dot(ab, cp)
  let d6 = dot(ac, cp)
  if d6 >= T(0) and d5 <= d6:
    return (c, 6)

  let vb = d5 * d2 - d1 * d6
  if vb <= T(0) and d2 >= T(0) and d6 <= T(0):
    let w = d2 / (d2 - d6)
    return (a + ac * w, 3)

  let va = d3 * d6 - d5 * d4
  if va <= T(0) and (d4 - d3) >= T(0) and (d5 - d6) >= T(0):
    let w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
    return (b + (c - b) * w, 2)

  let denom = T(1) / (va + vb + vc)
  let v = vb * denom
  let w = vc * denom
  (a + ab * v + ac * w, 0)

func classifyPointOnTriangle*[T: SomeFloat](
  p, a, b, c: Vec3[T];
): int {.inline, gcsafe.} =
  ## Classifies a point lying near/on triangle (a, b, c) into Voronoi region 0..6.
  let ab = b - a
  let ac = c - a
  let n = cross(ab, ac)
  let areaSq = lengthSq(n)
  if areaSq <= T(1e-20):
    return 0
  let invAreaSq = T(1) / areaSq
  let u = dot(cross(p - a, ac), n) * invAreaSq
  let v = dot(cross(ab, p - a), n) * invAreaSq
  let w = T(1) - u - v
  let edgeTol = T(1e-3)
  let onU = u <= edgeTol
  let onV = v <= edgeTol
  let onW = w <= edgeTol
  if onU and onV: return 4 # near a (w~1)
  if onV and onW: return 5 # near b (u~1)
  if onU and onW: return 6 # near c (v~1)
  if onV: return 1         # edge ab
  if onW: return 2         # edge bc
  if onU: return 3         # edge ca
  0

func addRawContact[T: SomeFloat](
  rawBuf: var array[MaxRawTriContacts, cm_w.RawClusterContact3D[T]];
  rawCount: var int;
  worldTerrain, worldConvex, normal: Vec3[T];
  penetration: T;
  featureId: uint64;
) {.inline, gcsafe.} =
  if rawCount < MaxRawTriContacts:
    rawBuf[rawCount] = cm_w.RawClusterContact3D[T](
      pointRef: toCmVec(worldTerrain),
      pointInc: toCmVec(worldConvex),
      normal: toCmVec(normal),
      penetration: penetration,
      featureId: featureId,
    )
    inc rawCount

func collideSphereVsTriangle[T: SomeFloat](
  centerLocal: Vec3[T];
  radius: T;
  v0, v1, v2, triNormal: Vec3[T];
  activeMask: uint8;
  triId: uint32;
  xfTerrain: Transform[T];
  speculativeMargin: T;
  rawBuf: var array[MaxRawTriContacts, cm_w.RawClusterContact3D[T]];
  rawCount: var int;
) {.inline, gcsafe.} =
  let (closest, region) = closestPointOnTriangle(centerLocal, v0, v1, v2)
  let diff = centerLocal - closest
  let distSq = lengthSq(diff)
  let maxDist = radius + speculativeMargin
  if distSq > maxDist * maxDist:
    return

  let signedPlaneDist = dot(centerLocal - v0, triNormal)
  if signedPlaneDist < -radius:
    # Sphere center is far behind the one-sided triangle face
    return

  let epsSq = eps[T]() * eps[T]()
  var rawNormal: Vec3[T]
  var dist: T
  if distSq > epsSq:
    dist = sqrt(distSq)
    rawNormal = diff * (T(1) / dist)
    if region == 0 and signedPlaneDist < T(0):
      rawNormal = triNormal
  else:
    dist = T(0)
    rawNormal = triNormal

  let fixedNormal = fixupInternalEdgeNormal(triNormal, activeMask, rawNormal, region)
  let pen =
    if region == 0 or fixedNormal != rawNormal:
      radius - dot(centerLocal - closest, fixedNormal)
    else:
      radius - dist

  if pen < -speculativeMargin:
    return

  let isVoidedEdge = region != 0 and fixedNormal != rawNormal
  # When an internal edge normal is voided to triNormal, project contact onto the
  # triangle plane directly beneath the sphere along fixedNormal (zero spurious lever arm).
  let localTerrain =
    if isVoidedEdge: centerLocal - fixedNormal * dot(centerLocal - closest, fixedNormal)
    else: closest
  let localConvex = centerLocal - fixedNormal * radius
  let wTerrain = transformPoint(xfTerrain, localTerrain)
  let wConvex = transformPoint(xfTerrain, localConvex)
  let wNormal = normalizeSafe(transformVector(xfTerrain, fixedNormal))
  # Bit 62 marks a voided internal-edge contact (for Terdiman face-priority suppression).
  # Bit 61 marks a true face or coplanar-edge contact.
  let isCoplanarEdge = region != 0 and dot(rawNormal, triNormal) > T(0.9999)
  let fid =
    if region == 0 or isCoplanarEdge: (1'u64 shl 61)
    elif isVoidedEdge: (1'u64 shl 62)
    else: (uint64(triId) shl 8) or uint64(region)
  addRawContact(rawBuf, rawCount, wTerrain, wConvex, wNormal, pen, fid)

func collideCapsuleVsTriangle[T: SomeFloat](
  pALocal, pBLocal: Vec3[T];
  radius: T;
  v0, v1, v2, triNormal: Vec3[T];
  activeMask: uint8;
  triId: uint32;
  xfTerrain: Transform[T];
  speculativeMargin: T;
  rawBuf: var array[MaxRawTriContacts, cm_w.RawClusterContact3D[T]];
  rawCount: var int;
) {.inline, gcsafe.} =
  let seg = pBLocal - pALocal
  let segLenSq = lengthSq(seg)
  if segLenSq <= eps[T]() * eps[T]():
    collideSphereVsTriangle(pALocal, radius, v0, v1, v2, triNormal, activeMask, triId, xfTerrain, speculativeMargin, rawBuf, rawCount)
    return

  let segLen = sqrt(segLenSq)
  let segDir = seg * (T(1) / segLen)

  # Fast path for nearly parallel capsule resting flat on triangle: clip segment onto triangle interior
  if abs(dot(segDir, triNormal)) < T(0.05):
    let dA = dot(pALocal - v0, triNormal)
    let dB = dot(pBLocal - v0, triNormal)
    let minD = min(dA, dB)
    let maxD = max(dA, dB)
    if maxD >= -radius and minD <= radius + speculativeMargin:
      var t0 = T(0)
      var t1 = T(1)
      var clippedValid = true
      let verts = [v0, v1, v2]
      for e in 0 ..< 3:
        let ea = verts[e]
        let eb = verts[(e + 1) mod 3]
        let edgeOut = cross(eb - ea, triNormal)
        let fA = dot(edgeOut, pALocal - ea)
        let fB = dot(edgeOut, pBLocal - ea)
        let df = fB - fA
        if fA > T(0) and fB > T(0):
          clippedValid = false
          break
        elif fA > T(0) and df < T(0):
          let tHit = -fA / df
          if tHit > t0: t0 = tHit
        elif fB > T(0) and df > T(0):
          let tHit = -fA / df
          if tHit < t1: t1 = tHit
        if t0 > t1:
          clippedValid = false
          break

      if clippedValid and (t1 - t0) > T(1e-4):
        let ts = [t0, t1]
        var emitted = 0
        for idx in 0 .. 1:
          let pt = pALocal + seg * ts[idx]
          let planeDist = dot(pt - v0, triNormal)
          let pen = radius - planeDist
          if pen >= -speculativeMargin and planeDist >= -radius:
            let localTerrain = pt - triNormal * planeDist
            let localConvex = pt - triNormal * radius
            let wTerrain = transformPoint(xfTerrain, localTerrain)
            let wConvex = transformPoint(xfTerrain, localConvex)
            let wNormal = normalizeSafe(transformVector(xfTerrain, triNormal))
            let fid = (1'u64 shl 61) or uint64(16 + idx)
            addRawContact(rawBuf, rawCount, wTerrain, wConvex, wNormal, pen, fid)
            inc emitted
        if emitted > 0:
          return

  # General closest point between segment [pA, pB] and triangle (v0, v1, v2)
  var bestDistSq = T(1e30)
  var bestSegPt = pALocal
  var bestTriPt = v0
  var bestRegion = 0

  # 1. Segment intersection with triangle plane (face priority)
  let dA = dot(pALocal - v0, triNormal)
  let dB = dot(pBLocal - v0, triNormal)
  if (dA >= T(0) and dB <= T(0)) or (dA <= T(0) and dB >= T(0)):
    let denom = dA - dB
    if abs(denom) > eps[T]():
      let tPlane = clamp(dA / denom, T(0), T(1))
      let pInt = pALocal + seg * tPlane
      let (cp, reg) = closestPointOnTriangle(pInt, v0, v1, v2)
      let sq = lengthSq(pInt - cp)
      if sq < bestDistSq:
        bestDistSq = sq
        bestSegPt = pInt
        bestTriPt = cp
        bestRegion = reg

  # 2. Endpoints against triangle
  for endIdx in 0 .. 1:
    let ep = if endIdx == 0: pALocal else: pBLocal
    let (cp, reg) = closestPointOnTriangle(ep, v0, v1, v2)
    let sq = lengthSq(ep - cp)
    if sq < bestDistSq or (abs(sq - bestDistSq) <= T(1e-7) and reg == 0 and bestRegion != 0):
      bestDistSq = sq
      bestSegPt = ep
      bestTriPt = cp
      bestRegion = reg

  # 3. Segment against each triangle edge
  let verts = [v0, v1, v2]
  for e in 0 ..< 3:
    let ea = verts[e]
    let eb = verts[(e + 1) mod 3]
    let (cSeg, cEdge, _, _) = closestPointsSegments(pALocal, pBLocal, ea, eb)
    let sq = lengthSq(cSeg - cEdge)
    if sq < bestDistSq - T(1e-7):
      bestDistSq = sq
      bestSegPt = cSeg
      bestTriPt = cEdge
      bestRegion = e + 1

  let maxDist = radius + speculativeMargin
  if bestDistSq > maxDist * maxDist:
    return

  let signedDist = dot(bestSegPt - v0, triNormal)
  if signedDist < -radius:
    return

  let diff = bestSegPt - bestTriPt
  let epsSq = eps[T]() * eps[T]()
  var rawNormal: Vec3[T]
  var dist: T
  if bestDistSq > epsSq:
    dist = sqrt(bestDistSq)
    rawNormal = diff * (T(1) / dist)
    if bestRegion == 0 and signedDist < T(0):
      rawNormal = triNormal
  else:
    dist = T(0)
    rawNormal = triNormal

  let fixedNormal = fixupInternalEdgeNormal(triNormal, activeMask, rawNormal, bestRegion)
  let pen =
    if bestRegion == 0 or fixedNormal != rawNormal:
      radius - dot(bestSegPt - bestTriPt, fixedNormal)
    else:
      radius - dist

  if pen < -speculativeMargin:
    return

  let localTerrain = bestTriPt
  let localConvex = bestSegPt - fixedNormal * radius
  let wTerrain = transformPoint(xfTerrain, localTerrain)
  let wConvex = transformPoint(xfTerrain, localConvex)
  let wNormal = normalizeSafe(transformVector(xfTerrain, fixedNormal))
  let isVoidedEdge = bestRegion != 0 and fixedNormal != rawNormal
  let fid =
    if bestRegion == 0: (1'u64 shl 61)
    elif isVoidedEdge: (1'u64 shl 62)
    else: (uint64(triId) shl 8) or uint64(bestRegion)
  addRawContact(rawBuf, rawCount, wTerrain, wConvex, wNormal, pen, fid)

func boxFaceVerts[T: SomeFloat](he: Vec3[T]; faceAxis: int; faceSign: T): array[4, Vec3[T]] {.inline.} =
  ## Returns 4 CCW vertices (viewed from outside) of the specified box face in box local space.
  let hx = he.x
  let hy = he.y
  let hz = he.z
  case faceAxis
  of 0:
    if faceSign > T(0):
      [vec3(hx, -hy, -hz), vec3(hx, hy, -hz), vec3(hx, hy, hz), vec3(hx, -hy, hz)]
    else:
      [vec3(-hx, -hy, hz), vec3(-hx, hy, hz), vec3(-hx, hy, -hz), vec3(-hx, -hy, -hz)]
  of 1:
    if faceSign > T(0):
      [vec3(-hx, hy, hz), vec3(hx, hy, hz), vec3(hx, hy, -hz), vec3(-hx, hy, -hz)]
    else:
      [vec3(-hx, -hy, -hz), vec3(hx, -hy, -hz), vec3(hx, -hy, hz), vec3(-hx, -hy, hz)]
  else:
    if faceSign > T(0):
      [vec3(-hx, -hy, hz), vec3(hx, -hy, hz), vec3(hx, hy, hz), vec3(-hx, hy, hz)]
    else:
      [vec3(hx, -hy, -hz), vec3(-hx, -hy, -hz), vec3(-hx, hy, -hz), vec3(hx, hy, -hz)]

func collideBoxVsTriangle[T: SomeFloat](
  he: Vec3[T];
  xfRel: Transform[T]; ## box in terrain local space
  invXfRel: Transform[T]; ## terrain in box local space
  v0, v1, v2, triNormalLocal: Vec3[T];
  activeMask: uint8;
  triId: uint32;
  xfTerrain: Transform[T];
  speculativeMargin: T;
  rawBuf: var array[MaxRawTriContacts, cm_w.RawClusterContact3D[T]];
  rawCount: var int;
) {.gcsafe.} =
  ## 13-axis SAT + Sutherland-Hodgman polygon clipping (via universal-contact-manifold3d-nim)
  ## in box local space, with Jolt ActiveEdges internal-edge normal voiding.
  let tv = [
    transformPoint(invXfRel, v0),
    transformPoint(invXfRel, v1),
    transformPoint(invXfRel, v2),
  ]
  let tn = normalizeSafe(transformVector(invXfRel, triNormalLocal))
  let te = [tv[1] - tv[0], tv[2] - tv[1], tv[0] - tv[2]]

  # Axis 0: triangle face normal (one-sided outward normal tn)
  let rBoxTri = he.x * abs(tn.x) + he.y * abs(tn.y) + he.z * abs(tn.z)
  let dTri = dot(tv[0], tn)
  let penTri = dTri + rBoxTri
  if penTri < -speculativeMargin:
    return
  # Reject if box is completely behind the triangle plane
  if dTri > rBoxTri + speculativeMargin:
    return

  var bestAxisKind = 0 # 0 = tri face, 1 = box face, 2 = edge-edge
  var bestPen = penTri
  var bestNormal = tn  # points from triangle to box in box local space
  var bestBoxAxis = 0
  var bestBoxSign = T(1)
  var bestTriEdge = 0
  var bestEdgeBoxAxis = 0

  # Axes 1..3: box face normals
  let faceBiasRel = T(1.01)
  let faceBiasAbs = T(1e-4)
  for a in 0 ..< 3:
    let t0 = if a == 0: tv[0].x elif a == 1: tv[0].y else: tv[0].z
    let t1 = if a == 0: tv[1].x elif a == 1: tv[1].y else: tv[1].z
    let t2 = if a == 0: tv[2].x elif a == 1: tv[2].y else: tv[2].z
    let tMin = min(t0, min(t1, t2))
    let tMax = max(t0, max(t1, t2))
    let rB = if a == 0: he.x elif a == 1: he.y else: he.z
    let pPos = rB - tMin # tri on +axis side, box pushed toward -axis
    let pNeg = tMax + rB # tri on -axis side, box pushed toward +axis
    let pen = min(pPos, pNeg)
    if pen < -speculativeMargin:
      return
    let sgn = if pPos < pNeg: T(-1) else: T(1)
    let ax =
      if a == 0: vec3(sgn, T(0), T(0))
      elif a == 1: vec3(T(0), sgn, T(0))
      else: vec3(T(0), T(0), sgn)
    # Only allow box-face normal to override triangle face if it doesn't point into the backface
    if dot(ax, tn) >= T(-0.1) and pen < bestPen - faceBiasAbs:
      # Check if this axis is purely a ghost internal-edge collision:
      # if the triangle has NO active edges and tn is reasonably aligned, keep tn.
      if activeMask != 0'u8 or abs(dot(ax, tn)) > T(0.95):
        bestPen = pen
        bestAxisKind = 1
        bestNormal = ax
        bestBoxAxis = a
        bestBoxSign = sgn

  # Axes 4..12: 9 edge-edge cross products
  let edgeBiasRel = T(1.03)
  let edgeBiasAbs = T(2e-4)
  for a in 0 ..< 3:
    let boxAx =
      if a == 0: vec3(T(1), T(0), T(0))
      elif a == 1: vec3(T(0), T(1), T(0))
      else: vec3(T(0), T(0), T(1))
    for e in 0 ..< 3:
      let cr = cross(boxAx, te[e])
      let sq = lengthSq(cr)
      if sq <= T(1e-12):
        continue
      var ax = cr * (T(1) / sqrt(sq))
      let rB = he.x * abs(ax.x) + he.y * abs(ax.y) + he.z * abs(ax.z)
      let p0 = dot(tv[0], ax)
      let p1 = dot(tv[1], ax)
      let p2 = dot(tv[2], ax)
      let tMin = min(p0, min(p1, p2))
      let tMax = max(p0, max(p1, p2))
      let pPos = rB - tMin
      let pNeg = tMax + rB
      let pen = min(pPos, pNeg)
      if pen < -speculativeMargin:
        return
      if pPos < pNeg:
        ax = -ax
      if dot(ax, tn) < T(0):
        continue
      if (activeMask and (1'u8 shl e)) == 0'u8:
        # Inactive internal edge: never let it become the separating contact normal
        continue
      if pen * edgeBiasRel + edgeBiasAbs < bestPen:
        bestPen = pen
        bestAxisKind = 2
        bestNormal = ax
        bestTriEdge = e
        bestEdgeBoxAxis = a

  # If bestAxisKind == 1 (box face) but all triangle edges are inactive and box face is
  # nearly orthogonal to triangle face (ghost edge snag on a flat floor), fall back to tri face.
  if bestAxisKind == 1 and activeMask == 0'u8 and dot(bestNormal, tn) < T(0.9):
    bestAxisKind = 0
    bestNormal = tn
    bestPen = penTri

  let xfBoxToWorld = xfTerrain * xfRel

  if bestAxisKind == 0:
    # Reference = triangle face, Incident = most anti-parallel box face
    var incAxis = 0
    var incSign = T(1)
    var bestDot = T(1e30)
    for a in 0 ..< 3:
      let comp = if a == 0: tn.x elif a == 1: tn.y else: tn.z
      if comp < bestDot:
        bestDot = comp
        incAxis = a
        incSign = T(1)
      if -comp < bestDot:
        bestDot = -comp
        incAxis = a
        incSign = T(-1)

    let incFace = boxFaceVerts(he, incAxis, incSign)
    var bufA: array[cm_w.MaxClipVerts3D, cm_w.ClipVertex3D[T]]
    var bufB: array[cm_w.MaxClipVerts3D, cm_w.ClipVertex3D[T]]
    var nPoly = 4
    for i in 0 ..< 4:
      bufA[i] = cm_w.ClipVertex3D[T](
        point: toCmVec(incFace[i]),
        featureId: (uint64(triId) shl 16) or uint64(incAxis * 8 + i),
      )

    for e in 0 ..< 3:
      let ea = tv[e]
      let eb = tv[(e + 1) mod 3]
      let sideN = normalizeSafe(cross(eb - ea, tn))
      if lengthSq(sideN) <= T(0): continue
      let nOut = cm_w.clipPolygonAgainstPlaneInto(
        bufA.toOpenArray(0, nPoly - 1),
        toCmVec(sideN),
        dot(sideN, ea),
        uint8(e),
        bufB,
      )
      if nOut == 0:
        return
      for k in 0 ..< nOut:
        bufA[k] = bufB[k]
      nPoly = nOut

    let wNormal = normalizeSafe(transformVector(xfBoxToWorld, tn))
    for i in 0 ..< nPoly:
      let pBox = fromCmVec(bufA[i].point)
      let dist = dot(pBox - tv[0], tn)
      if dist <= speculativeMargin:
        let pen = -dist
        let pTriBox = pBox + tn * pen
        addRawContact(
          rawBuf, rawCount,
          transformPoint(xfBoxToWorld, pTriBox),
          transformPoint(xfBoxToWorld, pBox),
          wNormal,
          pen,
          bufA[i].featureId,
        )
  elif bestAxisKind == 1:
    # Reference = box face (outward normal = -bestNormal), Incident = triangle (3 verts)
    let refFaceNormal = -bestNormal
    let refOffset = if bestBoxAxis == 0: he.x elif bestBoxAxis == 1: he.y else: he.z
    var bufA: array[cm_w.MaxClipVerts3D, cm_w.ClipVertex3D[T]]
    var bufB: array[cm_w.MaxClipVerts3D, cm_w.ClipVertex3D[T]]
    var nPoly = 3
    for i in 0 ..< 3:
      bufA[i] = cm_w.ClipVertex3D[T](
        point: toCmVec(tv[i]),
        featureId: (uint64(triId) shl 16) or (1'u64 shl 12) or uint64(bestBoxAxis * 8 + i),
      )

    # Clip triangle against the 4 side planes of the box face
    var edgeId = 0'u8
    for a in 0 ..< 3:
      if a == bestBoxAxis: continue
      let ext = if a == 0: he.x elif a == 1: he.y else: he.z
      for sgn in [T(1), T(-1)]:
        let sideN =
          if a == 0: vec3(sgn, T(0), T(0))
          elif a == 1: vec3(T(0), sgn, T(0))
          else: vec3(T(0), T(0), sgn)
        let nOut = cm_w.clipPolygonAgainstPlaneInto(
          bufA.toOpenArray(0, nPoly - 1),
          toCmVec(sideN),
          ext,
          edgeId,
          bufB,
        )
        inc edgeId
        if nOut == 0:
          return
        for k in 0 ..< nOut:
          bufA[k] = bufB[k]
        nPoly = nOut

    let wNormal = normalizeSafe(transformVector(xfBoxToWorld, bestNormal))
    for i in 0 ..< nPoly:
      let pTriBox = fromCmVec(bufA[i].point)
      let dist = dot(pTriBox, refFaceNormal) - refOffset
      if dist <= speculativeMargin:
        let pen = -dist
        let pBoxPt = pTriBox + refFaceNormal * pen
        addRawContact(
          rawBuf, rawCount,
          transformPoint(xfBoxToWorld, pTriBox),
          transformPoint(xfBoxToWorld, pBoxPt),
          wNormal,
          pen,
          bufA[i].featureId,
        )
  else:
    # Edge-edge contact between active triangle edge and supporting box edge
    let ea = tv[bestTriEdge]
    let eb = tv[(bestTriEdge + 1) mod 3]
    # Pick supporting box edge along bestEdgeBoxAxis minimizing dot(v, bestNormal)
    let sx = if bestNormal.x > T(0): -he.x else: he.x
    let sy = if bestNormal.y > T(0): -he.y else: he.y
    let sz = if bestNormal.z > T(0): -he.z else: he.z
    var ba, bb: Vec3[T]
    case bestEdgeBoxAxis
    of 0:
      ba = vec3(-he.x, sy, sz)
      bb = vec3(he.x, sy, sz)
    of 1:
      ba = vec3(sx, -he.y, sz)
      bb = vec3(sx, he.y, sz)
    else:
      ba = vec3(sx, sy, -he.z)
      bb = vec3(sx, sy, he.z)
    let (cTri, cBox, _, _) = closestPointsSegments(ea, eb, ba, bb)
    let wNormal = normalizeSafe(transformVector(xfBoxToWorld, bestNormal))
    let fid = (uint64(triId) shl 16) or (2'u64 shl 12) or uint64(bestTriEdge * 4 + bestEdgeBoxAxis)
    addRawContact(
      rawBuf, rawCount,
      transformPoint(xfBoxToWorld, cTri),
      transformPoint(xfBoxToWorld, cBox),
      wNormal,
      bestPen,
      fid,
    )

# --- Zero-closure, zero-alloc GJK + float64 Stack EPA for ConvexHull vs Triangle ---

const
  TriEpaMaxVerts = 64
  TriEpaMaxFaces = 128
  TriEpaMaxHorizon = 64

type
  TriGjkVert[T: SomeFloat] = object
    p, pA, pB: Vec3[T]

  TriEpaVert64 = object
    p, pA, pB: Vec3[float64]

  TriEpaFace64 = object
    a, b, c: int16
    normal: Vec3[float64]
    dist: float64
    alive: bool

func supportTriLocal[T: SomeFloat](tv: array[3, Vec3[T]]; dir: Vec3[T]): Vec3[T] {.inline.} =
  let d0 = dot(tv[0], dir)
  let d1 = dot(tv[1], dir)
  let d2 = dot(tv[2], dir)
  if d0 >= d1 and d0 >= d2: tv[0]
  elif d1 >= d2: tv[1]
  else: tv[2]

func supportHullLocal[T: SomeFloat](shape: ConvexShape[T]; dir: Vec3[T]): Vec3[T] {.inline.} =
  supportLocal(shape, dir)

func toV64[T: SomeFloat](v: Vec3[T]): Vec3[float64] {.inline.} =
  vec3(float64(v.x), float64(v.y), float64(v.z))

func fromV64[T: SomeFloat](v: Vec3[float64]): Vec3[T] {.inline.} =
  vec3(T(v.x), T(v.y), T(v.z))

func makeEpaFaceCCW(
  verts: array[TriEpaMaxVerts, TriEpaVert64];
  a, b, c: int16;
): tuple[f: TriEpaFace64, ok: bool] {.inline.} =
  let pa = verts[int(a)].p
  let pb = verts[int(b)].p
  let pc = verts[int(c)].p
  let n = cross(pb - pa, pc - pa)
  let lenSq = lengthSq(n)
  if lenSq <= 1e-24:
    return (TriEpaFace64(alive: false), false)
  let nUnit = n * (1.0 / sqrt(lenSq))
  (TriEpaFace64(a: a, b: b, c: c, normal: nUnit, dist: dot(nUnit, pa), alive: true), true)

func makeEpaFaceOutward(
  verts: array[TriEpaMaxVerts, TriEpaVert64];
  a, b, c: int16;
  centroid: Vec3[float64];
): tuple[f: TriEpaFace64, ok: bool] {.inline.} =
  var i0 = a
  var i1 = b
  var i2 = c
  let pa = verts[int(i0)].p
  let n = cross(verts[int(i1)].p - pa, verts[int(i2)].p - pa)
  if dot(n, pa - centroid) < 0.0:
    swap(i1, i2)
  makeEpaFaceCCW(verts, i0, i1, i2)

func baryTri64(p, a, b, c: Vec3[float64]): tuple[u, v, w: float64] {.inline.} =
  let v0 = b - a
  let v1 = c - a
  let v2 = p - a
  let d00 = dot(v0, v0)
  let d01 = dot(v0, v1)
  let d11 = dot(v1, v1)
  let d20 = dot(v2, v0)
  let d21 = dot(v2, v1)
  let denom = d00 * d11 - d01 * d01
  if abs(denom) <= 1e-24:
    return (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0)
  let invD = 1.0 / denom
  let v = (d11 * d20 - d01 * d21) * invD
  let w = (d00 * d21 - d01 * d20) * invD
  (1.0 - v - w, v, w)

func simplexClosest[T: SomeFloat](
  s: var array[4, TriGjkVert[T]];
  count: var int;
  w: var array[4, T];
): Vec3[T] {.inline.} =
  ## Exact Voronoi-region closest point to origin for simplex of size 1..4.
  case count
  of 1:
    w[0] = T(1)
    return s[0].p
  of 2:
    let a = s[1].p
    let b = s[0].p
    let ab = b - a
    let t = -dot(a, ab)
    if t <= T(0):
      s[0] = s[1]; count = 1; w[0] = T(1)
      return a
    let abSq = dot(ab, ab)
    if t >= abSq:
      count = 1; w[0] = T(1)
      return b
    let alpha = t / abSq
    w[0] = alpha
    w[1] = T(1) - alpha
    return a + ab * alpha
  of 3:
    let a = s[2].p
    let b = s[1].p
    let c = s[0].p
    let ab = b - a
    let ac = c - a
    let ap = -a
    let d1 = dot(ab, ap)
    let d2 = dot(ac, ap)
    if d1 <= T(0) and d2 <= T(0):
      s[0] = s[2]; count = 1; w[0] = T(1); return a
    let bp = -b
    let d3 = dot(ab, bp)
    let d4 = dot(ac, bp)
    if d3 >= T(0) and d4 <= d3:
      s[0] = s[1]; count = 1; w[0] = T(1); return b
    let vc = d1 * d4 - d3 * d2
    if vc <= T(0) and d1 >= T(0) and d3 <= T(0):
      let v = d1 / (d1 - d3)
      s[0] = s[1]; s[1] = s[2]; count = 2; w[0] = v; w[1] = T(1) - v
      return a + ab * v
    let cp = -c
    let d5 = dot(ab, cp)
    let d6 = dot(ac, cp)
    if d6 >= T(0) and d5 <= d6:
      count = 1; w[0] = T(1); return c
    let vb = d5 * d2 - d1 * d6
    if vb <= T(0) and d2 >= T(0) and d6 <= T(0):
      let u = d2 / (d2 - d6)
      s[1] = s[2]; count = 2; w[0] = u; w[1] = T(1) - u
      return a + ac * u
    let va = d3 * d6 - d5 * d4
    if va <= T(0) and (d4 - d3) >= T(0) and (d5 - d6) >= T(0):
      let u = (d4 - d3) / ((d4 - d3) + (d5 - d6))
      count = 2; w[0] = u; w[1] = T(1) - u
      return b + (c - b) * u
    let denom = T(1) / (va + vb + vc)
    let v = vb * denom
    let u = vc * denom
    w[0] = u; w[1] = v; w[2] = T(1) - v - u
    return a + ab * v + ac * u
  else:
    # 4-simplex (tetrahedron): test 4 faces against origin
    let a = s[3].p
    let b = s[2].p
    let c = s[1].p
    let d = s[0].p
    let ab = b - a
    let ac = c - a
    let ad = d - a
    let nABC = cross(ab, ac)
    let nACD = cross(ac, ad)
    let nADB = cross(ad, ab)
    let sABC = dot(nABC, d - a)
    let sACD = dot(nACD, b - a)
    let sADB = dot(nADB, c - a)
    let outABC = dot(nABC, -a) * sABC < T(0)
    let outACD = dot(nACD, -a) * sACD < T(0)
    let outADB = dot(nADB, -a) * sADB < T(0)
    if not outABC and not outACD and not outADB:
      w[0] = T(0.25); w[1] = T(0.25); w[2] = T(0.25); w[3] = T(0.25)
      return zeroVec3[T]()

    var bestDistSq = T(1e30)
    var bestS: array[4, TriGjkVert[T]]
    var bestCount = 0
    var bestW: array[4, T]
    var bestPt = zeroVec3[T]()

    template tryFace(i0, i1, i2: int) =
      var fs: array[4, TriGjkVert[T]]
      fs[0] = s[i0]; fs[1] = s[i1]; fs[2] = s[i2]
      var fc = 3
      var fw: array[4, T]
      let pt = simplexClosest(fs, fc, fw)
      let sq = lengthSq(pt)
      if sq < bestDistSq:
        bestDistSq = sq
        bestS = fs
        bestCount = fc
        bestW = fw
        bestPt = pt

    if outABC: tryFace(1, 2, 3)
    if outACD: tryFace(0, 1, 3)
    if outADB: tryFace(0, 2, 3)
    s = bestS; count = bestCount; w = bestW
    return bestPt

func collideHullVsTriangle[T: SomeFloat](
  shape: ConvexShape[T];
  xfRel: Transform[T];
  invXfRel: Transform[T];
  v0, v1, v2, triNormalLocal: Vec3[T];
  activeMask: uint8;
  triId: uint32;
  xfTerrain: Transform[T];
  speculativeMargin: T;
  rawBuf: var array[MaxRawTriContacts, cm_w.RawClusterContact3D[T]];
  rawCount: var int;
) {.gcsafe.} =
  ## Zero-allocation GJK + stack float64 EPA between triangle (A) and ConvexHull (B)
  ## in hull local space (local-origin shifted to hull center).
  let tv = [
    transformPoint(invXfRel, v0),
    transformPoint(invXfRel, v1),
    transformPoint(invXfRel, v2),
  ]
  let tn = normalizeSafe(transformVector(invXfRel, triNormalLocal))

  template queryMink(d: Vec3[T]): TriGjkVert[T] =
    let pA = supportTriLocal(tv, d)
    let pB = supportHullLocal(shape, -d)
    TriGjkVert[T](p: pA - pB, pA: pA, pB: pB)

  template queryMink64(d64: Vec3[float64]): TriEpaVert64 =
    let dT = fromV64[T](d64)
    let pA = toV64(supportTriLocal(tv, dT))
    let pB = toV64(supportHullLocal(shape, -dT))
    TriEpaVert64(p: pA - pB, pA: pA, pB: pB)

  let triCenter = (tv[0] + tv[1] + tv[2]) * T(1.0 / 3.0)
  var dir = if lengthSq(triCenter) > eps[T]() * eps[T](): triCenter else: tn
  var simplex: array[4, TriGjkVert[T]]
  var weights: array[4, T]
  simplex[0] = queryMink(dir)
  weights[0] = T(1)
  var count = 1
  var v = simplex[0].p
  var vLenSq = lengthSq(v)
  let aTolSq = eps[T]()
  let rTolSq = sqrt(eps[T]()) * T(10)
  var intersecting = false

  for _ in 0 ..< 48:
    if vLenSq <= aTolSq:
      intersecting = true
      break
    let searchDir = -v
    let wVert = queryMink(searchDir)
    let vw = dot(v, wVert.p)
    if vLenSq - vw <= rTolSq * vLenSq:
      break
    if count < 4:
      simplex[count] = wVert
      inc count
    let newV = simplexClosest(simplex, count, weights)
    let newLenSq = lengthSq(newV)
    if count == 4 and newLenSq <= aTolSq:
      v = newV
      vLenSq = newLenSq
      intersecting = true
      break
    if newLenSq >= vLenSq:
      break
    v = newV
    vLenSq = newLenSq

  let xfBoxToWorld = xfTerrain * xfRel

  if not intersecting:
    let dist = sqrt(max(T(0), vLenSq))
    if dist > speculativeMargin:
      return
    var pA = zeroVec3[T]()
    var pB = zeroVec3[T]()
    for i in 0 ..< count:
      pA = pA + simplex[i].pA * weights[i]
      pB = pB + simplex[i].pB * weights[i]
    # Normal points from A (triangle) to B (hull): v = pA - pB => normal = -v / dist
    let rawNormal = if dist > eps[T](): -v * (T(1) / dist) else: tn
    let region = classifyPointOnTriangle(pA, tv[0], tv[1], tv[2])
    let fixedNormal = fixupInternalEdgeNormal(tn, activeMask, rawNormal, region)
    let pen = -dot(pB - pA, fixedNormal)
    if pen < -speculativeMargin:
      return
    let wNormal = normalizeSafe(transformVector(xfBoxToWorld, fixedNormal))
    addRawContact(
      rawBuf, rawCount,
      transformPoint(xfBoxToWorld, pA),
      transformPoint(xfBoxToWorld, pB),
      wNormal,
      pen,
      (uint64(triId) shl 8) or uint64(region),
    )
    return

  # Stack float64 EPA on A - B (normal points from A=triangle toward B=hull)
  var verts: array[TriEpaMaxVerts, TriEpaVert64]
  var vLen = count
  for i in 0 ..< count:
    verts[i] = TriEpaVert64(
      p: toV64(simplex[i].p),
      pA: toV64(simplex[i].pA),
      pB: toV64(simplex[i].pB),
    )

  let axes64 = [vec3(1.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0), vec3(0.0, 0.0, 1.0)]
  if vLen == 1:
    for ax in axes64:
      let cand = queryMink64(ax)
      if lengthSq(cand.p - verts[0].p) > 1e-18:
        verts[1] = cand; vLen = 2; break
      let candN = queryMink64(-ax)
      if lengthSq(candN.p - verts[0].p) > 1e-18:
        verts[1] = candN; vLen = 2; break
  if vLen == 2:
    let e = verts[1].p - verts[0].p
    var bestV: TriEpaVert64
    var bestAreaSq = -1.0
    for ax in axes64:
      let d = cross(e, ax)
      if lengthSq(d) <= 1e-18: continue
      for sgn in [1.0, -1.0]:
        let cand = queryMink64(d * sgn)
        let aSq = lengthSq(cross(e, cand.p - verts[0].p))
        if aSq > bestAreaSq:
          bestAreaSq = aSq; bestV = cand
    if bestAreaSq <= 1e-24: return
    verts[2] = bestV; vLen = 3
  if vLen == 3:
    let n = cross(verts[1].p - verts[0].p, verts[2].p - verts[0].p)
    let nLenSq = lengthSq(n)
    if nLenSq <= 1e-24: return
    let nU = n * (1.0 / sqrt(nLenSq))
    let cPos = queryMink64(nU)
    let cNeg = queryMink64(-nU)
    let hPos = abs(dot(cPos.p - verts[0].p, nU))
    let hNeg = abs(dot(cNeg.p - verts[0].p, nU))
    if max(hPos, hNeg) <= 1e-14: return
    verts[3] = if hPos >= hNeg: cPos else: cNeg
    vLen = 4

  let centroid = (verts[0].p + verts[1].p + verts[2].p + verts[3].p) * 0.25
  var faces: array[TriEpaMaxFaces, TriEpaFace64]
  var fLen = 0
  let initTris = [(0'i16, 1'i16, 2'i16), (0'i16, 2'i16, 3'i16), (0'i16, 3'i16, 1'i16), (1'i16, 3'i16, 2'i16)]
  for t in initTris:
    let (f, ok) = makeEpaFaceOutward(verts, t[0], t[1], t[2], centroid)
    if not ok: return
    faces[fLen] = f; inc fLen

  var bestFace: TriEpaFace64
  var hasBest = false
  var horizon: array[TriEpaMaxHorizon, tuple[u, v: int16]]
  let tol64 = when T is float32: 1e-5 else: 1e-8

  for _ in 0 ..< 48:
    var bestIdx = -1
    var bestDist = 1e300
    for i in 0 ..< fLen:
      if faces[i].alive and faces[i].dist < bestDist:
        bestDist = faces[i].dist
        bestIdx = i
    if bestIdx < 0: break
    bestFace = faces[bestIdx]
    hasBest = true
    let wV = queryMink64(bestFace.normal)
    if dot(wV.p, bestFace.normal) - bestFace.dist <= tol64:
      break
    if vLen >= TriEpaMaxVerts: break
    let wIdx = int16(vLen)
    verts[vLen] = wV; inc vLen

    var hLen = 0
    var overflow = false
    for i in 0 ..< fLen:
      if not faces[i].alive: continue
      let f = faces[i]
      if i == bestIdx or dot(f.normal, wV.p - verts[int(f.a)].p) > 1e-12:
        faces[i].alive = false
        let edges = [(f.a, f.b), (f.b, f.c), (f.c, f.a)]
        for e in edges:
          var matched = -1
          for hIdx in 0 ..< hLen:
            if horizon[hIdx].u == e[1] and horizon[hIdx].v == e[0]:
              matched = hIdx; break
          if matched >= 0:
            horizon[matched] = horizon[hLen - 1]
            dec hLen
          else:
            if hLen >= TriEpaMaxHorizon:
              overflow = true; break
            horizon[hLen] = (e[0], e[1]); inc hLen
        if overflow: break
    if overflow or hLen < 3: break

    if fLen + hLen > TriEpaMaxFaces:
      var writeIdx = 0
      for i in 0 ..< fLen:
        if faces[i].alive:
          if writeIdx != i: faces[writeIdx] = faces[i]
          inc writeIdx
      fLen = writeIdx
      if fLen + hLen > TriEpaMaxFaces: break

    var added = 0
    for hIdx in 0 ..< hLen:
      let (nf, ok) = makeEpaFaceCCW(verts, horizon[hIdx].u, horizon[hIdx].v, wIdx)
      if ok:
        faces[fLen] = nf; inc fLen; inc added
    if added == 0: break

  if not hasBest: return

  let proj = bestFace.normal * bestFace.dist
  let (bu, bv, bw) = baryTri64(proj, verts[int(bestFace.a)].p, verts[int(bestFace.b)].p, verts[int(bestFace.c)].p)
  let pA = fromV64[T](verts[int(bestFace.a)].pA * bu + verts[int(bestFace.b)].pA * bv + verts[int(bestFace.c)].pA * bw)
  let pB = fromV64[T](verts[int(bestFace.a)].pB * bu + verts[int(bestFace.b)].pB * bv + verts[int(bestFace.c)].pB * bw)
  # EPA on A - B gives outward normal pointing from A (triangle) to B (hull)
  var rawNormal = fromV64[T](bestFace.normal)
  if dot(rawNormal, tn) < T(-0.2):
    return
  let region = classifyPointOnTriangle(pA, tv[0], tv[1], tv[2])
  let fixedNormal = fixupInternalEdgeNormal(tn, activeMask, rawNormal, region)
  var outPA = pA
  var outPB = pB
  var depth: T
  if fixedNormal != rawNormal:
    outPB = supportHullLocal(shape, -fixedNormal)
    depth = max(T(0), dot(tv[0] - outPB, fixedNormal))
    outPA = outPB + fixedNormal * depth
  else:
    depth = max(T(0), T(bestFace.dist))
  let wNormal = normalizeSafe(transformVector(xfBoxToWorld, fixedNormal))
  addRawContact(
    rawBuf, rawCount,
    transformPoint(xfBoxToWorld, outPA),
    transformPoint(xfBoxToWorld, outPB),
    wNormal,
    depth,
    (uint64(triId) shl 8) or uint64(region),
  )

func dispatchShapeVsTriangle[T: SomeFloat](
  shape: ConvexShape[T];
  xfRel, invXfRel: Transform[T];
  v0, v1, v2, triNormal: Vec3[T];
  activeMask: uint8;
  triId: uint32;
  xfTerrain: Transform[T];
  speculativeMargin: T;
  rawBuf: var array[MaxRawTriContacts, cm_w.RawClusterContact3D[T]];
  rawCount: var int;
) {.inline, gcsafe.} =
  case shape.kind
  of skSphere:
    collideSphereVsTriangle(
      xfRel.translation, shape.radius,
      v0, v1, v2, triNormal, activeMask, triId, xfTerrain, speculativeMargin,
      rawBuf, rawCount,
    )
  of skCapsule:
    let pA = transformPoint(xfRel, vec3(T(0), -shape.halfHeight, T(0)))
    let pB = transformPoint(xfRel, vec3(T(0), shape.halfHeight, T(0)))
    collideCapsuleVsTriangle(
      pA, pB, shape.capsuleRadius,
      v0, v1, v2, triNormal, activeMask, triId, xfTerrain, speculativeMargin,
      rawBuf, rawCount,
    )
  of skBox:
    collideBoxVsTriangle(
      shape.halfExtents, xfRel, invXfRel,
      v0, v1, v2, triNormal, activeMask, triId, xfTerrain, speculativeMargin,
      rawBuf, rawCount,
    )
  of skConvexHull:
    collideHullVsTriangle(
      shape, xfRel, invXfRel,
      v0, v1, v2, triNormal, activeMask, triId, xfTerrain, speculativeMargin,
      rawBuf, rawCount,
    )

func finalizeClusteredManifolds[T: SomeFloat](
  shapeKind: ShapeKind;
  rawBuf: var array[MaxRawTriContacts, cm_w.RawClusterContact3D[T]];
  rawCount: int;
  invXfTerrain, invXfConvex: Transform[T];
  outManifolds: var array[MaxTerrainManifolds, ContactManifold[T]];
): int {.gcsafe.} =
  if rawCount == 0:
    return 0

  # Terdiman face-priority suppression: if any face contact (bit 61) exists,
  # suppress voided internal-edge contacts (bit 62) so seams never duplicate contacts.
  var hasFace = false
  for i in 0 ..< rawCount:
    if (rawBuf[i].featureId and (1'u64 shl 61)) != 0'u64:
      hasFace = true
      break

  var filteredCount = 0
  if hasFace:
    for i in 0 ..< rawCount:
      if (rawBuf[i].featureId and (1'u64 shl 62)) == 0'u64:
        if filteredCount != i:
          rawBuf[filteredCount] = rawBuf[i]
        inc filteredCount
  else:
    filteredCount = rawCount

  if filteredCount == 0:
    return 0

  var cmOut: array[MaxTerrainManifolds, cm_w.ContactManifold3D[T]]
  let nClusters = cm_w.clusterContactsByNormalInto(
    rawBuf.toOpenArray(0, filteredCount - 1),
    cmOut,
    T(DefaultClusterCosThreshold),
  )
  for c in 0 ..< nClusters:
    let src = cmOut[c]
    var selIdx: array[4, int]
    var keepCount = src.count
    if shapeKind == skSphere and src.count > 1:
      var bestI = 0
      for i in 1 ..< src.count:
        if src.points[i].penetration > src.points[bestI].penetration:
          bestI = i
      selIdx[0] = bestI
      keepCount = 1
    elif shapeKind == skCapsule and src.count >= 2:
      # Pick the 2 farthest-apart points (extreme capsule endpoints)
      var bi = 0
      var bj = 1
      if src.count > 2:
        var bestSq = T(-1)
        for i in 0 ..< src.count:
          for j in i + 1 ..< src.count:
            let sq = lengthSq(fromCmVec(src.points[j].pointInc) - fromCmVec(src.points[i].pointInc))
            if sq > bestSq:
              bestSq = sq
              bi = i
              bj = j
      # Order deterministically by localB.y so warm-start slot 0/1 never swaps
      let lyI = transformPoint(invXfConvex, fromCmVec(src.points[bi].pointInc)).y
      let lyJ = transformPoint(invXfConvex, fromCmVec(src.points[bj].pointInc)).y
      if lyJ < lyI: swap(bi, bj)
      selIdx[0] = bi
      selIdx[1] = bj
      keepCount = 2
    else:
      for i in 0 ..< src.count:
        selIdx[i] = i

    var dst = ContactManifold[T](normal: fromCmVec(src.normal), count: keepCount)
    for k in 0 ..< keepCount:
      let p = src.points[selIdx[k]]
      let wA = fromCmVec(p.pointRef)
      let wB = fromCmVec(p.pointInc)
      let rawFid = p.featureId
      let stableFid =
        if (rawFid and ((1'u64 shl 61) or (1'u64 shl 62))) != 0'u64:
          (1'u64 shl 61) or (uint64(c) shl 8) or uint64(k)
        else:
          rawFid
      dst.points[k] = ContactPoint[T](
        worldA: wA,
        worldB: wB,
        localA: transformPoint(invXfTerrain, wA),
        localB: transformPoint(invXfConvex, wB),
        penetration: p.penetration,
        featureId: stableFid,
      )
    outManifolds[c] = dst
  nClusters

func collideConvexVsTriMesh*[T: SomeFloat](
  shape: ConvexShape[T];
  xfConvex: Transform[T];
  mesh: StaticTriMesh[T];
  xfMesh: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxTerrainManifolds, ContactManifold[T]];
): int {.gcsafe.} =
  ## Zero-allocation narrowphase between a convex shape and a StaticTriMesh.
  ## Returned manifolds have `normal` pointing from terrain (A) to convex (B).
  if mesh.nodes.len == 0:
    return 0
  let invXfMesh = inverse(xfMesh)
  let xfRel = invXfMesh * xfConvex
  let invXfRel = inverse(xfRel)
  let localQuery = expand(computeAabb(shape, xfRel), speculativeMargin)

  var candTris: array[MaxCandidateTris, int32]
  let nCand = queryAabbInto(mesh, localQuery, candTris)
  if nCand == 0:
    return 0

  var rawBuf: array[MaxRawTriContacts, cm_w.RawClusterContact3D[T]]
  var rawCount = 0
  for i in 0 ..< nCand:
    let tid = int(candTris[i])
    let tri = mesh.indices[tid]
    dispatchShapeVsTriangle(
      shape, xfRel, invXfRel,
      mesh.verts[tri[0]], mesh.verts[tri[1]], mesh.verts[tri[2]],
      mesh.faceNormals[tid], mesh.activeEdges[tid], uint32(tid),
      xfMesh, speculativeMargin, rawBuf, rawCount,
    )

  finalizeClusteredManifolds(shape.kind, rawBuf, rawCount, invXfMesh, inverse(xfConvex), outManifolds)

func collideConvexVsHeightField*[T: SomeFloat](
  shape: ConvexShape[T];
  xfConvex: Transform[T];
  hf: HeightField[T];
  xfHf: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxTerrainManifolds, ContactManifold[T]];
): int {.gcsafe.} =
  ## Zero-allocation narrowphase between a convex shape and a HeightField.
  ## Returned manifolds have `normal` pointing from terrain (A) to convex (B).
  let invXfHf = inverse(xfHf)
  let xfRel = invXfHf * xfConvex
  let invXfRel = inverse(xfRel)
  let localQuery = expand(computeAabb(shape, xfRel), speculativeMargin)

  let q = queryAabbCells(hf, localQuery)
  if not q.valid:
    return 0

  let cellsX = hf.nx - 1'i32
  var rawBuf: array[MaxRawTriContacts, cm_w.RawClusterContact3D[T]]
  var rawCount = 0
  for cz in q.minCz .. q.maxCz:
    for cx in q.minCx .. q.maxCx:
      for uIdx in 0 .. 1:
        let upper = uIdx == 1
        let tri = cellTriangles(hf, cx, cz, upper)
        let tMinY = min(tri[0].y, min(tri[1].y, tri[2].y))
        let tMaxY = max(tri[0].y, max(tri[1].y, tri[2].y))
        if tMaxY < localQuery.min.y or tMinY > localQuery.max.y:
          continue
        let tn = cellTriNormal(hf, cx, cz, upper)
        let mask = activeEdgeMaskAt(hf, cx, cz, upper)
        let tid = uint32((cz * cellsX + cx) * 2'i32 + int32(uIdx))
        dispatchShapeVsTriangle(
          shape, xfRel, invXfRel,
          tri[0], tri[1], tri[2], tn, mask, tid,
          xfHf, speculativeMargin, rawBuf, rawCount,
        )

  finalizeClusteredManifolds(shape.kind, rawBuf, rawCount, invXfHf, inverse(xfConvex), outManifolds)
