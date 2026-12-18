## Zero-Allocation `{.gcsafe.}` Compound Narrowphase Dispatch parameterized over `T: SomeFloat`.
##
## Reuses Cartograph widget `universal-contact-manifold3d-nim` v1.1.0
## (`clusterContactsByNormalInto`, `RawClusterContact3D`, `ContactManifold3D`) to cluster
## multi-child contacts into up to 4 normal-cone manifolds with 4-point reduction, then
## unconditionally recomputes `localA` / `localB` in the parent COM body frames.

import ../math/[scalar, vec3, transform, aabb]
import ./shapes
import ./manifold
import ./gjk_epa
import ./analytic
import ./static_bvh
import ./heightfield
import ./tri_narrowphase
import ./compound
from ../../../cg/universal_contact_manifold3d_nim/src/contact_manifold3d_lib import nil

const
  MaxPairManifolds* = MaxTerrainManifolds  ## 4
  MaxRawCompoundContacts* = 128

func toCmVec[T: SomeFloat](v: Vec3[T]): contact_manifold3d_lib.Vec3[T] {.inline, gcsafe.} =
  contact_manifold3d_lib.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCmVec[T: SomeFloat](v: contact_manifold3d_lib.Vec3[T]): Vec3[T] {.inline, gcsafe.} =
  vec3(v.x, v.y, v.z)

func mixCompoundFeatureId*(base: uint64; childA, childB: int32): uint64 {.inline, gcsafe.} =
  (uint64(uint16(childA)) shl 48) or (uint64(uint16(childB)) shl 32) or (base and 0xFFFF_FFFF'u64)

func collideShapesSpeculative[T: SomeFloat](
  sA: ConvexShape[T]; xfA: Transform[T];
  sB: ConvexShape[T]; xfB: Transform[T];
  specMargin: T;
): ContactManifold[T] {.gcsafe.} =
  result = collideShapes(sA, xfA, sB, xfB)
  if result.count > 0 or specMargin <= T(0):
    return
  let origin = xfA.translation
  let xfALoc = transform(xfA.rotation, zeroVec3[T]())
  let xfBLoc = transform(xfB.rotation, xfB.translation - origin)
  let gjk = gjkClosestShapes(sA, xfALoc, sB, xfBLoc)
  if not gjk.intersecting and gjk.distance <= specMargin and gjk.distance > T(0):
    let pA = gjk.pointA + origin
    let pB = gjk.pointB + origin
    let diff = pB - pA
    let dLen = length(diff)
    if dLen > eps[T]():
      let n = diff * (T(1) / dLen)
      result.normal = n
      result.count = 1
      result.points[0] = ContactPoint[T](
        worldA: pA,
        worldB: pB,
        localA: transformPoint(inverse(xfA), pA),
        localB: transformPoint(inverse(xfB), pB),
        penetration: -gjk.distance,
        featureId: 0x2000'u64,
      )

func appendManifoldToRaw[T: SomeFloat](
  m: ContactManifold[T];
  childA, childB: int32;
  rawBuf: var array[MaxRawCompoundContacts, contact_manifold3d_lib.RawClusterContact3D[T]];
  rawCount: var int;
) {.inline, gcsafe.} =
  for i in 0 ..< m.count:
    if rawCount >= MaxRawCompoundContacts:
      return
    let pt = m.points[i]
    rawBuf[rawCount] = contact_manifold3d_lib.RawClusterContact3D[T](
      pointRef: toCmVec(pt.worldA),
      pointInc: toCmVec(pt.worldB),
      normal: toCmVec(m.normal),
      penetration: pt.penetration,
      featureId: mixCompoundFeatureId(pt.featureId, childA, childB),
    )
    inc rawCount

func finalizeCompoundManifolds[T: SomeFloat](
  rawBuf: array[MaxRawCompoundContacts, contact_manifold3d_lib.RawClusterContact3D[T]];
  rawCount: int;
  xfA, xfB: Transform[T];
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.} =
  ## Clusters raw world-space contacts via universal-contact-manifold3d-nim and
  ## unconditionally recomputes localA/localB relative to parent COM frames (xfA, xfB).
  if rawCount == 0:
    return 0
  var cmOut: array[MaxPairManifolds, contact_manifold3d_lib.ContactManifold3D[T]]
  let nClusters = contact_manifold3d_lib.clusterContactsByNormalInto(
    rawBuf.toOpenArray(0, rawCount - 1),
    cmOut,
    T(DefaultClusterCosThreshold),
  )
  let invXfA = inverse(xfA)
  let invXfB = inverse(xfB)
  var outCount = 0
  for c in 0 ..< nClusters:
    let src = cmOut[c]
    if src.count == 0:
      continue
    var dst = ContactManifold[T](
      normal: fromCmVec(src.normal),
      count: src.count,
    )
    for i in 0 ..< src.count:
      let wA = fromCmVec(src.points[i].pointRef)
      let wB = fromCmVec(src.points[i].pointInc)
      dst.points[i] = ContactPoint[T](
        worldA: wA,
        worldB: wB,
        localA: transformPoint(invXfA, wA),
        localB: transformPoint(invXfB, wB),
        penetration: src.points[i].penetration,
        featureId: src.points[i].featureId,
      )
    outManifolds[outCount] = dst
    inc outCount
  outCount

func flipCompoundManifold[T: SomeFloat](m: var ContactManifold[T]) {.inline, gcsafe.} =
  m.normal = -m.normal
  for i in 0 ..< m.count:
    swap(m.points[i].worldA, m.points[i].worldB)
    swap(m.points[i].localA, m.points[i].localB)

func collideCompoundVsConvex*[T: SomeFloat](
  cmpA: CompoundShape[T]; xfA: Transform[T];
  shapeB: ConvexShape[T]; xfB: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.} =
  ## Normal points A (compound) -> B (convex).
  if cmpA.children.len == 0:
    return 0
  let invXfA = inverse(xfA)
  let xfBInA = invXfA * xfB
  var bLocalAabb = computeAabb(shapeB, xfBInA)
  if speculativeMargin > T(0):
    bLocalAabb = expand(bLocalAabb, speculativeMargin)

  var cands: array[MaxCandidateChildren, int32]
  let nCand = queryCompoundAabbInto(cmpA, bLocalAabb, cands)
  if nCand == 0:
    return 0

  var rawBuf: array[MaxRawCompoundContacts, contact_manifold3d_lib.RawClusterContact3D[T]]
  var rawCount = 0

  for k in 0 ..< nCand:
    let cid = int(cands[k])
    let childXfW = xfA * cmpA.children[cid].localXf
    let m = collideShapesSpeculative(cmpA.children[cid].shape, childXfW, shapeB, xfB, speculativeMargin)
    if m.count > 0:
      appendManifoldToRaw(m, int32(cid), 0'i32, rawBuf, rawCount)

  finalizeCompoundManifolds(rawBuf, rawCount, xfA, xfB, outManifolds)

func collideCompoundVsCompoundOrdered[T: SomeFloat](
  cmpSmall: CompoundShape[T]; xfSmall: Transform[T];
  cmpLarge: CompoundShape[T]; xfLarge: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.} =
  ## Normal points small -> large. Outer loop iterates `cmpSmall`, inner BVH queries `cmpLarge`.
  let invXfLarge = inverse(xfLarge)
  let smallToLarge = invXfLarge * xfSmall
  var smallBoundsInLarge = transformed(cmpSmall.localBounds, smallToLarge)
  if speculativeMargin > T(0):
    smallBoundsInLarge = expand(smallBoundsInLarge, speculativeMargin)
  if not overlaps(smallBoundsInLarge, cmpLarge.localBounds):
    return 0

  var rawBuf: array[MaxRawCompoundContacts, contact_manifold3d_lib.RawClusterContact3D[T]]
  var rawCount = 0
  var cands: array[MaxCandidateChildren, int32]

  for i in 0 ..< cmpSmall.children.len:
    var childAabbInLarge = transformed(cmpSmall.children[i].localAabb, smallToLarge)
    if speculativeMargin > T(0):
      childAabbInLarge = expand(childAabbInLarge, speculativeMargin)
    let nCand = queryCompoundAabbInto(cmpLarge, childAabbInLarge, cands)
    if nCand == 0:
      continue
    let xfChildSmallW = xfSmall * cmpSmall.children[i].localXf
    for k in 0 ..< nCand:
      let j = int(cands[k])
      let xfChildLargeW = xfLarge * cmpLarge.children[j].localXf
      let m = collideShapesSpeculative(
        cmpSmall.children[i].shape, xfChildSmallW,
        cmpLarge.children[j].shape, xfChildLargeW,
        speculativeMargin,
      )
      if m.count > 0:
        appendManifoldToRaw(m, int32(i), int32(j), rawBuf, rawCount)

  finalizeCompoundManifolds(rawBuf, rawCount, xfSmall, xfLarge, outManifolds)

func collideCompoundVsCompound*[T: SomeFloat](
  cmpA: CompoundShape[T]; xfA: Transform[T];
  cmpB: CompoundShape[T]; xfB: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.} =
  ## Normal points A -> B.
  if cmpA.children.len == 0 or cmpB.children.len == 0:
    return 0
  if cmpA.children.len <= cmpB.children.len:
    return collideCompoundVsCompoundOrdered(cmpA, xfA, cmpB, xfB, speculativeMargin, outManifolds)
  else:
    let n = collideCompoundVsCompoundOrdered(cmpB, xfB, cmpA, xfA, speculativeMargin, outManifolds)
    for c in 0 ..< n:
      flipCompoundManifold(outManifolds[c])
    return n

func collideCompoundVsTriMesh*[T: SomeFloat](
  cmp: CompoundShape[T]; xfCmp: Transform[T];
  mesh: StaticTriMesh[T]; xfMesh: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.} =
  ## Normal points mesh -> compound (matching `collideConvexVsTriMesh` convention).
  if cmp.children.len == 0:
    return 0
  let invXfMesh = inverse(xfMesh)
  let cmpToMesh = invXfMesh * xfCmp
  var cmpBoundsInMesh = transformed(cmp.localBounds, cmpToMesh)
  if speculativeMargin > T(0):
    cmpBoundsInMesh = expand(cmpBoundsInMesh, speculativeMargin)
  if not overlaps(cmpBoundsInMesh, mesh.bounds):
    return 0

  var rawBuf: array[MaxRawCompoundContacts, contact_manifold3d_lib.RawClusterContact3D[T]]
  var rawCount = 0
  var childMs: array[MaxTerrainManifolds, ContactManifold[T]]

  for c in 0 ..< cmp.children.len:
    var childAabbInMesh = transformed(cmp.children[c].localAabb, cmpToMesh)
    if speculativeMargin > T(0):
      childAabbInMesh = expand(childAabbInMesh, speculativeMargin)
    if not overlaps(childAabbInMesh, mesh.bounds):
      continue
    let childXfW = xfCmp * cmp.children[c].localXf
    let nM = collideConvexVsTriMesh(
      cmp.children[c].shape, childXfW,
      mesh, xfMesh,
      speculativeMargin, childMs,
    )
    for mi in 0 ..< nM:
      appendManifoldToRaw(childMs[mi], 0'i32, int32(c), rawBuf, rawCount)

  finalizeCompoundManifolds(rawBuf, rawCount, xfMesh, xfCmp, outManifolds)

func collideCompoundVsHeightField*[T: SomeFloat](
  cmp: CompoundShape[T]; xfCmp: Transform[T];
  hf: HeightField[T]; xfHf: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.} =
  ## Normal points heightfield -> compound (matching `collideConvexVsHeightField` convention).
  if cmp.children.len == 0:
    return 0
  let invXfHf = inverse(xfHf)
  let cmpToHf = invXfHf * xfCmp
  var cmpBoundsInHf = transformed(cmp.localBounds, cmpToHf)
  if speculativeMargin > T(0):
    cmpBoundsInHf = expand(cmpBoundsInHf, speculativeMargin)
  if not overlaps(cmpBoundsInHf, hf.bounds):
    return 0

  var rawBuf: array[MaxRawCompoundContacts, contact_manifold3d_lib.RawClusterContact3D[T]]
  var rawCount = 0
  var childMs: array[MaxTerrainManifolds, ContactManifold[T]]

  for c in 0 ..< cmp.children.len:
    var childAabbInHf = transformed(cmp.children[c].localAabb, cmpToHf)
    if speculativeMargin > T(0):
      childAabbInHf = expand(childAabbInHf, speculativeMargin)
    if not overlaps(childAabbInHf, hf.bounds):
      continue
    let childXfW = xfCmp * cmp.children[c].localXf
    let nM = collideConvexVsHeightField(
      cmp.children[c].shape, childXfW,
      hf, xfHf,
      speculativeMargin, childMs,
    )
    for mi in 0 ..< nM:
      appendManifoldToRaw(childMs[mi], 0'i32, int32(c), rawBuf, rawCount)

  finalizeCompoundManifolds(rawBuf, rawCount, xfHf, xfCmp, outManifolds)
