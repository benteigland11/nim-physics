## Multi-Convex Compound Shapes, Principal-Axis COM Re-Centering,
## Flat Binned-SAH Child BVH, and Raycast Queries parameterized over `T: SomeFloat`.
##
## Design:
## - `N <= 4` children: linear child scan + per-child transformed AABB union (zero bloat)
## - `N > 4` children: flat binned-SAH BVH (12 bins, leaf cap 2) with stack-only `{.gcsafe.}` queries
## - Dynamic bodies are re-centered into their exact Steiner COM & principal-axis frame so
##   `BodySim.invInertiaBody` remains strictly diagonal with zero hot-solver overhead.

import ../math/[scalar, vec3, mat3, quat, transform, aabb, inertia]
import ./shapes
import ./queries
import ../flight/flight_types
from cg/universal_finite_check_nim/src/finite_check_lib import isFiniteBits, allFinite4

const
  CompoundBvhThreshold* = 4       ## N <= 4: linear scan; N > 4: flat binned-SAH BVH
  CompoundBvhLeafCap* = 2
  CompoundBvhBins* = 12
  MaxCompoundBvhStack* = 64
  MaxCandidateChildren* = 128

type
  CompoundChildInput*[T: SomeFloat] = object
    shape*: ConvexShape[T]
    localXf*: Transform[T]
    mass*: T                      ## Explicit child mass (> 0 for dynamic; 0 for static)
    userData*: uint32

  CompoundChild*[T: SomeFloat] = object
    shape*: ConvexShape[T]
    localXf*: Transform[T]        ## Re-centered into parent principal-axis COM frame
    localAabb*: Aabb[T]           ## Tight AABB of shape at localXf in parent frame
    userData*: uint32

  CompoundBvhNode*[T: SomeFloat] = object
    bmin*: Vec3[T]
    bmax*: Vec3[T]
    leftOrFirst*: int32           ## Internal: right child index (left = idx+1); leaf: first childOrder idx
    count*: int32                 ## 0 = internal, > 0 = leaf child count

  CompoundShape*[T: SomeFloat] = object
    children*: seq[CompoundChild[T]]
    childOrder*: seq[int32]       ## Leaf permutation for BVH (empty when children.len <= 4)
    nodes*: seq[CompoundBvhNode[T]]
    localBounds*: Aabb[T]         ## Tight union of all child localAabbs in parent COM frame

  CompoundBuildResult*[T: SomeFloat] = object
    compound*: CompoundShape[T]
    massProps*: MassProperties[T] ## com & principalRot map authoring frame -> body COM frame
    recentered*: bool

  CompoundRayHit*[T: SomeFloat] = object
    hit*: bool
    subShapeIdx*: int32
    fraction*: T
    point*: Vec3[T]
    normal*: Vec3[T]

func compoundChildInput*[T: SomeFloat](
  shape: ConvexShape[T];
  localXf: Transform[T] = identityTransform[T]();
  mass: T = T(1);
  userData: uint32 = 0'u32;
): CompoundChildInput[T] {.inline, gcsafe.} =
  CompoundChildInput[T](shape: shape, localXf: localXf, mass: mass, userData: userData)

func axisVal[T: SomeFloat](v: Vec3[T]; axis: int): T {.inline, gcsafe.} =
  case axis
  of 0: v.x
  of 1: v.y
  else: v.z

func buildBvhNode[T: SomeFloat](
  children: seq[CompoundChild[T]];
  childOrder: var seq[int32];
  nodes: var seq[CompoundBvhNode[T]];
  first, count: int;
): int32 {.gcsafe.} =
  let nodeIdx = int32(nodes.len)
  var bounds = children[int(childOrder[first])].localAabb
  var cMin = center(bounds)
  var cMax = cMin
  for i in first + 1 ..< first + count:
    let ab = children[int(childOrder[i])].localAabb
    bounds = merge(bounds, ab)
    let c = center(ab)
    if c.x < cMin.x: cMin.x = c.x
    if c.y < cMin.y: cMin.y = c.y
    if c.z < cMin.z: cMin.z = c.z
    if c.x > cMax.x: cMax.x = c.x
    if c.y > cMax.y: cMax.y = c.y
    if c.z > cMax.z: cMax.z = c.z

  nodes.add(CompoundBvhNode[T](
    bmin: bounds.min,
    bmax: bounds.max,
    leftOrFirst: int32(first),
    count: int32(count),
  ))

  if count <= CompoundBvhLeafCap:
    return nodeIdx

  let extentC = cMax - cMin
  var bestAxis = -1
  var bestSplit = 0
  var bestCost = T(1e30)
  let parentArea = max(surfaceArea(bounds), eps[T]())
  let leafCost = T(count)

  type Bin = object
    bmin, bmax: Vec3[T]
    cnt: int

  for axis in 0 ..< 3:
    let span = axisVal(extentC, axis)
    if span <= eps[T]() * T(10):
      continue
    var bins: array[CompoundBvhBins, Bin]
    let invSpan = T(CompoundBvhBins) / span
    let baseC = axisVal(cMin, axis)

    for i in first ..< first + count:
      let ab = children[int(childOrder[i])].localAabb
      let c = axisVal(center(ab), axis)
      var b = int((c - baseC) * invSpan)
      if b < 0: b = 0
      elif b >= CompoundBvhBins: b = CompoundBvhBins - 1
      if bins[b].cnt == 0:
        bins[b].bmin = ab.min
        bins[b].bmax = ab.max
      else:
        bins[b].bmin = vec3(min(bins[b].bmin.x, ab.min.x), min(bins[b].bmin.y, ab.min.y), min(bins[b].bmin.z, ab.min.z))
        bins[b].bmax = vec3(max(bins[b].bmax.x, ab.max.x), max(bins[b].bmax.y, ab.max.y), max(bins[b].bmax.z, ab.max.z))
      inc bins[b].cnt

    var leftArea: array[CompoundBvhBins - 1, T]
    var leftCnt: array[CompoundBvhBins - 1, int]
    var accMin = vec3(T(1e30), T(1e30), T(1e30))
    var accMax = vec3(T(-1e30), T(-1e30), T(-1e30))
    var accCnt = 0
    for i in 0 ..< CompoundBvhBins - 1:
      if bins[i].cnt > 0:
        if accCnt == 0:
          accMin = bins[i].bmin
          accMax = bins[i].bmax
        else:
          accMin = vec3(min(accMin.x, bins[i].bmin.x), min(accMin.y, bins[i].bmin.y), min(accMin.z, bins[i].bmin.z))
          accMax = vec3(max(accMax.x, bins[i].bmax.x), max(accMax.y, bins[i].bmax.y), max(accMax.z, bins[i].bmax.z))
        accCnt += bins[i].cnt
      leftCnt[i] = accCnt
      leftArea[i] = if accCnt > 0: surfaceArea(aabb(accMin, accMax)) else: T(0)

    accCnt = 0
    for i in countdown(CompoundBvhBins - 1, 1):
      if bins[i].cnt > 0:
        if accCnt == 0:
          accMin = bins[i].bmin
          accMax = bins[i].bmax
        else:
          accMin = vec3(min(accMin.x, bins[i].bmin.x), min(accMin.y, bins[i].bmin.y), min(accMin.z, bins[i].bmin.z))
          accMax = vec3(max(accMax.x, bins[i].bmax.x), max(accMax.y, bins[i].bmax.y), max(accMax.z, bins[i].bmax.z))
        accCnt += bins[i].cnt
      let lCnt = leftCnt[i - 1]
      if lCnt > 0 and accCnt > 0:
        let rArea = surfaceArea(aabb(accMin, accMax))
        let cost = T(0.5) + (leftArea[i - 1] * T(lCnt) + rArea * T(accCnt)) / parentArea
        if cost < bestCost:
          bestCost = cost
          bestAxis = axis
          bestSplit = i

  var mid = first
  if bestAxis >= 0 and bestCost < leafCost:
    let span = axisVal(extentC, bestAxis)
    let splitPos = axisVal(cMin, bestAxis) + (T(bestSplit) / T(CompoundBvhBins)) * span
    var i = first
    var j = first + count - 1
    while i <= j:
      let ci = axisVal(center(children[int(childOrder[i])].localAabb), bestAxis)
      if ci < splitPos:
        inc i
      else:
        swap(childOrder[i], childOrder[j])
        dec j
    mid = i

  # Fallback to median split if SAH partition was degenerate
  if mid <= first or mid >= first + count:
    mid = first + (count div 2)

  discard buildBvhNode(children, childOrder, nodes, first, mid - first)
  let rightIdx = buildBvhNode(children, childOrder, nodes, mid, first + count - mid)
  nodes[int(nodeIdx)].leftOrFirst = rightIdx
  nodes[int(nodeIdx)].count = 0'i32
  nodeIdx

func buildCompoundShape*[T: SomeFloat](
  inputs: openArray[CompoundChildInput[T]];
  recenterToCom: bool = true;
): CompoundBuildResult[T] {.gcsafe.} =
  ## Computes exact Steiner composite inertia + principal-axis frame.
  ## When `recenterToCom = true` (default for dynamic bodies):
  ##   `comXf = transform(massProps.principalRot, massProps.com)`
  ##   `child.localXf = inverse(comXf) * input.localXf`
  ## Builds flat binned-SAH BVH when `inputs.len > CompoundBvhThreshold`.
  let n = inputs.len
  if n == 0:
    return CompoundBuildResult[T](
      compound: CompoundShape[T](
        children: @[],
        childOrder: @[],
        nodes: @[],
        localBounds: aabb(zeroVec3[T](), zeroVec3[T]()),
      ),
      massProps: MassProperties[T](
        mass: T(0),
        com: zeroVec3[T](),
        inertiaAtCom: zeroMat3[T](),
        principalInertia: zeroVec3[T](),
        principalRot: identityQuat[T](),
      ),
    )

  var parts = newSeq[tuple[props: MassProperties[T], localXf: Transform[T]]](n)
  for i in 0 ..< n:
    parts[i] = (primitiveMassProperties(inputs[i].shape, inputs[i].mass), inputs[i].localXf)

  let mProps = combineMassProperties(parts)
  let doRecenter = recenterToCom and mProps.mass > T(0)
  let invComXf =
    if doRecenter:
      inverse(transform(mProps.principalRot, mProps.com))
    else:
      identityTransform[T]()

  var children = newSeq[CompoundChild[T]](n)
  for i in 0 ..< n:
    let lxf = if doRecenter: invComXf * inputs[i].localXf else: inputs[i].localXf
    let lab = computeAabb(inputs[i].shape, lxf)
    children[i] = CompoundChild[T](
      shape: inputs[i].shape,
      localXf: lxf,
      localAabb: lab,
      userData: inputs[i].userData,
    )

  var bounds = children[0].localAabb
  for i in 1 ..< n:
    bounds = merge(bounds, children[i].localAabb)

  var childOrder: seq[int32] = @[]
  var nodes: seq[CompoundBvhNode[T]] = @[]
  if n > CompoundBvhThreshold:
    childOrder = newSeq[int32](n)
    for i in 0 ..< n:
      childOrder[i] = int32(i)
    nodes = newSeqOfCap[CompoundBvhNode[T]](n * 2)
    discard buildBvhNode(children, childOrder, nodes, 0, n)

  CompoundBuildResult[T](
    compound: CompoundShape[T](
      children: children,
      childOrder: childOrder,
      nodes: nodes,
      localBounds: bounds,
    ),
    massProps: mProps,
    recentered: doRecenter,
  )

func compoundWorldTransform*[T: SomeFloat](
  authoringXf: Transform[T];
  massProps: MassProperties[T];
): Transform[T] {.inline, gcsafe.} =
  ## Converts an authoring-frame world pose into the COM/principal-axis body pose:
  ## `authoringXf * transform(massProps.principalRot, massProps.com)`.
  if massProps.mass > T(0):
    authoringXf * transform(massProps.principalRot, massProps.com)
  else:
    authoringXf

func computeCompoundAabb*[T: SomeFloat](
  cmp: CompoundShape[T];
  xf: Transform[T];
): Aabb[T] {.inline, gcsafe.} =
  ## N <= 4: union of `transformed(child.localAabb, xf)` (eliminates up to 5.54x bloat).
  ## N > 4: O(1) `transformed(cmp.localBounds, xf)`.
  let n = cmp.children.len
  if n == 0:
    return aabb(xf.translation, xf.translation)
  if n <= CompoundBvhThreshold:
    var res = computeAabb(cmp.children[0].shape, xf * cmp.children[0].localXf)
    for i in 1 ..< n:
      res = merge(res, computeAabb(cmp.children[i].shape, xf * cmp.children[i].localXf))
    return res
  transformed(cmp.localBounds, xf)

func queryCompoundAabbInto*[T: SomeFloat](
  cmp: CompoundShape[T];
  localQuery: Aabb[T];
  outIndices: var openArray[int32];
): int {.gcsafe.} =
  ## Zero-allocation stack-only query returning child indices whose `localAabb`
  ## overlaps `localQuery`.
  let n = cmp.children.len
  let cap = outIndices.len
  if n == 0 or cap == 0 or not overlaps(cmp.localBounds, localQuery):
    return 0

  var count = 0
  if cmp.nodes.len == 0:
    for i in 0 ..< n:
      if overlaps(cmp.children[i].localAabb, localQuery):
        if count < cap:
          outIndices[count] = int32(i)
          inc count
        else:
          break
    return count

  var stack: array[MaxCompoundBvhStack, int32]
  var sp = 0
  stack[sp] = 0'i32
  inc sp

  while sp > 0:
    dec sp
    let idx = int(stack[sp])
    let nd = cmp.nodes[idx]
    if not overlaps(aabb(nd.bmin, nd.bmax), localQuery):
      continue
    if nd.count > 0:
      let first = int(nd.leftOrFirst)
      for k in first ..< first + int(nd.count):
        let cid = cmp.childOrder[k]
        if overlaps(cmp.children[int(cid)].localAabb, localQuery):
          if count < cap:
            outIndices[count] = cid
            inc count
          else:
            return count
    else:
      let leftIdx = int32(idx + 1)
      let rightIdx = nd.leftOrFirst
      if sp + 2 <= MaxCompoundBvhStack:
        stack[sp] = rightIdx; inc sp
        stack[sp] = leftIdx; inc sp
  count

func raycastCompound*[T: SomeFloat](
  cmp: CompoundShape[T];
  xf: Transform[T];
  origin, dir: Vec3[T];
  maxFraction: T = T(1);
): CompoundRayHit[T] {.gcsafe.} =
  ## Closest-hit raycast against a compound shape, returning world-space hit point/normal
  ## and exact child `subShapeIdx`.
  result = CompoundRayHit[T](hit: false, subShapeIdx: -1'i32, fraction: maxFraction)
  let n = cmp.children.len
  if n == 0 or maxFraction < T(0):
    return

  let invXf = inverse(xf)
  let lOrig = transformPoint(invXf, origin)
  let lDir = transformVector(invXf, dir)

  let rootHit = rayAabb(lOrig, lDir, cmp.localBounds, maxFraction)
  if not rootHit.hit:
    return

  var curMax = maxFraction
  var bestLocalPt = zeroVec3[T]()
  var bestLocalN = zeroVec3[T]()

  if cmp.nodes.len == 0:
    for i in 0 ..< n:
      let bb = rayAabb(lOrig, lDir, cmp.children[i].localAabb, curMax)
      if not bb.hit:
        continue
      let h = raycastShape(lOrig, lDir, cmp.children[i].shape, cmp.children[i].localXf, curMax)
      if h.hit and h.fraction < curMax:
        curMax = h.fraction
        result.hit = true
        result.subShapeIdx = int32(i)
        result.fraction = h.fraction
        bestLocalPt = h.point
        bestLocalN = h.normal
  else:
    var stackIdx: array[MaxCompoundBvhStack, int32]
    var stackDist: array[MaxCompoundBvhStack, T]
    var sp = 0
    stackIdx[sp] = 0'i32
    stackDist[sp] = rootHit.fraction
    inc sp

    while sp > 0:
      dec sp
      if stackDist[sp] > curMax:
        continue
      let idx = int(stackIdx[sp])
      let nd = cmp.nodes[idx]
      if nd.count > 0:
        let first = int(nd.leftOrFirst)
        for k in first ..< first + int(nd.count):
          let cid = int(cmp.childOrder[k])
          let bb = rayAabb(lOrig, lDir, cmp.children[cid].localAabb, curMax)
          if not bb.hit:
            continue
          let h = raycastShape(lOrig, lDir, cmp.children[cid].shape, cmp.children[cid].localXf, curMax)
          if h.hit and h.fraction < curMax:
            curMax = h.fraction
            result.hit = true
            result.subShapeIdx = int32(cid)
            result.fraction = h.fraction
            bestLocalPt = h.point
            bestLocalN = h.normal
      else:
        let leftIdx = int32(idx + 1)
        let rightIdx = nd.leftOrFirst
        let lNd = cmp.nodes[int(leftIdx)]
        let rNd = cmp.nodes[int(rightIdx)]
        let hl = rayAabb(lOrig, lDir, aabb(lNd.bmin, lNd.bmax), curMax)
        let hr = rayAabb(lOrig, lDir, aabb(rNd.bmin, rNd.bmax), curMax)
        if hl.hit and hr.hit:
          if hl.fraction <= hr.fraction:
            if sp + 2 <= MaxCompoundBvhStack:
              stackIdx[sp] = rightIdx; stackDist[sp] = hr.fraction; inc sp
              stackIdx[sp] = leftIdx; stackDist[sp] = hl.fraction; inc sp
          else:
            if sp + 2 <= MaxCompoundBvhStack:
              stackIdx[sp] = leftIdx; stackDist[sp] = hl.fraction; inc sp
              stackIdx[sp] = rightIdx; stackDist[sp] = hr.fraction; inc sp
        elif hl.hit:
          if sp < MaxCompoundBvhStack:
            stackIdx[sp] = leftIdx; stackDist[sp] = hl.fraction; inc sp
        elif hr.hit:
          if sp < MaxCompoundBvhStack:
            stackIdx[sp] = rightIdx; stackDist[sp] = hr.fraction; inc sp

  if result.hit:
    result.point = transformPoint(xf, bestLocalPt)
    result.normal = normalizeSafe(transformVector(xf, bestLocalN))

func principalAircraftFrame*[T: SomeFloat](inertia: Mat3[T]): tuple[principal: Vec3[T], rot: Quat[T]] =
  var scale = T(0)
  for c in 0 ..< 3:
    for r in 0 ..< 3:
      let v = axisVal(inertia.cols[c], r)
      checkFlight(isFiniteBits(v), "inertia is not finite")
      scale = max(scale, abs(v))
  checkFlight(scale > T(0), "inertia must be positive definite")
  let tol = T(64) * eps[T]()
  var n = zeroMat3[T]()
  for c in 0 ..< 3:
    n.cols[c] = inertia.cols[c] / scale
  for c in 0 ..< 3:
    for r in 0 ..< c:
      checkFlight(abs(axisVal(inertia.cols[c], r) - axisVal(inertia.cols[r], c)) <= tol * scale,
        "inertia is not symmetric")
  var diagonal = true
  for c in 0 ..< 3:
    for r in 0 ..< 3:
      if c != r and axisVal(inertia.cols[c], r) != T(0): diagonal = false

  if diagonal:
    result.principal = vec3(inertia.cols[0].x, inertia.cols[1].y, inertia.cols[2].z)
    result.rot = identityQuat[T]()
  else:
    let e = symEigen3x3(n)
    const perms = [[0,1,2], [0,2,1], [1,0,2], [1,2,0], [2,0,1], [2,1,0]]
    var bestTrace = T(-100)
    var found = false
    for p in perms:
      var cols: array[3, Vec3[T]]
      for j in 0 ..< 3:
        cols[j] = e.eigenvectors.cols[p[j]]
        if axisVal(cols[j], j) < T(0): cols[j] = -cols[j]
      var m = mat3FromColumns(cols[0], cols[1], cols[2])
      if determinant(m) < T(0):
        var k = 0
        for j in 1 .. 2:
          if abs(axisVal(cols[j], j)) < abs(axisVal(cols[k], k)): k = j
        cols[k] = -cols[k]
        m = mat3FromColumns(cols[0], cols[1], cols[2])
      let tr = trace(m)
      if not found or tr > bestTrace:
        found = true
        bestTrace = tr
        result.principal = vec3(
          axisVal(e.eigenvalues, p[0]) * scale,
          axisVal(e.eigenvalues, p[1]) * scale,
          axisVal(e.eigenvalues, p[2]) * scale)
        var q = toQuat(m)
        if q.w < T(0): q = -q
        result.rot = q

  let a = result.principal.x / scale
  let b = result.principal.y / scale
  let c = result.principal.z / scale
  checkFlight(finiteVec(result.principal) and a > T(0) and b > T(0) and c > T(0),
    "principal moments of inertia must be positive")
  checkFlight(a <= b + c + tol and b <= a + c + tol and c <= a + b + tol,
    "principal moments of inertia violate the triangle inequality")

func buildCompoundShapeWithMass*[T: SomeFloat](inputs: openArray[CompoundChildInput[T]];
    mass: T; inertiaAtOrigin: Mat3[T]): CompoundBuildResult[T] =
  ## Build a compound whose mass and inertia are given explicitly about the authoring origin.
  checkFlight(inputs.len > 0, "compound with explicit mass needs at least one child")
  checkFlight(isFiniteBits(mass) and mass > T(0) and isFiniteBits(T(1) / mass),
    "compound mass must be finite and positive")
  let pf = principalAircraftFrame(inertiaAtOrigin)
  var children = newSeq[CompoundChildInput[T]](inputs.len)
  var total = 0.0
  for i in 0 ..< inputs.len:
    let c = inputs[i]
    checkFlight(isFiniteBits(c.mass) and c.mass > T(0), "compound child mass must be finite and positive")
    let q = c.localXf.rotation
    checkFlight(allFinite4(q.x, q.y, q.z, q.w) and norm(q) > T(0) and finiteVec(c.localXf.translation),
      "compound child transform is invalid")
    total += float64(c.mass)
    children[i] = c
  for i in 0 ..< children.len:
    children[i].mass = T(float64(mass) * (float64(inputs[i].mass) / total))
    checkFlight(children[i].mass > T(0), "compound child mass is too small")
  result = buildCompoundShape(children, recenterToCom = false)
  result.massProps = MassProperties[T](
    mass: mass, com: zeroVec3[T](), inertiaAtCom: inertiaAtOrigin,
    principalInertia: pf.principal, principalRot: pf.rot)
  let inv = inverse(transform(pf.rot, zeroVec3[T]()))
  for i in 0 ..< result.compound.children.len:
    let xf = inv * result.compound.children[i].localXf
    result.compound.children[i].localXf = xf
    result.compound.children[i].localAabb = computeAabb(result.compound.children[i].shape, xf)
  var bounds = result.compound.children[0].localAabb
  for i in 1 ..< result.compound.children.len:
    bounds = merge(bounds, result.compound.children[i].localAabb)
  result.compound.localBounds = bounds
  if result.compound.children.len > CompoundBvhThreshold:
    let n = result.compound.children.len
    result.compound.childOrder = newSeq[int32](n)
    for i in 0 ..< n:
      result.compound.childOrder[i] = int32(i)
    result.compound.nodes = newSeqOfCap[CompoundBvhNode[T]](n * 2)
    discard buildBvhNode(result.compound.children, result.compound.childOrder, result.compound.nodes, 0, n)
  result.recentered = true
