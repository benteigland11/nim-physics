## Self-contained generic 3D Dynamic AABB Tree (BVH) parameterized over `T: SomeFloat`.
##
## Features Catto (2025) single-descent greedy SAH insertion with optimistic
## lower-bound clamping, local SAH grandchild-swap rotations on upward refit,
## fat AABBs with asymmetric displacement lookahead, iterative AABB queries,
## and canonical sorted overlap-pair extraction.

import std/algorithm

const
  NullNode* = -1'i32

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  Aabb3*[T: SomeFloat] = object
    min*, max*: Vec3[T]

  ProxyId* = distinct int32

  OverlapPair* = object
    a*, b*: int32

  BvhNode[T: SomeFloat] = object
    bounds: Aabb3[T]
    parentOrNext: int32
    left: int32
    right: int32
    height: int32
    itemId: int32

  DynamicBvh3D*[T: SomeFloat] = object
    nodes: seq[BvhNode[T]]
    root: int32
    freeList: int32
    nodeCount: int32
    leafCount*: int32
    fatMargin*: T
    displacementMultiplier*: T

const
  NullProxy* = ProxyId(NullNode)

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func zeroVec3*[T: SomeFloat](): Vec3[T] {.inline.} =
  Vec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `*`*[T: SomeFloat](v: Vec3[T]; s: T): Vec3[T] {.inline.} =
  Vec3[T](x: v.x * s, y: v.y * s, z: v.z * s)

func aabb3*[T: SomeFloat](mn, mx: Vec3[T]): Aabb3[T] {.inline.} =
  Aabb3[T](min: mn, max: mx)

func merge*[T: SomeFloat](a, b: Aabb3[T]): Aabb3[T] {.inline.} =
  Aabb3[T](
    min: vec3(min(a.min.x, b.min.x), min(a.min.y, b.min.y), min(a.min.z, b.min.z)),
    max: vec3(max(a.max.x, b.max.x), max(a.max.y, b.max.y), max(a.max.z, b.max.z)),
  )

func expand*[T: SomeFloat](a: Aabb3[T]; margin: T): Aabb3[T] {.inline.} =
  let m = vec3(margin, margin, margin)
  Aabb3[T](min: a.min - m, max: a.max + m)

func overlaps*[T: SomeFloat](a, b: Aabb3[T]): bool {.inline.} =
  a.min.x <= b.max.x and a.max.x >= b.min.x and
  a.min.y <= b.max.y and a.max.y >= b.min.y and
  a.min.z <= b.max.z and a.max.z >= b.min.z

func contains*[T: SomeFloat](a, b: Aabb3[T]): bool {.inline.} =
  b.min.x >= a.min.x and b.max.x <= a.max.x and
  b.min.y >= a.min.y and b.max.y <= a.max.y and
  b.min.z >= a.min.z and b.max.z <= a.max.z

func surfaceArea*[T: SomeFloat](a: Aabb3[T]): T {.inline.} =
  let d = a.max - a.min
  T(2) * (d.x * d.y + d.y * d.z + d.z * d.x)

func `==`*(a, b: ProxyId): bool {.borrow.}
func `<`*(a, b: ProxyId): bool {.borrow.}
func `$`*(a: ProxyId): string {.inline.} = $int32(a)

func `==`*(x, y: OverlapPair): bool {.inline.} =
  x.a == y.a and x.b == y.b

func `<`*(x, y: OverlapPair): bool {.inline.} =
  if x.a != y.a: x.a < y.a else: x.b < y.b

func isLeaf[T](n: BvhNode[T]): bool {.inline.} =
  n.left == NullNode

func growPool[T: SomeFloat](tree: var DynamicBvh3D[T]; newCap: int) =
  let oldCap = tree.nodes.len
  tree.nodes.setLen(newCap)
  for i in oldCap ..< newCap:
    tree.nodes[i].parentOrNext = if i + 1 < newCap: int32(i + 1) else: NullNode
    tree.nodes[i].left = NullNode
    tree.nodes[i].right = NullNode
    tree.nodes[i].height = -1'i32
    tree.nodes[i].itemId = -1'i32
  tree.freeList = int32(oldCap)

func initDynamicBvh3D*[T: SomeFloat](
  initialCapacity = 64;
  fatMargin: T = T(0.1);
  displacementMultiplier: T = T(2);
): DynamicBvh3D[T] =
  let cap = max(16, initialCapacity)
  result = DynamicBvh3D[T](
    root: NullNode,
    freeList: NullNode,
    nodeCount: 0,
    leafCount: 0,
    fatMargin: fatMargin,
    displacementMultiplier: displacementMultiplier,
  )
  result.growPool(cap)

func allocNode[T: SomeFloat](tree: var DynamicBvh3D[T]): int32 =
  if tree.freeList == NullNode:
    tree.growPool(max(16, tree.nodes.len * 2))
  let idx = tree.freeList
  tree.freeList = tree.nodes[idx].parentOrNext
  tree.nodes[idx].parentOrNext = NullNode
  tree.nodes[idx].left = NullNode
  tree.nodes[idx].right = NullNode
  tree.nodes[idx].height = 0
  tree.nodes[idx].itemId = -1'i32
  inc tree.nodeCount
  idx

func freeNode[T: SomeFloat](tree: var DynamicBvh3D[T]; idx: int32) =
  tree.nodes[idx].parentOrNext = tree.freeList
  tree.nodes[idx].left = NullNode
  tree.nodes[idx].right = NullNode
  tree.nodes[idx].height = -1'i32
  tree.nodes[idx].itemId = -1'i32
  tree.freeList = idx
  dec tree.nodeCount

func rotateNode[T: SomeFloat](tree: var DynamicBvh3D[T]; nA: int32) =
  if nA == NullNode or tree.nodes[nA].height < 2:
    return
  let nB = tree.nodes[nA].left
  let nC = tree.nodes[nA].right
  if nB == NullNode or nC == NullNode:
    return

  let areaB = surfaceArea(tree.nodes[nB].bounds)
  let areaC = surfaceArea(tree.nodes[nC].bounds)
  var bestCost = T(0)
  var bestRot = 0

  if not tree.nodes[nB].isLeaf:
    let nD = tree.nodes[nB].left
    let nE = tree.nodes[nB].right
    let costCD = surfaceArea(merge(tree.nodes[nC].bounds, tree.nodes[nE].bounds)) - areaB
    if costCD < bestCost:
      bestCost = costCD
      bestRot = 1
    let costCE = surfaceArea(merge(tree.nodes[nC].bounds, tree.nodes[nD].bounds)) - areaB
    if costCE < bestCost:
      bestCost = costCE
      bestRot = 2

  if not tree.nodes[nC].isLeaf:
    let nF = tree.nodes[nC].left
    let nG = tree.nodes[nC].right
    let costBF = surfaceArea(merge(tree.nodes[nB].bounds, tree.nodes[nG].bounds)) - areaC
    if costBF < bestCost:
      bestCost = costBF
      bestRot = 3
    let costBG = surfaceArea(merge(tree.nodes[nB].bounds, tree.nodes[nF].bounds)) - areaC
    if costBG < bestCost:
      bestCost = costBG
      bestRot = 4

  case bestRot
  of 1:
    let nD = tree.nodes[nB].left
    let nE = tree.nodes[nB].right
    tree.nodes[nA].right = nD
    tree.nodes[nD].parentOrNext = nA
    tree.nodes[nB].left = nC
    tree.nodes[nC].parentOrNext = nB
    tree.nodes[nB].bounds = merge(tree.nodes[nC].bounds, tree.nodes[nE].bounds)
    tree.nodes[nB].height = 1'i32 + max(tree.nodes[nC].height, tree.nodes[nE].height)
    tree.nodes[nA].height = 1'i32 + max(tree.nodes[nB].height, tree.nodes[nD].height)
  of 2:
    let nD = tree.nodes[nB].left
    let nE = tree.nodes[nB].right
    tree.nodes[nA].right = nE
    tree.nodes[nE].parentOrNext = nA
    tree.nodes[nB].right = nC
    tree.nodes[nC].parentOrNext = nB
    tree.nodes[nB].bounds = merge(tree.nodes[nD].bounds, tree.nodes[nC].bounds)
    tree.nodes[nB].height = 1'i32 + max(tree.nodes[nD].height, tree.nodes[nC].height)
    tree.nodes[nA].height = 1'i32 + max(tree.nodes[nB].height, tree.nodes[nE].height)
  of 3:
    let nF = tree.nodes[nC].left
    let nG = tree.nodes[nC].right
    tree.nodes[nA].left = nF
    tree.nodes[nF].parentOrNext = nA
    tree.nodes[nC].left = nB
    tree.nodes[nB].parentOrNext = nC
    tree.nodes[nC].bounds = merge(tree.nodes[nB].bounds, tree.nodes[nG].bounds)
    tree.nodes[nC].height = 1'i32 + max(tree.nodes[nB].height, tree.nodes[nG].height)
    tree.nodes[nA].height = 1'i32 + max(tree.nodes[nF].height, tree.nodes[nC].height)
  of 4:
    let nF = tree.nodes[nC].left
    let nG = tree.nodes[nC].right
    tree.nodes[nA].left = nG
    tree.nodes[nG].parentOrNext = nA
    tree.nodes[nC].right = nB
    tree.nodes[nB].parentOrNext = nC
    tree.nodes[nC].bounds = merge(tree.nodes[nF].bounds, tree.nodes[nB].bounds)
    tree.nodes[nC].height = 1'i32 + max(tree.nodes[nF].height, tree.nodes[nB].height)
    tree.nodes[nA].height = 1'i32 + max(tree.nodes[nG].height, tree.nodes[nC].height)
  else:
    discard

func refitUpwards[T: SomeFloat](tree: var DynamicBvh3D[T]; startIdx: int32; doRotate: bool = true) =
  var idx = startIdx
  while idx != NullNode:
    let l = tree.nodes[idx].left
    let r = tree.nodes[idx].right
    tree.nodes[idx].bounds = merge(tree.nodes[l].bounds, tree.nodes[r].bounds)
    tree.nodes[idx].height = 1'i32 + max(tree.nodes[l].height, tree.nodes[r].height)
    if doRotate:
      tree.rotateNode(idx)
    idx = tree.nodes[idx].parentOrNext

func insertLeaf[T: SomeFloat](tree: var DynamicBvh3D[T]; leafIdx: int32; doRotate: bool = true) =
  if tree.root == NullNode:
    tree.root = leafIdx
    tree.nodes[leafIdx].parentOrNext = NullNode
    return

  let leafBounds = tree.nodes[leafIdx].bounds
  let areaD = surfaceArea(leafBounds)

  var cur = tree.root
  var inheritedCost = T(0)
  while not tree.nodes[cur].isLeaf:
    let curBounds = tree.nodes[cur].bounds
    let areaS = surfaceArea(curBounds)
    let directCost = surfaceArea(merge(curBounds, leafBounds))
    let costS = directCost + inheritedCost
    let nextInherited = inheritedCost + directCost - areaS

    let c1 = tree.nodes[cur].left
    let c2 = tree.nodes[cur].right
    let dc1 = surfaceArea(merge(tree.nodes[c1].bounds, leafBounds))
    let dc2 = surfaceArea(merge(tree.nodes[c2].bounds, leafBounds))

    let cost1 =
      if tree.nodes[c1].isLeaf: dc1 + nextInherited
      else: nextInherited + dc1 + min(T(0), areaD - surfaceArea(tree.nodes[c1].bounds))

    let cost2 =
      if tree.nodes[c2].isLeaf: dc2 + nextInherited
      else: nextInherited + dc2 + min(T(0), areaD - surfaceArea(tree.nodes[c2].bounds))

    if costS < cost1 and costS < cost2:
      break
    if cost1 <= cost2: cur = c1 else: cur = c2
    inheritedCost = nextInherited

  let sibling = cur
  let oldParent = tree.nodes[sibling].parentOrNext
  let newParent = tree.allocNode()
  tree.nodes[newParent].parentOrNext = oldParent
  tree.nodes[newParent].bounds = merge(leafBounds, tree.nodes[sibling].bounds)
  tree.nodes[newParent].height = tree.nodes[sibling].height + 1'i32
  tree.nodes[newParent].left = sibling
  tree.nodes[newParent].right = leafIdx
  tree.nodes[sibling].parentOrNext = newParent
  tree.nodes[leafIdx].parentOrNext = newParent

  if oldParent != NullNode:
    if tree.nodes[oldParent].left == sibling:
      tree.nodes[oldParent].left = newParent
    else:
      tree.nodes[oldParent].right = newParent
  else:
    tree.root = newParent

  tree.refitUpwards(oldParent, doRotate)

func removeLeaf[T: SomeFloat](tree: var DynamicBvh3D[T]; leafIdx: int32; doRotate: bool = true) =
  if leafIdx == tree.root:
    tree.root = NullNode
    return

  let parent = tree.nodes[leafIdx].parentOrNext
  let grandParent = tree.nodes[parent].parentOrNext
  let sibling =
    if tree.nodes[parent].left == leafIdx: tree.nodes[parent].right
    else: tree.nodes[parent].left

  if grandParent != NullNode:
    if tree.nodes[grandParent].left == parent:
      tree.nodes[grandParent].left = sibling
    else:
      tree.nodes[grandParent].right = sibling
    tree.nodes[sibling].parentOrNext = grandParent
    tree.freeNode(parent)
    tree.refitUpwards(grandParent, doRotate)
  else:
    tree.root = sibling
    tree.nodes[sibling].parentOrNext = NullNode
    tree.freeNode(parent)

func insert*[T: SomeFloat](
  tree: var DynamicBvh3D[T];
  itemId: int32;
  bounds: Aabb3[T];
  doRotate: bool = true;
): ProxyId =
  let leafIdx = tree.allocNode()
  tree.nodes[leafIdx].bounds = expand(bounds, tree.fatMargin)
  tree.nodes[leafIdx].itemId = itemId
  tree.nodes[leafIdx].height = 0
  tree.insertLeaf(leafIdx, doRotate)
  inc tree.leafCount
  ProxyId(leafIdx)

func remove*[T: SomeFloat](tree: var DynamicBvh3D[T]; proxy: ProxyId; doRotate: bool = true) =
  let leafIdx = int32(proxy)
  if leafIdx < 0 or leafIdx >= int32(tree.nodes.len) or tree.nodes[leafIdx].height < 0:
    return
  tree.removeLeaf(leafIdx, doRotate)
  tree.freeNode(leafIdx)
  dec tree.leafCount

func update*[T: SomeFloat](
  tree: var DynamicBvh3D[T];
  proxy: ProxyId;
  bounds: Aabb3[T];
  displacement: Vec3[T] = zeroVec3[T]();
  doRotate: bool = true;
): bool =
  let leafIdx = int32(proxy)
  if contains(tree.nodes[leafIdx].bounds, bounds):
    return false
  tree.removeLeaf(leafIdx, doRotate)
  var fat = expand(bounds, tree.fatMargin)
  let d = displacement * tree.displacementMultiplier
  if d.x < T(0): fat.min.x += d.x else: fat.max.x += d.x
  if d.y < T(0): fat.min.y += d.y else: fat.max.y += d.y
  if d.z < T(0): fat.min.z += d.z else: fat.max.z += d.z
  tree.nodes[leafIdx].bounds = fat
  tree.insertLeaf(leafIdx, doRotate)
  true

func fatBounds*[T: SomeFloat](tree: DynamicBvh3D[T]; proxy: ProxyId): Aabb3[T] {.inline.} =
  tree.nodes[int32(proxy)].bounds

func totalInternalSurfaceArea*[T: SomeFloat](tree: DynamicBvh3D[T]): T =
  result = T(0)
  for i in 0 ..< tree.nodes.len:
    if tree.nodes[i].height > 0:
      result += surfaceArea(tree.nodes[i].bounds)

func queryAabb*[T: SomeFloat](tree: DynamicBvh3D[T]; bounds: Aabb3[T]; outIds: var seq[int32]) =
  outIds.setLen(0)
  if tree.root == NullNode:
    return
  var stack = newSeqOfCap[int32](64)
  stack.add(tree.root)
  while stack.len > 0:
    let idx = stack.pop()
    if not overlaps(tree.nodes[idx].bounds, bounds):
      continue
    if tree.nodes[idx].isLeaf:
      outIds.add(tree.nodes[idx].itemId)
    else:
      stack.add(tree.nodes[idx].right)
      stack.add(tree.nodes[idx].left)

func queryPairs*[T: SomeFloat](tree: DynamicBvh3D[T]; outPairs: var seq[OverlapPair]) =
  outPairs.setLen(0)
  if tree.root == NullNode:
    return
  var stack = newSeqOfCap[int32](64)
  for pA in 0 ..< int32(tree.nodes.len):
    if tree.nodes[pA].height != 0:
      continue
    let boundsA = tree.nodes[pA].bounds
    let idA = tree.nodes[pA].itemId
    stack.setLen(0)
    stack.add(tree.root)
    while stack.len > 0:
      let idx = stack.pop()
      if not overlaps(tree.nodes[idx].bounds, boundsA):
        continue
      if tree.nodes[idx].isLeaf:
        if idx > pA:
          let idB = tree.nodes[idx].itemId
          if idA < idB: outPairs.add(OverlapPair(a: idA, b: idB))
          else: outPairs.add(OverlapPair(a: idB, b: idA))
      else:
        stack.add(tree.nodes[idx].right)
        stack.add(tree.nodes[idx].left)
  outPairs.sort()

func nodePoolLen*[T: SomeFloat](tree: DynamicBvh3D[T]): int32 {.inline.} =
  ## Returns the current node pool length for partitioning read-only leaf-range queries.
  int32(tree.nodes.len)

func queryLeafRange*[T: SomeFloat](
  tree: DynamicBvh3D[T];
  startNode, endNode: int32;
  outPairs: var seq[OverlapPair];
  scratchStack: var seq[int32];
) {.gcsafe.} =
  ## Read-only overlap extraction for all active leaves in `startNode ..< endNode`.
  ## Emits each overlapping pair (idx > pA) once in canonical a < b order (unsorted).
  ## Safe to call concurrently from multiple threads with disjoint ranges and per-thread scratch.
  outPairs.setLen(0)
  if tree.root == NullNode:
    return
  let lo = max(0'i32, startNode)
  let hi = min(int32(tree.nodes.len), endNode)
  for pA in lo ..< hi:
    if tree.nodes[pA].height != 0:
      continue
    let boundsA = tree.nodes[pA].bounds
    let idA = tree.nodes[pA].itemId
    scratchStack.setLen(0)
    scratchStack.add(tree.root)
    while scratchStack.len > 0:
      let idx = scratchStack.pop()
      if not overlaps(tree.nodes[idx].bounds, boundsA):
        continue
      if tree.nodes[idx].isLeaf:
        if idx > pA:
          let idB = tree.nodes[idx].itemId
          if idA < idB: outPairs.add(OverlapPair(a: idA, b: idB))
          else: outPairs.add(OverlapPair(a: idB, b: idA))
      else:
        scratchStack.add(tree.nodes[idx].right)
        scratchStack.add(tree.nodes[idx].left)

# ---------------------------------------------------------------------------
# v1.2.0 additions
# ---------------------------------------------------------------------------

func rootNode*[T: SomeFloat](tree: DynamicBvh3D[T]): int32 {.inline.} =
  ## Index of the root node (`NullNode` if the tree is empty).
  tree.root

func nodeBounds*[T: SomeFloat](tree: DynamicBvh3D[T]; idx: int32): Aabb3[T] {.inline.} =
  tree.nodes[idx].bounds

func nodeLeft*[T: SomeFloat](tree: DynamicBvh3D[T]; idx: int32): int32 {.inline.} =
  tree.nodes[idx].left

func nodeRight*[T: SomeFloat](tree: DynamicBvh3D[T]; idx: int32): int32 {.inline.} =
  tree.nodes[idx].right

func nodeItemId*[T: SomeFloat](tree: DynamicBvh3D[T]; idx: int32): int32 {.inline.} =
  tree.nodes[idx].itemId

func nodeUserId*[T: SomeFloat](tree: DynamicBvh3D[T]; idx: int32): int32 {.inline.} =
  ## Alias of `nodeItemId` (engine naming).
  tree.nodes[idx].itemId

func nodeIsLeaf*[T: SomeFloat](tree: DynamicBvh3D[T]; idx: int32): bool {.inline.} =
  tree.nodes[idx].left == NullNode

template overlapsB[T, B](n: Aabb3[T]; b: B): bool =
  ## Overlap test against any AABB-like object with min/max.x/y/z fields.
  ## Same expression order as `overlaps(Aabb3, Aabb3)`.
  not (n.max.x < b.min.x or n.min.x > b.max.x or
       n.max.y < b.min.y or n.min.y > b.max.y or
       n.max.z < b.min.z or n.min.z > b.max.z)

func queryAabbInto*[T: SomeFloat; B](
  tree: DynamicBvh3D[T];
  bounds: B;
  outIds: var seq[int32];
  scratchStack: var seq[int32];
) =
  ## Zero-allocation steady-state AABB overlap query reusing `scratchStack`.
  ## Accepts `Aabb3[T]` or any structurally identical AABB type.
  outIds.setLen(0)
  scratchStack.setLen(0)
  if tree.root == NullNode:
    return
  scratchStack.add(tree.root)
  while scratchStack.len > 0:
    let idx = scratchStack.pop()
    if not overlapsB(tree.nodes[idx].bounds, bounds):
      continue
    if tree.nodes[idx].isLeaf:
      outIds.add(tree.nodes[idx].itemId)
    else:
      scratchStack.add(tree.nodes[idx].right)
      scratchStack.add(tree.nodes[idx].left)

iterator queryAabbLeaves*[T: SomeFloat; B](tree: DynamicBvh3D[T]; bounds: B): int32 {.inline.} =
  ## Zero-allocation inline iterator (stack-resident `array[256, int32]`) yielding
  ## every active leaf item id whose fat AABB overlaps `bounds`.
  ## NOTE: like the engine version, traversal silently stops pushing children if
  ## the fixed stack would overflow (sp + 2 > 256).
  if tree.root != NullNode:
    var stack: array[256, int32]
    var sp = 0
    stack[sp] = tree.root
    inc sp
    while sp > 0:
      dec sp
      let idx = stack[sp]
      if not overlapsB(tree.nodes[idx].bounds, bounds):
        continue
      if tree.nodes[idx].isLeaf:
        yield tree.nodes[idx].itemId
      else:
        if sp + 2 <= stack.len:
          stack[sp] = tree.nodes[idx].right
          inc sp
          stack[sp] = tree.nodes[idx].left
          inc sp

func queryPairsUnsorted*[T: SomeFloat](
  tree: DynamicBvh3D[T];
  outPairs: var seq[OverlapPair];
  scratchStack: var seq[int32];
) {.inline.} =
  ## Extracts all overlapping leaf pairs in canonical a < b form WITHOUT sorting,
  ## reusing `scratchStack`. Equivalent to `queryLeafRange(0, nodePoolLen, ...)`.
  ## The caller applies its own deterministic sort (e.g. radix sort).
  tree.queryLeafRange(0'i32, tree.nodePoolLen(), outPairs, scratchStack)

func queryPairsInto*[T: SomeFloat](
  tree: DynamicBvh3D[T];
  outPairs: var seq[OverlapPair];
  scratchStack: var seq[int32];
) =
  ## Sorted pair extraction reusing `scratchStack`; sorts with `std/algorithm.sort`
  ## exactly like `queryPairs`. NOTE: under `from ... import nil` the caller must
  ## also import `<` for `OverlapPair` (std/algorithm resolves `<` at the
  ## instantiation site). Use `queryPairsUnsorted` + caller sort to avoid this.
  tree.queryPairsUnsorted(outPairs, scratchStack)
  outPairs.sort()

type PairSortHook*[P] = proc (pairs: var seq[P]) {.nimcall, gcsafe.}

func queryPairsWithSort*[T: SomeFloat; P](
  tree: DynamicBvh3D[T];
  outPairs: var seq[P];
  scratchStack: var seq[int32];
  sortHook: PairSortHook[P];
) =
  ## Unsorted extraction into a caller pair type `P` (fields a, b: int32),
  ## followed by a caller-supplied `{.nimcall.}` sort hook (no `<` visibility
  ## requirement at the instantiation site, no closure allocation).
  outPairs.setLen(0)
  if tree.root != NullNode:
    for pA in 0 ..< int32(tree.nodes.len):
      if tree.nodes[pA].height != 0:
        continue
      let boundsA = tree.nodes[pA].bounds
      let idA = tree.nodes[pA].itemId
      scratchStack.setLen(0)
      scratchStack.add(tree.root)
      while scratchStack.len > 0:
        let idx = scratchStack.pop()
        if not overlaps(tree.nodes[idx].bounds, boundsA):
          continue
        if tree.nodes[idx].isLeaf:
          if idx > pA:
            let idB = tree.nodes[idx].itemId
            if idA < idB: outPairs.add(P(a: idA, b: idB))
            else: outPairs.add(P(a: idB, b: idA))
        else:
          scratchStack.add(tree.nodes[idx].right)
          scratchStack.add(tree.nodes[idx].left)
  if sortHook != nil:
    sortHook(outPairs)

func queryLeafRangeInto*[T: SomeFloat; P](
  tree: DynamicBvh3D[T];
  lo, hi: int32;
  outPairs: var seq[P];
  scratchStack: var seq[int32];
) =
  ## Zero-copy parallel-friendly leaf-range pair extraction writing directly
  ## into caller pair type P (with fields a, b: int32).
  outPairs.setLen(0)
  if tree.root == NullNode or lo >= hi:
    return
  let hiClamped = min(hi, int32(tree.nodes.len))
  for pA in lo ..< hiClamped:
    if tree.nodes[pA].height != 0:
      continue
    let boundsA = tree.nodes[pA].bounds
    let idA = tree.nodes[pA].itemId
    scratchStack.setLen(0)
    scratchStack.add(tree.root)
    while scratchStack.len > 0:
      let idx = scratchStack.pop()
      if not overlaps(tree.nodes[idx].bounds, boundsA):
        continue
      if tree.nodes[idx].isLeaf:
        if idx > pA:
          let idB = tree.nodes[idx].itemId
          if idA < idB: outPairs.add(P(a: idA, b: idB))
          else: outPairs.add(P(a: idB, b: idA))
      else:
        scratchStack.add(tree.nodes[idx].right)
        scratchStack.add(tree.nodes[idx].left)

func queryPairsUnsortedInto*[T: SomeFloat; P](
  tree: DynamicBvh3D[T];
  outPairs: var seq[P];
  scratchStack: var seq[int32];
) {.inline.} =
  tree.queryLeafRangeInto(0'i32, int32(tree.nodes.len), outPairs, scratchStack)

func clear*[T: SomeFloat](tree: var DynamicBvh3D[T]) =
  ## Removes every proxy while keeping the allocated node capacity,
  ## `fatMargin` and `displacementMultiplier`. All existing nodes are relinked
  ## into the free list exactly as `growPool` initializes fresh nodes.
  ## Performs no allocations.
  tree.root = NullNode
  tree.nodeCount = 0
  tree.leafCount = 0
  let cap = tree.nodes.len
  for i in 0 ..< cap:
    tree.nodes[i].parentOrNext = if i + 1 < cap: int32(i + 1) else: NullNode
    tree.nodes[i].left = NullNode
    tree.nodes[i].right = NullNode
    tree.nodes[i].height = -1'i32
    tree.nodes[i].itemId = -1'i32
  tree.freeList = if cap > 0: 0'i32 else: NullNode

func insertFat*[T: SomeFloat](
  tree: var DynamicBvh3D[T];
  itemId: int32;
  fatBounds: Aabb3[T];
  doRotate: bool = true;
): ProxyId =
  ## Like `insert`, but stores `fatBounds` verbatim without expanding it by
  ## `fatMargin`.
  let leafIdx = tree.allocNode()
  tree.nodes[leafIdx].bounds = fatBounds
  tree.nodes[leafIdx].itemId = itemId
  tree.nodes[leafIdx].height = 0
  tree.insertLeaf(leafIdx, doRotate)
  inc tree.leafCount
  ProxyId(leafIdx)
