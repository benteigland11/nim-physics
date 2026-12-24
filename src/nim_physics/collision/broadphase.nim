## Dynamic AABB Tree (BVH) broadphase parameterized over `T: SomeFloat`.
##
## Implements Erin Catto's Box2D v3 (March 2025) single-descent greedy SAH
## insertion with optimistic lower-bound clamping, local SAH grandchild-swap
## rotations on upward refit, fat AABBs with asymmetric displacement lookahead,
## contiguous free-list node storage, and strictly deterministic canonical
## overlap-pair extraction.

import std/algorithm
import ../math/[vec3, aabb]
import cg/universal_radix_sort64_nim/src/radix_sort64_lib

const
  NullNode* = -1'i32

type
  ProxyId* = distinct int32

  BodyPair* = object
    a*, b*: int32

  RaycastHit*[T: SomeFloat] = object
    userId*: int32
    fraction*: T

  BvhNode[T: SomeFloat] = object
    bounds: Aabb[T]
    parentOrNext: int32
    left: int32
    right: int32
    height: int32 # -1 = free, 0 = leaf, >0 = internal
    userId: int32

  DynamicBvh*[T: SomeFloat] = object
    nodes: seq[BvhNode[T]]
    root: int32
    freeList: int32
    nodeCount: int32
    leafCount*: int32
    fatMargin*: T
    displacementMultiplier*: T

const
  NullProxy* = ProxyId(NullNode)

func `==`*(a, b: ProxyId): bool {.borrow.}
func `<`*(a, b: ProxyId): bool {.borrow.}
func `$`*(a: ProxyId): string {.inline.} = $int32(a)

func `==`*(x, y: BodyPair): bool {.inline.} =
  x.a == y.a and x.b == y.b

func `<`*(x, y: BodyPair): bool {.inline.} =
  if x.a != y.a: x.a < y.a else: x.b < y.b

func isLeaf[T](n: BvhNode[T]): bool {.inline.} =
  n.left == NullNode

proc growPool[T: SomeFloat](tree: var DynamicBvh[T]; newCap: int) =
  let oldCap = tree.nodes.len
  tree.nodes.setLen(newCap)
  for i in oldCap ..< newCap:
    tree.nodes[i].parentOrNext = if i + 1 < newCap: int32(i + 1) else: NullNode
    tree.nodes[i].left = NullNode
    tree.nodes[i].right = NullNode
    tree.nodes[i].height = -1'i32
    tree.nodes[i].userId = -1'i32
  tree.freeList = int32(oldCap)

proc initDynamicBvh*[T: SomeFloat](
  initialCapacity = 64;
  fatMargin: T = T(0.1);
  displacementMultiplier: T = T(2);
): DynamicBvh[T] =
  let cap = max(16, initialCapacity)
  result = DynamicBvh[T](
    root: NullNode,
    freeList: NullNode,
    nodeCount: 0,
    leafCount: 0,
    fatMargin: fatMargin,
    displacementMultiplier: displacementMultiplier,
  )
  result.growPool(cap)

proc allocNode[T: SomeFloat](tree: var DynamicBvh[T]): int32 =
  if tree.freeList == NullNode:
    tree.growPool(max(16, tree.nodes.len * 2))
  let idx = tree.freeList
  tree.freeList = tree.nodes[idx].parentOrNext
  tree.nodes[idx].parentOrNext = NullNode
  tree.nodes[idx].left = NullNode
  tree.nodes[idx].right = NullNode
  tree.nodes[idx].height = 0
  tree.nodes[idx].userId = -1'i32
  inc tree.nodeCount
  idx

proc freeNode[T: SomeFloat](tree: var DynamicBvh[T]; idx: int32) =
  tree.nodes[idx].parentOrNext = tree.freeList
  tree.nodes[idx].left = NullNode
  tree.nodes[idx].right = NullNode
  tree.nodes[idx].height = -1'i32
  tree.nodes[idx].userId = -1'i32
  tree.freeList = idx
  dec tree.nodeCount

proc rotateNode[T: SomeFloat](tree: var DynamicBvh[T]; nA: int32) =
  ## Local SAH rotation: tests the 4 grandchild-swap configurations around
  ## internal node `nA` and applies the one that strictly minimizes child SAH.
  if nA == NullNode or tree.nodes[nA].height < 2:
    return
  let nB = tree.nodes[nA].left
  let nC = tree.nodes[nA].right
  if nB == NullNode or nC == NullNode:
    return

  let areaB = surfaceArea(tree.nodes[nB].bounds)
  let areaC = surfaceArea(tree.nodes[nC].bounds)
  var bestCost = T(0)
  var bestRot = 0 # 1: C<->D, 2: C<->E, 3: B<->F, 4: B<->G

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
    # Swap C and D (D becomes A.right, C becomes B.left)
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
    # Swap C and E (E becomes A.right, C becomes B.right)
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
    # Swap B and F (F becomes A.left, B becomes C.left)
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
    # Swap B and G (G becomes A.left, B becomes C.right)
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

proc refitUpwards[T: SomeFloat](tree: var DynamicBvh[T]; startIdx: int32; doRotate: bool = true) =
  var idx = startIdx
  while idx != NullNode:
    let l = tree.nodes[idx].left
    let r = tree.nodes[idx].right
    tree.nodes[idx].bounds = merge(tree.nodes[l].bounds, tree.nodes[r].bounds)
    tree.nodes[idx].height = 1'i32 + max(tree.nodes[l].height, tree.nodes[r].height)
    if doRotate:
      tree.rotateNode(idx)
    idx = tree.nodes[idx].parentOrNext

proc insertLeaf[T: SomeFloat](tree: var DynamicBvh[T]; leafIdx: int32; doRotate: bool = true) =
  if tree.root == NullNode:
    tree.root = leafIdx
    tree.nodes[leafIdx].parentOrNext = NullNode
    return

  let leafBounds = tree.nodes[leafIdx].bounds
  let areaD = surfaceArea(leafBounds)

  # Box2D v3 (Catto 2025) single-descent greedy SAH with optimistic lower-bound clamping.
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
      if tree.nodes[c1].isLeaf:
        dc1 + nextInherited
      else:
        nextInherited + dc1 + min(T(0), areaD - surfaceArea(tree.nodes[c1].bounds))

    let cost2 =
      if tree.nodes[c2].isLeaf:
        dc2 + nextInherited
      else:
        nextInherited + dc2 + min(T(0), areaD - surfaceArea(tree.nodes[c2].bounds))

    if costS < cost1 and costS < cost2:
      break

    if cost1 <= cost2:
      cur = c1
    else:
      cur = c2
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

proc removeLeaf[T: SomeFloat](tree: var DynamicBvh[T]; leafIdx: int32; doRotate: bool = true) =
  if leafIdx == tree.root:
    tree.root = NullNode
    return

  let parent = tree.nodes[leafIdx].parentOrNext
  let grandParent = tree.nodes[parent].parentOrNext
  let sibling =
    if tree.nodes[parent].left == leafIdx:
      tree.nodes[parent].right
    else:
      tree.nodes[parent].left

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

proc insert*[T: SomeFloat](
  tree: var DynamicBvh[T];
  userId: int32;
  bounds: Aabb[T];
  doRotate: bool = true;
): ProxyId =
  ## Inserts a new leaf with fat AABB expanded by `tree.fatMargin`.
  let leafIdx = tree.allocNode()
  tree.nodes[leafIdx].bounds = expand(bounds, tree.fatMargin)
  tree.nodes[leafIdx].userId = userId
  tree.nodes[leafIdx].height = 0
  tree.insertLeaf(leafIdx, doRotate)
  inc tree.leafCount
  ProxyId(leafIdx)

proc remove*[T: SomeFloat](tree: var DynamicBvh[T]; proxy: ProxyId; doRotate: bool = true) =
  let leafIdx = int32(proxy)
  if leafIdx < 0 or leafIdx >= int32(tree.nodes.len) or tree.nodes[leafIdx].height < 0:
    return
  tree.removeLeaf(leafIdx, doRotate)
  tree.freeNode(leafIdx)
  dec tree.leafCount

proc update*[T: SomeFloat](
  tree: var DynamicBvh[T];
  proxy: ProxyId;
  bounds: Aabb[T];
  displacement: Vec3[T] = zeroVec3[T]();
  doRotate: bool = true;
): bool =
  ## Updates `proxy` to cover `bounds`. Returns `false` if the existing fat AABB
  ## already contains `bounds` (no tree modification). Otherwise re-inserts with
  ## fat margin + asymmetric displacement lookahead and returns `true`.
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

func fatBounds*[T: SomeFloat](tree: DynamicBvh[T]; proxy: ProxyId): Aabb[T] {.inline.} =
  tree.nodes[int32(proxy)].bounds

func totalInternalSurfaceArea*[T: SomeFloat](tree: DynamicBvh[T]): T =
  ## Sum of surface areas of all active internal nodes (SAH quality metric).
  result = T(0)
  for i in 0 ..< tree.nodes.len:
    if tree.nodes[i].height > 0:
      result += surfaceArea(tree.nodes[i].bounds)

proc queryAabb*[T: SomeFloat](
  tree: DynamicBvh[T];
  bounds: Aabb[T];
  outIds: var seq[int32];
  scratchStack: var seq[int32];
) =
  ## Zero-allocation AABB overlap query reusing `scratchStack`.
  outIds.setLen(0)
  scratchStack.setLen(0)
  if tree.root == NullNode:
    return
  scratchStack.add(tree.root)
  while scratchStack.len > 0:
    let idx = scratchStack.pop()
    if not overlaps(tree.nodes[idx].bounds, bounds):
      continue
    if tree.nodes[idx].isLeaf:
      outIds.add(tree.nodes[idx].userId)
    else:
      scratchStack.add(tree.nodes[idx].right)
      scratchStack.add(tree.nodes[idx].left)

proc queryAabb*[T: SomeFloat](tree: DynamicBvh[T]; bounds: Aabb[T]; outIds: var seq[int32]) =
  ## Appends all active leaf `userId` values whose fat AABB overlaps `bounds`.
  var stack = newSeqOfCap[int32](64)
  queryAabb(tree, bounds, outIds, stack)

iterator queryAabbLeaves*[T: SomeFloat](tree: DynamicBvh[T]; bounds: Aabb[T]): int32 {.inline.} =
  ## Zero-allocation inline iterator yielding every active leaf `userId` whose fat AABB overlaps `bounds`.
  if tree.root != NullNode:
    var stack: array[256, int32]
    var sp = 0
    stack[sp] = tree.root
    inc sp
    while sp > 0:
      dec sp
      let idx = stack[sp]
      if not overlaps(tree.nodes[idx].bounds, bounds):
        continue
      if tree.nodes[idx].isLeaf:
        yield tree.nodes[idx].userId
      else:
        if sp + 2 <= stack.len:
          stack[sp] = tree.nodes[idx].right
          inc sp
          stack[sp] = tree.nodes[idx].left
          inc sp

func bodyPairKey(p: BodyPair): uint64 {.nimcall, gcsafe.} =
  (uint64(uint32(p.a)) shl 32) or uint64(uint32(p.b))

proc sortBodyPairsRadix*(pairs: var seq[BodyPair]; scratch: var seq[BodyPair]) {.gcsafe.} =
  ## Zero-allocation steady-state canonical sort of BodyPair sequences via 8-pass LSD radix sort.
  radixSortByKey(pairs, scratch, bodyPairKey)

func nodePoolLen*[T: SomeFloat](tree: DynamicBvh[T]): int32 {.inline.} =
  ## Returns the current node pool length for partitioning read-only leaf-range queries.
  int32(tree.nodes.len)

proc queryLeafRange*[T: SomeFloat](
  tree: DynamicBvh[T];
  startNode, endNode: int32;
  outPairs: var seq[BodyPair];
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
    let idA = tree.nodes[pA].userId
    scratchStack.setLen(0)
    scratchStack.add(tree.root)
    while scratchStack.len > 0:
      let idx = scratchStack.pop()
      if not overlaps(tree.nodes[idx].bounds, boundsA):
        continue
      if tree.nodes[idx].isLeaf:
        if idx > pA:
          let idB = tree.nodes[idx].userId
          if idA < idB:
            outPairs.add(BodyPair(a: idA, b: idB))
          else:
            outPairs.add(BodyPair(a: idB, b: idA))
      else:
        scratchStack.add(tree.nodes[idx].right)
        scratchStack.add(tree.nodes[idx].left)

proc queryPairs*[T: SomeFloat](
  tree: DynamicBvh[T];
  outPairs: var seq[BodyPair];
  scratchStack: var seq[int32];
  scratchPairs: var seq[BodyPair];
) {.gcsafe.} =
  ## Zero-allocation steady-state pair extraction in canonical sorted a < b order
  ## using 8-pass byte LSD radix sort.
  tree.queryLeafRange(0'i32, tree.nodePoolLen(), outPairs, scratchStack)
  sortBodyPairsRadix(outPairs, scratchPairs)

proc queryPairs*[T: SomeFloat](
  tree: DynamicBvh[T];
  outPairs: var seq[BodyPair];
  scratchStack: var seq[int32];
) {.gcsafe.} =
  ## Extracts all overlapping leaf pairs in canonical sorted a < b order using LSD radix sort.
  var scratchPairs: seq[BodyPair]
  tree.queryPairs(outPairs, scratchStack, scratchPairs)

proc queryPairs*[T: SomeFloat](tree: DynamicBvh[T]; outPairs: var seq[BodyPair]) =
  ## Extracts all overlapping leaf pairs in canonical a < b form, sorted
  ## lexicographically for strict determinism.
  var stack = newSeqOfCap[int32](64)
  tree.queryPairs(outPairs, stack)

func rootNode*[T: SomeFloat](tree: DynamicBvh[T]): int32 {.inline.} =
  tree.root

func nodeBounds*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): Aabb[T] {.inline.} =
  tree.nodes[idx].bounds

func nodeLeft*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): int32 {.inline.} =
  tree.nodes[idx].left

func nodeRight*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): int32 {.inline.} =
  tree.nodes[idx].right

func nodeUserId*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): int32 {.inline.} =
  tree.nodes[idx].userId

func nodeIsLeaf*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): bool {.inline.} =
  tree.nodes[idx].left == NullNode
