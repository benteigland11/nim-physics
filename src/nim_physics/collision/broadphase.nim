## Dynamic AABB Tree (BVH) broadphase parameterized over `T: SomeFloat`.
##
## Delegates Catto (2025) greedy SAH insertion, upward refit rotations, fat
## AABB lookahead, iterative AABB queries, and parallel leaf-range overlap
## extraction to Cartograph widget `universal-dynamic-bvh3d-nim` v1.2.0 via
## layout-guarded in-place pointer-cast views (zero seq duplication).

import ../math/[vec3, aabb]
from cg/universal_radix_sort64_nim/src/radix_sort64_lib as cgRadix import nil
from cg/universal_dynamic_bvh3d_nim/src/dynamic_bvh3d_lib as cgDbvh import nil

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

static:
  doAssert sizeof(DynamicBvh[float32]) == sizeof(cgDbvh.DynamicBvh3D[float32])
  doAssert sizeof(DynamicBvh[float64]) == sizeof(cgDbvh.DynamicBvh3D[float64])
  doAssert offsetOf(DynamicBvh[float32], leafCount) == offsetOf(cgDbvh.DynamicBvh3D[float32], leafCount)
  doAssert offsetOf(DynamicBvh[float64], leafCount) == offsetOf(cgDbvh.DynamicBvh3D[float64], leafCount)
  doAssert sizeof(BodyPair) == sizeof(cgDbvh.OverlapPair)

func `==`*(a, b: ProxyId): bool {.borrow.}
func `<`*(a, b: ProxyId): bool {.borrow.}
func `$`*(a: ProxyId): string {.inline.} = $int32(a)

func `==`*(x, y: BodyPair): bool {.inline.} =
  x.a == y.a and x.b == y.b

func `<`*(x, y: BodyPair): bool {.inline.} =
  if x.a != y.a: x.a < y.a else: x.b < y.b

template toCgTree[T: SomeFloat](tree: DynamicBvh[T]): cgDbvh.DynamicBvh3D[T] =
  cast[ptr cgDbvh.DynamicBvh3D[T]](unsafeAddr tree)[]

template toCgTreeMut[T: SomeFloat](tree: var DynamicBvh[T]): var cgDbvh.DynamicBvh3D[T] =
  cast[ptr cgDbvh.DynamicBvh3D[T]](addr tree)[]

func toCgV[T: SomeFloat](v: Vec3[T]): cgDbvh.Vec3[T] {.inline.} =
  cgDbvh.Vec3[T](x: v.x, y: v.y, z: v.z)

func toCgA[T: SomeFloat](a: Aabb[T]): cgDbvh.Aabb3[T] {.inline.} =
  cgDbvh.Aabb3[T](min: toCgV(a.min), max: toCgV(a.max))

func fromCgA[T: SomeFloat](a: cgDbvh.Aabb3[T]): Aabb[T] {.inline.} =
  aabb(vec3(a.min.x, a.min.y, a.min.z), vec3(a.max.x, a.max.y, a.max.z))

proc initDynamicBvh*[T: SomeFloat](
  initialCapacity = 64;
  fatMargin: T = T(0.1);
  displacementMultiplier: T = T(2);
): DynamicBvh[T] =
  cast[DynamicBvh[T]](cgDbvh.initDynamicBvh3D[T](initialCapacity, fatMargin, displacementMultiplier))

proc insert*[T: SomeFloat](
  tree: var DynamicBvh[T];
  userId: int32;
  bounds: Aabb[T];
  doRotate: bool = true;
): ProxyId =
  ProxyId(int32(cgDbvh.insert(toCgTreeMut(tree), userId, toCgA(bounds), doRotate)))

proc clear*[T: SomeFloat](tree: var DynamicBvh[T]) {.inline.} =
  ## Removes all proxies, keeping capacity, fatMargin and displacementMultiplier.
  cgDbvh.clear(toCgTreeMut(tree))

proc insertFat*[T: SomeFloat](
  tree: var DynamicBvh[T];
  userId: int32;
  fatBounds: Aabb[T];
  doRotate: bool = true;
): ProxyId =
  ## Inserts a proxy storing `fatBounds` verbatim (no fatMargin expansion).
  ProxyId(int32(cgDbvh.insertFat(toCgTreeMut(tree), userId, toCgA(fatBounds), doRotate)))

proc remove*[T: SomeFloat](tree: var DynamicBvh[T]; proxy: ProxyId; doRotate: bool = true) =
  cgDbvh.remove(toCgTreeMut(tree), cgDbvh.ProxyId(int32(proxy)), doRotate)

proc update*[T: SomeFloat](
  tree: var DynamicBvh[T];
  proxy: ProxyId;
  bounds: Aabb[T];
  displacement: Vec3[T] = zeroVec3[T]();
): bool =
  cgDbvh.update(toCgTreeMut(tree), cgDbvh.ProxyId(int32(proxy)), toCgA(bounds), toCgV(displacement))

func fatBounds*[T: SomeFloat](tree: DynamicBvh[T]; proxy: ProxyId): Aabb[T] {.inline.} =
  fromCgA(cgDbvh.fatBounds(toCgTree(tree), cgDbvh.ProxyId(int32(proxy))))

func totalInternalSurfaceArea*[T: SomeFloat](tree: DynamicBvh[T]): T =
  cgDbvh.totalInternalSurfaceArea(toCgTree(tree))

proc queryAabb*[T: SomeFloat](
  tree: DynamicBvh[T];
  bounds: Aabb[T];
  outIds: var seq[int32];
  scratchStack: var seq[int32];
) {.gcsafe.} =
  cgDbvh.queryAabbInto(toCgTree(tree), bounds, outIds, scratchStack)

proc queryAabb*[T: SomeFloat](tree: DynamicBvh[T]; bounds: Aabb[T]; outIds: var seq[int32]) =
  var stack = newSeqOfCap[int32](64)
  tree.queryAabb(bounds, outIds, stack)

iterator queryAabbLeaves*[T: SomeFloat](tree: DynamicBvh[T]; bounds: Aabb[T]): int32 {.inline.} =
  for id in cgDbvh.queryAabbLeaves(toCgTree(tree), bounds):
    yield id

func bodyPairKey(p: BodyPair): uint64 {.nimcall, gcsafe.} =
  (uint64(uint32(p.a)) shl 32) or uint64(uint32(p.b))

proc sortBodyPairsRadix*(pairs: var seq[BodyPair]; scratch: var seq[BodyPair]) {.gcsafe.} =
  ## Zero-allocation steady-state canonical sort of BodyPair sequences via 8-pass LSD radix sort.
  cgRadix.radixSortByKey(pairs, scratch, bodyPairKey)

func nodePoolLen*[T: SomeFloat](tree: DynamicBvh[T]): int32 {.inline.} =
  ## Returns the current node pool length for partitioning read-only leaf-range queries.
  cgDbvh.nodePoolLen(toCgTree(tree))

proc queryLeafRange*[T: SomeFloat](
  tree: DynamicBvh[T];
  startNode, endNode: int32;
  outPairs: var seq[BodyPair];
  scratchStack: var seq[int32];
) {.gcsafe.} =
  ## Read-only overlap extraction for all active leaves in `startNode ..< endNode`.
  ## Emits each overlapping pair once in canonical a < b order (unsorted).
  ## Safe to call concurrently from multiple threads with disjoint ranges and per-thread scratch.
  cgDbvh.queryLeafRangeInto[T, BodyPair](toCgTree(tree), startNode, endNode, outPairs, scratchStack)

proc queryPairs*[T: SomeFloat](
  tree: DynamicBvh[T];
  outPairs: var seq[BodyPair];
  scratchStack: var seq[int32];
  scratchPairs: var seq[BodyPair];
) {.gcsafe.} =
  ## Zero-allocation steady-state pair extraction in canonical sorted a < b order
  ## using 8-pass byte LSD radix sort.
  cgDbvh.queryPairsUnsortedInto[T, BodyPair](toCgTree(tree), outPairs, scratchStack)
  sortBodyPairsRadix(outPairs, scratchPairs)

proc queryPairs*[T: SomeFloat](
  tree: DynamicBvh[T];
  outPairs: var seq[BodyPair];
  scratchStack: var seq[int32];
) {.gcsafe.} =
  var scratchPairs: seq[BodyPair]
  tree.queryPairs(outPairs, scratchStack, scratchPairs)

proc queryPairs*[T: SomeFloat](tree: DynamicBvh[T]; outPairs: var seq[BodyPair]) =
  var stack = newSeqOfCap[int32](64)
  tree.queryPairs(outPairs, stack)

func rootNode*[T: SomeFloat](tree: DynamicBvh[T]): int32 {.inline.} =
  cgDbvh.rootNode(toCgTree(tree))

func nodeBounds*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): Aabb[T] {.inline.} =
  fromCgA(cgDbvh.nodeBounds(toCgTree(tree), idx))

func nodeLeft*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): int32 {.inline.} =
  cgDbvh.nodeLeft(toCgTree(tree), idx)

func nodeRight*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): int32 {.inline.} =
  cgDbvh.nodeRight(toCgTree(tree), idx)

func nodeUserId*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): int32 {.inline.} =
  cgDbvh.nodeUserId(toCgTree(tree), idx)

func nodeIsLeaf*[T: SomeFloat](tree: DynamicBvh[T]; idx: int32): bool {.inline.} =
  cgDbvh.nodeIsLeaf(toCgTree(tree), idx)
