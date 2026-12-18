## Duff (2017) Branchless Orthonormal Basis, Tangent Impulse Re-Projection,
## and Double-Buffered Sorted-Merge Contact Cache parameterized over `T: SomeFloat`.
##
## References:
## - Duff, T. et al. (2017). "Building an Orthonormal Basis, Revisited." JCGT 6(1).

import ../math/vec3
import ../collision/manifold

type
  PairKey* = uint64

  CachedContact*[T: SomeFloat] = object
    key*: PairKey
    normal*: Vec3[T]
    manifold*: ContactManifold[T]

  ContactCache*[T: SomeFloat] = object
    prev*: seq[CachedContact[T]]
    curr*: seq[CachedContact[T]]
    cursor: int

func makePairKey*(a, b: int32; clusterId: uint8 = 0'u8): PairKey {.inline.} =
  ## Packs (lo: 28 bits, hi: 28 bits, clusterId: 8 bits) preserving strict
  ## ascending lexicographic order across sorted pairs and cluster indices.
  let lo = uint64(uint32(min(a, b)) and 0x0FFF_FFFF'u32)
  let hi = uint64(uint32(max(a, b)) and 0x0FFF_FFFF'u32)
  (lo shl 36) or (hi shl 8) or uint64(clusterId)

func duffOnb*[T: SomeFloat](n: Vec3[T]): tuple[t1, t2: Vec3[T]] {.inline.} =
  ## Duff et al. (2017) branchless orthonormal basis for a unit normal `n`.
  ## Guaranteed singularity-free for all unit vectors including `(0, 0, -1)`.
  let s = if n.z < T(0): T(-1) else: T(1)
  let a = T(-1) / (s + n.z)
  let b = n.x * n.y * a
  let t1 = vec3(T(1) + s * n.x * n.x * a, s * b, -s * n.x)
  let t2 = vec3(b, s + n.y * n.y * a, -n.y)
  (t1, t2)

func reprojectTangentImpulse*[T: SomeFloat](
  oldNormal, newNormal: Vec3[T];
  j1Old, j2Old: T;
): tuple[j1, j2: T] {.inline.} =
  ## Re-projects stored tangent impulses from `duffOnb(oldNormal)` onto
  ## `duffOnb(newNormal)` so warm-starting survives normal rotation cleanly.
  let (t1Old, t2Old) = duffOnb(oldNormal)
  let (t1New, t2New) = duffOnb(newNormal)
  let jWorld = t1Old * j1Old + t2Old * j2Old
  (dot(jWorld, t1New), dot(jWorld, t2New))

proc initContactCache*[T: SomeFloat](initialCap = 64): ContactCache[T] =
  ContactCache[T](
    prev: newSeqOfCap[CachedContact[T]](initialCap),
    curr: newSeqOfCap[CachedContact[T]](initialCap),
    cursor: 0,
  )

proc beginFrame*[T: SomeFloat](c: var ContactCache[T]) {.inline.} =
  ## Prepares the sorted-merge cursor for a new frame's sorted pair stream.
  c.curr.setLen(0)
  c.cursor = 0

func lookupPrevIndex*[T: SomeFloat](c: ContactCache[T]; key: PairKey): int {.inline, gcsafe.} =
  ## Read-only binary search in `c.prev` (sorted ascending by `key`).
  ## Returns the matching index or -1 if absent. Safe for concurrent workers.
  var lo = 0
  var hi = c.prev.len - 1
  while lo <= hi:
    let mid = (lo + hi) shr 1
    let mk = c.prev[mid].key
    if mk < key:
      lo = mid + 1
    elif mk > key:
      hi = mid - 1
    else:
      return mid
  -1

func applyWarmStartFromEntry*[T: SomeFloat](
  prevEntry: CachedContact[T];
  m: var ContactManifold[T];
) {.inline, gcsafe.} =
  ## Transfers matching `featureId` normal & Duff-ONB-reprojected tangent impulses
  ## from `prevEntry` into `m`. Identical FP operations to serial `transferWarmStart`.
  let (t1Old, t2Old) = duffOnb(prevEntry.normal)
  let (t1New, t2New) = duffOnb(m.normal)
  for i in 0 ..< m.count:
    for j in 0 ..< prevEntry.manifold.count:
      if m.points[i].featureId == prevEntry.manifold.points[j].featureId:
        m.points[i].normalImpulse = prevEntry.manifold.points[j].normalImpulse
        let jWorld = t1Old * prevEntry.manifold.points[j].tangentImpulse1 +
                     t2Old * prevEntry.manifold.points[j].tangentImpulse2
        m.points[i].tangentImpulse1 = dot(jWorld, t1New)
        m.points[i].tangentImpulse2 = dot(jWorld, t2New)
        break

proc transferWarmStart*[T: SomeFloat](
  c: var ContactCache[T];
  key: PairKey;
  m: var ContactManifold[T];
): int =
  ## Advances the sorted-merge cursor to `key`, transfers matching `featureId`
  ## normal & re-projected tangent impulses into `m`, appends `m` to `curr`,
  ## and returns its index in `curr`.
  while c.cursor < c.prev.len and c.prev[c.cursor].key < key:
    inc c.cursor

  if c.cursor < c.prev.len and c.prev[c.cursor].key == key:
    applyWarmStartFromEntry(c.prev[c.cursor], m)

  result = c.curr.len
  c.curr.add(CachedContact[T](key: key, normal: m.normal, manifold: m))

proc endFrame*[T: SomeFloat](c: var ContactCache[T]) {.inline.} =
  ## Swaps `curr` into `prev` in O(1) without reallocating buffers.
  swap(c.prev, c.curr)
  c.curr.setLen(0)
  c.cursor = 0
