import std/[algorithm, unittest]
import dynamic_bvh3d_lib

proc runSuite[T: SomeFloat](label: string) =
  suite "DynamicBvh3D (" & label & ")":
    test "insert, queryAabb, update, remove, and zero false negatives":
      var tree = initDynamicBvh3D[T](initialCapacity = 16, fatMargin = T(0.1), displacementMultiplier = T(2))
      var boxes: seq[Aabb3[T]] = @[]
      var proxies: seq[ProxyId] = @[]
      for i in 0 ..< 40:
        let x = T(i mod 10) * T(0.9)
        let y = T(i div 10) * T(0.9)
        let b = aabb3(vec3(x, y, T(0)), vec3(x + T(1.0), y + T(1.0), T(1.0)))
        boxes.add(b)
        proxies.add(tree.insert(int32(i), b))

      check tree.leafCount == 40
      var pairs: seq[OverlapPair] = @[]
      tree.queryPairs(pairs)
      for i in 0 ..< boxes.len:
        for j in (i + 1) ..< boxes.len:
          if overlaps(boxes[i], boxes[j]):
            check pairs.binarySearch(OverlapPair(a: int32(i), b: int32(j))) >= 0

      # Move item 0 slightly inside fat margin (no reinsert) then far away (reinsert)
      let smallMove = aabb3(boxes[0].min + vec3(T(0.02), T(0), T(0)), boxes[0].max + vec3(T(0.02), T(0), T(0)))
      check not tree.update(proxies[0], smallMove, vec3(T(0.02), T(0), T(0)))
      let bigMove = aabb3(vec3(T(50), T(50), T(0)), vec3(T(51), T(51), T(1)))
      check tree.update(proxies[0], bigMove, vec3(T(50), T(50), T(0)))

      var hits: seq[int32] = @[]
      tree.queryAabb(bigMove, hits)
      check 0'i32 in hits

      tree.remove(proxies[0])
      check tree.leafCount == 39
      tree.queryAabb(bigMove, hits)
      check 0'i32 notin hits

    test "SAH rotations reduce or match internal surface area":
      var tRot = initDynamicBvh3D[T](fatMargin = T(0.05))
      var tNoRot = initDynamicBvh3D[T](fatMargin = T(0.05))
      for i in 0 ..< 50:
        let x = T((i * 17) mod 23)
        let y = T((i * 31) mod 19)
        let z = T((i * 13) mod 17)
        let b = aabb3(vec3(x, y, z), vec3(x + T(1), y + T(1), z + T(1)))
        discard tRot.insert(int32(i), b, doRotate = true)
        discard tNoRot.insert(int32(i), b, doRotate = false)
      check tRot.totalInternalSurfaceArea() <= tNoRot.totalInternalSurfaceArea() * T(1.01)


    test "nodePoolLen and queryLeafRange partition matches queryPairs exactly":
      var tree = initDynamicBvh3D[T](fatMargin = T(0.1))
      for i in 0 ..< 60:
        let x = T((i * 7) mod 11) * T(0.6)
        let y = T((i * 13) mod 9) * T(0.6)
        let z = T((i * 17) mod 7) * T(0.6)
        discard tree.insert(int32(i), aabb3(vec3(x, y, z), vec3(x + T(1.1), y + T(1.1), z + T(1.1))))
      var fullPairs: seq[OverlapPair] = @[]
      tree.queryPairs(fullPairs)

      let poolLen = tree.nodePoolLen()
      check poolLen >= int32(tree.leafCount)
      var merged: seq[OverlapPair] = @[]
      var chunkPairs: seq[OverlapPair] = @[]
      var stack: seq[int32] = @[]
      let chunks = 4'i32
      for c in 0'i32 ..< chunks:
        let lo = (c * poolLen) div chunks
        let hi = ((c + 1'i32) * poolLen) div chunks
        tree.queryLeafRange(lo, hi, chunkPairs, stack)
        for p in chunkPairs:
          merged.add(p)
      merged.sort()
      check merged == fullPairs


    test "v1.2.0: node accessors, queryAabbInto/Leaves, queryLeafRangeInto, queryPairsUnsortedInto, queryPairsWithSort":
      type CustomPair = object
        a*, b*: int32
      type CustomAabb = object
        min*, max*: Vec3[T]
      var tree = initDynamicBvh3D[T](fatMargin = T(0.1))
      for i in 0 ..< 40:
        let x = T((i * 7) mod 11) * T(0.6)
        let y = T((i * 13) mod 9) * T(0.6)
        let z = T((i * 17) mod 7) * T(0.6)
        discard tree.insert(int32(i), aabb3(vec3(x, y, z), vec3(x + T(1.1), y + T(1.1), z + T(1.1))))
      let rn = tree.rootNode()
      check rn != NullNode
      check not tree.nodeIsLeaf(rn)
      check tree.nodeLeft(rn) != NullNode
      check tree.nodeRight(rn) != NullNode
      let q = CustomAabb(min: vec3(T(0), T(0), T(0)), max: vec3(T(2.5), T(2.5), T(2.5)))
      var idsA, idsB: seq[int32] = @[]
      var stack: seq[int32] = @[]
      tree.queryAabbInto(q, idsA, stack)
      for id in tree.queryAabbLeaves(q):
        idsB.add(id)
      idsA.sort(); idsB.sort()
      check idsA == idsB
      var refPairs: seq[OverlapPair] = @[]
      tree.queryPairs(refPairs)
      var customPairs: seq[CustomPair] = @[]
      proc sortCustom(xs: var seq[CustomPair]) =
        xs.sort(proc(x, y: CustomPair): int =
          result = cmp(x.a, y.a)
          if result == 0: result = cmp(x.b, y.b))
      tree.queryPairsWithSort(customPairs, stack, sortCustom)
      check customPairs.len == refPairs.len
      for i in 0 ..< refPairs.len:
        check customPairs[i].a == refPairs[i].a and customPairs[i].b == refPairs[i].b
      var rangePairs: seq[CustomPair] = @[]
      var chunk: seq[CustomPair] = @[]
      let poolLen = tree.nodePoolLen()
      for c in 0'i32 ..< 4'i32:
        let lo = (c * poolLen) div 4'i32
        let hi = ((c + 1'i32) * poolLen) div 4'i32
        tree.queryLeafRangeInto(lo, hi, chunk, stack)
        for p in chunk: rangePairs.add(p)
      sortCustom(rangePairs)
      check rangePairs == customPairs
      var unsPairs: seq[CustomPair] = @[]
      tree.queryPairsUnsortedInto(unsPairs, stack)
      sortCustom(unsPairs)
      check unsPairs == customPairs

runSuite[float32]("float32")
runSuite[float64]("float64")

suite "clear and insertFat (v1.3.0)":
  test "clear empties tree, keeps capacity and tuning, allows reinsertion":
    var tree = initDynamicBvh3D[float64](initialCapacity = 32, fatMargin = 0.25, displacementMultiplier = 3.0)
    var refTree = initDynamicBvh3D[float64](initialCapacity = 32, fatMargin = 0.25, displacementMultiplier = 3.0)
    for i in 0 ..< 20:
      let x = float64(i) * 0.7
      discard tree.insert(int32(i), aabb3(vec3(x, 0.0, 0.0), vec3(x + 1.0, 1.0, 1.0)))
    let poolBefore = tree.nodePoolLen()
    check tree.leafCount == 20
    tree.clear()
    check tree.leafCount == 0
    check tree.nodePoolLen() == poolBefore
    check tree.fatMargin == 0.25 and tree.displacementMultiplier == 3.0
    var pairs: seq[OverlapPair] = @[]
    tree.queryPairs(pairs)
    check pairs.len == 0
    var ids: seq[int32] = @[]
    tree.queryAabb(aabb3(vec3(-100.0, -100.0, -100.0), vec3(100.0, 100.0, 100.0)), ids)
    check ids.len == 0
    for i in 0 ..< 20:
      let x = float64(i) * 0.7
      let a = tree.insert(int32(i), aabb3(vec3(x, 0.0, 0.0), vec3(x + 1.0, 1.0, 1.0)))
      let b = refTree.insert(int32(i), aabb3(vec3(x, 0.0, 0.0), vec3(x + 1.0, 1.0, 1.0)))
      check a == b
    var p1, p2: seq[OverlapPair] = @[]
    tree.queryPairs(p1)
    refTree.queryPairs(p2)
    check p1 == p2
    check tree.leafCount == 20

  test "clear on empty tree and growth after clear":
    var tree = initDynamicBvh3D[float32](initialCapacity = 16)
    tree.clear()
    check tree.leafCount == 0
    for i in 0 ..< 100:
      discard tree.insert(int32(i), aabb3(vec3(float32(i), 0'f32, 0'f32), vec3(float32(i) + 0.5'f32, 1'f32, 1'f32)))
    check tree.leafCount == 100
    tree.clear()
    check tree.leafCount == 0
    for i in 0 ..< 100:
      discard tree.insert(int32(i), aabb3(vec3(float32(i), 0'f32, 0'f32), vec3(float32(i) + 0.5'f32, 1'f32, 1'f32)))
    check tree.leafCount == 100

  test "insertFat stores bounds verbatim":
    var tree = initDynamicBvh3D[float64](fatMargin = 0.5)
    let fat = aabb3(vec3(-1.0, -1.0, -1.0), vec3(2.0, 2.0, 2.0))
    let p = tree.insertFat(7'i32, fat)
    let fb = tree.fatBounds(p)
    check fb.min.x == -1.0 and fb.max.z == 2.0
    let q = tree.insert(8'i32, aabb3(vec3(0.0, 0.0, 0.0), vec3(1.0, 1.0, 1.0)))
    check tree.fatBounds(q).min.x == -0.5
    var ids: seq[int32] = @[]
    tree.queryAabb(aabb3(vec3(1.9, 1.9, 1.9), vec3(1.95, 1.95, 1.95)), ids)
    check 7'i32 in ids
    check tree.leafCount == 2
