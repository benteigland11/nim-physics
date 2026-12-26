import dynamic_bvh3d_lib

var tree = initDynamicBvh3D[float64](fatMargin = 0.1, displacementMultiplier = 2.0)
let p0 = tree.insert(0'i32, aabb3(vec3(0.0, 0.0, 0.0), vec3(1.0, 1.0, 1.0)))
let p1 = tree.insert(1'i32, aabb3(vec3(0.8, 0.0, 0.0), vec3(1.8, 1.0, 1.0)))
let p2 = tree.insert(2'i32, aabb3(vec3(5.0, 0.0, 0.0), vec3(6.0, 1.0, 1.0)))

var pairs: seq[OverlapPair] = @[]
tree.queryPairs(pairs)
echo "Initial overlap pairs: ", pairs.len, " (", pairs[0].a, ", ", pairs[0].b, ")"

discard tree.update(p2, aabb3(vec3(1.2, 0.0, 0.0), vec3(2.2, 1.0, 1.0)), vec3(-3.8, 0.0, 0.0))
tree.queryPairs(pairs)
echo "Updated overlap pairs: ", pairs.len
tree.remove(p0)
tree.remove(p1)
echo "Remaining leaves: ", tree.leafCount

var rangePairs: seq[OverlapPair] = @[]
var stack: seq[int32] = @[]
tree.queryLeafRange(0'i32, tree.nodePoolLen(), rangePairs, stack)
echo "Node pool len: ", tree.nodePoolLen(), " range pairs: ", rangePairs.len

# v1.3.0: clear and insertFat
let pf = tree.insertFat(9'i32, aabb3(vec3(10.0, 0.0, 0.0), vec3(12.0, 1.0, 1.0)))
echo "insertFat bounds max x: ", tree.fatBounds(pf).max.x
tree.clear()
echo "Leaves after clear: ", tree.leafCount
discard tree.insert(0'i32, aabb3(vec3(0.0, 0.0, 0.0), vec3(1.0, 1.0, 1.0)))
echo "Leaves after reinsert: ", tree.leafCount
