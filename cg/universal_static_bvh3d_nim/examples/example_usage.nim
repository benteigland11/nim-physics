import static_bvh3d_lib

let verts = [
  vec3(0.0, 0.0, 0.0), vec3(2.0, 0.0, 0.0),
  vec3(0.0, 0.0, 2.0), vec3(2.0, 0.0, 2.0),
]
let indices = [[0'i32, 2'i32, 3'i32], [0'i32, 3'i32, 1'i32]]
let mesh = buildStaticTriMesh(verts, indices)
let hit = raycastTriMesh(mesh, vec3(0.5, 3.0, 1.5), vec3(0.0, -6.0, 0.0))
echo "Ray hit=", hit.hit, " tri=", hit.triIdx, " frac=", hit.fraction
