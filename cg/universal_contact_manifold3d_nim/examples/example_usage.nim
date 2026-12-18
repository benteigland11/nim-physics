import std/math
import contact_manifold3d_lib

let refFace = [
  vec3(-1.0, 0.0, 1.0),
  vec3(1.0, 0.0, 1.0),
  vec3(1.0, 0.0, -1.0),
  vec3(-1.0, 0.0, -1.0),
]
let incFace = [
  vec3(-0.5, -0.05, 1.2),
  vec3(1.2, -0.05, 1.2),
  vec3(1.2, -0.05, -0.5),
  vec3(-0.5, -0.05, -0.5),
]
let m = clipFacesToManifold3D(refFace, incFace, vec3(0.0, 1.0, 0.0), 2'u8, 3'u8)
echo "Clipped contacts: ", m.count, " depth0=", m.points[0].penetration

let s = 1.0 / sqrt(2.0)
let raw = [
  RawClusterContact3D[float64](
    pointRef: vec3(-0.5, 0.5, 0.0), pointInc: vec3(-0.45, 0.45, 0.0),
    normal: vec3(-s, s, 0.0), penetration: 0.05, featureId: 1'u64),
  RawClusterContact3D[float64](
    pointRef: vec3(0.5, 0.5, 0.0), pointInc: vec3(0.45, 0.45, 0.0),
    normal: vec3(s, s, 0.0), penetration: 0.06, featureId: 2'u64),
]
var clusters: array[MaxNormalClusters3D, ContactManifold3D[float64]]
let nClusters = clusterContactsByNormalInto(raw, clusters)
echo "Clustered manifolds: ", nClusters
