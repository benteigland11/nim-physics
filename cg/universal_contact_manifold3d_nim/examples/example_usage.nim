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
