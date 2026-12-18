import inertia3d_lib

let subI = boxInertia(1.5, vec3(0.5, 0.2, 0.3))
let partA = MassProperties[float64](
  mass: 1.5,
  com: zeroVec3[float64](),
  inertiaAtCom: diagonalInertia(subI.x, subI.y, subI.z),
  principalInertia: subI,
  principalRot: identityQuat[float64](),
)
let capI = capsuleInertia(2.0, 0.6, 0.2)
let partB = MassProperties[float64](
  mass: 2.0,
  com: zeroVec3[float64](),
  inertiaAtCom: diagonalInertia(capI.x, capI.y, capI.z),
  principalInertia: capI,
  principalRot: identityQuat[float64](),
)

let combined = combineMassProperties([
  (partA, transform3d(identityQuat[float64](), vec3(0.4, 0.0, 0.0))),
  (partB, transform3d(quatFromAxisAngle(vec3(0.0, 0.0, 1.0), 0.5), vec3(-0.3, 0.5, 0.1))),
])
echo "Combined mass=", combined.mass, " com=", combined.com, " principalInertia=", combined.principalInertia
