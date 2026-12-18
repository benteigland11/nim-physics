import std/math
import rotational_ccd3d_lib

let rod = boxShape(vec3(1.0'f64, 0.04'f64, 0.04'f64))
let wall = boxShape(vec3(0.05'f64, 2.0'f64, 2.0'f64))

let mRod = RigidMotion[float64](
  pos0: vec3(0.0, 0.0, 0.0),
  rot0: identityQuat[float64](),
  disp: vec3(0.5, 0.0, 0.0),
  dTheta: vec3(0.0, 0.0, PI * 0.5),
  localXf: identityTransform[float64](),
)
let mWall = RigidMotion[float64](
  pos0: vec3(1.2, 0.0, 0.0),
  rot0: identityQuat[float64](),
  disp: zeroVec3[float64](),
  dTheta: zeroVec3[float64](),
  localXf: identityTransform[float64](),
)

let swept = sweptRotationalAabb(rod, mRod)
let res = toiQApca(rod, mRod, wall, mWall)
echo "Swept AABB min=", swept.min, " max=", swept.max
echo "TOI status=", res.status, " toi=", res.toi, " iters=", res.iterations
