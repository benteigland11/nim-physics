import gjk_epa3d_lib

func sphereSupp(center: Vec3[float64]; r: float64; dir: Vec3[float64]): Vec3[float64] =
  let l = length(dir)
  if l > 0.0: center + dir * (r / l) else: center + vec3(r, 0.0, 0.0)

let sA: SupportFn[float64] = proc (d: Vec3[float64]): Vec3[float64] = sphereSupp(vec3(0.0, 0.0, 0.0), 1.0, d)
let sB: SupportFn[float64] = proc (d: Vec3[float64]): Vec3[float64] = sphereSupp(vec3(1.6, 0.0, 0.0), 1.0, d)
let gjk = gjkClosestPoints(sA, sB, vec3(-1.0, 0.0, 0.0))
if gjk.intersecting:
  let epa = epaPenetration(sA, sB, gjk)
  echo "Penetration depth: ", epa.depth, " normal=(", epa.normal.x, ",", epa.normal.y, ",", epa.normal.z, ")"
