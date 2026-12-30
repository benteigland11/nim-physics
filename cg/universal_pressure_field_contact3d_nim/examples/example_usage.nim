## Example: pressure-field contact patches for a soft sphere and a soft block on a rigid floor.
import pressure_field_contact3d_lib

let n = pfv(0.0, 0.0, 1.0)
let ball = sphereVsPlanePatch(1e6, 0.05, pfv(0.0, 0.0, 0.048), n, 0.0)
echo "ball: points=", ball.count, " force=", ball.force, " N (closed form ", sphereHalfspaceForce(1e6, 0.05, 0.002), ")"

let rot = [pfv(1.0, 0.0, 0.0), pfv(0.0, 1.0, 0.0), pfv(0.0, 0.0, 1.0)]
let slab = boxVsPlanePatch(1e6, pfv(0.1, 0.1, 0.1), rot, pfv(0.0, 0.0, 0.09), n, 0.0)
echo "slab: points=", slab.count, " area=", slab.area, " force=", slab.force, " N"

let pair = sphereVsSpherePatch(1e6, 0.05, pfv(0.0, 0.0, 0.0), 1e5, 0.05, pfv(0.098, 0.0, 0.0))
echo "pair: force=", pair.force, " N (oracle ", sphereSphereForceOracle(1e6, 0.05, 1e5, 0.05, 0.098), ")"
