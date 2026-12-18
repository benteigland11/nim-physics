import std/math
import swing_twist3d_lib

let halfSw = 0.5 * (50.0 * PI / 180.0)
let qSw = stQuat[float64](0.0, 0.6 * sin(halfSw), 0.8 * sin(halfSw), cos(halfSw))
let halfTw = 0.5 * (20.0 * PI / 180.0)
let qTw = stQuat[float64](sin(halfTw), 0.0, 0.0, cos(halfTw))
let q = stMul(qSw, qTw)

let decomp = swingTwistDecompose(q)
let (swingRad, twistRad) = swingTwistAngles(decomp.swing, decomp.twist)
let swJac = swingEllipseLimit(decomp.swing, 80.0 * PI / 180.0, 20.0 * PI / 180.0)
let twJac = twistLimitJacobian(decomp.swing)

echo "swingDeg=", swingRad * 180.0 / PI, " twistDeg=", twistRad * 180.0 / PI
echo "swingViolation=", swJac.violation, " active=", swJac.active, " scale=", swJac.scale
echo "twistScale=", twJac.scale, " active=", twJac.active
