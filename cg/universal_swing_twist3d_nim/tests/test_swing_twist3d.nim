import std/[unittest, math]
import swing_twist3d_lib

func quatFromAxisAngle[T: SomeFloat](ax, ay, az, angle: T): StQuat[T] =
  let l = sqrt(ax * ax + ay * ay + az * az)
  if l <= T(1e-12):
    return stIdentityQuat[T]()
  let half = angle * T(0.5)
  let s = sin(half) / l
  stQuat[T](ax * s, ay * s, az * s, cos(half))

func quatDiff[T: SomeFloat](a, b: StQuat[T]): T =
  let dPos = sqrt(
    (a.x - b.x) * (a.x - b.x) +
    (a.y - b.y) * (a.y - b.y) +
    (a.z - b.z) * (a.z - b.z) +
    (a.w - b.w) * (a.w - b.w)
  )
  let dNeg = sqrt(
    (a.x + b.x) * (a.x + b.x) +
    (a.y + b.y) * (a.y + b.y) +
    (a.z + b.z) * (a.z + b.z) +
    (a.w + b.w) * (a.w + b.w)
  )
  min(dPos, dNeg)

proc runSuite[T: SomeFloat](reconTol, fdTol: T) =
  # 1. Deterministic LCG random quaternions: decomposition & reconstruction
  var seed = 0x12345678'u64
  proc nextRand(): T =
    seed = seed * 6364136223846793005'u64 + 1442695040888963407'u64
    let u = float64((seed shr 11) and 0x1FFFFFFFFFFFFF'u64) / float64(1'u64 shl 53)
    T(u * 2.0 - 1.0)

  var maxRecon = T(0)
  for i in 0 ..< 2000:
    let q = stNormalize(stQuat[T](nextRand(), nextRand(), nextRand(), nextRand()))
    let d = swingTwistDecompose(q)
    let rec = stMul(d.swing, d.twist)
    let err = quatDiff(q, rec)
    if err > maxRecon:
      maxRecon = err
    check abs(d.swing.x) <= reconTol
    check abs(d.twist.y) <= reconTol
    check abs(d.twist.z) <= reconTol
    check d.swing.w >= T(0)
  check maxRecon < reconTol

  # 2. Exact 180-degree swing singularity guard
  let q180 = stQuat[T](T(0), T(0.6), T(0.8), T(0))
  let d180 = swingTwistDecompose(q180)
  check d180.nearSingularity
  check quatDiff(q180, stMul(d180.swing, d180.twist)) < reconTol
  let twJac180 = twistLimitJacobian(d180.swing)
  check twJac180.nearSingularity
  check not twJac180.active
  check not classify(twJac180.scale).in({fcNan, fcInf, fcNegInf})

  # 3. rotVec accuracy across small and large angles
  let qSmall = quatFromAxisAngle[T](T(1), T(2), T(-3), T(1e-5))
  let rvSmall = rotVec(qSmall)
  let qLarge = quatFromAxisAngle[T](T(0), T(1), T(0), T(2.5))
  let rvLarge = rotVec(qLarge)
  check abs(stLen(rvSmall) - T(1e-5)) < T(1e-6)
  check abs(stLen(rvLarge) - T(2.5)) < reconTol * T(10)

  # 4. Central finite-difference Jacobian verification at 50 deg swing, 80x20 deg ellipse
  let qSw = quatFromAxisAngle[T](T(0), T(0.6), T(0.8), T(50.0 * PI / 180.0))
  let qTw = quatFromAxisAngle[T](T(1), T(0), T(0), T(25.0 * PI / 180.0))
  let q0 = stMul(qSw, qTw)
  let d0 = swingTwistDecompose(q0)
  let limY = T(80.0 * PI / 180.0)
  let limZ = T(20.0 * PI / 180.0)
  let twJ = twistLimitJacobian(d0.swing)
  let swJ = swingEllipseLimit(d0.swing, limY, limZ)
  check swJ.active
  check twJ.active

  let h = when T is float32: T(1e-3) else: T(1e-6)
  var fdTw: array[3, T]
  var fdSw: array[3, T]
  for axisIdx in 0 ..< 3:
    var w = [T(0), T(0), T(0)]
    w[axisIdx] = T(1)
    let dqP = quatFromAxisAngle[T](w[0], w[1], w[2], h)
    let dqM = quatFromAxisAngle[T](w[0], w[1], w[2], -h)
    let dp = swingTwistDecompose(stMul(dqP, q0))
    let dm = swingTwistDecompose(stMul(dqM, q0))
    let (_, tauP) = swingTwistAngles(dp.swing, dp.twist)
    let (_, tauM) = swingTwistAngles(dm.swing, dm.twist)
    fdTw[axisIdx] = (tauP - tauM) / (T(2) * h)
    let cP = swingEllipseLimit(dp.swing, limY, limZ).violation
    let cM = swingEllipseLimit(dm.swing, limY, limZ).violation
    fdSw[axisIdx] = (cP - cM) / (T(2) * h)

  let twErr = sqrt(
    pow(twJ.axisLocal.x * twJ.scale - fdTw[0], T(2)) +
    pow(twJ.axisLocal.y * twJ.scale - fdTw[1], T(2)) +
    pow(twJ.axisLocal.z * twJ.scale - fdTw[2], T(2))
  )
  let swErr = sqrt(
    pow(swJ.axisLocal.x * swJ.scale - fdSw[0], T(2)) +
    pow(swJ.axisLocal.y * swJ.scale - fdSw[1], T(2)) +
    pow(swJ.axisLocal.z * swJ.scale - fdSw[2], T(2))
  )
  check twErr < fdTol
  check swErr < fdTol

suite "universal-swing-twist3d-nim":
  test "float32 decomposition, singularity, and analytical Jacobians":
    runSuite[float32](1e-5'f32, 1e-3'f32)

  test "float64 decomposition, singularity, and analytical Jacobians":
    runSuite[float64](1e-13'f64, 1e-7'f64)
