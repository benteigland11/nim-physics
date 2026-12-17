## Numerical invariant test suite for Build Slice 1 (3D math layer).
## Covers M-V1..M-V6, M-M1..M-M5, M-Q1..M-Q13, M-T1..M-T3, M-A1..M-A6,
## M-I1..M-I4, and M-D1 across float32 and float64 with fixed seeds.

import std/[math, random, strformat, unittest]
import nim_physics

const
  NumSamples = 1000
  NumDriftSteps = 10000

proc randRange[T: SomeFloat](rng: var Rand; lo, hi: float64): T =
  T(lo + (hi - lo) * rng.rand(1.0))

proc randVec3[T: SomeFloat](rng: var Rand; bound: float64 = 10.0): Vec3[T] =
  vec3(
    randRange[T](rng, -bound, bound),
    randRange[T](rng, -bound, bound),
    randRange[T](rng, -bound, bound),
  )

proc randGaussish(rng: var Rand): float64 =
  # Sum of 6 uniforms in [-1, 1] -> approximately Gaussian, zero mean
  var s = 0.0
  for _ in 0 ..< 6:
    s += rng.rand(2.0) - 1.0
  s

proc randUnitQuat[T: SomeFloat](rng: var Rand): Quat[T] =
  while true:
    let q = quat(
      T(randGaussish(rng)),
      T(randGaussish(rng)),
      T(randGaussish(rng)),
      T(randGaussish(rng)),
    )
    let n = norm(q)
    if n > T(1e-3):
      return normalize(q)

proc randTransform[T: SomeFloat](rng: var Rand; transBound: float64 = 10.0): Transform[T] =
  transform(randUnitQuat[T](rng), randVec3[T](rng, transBound))

proc reportU[T: SomeFloat](id: string; maxErr: T; u: T; budgetU: float64) =
  let mult = float64(maxErr) / float64(u)
  echo fmt"  [{id} | {$T}] max = {float64(maxErr):.3e} ({mult:.2f}u, budget {budgetU:.1f}u)"

proc reportRawDrift[T: SomeFloat](rawDrift, u: T) =
  echo fmt"  [M-Q12-raw | {$T}] drift after {NumDriftSteps} steps without renorm = {float64(rawDrift):.3e} ({float64(rawDrift)/float64(u):.1f}u)"

template runMathInvariants(T: typedesc) =
  let u = eps[T]()
  let typeName = $T

  # --- Vec3 invariants ---
  test "M-V1: Cross anti-commutativity (" & typeName & ")":
    var rng = initRand(1001)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let a = randVec3[T](rng)
      let b = randVec3[T](rng)
      let scale = max(T(1), length(a) * length(b))
      let err = maxAbsDiff(cross(a, b) + cross(b, a), zeroVec3[T]()) / scale
      if err > maxErr: maxErr = err
    reportU("M-V1", maxErr, u, 2.0)
    check maxErr <= T(2) * u

  test "M-V2: Jacobi identity (" & typeName & ")":
    var rng = initRand(1002)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let a = randVec3[T](rng)
      let b = randVec3[T](rng)
      let c = randVec3[T](rng)
      let scale = max(T(1), length(a) * length(b) * length(c))
      let s = cross(a, cross(b, c)) + cross(b, cross(c, a)) + cross(c, cross(a, b))
      let err = maxAbsDiff(s, zeroVec3[T]()) / scale
      if err > maxErr: maxErr = err
    reportU("M-V2", maxErr, u, 6.0)
    check maxErr <= T(6) * u

  test "M-V3: Scalar triple product cyclic (" & typeName & ")":
    var rng = initRand(1003)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let a = randVec3[T](rng)
      let b = randVec3[T](rng)
      let c = randVec3[T](rng)
      let scale = max(T(1), length(a) * length(b) * length(c))
      let t1 = dot(a, cross(b, c))
      let t2 = dot(b, cross(c, a))
      let t3 = dot(c, cross(a, b))
      let err = max(abs(t1 - t2), max(abs(t2 - t3), abs(t3 - t1))) / scale
      if err > maxErr: maxErr = err
    reportU("M-V3", maxErr, u, 6.0)
    check maxErr <= T(6) * u

  test "M-V4: Lagrange identity (" & typeName & ")":
    var rng = initRand(1004)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let a = randVec3[T](rng)
      let b = randVec3[T](rng)
      let lhs = lengthSq(cross(a, b))
      let rhs = lengthSq(a) * lengthSq(b) - dot(a, b) * dot(a, b)
      let scale = max(T(1), lengthSq(a) * lengthSq(b))
      let err = abs(lhs - rhs) / scale
      if err > maxErr: maxErr = err
    reportU("M-V4", maxErr, u, 8.0)
    check maxErr <= T(8) * u

  test "M-V5: Right-handed basis (" & typeName & ")":
    let ex = vec3(T(1), T(0), T(0))
    let ey = vec3(T(0), T(1), T(0))
    let ez = vec3(T(0), T(0), T(1))
    check cross(ex, ey) == ez
    check cross(ey, ez) == ex
    check cross(ez, ex) == ey

  test "M-V6: Safe normalize at extreme magnitudes (" & typeName & ")":
    let exps = when T is float32:
        @[-20, -10, -5, 0, 5, 10, 20]
      else:
        @[-200, -100, -20, 0, 20, 100, 200]
    var maxErr = T(0)
    for e in exps:
      let s = pow(T(10), T(e))
      let v = vec3(T(3) * s, T(-4) * s, T(12) * s)
      let (n, ok) = tryNormalize(v)
      check ok
      check isFinite(n)
      let err = abs(length(n) - T(1))
      if err > maxErr: maxErr = err
    let (z, zOk) = tryNormalize(zeroVec3[T]())
    check not zOk
    check z == zeroVec3[T]()
    reportU("M-V6", maxErr, u, 2.0)
    check maxErr <= T(2) * u

  # --- Mat3 invariants ---
  test "M-M1 & M-M2: Rotation matrices orthonormal and det = 1 (" & typeName & ")":
    var rng = initRand(2001)
    var maxOrtho = T(0)
    var maxDet = T(0)
    let id3 = identity3[T]()
    for i in 0 ..< NumSamples:
      let angle = randRange[T](rng, -2.0 * PI, 2.0 * PI)
      let r = case i mod 4:
        of 0: rotationX(angle)
        of 1: rotationY(angle)
        of 2: rotationZ(angle)
        else: toMat3(randUnitQuat[T](rng))
      let orthoErr = maxAbsDiff(transpose(r) * r, id3)
      let detErr = abs(determinant(r) - T(1))
      if orthoErr > maxOrtho: maxOrtho = orthoErr
      if detErr > maxDet: maxDet = detErr
    reportU("M-M1", maxOrtho, u, 16.0)
    reportU("M-M2", maxDet, u, 16.0)
    check maxOrtho <= T(16) * u
    check maxDet <= T(16) * u

  test "M-M3: Inverse rotation (" & typeName & ")":
    var rng = initRand(2003)
    var maxErr = T(0)
    let id3 = identity3[T]()
    for i in 0 ..< NumSamples:
      let a = randRange[T](rng, -2.0 * PI, 2.0 * PI)
      let (r, rNeg) = case i mod 3:
        of 0: (rotationX(a), rotationX(-a))
        of 1: (rotationY(a), rotationY(-a))
        else: (rotationZ(a), rotationZ(-a))
      let e1 = maxAbsDiff(r * rNeg, id3)
      let e2 = maxAbsDiff(inverse(r), transpose(r))
      let err = max(e1, e2)
      if err > maxErr: maxErr = err
    reportU("M-M3", maxErr, u, 4.0)
    check maxErr <= T(4) * u

  test "M-M4: Composition and associativity (" & typeName & ")":
    var rng = initRand(2004)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let a = randRange[T](rng, -PI, PI)
      let b = randRange[T](rng, -PI, PI)
      let e1 = maxAbsDiff(rotationZ(a) * rotationZ(b), rotationZ(a + b))
      let mA = toMat3(randUnitQuat[T](rng))
      let mB = toMat3(randUnitQuat[T](rng))
      let v = randVec3[T](rng, 1.0)
      let scale = max(T(1), length(v))
      let e2 = maxAbsDiff((mA * mB) * v, mA * (mB * v)) / scale
      let err = max(e1, e2)
      if err > maxErr: maxErr = err
    reportU("M-M4", maxErr, u, 8.0)
    check maxErr <= T(8) * u

  test "M-M5: Orthonormalize repairs drift (" & typeName & ")":
    var rng = initRand(2005)
    var maxOrtho = T(0)
    var maxDet = T(0)
    let id3 = identity3[T]()
    for _ in 0 ..< NumSamples:
      let r = toMat3(randUnitQuat[T](rng))
      let perturbed = mat3FromColumns(
        r.cols[0] + randVec3[T](rng, 1e-3),
        r.cols[1] + randVec3[T](rng, 1e-3),
        r.cols[2] + randVec3[T](rng, 1e-3),
      )
      let fixed = orthonormalize(perturbed)
      let eO = maxAbsDiff(transpose(fixed) * fixed, id3)
      let eD = abs(determinant(fixed) - T(1))
      if eO > maxOrtho: maxOrtho = eO
      if eD > maxDet: maxDet = eD
    reportU("M-M5-ortho", maxOrtho, u, 6.0)
    reportU("M-M5-det", maxDet, u, 6.0)
    check maxOrtho <= T(6) * u
    check maxDet <= T(6) * u

  # --- Quat invariants ---
  test "M-Q1, M-Q2, M-Q3: Unit norm, product norm, conjugate inverse (" & typeName & ")":
    var rng = initRand(3001)
    var maxQ1 = T(0)
    var maxQ2 = T(0)
    var maxQ3 = T(0)
    let idQ = identityQuat[T]()
    for _ in 0 ..< NumSamples:
      let q1 = randUnitQuat[T](rng)
      let q2 = randUnitQuat[T](rng)
      let e1 = abs(norm(q1) - T(1))
      let e2 = abs(norm(q1 * q2) - T(1))
      let prod = q1 * conj(q1)
      let e3 = max(max(abs(prod.x - idQ.x), abs(prod.y - idQ.y)), max(abs(prod.z - idQ.z), abs(prod.w - idQ.w)))
      if e1 > maxQ1: maxQ1 = e1
      if e2 > maxQ2: maxQ2 = e2
      if e3 > maxQ3: maxQ3 = e3
    reportU("M-Q1", maxQ1, u, 2.0)
    reportU("M-Q2", maxQ2, u, 4.0)
    reportU("M-Q3", maxQ3, u, 4.0)
    check maxQ1 <= T(2) * u
    check maxQ2 <= T(4) * u
    check maxQ3 <= T(4) * u

  test "M-Q4: Rotation preserves length and angles (" & typeName & ")":
    var rng = initRand(3004)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let q = randUnitQuat[T](rng)
      let a = randVec3[T](rng)
      let b = randVec3[T](rng)
      let ra = rotate(q, a)
      let rb = rotate(q, b)
      let eLen = abs(length(ra) - length(a)) / max(T(1), length(a))
      let eDot = abs(dot(ra, rb) - dot(a, b)) / max(T(1), length(a) * length(b))
      let err = max(eLen, eDot)
      if err > maxErr: maxErr = err
    reportU("M-Q4", maxErr, u, 16.0)
    check maxErr <= T(16) * u

  test "M-Q5: toMat3 agrees with rotate (" & typeName & ")":
    var rng = initRand(3005)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let q = randUnitQuat[T](rng)
      let v = randVec3[T](rng)
      let scale = max(T(1), length(v))
      let err = maxAbsDiff(toMat3(q) * v, rotate(q, v)) / scale
      if err > maxErr: maxErr = err
    reportU("M-Q5", maxErr, u, 8.0)
    check maxErr <= T(8) * u

  test "M-Q6: Double cover (" & typeName & ")":
    var rng = initRand(3006)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let q = randUnitQuat[T](rng)
      let v = randVec3[T](rng)
      let scale = max(T(1), length(v))
      let err = maxAbsDiff(rotate(-q, v), rotate(q, v)) / scale
      if err > maxErr: maxErr = err
    reportU("M-Q6", maxErr, u, 2.0)
    check maxErr <= T(2) * u

  test "M-Q7: Hamilton composition order (" & typeName & ")":
    var rng = initRand(3007)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let q1 = randUnitQuat[T](rng)
      let q2 = randUnitQuat[T](rng)
      let v = randVec3[T](rng)
      let scale = max(T(1), length(v))
      let e1 = maxAbsDiff(rotate(q1 * q2, v), rotate(q1, rotate(q2, v))) / scale
      let e2 = maxAbsDiff(toMat3(q1 * q2), toMat3(q1) * toMat3(q2))
      let err = max(e1, e2)
      if err > maxErr: maxErr = err
    reportU("M-Q7", maxErr, u, 16.0)
    check maxErr <= T(16) * u

  test "M-Q8 & M-Q9: Round trips quat->mat3->quat and mat3->quat->mat3 incl. near-180 deg (" & typeName & ")":
    var rng = initRand(3008)
    var maxAngleErr = T(0)
    var maxMatErr = T(0)
    for i in 0 ..< NumSamples:
      let q =
        if i < 200:
          # Near 180 degrees about random axes
          let axis = normalizeSafe(randVec3[T](rng, 1.0))
          let angle = T(PI) + randRange[T](rng, -1e-3, 1e-3)
          quatFromAxisAngle(axis, angle)
        else:
          randUnitQuat[T](rng)
      let m = toMat3(q)
      let q2 = toQuat(m)
      let d = min(T(1), abs(dot(q, q2)))
      # Rotation angle between q and q2: 2 * arccos(|dot|); use stable atan2 form via sin/cos
      # |q - sign*q2| = 2 sin(angle/4) => angle = 4 arcsin(|q - sign*q2|/2)
      let qAligned = if dot(q, q2) < T(0): -q2 else: q2
      let diff = quat(q.x - qAligned.x, q.y - qAligned.y, q.z - qAligned.z, q.w - qAligned.w)
      let angleErr = T(2) * norm(diff) # exact to O(angle^3) and avoids arccos cancellation near 1
      let m2 = toMat3(q2)
      let matErr = maxAbsDiff(m, m2)
      if angleErr > maxAngleErr: maxAngleErr = angleErr
      if matErr > maxMatErr: maxMatErr = matErr
      discard d
    reportU("M-Q8", maxAngleErr, u, 16.0)
    reportU("M-Q9", maxMatErr, u, 16.0)
    check maxAngleErr <= T(16) * u
    check maxMatErr <= T(16) * u

  test "M-Q10: Axis-angle (" & typeName & ")":
    let q = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(PI / 2.0))
    let r = rotate(q, vec3(T(1), T(0), T(0)))
    let err = maxAbsDiff(r, vec3(T(0), T(1), T(0)))
    reportU("M-Q10", err, u, 4.0)
    check err <= T(4) * u

  test "M-Q11: Exponential map consistency & small-angle continuity (" & typeName & ")":
    var rng = initRand(3011)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let axis = normalizeSafe(randVec3[T](rng, 1.0))
      let angle = randRange[T](rng, 0.0, 2.0 * PI)
      let q1 = quatFromAxisAngle(axis, angle)
      let q2 = quatFromRotationVector(axis * angle)
      let err = max(max(abs(q1.x - q2.x), abs(q1.y - q2.y)), max(abs(q1.z - q2.z), abs(q1.w - q2.w)))
      if err > maxErr: maxErr = err
    # Check continuity right across the small-angle threshold
    let thresh = sqrt(sqrt(u))
    let axis = normalizeSafe(vec3(T(1), T(-2), T(3)))
    let qBelow = quatFromRotationVector(axis * (thresh * T(0.9999)))
    let qAbove = quatFromRotationVector(axis * (thresh * T(1.0001)))
    let qExactBelow = quatFromAxisAngle(axis, thresh * T(0.9999))
    let qExactAbove = quatFromAxisAngle(axis, thresh * T(1.0001))
    let eBelow = max(max(abs(qBelow.x - qExactBelow.x), abs(qBelow.y - qExactBelow.y)),
                     max(abs(qBelow.z - qExactBelow.z), abs(qBelow.w - qExactBelow.w)))
    let eAbove = max(max(abs(qAbove.x - qExactAbove.x), abs(qAbove.y - qExactAbove.y)),
                     max(abs(qAbove.z - qExactAbove.z), abs(qAbove.w - qExactAbove.w)))
    let branchErr = max(eBelow, eAbove)
    reportU("M-Q11-general", maxErr, u, 8.0)
    reportU("M-Q11-branch", branchErr, u, 2.0)
    check maxErr <= T(8) * u
    check branchErr <= T(2) * u

  test "M-Q12: Orientation integration drift over 10,000 steps (" & typeName & ")":
    var rng = initRand(3012)
    var qRenorm = identityQuat[T]()
    var qRaw = identityQuat[T]()
    let dt = T(1.0 / 60.0)
    var maxRenormErr = T(0)
    for _ in 0 ..< NumDriftSteps:
      let w = randVec3[T](rng, 5.0)
      qRenorm = integrateWorldOmega(qRenorm, w, dt, renormalize = true)
      qRaw = integrateWorldOmega(qRaw, w, dt, renormalize = false)
      let err = abs(norm(qRenorm) - T(1))
      if err > maxRenormErr: maxRenormErr = err
    let rawDrift = abs(norm(qRaw) - T(1))
    reportU("M-Q12-renorm", maxRenormErr, u, 4.0)
    reportRawDrift(rawDrift, u)
    check maxRenormErr <= T(4) * u

  test "M-Q13: Interpolation endpoints, unit norm, shortest path (" & typeName & ")":
    var rng = initRand(3013)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let a = randUnitQuat[T](rng)
      let b = randUnitQuat[T](rng)
      let t = randRange[T](rng, 0.0, 1.0)
      for res in [nlerp(a, b, t), slerp(a, b, t)]:
        let eN = abs(norm(res) - T(1))
        if eN > maxErr: maxErr = eN
      # Endpoints
      let s0 = slerp(a, b, T(0))
      let s1 = slerp(a, b, T(1))
      let n0 = nlerp(a, b, T(0))
      let n1 = nlerp(a, b, T(1))
      let bAligned = if dot(a, b) < T(0): -b else: b
      for pair in [(s0, a), (s1, bAligned), (n0, a), (n1, bAligned)]:
        let e = max(max(abs(pair[0].x - pair[1].x), abs(pair[0].y - pair[1].y)),
                    max(abs(pair[0].z - pair[1].z), abs(pair[0].w - pair[1].w)))
        if e > maxErr: maxErr = e
      # Shortest path when dot(a, b) < 0: midpoint must stay in same hemisphere as a
      let bNeg = if dot(a, b) > T(0): -b else: b
      check dot(a, slerp(a, bNeg, T(0.5))) >= T(0)
      check dot(a, nlerp(a, bNeg, T(0.5))) >= T(0)
    reportU("M-Q13", maxErr, u, 4.0)
    check maxErr <= T(4) * u

  # --- Transform invariants ---
  test "M-T1: Transform composition associativity (" & typeName & ")":
    var rng = initRand(4001)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let a = randTransform[T](rng)
      let b = randTransform[T](rng)
      let c = randTransform[T](rng)
      let p = randVec3[T](rng)
      let p1 = transformPoint((a * b) * c, p)
      let p2 = transformPoint(a * (b * c), p)
      let scale = max(T(1), length(p) + length(a.translation) + length(b.translation) + length(c.translation))
      let err = maxAbsDiff(p1, p2) / scale
      if err > maxErr: maxErr = err
    reportU("M-T1", maxErr, u, 16.0)
    check maxErr <= T(16) * u

  test "M-T2: Transform inverse (" & typeName & ")":
    var rng = initRand(4002)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let a = randTransform[T](rng)
      let p = randVec3[T](rng)
      let p1 = transformPoint(a * inverse(a), p)
      let p2 = transformPoint(inverse(a) * a, p)
      let scale = max(T(1), length(p) + length(a.translation))
      let err = max(maxAbsDiff(p1, p), maxAbsDiff(p2, p)) / scale
      if err > maxErr: maxErr = err
    reportU("M-T2", maxErr, u, 12.0)
    check maxErr <= T(12) * u

  test "M-T3: Transform identity (" & typeName & ")":
    var rng = initRand(4003)
    var maxErr = T(0)
    let idT = identityTransform[T]()
    for _ in 0 ..< NumSamples:
      let a = randTransform[T](rng)
      let p = randVec3[T](rng)
      let scale = max(T(1), length(p) + length(a.translation))
      let e1 = maxAbsDiff(transformPoint(a * idT, p), transformPoint(a, p)) / scale
      let e2 = maxAbsDiff(transformPoint(idT * a, p), transformPoint(a, p)) / scale
      let err = max(e1, e2)
      if err > maxErr: maxErr = err
    reportU("M-T3", maxErr, u, 8.0)
    check maxErr <= T(8) * u

  # --- AABB invariants ---
  test "M-A1: Tight bound from points (" & typeName & ")":
    var rng = initRand(5001)
    for _ in 0 ..< 200:
      var pts = newSeq[Vec3[T]](16)
      for i in 0 ..< pts.len:
        pts[i] = randVec3[T](rng)
      let box = aabbFromPoints(pts)
      var touchMinX, touchMaxX, touchMinY, touchMaxY, touchMinZ, touchMaxZ = false
      for p in pts:
        check contains(box, p)
        if p.x == box.min.x: touchMinX = true
        if p.x == box.max.x: touchMaxX = true
        if p.y == box.min.y: touchMinY = true
        if p.y == box.max.y: touchMaxY = true
        if p.z == box.min.z: touchMinZ = true
        if p.z == box.max.z: touchMaxZ = true
      check touchMinX and touchMaxX and touchMinY and touchMaxY and touchMinZ and touchMaxZ

  test "M-A2: Merge invariants (" & typeName & ")":
    var rng = initRand(5002)
    for _ in 0 ..< NumSamples:
      let p1 = randVec3[T](rng)
      let p2 = randVec3[T](rng)
      let p3 = randVec3[T](rng)
      let p4 = randVec3[T](rng)
      let a = aabbFromPoints([p1, p2])
      let b = aabbFromPoints([p3, p4])
      let ab = merge(a, b)
      let ba = merge(b, a)
      check ab == ba
      check contains(ab, a)
      check contains(ab, b)
      check ab.min == vec3(min(a.min.x, b.min.x), min(a.min.y, b.min.y), min(a.min.z, b.min.z))
      check ab.max == vec3(max(a.max.x, b.max.x), max(a.max.y, b.max.y), max(a.max.z, b.max.z))

  test "M-A3 & M-A4: Transformed AABB contains rotated corners and is tight (" & typeName & ")":
    var rng = initRand(5003)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let p1 = randVec3[T](rng)
      let p2 = randVec3[T](rng)
      let box = aabbFromPoints([p1, p2])
      let tr = randTransform[T](rng)
      let tBox = transformed(box, tr)
      var corners: array[8, Vec3[T]]
      var idx = 0
      for ix in 0 .. 1:
        for iy in 0 .. 1:
          for iz in 0 .. 1:
            let cx = if ix == 0: box.min.x else: box.max.x
            let cy = if iy == 0: box.min.y else: box.max.y
            let cz = if iz == 0: box.min.z else: box.max.z
            corners[idx] = transformPoint(tr, vec3(cx, cy, cz))
            inc idx
      let brute = aabbFromPoints(corners)
      let scale = max(T(1), max(length(brute.min), length(brute.max)))
      let err = max(maxAbsDiff(tBox.min, brute.min), maxAbsDiff(tBox.max, brute.max)) / scale
      if err > maxErr: maxErr = err
    reportU("M-A3/A4", maxErr, u, 12.0)
    check maxErr <= T(12) * u

  test "M-A5: Overlap symmetry, self-overlap, touching faces (" & typeName & ")":
    var rng = initRand(5005)
    for _ in 0 ..< NumSamples:
      let a = aabbFromPoints([randVec3[T](rng), randVec3[T](rng)])
      let b = aabbFromPoints([randVec3[T](rng), randVec3[T](rng)])
      check overlaps(a, b) == overlaps(b, a)
      check overlaps(a, a)
    let u1 = aabb(vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)))
    let u2 = aabb(vec3(T(1), T(0), T(0)), vec3(T(2), T(1), T(1)))
    let u3 = aabb(vec3(T(2), T(0), T(0)), vec3(T(3), T(1), T(1)))
    check overlaps(u1, u2)
    check not overlaps(u1, u3)

  test "M-A6: Surface area (" & typeName & ")":
    let unit = aabb(vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)))
    check abs(surfaceArea(unit) - T(6)) <= T(4) * u
    var rng = initRand(5006)
    var maxErr = T(0)
    for _ in 0 ..< NumSamples:
      let box = aabbFromPoints([randVec3[T](rng, 5.0), randVec3[T](rng, 5.0)])
      let shift = randVec3[T](rng, 5.0)
      let shifted = aabb(box.min + shift, box.max + shift)
      let scale = max(T(1), surfaceArea(box))
      let err = abs(surfaceArea(box) - surfaceArea(shifted)) / scale
      if err > maxErr: maxErr = err
    reportU("M-A6", maxErr, u, 20.0)
    check maxErr <= T(20) * u

  # --- Inertia invariants ---
  test "M-I1, M-I2, M-I4: Inertia symmetry, similarity invariants, inverse consistency (" & typeName & ")":
    var rng = initRand(6001)
    var maxSym = T(0)
    var maxTr = T(0)
    var maxDet = T(0)
    var maxInv = T(0)
    for _ in 0 ..< NumSamples:
      let mass = randRange[T](rng, 0.5, 50.0)
      let he = vec3(randRange[T](rng, 0.2, 5.0), randRange[T](rng, 0.2, 5.0), randRange[T](rng, 0.2, 5.0))
      let diag = boxInertia(mass, he)
      let iBody = diagonalInertia(diag.x, diag.y, diag.z)
      let iBodyInv = diagonalInertia(T(1) / diag.x, T(1) / diag.y, T(1) / diag.z)
      let r = toMat3(randUnitQuat[T](rng))
      let iW = inertiaWorld(iBody, r)
      let iWInv = inertiaWorldInv(iBodyInv, r)
      let scale = max(T(1), frobeniusNorm(iBody))
      let eSym = maxAbsDiff(iW, transpose(iW)) / scale
      let eTr = abs(trace(iW) - trace(iBody)) / trace(iBody)
      let eDet = abs(determinant(iW) - determinant(iBody)) / determinant(iBody)
      let invFromW = inverse(iW)
      let eInv = maxAbsDiff(iWInv, invFromW) / max(T(1), frobeniusNorm(iWInv))
      if eSym > maxSym: maxSym = eSym
      if eTr > maxTr: maxTr = eTr
      if eDet > maxDet: maxDet = eDet
      if eInv > maxInv: maxInv = eInv
    reportU("M-I1", maxSym, u, 4.0)
    reportU("M-I2-tr", maxTr, u, 16.0)
    reportU("M-I2-det", maxDet, u, 32.0)
    reportU("M-I4", maxInv, u, 16.0)
    check maxSym <= T(4) * u
    check maxTr <= T(16) * u
    check maxDet <= T(32) * u
    check maxInv <= T(16) * u

  test "M-I3: Rotation equivariance (box rotated 90 deg about z swaps Ixx and Iyy) (" & typeName & ")":
    let diag = boxInertia[T](T(6), vec3(T(1), T(2), T(3)))
    let iBody = diagonalInertia(diag.x, diag.y, diag.z)
    let r = rotationZ(T(PI / 2.0))
    let iW = inertiaWorld(iBody, r)
    let expected = diagonalInertia(diag.y, diag.x, diag.z)
    let scale = max(T(1), frobeniusNorm(iBody))
    let err = maxAbsDiff(iW, expected) / scale
    reportU("M-I3", err, u, 2.0)
    check err <= T(2) * u
    # Also verify sphereInertia analytic formula: (2/5) m r^2
    check abs(sphereInertia[T](T(5), T(2)) - T(8)) <= T(4) * u

  test "M-D1: Determinism (bitwise identical across repeated runs with same seed) (" & typeName & ")":
    proc runDeterminismPass(): tuple[q: Quat[T], v: Vec3[T], m: Mat3[T], b: Aabb[T]] =
      var rng = initRand(9999)
      var q = identityQuat[T]()
      var v = vec3(T(1), T(-2), T(3))
      for _ in 0 ..< 250:
        let w = randVec3[T](rng, 3.0)
        q = integrateWorldOmega(q, w, T(0.01))
        v = rotate(q, v)
      let m = inertiaWorld(diagonalInertia[T](T(1), T(2), T(3)), toMat3(q))
      let b = transformed(aabb(vec3(T(-1), T(-2), T(-3)), vec3(T(1), T(2), T(3))),
                          transform(q, v))
      (q, v, m, b)
    let r1 = runDeterminismPass()
    let r2 = runDeterminismPass()
    check r1 == r2

suite "Math layer numerical invariants (float32)":
  runMathInvariants(float32)

suite "Math layer numerical invariants (float64)":
  runMathInvariants(float64)
