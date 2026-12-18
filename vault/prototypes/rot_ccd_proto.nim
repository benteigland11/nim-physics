## Prototype: Rotational Conservative Advancement (Mirtich vs Axial-Projection CA)
## and Exact Cylinder/Sagitta Swept AABB verification in Nim 2.4.4.

import std/[math, monotimes, times, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb]
import ../../src/nim_physics/collision/[shapes, gjk_epa]

type
  RigidMotion*[T: SomeFloat] = object
    pos0*: Vec3[T]       ## World COM position at t = 0
    rot0*: Quat[T]       ## World orientation at t = 0
    disp*: Vec3[T]       ## Linear displacement over t in [0, 1] (v * dt)
    dTheta*: Vec3[T]     ## Rotation vector over t in [0, 1] (omega * dt)
    localXf*: Transform[T] ## Child offset relative to COM (identity for ckConvex)

  ToiStatus* = enum
    tsSeparated
    tsHit
    tsOverlapping
    tsMaxIter

  ToiResult*[T: SomeFloat] = object
    status*: ToiStatus
    toi*: T
    normal*: Vec3[T]     ## Unit normal from A to B at TOI
    pointA*, pointB*: Vec3[T]
    iterations*: int

func evalTransform*[T: SomeFloat](m: RigidMotion[T]; t: T): Transform[T] {.inline.} =
  let p = m.pos0 + m.disp * t
  let dq = quatFromRotationVector(m.dTheta * t)
  let q = normalize(dq * m.rot0)
  transform(q, p) * m.localXf

func computeMaxRadius*[T: SomeFloat](
  s: ConvexShape[T];
  localXf: Transform[T];
): T =
  ## Max distance from body COM (origin) to any point on shape at localXf.
  let c = localXf.translation
  case s.kind
  of skSphere:
    length(c) + s.radius
  of skCapsule:
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfHeight, T(0)))
    max(length(c + ay), length(c - ay)) + s.capsuleRadius
  of skBox:
    let ax = rotate(localXf.rotation, vec3(s.halfExtents.x, T(0), T(0)))
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfExtents.y, T(0)))
    let az = rotate(localXf.rotation, vec3(T(0), T(0), s.halfExtents.z))
    var bestSq = T(0)
    for sx in [-1, 1]:
      for sy in [-1, 1]:
        for sz in [-1, 1]:
          let p = c + ax * T(sx) + ay * T(sy) + az * T(sz)
          bestSq = max(bestSq, lengthSq(p))
    sqrt(bestSq)
  of skConvexHull:
    var bestSq = T(0)
    for v in s.vertices:
      let p = transformPoint(localXf, v)
      bestSq = max(bestSq, lengthSq(p))
    sqrt(bestSq) + s.convexRadius

func computeAxisBounds*[T: SomeFloat](
  s: ConvexShape[T];
  localXf: Transform[T];
  rot0: Quat[T];
  omegaDirWorld: Vec3[T];
): tuple[rAxis: T, zMin: T, zMax: T] =
  ## Exact max perpendicular distance rAxis from rotation axis through body COM,
  ## and exact axial projection range [zMin, zMax] along omegaDirWorld.
  ## Note: u = rot0^-1 * omegaDirWorld is constant in body-local frame!
  let u = rotate(conj(rot0), omegaDirWorld)
  let c = localXf.translation
  case s.kind
  of skSphere:
    let z = dot(c, u)
    let r = length(cross(c, u)) + s.radius
    (r, z - s.radius, z + s.radius)
  of skCapsule:
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfHeight, T(0)))
    let e0 = c + ay
    let e1 = c - ay
    let r = max(length(cross(e0, u)), length(cross(e1, u))) + s.capsuleRadius
    let z0 = dot(e0, u)
    let z1 = dot(e1, u)
    (r, min(z0, z1) - s.capsuleRadius, max(z0, z1) + s.capsuleRadius)
  of skBox:
    let ax = rotate(localXf.rotation, vec3(s.halfExtents.x, T(0), T(0)))
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfExtents.y, T(0)))
    let az = rotate(localXf.rotation, vec3(T(0), T(0), s.halfExtents.z))
    var bestSq = T(0)
    var zMin = T(1e30)
    var zMax = T(-1e30)
    for sx in [-1, 1]:
      for sy in [-1, 1]:
        for sz in [-1, 1]:
          let p = c + ax * T(sx) + ay * T(sy) + az * T(sz)
          bestSq = max(bestSq, lengthSq(cross(p, u)))
          let z = dot(p, u)
          zMin = min(zMin, z)
          zMax = max(zMax, z)
    (sqrt(bestSq), zMin, zMax)
  of skConvexHull:
    var bestSq = T(0)
    var zMin = T(1e30)
    var zMax = T(-1e30)
    for v in s.vertices:
      let p = transformPoint(localXf, v)
      bestSq = max(bestSq, lengthSq(cross(p, u)))
      let z = dot(p, u)
      zMin = min(zMin, z)
      zMax = max(zMax, z)
    (sqrt(bestSq) + s.convexRadius, zMin - s.convexRadius, zMax + s.convexRadius)

func sweptRotationalAabb*[T: SomeFloat](
  s: ConvexShape[T];
  m: RigidMotion[T];
): Aabb[T] =
  ## Conservative tight world-space AABB for combined translation + rotation over t in [0, 1].
  let a0 = computeAabb(s, evalTransform(m, T(0)))
  let theta = length(m.dTheta)
  if theta <= eps[T]():
    return merge(a0, aabb(a0.min + m.disp, a0.max + m.disp))
  let u = m.dTheta / theta
  let (rAxis, zMin, zMax) = computeAxisBounds(s, m.localXf, m.rot0, u)

  # 1. Exact cylinder-swept AABB (valid for ALL theta, even > 2*pi)
  let px = sqrt(max(T(0), T(1) - u.x * u.x))
  let py = sqrt(max(T(0), T(1) - u.y * u.y))
  let pz = sqrt(max(T(0), T(1) - u.z * u.z))
  let cylMin0 = m.pos0 + vec3(
    min(zMin * u.x, zMax * u.x) - rAxis * px,
    min(zMin * u.y, zMax * u.y) - rAxis * py,
    min(zMin * u.z, zMax * u.z) - rAxis * pz,
  )
  let cylMax0 = m.pos0 + vec3(
    max(zMin * u.x, zMax * u.x) + rAxis * px,
    max(zMin * u.y, zMax * u.y) + rAxis * py,
    max(zMin * u.z, zMax * u.z) + rAxis * pz,
  )
  let cylAabb = merge(aabb(cylMin0, cylMax0), aabb(cylMin0 + m.disp, cylMax0 + m.disp))

  if theta > T(PI):
    return cylAabb

  # 2. Sagitta-inflated endpoint AABB (valid for theta <= PI; O(theta^2) tight for small theta!)
  let a1 = computeAabb(s, evalTransform(m, T(1)))
  let endAabb = merge(a0, a1)
  let sag = rAxis * (T(1) - cos(theta * T(0.5)))
  let pad = vec3(sag * px, sag * py, sag * pz)
  let sagAabb = aabb(endAabb.min - pad, endAabb.max + pad)

  # Intersection of two conservative supersets is conservative and strictly tighter!
  aabb(
    vec3(max(cylAabb.min.x, sagAabb.min.x), max(cylAabb.min.y, sagAabb.min.y), max(cylAabb.min.z, sagAabb.min.z)),
    vec3(min(cylAabb.max.x, sagAabb.max.x), min(cylAabb.max.y, sagAabb.max.y), min(cylAabb.max.z, sagAabb.max.z)),
  )

proc toiConservativeAdvancement*[T: SomeFloat](
  sA: ConvexShape[T]; mA: RigidMotion[T];
  sB: ConvexShape[T]; mB: RigidMotion[T];
  tMax: T = T(1);
  targetDist: T = T(1e-4);
  useAxialBound: bool = true;
  useExactSep: bool = true;
  maxIter: int = 128;
): ToiResult[T] =
  let relDisp = mA.disp - mB.disp
  let wLenA = length(mA.dTheta)
  let wLenB = length(mB.dTheta)

  var rBoundA = T(0)
  var rBoundB = T(0)
  if useAxialBound:
    if wLenA > eps[T]():
      rBoundA = computeAxisBounds(sA, mA.localXf, mA.rot0, mA.dTheta / wLenA).rAxis
    if wLenB > eps[T]():
      rBoundB = computeAxisBounds(sB, mB.localXf, mB.rot0, mB.dTheta / wLenB).rAxis
  else:
    if wLenA > eps[T]():
      rBoundA = computeMaxRadius(sA, mA.localXf)
    if wLenB > eps[T]():
      rBoundB = computeMaxRadius(sB, mB.localXf)

  var t = T(0)
  var initDir = mB.pos0 - mA.pos0
  var lastNormal = vec3(T(0), T(1), T(0))

  for iter in 1 .. maxIter:
    let xfA = evalTransform(mA, t)
    let xfB = evalTransform(mB, t)
    # Local-origin shift for precision
    let origin = xfA.translation
    let xfALoc = transform(xfA.rotation, zeroVec3[T]())
    let xfBLoc = transform(xfB.rotation, xfB.translation - origin)

    let gjk = gjkClosestShapes(sA, xfALoc, sB, xfBLoc, initDir = initDir)
    if gjk.intersecting:
      if iter == 1:
        return ToiResult[T](status: tsOverlapping, toi: T(0), normal: lastNormal, iterations: iter)
      return ToiResult[T](
        status: tsHit,
        toi: t,
        normal: lastNormal,
        pointA: gjk.pointA + origin,
        pointB: gjk.pointB + origin,
        iterations: iter,
      )

    let n = gjk.normal # A -> B
    lastNormal = n
    initDir = -n

    var sep = gjk.distance
    if useExactSep:
      let pA_sup = supportWorld(sA, xfALoc, n)
      let pB_sup = supportWorld(sB, xfBLoc, -n)
      let exactSep = dot(pB_sup - pA_sup, n)
      if exactSep > T(0):
        sep = min(sep, exactSep)

    if sep <= targetDist:
      return ToiResult[T](
        status: tsHit,
        toi: t,
        normal: n,
        pointA: gjk.pointA + origin,
        pointB: gjk.pointB + origin,
        iterations: iter,
      )

    let linApproach = dot(relDisp, n)
    var angBound = T(0)
    if useAxialBound:
      if wLenA > eps[T]():
        angBound = angBound + rBoundA * length(cross(n, mA.dTheta))
      if wLenB > eps[T]():
        angBound = angBound + rBoundB * length(cross(n, mB.dTheta))
    else:
      angBound = rBoundA * wLenA + rBoundB * wLenB

    let maxApproach = linApproach + angBound
    if maxApproach <= eps[T]():
      return ToiResult[T](status: tsSeparated, toi: tMax, normal: n, iterations: iter)

    let dtStep = (sep - targetDist * T(0.5)) / maxApproach
    t = t + max(dtStep, eps[T]())
    if t > tMax:
      return ToiResult[T](status: tsSeparated, toi: tMax, normal: n, iterations: iter)

  ToiResult[T](status: tsMaxIter, toi: t, normal: lastNormal, iterations: maxIter)

proc referenceToi[T: SomeFloat](
  sA: ConvexShape[T]; mA: RigidMotion[T];
  sB: ConvexShape[T]; mB: RigidMotion[T];
  nSamples: int = 4000;
): tuple[hit: bool, toi: T] =
  ## Ground-truth reference TOI via dense sampling + bisection.
  for i in 0 .. nSamples:
    let t = T(i) / T(nSamples)
    let xfA = evalTransform(mA, t)
    let xfB = evalTransform(mB, t)
    let gjk = gjkClosestShapes(sA, xfA, sB, xfB)
    if gjk.intersecting:
      if i == 0:
        return (true, T(0))
      var lo = T(i - 1) / T(nSamples)
      var hi = t
      for _ in 0 ..< 40:
        let mid = (lo + hi) * T(0.5)
        let g = gjkClosestShapes(sA, evalTransform(mA, mid), sB, evalTransform(mB, mid))
        if g.intersecting: hi = mid else: lo = mid
      return (true, hi)
  (false, T(1))

# Simple deterministic PRNG
var rngState: uint64 = 0x9E3779B97F4A7C15'u64
proc randU64(): uint64 =
  rngState = rngState xor (rngState shr 12)
  rngState = rngState xor (rngState shl 25)
  rngState = rngState xor (rngState shr 27)
  rngState * 0x2545F4914F6CDD1D'u64
proc randF64(lo, hi: float64): float64 =
  lo + (float64(randU64() shr 11) * (1.0 / 9007199254740992.0)) * (hi - lo)

proc verifySweptAabb[T: SomeFloat](label: string) =
  var violations = 0
  var volRatioSum = 0.0
  let nTrials = 2000
  let box = boxShape[T](vec3(T(1.5), T(0.1), T(0.05)))
  let cap = capsuleShape[T](T(1.2), T(0.08))
  for trial in 0 ..< nTrials:
    let shape = if (trial and 1) == 0: box else: cap
    let pos0 = vec3(T(randF64(-5, 5)), T(randF64(-5, 5)), T(randF64(-5, 5)))
    let ax0 = normalizeSafe(vec3(T(randF64(-1, 1)), T(randF64(-1, 1)), T(randF64(-1, 1))))
    let rot0 = quatFromAxisAngle(ax0, T(randF64(-PI, PI)))
    let disp = vec3(T(randF64(-2, 2)), T(randF64(-2, 2)), T(randF64(-2, 2)))
    let wAx = normalizeSafe(vec3(T(randF64(-1, 1)), T(randF64(-1, 1)), T(randF64(-1, 1))))
    let theta = T(randF64(0.0, 3.5 * PI))
    let localOff = vec3(T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)))
    let m = RigidMotion[T](
      pos0: pos0, rot0: rot0, disp: disp, dTheta: wAx * theta,
      localXf: transform(identityQuat[T](), localOff),
    )
    let ab = sweptRotationalAabb(shape, m)
    let rMax = computeMaxRadius(shape, m.localXf)
    let sph0 = aabb(pos0 - vec3(rMax, rMax, rMax), pos0 + vec3(rMax, rMax, rMax))
    let sphAb = merge(sph0, aabb(sph0.min + disp, sph0.max + disp))
    let vTight = (ab.max.x - ab.min.x) * (ab.max.y - ab.min.y) * (ab.max.z - ab.min.z)
    let vSph = (sphAb.max.x - sphAb.min.x) * (sphAb.max.y - sphAb.min.y) * (sphAb.max.z - sphAb.min.z)
    volRatioSum += float64(vTight) / max(1e-12, float64(vSph))

    let tol = T(1e-5)
    for k in 0 .. 40:
      let t = T(k) / T(40)
      let ak = computeAabb(shape, evalTransform(m, t))
      if ak.min.x < ab.min.x - tol or ak.min.y < ab.min.y - tol or ak.min.z < ab.min.z - tol or
         ak.max.x > ab.max.x + tol or ak.max.y > ab.max.y + tol or ak.max.z > ab.max.z + tol:
        inc violations
        break
  echo fmt"[SweptAABB {label}] trials={nTrials} violations={violations} avgVolVsSphere={volRatioSum / float64(nTrials):.3f}"

proc runBench[T: SomeFloat](label: string) =
  echo fmt"=== Scenarios ({label}) ==="
  let idXf = identityTransform[T]()
  let wall = boxShape[T](vec3(T(0.05), T(5.0), T(5.0)))
  let wallM = RigidMotion[T](pos0: vec3(T(1.5), T(0), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: idXf)

  # 1. Pure-rotation slender rod (40:1 aspect ratio) hitting thin wall (disp = 0!)
  let rod = boxShape[T](vec3(T(0.05), T(2.0), T(0.05)))
  let rodM1 = RigidMotion[T](pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(-PI * 0.5)), localXf: idXf)

  # 2. Slender rod spinning around its LONG axis (Y) while translating along X toward wall
  let rodM2 = RigidMotion[T](pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](), disp: vec3(T(2.0), T(0), T(0)), dTheta: vec3(T(0), T(8.0), T(0)), localXf: idXf)

  # 3. Slender rod spinning IN-PLANE (w || normal = +X) while translating along X
  let rodM3 = RigidMotion[T](pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](), disp: vec3(T(2.0), T(0), T(0)), dTheta: vec3(T(10.0), T(0), T(0)), localXf: idXf)

  # 4. Dynamic-dynamic bilateral tumbling boxes
  let boxA = boxShape[T](vec3(T(0.6), T(0.15), T(0.15)))
  let boxB = boxShape[T](vec3(T(0.15), T(0.6), T(0.15)))
  let dynA = RigidMotion[T](pos0: vec3(T(-1.2), T(0), T(0)), rot0: identityQuat[T](), disp: vec3(T(1.5), T(0.1), T(0)), dTheta: vec3(T(0.3), T(0.5), T(2.2)), localXf: idXf)
  let dynB = RigidMotion[T](pos0: vec3(T(1.2), T(0.1), T(0)), rot0: identityQuat[T](), disp: vec3(T(-1.5), T(-0.1), T(0)), dTheta: vec3(T(1.8), T(-0.4), T(-1.5)), localXf: idXf)

  # 5. Compound child (offset 1.8 m from COM) swinging into static post
  let childBox = boxShape[T](vec3(T(0.2), T(0.2), T(0.2)))
  let post = capsuleShape[T](T(1.0), T(0.1))
  let cmpM = RigidMotion[T](
    pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](),
    disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(PI * 0.75)),
    localXf: transform(identityQuat[T](), vec3(T(1.8), T(0), T(0))),
  )
  let postM = RigidMotion[T](pos0: vec3(T(0), T(1.8), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: idXf)

  # 6. Grazing near-miss (rod sweeps past wall with 2mm clearance)
  let rodMiss = RigidMotion[T](pos0: vec3(T(-0.552), T(0), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(-PI)), localXf: idXf)

  # 7. Extreme spin (DeltaTheta = PI)
  let rodFast = RigidMotion[T](pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(-PI)), localXf: idXf)

  type Case = tuple[name: string, sA: ConvexShape[T], mA: RigidMotion[T], sB: ConvexShape[T], mB: RigidMotion[T]]
  let cases: seq[Case] = @[
    ("1_pure_rot_rod", rod, rodM1, wall, wallM),
    ("2_long_axis_spin", rod, rodM2, wall, wallM),
    ("3_inplane_spin", rod, rodM3, wall, wallM),
    ("4_dyn_dyn_tumble", boxA, dynA, boxB, dynB),
    ("5_compound_arm", childBox, cmpM, post, postM),
    ("6_grazing_miss", rod, rodMiss, wall, wallM),
    ("7_pi_spin_rod", rod, rodFast, wall, wallM),
  ]

  let target = T(1e-4)
  for c in cases:
    let rRef = referenceToi(c.sA, c.mA, c.sB, c.mB)
    let rMir = toiConservativeAdvancement(c.sA, c.mA, c.sB, c.mB, targetDist = target, useAxialBound = false)
    let rApc = toiConservativeAdvancement(c.sA, c.mA, c.sB, c.mB, targetDist = target, useAxialBound = true)
    let errM = if rRef.hit and rMir.status == tsHit: abs(float64(rMir.toi - rRef.toi)) else: 0.0
    let errA = if rRef.hit and rApc.status == tsHit: abs(float64(rApc.toi - rRef.toi)) else: 0.0
    echo fmt"  {c.name:<18} ref=({rRef.hit},{float64(rRef.toi):.5f}) | Mirtich=({rMir.status},{rMir.iterations:3d}it,t={float64(rMir.toi):.5f},err={errM:.2e}) | APCA=({rApc.status},{rApc.iterations:3d}it,t={float64(rApc.toi):.5f},err={errA:.2e})"

  # Throughput microbenchmark on 4_dyn_dyn_tumble
  let nIters = 10_000
  let t0 = getMonoTime()
  var acc = T(0)
  for _ in 0 ..< nIters:
    let r = toiConservativeAdvancement(boxA, dynA, boxB, dynB, targetDist = target, useAxialBound = true)
    acc += r.toi
  let t1 = getMonoTime()
  let us = float64((t1 - t0).inNanoseconds) / (float64(nIters) * 1000.0)
  echo fmt"  Throughput ({label}, dyn_dyn_tumble APCA): {us:.3f} us/query (acc={float64(acc):.1f})"

  # Randomized zero-false-negative stress test (200 trials)
  var falseNeg = 0
  var falsePos = 0
  var maxErr = 0.0
  var sumItMir = 0
  var sumItApc = 0
  var nHits = 0
  for trial in 0 ..< 200:
    let pA = vec3(T(randF64(-1.5, -0.4)), T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)))
    let pB = vec3(T(randF64(0.4, 1.5)), T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)))
    let rA = quatFromAxisAngle(normalizeSafe(vec3(T(randF64(-1,1)), T(randF64(-1,1)), T(randF64(-1,1)))), T(randF64(-PI, PI)))
    let rB = quatFromAxisAngle(normalizeSafe(vec3(T(randF64(-1,1)), T(randF64(-1,1)), T(randF64(-1,1)))), T(randF64(-PI, PI)))
    let dA = vec3(T(randF64(0.5, 2.5)), T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)))
    let dB = vec3(T(randF64(-2.5, -0.5)), T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)))
    let wA = vec3(T(randF64(-2.5, 2.5)), T(randF64(-2.5, 2.5)), T(randF64(-2.5, 2.5)))
    let wB = vec3(T(randF64(-2.5, 2.5)), T(randF64(-2.5, 2.5)), T(randF64(-2.5, 2.5)))
    let mA = RigidMotion[T](pos0: pA, rot0: rA, disp: dA, dTheta: wA, localXf: idXf)
    let mB = RigidMotion[T](pos0: pB, rot0: rB, disp: dB, dTheta: wB, localXf: idXf)
    if gjkClosestShapes(boxA, evalTransform(mA, T(0)), boxB, evalTransform(mB, T(0))).intersecting:
      continue
    let rRef = referenceToi(boxA, mA, boxB, mB, nSamples = 500)
    let rMir = toiConservativeAdvancement(boxA, mA, boxB, mB, targetDist = target, useAxialBound = false)
    let rApc = toiConservativeAdvancement(boxA, mA, boxB, mB, targetDist = target, useAxialBound = true)
    sumItMir += rMir.iterations
    sumItApc += rApc.iterations
    if rRef.hit and rApc.status == tsSeparated:
      inc falseNeg
    if not rRef.hit and rApc.status == tsHit:
      # Check if actually within targetDist
      let g = gjkClosestShapes(boxA, evalTransform(mA, rApc.toi), boxB, evalTransform(mB, rApc.toi))
      if not g.intersecting and g.distance > target * T(2):
        inc falsePos
    if rRef.hit and rApc.status == tsHit:
      inc nHits
      maxErr = max(maxErr, abs(float64(rApc.toi - rRef.toi)))
  echo fmt"  Stress ({label}, 200 rand): hits={nHits} falseNeg={falseNeg} falsePos={falsePos} maxToiErr={maxErr:.2e} avgIterMir={float64(sumItMir)/200.0:.1f} avgIterApc={float64(sumItApc)/200.0:.1f}"

verifySweptAabb[float32]("f32")
verifySweptAabb[float64]("f64")
runBench[float32]("f32")
runBench[float64]("f64")
