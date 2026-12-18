## Prototype 2: Quadratic Taylor Axial-Projection Conservative Advancement (Q-APCA)
## Comparing Mirtich CA vs Linear APCA vs Quadratic Q-APCA in Nim 2.4.4.

import std/[math, monotimes, times, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb]
import ../../src/nim_physics/collision/[shapes, gjk_epa]

type
  RigidMotion*[T: SomeFloat] = object
    pos0*: Vec3[T]
    rot0*: Quat[T]
    disp*: Vec3[T]
    dTheta*: Vec3[T]
    localXf*: Transform[T]

  CaMode* = enum
    cmMirtich
    cmLinearApca
    cmQuadApca

  ToiStatus* = enum
    tsSeparated
    tsHit
    tsOverlapping
    tsMaxIter

  ToiResult*[T: SomeFloat] = object
    status*: ToiStatus
    toi*: T
    normal*: Vec3[T]
    pointA*, pointB*: Vec3[T]
    iterations*: int

func evalTransform*[T: SomeFloat](m: RigidMotion[T]; t: T): Transform[T] {.inline.} =
  let p = m.pos0 + m.disp * t
  let dq = quatFromRotationVector(m.dTheta * t)
  let q = normalize(dq * m.rot0)
  transform(q, p) * m.localXf

func computeMaxRadius*[T: SomeFloat](s: ConvexShape[T]; localXf: Transform[T]): T =
  let c = localXf.translation
  case s.kind
  of skSphere: length(c) + s.radius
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
          bestSq = max(bestSq, lengthSq(c + ax * T(sx) + ay * T(sy) + az * T(sz)))
    sqrt(bestSq)
  of skConvexHull:
    var bestSq = T(0)
    for v in s.vertices:
      bestSq = max(bestSq, lengthSq(transformPoint(localXf, v)))
    sqrt(bestSq) + s.convexRadius

func computeAxisRadius*[T: SomeFloat](
  s: ConvexShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T]
): T =
  let u = rotate(conj(rot0), omegaDirWorld)
  let c = localXf.translation
  case s.kind
  of skSphere: length(cross(c, u)) + s.radius
  of skCapsule:
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfHeight, T(0)))
    max(length(cross(c + ay, u)), length(cross(c - ay, u))) + s.capsuleRadius
  of skBox:
    let ax = rotate(localXf.rotation, vec3(s.halfExtents.x, T(0), T(0)))
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfExtents.y, T(0)))
    let az = rotate(localXf.rotation, vec3(T(0), T(0), s.halfExtents.z))
    var bestSq = T(0)
    for sx in [-1, 1]:
      for sy in [-1, 1]:
        for sz in [-1, 1]:
          bestSq = max(bestSq, lengthSq(cross(c + ax * T(sx) + ay * T(sy) + az * T(sz), u)))
    sqrt(bestSq)
  of skConvexHull:
    var bestSq = T(0)
    for v in s.vertices:
      bestSq = max(bestSq, lengthSq(cross(transformPoint(localXf, v), u)))
    sqrt(bestSq) + s.convexRadius

proc toiCA*[T: SomeFloat](
  sA: ConvexShape[T]; mA: RigidMotion[T];
  sB: ConvexShape[T]; mB: RigidMotion[T];
  mode: CaMode;
  tMax: T = T(1);
  targetDist: T = T(1e-4);
  maxIter: int = 128;
): ToiResult[T] =
  let relDisp = mA.disp - mB.disp
  let wLenA = length(mA.dTheta)
  let wLenB = length(mB.dTheta)

  var rBoundA = T(0)
  var rBoundB = T(0)
  if mode == cmMirtich:
    if wLenA > eps[T](): rBoundA = computeMaxRadius(sA, mA.localXf)
    if wLenB > eps[T](): rBoundB = computeMaxRadius(sB, mB.localXf)
  else:
    if wLenA > eps[T](): rBoundA = computeAxisRadius(sA, mA.localXf, mA.rot0, mA.dTheta / wLenA)
    if wLenB > eps[T](): rBoundB = computeAxisRadius(sB, mB.localXf, mB.rot0, mB.dTheta / wLenB)

  var t = T(0)
  var initDir = mB.pos0 - mA.pos0
  var lastNormal = vec3(T(0), T(1), T(0))

  for iter in 1 .. maxIter:
    let xfA = evalTransform(mA, t)
    let xfB = evalTransform(mB, t)
    let origin = xfA.translation
    let xfALoc = transform(xfA.rotation, zeroVec3[T]())
    let xfBLoc = transform(xfB.rotation, xfB.translation - origin)

    # Use tighter GJK relTol for f32 precision near grazing contacts
    let rTol = if sizeof(T) == 4: T(1e-4) else: T(1e-7)
    let aTol = if sizeof(T) == 4: T(1e-5) else: T(1e-8)
    let gjk = gjkClosestShapes(sA, xfALoc, sB, xfBLoc, initDir = initDir, relTol = rTol, absTol = aTol)
    if gjk.intersecting:
      if iter == 1:
        return ToiResult[T](status: tsOverlapping, toi: T(0), normal: lastNormal, iterations: iter)
      return ToiResult[T](
        status: tsHit, toi: t, normal: lastNormal,
        pointA: gjk.pointA + origin, pointB: gjk.pointB + origin, iterations: iter,
      )

    let n = gjk.normal # A -> B
    lastNormal = n
    initDir = -n

    let sep = gjk.distance
    if sep <= targetDist:
      return ToiResult[T](
        status: tsHit, toi: t, normal: n,
        pointA: gjk.pointA + origin, pointB: gjk.pointB + origin, iterations: iter,
      )

    let linApproach = dot(relDisp, n)
    let dClear = sep - targetDist * T(0.5)

    # 1. Linear conservative bound (Mirtich or APCA)
    var nwA = T(0)
    var nwB = T(0)
    var linBound = linApproach
    if mode == cmMirtich:
      linBound = linBound + rBoundA * wLenA + rBoundB * wLenB
    else:
      if wLenA > eps[T]():
        nwA = length(cross(n, mA.dTheta))
        linBound = linBound + rBoundA * nwA
      if wLenB > eps[T]():
        nwB = length(cross(n, mB.dTheta))
        linBound = linBound + rBoundB * nwB

    if linBound <= eps[T]():
      return ToiResult[T](status: tsSeparated, toi: tMax, normal: n, iterations: iter)

    var dtStep = dClear / linBound

    # 2. Quadratic Taylor APCA bound: dClear - V0*dt - 0.5*Amax*dt^2 >= 0
    if mode == cmQuadApca and (nwA > eps[T]() or nwB > eps[T]()):
      let comA_loc = (mA.pos0 + mA.disp * t) - origin
      let comB_loc = (mB.pos0 + mB.disp * t) - origin
      var v0 = linApproach
      if nwA > eps[T]():
        let dirA = cross(n, mA.dTheta)
        let pA_max = supportWorld(sA, xfALoc, dirA) - comA_loc
        v0 = v0 + dot(pA_max, dirA)
      if nwB > eps[T]():
        let dirB = cross(mB.dTheta, n)
        let pB_max = supportWorld(sB, xfBLoc, dirB) - comB_loc
        v0 = v0 + dot(pB_max, dirB)
      let aMax = rBoundA * wLenA * nwA + rBoundB * wLenB * nwB
      # Solve 0.5 * aMax * dt^2 + v0 * dt - dClear = 0 (positive root)
      if aMax > eps[T]():
        let disc = v0 * v0 + T(2) * aMax * dClear
        if disc > T(0):
          let sqrtDisc = sqrt(disc)
          let dtQuad = if v0 >= T(0):
            (T(2) * dClear) / (v0 + sqrtDisc)
          else:
            (-v0 + sqrtDisc) / aMax
          if dtQuad > dtStep:
            dtStep = dtQuad
      elif v0 <= eps[T]():
        return ToiResult[T](status: tsSeparated, toi: tMax, normal: n, iterations: iter)
      else:
        dtStep = max(dtStep, dClear / v0)

    t = t + max(dtStep, eps[T]())
    if t > tMax:
      return ToiResult[T](status: tsSeparated, toi: tMax, normal: n, iterations: iter)

  ToiResult[T](status: tsMaxIter, toi: t, normal: lastNormal, iterations: maxIter)

proc referenceToi[T: SomeFloat](
  sA: ConvexShape[T]; mA: RigidMotion[T];
  sB: ConvexShape[T]; mB: RigidMotion[T];
  nSamples: int = 4000;
): tuple[hit: bool, toi: T] =
  for i in 0 .. nSamples:
    let t = T(i) / T(nSamples)
    let gjk = gjkClosestShapes(sA, evalTransform(mA, t), sB, evalTransform(mB, t))
    if gjk.intersecting:
      if i == 0: return (true, T(0))
      var lo = T(i - 1) / T(nSamples)
      var hi = t
      for _ in 0 ..< 40:
        let mid = (lo + hi) * T(0.5)
        if gjkClosestShapes(sA, evalTransform(mA, mid), sB, evalTransform(mB, mid)).intersecting:
          hi = mid
        else:
          lo = mid
      return (true, hi)
  (false, T(1))

var rngState: uint64 = 0x9E3779B97F4A7C15'u64
proc randU64(): uint64 =
  rngState = rngState xor (rngState shr 12)
  rngState = rngState xor (rngState shl 25)
  rngState = rngState xor (rngState shr 27)
  rngState * 0x2545F4914F6CDD1D'u64
proc randF64(lo, hi: float64): float64 =
  lo + (float64(randU64() shr 11) * (1.0 / 9007199254740992.0)) * (hi - lo)

proc runAll[T: SomeFloat](label: string) =
  echo fmt"=== Scenarios ({label}) ==="
  let idXf = identityTransform[T]()
  let wall = boxShape[T](vec3(T(0.05), T(5.0), T(5.0)))
  let wallM = RigidMotion[T](pos0: vec3(T(1.5), T(0), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: idXf)
  let rod = boxShape[T](vec3(T(0.05), T(2.0), T(0.05)))
  let rodM1 = RigidMotion[T](pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(-PI * 0.5)), localXf: idXf)
  let rodM2 = RigidMotion[T](pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](), disp: vec3(T(2.0), T(0), T(0)), dTheta: vec3(T(0), T(8.0), T(0)), localXf: idXf)
  let rodM3 = RigidMotion[T](pos0: vec3(T(0), T(0), T(0)), rot0: identityQuat[T](), disp: vec3(T(2.0), T(0), T(0)), dTheta: vec3(T(10.0), T(0), T(0)), localXf: idXf)
  let boxA = boxShape[T](vec3(T(0.6), T(0.15), T(0.15)))
  let boxB = boxShape[T](vec3(T(0.15), T(0.6), T(0.15)))
  let dynA = RigidMotion[T](pos0: vec3(T(-1.2), T(0), T(0)), rot0: identityQuat[T](), disp: vec3(T(1.5), T(0.1), T(0)), dTheta: vec3(T(0.3), T(0.5), T(2.2)), localXf: idXf)
  let dynB = RigidMotion[T](pos0: vec3(T(1.2), T(0.1), T(0)), rot0: identityQuat[T](), disp: vec3(T(-1.5), T(-0.1), T(0)), dTheta: vec3(T(1.8), T(-0.4), T(-1.5)), localXf: idXf)
  let childBox = boxShape[T](vec3(T(0.2), T(0.2), T(0.2)))
  let post = capsuleShape[T](T(1.0), T(0.1))
  let cmpM = RigidMotion[T](pos0: zeroVec3[T](), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(PI * 0.75)), localXf: transform(identityQuat[T](), vec3(T(1.8), T(0), T(0))))
  let postM = RigidMotion[T](pos0: vec3(T(0), T(1.8), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: idXf)
  let rodMiss = RigidMotion[T](pos0: vec3(T(-0.552), T(0), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(-PI)), localXf: idXf)
  let rodFast = RigidMotion[T](pos0: zeroVec3[T](), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: vec3(T(0), T(0), T(-PI)), localXf: idXf)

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
    let rMir = toiCA(c.sA, c.mA, c.sB, c.mB, cmMirtich, targetDist = target)
    let rApc = toiCA(c.sA, c.mA, c.sB, c.mB, cmLinearApca, targetDist = target)
    let rQap = toiCA(c.sA, c.mA, c.sB, c.mB, cmQuadApca, targetDist = target)
    let errQ = if rRef.hit and rQap.status == tsHit: abs(float64(rQap.toi - rRef.toi)) else: 0.0
    echo fmt"  {c.name:<18} ref=({rRef.hit},{float64(rRef.toi):.5f}) | Mir={rMir.iterations:3d}it | APCA={rApc.iterations:3d}it | Q-APCA=({rQap.status},{rQap.iterations:3d}it,t={float64(rQap.toi):.5f},err={errQ:.2e})"

  # Throughput microbenchmark on 4_dyn_dyn_tumble
  let nIters = 10_000
  let t0 = getMonoTime()
  var acc = T(0)
  for _ in 0 ..< nIters:
    acc += toiCA(boxA, dynA, boxB, dynB, cmQuadApca, targetDist = target).toi
  let t1 = getMonoTime()
  let us = float64((t1 - t0).inNanoseconds) / (float64(nIters) * 1000.0)
  echo fmt"  Throughput ({label}, dyn_dyn_tumble Q-APCA): {us:.3f} us/query (acc={float64(acc):.1f})"

  # Randomized 500-trial stress test
  var falseNeg = 0
  var falsePos = 0
  var maxErr = 0.0
  var sumItMir = 0
  var sumItApc = 0
  var sumItQap = 0
  var nTested = 0
  var nHits = 0
  for trial in 0 ..< 500:
    let pA = vec3(T(randF64(-1.5, -0.4)), T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)))
    let pB = vec3(T(randF64(0.4, 1.5)), T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)))
    let rA = quatFromAxisAngle(normalizeSafe(vec3(T(randF64(-1,1)), T(randF64(-1,1)), T(randF64(-1,1)))), T(randF64(-PI, PI)))
    let rB = quatFromAxisAngle(normalizeSafe(vec3(T(randF64(-1,1)), T(randF64(-1,1)), T(randF64(-1,1)))), T(randF64(-PI, PI)))
    let dA = vec3(T(randF64(0.5, 2.5)), T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)))
    let dB = vec3(T(randF64(-2.5, -0.5)), T(randF64(-0.5, 0.5)), T(randF64(-0.5, 0.5)))
    let wA = vec3(T(randF64(-3.0, 3.0)), T(randF64(-3.0, 3.0)), T(randF64(-3.0, 3.0)))
    let wB = vec3(T(randF64(-3.0, 3.0)), T(randF64(-3.0, 3.0)), T(randF64(-3.0, 3.0)))
    let mA = RigidMotion[T](pos0: pA, rot0: rA, disp: dA, dTheta: wA, localXf: idXf)
    let mB = RigidMotion[T](pos0: pB, rot0: rB, disp: dB, dTheta: wB, localXf: idXf)
    if gjkClosestShapes(boxA, evalTransform(mA, T(0)), boxB, evalTransform(mB, T(0))).intersecting:
      continue
    inc nTested
    let rRef = referenceToi(boxA, mA, boxB, mB, nSamples = 500)
    let rMir = toiCA(boxA, mA, boxB, mB, cmMirtich, targetDist = target)
    let rApc = toiCA(boxA, mA, boxB, mB, cmLinearApca, targetDist = target)
    let rQap = toiCA(boxA, mA, boxB, mB, cmQuadApca, targetDist = target)
    sumItMir += rMir.iterations
    sumItApc += rApc.iterations
    sumItQap += rQap.iterations
    if rRef.hit and rQap.status == tsSeparated:
      inc falseNeg
    if not rRef.hit and rQap.status == tsHit:
      let g = gjkClosestShapes(boxA, evalTransform(mA, rQap.toi), boxB, evalTransform(mB, rQap.toi))
      if not g.intersecting and g.distance > target * T(2):
        inc falsePos
    if rRef.hit and rQap.status == tsHit:
      inc nHits
      maxErr = max(maxErr, abs(float64(rQap.toi - rRef.toi)))
  echo fmt"  Stress ({label}, {nTested} rand): hits={nHits} falseNeg={falseNeg} falsePos={falsePos} maxToiErr={maxErr:.2e} avgIter(Mir={float64(sumItMir)/float64(nTested):.1f}, APCA={float64(sumItApc)/float64(nTested):.1f}, Q-APCA={float64(sumItQap)/float64(nTested):.1f})"

runAll[float32]("f32")
runAll[float64]("f64")
