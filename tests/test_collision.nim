## Numerical invariant & unit test suite for Layer 2 (Collision & Broadphase):
## C-1 through C-9 across float32 and float64.

import std/[algorithm, math, strformat, unittest]
import nim_physics

# Deterministic SplitMix64 PRNG so tests are 100% reproducible across platforms/modes.
type
  Rng = object
    s: uint64

proc initRng(seed: uint64): Rng =
  Rng(s: seed)

proc nextU64(r: var Rng): uint64 =
  r.s += 0x9e3779b97f4a7c15'u64
  var z = r.s
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

proc nextFloat[T: SomeFloat](r: var Rng): T =
  let u = (r.nextU64() shr 11).float64 * (1.0 / 9007199254740992.0)
  T(u)

proc nextRange[T: SomeFloat](r: var Rng; lo, hi: T): T =
  lo + (hi - lo) * nextFloat[T](r)

proc nextUnitQuat[T: SomeFloat](r: var Rng): Quat[T] =
  let ax = normalizeSafe(vec3(
    nextRange[T](r, T(-1), T(1)),
    nextRange[T](r, T(-1), T(1)),
    nextRange[T](r, T(-1), T(1)),
  ))
  let axis = if lengthSq(ax) > T(0): ax else: vec3(T(0), T(1), T(0))
  let ang = nextRange[T](r, T(-PI), T(PI))
  quatFromAxisAngle(axis, ang)

proc exactBoxBoxDepth64[T: SomeFloat](
  heA: Vec3[T]; xfA: Transform[T];
  heB: Vec3[T]; xfB: Transform[T];
): tuple[hit: bool, depth: float64, normal: Vec3[float64]] =
  ## Reference 15-axis SAT computed strictly in float64 for ground-truth depth comparison.
  let xfA64 = transform(
    normalize(quat(float64(xfA.rotation.x), float64(xfA.rotation.y), float64(xfA.rotation.z), float64(xfA.rotation.w))),
    vec3(float64(xfA.translation.x), float64(xfA.translation.y), float64(xfA.translation.z)),
  )
  let xfB64 = transform(
    normalize(quat(float64(xfB.rotation.x), float64(xfB.rotation.y), float64(xfB.rotation.z), float64(xfB.rotation.w))),
    vec3(float64(xfB.translation.x), float64(xfB.translation.y), float64(xfB.translation.z)),
  )
  let rA = toMat3(xfA64.rotation)
  let rB = toMat3(xfB64.rotation)
  let axA = [rA.cols[0], rA.cols[1], rA.cols[2]]
  let axB = [rB.cols[0], rB.cols[1], rB.cols[2]]
  let hA = [float64(heA.x), float64(heA.y), float64(heA.z)]
  let hB = [float64(heB.x), float64(heB.y), float64(heB.z)]
  let d = xfB64.translation - xfA64.translation

  var bestDepth = 1e300
  var bestN = vec3(1.0, 0.0, 0.0)

  template testAxis(rawAxis: Vec3[float64]) =
    let (ax, ok) = tryNormalize(rawAxis)
    if ok:
      var a = ax
      if dot(a, d) < 0.0: a = -a
      let ra = hA[0]*abs(dot(axA[0], a)) + hA[1]*abs(dot(axA[1], a)) + hA[2]*abs(dot(axA[2], a))
      let rb = hB[0]*abs(dot(axB[0], a)) + hB[1]*abs(dot(axB[1], a)) + hB[2]*abs(dot(axB[2], a))
      let pen = (ra + rb) - abs(dot(d, a))
      if pen < 0.0:
        return (false, 0.0, vec3(1.0, 0.0, 0.0))
      if pen < bestDepth:
        bestDepth = pen
        bestN = a

  for i in 0 .. 2: testAxis(axA[i])
  for j in 0 .. 2: testAxis(axB[j])
  for i in 0 .. 2:
    for j in 0 .. 2:
      let c = cross(axA[i], axB[j])
      if lengthSq(c) > 1e-12:
        testAxis(c)

  (true, bestDepth, bestN)

proc runCollisionSuite[T: SomeFloat](typeName: string) =
  suite "Layer 2 Collision & Broadphase Invariants (" & typeName & ")":

    test "C-1: Dynamic BVH completeness vs brute-force O(N^2) (200 bodies x 50 steps, teleports & removals)":
      var rng = initRng(0xC1001'u64)
      const N = 200
      var tree = initDynamicBvh[T](initialCapacity = 64, fatMargin = T(0.15), displacementMultiplier = T(2))
      var proxies = newSeq[ProxyId](N)
      var alive = newSeq[bool](N)
      var centers = newSeq[Vec3[T]](N)
      var halfs = newSeq[Vec3[T]](N)
      var vels = newSeq[Vec3[T]](N)
      var bounds = newSeq[Aabb[T]](N)

      for i in 0 ..< N:
        alive[i] = true
        centers[i] = vec3(nextRange[T](rng, T(-20), T(20)), nextRange[T](rng, T(-20), T(20)), nextRange[T](rng, T(-20), T(20)))
        halfs[i] = vec3(nextRange[T](rng, T(0.2), T(1.5)), nextRange[T](rng, T(0.2), T(1.5)), nextRange[T](rng, T(0.2), T(1.5)))
        vels[i] = vec3(nextRange[T](rng, T(-0.5), T(0.5)), nextRange[T](rng, T(-0.5), T(0.5)), nextRange[T](rng, T(-0.5), T(0.5)))
        bounds[i] = aabb(centers[i] - halfs[i], centers[i] + halfs[i])
        proxies[i] = tree.insert(int32(i), bounds[i])

      var bvhPairs: seq[BodyPair] = @[]
      var totalFalseNegatives = 0
      var totalReinserts = 0

      for step in 0 ..< 50:
        for i in 0 ..< N:
          if not alive[i]: continue
          # Teleport 5% of bodies on step 20, remove 10% on step 30
          if step == 30 and (i mod 10 == 0):
            tree.remove(proxies[i])
            alive[i] = false
            continue
          var disp = vels[i]
          if step == 20 and (i mod 20 == 0):
            disp = vec3(nextRange[T](rng, T(-15), T(15)), nextRange[T](rng, T(-15), T(15)), nextRange[T](rng, T(-15), T(15)))
          centers[i] = centers[i] + disp
          bounds[i] = aabb(centers[i] - halfs[i], centers[i] + halfs[i])
          if tree.update(proxies[i], bounds[i], disp):
            inc totalReinserts

        tree.queryPairs(bvhPairs)
        # Verify canonical ordering & uniqueness
        for k in 0 ..< bvhPairs.len:
          check bvhPairs[k].a < bvhPairs[k].b
          if k > 0:
            check bvhPairs[k - 1] < bvhPairs[k]

        # Compare against exact O(N^2) tight-AABB overlaps
        for i in 0 ..< N:
          if not alive[i]: continue
          for j in (i + 1) ..< N:
            if not alive[j]: continue
            if overlaps(bounds[i], bounds[j]):
              let target = BodyPair(a: int32(i), b: int32(j))
              if bvhPairs.binarySearch(target) < 0:
                inc totalFalseNegatives

      check totalFalseNegatives == 0
      check totalReinserts > 0
      echo fmt"  [C-1 | {typeName}] falseNegatives={totalFalseNegatives}, reinserts={totalReinserts}, activeLeaves={tree.leafCount}"

    test "C-2: Dynamic BVH SAH quality (rotations <= unrotated) & bitwise determinism":
      var rng = initRng(0xC2002'u64)
      const N = 150
      var initBounds = newSeq[Aabb[T]](N)
      for i in 0 ..< N:
        let c = vec3(nextRange[T](rng, T(-30), T(30)), nextRange[T](rng, T(-30), T(30)), nextRange[T](rng, T(-30), T(30)))
        let h = vec3(nextRange[T](rng, T(0.3), T(2.0)), nextRange[T](rng, T(0.3), T(2.0)), nextRange[T](rng, T(0.3), T(2.0)))
        initBounds[i] = aabb(c - h, c + h)

      var treeRot = initDynamicBvh[T](fatMargin = T(0.1))
      var treeNoRot = initDynamicBvh[T](fatMargin = T(0.1))
      var treeRot2 = initDynamicBvh[T](fatMargin = T(0.1))
      for i in 0 ..< N:
        discard treeRot.insert(int32(i), initBounds[i], doRotate = true)
        discard treeNoRot.insert(int32(i), initBounds[i], doRotate = false)
        discard treeRot2.insert(int32(i), initBounds[i], doRotate = true)

      let sahRot = treeRot.totalInternalSurfaceArea()
      let sahNoRot = treeNoRot.totalInternalSurfaceArea()
      check sahRot <= sahNoRot * T(1.001)

      var p1, p2: seq[BodyPair]
      treeRot.queryPairs(p1)
      treeRot2.queryPairs(p2)
      check p1 == p2

      var h1 = initStateHasher()
      var h2 = initStateHasher()
      for p in p1:
        h1.updateUint64(uint64(p.a)); h1.updateUint64(uint64(p.b))
      for p in p2:
        h2.updateUint64(uint64(p.a)); h2.updateUint64(uint64(p.b))
      check h1.finish() == h2.finish()
      echo fmt"  [C-2 | {typeName}] SAH(rot)={float64(sahRot):.1f} vs SAH(noRot)={float64(sahNoRot):.1f}, pairs={p1.len}"

    test "C-3: Analytic vs GJK distance across 100 separated/touching poses":
      var rng = initRng(0xC3003'u64)
      let distTol = when sizeof(T) == 4: T(2e-3) else: T(1e-7)
      var maxErr = T(0)

      # 1. Sphere-Sphere (25 poses)
      for _ in 0 ..< 25:
        let rA = nextRange[T](rng, T(0.3), T(1.5))
        let rB = nextRange[T](rng, T(0.3), T(1.5))
        let dir = normalizeSafe(vec3(nextRange[T](rng, T(-1), T(1)), nextRange[T](rng, T(-1), T(1)), nextRange[T](rng, T(-1), T(1))))
        let sep = nextRange[T](rng, T(0.05), T(3.0))
        let xfA = transform(nextUnitQuat[T](rng), vec3(nextRange[T](rng, T(-5), T(5)), nextRange[T](rng, T(-5), T(5)), nextRange[T](rng, T(-5), T(5))))
        let xfB = transform(nextUnitQuat[T](rng), xfA.translation + dir * (rA + rB + sep))
        let sA = sphereShape(rA)
        let sB = sphereShape(rB)
        let origin = xfA.translation
        let gjk = gjkClosestPoints[T](
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sA, xfA, d, origin),
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sB, xfB, d, origin),
          -dir,
        )
        check not gjk.intersecting
        let err = abs(gjk.distance - sep)
        if err > maxErr: maxErr = err
        check err <= distTol
        check abs(length(gjk.pointB - gjk.pointA) - gjk.distance) <= distTol

      # 2. Sphere-Box (25 poses)
      for _ in 0 ..< 25:
        let rA = nextRange[T](rng, T(0.2), T(1.0))
        let heB = vec3(nextRange[T](rng, T(0.3), T(1.5)), nextRange[T](rng, T(0.3), T(1.5)), nextRange[T](rng, T(0.3), T(1.5)))
        let xfB = transform(nextUnitQuat[T](rng), vec3(nextRange[T](rng, T(-3), T(3)), nextRange[T](rng, T(-3), T(3)), nextRange[T](rng, T(-3), T(3))))
        let localDir = normalizeSafe(vec3(nextRange[T](rng, T(-1), T(1)), nextRange[T](rng, T(-1), T(1)), nextRange[T](rng, T(-1), T(1))))
        let localPt = localDir * (length(heB) + rA + nextRange[T](rng, T(0.2), T(2.5)))
        let xfA = transform(identityQuat[T](), transformPoint(xfB, localPt))
        let clamped = vec3(clamp(localPt.x, -heB.x, heB.x), clamp(localPt.y, -heB.y, heB.y), clamp(localPt.z, -heB.z, heB.z))
        let exactDist = length(localPt - clamped) - rA
        let sA = sphereShape(rA)
        let sB = boxShape(heB)
        let origin = xfA.translation
        let gjk = gjkClosestPoints[T](
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sA, xfA, d, origin),
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sB, xfB, d, origin),
          xfA.translation - xfB.translation,
        )
        check not gjk.intersecting
        let err = abs(gjk.distance - exactDist)
        if err > maxErr: maxErr = err
        check err <= distTol

      # 3. Capsule-Capsule (25 poses)
      for _ in 0 ..< 25:
        let hhA = nextRange[T](rng, T(0.3), T(1.5))
        let rA = nextRange[T](rng, T(0.1), T(0.5))
        let hhB = nextRange[T](rng, T(0.3), T(1.5))
        let rB = nextRange[T](rng, T(0.1), T(0.5))
        let xfA = transform(nextUnitQuat[T](rng), vec3(T(0), T(0), T(0)))
        let offset = normalizeSafe(vec3(nextRange[T](rng, T(-1), T(1)), nextRange[T](rng, T(-1), T(1)), nextRange[T](rng, T(-1), T(1)))) * (hhA + hhB + rA + rB + nextRange[T](rng, T(0.2), T(2.0)))
        let xfB = transform(nextUnitQuat[T](rng), offset)
        let axA = rotate(xfA.rotation, vec3(T(0), hhA, T(0)))
        let axB = rotate(xfB.rotation, vec3(T(0), hhB, T(0)))
        let (cA, cB, _, _) = closestPointsSegments(xfA.translation - axA, xfA.translation + axA, xfB.translation - axB, xfB.translation + axB)
        let exactDist = length(cB - cA) - (rA + rB)
        let sA = capsuleShape(hhA, rA)
        let sB = capsuleShape(hhB, rB)
        let origin = xfA.translation
        let gjk = gjkClosestPoints[T](
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sA, xfA, d, origin),
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sB, xfB, d, origin),
          -offset,
        )
        check not gjk.intersecting
        let err = abs(gjk.distance - exactDist)
        if err > maxErr: maxErr = err
        check err <= distTol

      # 4. Box-Box separated (25 poses: verify GJK witness points satisfy exact separating distance)
      for _ in 0 ..< 25:
        let heA = vec3(nextRange[T](rng, T(0.3), T(1.2)), nextRange[T](rng, T(0.3), T(1.2)), nextRange[T](rng, T(0.3), T(1.2)))
        let heB = vec3(nextRange[T](rng, T(0.3), T(1.2)), nextRange[T](rng, T(0.3), T(1.2)), nextRange[T](rng, T(0.3), T(1.2)))
        let xfA = transform(nextUnitQuat[T](rng), zeroVec3[T]())
        let sepDir = normalizeSafe(vec3(nextRange[T](rng, T(-1), T(1)), nextRange[T](rng, T(-1), T(1)), nextRange[T](rng, T(-1), T(1))))
        let xfB = transform(nextUnitQuat[T](rng), sepDir * (length(heA) + length(heB) + nextRange[T](rng, T(0.3), T(2.0))))
        let sA = boxShape(heA)
        let sB = boxShape(heB)
        let origin = xfA.translation
        let gjk = gjkClosestPoints[T](
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sA, xfA, d, origin),
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sB, xfB, d, origin),
          -sepDir,
        )
        check not gjk.intersecting
        check gjk.distance > T(0.2)
        # Translating B by -normal * distance should bring them into contact (zero distance)
        let xfBtouch = transform(xfB.rotation, xfB.translation - gjk.normal * gjk.distance)
        let gjkTouch = gjkClosestPoints[T](
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sA, xfA, d, origin),
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sB, xfBtouch, d, origin),
          -gjk.normal,
        )
        let touchErr = if gjkTouch.intersecting: T(0) else: gjkTouch.distance
        if touchErr > maxErr: maxErr = touchErr
        check touchErr <= distTol

      echo fmt"  [C-3 | {typeName}] 100 poses maxDistErr={float64(maxErr):.3e} (tol={float64(distTol):.1e})"

    test "C-4: GJK-EPA depth & normal vs exact SAT (overlapping boxes, thin slabs, 10,000 m offset)":
      var rng = initRng(0xC4004'u64)
      let depthTol = when sizeof(T) == 4: T(5e-4) else: T(1e-6)
      let sepTol = when sizeof(T) == 4: T(2e-3) else: T(1e-6)
      var maxDepthErr = 0.0
      var maxSepErr = T(0)
      var tested = 0

      proc checkBoxPair(heA, heB: Vec3[T]; xfA, xfB: Transform[T]) =
        let refSat = exactBoxBoxDepth64(heA, xfA, heB, xfB)
        if not refSat.hit or refSat.depth < 1e-4:
          return
        let sA = boxShape(heA)
        let sB = boxShape(heB)
        let res = gjkEpaConvexMargin(sA, xfA, sB, xfB)
        check res.hit
        check res.status == esConverged
        let dErr = abs(float64(res.depth) - refSat.depth)
        if dErr > maxDepthErr: maxDepthErr = dErr
        check dErr <= float64(depthTol)

        # Translating B by +normal * (depth + small eps) must separate A and B cleanly.
        let xfBSep = transform(xfB.rotation, xfB.translation + res.normal * (res.depth + sepTol))
        let origin = xfA.translation
        let gjkAfter = gjkClosestPoints[T](
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sA, xfA, d, origin),
          proc (d: Vec3[T]): Vec3[T] = supportWorld(sB, xfBSep, d, origin),
          -res.normal,
        )
        check not gjkAfter.intersecting
        let sErr = abs(gjkAfter.distance - sepTol)
        if sErr > maxSepErr: maxSepErr = sErr
        check sErr <= sepTol * T(2)
        inc tested

      # 1. 30 random overlapping Box-Box near origin
      while tested < 30:
        let heA = vec3(nextRange[T](rng, T(0.4), T(1.5)), nextRange[T](rng, T(0.4), T(1.5)), nextRange[T](rng, T(0.4), T(1.5)))
        let heB = vec3(nextRange[T](rng, T(0.4), T(1.5)), nextRange[T](rng, T(0.4), T(1.5)), nextRange[T](rng, T(0.4), T(1.5)))
        let xfA = transform(nextUnitQuat[T](rng), zeroVec3[T]())
        let xfB = transform(nextUnitQuat[T](rng), vec3(nextRange[T](rng, T(-0.8), T(0.8)), nextRange[T](rng, T(-0.8), T(0.8)), nextRange[T](rng, T(-0.8), T(0.8))))
        checkBoxPair(heA, heB, xfA, xfB)

      # 2. 10 high-aspect thin slabs (10 x 0.01 x 10)
      let slabHe = vec3(T(5.0), T(0.005), T(5.0))
      var slabCount = 0
      while slabCount < 10:
        let xfA = transform(nextUnitQuat[T](rng), zeroVec3[T]())
        let xfB = transform(nextUnitQuat[T](rng), vec3(nextRange[T](rng, T(-0.3), T(0.3)), nextRange[T](rng, T(-0.008), T(0.008)), nextRange[T](rng, T(-0.3), T(0.3))))
        let before = tested
        checkBoxPair(slabHe, slabHe, xfA, xfB)
        if tested > before: inc slabCount

      # 3. 10 far-from-origin (10,000 m) overlapping Box-Box
      let farOffset = vec3(T(10000.0), T(-7500.0), T(12000.0))
      var farCount = 0
      while farCount < 10:
        let heA = vec3(T(1.0), T(0.8), T(1.2))
        let heB = vec3(T(0.9), T(1.1), T(0.7))
        let xfA = transform(nextUnitQuat[T](rng), farOffset)
        let xfB = transform(nextUnitQuat[T](rng), farOffset + vec3(nextRange[T](rng, T(-0.6), T(0.6)), nextRange[T](rng, T(-0.6), T(0.6)), nextRange[T](rng, T(-0.6), T(0.6))))
        let before = tested
        checkBoxPair(heA, heB, xfA, xfB)
        if tested > before: inc farCount

      echo fmt"  [C-4 | {typeName}] {tested} EPA cases maxDepthErr={maxDepthErr:.3e} (tol={float64(depthTol):.1e}), maxSepErr={float64(maxSepErr):.3e}"

    test "C-5: Two-stage convex-radius fast-path avoids EPA for shallow margin overlap":
      let r = T(0.05)
      let sA = boxShape(vec3(T(1), T(1), T(1)), convexRadius = r)
      let sB = boxShape(vec3(T(1), T(1), T(1)), convexRadius = r)
      let expectedDepth = T(0.5) * r
      let xfA = identityTransform[T]()
      let xfB = transform(identityQuat[T](), vec3(T(2) - expectedDepth, T(0), T(0)))

      let res = gjkEpaConvexMargin(sA, xfA, sB, xfB)
      let tol = when sizeof(T) == 4: T(5e-4) else: T(1e-7)
      check res.hit
      check not res.usedEpa
      check abs(res.depth - expectedDepth) <= tol
      check abs(res.normal.x - T(1)) <= tol
      echo fmt"  [C-5 | {typeName}] usedEpa={res.usedEpa}, depthErr={abs(float64(res.depth) - float64(expectedDepth)):.3e}"

    test "C-6: Degenerate & extreme-scale robustness (coincident, grazing, parallel capsules, 1e-3..1e3)":
      let nTol = when sizeof(T) == 4: T(1e-4) else: T(1e-10)

      # 1. Coincident centers (spheres, boxes, capsules)
      let mSS = collideSphereSphere(T(1), identityTransform[T](), T(1), identityTransform[T]())
      check mSS.count == 1 and isFinite(mSS.normal) and abs(length(mSS.normal) - T(1)) <= nTol

      let mBB = collideBoxBox(vec3(T(1), T(1), T(1)), identityTransform[T](), vec3(T(1), T(1), T(1)), identityTransform[T]())
      check mBB.count >= 1 and isFinite(mBB.normal) and abs(length(mBB.normal) - T(1)) <= nTol

      let mCC = collideCapsuleCapsule(T(1), T(0.5), identityTransform[T](), T(1), T(0.5), identityTransform[T]())
      check mCC.count == 1 and isFinite(mCC.normal) and abs(length(mCC.normal) - T(1)) <= nTol

      # 2. Parallel capsules side-by-side
      let mCCPar = collideCapsuleCapsule(T(2), T(0.5), identityTransform[T](), T(2), T(0.5), transform(identityQuat[T](), vec3(T(0.8), T(0.1), T(0))))
      check mCCPar.count == 1 and isFinite(mCCPar.normal) and abs(mCCPar.points[0].penetration - T(0.2)) <= T(1e-4)

      # 3. Grazing overlap (1e-4 m)
      let sBox = boxShape(vec3(T(1), T(1), T(1)))
      let xfGraze = transform(identityQuat[T](), vec3(T(2) - T(1e-4), T(0), T(0)))
      let resGraze = gjkEpaConvexMargin(sBox, identityTransform[T](), sBox, xfGraze)
      check resGraze.hit and isFinite(resGraze.normal) and abs(length(resGraze.normal) - T(1)) <= nTol

      # 4. Extreme scales: 1e-3 and 1e3
      for sc in [T(1e-3), T(1e3)]:
        let b = boxShape(vec3(sc, sc, sc))
        let xf2 = transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.3)), vec3(sc * T(1.5), T(0), T(0)))
        let m = collideShapes(b, identityTransform[T](), b, xf2)
        check m.count >= 1
        check isFinite(m.normal) and abs(length(m.normal) - T(1)) <= nTol
        for i in 0 ..< m.count:
          check isFinite(m.points[i].worldA) and isFinite(m.points[i].worldB) and isFinite(m.points[i].penetration)

    test "C-7: Face clipping (aligned & 45-deg box stack) & 4-point octagon manifold reduction":
      # 1. Aligned box stack -> 4 symmetric corner contacts
      let he = vec3(T(1), T(1), T(1))
      let xfA = identityTransform[T]()
      let xfB = transform(identityQuat[T](), vec3(T(0), T(1.9), T(0)))
      let mAligned = collideBoxBox(he, xfA, he, xfB)
      check mAligned.count == 4
      check abs(mAligned.normal.y - T(1)) <= T(1e-5)
      for i in 0 ..< 4:
        check abs(mAligned.points[i].penetration - T(0.1)) <= T(1e-4)

      # 2. 45-degree rotated box stack -> 4 contacts (octagon clipped & reduced to 4)
      let xfB45 = transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(PI * 0.25)), vec3(T(0), T(1.9), T(0)))
      let m45 = collideBoxBox(he, xfA, he, xfB45)
      check m45.count == 4
      check abs(m45.normal.y - T(1)) <= T(1e-5)
      for i in 0 ..< 4:
        check abs(m45.points[i].penetration - T(0.1)) <= T(1e-4)

      # 3. Direct 8-vertex octagon reduction: must include deepest point (idx 3) and form large quad
      var octPts: seq[Vec3[T]] = @[]
      var octDepths: seq[T] = @[]
      for i in 0 ..< 8:
        let ang = T(i) * T(PI * 0.25)
        octPts.add(vec3(cos(ang), T(0), sin(ang)))
        octDepths.add(if i == 3: T(0.25) else: T(0.10))
      let chosen = reduceManifoldTo4(octPts, octDepths, vec3(T(0), T(1), T(0)))
      check chosen.len == 4
      check 3 in chosen
      # Check all 4 indices are distinct and form a wide quad (diameters >= 1.8)
      for i in 0 ..< 4:
        for j in (i + 1) ..< 4:
          check chosen[i] != chosen[j]
      let areaSpan = length(octPts[chosen[1]] - octPts[chosen[0]])
      check areaSpan >= T(1.9)

    test "C-8: Symmetry invariant (A, B) <-> (B, A)":
      var rng = initRng(0xC8008'u64)
      let dTol = when sizeof(T) == 4: T(2e-3) else: T(1e-7)
      let dotTol = when sizeof(T) == 4: T(-0.999) else: T(-1.0 + 1e-10)

      for i in 0 ..< 20:
        let xfA = transform(nextUnitQuat[T](rng), vec3(nextRange[T](rng, T(-2), T(2)), nextRange[T](rng, T(-2), T(2)), nextRange[T](rng, T(-2), T(2))))
        let xfB = transform(nextUnitQuat[T](rng), xfA.translation + vec3(nextRange[T](rng, T(-0.5), T(0.5)), nextRange[T](rng, T(-0.5), T(0.5)), nextRange[T](rng, T(-0.5), T(0.5))))
        let sA = if (i mod 2 == 0): sphereShape(T(1.0)) else: boxShape(vec3(T(0.8), T(0.9), T(1.1)))
        let sB = if (i mod 2 == 0): boxShape(vec3(T(0.7), T(0.8), T(0.9))) else: boxShape(vec3(T(0.6), T(1.0), T(0.8)))

        let mAB = collideShapes(sA, xfA, sB, xfB)
        let mBA = collideShapes(sB, xfB, sA, xfA)
        check (mAB.count > 0) == (mBA.count > 0)
        if mAB.count > 0:
          var maxPenAB = T(0)
          var maxPenBA = T(0)
          for k in 0 ..< mAB.count: maxPenAB = max(maxPenAB, mAB.points[k].penetration)
          for k in 0 ..< mBA.count: maxPenBA = max(maxPenBA, mBA.points[k].penetration)
          check abs(maxPenAB - maxPenBA) <= dTol
          check dot(mAB.normal, mBA.normal) <= dotTol

    test "C-9: Bitwise determinism (BVH + GJK/EPA + SAT hashed via StateHasher)":
      proc runDeterministicScene(): uint64 =
        var rng = initRng(0xC9009'u64)
        var hasher = initStateHasher()
        var tree = initDynamicBvh[T](fatMargin = T(0.1))
        var shapes: seq[ConvexShape[T]] = @[]
        var xfs: seq[Transform[T]] = @[]

        for i in 0 ..< 40:
          let sh =
            case i mod 3
            of 0: sphereShape(nextRange[T](rng, T(0.4), T(1.0)))
            of 1: boxShape(vec3(nextRange[T](rng, T(0.4), T(1.0)), nextRange[T](rng, T(0.4), T(1.0)), nextRange[T](rng, T(0.4), T(1.0))))
            else: capsuleShape(nextRange[T](rng, T(0.3), T(0.8)), nextRange[T](rng, T(0.2), T(0.5)))
          let xf = transform(nextUnitQuat[T](rng), vec3(nextRange[T](rng, T(-3), T(3)), nextRange[T](rng, T(-3), T(3)), nextRange[T](rng, T(-3), T(3))))
          shapes.add(sh)
          xfs.add(xf)
          discard tree.insert(int32(i), computeAabb(sh, xf))

        var pairs: seq[BodyPair] = @[]
        tree.queryPairs(pairs)
        hasher.updateUint64(uint64(pairs.len))
        for p in pairs:
          hasher.updateUint64(uint64(p.a))
          hasher.updateUint64(uint64(p.b))
          let m = collideShapes(shapes[p.a], xfs[p.a], shapes[p.b], xfs[p.b])
          hasher.updateUint64(uint64(m.count))
          if m.count > 0:
            hasher.update(m.normal)
            for k in 0 ..< m.count:
              hasher.update(m.points[k].worldA)
              hasher.update(m.points[k].worldB)
              hasher.update(m.points[k].penetration)
              hasher.updateUint64(m.points[k].featureId)
        hasher.finish()

      let h1 = runDeterministicScene()
      let h2 = runDeterministicScene()
      check h1 == h2
      echo fmt"  [C-9 | {typeName}] hash=0x{h1:016x}"

runCollisionSuite[float32]("float32")
runCollisionSuite[float64]("float64")
