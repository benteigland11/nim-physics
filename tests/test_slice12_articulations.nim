## Build Slice 12 Verification Suite: Reduced-Coordinate Articulations (ART-1 .. ART-10)
## Runs every unit & numerical invariant gate across both float32 and float64.

import std/[unittest, math, strformat, strutils]
import nim_physics
import ../cg/universal_swing_twist3d_nim/src/swing_twist3d_lib

proc boxInertia[T: SomeFloat](mass: T; hx, hy, hz: T): Mat3[T] =
  let sx = T(2) * hx
  let sy = T(2) * hy
  let sz = T(2) * hz
  let ix = mass * (sy * sy + sz * sz) / T(12)
  let iy = mass * (sx * sx + sz * sz) / T(12)
  let iz = mass * (sx * sx + sy * sy) / T(12)
  mat3FromColumns(
    vec3(ix, T(0), T(0)),
    vec3(T(0), iy, T(0)),
    vec3(T(0), T(0), iz),
  )

proc buildMixedBranchingTree[T: SomeFloat](floating: bool): Articulation[T] =
  result = initArticulation[T](
    floatingBase = floating,
    basePos = vec3(T(0.4), T(-0.2), T(0.7)),
    baseRot = normalize(quatFromAxisAngle(normalize(vec3(T(1), T(2), T(-1))), T(0.6))),
  )
  let i0 = boxInertia(T(2.5), T(0.2), T(0.2), T(0.2))
  let i1 = boxInertia(T(1.4), T(0.15), T(0.1), T(0.1))
  let i2 = boxInertia(T(1.1), T(0.1), T(0.2), T(0.1))
  let i3 = boxInertia(T(0.9), T(0.1), T(0.1), T(0.15))
  let i4 = boxInertia(T(1.2), T(0.12), T(0.12), T(0.12))
  let i5 = boxInertia(T(0.8), T(0.1), T(0.1), T(0.1))

  var l0 = defaultArtLinkDef[T](-1'i32, if floating: ajFixed else: ajRevolute, T(2.5), i0,
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.1), T(0.2), T(-0.1))),
    axis = vec3(T(0), T(0), T(1)), com = vec3(T(0.05), T(-0.02), T(0.03)))
  l0.armature = T(0.02)
  let idx0 = result.addLink(l0)

  var l1 = defaultArtLinkDef[T](idx0, ajSpherical, T(1.4), i1,
    xTree = SpatialTransform[T](E: rotationY(T(0.3)), r: vec3(T(0.4), T(0.1), T(0))),
    com = vec3(T(0.15), T(0.02), T(-0.01)))
  l1.armature = T(0.01)
  l1.damping = T(0.2)
  let idx1 = result.addLink(l1)

  var l2 = defaultArtLinkDef[T](idx1, ajPrismatic, T(1.1), i2,
    xTree = SpatialTransform[T](E: rotationX(T(-0.2)), r: vec3(T(0.3), T(-0.1), T(0.05))),
    axis = normalize(vec3(T(1), T(0.5), T(0))), com = vec3(T(0), T(0.1), T(0)))
  l2.armature = T(0.03)
  l2.damping = T(0.15)
  l2.stiffness = T(2.0)
  l2.targetPos = T(0.1)
  let idx2 = result.addLink(l2)

  var l3 = defaultArtLinkDef[T](idx2, ajFixed, T(0.9), i3,
    xTree = SpatialTransform[T](E: rotationZ(T(0.4)), r: vec3(T(0), T(0.25), T(0.1))),
    com = vec3(T(0.02), T(0), T(0.08)))
  discard result.addLink(l3)

  # Second branch off root
  var l4 = defaultArtLinkDef[T](idx0, ajRevolute, T(1.2), i4,
    xTree = SpatialTransform[T](E: rotationZ(T(-0.5)), r: vec3(T(-0.35), T(0.15), T(0.2))),
    axis = normalize(vec3(T(0), T(1), T(0.3))), com = vec3(T(-0.1), T(0.05), T(0.02)))
  l4.armature = T(0.015)
  l4.damping = T(0.1)
  let idx4 = result.addLink(l4)

  var l5 = defaultArtLinkDef[T](idx4, ajSpherical, T(0.8), i5,
    xTree = SpatialTransform[T](E: rotationX(T(0.25)), r: vec3(T(-0.3), T(0), T(-0.1))),
    com = vec3(T(-0.08), T(-0.04), T(0.03)))
  l5.armature = T(0.005)
  discard result.addLink(l5)

  result.finalizeArticulation()

  # Set non-trivial pose, velocities, torques, external wrenches
  if floating:
    result.baseVel = spatialVec(vec3(T(0.4), T(-0.3), T(0.5)), vec3(T(0.7), T(-0.2), T(0.3)))
  for i in 0 ..< result.links.len:
    if i == 0 and floating: continue
    let lk = result.links[i]
    let qOff = result.qOffset[i]
    let vOff = result.vOffset[i]
    case lk.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      result.q[qOff] = T(0.25) * T(i + 1) - T(0.4)
      result.dq[vOff] = T(-0.3) + T(0.2) * T(i)
      result.tau[vOff] = T(1.1) * sin(T(i + 1))
    of ajSpherical:
      let qi = normalize(quatFromAxisAngle(normalize(vec3(T(i + 1), T(-2), T(1))), T(0.45)))
      result.q[qOff] = qi.x; result.q[qOff + 1] = qi.y; result.q[qOff + 2] = qi.z; result.q[qOff + 3] = qi.w
      result.dq[vOff] = T(0.3) * T(i) - T(0.5)
      result.dq[vOff + 1] = T(-0.2) * T(i) + T(0.4)
      result.dq[vOff + 2] = T(0.15) * T(i)
      result.tau[vOff] = T(0.7) * cos(T(i))
      result.tau[vOff + 1] = T(-0.5) * sin(T(i + 2))
      result.tau[vOff + 2] = T(0.4)
  result.fExt[result.links.len - 1] = spatialVec(vec3(T(0.2), T(-0.1), T(0.3)), vec3(T(-0.4), T(0.6), T(-0.2)))
  result.forwardKinematics()

proc build7LinkRagdoll[T: SomeFloat](basePos: Vec3[T]): Articulation[T] =
  ## 7-link floating articulated ragdoll:
  ## 0: Torso (root)
  ## 1: Head (spherical, swing-twist limits)
  ## 2: Left Upper Arm (spherical, swing-twist limits) -> 3: Left Forearm (revolute, 1-DOF limits)
  ## 4: Right Upper Arm (spherical, swing-twist limits)
  ## 5: Left Thigh (spherical, swing-twist limits) -> 6: Left Shin (revolute, 1-DOF limits)
  result = initArticulation[T](floatingBase = true, basePos = basePos, baseRot = identityQuat[T]())

  var torso = defaultArtLinkDef[T](-1'i32, ajFixed, T(8.0), boxInertia(T(8.0), T(0.18), T(0.28), T(0.12)))
  torso.hasCollider = true
  torso.shape = boxShape(vec3(T(0.18), T(0.28), T(0.12)))
  torso.friction = T(0.6)
  let iTorso = result.addLink(torso)

  var head = defaultArtLinkDef[T](iTorso, ajSpherical, T(2.5), boxInertia(T(2.5), T(0.11), T(0.11), T(0.11)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.30), T(0))),
    com = vec3(T(0), T(0.12), T(0)))
  head.damping = T(0.5)
  head.armature = T(0.01)
  head.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(0.7), swingLimitZ: T(0.6),
    twistLower: T(-0.8), twistUpper: T(0.8), baumgarte: T(0.2))
  head.hasCollider = true
  head.shape = sphereShape(T(0.11))
  head.colliderOffset = transform(identityQuat[T](), vec3(T(0), T(0.12), T(0)))
  head.friction = T(0.5)
  discard result.addLink(head)

  var lArm = defaultArtLinkDef[T](iTorso, ajSpherical, T(2.0), boxInertia(T(2.0), T(0.15), T(0.06), T(0.06)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(-0.22), T(0.20), T(0))),
    com = vec3(T(-0.15), T(0), T(0)))
  lArm.damping = T(0.4)
  lArm.armature = T(0.01)
  lArm.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(1.1), swingLimitZ: T(1.0),
    twistLower: T(-1.0), twistUpper: T(1.0), baumgarte: T(0.2))
  lArm.hasCollider = true
  lArm.shape = boxShape(vec3(T(0.14), T(0.055), T(0.055)))
  lArm.colliderOffset = transform(identityQuat[T](), vec3(T(-0.15), T(0), T(0)))
  lArm.friction = T(0.6)
  let iLArm = result.addLink(lArm)

  var lFore = defaultArtLinkDef[T](iLArm, ajRevolute, T(1.5), boxInertia(T(1.5), T(0.14), T(0.05), T(0.05)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(-0.30), T(0), T(0))),
    axis = vec3(T(0), T(0), T(1)), com = vec3(T(-0.14), T(0), T(0)))
  lFore.damping = T(0.3)
  lFore.armature = T(0.01)
  lFore.limit = ArtLimitConfig[T](enabled: true, lower: T(-0.1), upper: T(2.2), baumgarte: T(0.2))
  lFore.hasCollider = true
  lFore.shape = boxShape(vec3(T(0.13), T(0.05), T(0.05)))
  lFore.colliderOffset = transform(identityQuat[T](), vec3(T(-0.14), T(0), T(0)))
  lFore.friction = T(0.6)
  discard result.addLink(lFore)

  var rArm = defaultArtLinkDef[T](iTorso, ajSpherical, T(2.0), boxInertia(T(2.0), T(0.15), T(0.06), T(0.06)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.22), T(0.20), T(0))),
    com = vec3(T(0.15), T(0), T(0)))
  rArm.damping = T(0.4)
  rArm.armature = T(0.01)
  rArm.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(1.1), swingLimitZ: T(1.0),
    twistLower: T(-1.0), twistUpper: T(1.0), baumgarte: T(0.2))
  rArm.hasCollider = true
  rArm.shape = boxShape(vec3(T(0.14), T(0.055), T(0.055)))
  rArm.colliderOffset = transform(identityQuat[T](), vec3(T(0.15), T(0), T(0)))
  rArm.friction = T(0.6)
  discard result.addLink(rArm)

  var lThigh = defaultArtLinkDef[T](iTorso, ajSpherical, T(3.5), boxInertia(T(3.5), T(0.07), T(0.18), T(0.07)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(-0.10), T(-0.30), T(0))),
    com = vec3(T(0), T(-0.18), T(0)))
  lThigh.damping = T(0.5)
  lThigh.armature = T(0.01)
  lThigh.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(1.0), swingLimitZ: T(0.9),
    twistLower: T(-0.7), twistUpper: T(0.7), baumgarte: T(0.2))
  lThigh.hasCollider = true
  lThigh.shape = boxShape(vec3(T(0.065), T(0.17), T(0.065)))
  lThigh.colliderOffset = transform(identityQuat[T](), vec3(T(0), T(-0.18), T(0)))
  lThigh.friction = T(0.6)
  let iLThigh = result.addLink(lThigh)

  var lShin = defaultArtLinkDef[T](iLThigh, ajRevolute, T(2.5), boxInertia(T(2.5), T(0.06), T(0.18), T(0.06)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(-0.36), T(0))),
    axis = vec3(T(1), T(0), T(0)), com = vec3(T(0), T(-0.18), T(0)))
  lShin.damping = T(0.4)
  lShin.armature = T(0.01)
  lShin.limit = ArtLimitConfig[T](enabled: true, lower: T(-2.1), upper: T(0.05), baumgarte: T(0.2))
  lShin.hasCollider = true
  lShin.shape = boxShape(vec3(T(0.055), T(0.17), T(0.055)))
  lShin.colliderOffset = transform(identityQuat[T](), vec3(T(0), T(-0.18), T(0)))
  lShin.friction = T(0.6)
  discard result.addLink(lShin)

  result.finalizeArticulation()

proc solveDenseLinear[T: SomeFloat](A: seq[seq[T]]; b: seq[T]): seq[T] =
  let n = b.len
  var M = A
  var rhs = b
  for k in 0 ..< n:
    var piv = k
    var best = abs(M[k][k])
    for i in k + 1 ..< n:
      if abs(M[i][k]) > best:
        best = abs(M[i][k])
        piv = i
    if piv != k:
      swap(M[k], M[piv])
      swap(rhs[k], rhs[piv])
    for i in k + 1 ..< n:
      let f = M[i][k] / M[k][k]
      for j in k ..< n:
        M[i][j] -= f * M[k][j]
      rhs[i] -= f * rhs[k]
  result = newSeq[T](n)
  for i in countdown(n - 1, 0):
    var s = rhs[i]
    for j in i + 1 ..< n:
      s -= M[i][j] * result[j]
    result[i] = s / M[i][i]

proc runArtSuite[T: SomeFloat](precName: string) =
  let tolExact = when T is float64: T(1e-13) else: T(1e-5)

  suite "Slice 12 Articulations (" & precName & ")":

    test "ART-1: ABA <-> RNEA identity (fixed & floating branching trees)":
      let g = vec3(T(0), T(-9.81), T(0))
      var maxTauFixed = T(0)
      var maxTauFloat = T(0)
      var maxBaseFloat = T(0)
      for floating in [false, true]:
        var art = buildMixedBranchingTree[T](floating)
        var baseAcc = zeroSpatialVec[T]()
        var ddq = newSeq[T](art.nV)
        computeAba(art, g, baseAcc, ddq, dtImplicit = T(0))
        var baseForce = zeroSpatialVec[T]()
        var tauRec = newSeq[T](art.nV)
        computeRnea(art, g, baseAcc, ddq, baseForce, tauRec)
        var maxTauErr = T(0)
        for j in 0 ..< art.nV:
          maxTauErr = max(maxTauErr, abs(tauRec[j] - art.tau[j]))
        let baseErr = max(length(baseForce.ang), length(baseForce.lin))
        if floating:
          maxTauFloat = maxTauErr
          maxBaseFloat = baseErr
        else:
          maxTauFixed = maxTauErr
        check maxTauErr <= tolExact
        if floating:
          check baseErr <= tolExact
      echo fmt"  [ART-1 {precName}] fixedTauErr={float(maxTauFixed):.3e}  floatTauErr={float(maxTauFloat):.3e}  floatBaseErr={float(maxBaseFloat):.3e}"

    test "ART-2: Double pendulum & free-floating space arm conservation (RK4)":
      # 2a. 5 s Double Pendulum
      var dp = initArticulation[T](floatingBase = false)
      let L = T(1.0)
      let iRod = boxInertia(T(1.0), T(0.05), T(0.5), T(0.05))
      let p0 = dp.addLink(defaultArtLinkDef[T](-1'i32, ajRevolute, T(1.0), iRod,
        axis = vec3(T(0), T(0), T(1)), com = vec3(T(0), -L * T(0.5), T(0))))
      discard dp.addLink(defaultArtLinkDef[T](p0, ajRevolute, T(1.0), iRod,
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), -L, T(0))),
        axis = vec3(T(0), T(0), T(1)), com = vec3(T(0), -L * T(0.5), T(0))))
      dp.finalizeArticulation()
      dp.q[0] = T(1.1)
      dp.q[1] = T(-0.7)
      let g = vec3(T(0), T(-9.81), T(0))
      let em0 = computeEnergyAndMomentum(dp, g)
      let e0 = em0.ke + em0.pe
      let dtDp = T(1.0 / 240.0)
      var maxRelE = T(0)
      for _ in 0 ..< 1200: # 5 s
        stepArticulationRk4(dp, g, dtDp)
        let em = computeEnergyAndMomentum(dp, g)
        maxRelE = max(maxRelE, abs((em.ke + em.pe) - e0) / max(abs(e0), T(1)))
      let dpTol = when T is float64: T(1e-7) else: T(5e-4)
      check maxRelE <= dpTol

      # 2b. 2 s Free-Floating 3-Link Space Arm (zero gravity, zero external forces)
      var arm = initArticulation[T](floatingBase = true)
      let r0 = arm.addLink(defaultArtLinkDef[T](-1'i32, ajFixed, T(4.0), boxInertia(T(4.0), T(0.3), T(0.2), T(0.2))))
      let r1 = arm.addLink(defaultArtLinkDef[T](r0, ajSpherical, T(1.5), boxInertia(T(1.5), T(0.25), T(0.08), T(0.08)),
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.3), T(0), T(0))), com = vec3(T(0.25), T(0), T(0))))
      discard arm.addLink(defaultArtLinkDef[T](r1, ajRevolute, T(1.0), boxInertia(T(1.0), T(0.2), T(0.07), T(0.07)),
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.5), T(0), T(0))),
        axis = vec3(T(0), T(0), T(1)), com = vec3(T(0.2), T(0), T(0))))
      arm.finalizeArticulation()
      arm.baseVel = spatialVec(vec3(T(0.3), T(-0.2), T(0.4)), vec3(T(0.5), T(-0.3), T(0.2)))
      arm.dq[0] = T(0.6); arm.dq[1] = T(-0.4); arm.dq[2] = T(0.3); arm.dq[3] = T(-0.7)
      let g0 = zeroVec3[T]()
      let m0 = computeEnergyAndMomentum(arm, g0)
      var maxDP = T(0); var maxDL = T(0); var maxDE = T(0)
      let dtArm = T(1.0 / 240.0)
      for _ in 0 ..< 480: # 2 s
        stepArticulationRk4(arm, g0, dtArm)
        let m = computeEnergyAndMomentum(arm, g0)
        maxDP = max(maxDP, length(m.linearMomentum - m0.linearMomentum))
        maxDL = max(maxDL, length(m.angularMomentum - m0.angularMomentum))
        maxDE = max(maxDE, abs(m.ke - m0.ke))
      let armTol = when T is float64: T(1e-6) else: T(5e-4)
      check maxDP <= armTol
      check maxDL <= armTol
      check maxDE <= armTol
      echo fmt"  [ART-2 {precName}] dpMaxRelE={float(maxRelE):.3e}  arm(dP={float(maxDP):.3e}, dL={float(maxDL):.3e}, dE={float(maxDE):.3e})"

    test "ART-3: 10,000:1 mass-ratio 5-link chain zero stretch":
      let g = vec3(T(0), T(-9.81), T(0))
      for heavyTip in [true, false]:
        var chain = initArticulation[T](floatingBase = false)
        let L = T(0.5)
        var parent = -1'i32
        for k in 0 ..< 5:
          let m =
            if heavyTip: (if k == 4: T(1000.0) else: T(0.1))
            else: (if k == 0: T(1000.0) else: T(0.1))
          let xt = if k == 0: identitySpatialTransform[T]() else: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), -L, T(0)))
          var def = defaultArtLinkDef[T](parent, ajRevolute, m, boxInertia(m, T(0.05), L * T(0.5), T(0.05)),
            xTree = xt, axis = vec3(T(0), T(0), T(1)), com = vec3(T(0), -L * T(0.5), T(0)))
          def.damping = T(0.01)
          parent = chain.addLink(def)
        chain.finalizeArticulation()
        chain.q[0] = T(0.6)
        let dt = T(1.0 / 480.0)
        var maxSep = T(0)
        for _ in 0 ..< 960: # 2 s
          stepArticulationRk4(chain, g, dt)
          for k in 1 ..< 5:
            let pXf = linkWorldTransform(chain, k - 1)
            let cXf = linkWorldTransform(chain, k)
            let expected = pXf.translation + rotate(pXf.rotation, vec3(T(0), -L, T(0)))
            maxSep = max(maxSep, length(cXf.translation - expected))
        for k in 0 ..< chain.nQ:
          check isFinite(chain.q[k])
          check isFinite(chain.dq[k])
        let sepTol = when T is float64: T(1e-13) else: T(1e-5)
        check maxSep <= sepTol
      echo fmt"  [ART-3 {precName}] 10000:1 heavy-tip & heavy-base 2s finite, zero joint stretch verified"

    test "ART-4: Implicit PD servo stability (kp=1e5, kd=1e3 at dt=1/60)":
      var art = initArticulation[T](floatingBase = false)
      var def = defaultArtLinkDef[T](-1'i32, ajRevolute, T(2.0), boxInertia(T(2.0), T(0.5), T(0.05), T(0.05)),
        axis = vec3(T(0), T(0), T(1)), com = vec3(T(0.5), T(0), T(0)))
      def.stiffness = T(1e5)
      def.damping = T(1e3)
      def.targetPos = T(0.75)
      discard art.addLink(def)
      art.finalizeArticulation()
      let dt = T(1.0 / 60.0)
      let g = vec3(T(0), T(-9.81), T(0))
      for _ in 0 ..< 120: # 2 s
        stepArticulationSE(art, g, dt, useImplicitPd = true)
        check isFinite(art.q[0]) and isFinite(art.dq[0])
      let err = abs(art.q[0] - T(0.75))
      check err < T(1e-3)
      echo fmt"  [ART-4 {precName}] stiff PD (1e5/1e3 @ 60Hz) finalErr={float(err):.3e} rad"

    test "ART-5: O(d)/O(n) impulse propagation vs dense RNEA M^-1":
      var maxErrFixed = T(0)
      var maxErrFloat = T(0)
      var maxErrPair = T(0)
      for floating in [false, true]:
        var art = buildMixedBranchingTree[T](floating)
        # Zero velocities/gravity/damping/stiffness/fExt for pure M(q) comparison
        art.baseVel = zeroSpatialVec[T]()
        for j in 0 ..< art.nV:
          art.dq[j] = T(0)
          art.tau[j] = T(0)
        for i in 0 ..< art.links.len:
          art.fExt[i] = zeroSpatialVec[T]()
          art.links[i].damping = T(0)
          art.links[i].stiffness = T(0)

        var baseAcc = zeroSpatialVec[T]()
        var ddq = newSeq[T](art.nV)
        computeAba(art, zeroVec3[T](), baseAcc, ddq, dtImplicit = T(0))

        # Assemble dense M via RNEA unit accelerations
        let dim = art.nV + (if floating: 6 else: 0)
        let off = if floating: 6 else: 0
        var M = newSeq[seq[T]](dim)
        for r in 0 ..< dim: M[r] = newSeq[T](dim)
        for col in 0 ..< dim:
          var bA = zeroSpatialVec[T]()
          var qdd = newSeq[T](art.nV)
          if floating and col < 6:
            case col
            of 0: bA.ang.x = T(1)
            of 1: bA.ang.y = T(1)
            of 2: bA.ang.z = T(1)
            of 3: bA.lin.x = T(1)
            of 4: bA.lin.y = T(1)
            else: bA.lin.z = T(1)
          else:
            qdd[col - off] = T(1)
          var bF = zeroSpatialVec[T]()
          var tOut = newSeq[T](art.nV)
          computeRnea(art, zeroVec3[T](), bA, qdd, bF, tOut)
          if floating:
            M[0][col] = bF.ang.x; M[1][col] = bF.ang.y; M[2][col] = bF.ang.z
            M[3][col] = bF.lin.x; M[4][col] = bF.lin.y; M[5][col] = bF.lin.z
          for r in 0 ..< art.nV:
            M[r + off][col] = tOut[r]

        # Test spatial impulse on leaf link 3 and cross-branch pair (3, 5)
        let linkA = 3
        let linkB = 5
        let fA = spatialVec(vec3(T(0.4), T(-0.2), T(0.5)), vec3(T(1.1), T(-0.7), T(0.3)))
        let fB = spatialVec(vec3(T(-0.3), T(0.6), T(-0.1)), vec3(T(-0.5), T(0.9), T(0.4)))

        # Compute J_k^T f_k via RNEA with fExt[k] = -f_k, zero acc/vel
        proc genForceForLink(a: var Articulation[T]; lk: int; w: SpatialVec[T]; isFloat: bool; d, o: int): seq[T] =
          for i in 0 ..< a.links.len: a.fExt[i] = zeroSpatialVec[T]()
          a.fExt[lk] = -w
          var bF = zeroSpatialVec[T]()
          var tOut = newSeq[T](a.nV)
          let zDdq = newSeq[T](a.nV)
          computeRnea(a, zeroVec3[T](), zeroSpatialVec[T](), zDdq, bF, tOut)
          a.fExt[lk] = zeroSpatialVec[T]()
          result = newSeq[T](d)
          if isFloat:
            result[0] = bF.ang.x; result[1] = bF.ang.y; result[2] = bF.ang.z
            result[3] = bF.lin.x; result[4] = bF.lin.y; result[5] = bF.lin.z
          for r in 0 ..< a.nV: result[r + o] = tOut[r]

        let rhsA = genForceForLink(art, linkA, fA, floating, dim, off)
        let solA = solveDenseLinear(M, rhsA)
        var dotDenseA = T(0)
        for r in 0 ..< dim: dotDenseA += rhsA[r] * solA[r]
        let dvA = querySpatialImpulseResponse(art, linkA, fA)
        let dotAbaA = dot(fA, dvA)
        let errA = abs(dotAbaA - dotDenseA)
        if floating: maxErrFloat = max(maxErrFloat, errA)
        else: maxErrFixed = max(maxErrFixed, errA)
        check errA <= tolExact

        # Cross-branch pair (linkA, -fA) vs (linkB, +fB)
        let rhsB = genForceForLink(art, linkB, fB, floating, dim, off)
        var rhsPair = newSeq[T](dim)
        for r in 0 ..< dim: rhsPair[r] = rhsB[r] - rhsA[r]
        let solPair = solveDenseLinear(M, rhsPair)
        var dotDensePair = T(0)
        for r in 0 ..< dim: dotDensePair += rhsPair[r] * solPair[r]
        let dotAbaPair = queryPairSpatialInvMass(art, linkA, fA, linkB, fB)
        let errPair = abs(dotAbaPair - dotDensePair)
        maxErrPair = max(maxErrPair, errPair)
        check errPair <= tolExact

        # Check applyImpulseFullTree matches solA
        applyImpulseFullTree(art, linkA, fA)
        for j in 0 ..< art.nV:
          check abs(art.dq[j] - solA[j + off]) <= tolExact
      echo fmt"  [ART-5 {precName}] fixedErr={float(maxErrFixed):.3e}  floatErr={float(maxErrFloat):.3e}  pairErr={float(maxErrPair):.3e}"

    test "ART-6: 1-DOF & 3-DOF spherical swing-twist limit Jacobians & bounds":
      # 6a. Central finite-difference check on spherical swing/twist Jacobians
      let hEps = when T is float64: T(1e-6) else: T(1e-3)
      let jacTol = when T is float64: T(1e-8) else: T(2e-3)
      let limCfg = ArtLimitConfig[T](
        enabled: true,
        swingLimitY: T(0.6),
        swingLimitZ: T(0.8),
        twistLower: T(-0.5),
        twistUpper: T(0.5),
        baumgarte: T(0.2),
      )
      var maxSwErr = T(0)
      var maxTwErr = T(0)
      for k in 1 .. 30:
        let fk = T(k)
        let ax = normalize(vec3(sin(fk * T(1.3)), cos(fk * T(0.7)), sin(fk * T(2.1))))
        let ang = T(0.55) + T(0.7) * abs(sin(fk * T(0.9)))
        let qi = normalize(quatFromAxisAngle(ax, ang))
        let wBody = vec3(cos(fk * T(1.7)), sin(fk * T(2.3)), -cos(fk * T(0.5)))
        let ev = evalSphericalLimits(qi, limCfg, margin = T(10.0))
        if ev.nearSingularity: continue
        let qp = normalize(qi * quatFromRotationVector(wBody * hEps))
        let qm = normalize(qi * quatFromRotationVector(wBody * (-hEps)))
        if ev.swingActive:
          # ev.swingJBody = -d(C_sw)/dw_body
          let analytic = -dot(ev.swingJBody, wBody)
          let vp = evalSphericalLimits(qp, limCfg, margin = T(10.0)).swingViolation
          let vm = evalSphericalLimits(qm, limCfg, margin = T(10.0)).swingViolation
          maxSwErr = max(maxSwErr, abs(analytic - (vp - vm) / (T(2) * hEps)))
        let dp = swingTwistDecompose(stQuat(qp.x, qp.y, qp.z, qp.w))
        let dm = swingTwistDecompose(stQuat(qm.x, qm.y, qm.z, qm.w))
        let (_, tp) = swingTwistAngles(dp.swing, dp.twist)
        let (_, tm) = swingTwistAngles(dm.swing, dm.twist)
        let analyticTw = dot(ev.twistJBody, wBody)
        maxTwErr = max(maxTwErr, abs(analyticTw - (tp - tm) / (T(2) * hEps)))
      check maxSwErr <= jacTol
      check maxTwErr <= jacTol

      # 6b. Driven 1-DOF + 3-DOF joints stay within bounds <= 2e-2 rad under sustained torque
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 4
      cfg.velocityIterations = 8
      var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
      var art = initArticulation[T](floatingBase = false)
      var l0 = defaultArtLinkDef[T](-1'i32, ajRevolute, T(1.0), boxInertia(T(1.0), T(0.2), T(0.05), T(0.05)),
        axis = vec3(T(0), T(0), T(1)), com = vec3(T(0.2), T(0), T(0)))
      l0.limit = ArtLimitConfig[T](enabled: true, lower: T(-0.5), upper: T(0.5), baumgarte: T(0.3))
      l0.damping = T(0.5)
      let i0 = art.addLink(l0)
      var l1 = defaultArtLinkDef[T](i0, ajSpherical, T(1.0), boxInertia(T(1.0), T(0.2), T(0.05), T(0.05)),
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.4), T(0), T(0))), com = vec3(T(0.2), T(0), T(0)))
      l1.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(0.6), swingLimitZ: T(0.6),
        twistLower: T(-0.4), twistUpper: T(0.4), baumgarte: T(0.3))
      l1.damping = T(0.5)
      discard art.addLink(l1)
      let ah = w.addArticulation(art)
      let aIdx = w.getArticulationIdx(ah)
      w.articulations[aIdx].tau[0] = T(5.0)
      w.articulations[aIdx].tau[1] = T(3.0)
      w.articulations[aIdx].tau[2] = T(4.0)
      for _ in 0 ..< 120:
        w.step(T(1.0 / 60.0))
      let q0 = w.articulations[aIdx].q[0]
      let q1 = quat(
        w.articulations[aIdx].q[1], w.articulations[aIdx].q[2],
        w.articulations[aIdx].q[3], w.articulations[aIdx].q[4],
      )
      let dec1 = swingTwistDecompose(stQuat(q1.x, q1.y, q1.z, q1.w))
      let (swAng, twAng) = swingTwistAngles(dec1.swing, dec1.twist)
      check q0 <= T(0.5) + T(2e-2)
      check swAng <= T(0.6) + T(2e-2)
      check twAng <= T(0.4) + T(2e-2)
      echo fmt"  [ART-6 {precName}] swJacErr={float(maxSwErr):.3e}  twJacErr={float(maxTwErr):.3e}  q0={float(q0):.3f}  sw={float(swAng):.3f}  tw={float(twAng):.3f}"

    test "ART-7: Elastic floating articulation <-> maximal rigid body collision conservation":
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.enableSleeping = false
      cfg.substeps = 1
      cfg.velocityIterations = 1
      cfg.restitutionThreshold = T(0.0)
      cfg.speculativeMargin = T(0.0)
      var w = initWorld[T](cfg = cfg, initialBodyCap = 8)

      # Maximal dynamic rigid sphere at x = -0.505, moving +x at 4.0 m/s
      var bDef = defaultBodyDef[T](sphereShape(T(0.25)), btDynamic, pos = vec3(T(-0.49), T(0.08), T(0.0)), mass = T(2.0))
      bDef.linVel = vec3(T(4.0), T(0.3), T(-0.2))
      bDef.restitution = T(1.0)
      bDef.friction = T(0.0)
      bDef.linDamping = T(0.0)
      bDef.angDamping = T(0.0)
      let bh = w.createBody(bDef)

      # Floating 3-link articulation with root collider at x = 0.0 (already slightly touching sphere)
      var art = initArticulation[T](floatingBase = true, basePos = vec3(T(0.0), T(0.0), T(0.0)))
      var r0 = defaultArtLinkDef[T](-1'i32, ajFixed, T(3.0), boxInertia(T(3.0), T(0.25), T(0.25), T(0.25)))
      r0.hasCollider = true
      r0.shape = sphereShape(T(0.25))
      r0.restitution = T(1.0)
      r0.friction = T(0.0)
      let i0 = art.addLink(r0)
      let i1 = art.addLink(defaultArtLinkDef[T](i0, ajRevolute, T(1.2), boxInertia(T(1.2), T(0.2), T(0.08), T(0.08)),
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.3), T(0.1), T(0))),
        axis = vec3(T(0), T(0), T(1)), com = vec3(T(0.2), T(0), T(0))))
      discard art.addLink(defaultArtLinkDef[T](i1, ajSpherical, T(0.9), boxInertia(T(0.9), T(0.15), T(0.08), T(0.08)),
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.4), T(0), T(0))), com = vec3(T(0.15), T(0), T(0))))
      let ah = w.addArticulation(art)
      let aIdx = w.getArticulationIdx(ah)
      let bIdx = int(w.arena.denseIndex(bh))

      proc totalPLKE(world: var PhysicsWorld[T]): tuple[P, L: Vec3[T], KE: T] =
        let em = computeEnergyAndMomentum(world.articulations[aIdx], zeroVec3[T]())
        let sim = world.arena.sims[bIdx]
        let st = world.arena.states[bIdx]
        let mB = T(1) / sim.invMass
        let pB = st.linVel * mB
        let iW = inverse(sim.invInertiaWorld)
        let lB = cross(sim.pos, pB) + iW * st.angVel
        let keB = T(0.5) * mB * lengthSq(st.linVel) + T(0.5) * dot(st.angVel, iW * st.angVel)
        (em.linearMomentum + pB, em.angularMomentum + lB, em.ke + keB)

      let before = totalPLKE(w)
      let dtImp = when T is float64: T(1e-14) else: T(1e-6)
      w.step(dtImp)
      let after = totalPLKE(w)

      # Ensure collision actually occurred (body velocity changed significantly)
      check w.arena.states[bIdx].linVel.x < T(3.5)
      let dP = length(after.P - before.P)
      let dL = length(after.L - before.L)
      let dKE = abs(after.KE - before.KE)
      let consTol = when T is float64: T(1e-12) else: T(1e-4)
      check dP <= consTol
      check dL <= consTol
      check dKE <= consTol
      echo fmt"  [ART-7 {precName}] elastic impact dP={float(dP):.3e}  dL={float(dL):.3e}  dKE={float(dKE):.3e}"

    test "ART-8: 7-link floating ragdoll drop + terrain (HeightField/TriMesh) & Compound coupling":
      var cfg = defaultSolverConfig[T]()
      cfg.enableSleeping = false
      cfg.substeps = 4
      cfg.velocityIterations = 6
      var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
      w.reserveScratch(16, 128, 128)

      # Static floor box at y = 0
      var fl = defaultBodyDef[T](boxShape(vec3(T(20), T(1), T(20))), btStatic, pos = vec3(T(0), T(-1), T(0))); fl.friction = T(0.7); discard w.createBody(fl)
      # Maximal dynamic box next to ragdoll
      var bx = defaultBodyDef[T](boxShape(vec3(T(0.25), T(0.25), T(0.25))), btDynamic, pos = vec3(T(0.55), T(0.25), T(0)), mass = T(2.0)); bx.friction = T(0.6); discard w.createBody(bx)
      # Compound obstacle
      var cInputs: seq[CompoundChildInput[T]] = @[
        compoundChildInput(boxShape(vec3(T(0.4), T(0.1), T(0.4))), transform(identityQuat[T](), vec3(T(0), T(0.2), T(0))), T(2.0)),
        compoundChildInput(boxShape(vec3(T(0.1), T(0.1), T(0.1))), transform(identityQuat[T](), vec3(T(0), T(0.05), T(0))), T(1.0)),
      ]
      let cmp = buildCompoundShape(cInputs, recenterToCom = true)
      discard w.createCompoundBody(cmp, btStatic, authoringPos = vec3(T(-0.7), T(0), T(0)), friction = T(0.6))

      let ah = w.addArticulation(build7LinkRagdoll[T](vec3(T(0), T(1.2), T(0))))
      let aIdx = w.getArticulationIdx(ah)
      var maxPen = T(0)
      for _ in 0 ..< 240: # 4 s
        w.step(T(1.0 / 60.0))
        for li in 0 ..< w.articulations[aIdx].links.len:
          if not w.articulations[aIdx].links[li].hasCollider: continue
          let ab = computeAabb(w.articulations[aIdx].links[li].shape, linkColliderTransform(w.articulations[aIdx], li))
          if ab.min.y < T(0):
            maxPen = max(maxPen, -ab.min.y)
      let emEnd = computeEnergyAndMomentum(w.articulations[aIdx], cfg.gravity)
      check isFinite(emEnd.ke)
      check maxPen <= T(0.005) # <= 5 mm
      check emEnd.ke < T(1e-2)

      # Also test ragdoll drop onto HeightField and StaticTriMesh (zero NaNs, bounded height)
      var wHf = initWorld[T](cfg = cfg, initialBodyCap = 8)
      var heights = newSeq[T](9 * 9)
      for i in 0 ..< heights.len: heights[i] = T(0)
      let hf = initHeightField(9, 9, T(1.0), T(1.0), heights, vec3(T(-4), T(0), T(-4)))
      discard wHf.createHeightFieldBody(hf)
      let ahHf = wHf.addArticulation(build7LinkRagdoll[T](vec3(T(0), T(1.0), T(0))))
      for _ in 0 ..< 60:
        wHf.step(T(1.0 / 60.0))
      check isFinite(wHf.articulations[wHf.getArticulationIdx(ahHf)].basePos.y)
      check wHf.articulations[wHf.getArticulationIdx(ahHf)].basePos.y > T(-0.05)

      var wTm = initWorld[T](cfg = cfg, initialBodyCap = 8)
      let verts = @[vec3(T(-5), T(0), T(-5)), vec3(T(5), T(0), T(-5)), vec3(T(5), T(0), T(5)), vec3(T(-5), T(0), T(5))]
      let tris = @[[0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32]]
      let tm = buildStaticTriMesh(verts, tris)
      discard wTm.createStaticTriMeshBody(tm)
      let ahTm = wTm.addArticulation(build7LinkRagdoll[T](vec3(T(0), T(1.0), T(0))))
      for _ in 0 ..< 60:
        wTm.step(T(1.0 / 60.0))
      check isFinite(wTm.articulations[wTm.getArticulationIdx(ahTm)].basePos.y)
      check wTm.articulations[wTm.getArticulationIdx(ahTm)].basePos.y > T(-0.05)
      echo fmt"  [ART-8 {precName}] ragdoll maxPen={float(maxPen)*1000.0:.2f}mm  endKE={float(emEnd.ke):.3e}J (floor+HF+TriMesh+Compound ok)"

    test "ART-9: Implicit-PD contact sag resistance (< 10 mm penetration)":
      var cfg = defaultSolverConfig[T]()
      cfg.enableSleeping = false
      cfg.substeps = 4
      cfg.velocityIterations = 6
      var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
      var fl9 = defaultBodyDef[T](boxShape(vec3(T(20), T(1), T(20))), btStatic, pos = vec3(T(0), T(-1), T(0))); fl9.friction = T(0.8); discard w.createBody(fl9)

      # Stiff-PD 3-link robot leg pressing against floor under gravity
      var leg = initArticulation[T](floatingBase = false)
      let iL = boxInertia(T(2.0), T(0.25), T(0.05), T(0.05))
      var l0 = defaultArtLinkDef[T](-1'i32, ajRevolute, T(2.0), iL,
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.8), T(0))),
        axis = vec3(T(0), T(0), T(1)), com = vec3(T(0.25), T(0), T(0)))
      l0.damping = T(40.0); l0.stiffness = T(4000.0); l0.targetPos = T(-1.2)
      let i0 = leg.addLink(l0)

      var l1 = defaultArtLinkDef[T](i0, ajRevolute, T(1.5), iL,
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.5), T(0), T(0))),
        axis = vec3(T(0), T(0), T(1)), com = vec3(T(0.25), T(0), T(0)))
      l1.damping = T(30.0); l1.stiffness = T(3000.0); l1.targetPos = T(-0.6)
      let i1 = leg.addLink(l1)

      var l2 = defaultArtLinkDef[T](i1, ajRevolute, T(1.0), iL,
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.5), T(0), T(0))),
        axis = vec3(T(0), T(0), T(1)), com = vec3(T(0.25), T(0), T(0)))
      l2.damping = T(20.0); l2.stiffness = T(2000.0); l2.targetPos = T(-0.3)
      l2.hasCollider = true
      l2.shape = sphereShape(T(0.05))
      l2.colliderOffset = transform(identityQuat[T](), vec3(T(0.5), T(0), T(0)))
      l2.friction = T(0.8)
      discard leg.addLink(l2)
      leg.q[0] = T(-0.3); leg.q[1] = T(-0.2); leg.q[2] = T(-0.1)
      let ah = w.addArticulation(leg)
      let aIdx = w.getArticulationIdx(ah)

      var maxPen = T(0)
      for _ in 0 ..< 120:
        w.step(T(1.0 / 60.0))
        let ab = computeAabb(w.articulations[aIdx].links[2].shape, linkColliderTransform(w.articulations[aIdx], 2))
        if ab.min.y < T(0):
          maxPen = max(maxPen, -ab.min.y)
      check maxPen < T(0.010) # < 10 mm
      echo fmt"  [ART-9 {precName}] stiff-PD robot leg maxPen={float(maxPen)*1000.0:.2f}mm (< 10 mm)"

    test "ART-10: Bitwise determinism (step vs stepParallel T=1..8) & zero-art hash compatibility":
      proc buildScene(): PhysicsWorld[T] =
        var cfg = defaultSolverConfig[T]()
        cfg.enableSleeping = false
        cfg.substeps = 4
        result = initWorld[T](cfg = cfg, initialBodyCap = 16)
        result.reserveScratch(16, 128, 128)
        var fl10 = defaultBodyDef[T](boxShape(vec3(T(30), T(1), T(30))), btStatic, pos = vec3(T(0), T(-1), T(0))); fl10.friction = T(0.6); discard result.createBody(fl10)
        for k in 0 ..< 4:
          discard result.createBody(defaultBodyDef[T](boxShape(vec3(T(0.25), T(0.25), T(0.25))), btDynamic,
            pos = vec3(T(k) * T(1.5) - T(2.25), T(0.3), T(0.4)), mass = T(1.5)))
        for k in 0 ..< 2:
          discard result.addArticulation(build7LinkRagdoll[T](vec3(T(k) * T(2.0) - T(1.0), T(1.2), T(0))))

      var wSerial = buildScene()
      for _ in 0 ..< 30:
        wSerial.step(T(1.0 / 60.0))
      let refHash = worldStateHash(wSerial)

      for nt in [1, 2, 4, 8]:
        var wPar = buildScene()
        var pool = initForkJoinPool(nt)
        for _ in 0 ..< 30:
          wPar.stepParallel(T(1.0 / 60.0), pool)
        let hPar = worldStateHash(wPar)
        pool.shutdown()
        check hPar == refHash

      # Zero-articulation world hash check (unchanged from legacy hash)
      var wZero = initWorld[T]()
      discard wZero.createBody(defaultBodyDef[T](boxShape(vec3(T(1), T(1), T(1))), btDynamic, pos = vec3(T(0), T(2), T(0))))
      wZero.step(T(1.0 / 60.0))
      var hManual = initStateHasher()
      hManual.updateUint64(uint64(wZero.arena.len))
      for i in 0 ..< wZero.arena.len:
        hManual.update(wZero.arena.sims[i].pos)
        hManual.update(wZero.arena.sims[i].rot)
        hManual.update(wZero.arena.states[i].linVel)
        hManual.update(wZero.arena.states[i].angVel)
      check worldStateHash(wZero) == hManual.finish()
      echo fmt"  [ART-10 {precName}] step == stepParallel(T=1..8) hash={toHex(refHash, 16)}"

runArtSuite[float32]("float32")
runArtSuite[float64]("float64")
