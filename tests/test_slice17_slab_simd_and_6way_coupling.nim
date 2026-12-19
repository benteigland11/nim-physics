## Build Slice 17 Verification Suite (float32 & float64):
##   1. PBF-SLAB-1: ContigSlab normal (maxSlab=96) & forced-overflow (maxSlab=16) exactness
##                  for both ffSlab and sbSlab, plus 0-alloc steady-state overflow growth
##   2. PBF-SLAB-2: Physical equivalence (useSlabSimd=true vs false), bitwise determinism
##                  (serial == T=1 == T=2 == T=4 == T=8), and 0.00 allocs/step
##   3. RA-WS-1:    Quadruped standing convergence (warm iters=4, ws=0.95 reduces tilt >= 10x
##                  vs cold iters=4 and beats cold iters=16, with raWarmHits > 0)
##   4. RA-WS-2:    Bounce guard & exact restitution/momentum conservation (vn0 = -2.0 m/s,
##                  e = 0.75, mu = 0 skips poisoned warm-start cache: raWarmHits == 0)
##   5. SA-1:       Zero-G Soft-Articulation exact linear & angular momentum conservation
##   6. SA-2:       Gravity Soft-Articulation arm static equilibrium deflection (< 5% err)
##                  and steady-state penetration (< 0.008 m)
##   7. SA-3:       Unified 6/6 MultiPhysicsCoupler zero-alloc (-d:nimAllocStats) and
##                  bitwise determinism across serial == T=1,2,4,8

import std/[unittest, math, algorithm, strformat, strutils]
import ../src/nim_physics

proc makeBoxInertiaMat[T: SomeFloat](m: T; halfExt: Vec3[T]): Mat3[T] =
  let b = boxInertia(m, halfExt)
  mat3FromColumns(
    vec3(b.x, T(0), T(0)),
    vec3(T(0), b.y, T(0)),
    vec3(T(0), T(0), b.z),
  )

proc buildArtFromLinks[T: SomeFloat](
  links: openArray[ArtLinkDef[T]];
  floatingBase: bool;
): Articulation[T] =
  result = initArticulation[T](floatingBase = floatingBase)
  for l in links:
    discard result.addLink(l)
  result.finalizeArticulation()

proc totalArtMomentumOrigin[T: SomeFloat](art: var Articulation[T]): tuple[P, L: Vec3[T]] =
  art.forwardKinematics()
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  for l in 0 ..< art.links.len:
    let m = art.links[l].mass
    if m <= T(0): continue
    let xW = art.xWorld[l]
    let eT = transpose(xW.E)
    let wW = eT * art.v[l].ang
    let v0W = eT * art.v[l].lin
    let comOffsetW = eT * art.links[l].com
    let pCom = xW.r + comOffsetW
    let vCom = v0W + cross(wW, comOffsetW)
    P = P + vCom * m
    let iW = eT * art.links[l].inertiaCom * xW.E
    L = L + cross(pCom, vCom * m) + iW * wW
  (P, L)

proc totalSoftMomentumOrigin[T: SomeFloat](sb: SoftBody[T]): tuple[P, L: Vec3[T]] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  for i in 0 ..< sb.localPos.len:
    if sb.invMass[i] > T(0):
      let m = T(1) / sb.invMass[i]
      let pW = sb.origin + sb.localPos[i]
      P = P + sb.vel[i] * m
      L = L + cross(pW, sb.vel[i] * m)
  (P, L)

proc makeDamBreakFluid[T: SomeFloat](nx, ny, nz: int; useSlab: bool; maxSlab: int32 = 96'i32): PbfFluidSystem[T] =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.substeps = 2
  cfg.iterations = 4
  cfg.mortonSortInterval = 4
  cfg.useSlabSimd = useSlab
  cfg.slabMaxPerParticle = maxSlab
  result = initPbfFluid[T](cfg, nx * ny * nz)
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        let jx = T(((ix * 73 + iy * 31 + iz * 17) mod 11) - 5) * T(0.0005)
        let jy = T(((ix * 19 + iy * 53 + iz * 29) mod 11) - 5) * T(0.0005)
        let jz = T(((ix * 41 + iy * 13 + iz * 67) mod 11) - 5) * T(0.0005)
        let p = vec3((T(ix) + T(1.5)) * sp + jx, (T(iy) + T(1.5)) * sp + jy, (T(iz) + T(1.5)) * sp + jz)
        let v = vec3(T(0.4) * sin(T(iy) * T(0.4)), T(0), T(0.4) * cos(T(ix) * T(0.4)))
        result.addFluidParticle(p, v)
  let tank = sampleTankBoundary(
    zeroVec3[T](),
    vec3(T(nx + 4) * sp, T(ny + 4) * sp, T(nz + 4) * sp),
    sp, layers = 2, openTop = true,
  )
  result.setStaticBoundaries(tank)
  result.reserveFluidScratch(result.pos.len, tank.len, 0)

proc makeQuadruped[T: SomeFloat](): Articulation[T] =
  var links: seq[ArtLinkDef[T]] = @[]
  let torsoHe = vec3(T(0.30), T(0.08), T(0.18))
  let legHe = vec3(T(0.04), T(0.20), T(0.04))
  links.add(ArtLinkDef[T](
    parent: -1'i32, jointKind: ajFixed,
    xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
    mass: T(8.0), com: zeroVec3[T](), inertiaCom: makeBoxInertiaMat[T](T(8.0), torsoHe),
    hasCollider: true, shape: boxShape(torsoHe), colliderOffset: identityTransform[T](),
    friction: T(0.8), restitution: T(0),
  ))
  let hipOffsets = [
    vec3(T(0.24), T(-0.08), T(0.14)),
    vec3(T(0.24), T(-0.08), T(-0.14)),
    vec3(T(-0.24), T(-0.08), T(0.14)),
    vec3(T(-0.24), T(-0.08), T(-0.14)),
  ]
  for k in 0 ..< 4:
    links.add(ArtLinkDef[T](
      parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
      xTree: SpatialTransform[T](E: identity3[T](), r: hipOffsets[k]),
      mass: T(1.0), com: vec3(T(0), T(-0.20), T(0)),
      inertiaCom: makeBoxInertiaMat[T](T(1.0), legHe),
      stiffness: T(120.0), damping: T(8.0), targetPos: T(0),
      hasCollider: true, shape: boxShape(legHe),
      colliderOffset: transform(identityQuat[T](), vec3(T(0), T(-0.20), T(0))),
      friction: T(0.8), restitution: T(0),
    ))
  result = buildArtFromLinks[T](links, floatingBase = true)
  # Foot bottoms at basePos.y - 0.08 - 0.40 = basePos.y - 0.48 -> place near y=0 floor
  result.basePos = vec3(T(0), T(0.49), T(0))
  # Slight asymmetric initial pitch/roll perturbation so tilt convergence is clearly tested
  result.baseRot = normalize(quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(0.015)))
  result.forwardKinematics()

proc runQuadrupedSim[T: SomeFloat](iters: int; wsEnable: bool; wsScale: T): tuple[maxTiltDeg: float64, hits: int] =
  var w = initWorld[T](defaultSolverConfig[T]())
  let floorHe = vec3(T(5.0), T(0.5), T(5.0))
  var floorDef = defaultBodyDef(boxShape(floorHe), btStatic, pos = vec3(T(0), T(-0.5), T(0)), mass = T(0))
  floorDef.friction = T(0.8); floorDef.restitution = T(0)
  let hFloor = w.createBody(floorDef)
  var cfg = defaultMultiPhysicsConfig[T]()
  cfg.enableRigidArtContact = true
  cfg.rigidArtPgsIters = iters
  cfg.enableRigidArtWarmStart = wsEnable
  cfg.rigidArtWarmStartScale = wsScale
  cfg.rigidArtBaumgarte = T(0.2)
  cfg.rigidArtSlop = T(0.001)
  var coupler = initMultiPhysicsCoupler[T](cfg)
  var dummyF = initPbfFluid[T](defaultPbfConfig[T](T(0.1)), 16)
  coupler.registerRigid(w, dummyF, hFloor)

  var arts = @[makeQuadruped[T]()]
  let grav = vec3(T(0), T(-9.81), T(0))
  let subDt = T(1.0 / 120.0)
  var totalHits = 0
  var maxTiltRad = 0.0
  for stepIdx in 0 ..< 240:
    stepArticulationSE(arts[0], grav, subDt)
    resolveRigidArtContacts(coupler, w, arts, subDt)
    totalHits += coupler.raWarmHits
    if stepIdx >= 180:
      let upW = rotate(arts[0].baseRot, vec3(T(0), T(1), T(0)))
      let c = clamp(float64(upW.y), -1.0, 1.0)
      let tilt = arccos(c)
      if tilt > maxTiltRad: maxTiltRad = tilt
  (maxTiltRad * 180.0 / PI, totalHits)

proc runSlice17Suite[T: SomeFloat](precLabel: string) =
  let isF64 = sizeof(T) == 8

  suite "Build Slice 17 [" & precLabel & "]":

    test "PBF-SLAB-1: Normal (96) & Forced-Overflow (16) Exactness for ffSlab & sbSlab":
      for maxSlab in [96'i32, 16'i32]:
        var fSlab = makeDamBreakFluid[T](8, 8, 8, useSlab = true, maxSlab = maxSlab)
        let nf = fSlab.pos.len
        let dt = T(1.0 / 60.0)
        fSlab.step(dt)

        # Build both SoA slab and legacy CSR on identical predicted positions
        fSlab.ensureFluidScratch()
        for i in 0 ..< nf:
          fSlab.scratch.pred[i] = fSlab.pos[i]
          fSlab.scratch.predX[i] = fSlab.pos[i].x
          fSlab.scratch.predY[i] = fSlab.pos[i].y
          fSlab.scratch.predZ[i] = fSlab.pos[i].z

        fSlab.fluidGrid.rebuildFluidGridSoa(
          fSlab.scratch.predX.toOpenArray(0, nf - 1),
          fSlab.scratch.predY.toOpenArray(0, nf - 1),
          fSlab.scratch.predZ.toOpenArray(0, nf - 1),
        )
        fSlab.scratch.ffSlab.maxSlab = maxSlab
        fSlab.scratch.sbSlab.maxSlab = maxSlab
        fSlab.fluidGrid.queryFluidNeighborsSlab(
          fSlab.scratch.predX.toOpenArray(0, nf - 1),
          fSlab.scratch.predY.toOpenArray(0, nf - 1),
          fSlab.scratch.predZ.toOpenArray(0, nf - 1),
          fSlab.kernel.h, true, fSlab.scratch.ffSlab,
        )
        fSlab.staticGrid.queryFluidNeighborsSlab(
          fSlab.scratch.predX.toOpenArray(0, nf - 1),
          fSlab.scratch.predY.toOpenArray(0, nf - 1),
          fSlab.scratch.predZ.toOpenArray(0, nf - 1),
          fSlab.kernel.h, false, fSlab.scratch.sbSlab,
        )

        fSlab.fluidGrid.queryFluidNeighbors(
          fSlab.scratch.pred.toOpenArray(0, nf - 1),
          fSlab.scratch.pred.toOpenArray(0, nf - 1),
          fSlab.kernel.h, true,
          fSlab.scratch.ffCounts, fSlab.scratch.ffOff, fSlab.scratch.ffIdx,
        )
        fSlab.staticGrid.queryFluidNeighbors(
          fSlab.scratch.pred.toOpenArray(0, nf - 1),
          fSlab.staticBoundaryPos,
          fSlab.kernel.h, false,
          fSlab.scratch.sbCounts, fSlab.scratch.sbOff, fSlab.scratch.sbIdx,
        )

        var ffMis = 0; var sbMis = 0; var setMis = 0
        for i in 0 ..< nf:
          let fTot = fSlab.scratch.ffSlab.counts[i] + fSlab.scratch.ffSlab.ovCounts[i]
          let sTot = fSlab.scratch.sbSlab.counts[i] + fSlab.scratch.sbSlab.ovCounts[i]
          if fTot != fSlab.scratch.ffCounts[i]: inc ffMis
          if sTot != fSlab.scratch.sbCounts[i]: inc sbMis

          var aSet: seq[int32] = @[]
          for j in fSlab.fluidNeighbors(i): aSet.add(j)
          var bSet: seq[int32] = @[]
          for k in int(fSlab.scratch.ffOff[i]) ..< int(fSlab.scratch.ffOff[i + 1]):
            bSet.add(fSlab.scratch.ffIdx[k])
          aSet.sort(); bSet.sort()
          if aSet != bSet: inc setMis

          var saSet: seq[int32] = @[]
          let sBase = i * int(fSlab.scratch.sbSlab.maxSlab)
          for k in 0 ..< int(fSlab.scratch.sbSlab.counts[i]):
            saSet.add(fSlab.scratch.sbSlab.slab[sBase + k])
          if fSlab.scratch.sbSlab.hasOverflow:
            for e in int(fSlab.scratch.sbSlab.ovOff[i]) ..< int(fSlab.scratch.sbSlab.ovOff[i + 1]):
              saSet.add(fSlab.scratch.sbSlab.ovIdx[e])
          var sbSet: seq[int32] = @[]
          for k in int(fSlab.scratch.sbOff[i]) ..< int(fSlab.scratch.sbOff[i + 1]):
            sbSet.add(fSlab.scratch.sbIdx[k])
          saSet.sort(); sbSet.sort()
          if saSet != sbSet: inc setMis

        check ffMis == 0
        check sbMis == 0
        check setMis == 0
        if maxSlab == 96'i32:
          check not fSlab.scratch.ffSlab.hasOverflow
          check not fSlab.scratch.sbSlab.hasOverflow
        else:
          check fSlab.scratch.ffSlab.hasOverflow
          # Geometric ovIdx growth check: after warmup, steady-state forced overflow has 0 allocs
          for _ in 0 ..< 3: fSlab.step(dt)
          when defined(nimAllocStats):
            let a0 = getAllocStats()
            fSlab.step(dt)
            let a1 = getAllocStats()
            check $(a1 - a0) == "(allocCount: 0, deallocCount: 0)"

    test "PBF-SLAB-2: Physical Equivalence, Bitwise Determinism (serial==T=1,2,4,8) & Zero-Alloc":
      var fFast = makeDamBreakFluid[T](8, 8, 8, useSlab = true, maxSlab = 96'i32)
      var fLegacy = makeDamBreakFluid[T](8, 8, 8, useSlab = false, maxSlab = 96'i32)
      let dt = T(1.0 / 60.0)
      # Warmup 2 steps from identical state
      for _ in 0 ..< 2:
        fFast.step(dt)
        fLegacy.step(dt)

      # Single-step physical equivalence from identical starting state
      var fEqA = fFast
      var fEqB = fFast
      fEqB.cfg.useSlabSimd = false
      fEqA.step(dt)
      fEqB.step(dt)
      var maxPosDiff = T(0)
      for i in 0 ..< fEqA.pos.len:
        let d = length(fEqA.pos[i] - fEqB.pos[i])
        if d > maxPosDiff: maxPosDiff = d
      let tol = if isF64: T(1e-13) else: T(1e-5)
      check maxPosDiff < tol

      # Bitwise determinism: serial == T=1 == T=2 == T=4 == T=8
      var fSer = fFast
      fSer.step(dt)
      let hSer = fluidStateHash(fSer)

      for nThreads in [1, 2, 4, 8]:
        var fPar = fFast
        var pool = initForkJoinPool(nThreads)
        fPar.stepParallel(dt, pool)
        pool.shutdown()
        let hPar = fluidStateHash(fPar)
        check hPar == hSer

      echo fmt"  [PBF-SLAB-2 {precLabel}] maxPosDiff={float64(maxPosDiff):.3e} | hash={toHex(hSer, 16)}"

      # Zero steady-state heap allocations under -d:nimAllocStats
      var pool4 = initForkJoinPool(4)
      fFast.stepParallel(dt, pool4) # warmup parallel path
      when defined(nimAllocStats):
        let a0 = getAllocStats()
        fFast.step(dt)
        let a1 = getAllocStats()
        fFast.stepParallel(dt, pool4)
        let a2 = getAllocStats()
        check $(a1 - a0) == "(allocCount: 0, deallocCount: 0)"
        check $(a2 - a1) == "(allocCount: 0, deallocCount: 0)"
      pool4.shutdown()

    test "RA-WS-1: Quadruped Standing Convergence (Warm iters=4 >= 10x Tilt Reduction & Beats Cold iters=16)":
      let (tiltCold4, hitsCold4) = runQuadrupedSim[T](4, false, T(0.0))
      let (tiltCold16, _) = runQuadrupedSim[T](16, false, T(0.0))
      let (tiltWarm4, hitsWarm4) = runQuadrupedSim[T](4, true, T(0.95))
      echo fmt"  [RA-WS-1 {precLabel}] tiltCold4={tiltCold4:.4f}deg | tiltCold16={tiltCold16:.4f}deg | tiltWarm4={tiltWarm4:.4f}deg | wsHits={hitsWarm4}"
      check hitsCold4 == 0
      check hitsWarm4 > 0
      check tiltWarm4 * 10.0 <= tiltCold4 + 1e-9
      check tiltWarm4 <= tiltCold16 + 1e-6

    test "RA-WS-2: Bounce Guard & Exact Restitution / Momentum Conservation":
      var w = initWorld[T](defaultSolverConfig[T]())
      let boxHe = vec3(T(0.1), T(0.1), T(0.1))
      var rigDef = defaultBodyDef(boxShape(boxHe), btDynamic, pos = zeroVec3[T](), mass = T(2.0))
      rigDef.friction = T(0); rigDef.restitution = T(0.75); rigDef.linDamping = T(0); rigDef.angDamping = T(0)
      let hRig = w.createBody(rigDef)
      var links = @[ArtLinkDef[T](
        parent: -1'i32, jointKind: ajFixed,
        xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
        mass: T(2.0), com: zeroVec3[T](), inertiaCom: makeBoxInertiaMat[T](T(2.0), boxHe),
        hasCollider: true, shape: boxShape(boxHe), colliderOffset: identityTransform[T](),
        friction: T(0), restitution: T(0.75),
      )]
      var arts = @[buildArtFromLinks[T](links, floatingBase = true)]
      # Slightly overlapping vertically, approaching at vn0 = -2.0 m/s
      arts[0].basePos = vec3(T(0), T(0.195), T(0))
      arts[0].baseVel = spatialVec(zeroVec3[T](), vec3(T(0), T(-2.0), T(0)))
      arts[0].forwardKinematics()

      var cfg = defaultMultiPhysicsConfig[T]()
      cfg.enableRigidArtWarmStart = true
      cfg.rigidArtWarmStartScale = T(0.95)
      cfg.rigidArtRestitutionThresh = T(0.25)
      cfg.rigidArtPgsIters = 12
      var coupler = initMultiPhysicsCoupler[T](cfg)
      var dummyF = initPbfFluid[T](defaultPbfConfig[T](T(0.1)), 16)
      coupler.registerRigid(w, dummyF, hRig)

      # Poison warm-start cache with huge stored normal impulse
      coupler.raWarmPrev.add(RaWarmEntry[T](
        artIdx: 0'i32, linkIdx: 0'i32, rBindIdx: 0'i32,
        featureId: 0'u64, localOnRigid: vec3(T(0), T(0.1), T(0)),
        normal: vec3(T(0), T(-1), T(0)), jn: T(50.0), jt1: T(0), jt2: T(0),
      ))

      let dIdx = w.arena.denseIndex(hRig)
      let mRig = T(1) / w.arena.sims[dIdx].invMass
      let pRig0 = w.arena.states[dIdx].linVel * mRig
      let lRig0 = cross(w.arena.sims[dIdx].pos, pRig0) + inverse(w.arena.sims[dIdx].invInertiaWorld) * w.arena.states[dIdx].angVel
      let (pArt0, lArt0) = totalArtMomentumOrigin(arts[0])
      let pTot0 = pRig0 + pArt0
      let lTot0 = lRig0 + lArt0

      resolveRigidArtContacts(coupler, w, arts, T(1.0 / 120.0))

      check coupler.raWarmHits == 0
      let vRig1 = w.arena.states[dIdx].linVel.y
      arts[0].forwardKinematics()
      let vArt1 = arts[0].v[0].lin.y
      let eMeas = (vArt1 - vRig1) / T(2.0)

      let pRig1 = w.arena.states[dIdx].linVel * mRig
      let lRig1 = cross(w.arena.sims[dIdx].pos, pRig1) + inverse(w.arena.sims[dIdx].invInertiaWorld) * w.arena.states[dIdx].angVel
      let (pArt1, lArt1) = totalArtMomentumOrigin(arts[0])
      let dP = length((pRig1 + pArt1) - pTot0)
      let dL = length((lRig1 + lArt1) - lTot0)
      echo fmt"  [RA-WS-2 {precLabel}] wsHits={coupler.raWarmHits} | eMeas={float64(eMeas):.10f} | dP={float64(dP):.3e} | dL={float64(dL):.3e}"

      let eTol = if isF64: T(1e-10) else: T(1e-4)
      let pTol = if isF64: T(1e-13) else: T(1e-5)
      check abs(eMeas - T(0.75)) < eTol
      check dP < pTol
      check dL < pTol

    test "SA-1: Zero-G Soft-Articulation Exact Linear & Angular Momentum Conservation":
      let linkHe = vec3(T(0.15), T(0.06), T(0.15))
      var links = @[
        ArtLinkDef[T](
          parent: -1'i32, jointKind: ajFixed,
          xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
          mass: T(2.0), com: zeroVec3[T](), inertiaCom: makeBoxInertiaMat[T](T(2.0), linkHe),
          hasCollider: true, shape: boxShape(linkHe), colliderOffset: identityTransform[T](),
          friction: T(0.5), restitution: T(0.6),
        ),
        ArtLinkDef[T](
          parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
          xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.30), T(0), T(0))),
          mass: T(1.5), com: zeroVec3[T](), inertiaCom: makeBoxInertiaMat[T](T(1.5), linkHe),
          hasCollider: true, shape: boxShape(linkHe), colliderOffset: identityTransform[T](),
          friction: T(0.5), restitution: T(0.6),
        ),
      ]
      var arts = @[buildArtFromLinks[T](links, floatingBase = true)]
      arts[0].basePos = vec3(T(0), T(0), T(0))
      arts[0].baseVel = spatialVec(vec3(T(0.2), T(-0.1), T(0.3)), vec3(T(0.1), T(0.2), T(-0.1)))
      arts[0].forwardKinematics()

      # 2x2x2 tetrahedral soft cube impacting link 1 off-center
      let mesh = boxTetMesh[T](2, 2, 2, vec3(T(0.20), T(0.20), T(0.20)))
      var sb = initTetSoftBody[T](mesh, T(1000.0), T(2e4), T(0.35))
      sb.origin = vec3(T(0.35), T(0.14), T(0.05))
      sb.vertexRadius = T(0.015)
      for i in 0 ..< sb.vel.len:
        sb.vel[i] = vec3(T(-0.6), T(-1.8), T(0.4))
      var softs = @[sb]

      var cfg = defaultMultiPhysicsConfig[T]()
      cfg.enableSoftArtContact = true
      cfg.softArtPgsIters = 8
      cfg.softArtPosPushFrac = T(0) # velocity-level pure impulse conservation test
      cfg.softArtFriction = T(0.5)
      cfg.softArtRestitution = T(0.6)
      var coupler = initMultiPhysicsCoupler[T](cfg)

      let (pArt0, lArt0) = totalArtMomentumOrigin(arts[0])
      let (pSoft0, lSoft0) = totalSoftMomentumOrigin(softs[0])

      resolveSoftArtContacts(coupler, softs, arts, T(1.0 / 120.0))

      let (pArt1, lArt1) = totalArtMomentumOrigin(arts[0])
      let (pSoft1, lSoft1) = totalSoftMomentumOrigin(softs[0])
      let dP = length((pArt1 + pSoft1) - (pArt0 + pSoft0))
      let dL = length((lArt1 + lSoft1) - (lArt0 + lSoft0))
      let dvArt = length(pArt1 - pArt0)
      echo fmt"  [SA-1 {precLabel}] |dP_transfer|={float64(dvArt):.4f} | |dP|={float64(dP):.3e} | |dL|={float64(dL):.3e}"

      check dvArt > T(0.05) # confirm non-trivial impulse exchange occurred
      let tol = if isF64: T(1e-13) else: T(1e-5)
      check dP < tol
      check dL < tol

    test "SA-2: Gravity Soft-Articulation Arm Deflection & Penetration Bound":
      # Fixed-base revolute-Z arm (mass 2 kg, length 0.8 m, COM at x=0.4 m) with PD k=500, d=40
      let armHe = vec3(T(0.40), T(0.04), T(0.20))
      let armM = T(2.0)
      var links = @[ArtLinkDef[T](
        parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
        xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
        mass: armM, com: vec3(T(0.40), T(0), T(0)),
        inertiaCom: makeBoxInertiaMat[T](armM, armHe),
        stiffness: T(500.0), damping: T(40.0), targetPos: T(0),
        hasCollider: true, shape: boxShape(armHe),
        colliderOffset: transform(identityQuat[T](), vec3(T(0.40), T(0), T(0))),
        friction: T(0.5), restitution: T(0.1),
      )]
      var arts = @[buildArtFromLinks[T](links, floatingBase = false)]
      arts[0].forwardKinematics()

      # 1 kg soft cube (0.2m side, density 125 kg/m^3 -> m = 1.0 kg) dropped onto arm at x = 0.50 m
      let mesh = boxTetMesh[T](2, 2, 2, vec3(T(0.20), T(0.20), T(0.20)))
      var sb = initTetSoftBody[T](mesh, T(125.0), T(3e4), T(0.35))
      sb.origin = vec3(T(0.50), T(0.16), T(0))
      sb.vertexRadius = T(0.005)
      var softs = @[sb]

      var cfg = defaultMultiPhysicsConfig[T]()
      cfg.enableSoftArtContact = true
      cfg.softArtPgsIters = 6
      cfg.softArtPosPushFrac = T(0.8)
      cfg.softArtFriction = T(0.5)
      cfg.softArtRestitution = T(0.1)
      var coupler = initMultiPhysicsCoupler[T](cfg)

      let grav = vec3(T(0), T(-9.81), T(0))
      let subDt = T(1.0 / 120.0)
      for _ in 0 ..< 360: # 3.0 s
        stepSoftBody(softs[0], subDt, grav)
        stepArticulationSE(arts[0], grav, subDt)
        resolveSoftArtContacts(coupler, softs, arts, subDt)

      # Measure actual COM x of soft cube for exact analytical equilibrium torque
      var mSoft = 0.0; var xSoft = 0.0
      for i in 0 ..< softs[0].localPos.len:
        if softs[0].invMass[i] > T(0):
          let mv = 1.0 / float64(softs[0].invMass[i])
          mSoft += mv
          xSoft += mv * float64(softs[0].origin.x + softs[0].localPos[i].x)
      xSoft /= mSoft

      # Analytical static equilibrium: k * q = -(m_arm * g * 0.40 + m_soft * g * x_soft) * cos(q)
      let g = 9.81
      let qMeas = float64(arts[0].q[0])
      let qAnalytic = -(float64(armM) * g * 0.40 + mSoft * g * xSoft) * cos(qMeas) / 500.0
      let relErr = abs(qMeas - qAnalytic) / abs(qAnalytic)

      # Measure steady-state max penetration
      arts[0].forwardKinematics()
      let xW = arts[0].xWorld[0]
      let linkXf = transform(arts[0].qWorld[0], xW.r) * arts[0].links[0].colliderOffset
      var maxPen = 0.0
      for i in 0 ..< softs[0].localPos.len:
        let pW = softs[0].origin + softs[0].localPos[i]
        let hit = testVertexVsShape(pW, softs[0].vertexRadius, arts[0].links[0].shape, linkXf)
        if hit.hit and float64(hit.penetration) > maxPen:
          maxPen = float64(hit.penetration)

      echo fmt"  [SA-2 {precLabel}] qMeas={qMeas:.5f} rad | qAnalytic={qAnalytic:.5f} rad (err={relErr*100.0:.2f}%) | maxPen={maxPen:.5f} m"
      check relErr < 0.05
      check maxPen < 0.008

    test "SA-3: Unified 6/6 MultiPhysicsCoupler Zero-Alloc & Bitwise Determinism (serial==T=1,2,4,8)":
      proc makeUnifiedScene(): tuple[
        coupler: MultiPhysicsCoupler[T],
        f: PbfFluidSystem[T],
        w: PhysicsWorld[T],
        softs: seq[SoftBody[T]],
        arts: seq[Articulation[T]],
      ] =
        let sp = T(0.06)
        var fCfg = defaultPbfConfig[T](sp)
        fCfg.substeps = 2
        fCfg.iterations = 4
        var f = initPbfFluid[T](fCfg, 128)
        f.addFluidBox(vec3(T(0.08), T(0.08), T(0.08)), 4, 4, 4)
        let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.8), T(0.8), T(0.8)), sp, layers = 2, openTop = true)
        f.setStaticBoundaries(tank)
        f.reserveFluidScratch(f.pos.len, tank.len, 256)

        var w = initWorld[T](defaultSolverConfig[T]())
        var flDef = defaultBodyDef(boxShape(vec3(T(1.0), T(0.2), T(1.0))), btStatic, pos = vec3(T(0.4), T(-0.2), T(0.4)), mass = T(0))
        flDef.friction = T(0.6); flDef.restitution = T(0.1)
        let hFloor = w.createBody(flDef)
        var bxDef = defaultBodyDef(boxShape(vec3(T(0.07), T(0.07), T(0.07))), btDynamic, pos = vec3(T(0.32), T(0.20), T(0.30)), mass = T(1.5))
        bxDef.friction = T(0.5); bxDef.restitution = T(0.2)
        let hBox = w.createBody(bxDef)

        let mesh = boxTetMesh[T](2, 2, 2, vec3(T(0.14), T(0.14), T(0.14)))
        var sb = initTetSoftBody[T](mesh, T(400.0), T(2e4), T(0.35))
        sb.origin = vec3(T(0.46), T(0.32), T(0.32))
        sb.vertexRadius = T(0.008)
        var softs = @[sb]

        let lHe = vec3(T(0.12), T(0.05), T(0.12))
        var links = @[
          ArtLinkDef[T](
            parent: -1'i32, jointKind: ajFixed,
            xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
            mass: T(2.0), com: zeroVec3[T](), inertiaCom: makeBoxInertiaMat[T](T(2.0), lHe),
            hasCollider: true, shape: boxShape(lHe), colliderOffset: identityTransform[T](),
            friction: T(0.6), restitution: T(0.1),
          ),
          ArtLinkDef[T](
            parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
            xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.18), T(0), T(0))),
            mass: T(1.0), com: zeroVec3[T](), inertiaCom: makeBoxInertiaMat[T](T(1.0), lHe),
            stiffness: T(40.0), damping: T(4.0), targetPos: T(0),
            hasCollider: true, shape: boxShape(lHe), colliderOffset: identityTransform[T](),
            friction: T(0.6), restitution: T(0.1),
          ),
        ]
        var art = buildArtFromLinks[T](links, floatingBase = true)
        art.basePos = vec3(T(0.36), T(0.16), T(0.30))
        art.forwardKinematics()
        var arts = @[art]

        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.enableRigidSoftContact = true
        mpCfg.enableRigidArtContact = true
        mpCfg.enableRigidArtWarmStart = true
        mpCfg.enableSoftArtContact = true
        mpCfg.useArtRk4 = false
        var coupler = initMultiPhysicsCoupler[T](mpCfg)
        coupler.registerRigid(w, f, hFloor)
        coupler.registerRigid(w, f, hBox)
        coupler.registerSoft(softs[0], f)
        coupler.registerArt(arts[0], f)
        (coupler, f, w, softs, arts)

      let grav = vec3(T(0), T(-9.81), T(0))
      let dt = T(1.0 / 60.0)

      # Serial reference
      var (cSer, fSer, wSer, sSer, aSer) = makeUnifiedScene()
      for _ in 0 ..< 5:
        cSer.stepMultiPhysics(fSer, wSer, sSer, aSer, grav, dt)
      let hSer = multiPhysicsStateHash(fSer, wSer, sSer, aSer)

      # Parallel T = 1, 2, 4, 8 must match serial bitwise
      for nThreads in [1, 2, 4, 8]:
        var (cP, fP, wP, sP, aP) = makeUnifiedScene()
        var pool = initForkJoinPool(nThreads)
        for _ in 0 ..< 5:
          cP.stepMultiPhysicsParallel(fP, wP, sP, aP, grav, dt, pool)
        pool.shutdown()
        let hP = multiPhysicsStateHash(fP, wP, sP, aP)
        check hP == hSer

      echo fmt"  [SA-3 {precLabel}] 6/6 hash={toHex(hSer, 16)} (serial==T=1,2,4,8 exact)"

      # Zero steady-state heap allocations under -d:nimAllocStats
      var pool4 = initForkJoinPool(4)
      cSer.stepMultiPhysicsParallel(fSer, wSer, sSer, aSer, grav, dt, pool4) # warmup
      when defined(nimAllocStats):
        let a0 = getAllocStats()
        cSer.stepMultiPhysics(fSer, wSer, sSer, aSer, grav, dt)
        let a1 = getAllocStats()
        cSer.stepMultiPhysicsParallel(fSer, wSer, sSer, aSer, grav, dt, pool4)
        let a2 = getAllocStats()
        check $(a1 - a0) == "(allocCount: 0, deallocCount: 0)"
        check $(a2 - a1) == "(allocCount: 0, deallocCount: 0)"
      pool4.shutdown()

when isMainModule:
  runSlice17Suite[float32]("float32")
  runSlice17Suite[float64]("float64")
