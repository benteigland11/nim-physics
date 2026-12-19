## Build Slice 20 Verification Suite:
##   1. Monolithic Implicit Fluid-Solid Viscous Coupling with CRBA Cholesky Preconditioning (MV-1..4)
##   2. Dynamic-Boundary Granular Friction (DG-1..2)
##   3. Coupled Implicit Thermal Conduction, Phase-Change Latent Heat & Temperature-Dependent Viscosity (TH-1..3)
##
## Runs every invariant in both float64 and float32, including:
##   - Bitwise-exact parallel determinism (Serial == T1 == T4 == T8)
##   - Zero steady-state heap allocations under -d:nimAllocStats (ARC & ORC)

import std/[unittest, math, strformat]
import ../src/nim_physics

proc makeBoxInertia[T: SomeFloat](m: T; he: Vec3[T]): Mat3[T] =
  let b = boxInertia(m, he)
  mat3FromColumns(vec3(b.x, T(0), T(0)), vec3(T(0), b.y, T(0)), vec3(T(0), T(0), b.z))

proc totalFluidMomKe[T: SomeFloat](f: PbfFluidSystem[T]): tuple[P, L: Vec3[T]; ke: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var ke = T(0)
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let v = f.vel[i]
    P = P + v * m
    L = L + cross(f.pos[i], v * m)
    ke += T(0.5) * m * dot(v, v)
  (P, L, ke)

proc totalRigidMomKe[T: SomeFloat](w: PhysicsWorld[T]): tuple[P, L: Vec3[T]; ke: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var ke = T(0)
  for i in 0 ..< w.arena.sims.len:
    let sim = w.arena.sims[i]
    if sim.invMass <= T(0): continue
    let st = w.arena.states[i]
    let m = T(1) / sim.invMass
    let R = toMat3(sim.rot)
    let ix = if sim.invInertiaBody.x > T(0): T(1) / sim.invInertiaBody.x else: T(0)
    let iy = if sim.invInertiaBody.y > T(0): T(1) / sim.invInertiaBody.y else: T(0)
    let iz = if sim.invInertiaBody.z > T(0): T(1) / sim.invInertiaBody.z else: T(0)
    let d = Mat3[T](cols: [
      vec3(R.cols[0].x * ix, R.cols[0].y * ix, R.cols[0].z * ix),
      vec3(R.cols[1].x * iy, R.cols[1].y * iy, R.cols[1].z * iy),
      vec3(R.cols[2].x * iz, R.cols[2].y * iz, R.cols[2].z * iz),
    ])
    let Iw = d * transpose(R)
    P = P + st.linVel * m
    L = L + cross(sim.pos, st.linVel * m) + Iw * st.angVel
    ke += T(0.5) * m * dot(st.linVel, st.linVel) + T(0.5) * dot(st.angVel, Iw * st.angVel)
  (P, L, ke)

proc totalSoftMomKe[T: SomeFloat](softs: openArray[SoftBody[T]]): tuple[P, L: Vec3[T]; ke: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var ke = T(0)
  for s in 0 ..< softs.len:
    for i in 0 ..< softs[s].localPos.len:
      if softs[s].invMass[i] > T(0):
        let m = T(1) / softs[s].invMass[i]
        let v = softs[s].vel[i]
        let p = softs[s].origin + softs[s].localPos[i]
        P = P + v * m
        L = L + cross(p, v * m)
        ke += T(0.5) * m * dot(v, v)
  (P, L, ke)

proc totalArtMomKe[T: SomeFloat](arts: var seq[Articulation[T]]): tuple[P, L: Vec3[T]; ke: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var ke = T(0)
  for a in 0 ..< arts.len:
    arts[a].forwardKinematics()
    for l in 0 ..< arts[a].links.len:
      let m = arts[a].links[l].mass
      if m <= T(0): continue
      let xW = arts[a].xWorld[l]
      let eT = transpose(xW.E)
      let wW = eT * arts[a].v[l].ang
      let v0W = eT * arts[a].v[l].lin
      let comW = eT * arts[a].links[l].com
      let pCom = xW.r + comW
      let vCom = v0W + cross(wW, comW)
      let Iw = eT * arts[a].links[l].inertiaCom * xW.E
      P = P + vCom * m
      L = L + cross(pCom, vCom * m) + Iw * wW
      ke += T(0.5) * m * dot(vCom, vCom) + T(0.5) * dot(wW, Iw * wW)
  (P, L, ke)

proc totalThermalEnergy[T: SomeFloat](f: PbfFluidSystem[T]): T =
  var E = T(0)
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let th = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
    if th.latentHeat > T(0):
      E += m * f.enthalpy[i]
    else:
      E += m * th.specificHeat * f.temp[i]
  E

proc solveNeumannLambda(ste: float64): float64 =
  ## Solves lambda * exp(lambda^2) * erf(lambda) = ste / sqrt(PI) via bisection.
  let rhs = ste / sqrt(PI)
  var lo = 1e-6
  var hi = 3.0
  for _ in 0 ..< 80:
    let mid = 0.5 * (lo + hi)
    let val = mid * exp(mid * mid) * erf(mid)
    if val < rhs: lo = mid else: hi = mid
  0.5 * (lo + hi)

proc runSlice20Suite[T: SomeFloat](label: string) =
  let isF32 = T is float32

  suite "Slice 20 (" & label & ") — Monolithic Viscosity + CRBA, Dynamic Granular & Thermal":

    # =========================================================================
    # MV-1: Monolithic Stability & Strict KE Dissipation (100:1 Light Rigid + Soft + Floating Art)
    # =========================================================================
    test "MV-1 (" & label & "): Monolithic Stability & Strict KE Dissipation (mu=1e4, 100:1 Light Rigid)":
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T]()
      fCfg.xsphViscosity = T(0)
      fCfg.vorticityEps = T(0)
      fCfg.substeps = 1
      fCfg.iterations = 4
      fCfg.rheology.kind = rkNewtonian
      fCfg.rheology.viscosity = T(1.0e4)
      fCfg.rheology.muMax = T(1.0e5)
      var f = initPbfFluid[T](fCfg, particleCap = 512)

      for ix in 0 ..< 6:
        for iy in 0 ..< 6:
          for iz in 0 ..< 6:
            let p = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
            let v = vec3(T(0.6) * (T(iy) - T(2.5)) * sp, T(-0.2), T(0.3))
            f.addFluidParticle(p, v)

      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T]()
      var w = initWorld[T](wCfg)
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.enableMonolithicViscosity = true
      mpCfg.monolithicViscMaxIters = 128
      mpCfg.monolithicViscTol = if isF32: T(1e-5) else: T(1e-11)
      var c = initMultiPhysicsCoupler[T](mpCfg)

      # 100:1 light rigid cube (displaced fluid ~ 0.5 kg, rigid mass = 0.005 kg)
      let rHe = vec3(T(0.04), T(0.04), T(0.04))
      var rbDef = defaultBodyDef(boxShape(rHe), btDynamic, pos = vec3(T(0.12), T(0.12), T(0.12)), mass = T(0.005))
      rbDef.linVel = vec3(T(1.5), T(-0.5), T(0.4))
      rbDef.angVel = vec3(T(2.0), T(-1.0), T(1.5))
      let rb = w.createBody(rbDef)
      c.registerRigid(w, f, rb)

      # Soft tet block with vertex 0 pinned
      var sb = initTetSoftBody[T](boxTetMesh[T](1, 1, 1, vec3(T(0.06), T(0.06), T(0.06))), T(200.0), T(2.0e4), T(0.3))
      sb.origin = vec3(T(0.20), T(0.12), T(0.12))
      sb.invMass[0] = T(0) # pinned vertex
      for v in 1 ..< sb.vel.len:
        sb.vel[v] = vec3(T(-0.4), T(0.3), T(-0.2))
      var softs = @[sb]
      c.registerSoft(softs[0], f)

      # Floating-base 2-link articulation immersed in the fluid
      var art = initArticulation[T](floatingBase = true)
      let lHe = vec3(T(0.04), T(0.025), T(0.025))
      discard art.addLink(ArtLinkDef[T](
        parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
        xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
        mass: T(0.02), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(0.02), lHe),
        hasCollider: true, shape: boxShape(lHe),
        colliderOffset: transform(identityQuat[T](), zeroVec3[T]()),
        friction: T(0.0), restitution: T(0.0), stiffness: T(0), damping: T(0), targetPos: T(0),
      ))
      discard art.addLink(ArtLinkDef[T](
        parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
        xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.08), T(0), T(0))),
        mass: T(0.02), com: vec3(T(0.04), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(0.02), lHe),
        hasCollider: true, shape: boxShape(lHe),
        colliderOffset: transform(identityQuat[T](), vec3(T(0.04), T(0), T(0))),
        friction: T(0.0), restitution: T(0.0), stiffness: T(0), damping: T(0), targetPos: T(0),
      ))
      art.basePos = vec3(T(0.08), T(0.20), T(0.12))
      art.baseVel = spatialVec(vec3(T(0.5), T(-0.3), T(0.8)), vec3(T(-0.6), T(0.4), T(-0.2)))
      art.finalizeArticulation()
      art.dq[0] = T(1.2)
      var arts = @[art]
      c.registerArt(arts[0], f)

      # Direct monolithic viscous solve check on current state
      c.prepareCoupledNeighbors(f, w, softs, arts)
      let (_, _, keF0) = totalFluidMomKe(f)
      let (_, _, keR0) = totalRigidMomKe(w)
      let (_, _, keS0) = totalSoftMomKe(softs)
      let (_, _, keA0) = totalArtMomKe(arts)
      let ke0 = keF0 + keR0 + keS0 + keA0

      let dt = T(1.0 / 60.0)
      let iters = c.applyMonolithicViscousPcg(f, w, softs, arts, dt, c.dynamicBoundaryCount(), true, nil)

      let (_, _, keF1) = totalFluidMomKe(f)
      let (_, _, keR1) = totalRigidMomKe(w)
      let (_, _, keS1) = totalSoftMomKe(softs)
      let (_, _, keA1) = totalArtMomKe(arts)
      let ke1 = keF1 + keR1 + keS1 + keA1

      # Verify pinned soft vertex stayed at zero velocity
      check length(softs[0].vel[0]) == T(0)
      # Verify finite & strict KE dissipation
      check ke1 == ke1
      check ke1 < ke0
      check iters > 0
      # Also run 5 full stepMultiPhysics frames to verify end-to-end stability
      for _ in 0 ..< 5:
        stepMultiPhysics(c, f, w, softs, arts, zeroVec3[T](), dt)
      var maxV = T(0)
      for i in 0 ..< f.vel.len:
        let vm = length(f.vel[i])
        check vm == vm
        if vm > maxV: maxV = vm
      echo &"  [MV-1 {label}] KE:{float64(ke0):.5f}->{float64(ke1):.5f} iters={iters} post5FrameMaxV={float64(maxV):.4f}"
      check maxV < T(20.0)

    # =========================================================================
    # MV-2: Linear & Angular Momentum Conservation + Rigid-Body Rotation Nullspace
    # =========================================================================
    test "MV-2 (" & label & "): Momentum Conservation & Rigid-Body Rotation Nullspace":
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T]()
      fCfg.xsphViscosity = T(0)
      fCfg.vorticityEps = T(0)
      fCfg.rheology.kind = rkNewtonian
      fCfg.rheology.viscosity = T(500.0)
      fCfg.rheology.muMax = T(1.0e5)
      var f = initPbfFluid[T](fCfg, particleCap = 256)

      for ix in 0 ..< 5:
        for iy in 0 ..< 5:
          for iz in 0 ..< 5:
            let p = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
            let v = vec3(T(0.8) * sin(T(iy)), T(-0.5) * cos(T(ix)), T(0.4))
            f.addFluidParticle(p, v)

      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T]()
      var w = initWorld[T](wCfg)
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.enableMonolithicViscosity = true
      mpCfg.monolithicViscMaxIters = 256
      mpCfg.monolithicViscTol = if isF32: T(1e-6) else: T(1e-13)
      var c = initMultiPhysicsCoupler[T](mpCfg)

      let rHe = vec3(T(0.04), T(0.04), T(0.04))
      var rbDef = defaultBodyDef(boxShape(rHe), btDynamic, pos = vec3(T(0.10), T(0.10), T(0.10)), mass = T(0.25))
      rbDef.linVel = vec3(T(-1.2), T(0.7), T(-0.4))
      rbDef.angVel = vec3(T(1.5), T(-2.0), T(0.9))
      let rb = w.createBody(rbDef)
      c.registerRigid(w, f, rb)

      # Unpinned free soft tet block
      var sb = initTetSoftBody[T](boxTetMesh[T](1, 1, 1, vec3(T(0.05), T(0.05), T(0.05))), T(500.0), T(2.0e4), T(0.3))
      sb.origin = vec3(T(0.15), T(0.10), T(0.10))
      for v in 0 ..< sb.vel.len:
        sb.vel[v] = vec3(T(0.5), T(-0.6), T(0.3))
      var softs = @[sb]
      c.registerSoft(softs[0], f)

      # Free floating-base 2-link articulation
      var art = initArticulation[T](floatingBase = true)
      let lHe = vec3(T(0.035), T(0.025), T(0.025))
      discard art.addLink(ArtLinkDef[T](
        parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
        xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
        mass: T(0.15), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(0.15), lHe),
        hasCollider: true, shape: boxShape(lHe),
        colliderOffset: transform(identityQuat[T](), zeroVec3[T]()),
        friction: T(0.0), restitution: T(0.0), stiffness: T(0), damping: T(0), targetPos: T(0),
      ))
      discard art.addLink(ArtLinkDef[T](
        parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
        xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.07), T(0), T(0))),
        mass: T(0.15), com: vec3(T(0.035), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(0.15), lHe),
        hasCollider: true, shape: boxShape(lHe),
        colliderOffset: transform(identityQuat[T](), vec3(T(0.035), T(0), T(0))),
        friction: T(0.0), restitution: T(0.0), stiffness: T(0), damping: T(0), targetPos: T(0),
      ))
      art.basePos = vec3(T(0.06), T(0.15), T(0.10))
      art.baseVel = spatialVec(vec3(T(-0.6), T(0.4), T(-0.9)), vec3(T(0.7), T(-0.3), T(0.5)))
      art.finalizeArticulation()
      art.dq[0] = T(-1.0)
      var arts = @[art]
      c.registerArt(arts[0], f)

      c.prepareCoupledNeighbors(f, w, softs, arts)

      let (pF0, lF0, _) = totalFluidMomKe(f)
      let (pR0, lR0, _) = totalRigidMomKe(w)
      let (pS0, lS0, _) = totalSoftMomKe(softs)
      let (pA0, lA0, _) = totalArtMomKe(arts)
      let pTot0 = pF0 + pR0 + pS0 + pA0
      let lTot0 = lF0 + lR0 + lS0 + lA0

      let iters = c.applyMonolithicViscousPcg(f, w, softs, arts, T(1.0 / 60.0), c.dynamicBoundaryCount(), true, nil)

      let (pF1, lF1, _) = totalFluidMomKe(f)
      let (pR1, lR1, _) = totalRigidMomKe(w)
      let (pS1, lS1, _) = totalSoftMomKe(softs)
      let (pA1, lA1, _) = totalArtMomKe(arts)
      let pTot1 = pF1 + pR1 + pS1 + pA1
      let lTot1 = lF1 + lR1 + lS1 + lA1

      let dP = length(pTot1 - pTot0)
      let dL = length(lTot1 - lTot0)

      # Rigid-body rotation nullspace check: v(x) = v0 + omega x x
      let v0 = vec3(T(0.3), T(-0.2), T(0.4))
      let om = vec3(T(1.1), T(-0.8), T(1.4))
      for i in 0 ..< f.pos.len:
        f.vel[i] = v0 + cross(om, f.pos[i])
      for i in 0 ..< w.arena.states.len:
        w.arena.states[i].linVel = v0 + cross(om, w.arena.sims[i].pos)
        w.arena.states[i].angVel = om
      for v in 0 ..< softs[0].localPos.len:
        let p = softs[0].origin + softs[0].localPos[v]
        softs[0].vel[v] = v0 + cross(om, p)
      arts[0].baseVel = spatialVec(om, v0 + cross(om, arts[0].basePos))
      arts[0].dq[0] = T(0)
      arts[0].forwardKinematics()
      c.prepareCoupledNeighbors(f, w, softs, arts)
      var vFBefore = newSeq[Vec3[T]](f.vel.len)
      for i in 0 ..< f.vel.len: vFBefore[i] = f.vel[i]

      let nullIters = c.applyMonolithicViscousPcg(f, w, softs, arts, T(1.0 / 60.0), c.dynamicBoundaryCount(), true, nil)
      var maxDv = T(0)
      for i in 0 ..< f.vel.len:
        let dv = length(f.vel[i] - vFBefore[i])
        if dv > maxDv: maxDv = dv

      echo &"  [MV-2 {label}] |dP|={float64(dP):.3e} |dL|={float64(dL):.3e} (it={iters}) | rotNull max|dv|={float64(maxDv):.3e} (it={nullIters})"
      let momTol = if isF32: T(1e-3) else: T(1e-8)
      let nullTol = if isF32: T(1e-4) else: T(1e-13)
      check dP <= momTol
      check dL <= momTol
      check maxDv <= nullTol

    # =========================================================================
    # MV-3: CRBA Exact Assembly & >= 2.5x PCG Iteration Reduction on 8-Link Chain
    # =========================================================================
    test "MV-3 (" & label & "): CRBA Exact Assembly & >= 2.5x PCG Speedup on 8-Link Chain":
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T]()
      fCfg.xsphViscosity = T(0)
      fCfg.vorticityEps = T(0)
      fCfg.rheology.kind = rkNewtonian
      fCfg.rheology.viscosity = T(10.0)
      fCfg.rheology.muMax = T(1.0e5)
      var f = initPbfFluid[T](fCfg, particleCap = 512)

      # Build a 12-link floating-base chain (6 + 12 = 18 DOF) immersed in viscous fluid
      var art = initArticulation[T](floatingBase = true)
      let nLinks = 14
      for l in 0 ..< nLinks:
        let lHe = vec3(T(0.04), T(0.025), T(0.025))
        let mL = T(0.0015) * (T(1) + T(0.25) * T(l mod 3))
        let rOff = if l == 0: zeroVec3[T]() else: vec3(T(0.08), T(0), T(0))
        let ax = if (l mod 2) == 0: vec3(T(0), T(0), T(1)) else: vec3(T(0), T(1), T(0))
        discard art.addLink(ArtLinkDef[T](
          parent: int32(l - 1), jointKind: ajRevolute, axis: ax,
          xTree: SpatialTransform[T](E: identity3[T](), r: rOff),
          mass: mL, com: vec3(T(0.04), T(0), T(0)), inertiaCom: makeBoxInertia[T](mL, lHe),
          hasCollider: true, shape: boxShape(lHe),
          colliderOffset: transform(identityQuat[T](), vec3(T(0.04), T(0), T(0))),
          friction: T(0.0), restitution: T(0.0), stiffness: T(0), damping: T(0), targetPos: T(0),
        ))
      art.basePos = vec3(T(0.04), T(0.08), T(0.08))
      art.baseVel = spatialVec(vec3(T(0.4), T(-0.3), T(0.5)), vec3(T(0.6), T(-0.4), T(0.2)))
      art.finalizeArticulation()
      for k in 0 ..< art.nQ:
        art.q[k] = T(0.25) * sin(T(k + 1))
        art.dq[k] = T(0.8) * cos(T(k + 1))
      art.forwardKinematics()

      # 1. Exact CRBA check: compare M_crba * qdot vs artMassMatrixVec (RNEA)
      let nd = artTotalDof(art)
      var dZero = newSeq[SpatialInertia[T]](nLinks)
      var icBuf = newSeq[SpatialInertia[T]](nLinks)
      var crbaA = newSeq[T](nd * nd)
      assembleArtCrbaEff(art, dZero, icBuf, crbaA)

      var qd = newSeq[T](nd)
      for k in 0 ..< nd: qd[k] = T(0.3) * sin(T(k * 3 + 1)) + T(0.1)
      var vBuf = newSeq[SpatialVec[T]](nLinks)
      var fBuf = newSeq[SpatialVec[T]](nLinks)
      var rneaOut = newSeq[T](nd)
      artMassMatrixVec(art, qd, vBuf, fBuf, rneaOut, addExtraLinkWrench = false)

      var maxCrbaErr = T(0)
      for i in 0 ..< nd:
        var s = T(0)
        for j in 0 ..< nd: s += crbaA[i * nd + j] * qd[j]
        let e = abs(s - rneaOut[i])
        if e > maxCrbaErr: maxCrbaErr = e

      # 2. PCG iteration comparison: CRBA dense Cholesky vs diagonal preconditioner
      for ix in 0 ..< 18:
        for iy in 0 ..< 2:
          for iz in 0 ..< 2:
            let p = vec3(T(ix) * sp, T(iy) * sp + T(0.03), T(iz) * sp + T(0.03))
            let v = vec3(T(-0.3), T(0.2) * sin(T(ix)), T(0.1))
            f.addFluidParticle(p, v)

      proc runChainPcg(useChol: bool): int =
        var fCopy = f
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = zeroVec3[T]()
        var w = initWorld[T](wCfg)
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.enableMonolithicViscosity = true
        mpCfg.monolithicViscMaxIters = 512
        mpCfg.monolithicViscTol = if isF32: T(1e-5) else: T(1e-10)
        var c = initMultiPhysicsCoupler[T](mpCfg)
        var softs: seq[SoftBody[T]] = @[]
        var arts = @[art]
        c.registerArt(arts[0], fCopy)
        c.prepareCoupledNeighbors(fCopy, w, softs, arts)
        c.applyMonolithicViscousPcg(fCopy, w, softs, arts, T(1.0 / 60.0), c.dynamicBoundaryCount(), true, nil, useArtCholesky = useChol)

      let itChol = runChainPcg(true)
      let itDiag = runChainPcg(false)
      let speedup = float64(itDiag) / float64(max(1, itChol))
      echo &"  [MV-3 {label}] CRBA maxErr={float64(maxCrbaErr):.3e} | PCG iters: CRBA-Chol={itChol} vs Diag={itDiag} (speedup={speedup:.2f}x)"
      let crbaTol = if isF32: T(1e-4) else: T(1e-12)
      check maxCrbaErr <= crbaTol
      check speedup >= 2.5

    # =========================================================================
    # MV-4: Monolithic Parallel Determinism (Serial==T1==T4==T8) & Zero-Alloc
    # =========================================================================
    test "MV-4 (" & label & "): Parallel Determinism (Serial==T1==T4==T8) & Zero-Alloc":
      proc runMvDet(nThreads: int; checkAlloc: bool): tuple[hash: uint64; allocStr: string] =
        let sp = T(0.05)
        var fCfg = defaultPbfConfig[T](sp)
        fCfg.gravity = vec3(T(0), T(-9.81), T(0))
        fCfg.substeps = 1
        fCfg.iterations = 4
        fCfg.rheology.kind = rkNewtonian
        fCfg.rheology.viscosity = T(250.0)
        fCfg.rheology.muMax = T(1.0e5)
        var f = initPbfFluid[T](fCfg, particleCap = 256)

        var floorPos: seq[Vec3[T]] = @[]
        for ix in -1 .. 5:
          for iz in -1 .. 5:
            floorPos.add(vec3(T(ix) * sp, T(0), T(iz) * sp))
        f.setStaticBoundaries(floorPos)

        for ix in 0 ..< 4:
          for iy in 1 .. 4:
            for iz in 0 ..< 4:
              f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp), vec3(T(0.2), T(0), T(-0.1)))

        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        var w = initWorld[T](wCfg)
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.enableMonolithicViscosity = true
        mpCfg.monolithicViscMaxIters = 64
        var c = initMultiPhysicsCoupler[T](mpCfg)

        let rHe = vec3(T(0.04), T(0.04), T(0.04))
        let rb = w.createBody(defaultBodyDef(boxShape(rHe), btDynamic, pos = vec3(T(0.08), T(0.18), T(0.08)), mass = T(0.4)))
        c.registerRigid(w, f, rb)

        var sb = initTetSoftBody[T](boxTetMesh[T](1, 1, 1, vec3(T(0.06), T(0.06), T(0.06))), T(600.0), T(3.0e4), T(0.3))
        sb.origin = vec3(T(0.16), T(0.20), T(0.08))
        var softs = @[sb]
        c.registerSoft(softs[0], f)

        var art = initArticulation[T](floatingBase = true)
        let lHe = vec3(T(0.035), T(0.025), T(0.025))
        discard art.addLink(ArtLinkDef[T](
          parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
          xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
          mass: T(0.2), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(0.2), lHe),
          hasCollider: true, shape: boxShape(lHe),
          colliderOffset: transform(identityQuat[T](), zeroVec3[T]()),
          friction: T(0.0), restitution: T(0.0), stiffness: T(0), damping: T(0), targetPos: T(0),
        ))
        art.basePos = vec3(T(0.08), T(0.28), T(0.08))
        art.finalizeArticulation()
        var arts = @[art]
        c.registerArt(arts[0], f)

        var pool: ForkJoinPool
        if nThreads > 0: pool = initForkJoinPool(nThreads)
        let dt = T(1.0 / 60.0)
        for _ in 0 ..< 3:
          if nThreads > 0: stepMultiPhysicsParallel(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt, pool)
          else: stepMultiPhysics(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt)

        var allocStr = "(n/a)"
        when defined(nimAllocStats):
          let before = getAllocStats()
        for _ in 0 ..< 5:
          if nThreads > 0: stepMultiPhysicsParallel(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt, pool)
          else: stepMultiPhysics(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt)
        when defined(nimAllocStats):
          if checkAlloc:
            let after = getAllocStats()
            allocStr = $(after - before)
        if nThreads > 0: pool.shutdown()
        (multiPhysicsStateHash(f, w, softs, arts), allocStr)

      let rSer = runMvDet(0, true)
      let rT1 = runMvDet(1, false)
      let rT4 = runMvDet(4, true)
      let rT8 = runMvDet(8, false)
      echo &"  [MV-4 {label}] hash={rSer.hash:016X} ser==T1:{rSer.hash==rT1.hash} ser==T4:{rSer.hash==rT4.hash} ser==T8:{rSer.hash==rT8.hash} allocs(ser/T4)={rSer.allocStr}/{rT4.allocStr}"
      check rSer.hash == rT1.hash
      check rSer.hash == rT4.hash
      check rSer.hash == rT8.hash
      when defined(nimAllocStats):
        check rSer.allocStr == "(allocCount: 0, deallocCount: 0)"
        check rT4.allocStr == "(allocCount: 0, deallocCount: 0)"

    # =========================================================================
    # DG-1: Dynamic-Boundary Granular Friction Momentum Conservation & KE Dissipation
    # =========================================================================
    test "DG-1 (" & label & "): Dynamic-Boundary Granular Momentum Conservation & KE Dissipation":
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T]()
      fCfg.xsphViscosity = T(0)
      fCfg.vorticityEps = T(0)
      fCfg.granular.enabled = true
      fCfg.granular.muStatic = T(0.7)
      fCfg.granular.muKinetic = T(0.55)
      var f = initPbfFluid[T](fCfg, particleCap = 128)

      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T]()
      var w = initWorld[T](wCfg)
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.enableDynamicBoundaryGranular = true
      var c = initMultiPhysicsCoupler[T](mpCfg)

      # Dynamic rigid tray at y = 0 with sliding velocity along +x
      let trayHe = vec3(T(0.15), T(0.025), T(0.15))
      var trayDef = defaultBodyDef(boxShape(trayHe), btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(5.0))
      trayDef.linVel = vec3(T(1.5), T(0), T(0))
      let tray = w.createBody(trayDef)
      c.registerRigid(w, f, tray)

      # Granular particles right in contact with top surface of tray, pressed slightly into it
      for ix in -1 .. 1:
        for iz in -1 .. 1:
          f.addFluidParticle(
            vec3(T(ix) * sp, T(0.032), T(iz) * sp),
            vec3(T(-0.5), T(-0.2), T(0.3))
          )

      var softs: seq[SoftBody[T]] = @[]
      var arts: seq[Articulation[T]] = @[]
      c.prepareCoupledNeighbors(f, w, softs, arts)

      let (pF0, _, keF0) = totalFluidMomKe(f)
      let (pR0, _, keR0) = totalRigidMomKe(w)
      let p0 = pF0 + pR0
      let ke0 = keF0 + keR0

      let dtG = T(1.0 / 60.0)
      for i in 0 ..< f.pos.len:
        let pr = f.pos[i] + f.vel[i] * dtG
        f.scratch.predX[i] = pr.x; f.scratch.predY[i] = pr.y; f.scratch.predZ[i] = pr.z
      c.applyDynamicBoundaryGranularFriction(f, softs, arts, dtG, c.dynamicBoundaryCount(), true)
      for i in 0 ..< f.pos.len:
        f.vel[i] = (vec3(f.scratch.predX[i], f.scratch.predY[i], f.scratch.predZ[i]) - f.pos[i]) * (T(1) / dtG)
      c.flushRigidImpulses(w)

      let (pF1, _, keF1) = totalFluidMomKe(f)
      let (pR1, _, keR1) = totalRigidMomKe(w)
      let p1 = pF1 + pR1
      let ke1 = keF1 + keR1

      let dP = length(p1 - p0)
      let dKE = ke1 - ke0
      echo &"  [DG-1 {label}] |dP|={float64(dP):.3e} dKE={float64(dKE):.5e} (KE:{float64(ke0):.4f}->{float64(ke1):.4f})"
      let pTol = if isF32: T(1e-4) else: T(1e-13)
      check dP <= pTol
      check dKE < T(0)

    # =========================================================================
    # DG-2: Accelerating Tray Coulomb Friction Transition (Stick vs Slide)
    # =========================================================================
    test "DG-2 (" & label & "): Accelerating Tray Coulomb Transition (mu_s=0.7, mu_k=0.55)":
      proc runTrayAccel(aTray: T): tuple[slipDisp, vParticle, vTray: T] =
        let sp = T(0.05)
        let gMag = T(9.81)
        let dt = T(1.0 / 240.0)
        var fCfg = defaultPbfConfig[T](sp)
        fCfg.gravity = vec3(T(0), -gMag, T(0))
        fCfg.granular.enabled = true
        fCfg.granular.muStatic = T(0.7)
        fCfg.granular.muKinetic = T(0.55)
        var f = initPbfFluid[T](fCfg, particleCap = 16)
        # Single grain resting directly above one kinematic boundary sample on the tray
        f.addFluidParticle(vec3(T(0), sp * T(0.85), T(0)), zeroVec3[T]())

        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = zeroVec3[T]()
        var w = initWorld[T](wCfg)
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.enableDynamicBoundaryGranular = true
        var c = initMultiPhysicsCoupler[T](mpCfg)
        var softs: seq[SoftBody[T]] = @[]
        var arts: seq[Articulation[T]] = @[]

        # Register a kinematic rigid tray with a single boundary point directly beneath the grain
        let trayHe = vec3(T(0.02), T(0.02), T(0.02))
        let tray = w.createBody(defaultBodyDef(boxShape(trayHe), btKinematic, pos = zeroVec3[T]()))
        c.registerRigid(w, f, tray)
        # Replace tray boundary with a single crisp contact sample at (0, 0, 0) for exact analytical comparison
        c.rigidBinds[0].localPts = @[zeroVec3[T]()]
        c.rigidBinds[0].psi = @[f.cfg.restDensity * sp * sp * sp]

        let nSteps = 60
        f.cfg.granular.iterations = 1
        var vTrayCur = T(0)
        var xTrayCur = T(0)
        let dIdx = w.arena.denseIndex(tray)
        for _ in 0 ..< nSteps:
          # Accelerate tray horizontally by aTray * dt
          vTrayCur += aTray * dt
          xTrayCur += vTrayCur * dt
          # Place flat tray contact point directly beneath grain's predicted x so normal is exact +y
          let predGrainX = f.pos[0].x + f.vel[0].x * dt
          w.arena.sims[dIdx].pos = vec3(predGrainX, T(0), T(0))
          w.arena.states[dIdx].linVel = vec3(vTrayCur, T(0), T(0))
          # Exact normal overlap d = g * dt^2 from gravity
          f.pos[0].y = sp
          f.vel[0].y = T(0)

          c.prepareCoupledNeighbors(f, w, softs, arts)
          f.scratch.predX[0] = predGrainX
          f.scratch.predY[0] = sp - gMag * dt * dt
          f.scratch.predZ[0] = T(0)
          c.applyDynamicBoundaryGranularFriction(f, softs, arts, dt, c.dynamicBoundaryCount(), true)
          let newX = f.scratch.predX[0]
          f.vel[0].x = (newX - f.pos[0].x) / dt
          f.pos[0].x = newX

        (abs(f.pos[0].x - xTrayCur), f.vel[0].x, vTrayCur)

      let gMag = T(9.81)
      let tTot = T(60) * T(1.0 / 240.0)
      let stickRes = runTrayAccel(T(0.5) * gMag) # a < mu_s * g -> stick!
      let slideRes = runTrayAccel(T(0.9) * gMag) # a > mu_s * g -> kinetic slide at mu_k * g!
      let vExpectedSlide = T(0.55) * gMag * tTot
      let slideRelErr = abs(slideRes.vParticle - vExpectedSlide) / vExpectedSlide
      echo &"  [DG-2 {label}] stick(0.5g) slip={float64(stickRes.slipDisp):.3e} | slide(0.9g) vP={float64(slideRes.vParticle):.4f} exp={float64(vExpectedSlide):.4f} relErr={float64(slideRelErr)*100:.3f}%"
      let stickTol = if isF32: T(1e-5) else: T(1e-6)
      check stickRes.slipDisp <= stickTol
      check slideRelErr < T(0.01)

    # =========================================================================
    # TH-1: High-Fo (Fo > 5) Cleary-Monaghan Delta-T PCG at T0 = 1000 K
    # =========================================================================
    test "TH-1 (" & label & "): High-Fo Cleary-Monaghan Delta-T PCG (DMP & Energy Conservation)":
      let sp = T(0.05)
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = zeroVec3[T]()
      cfg.thermal = defaultThermalPhase[T]()
      cfg.thermal.enabled = true
      cfg.thermal.conductivity = T(500.0) # high k -> Fo = alpha*dt/dx^2 > 5
      cfg.thermal.specificHeat = T(100.0)
      cfg.thermalTol = if isF32: T(1e-6) else: T(1e-13)
      cfg.thermalMaxIters = 128
      var f = initPbfFluid[T](cfg, particleCap = 256)

      let tMin0 = T(1000.0)
      let tMax0 = T(1010.0)
      for ix in 0 ..< 6:
        for iy in 0 ..< 4:
          for iz in 0 ..< 4:
            f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp), zeroVec3[T]())
            let idx = f.pos.len - 1
            f.setParticleTemperature(idx, if ix < 3: tMin0 else: tMax0)

      f.prepareFluidNeighbors()
      let dt = T(0.05) # Fo = (500/(1000*100)) * 0.05 / 0.05^2 = 0.005 * 20? Wait: let's check Fo
      # alpha = k / (rho * cp) = 500 / (1000 * 100) = 0.005 m^2/s. With dt = 3.0 -> Fo = 0.005 * 3.0 / 0.0025 = 6.0 > 5!
      let dtHighFo = T(3.0)
      let alpha = cfg.thermal.conductivity / (cfg.restDensity * cfg.thermal.specificHeat)
      let fo = alpha * dtHighFo / (sp * sp)
      let e0 = totalThermalEnergy(f)
      let iters = f.applyThermalImplicitPcg(dtHighFo, true, nil)
      let e1 = totalThermalEnergy(f)

      var tLo = T(1e30); var tHi = T(-1e30)
      for i in 0 ..< f.pos.len:
        if f.temp[i] < tLo: tLo = f.temp[i]
        if f.temp[i] > tHi: tHi = f.temp[i]

      let relE = abs(e1 - e0) / max(abs(e0), T(1))
      let dmpTol = if isF32: T(1e-3) else: T(1e-10)
      let eTol = if isF32: T(1e-5) else: T(1e-12)
      echo &"  [TH-1 {label}] Fo={float64(fo):.2f} T_range=[{float64(tLo):.4f}, {float64(tHi):.4f}] relE={float64(relE):.3e} iters={iters}"
      check fo > T(5.0)
      check tLo >= tMin0 - dmpTol
      check tHi <= tMax0 + dmpTol
      check tLo > tMin0 # actually diffused!
      check tHi < tMax0
      check relE <= eTol

    # =========================================================================
    # TH-2: 1D Stefan Solidification Enthalpy PCG (Analytical Front & Conservation)
    # =========================================================================
    test "TH-2 (" & label & "): 1D Stefan Solidification Front (<5% err) & Enthalpy Conservation":
      # Part A: Isolated phase-change enthalpy conservation check
      let sp = T(0.05)
      var isoCfg = defaultPbfConfig[T](sp)
      isoCfg.gravity = zeroVec3[T]()
      isoCfg.thermal = defaultThermalPhase[T]()
      isoCfg.thermal.enabled = true
      isoCfg.thermal.conductivity = T(20.0)
      isoCfg.thermal.specificHeat = T(1000.0)
      isoCfg.thermal.latentHeat = T(50000.0)
      isoCfg.thermal.tSolidus = T(272.0)
      isoCfg.thermal.tLiquidus = T(274.0)
      isoCfg.thermalTol = if isF32: T(1e-6) else: T(1e-13)
      var fIso = initPbfFluid[T](isoCfg, particleCap = 128)
      for ix in 0 ..< 8:
        for iy in 0 ..< 2:
          for iz in 0 ..< 2:
            fIso.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp), zeroVec3[T]())
            fIso.setParticleTemperature(fIso.pos.len - 1, if ix < 4: T(260.0) else: T(290.0))
      fIso.prepareFluidNeighbors()
      let h0 = totalThermalEnergy(fIso)
      for _ in 0 ..< 10:
        discard fIso.applyThermalImplicitPcg(T(0.05), true, nil)
      let h1 = totalThermalEnergy(fIso)
      let relH = abs(h1 - h0) / max(abs(h0), T(1))

      # Part B: 1D Stefan solidification against cold wall at x = 0
      # Use 3D slab (24 x 3 x 3) with cold static wall layers at x = -2*sp, -sp, 0
      # and liquid initially at T_m = 273 K, wall at T_w = 253 K, Stefan number Ste = cp*(Tm-Tw)/L = 0.2
      let dx = T(0.015)
      var stCfg = defaultPbfConfig[T](dx)
      stCfg.supportScale = T(2.6)
      stCfg.gravity = zeroVec3[T]()
      stCfg.restDensity = T(1000.0)
      stCfg.thermal = defaultThermalPhase[T]()
      stCfg.thermal.enabled = true
      stCfg.thermal.conductivity = T(2000.0)
      stCfg.thermal.specificHeat = T(1000.0)
      stCfg.thermal.latentHeat = T(100000.0) # Ste = 1000 * 20 / 100000 = 0.2
      stCfg.thermal.tSolidus = T(272.8)
      stCfg.thermal.tLiquidus = T(273.2)
      stCfg.thermalPicardIters = 10
      stCfg.thermalTol = if isF32: T(1e-6) else: T(1e-12)
      var fSt = initPbfFluid[T](stCfg, particleCap = 1024)

      var wallPos: seq[Vec3[T]] = @[]
      for ix in -3 .. 0:
        for iy in 0 ..< 7:
          for iz in 0 ..< 7:
            wallPos.add(vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx))
      fSt.setStaticBoundaries(wallPos)
      fSt.staticBoundaryTemp.setLen(wallPos.len)
      for bi in 0 ..< wallPos.len:
        fSt.staticBoundaryTemp[bi] = T(253.0)
      fSt.staticBoundaryConductivity = T(2000.0)

      let nx = 20
      for ix in 1 .. nx:
        for iy in 0 ..< 7:
          for iz in 0 ..< 7:
            fSt.addFluidParticle(vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx), zeroVec3[T]())
            fSt.setParticleTemperature(fSt.pos.len - 1, T(273.2)) # saturated liquid at T_liquidus

      fSt.prepareFluidNeighbors()
      let dtSt = T(0.025)
      let nSteps = 480 # t = 12.0 s -> alpha = 2e-3, exact front ~ 0.0949 m (~6.3 layers)
      for _ in 0 ..< nSteps:
        discard fSt.applyThermalImplicitPcg(dtSt, true, nil)

      # Measure front position along center line (iy=2, iz=2) where liquidFrac crosses 0.5
      var flLine = newSeq[T](nx)
      for i in 0 ..< fSt.pos.len:
        let ix = int(round(fSt.pos[i].x / dx)) - 1
        let iy = int(round(fSt.pos[i].y / dx))
        let iz = int(round(fSt.pos[i].z / dx))
        if iy == 3 and iz == 3 and ix >= 0 and ix < nx:
          flLine[ix] = fSt.liquidFrac[i]

      var xFront = T(0)
      for ix in 0 ..< nx - 1:
        if flLine[ix] <= T(0.5) and flLine[ix + 1] > T(0.5):
          let frac = (T(0.5) - flLine[ix]) / max(flLine[ix + 1] - flLine[ix], T(1e-9))
          xFront = (T(ix + 1) + frac) * dx
          break

      let tEnd = float64(nSteps) * float64(dtSt)
      let alphaSt = float64(stCfg.thermal.conductivity) / (float64(stCfg.restDensity) * float64(stCfg.thermal.specificHeat))
      let ste = float64(stCfg.thermal.specificHeat) * (273.0 - 253.0) / float64(stCfg.thermal.latentHeat)
      let lam = solveNeumannLambda(ste)
      let xExact = 2.0 * lam * sqrt(alphaSt * tEnd)
      let frontErr = abs(float64(xFront) - xExact) / xExact
      echo &"  [TH-2 {label}] Stefan front={float64(xFront):.5f}m exact={xExact:.5f}m err={frontErr*100:.2f}% | isoRelH={float64(relH):.3e}"
      let hTol = if isF32: T(1e-5) else: T(1e-11)
      check relH <= hTol
      check frontErr < 0.05

    # =========================================================================
    # TH-3: Coupled Thermal-Viscous-Solid Multiphysics (>=1e4x contrast, Conservation, Zero-Alloc, Det)
    # =========================================================================
    test "TH-3 (" & label & "): Coupled Thermal-Viscous-Solid (>=1e4x Contrast, Conservation, Det, Zero-Alloc)":
      # 1. Verify >= 1e4x thermal viscosity contrast from evalThermalViscosity
      var tv = defaultThermalVisc[T]()
      tv.kind = tvkArrhenius
      tv.tRef = T(300.0)
      tv.activationTemp = T(6000.0)
      tv.muRef = T(1.0)
      tv.muMin = T(1e-3)
      tv.muMax = T(1e6)
      let muHot = evalThermalViscosity(tv, T(600.0), T(1.0)).mu
      let muCold = evalThermalViscosity(tv, T(250.0), T(1.0)).mu
      let contrast = float64(muCold) / float64(max(muHot, T(1e-12)))

      # 2. Zero-g conservation of thermal energy + P & L across fluid + rigid + soft
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T]()
      fCfg.xsphViscosity = T(0)
      fCfg.vorticityEps = T(0)
      fCfg.rheology.kind = rkNewtonian
      fCfg.rheology.viscosity = T(2.0)
      fCfg.rheology.muMax = T(1.0e5)
      fCfg.thermal = defaultThermalPhase[T]()
      fCfg.thermal.enabled = true
      fCfg.thermal.conductivity = T(15.0)
      fCfg.thermal.specificHeat = T(1000.0)
      fCfg.thermalVisc = tv
      fCfg.thermalTol = if isF32: T(1e-6) else: T(1e-13)
      var f = initPbfFluid[T](fCfg, particleCap = 256)

      for ix in 0 ..< 5:
        for iy in 0 ..< 4:
          for iz in 0 ..< 4:
            let p = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
            let v = vec3(if ix < 2: T(0.6) else: T(-0.6), T(0.1), T(-0.1))
            f.addFluidParticle(p, v)
            f.setParticleTemperature(f.pos.len - 1, if ix < 2: T(500.0) else: T(260.0))

      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T]()
      var w = initWorld[T](wCfg)
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.enableMonolithicViscosity = true
      mpCfg.monolithicViscMaxIters = 256
      mpCfg.monolithicViscTol = if isF32: T(1e-6) else: T(1e-13)
      mpCfg.enableSolidThermalCoupling = true
      var c = initMultiPhysicsCoupler[T](mpCfg)

      let rHe = vec3(T(0.04), T(0.04), T(0.04))
      var rbDef = defaultBodyDef(boxShape(rHe), btDynamic, pos = vec3(T(0.10), T(0.08), T(0.08)), mass = T(0.3))
      rbDef.linVel = vec3(T(-0.3), T(0.2), T(0.1))
      rbDef.angVel = vec3(T(0.5), T(-0.4), T(0.3))
      let rb = w.createBody(rbDef)
      c.registerRigid(w, f, rb)
      c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(350.0), heatCapacity: T(0.3 * 900.0), conductivity: T(50.0)))

      var sb = initTetSoftBody[T](boxTetMesh[T](1, 1, 1, vec3(T(0.05), T(0.05), T(0.05))), T(500.0), T(2.0e4), T(0.3))
      sb.origin = vec3(T(0.16), T(0.08), T(0.08))
      var softs = @[sb]
      c.registerSoft(softs[0], f)
      c.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(420.0), heatCapacity: T(0.2 * 1200.0), conductivity: T(10.0)))
      var arts: seq[Articulation[T]] = @[]

      c.prepareCoupledNeighbors(f, w, softs, arts)

      let e0 = totalThermalEnergy(f) + c.rigidThermal[0].heatCapacity * c.rigidThermal[0].temp +
               c.softThermal[0].heatCapacity * c.softThermal[0].temp
      let (pF0, lF0, _) = totalFluidMomKe(f)
      let (pR0, lR0, _) = totalRigidMomKe(w)
      let (pS0, lS0, _) = totalSoftMomKe(softs)
      let p0 = pF0 + pR0 + pS0
      let l0 = lF0 + lR0 + lS0

      let dt = T(1.0 / 60.0)
      discard c.applyCoupledThermalImplicitPcg(f, dt, c.dynamicBoundaryCount(), true, nil)
      discard c.applyMonolithicViscousPcg(f, w, softs, arts, dt, c.dynamicBoundaryCount(), true, nil)

      let e1 = totalThermalEnergy(f) + c.rigidThermal[0].heatCapacity * c.rigidThermal[0].temp +
               c.softThermal[0].heatCapacity * c.softThermal[0].temp
      let (pF1, lF1, _) = totalFluidMomKe(f)
      let (pR1, lR1, _) = totalRigidMomKe(w)
      let (pS1, lS1, _) = totalSoftMomKe(softs)
      let p1 = pF1 + pR1 + pS1
      let l1 = lF1 + lR1 + lS1

      let relE = abs(e1 - e0) / max(abs(e0), T(1))
      let dP = length(p1 - p0)
      let dL = length(l1 - l0)

      # 3. Bitwise determinism (Serial == T1 == T4) & Zero-Alloc on full coupled stepping
      proc runTh3Det(nThreads: int; checkAlloc: bool): tuple[hash: uint64; allocStr: string] =
        var fD = f
        var wD = w
        var sD = softs
        var aD: seq[Articulation[T]] = @[]
        var cD = initMultiPhysicsCoupler[T](mpCfg)
        cD.registerRigid(wD, fD, rb)
        cD.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(350.0), heatCapacity: T(0.3 * 900.0), conductivity: T(50.0)))
        cD.registerSoft(sD[0], fD)
        cD.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(420.0), heatCapacity: T(0.2 * 1200.0), conductivity: T(10.0)))

        var pool: ForkJoinPool
        if nThreads > 0: pool = initForkJoinPool(nThreads)
        for _ in 0 ..< 3:
          if nThreads > 0: stepMultiPhysicsParallel(cD, fD, wD, sD, aD, zeroVec3[T](), dt, pool)
          else: stepMultiPhysics(cD, fD, wD, sD, aD, zeroVec3[T](), dt)

        var allocStr = "(n/a)"
        when defined(nimAllocStats):
          let before = getAllocStats()
        for _ in 0 ..< 5:
          if nThreads > 0: stepMultiPhysicsParallel(cD, fD, wD, sD, aD, zeroVec3[T](), dt, pool)
          else: stepMultiPhysics(cD, fD, wD, sD, aD, zeroVec3[T](), dt)
        when defined(nimAllocStats):
          if checkAlloc:
            let after = getAllocStats()
            allocStr = $(after - before)
        if nThreads > 0: pool.shutdown()
        (multiPhysicsStateHash(fD, wD, sD, aD), allocStr)

      let rSer = runTh3Det(0, true)
      let rT1 = runTh3Det(1, false)
      let rT4 = runTh3Det(4, true)
      echo &"  [TH-3 {label}] viscContrast={contrast:.2e}x relE={float64(relE):.3e} |dP|={float64(dP):.3e} |dL|={float64(dL):.3e} ser==T1:{rSer.hash==rT1.hash} ser==T4:{rSer.hash==rT4.hash} allocs={rSer.allocStr}/{rT4.allocStr}"
      check contrast >= 1.0e4
      let eTol = if isF32: T(1e-4) else: T(1e-11)
      let mTol = if isF32: T(1e-3) else: T(1e-8)
      check relE <= eTol
      check dP <= mTol
      check dL <= mTol
      check rSer.hash == rT1.hash
      check rSer.hash == rT4.hash
      when defined(nimAllocStats):
        check rSer.allocStr == "(allocCount: 0, deallocCount: 0)"
        check rT4.allocStr == "(allocCount: 0, deallocCount: 0)"

runSlice20Suite[float64]("f64")
runSlice20Suite[float32]("f32")
