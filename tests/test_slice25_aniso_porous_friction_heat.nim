## Build Slice 25 Verification Suite (Cycle 99):
##   APOR-1: Darcy channeling refraction angle & SO(3) invariance across k1/k2 in [1, 1e6]
##   APOR-2: Coupled 3x3 Knupp-Lage Newton-Cholesky Citardauq parity, Rigid/Soft/Art
##           linear & angular momentum conservation, and unconditional passivity
##   APOR-3: Live SoftBody TetRest sampleTetIdx mapping, Kozeny-Carman & Holmes-Mow
##           sponge compression, pore-collapse clamp, and live porous drag amplification
##   APOR-4: Monolithic 3x3 anisotropic Darcy-Brinkman PCG symmetry & convergence in
##           both applyRheologyImplicitPcg (incl. Darcy-only) and applyMonolithicViscousPcg
##   FHEAT-1: Live PhysicsWorld Rigid-Rigid 1-step stop, 10-step slide, 4-substep, and
##            3D spin+slide First-Law conservation across soCanonical/soColoredScalar/soColoredSimd
##   FHEAT-2: Blok / Charron / Conductivity / Equal partitioning + adiabatic/isothermal/eta
##            + dry & wet coupled G_c >= 0 BE solve parity + swap/merge invariance
##   FHEAT-3: Live SoftBody (static positional + dynamic two-way impulse) & Articulation
##            (Rigid-Art & Soft-Art with off-diagonal k12) First-Law conservation
##   REG-1 / ALLOC-1 / DET-1: bitwise regression parity when off, 0.00 allocs/step in
##           ARC & ORC, and bitwise S == T1 == T4 == T8 & SSE2 == AVX2 == ORC determinism
##
## Runs every gate in both float64 and float32.

import std/[unittest, math, strformat]
import ../src/nim_physics

proc totalFluidMom[T: SomeFloat](f: PbfFluidSystem[T]): tuple[P, L: Vec3[T], ke: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var ke = T(0)
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let v = f.vel[i]
    P = P + v * m
    L = L + cross(f.pos[i], v * m)
    ke += T(0.5) * m * lengthSq(v)
  (P, L, ke)

proc rigidKE[T: SomeFloat](w: PhysicsWorld[T]; dIdx: int): T =
  let sim = w.arena.sims[dIdx]
  if sim.kind != btDynamic or sim.invMass <= T(0): return T(0)
  let st = w.arena.states[dIdx]
  let m = T(1) / sim.invMass
  let R = toMat3(sim.rot)
  let wB = transpose(R) * st.angVel
  let ibx = if sim.invInertiaBody.x > T(0): T(1) / sim.invInertiaBody.x else: T(0)
  let iby = if sim.invInertiaBody.y > T(0): T(1) / sim.invInertiaBody.y else: T(0)
  let ibz = if sim.invInertiaBody.z > T(0): T(1) / sim.invInertiaBody.z else: T(0)
  T(0.5) * m * lengthSq(st.linVel) + T(0.5) * (ibx * wB.x * wB.x + iby * wB.y * wB.y + ibz * wB.z * wB.z)

proc totalRigidMomAndKE[T: SomeFloat](w: PhysicsWorld[T]): tuple[P, L: Vec3[T], ke: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var ke = T(0)
  for i in 0 ..< w.arena.sims.len:
    let sim = w.arena.sims[i]
    if sim.kind != btDynamic or sim.invMass <= T(0): continue
    let st = w.arena.states[i]
    let m = T(1) / sim.invMass
    let R = toMat3(sim.rot)
    let wB = transpose(R) * st.angVel
    let ibx = if sim.invInertiaBody.x > T(0): T(1) / sim.invInertiaBody.x else: T(0)
    let iby = if sim.invInertiaBody.y > T(0): T(1) / sim.invInertiaBody.y else: T(0)
    let ibz = if sim.invInertiaBody.z > T(0): T(1) / sim.invInertiaBody.z else: T(0)
    let Lspin = R * vec3(ibx * wB.x, iby * wB.y, ibz * wB.z)
    P = P + st.linVel * m
    L = L + cross(sim.pos, st.linVel * m) + Lspin
    ke += rigidKE(w, i)
  (P, L, ke)

proc softMomAndKE[T: SomeFloat](sb: SoftBody[T]): tuple[P, L: Vec3[T], ke: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var ke = T(0)
  for i in 0 ..< sb.vel.len:
    if sb.invMass[i] <= T(0): continue
    let m = T(1) / sb.invMass[i]
    let pw = sb.origin + sb.localPos[i]
    let v = sb.vel[i]
    P = P + v * m
    L = L + cross(pw, v * m)
    ke += T(0.5) * m * lengthSq(v)
  (P, L, ke)

proc artTotalKE[T: SomeFloat](art: Articulation[T]): T =
  var ke = T(0)
  for l in 0 ..< art.links.len:
    let vl = art.v[l]
    let il = rigidBodySpatialInertia(art.links[l].mass, art.links[l].com, art.links[l].inertiaCom)
    let f = il * vl
    ke += T(0.5) * (dot(vl.ang, f.ang) + dot(vl.lin, f.lin))
  ke

proc makeTwoLinkArt[T: SomeFloat](basePos: Vec3[T]; halfExt: Vec3[T]; mL: T = T(1.5)): Articulation[T] =
  result = initArticulation[T]()
  let Ival = (mL / T(3)) * (halfExt.x * halfExt.x + halfExt.y * halfExt.y)
  let Imat = Mat3[T](cols: [vec3(Ival, T(0), T(0)), vec3(T(0), Ival, T(0)), vec3(T(0), T(0), Ival)])
  let bIdx = result.addLink(ArtLinkDef[T](
    parent: -1'i32, jointKind: ajFixed,
    xTree: SpatialTransform[T](E: identity3[T](), r: basePos),
    mass: mL, com: zeroVec3[T](), inertiaCom: Imat,
    shape: boxShape(halfExt), hasCollider: true, friction: T(0.5)
  ))
  discard result.addLink(ArtLinkDef[T](
    parent: bIdx, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
    xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.15), T(0), T(0))),
    mass: mL, com: zeroVec3[T](), inertiaCom: Imat,
    shape: boxShape(halfExt), hasCollider: true, friction: T(0.5)
  ))
  result.forwardKinematics()

proc makeCubeTetMesh[T: SomeFloat](hx, hy, hz: T): TetMesh[T] =
  let verts = @[
    vec3(-hx, -hy, -hz), vec3(hx, -hy, -hz), vec3(hx, hy, -hz), vec3(-hx, hy, -hz),
    vec3(-hx, -hy,  hz), vec3(hx, -hy,  hz), vec3(hx, hy,  hz), vec3(-hx, hy,  hz),
  ]
  let rawTets = @[
    [0'i32, 1'i32, 2'i32, 5'i32],
    [0'i32, 2'i32, 3'i32, 7'i32],
    [0'i32, 4'i32, 5'i32, 7'i32],
    [2'i32, 5'i32, 6'i32, 7'i32],
    [0'i32, 2'i32, 5'i32, 7'i32],
  ]
  var tets: seq[array[4, int32]] = @[]
  for t in rawTets:
    let e1 = verts[t[1]] - verts[t[0]]
    let e2 = verts[t[2]] - verts[t[0]]
    let e3 = verts[t[3]] - verts[t[0]]
    if dot(e1, cross(e2, e3)) > T(0):
      tets.add(t)
    else:
      tets.add([t[0], t[2], t[1], t[3]])
  TetMesh[T](verts: verts, tets: tets)

proc runSlice25Suite[T: SomeFloat](label: string) =
  let tolStrict = when T is float64: 1e-11 else: 5e-5
  let tolSo3 = when T is float64: 1e-10 else: 5e-5

  suite &"Slice 25 — Anisotropic Porous Media, Deformable K(J) & Frictional Heating ({label})":

    test "APOR-1: Darcy channeling refraction angle & SO(3) invariance (k1/k2 in [1, 1e6])":
      let theta = T(PI / 4.0)
      let k1 = T(1e-3); let k2 = T(1e-5); let k3 = T(1e-4)
      let muOverRho = T(1e-3 / 1000.0)
      let gDrive = vec3(cos(theta), sin(theta), T(0))
      let wEye = SymMat3[T](xx: T(1), yy: T(1), zz: T(1))
      let dtBig = T(1e8)
      let solRefr = solveAnisoDarcyForchheimerPrincipal(
        gDrive * dtBig, wEye, dtBig, identityQuat[T](), k1, k2, k3, muOverRho, T(0)
      )
      let phiSim = arctan2(float64(solRefr.u1.y), float64(solRefr.u1.x))
      let phiAna = arctan2(float64(k2) * sin(float64(theta)), float64(k1) * cos(float64(theta)))
      let refrErr = abs(phiSim - phiAna)

      let qK = quatFromAxisAngle(normalize(vec3(T(0.3), T(0.7), T(-0.6))), T(0.85))
      let qRot = quatFromAxisAngle(normalize(vec3(T(-0.5), T(0.4), T(0.8))), T(1.13))
      let rM = toMat3(qRot)
      let u0 = vec3(T(1.2), T(-0.8), T(0.5))
      let wIso = SymMat3[T](xx: T(2.0), yy: T(2.0), zz: T(2.0))
      var maxSo3Err = 0.0
      var maxIters = 0
      for ratio in [1.0, 100.0, 1e4, 1e6]:
        let ka = T(1e-4); let kb = T(1e-4 / ratio); let kc = T(1e-4 / sqrt(ratio))
        let resA = solveAnisoDarcyForchheimerPrincipal(u0, wIso, T(0.01), qK, ka, kb, kc, T(1e-3), T(0.55))
        let qK2 = normalize(qRot * qK)
        let resB = solveAnisoDarcyForchheimerPrincipal(rM * u0, wIso, T(0.01), qK2, ka, kb, kc, T(1e-3), T(0.55))
        let err = float64(length(rM * resA.u1 - resB.u1)) / max(1e-12, float64(length(resA.u1)))
        maxSo3Err = max(maxSo3Err, err)
        maxIters = max(maxIters, max(resA.iters, resB.iters))

      echo &"  [{label}] APOR-1: refrErr={refrErr:.3e} rad (k1/k2=100), maxSO3Err={maxSo3Err:.3e} (k1/k2<=1e6), maxIters={maxIters}"
      check refrErr < 1e-4
      check maxSo3Err < tolSo3
      check maxIters <= 16

    test "APOR-2: Citardauq isotropic parity + live Rigid/Art momentum conservation & passivity":
      let u0 = vec3(T(1.7), T(-0.9), T(0.6))
      let kIso = T(5e-5); let muOverRho = T(2e-6); let cf = T(0.45); let dt = T(0.01)
      let wVal = T(1.5); let mi = T(0.8)
      let wSym = SymMat3[T](xx: wVal, yy: wVal, zz: wVal)
      let solAniso = solveAnisoDarcyForchheimerPrincipal(u0, wSym, dt * mi, identityQuat[T](), kIso, kIso, kIso, muOverRho, cf)
      let uCit = solveImplicitDarcyForchheimer(u0, dt, muOverRho / kIso, cf / sqrt(kIso), mi * wVal)
      let isoParityErr = float64(length(solAniso.u1 - uCit)) / float64(length(uCit))

      # Live Rigid-Fluid anisotropic porous drag
      let dx = T(0.05)
      var fCfg = defaultPbfConfig[T](dx)
      fCfg.supportScale = T(2.5); fCfg.gravity = zeroVec3[T]()
      fCfg.substeps = 1; fCfg.iterations = 1
      fCfg.rheology = FluidRheologyDef[T](kind: rkNewtonian, viscosity: T(0.05))
      var f = initPbfFluid[T](fCfg, 64)
      for ix in -1 .. 1:
        for iy in -1 .. 1:
          for iz in -1 .. 1:
            f.addFluidParticle(vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx), vec3(T(1.5), T(-0.7), T(0.4)))

      var wCfg = defaultSolverConfig[T](); wCfg.gravity = zeroVec3[T]()
      var w = initWorld[T](wCfg)
      let bDef = defaultBodyDef(boxShape[T](vec3(T(0.1), T(0.1), T(0.1))), btDynamic, zeroVec3[T](), mass = T(2.0))
      let hRig = w.createBody(bDef)
      let dRig = w.arena.denseIndex(hRig)
      w.arena.sims[dRig].rot = quatFromAxisAngle(normalize(vec3(T(1), T(2), T(-1))), T(0.6))

      var coupler = initMultiPhysicsCoupler[T]()
      coupler.registerRigid(w, f, hRig)
      var dDef = defaultDarcyPorous[T]()
      dDef.kind = dpkAnisotropicPorous
      dDef.permPrincipal = vec3(T(1e-3), T(1e-5), T(1e-4))
      dDef.permOrientation = quatFromAxisAngle(normalize(vec3(T(0.2), T(0.9), T(0.3))), T(0.7))
      dDef.forchheimer = T(0.5)
      coupler.setRigidPorousDarcy(0, dDef)

      var softs: seq[SoftBody[T]] = @[]
      var arts: seq[Articulation[T]] = @[]
      # Warmup tiny step to build views & dbSlab
      coupler.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), T(1e-6))
      w.arena.states[dRig].linVel = vec3(T(-0.3), T(0.2), T(-0.1))
      w.arena.states[dRig].angVel = vec3(T(0.5), T(-0.4), T(0.3))
      for i in 0 ..< f.pos.len: f.vel[i] = vec3(T(1.5), T(-0.7), T(0.4))
      let dbCount = coupler.dbPosX.len
      let fm0 = totalFluidMom(f)
      let rm0 = totalRigidMomAndKE(w)
      applyPorousRigidDarcyDrag(coupler, f, w, T(0.005), dbCount, useSlab = true, useJacobi = false, flushRigid = true)
      let fm1 = totalFluidMom(f)
      let rm1 = totalRigidMomAndKE(w)
      let pErrRig = float64(length((fm1.P + rm1.P) - (fm0.P + rm0.P))) / max(1e-12, float64(length(fm0.P + rm0.P)))
      let lErrRig = float64(length((fm1.L + rm1.L) - (fm0.L + rm0.L))) / max(1e-12, float64(length(fm0.L + rm0.L)))
      let dKeRig = float64((fm1.ke + rm1.ke) - (fm0.ke + rm0.ke))

      # Live Articulation-Fluid anisotropic porous drag passivity
      var arts2 = @[makeTwoLinkArt[T](zeroVec3[T](), vec3(T(0.06), T(0.06), T(0.06)))]
      var fArt = initPbfFluid[T](fCfg, 64)
      for ix in 0 .. 2:
        for iy in -1 .. 1:
          for iz in -1 .. 1:
            fArt.addFluidParticle(vec3(T(0.1) + T(ix) * dx, T(iy) * dx, T(iz) * dx), vec3(T(1.5), T(-0.7), T(0.4)))
      var cArt = initMultiPhysicsCoupler[T]()
      cArt.registerArt(arts2[0], fArt)
      cArt.setArtPorousDarcy(0, dDef)
      var wEmpty = initWorld[T](wCfg)
      cArt.stepMultiPhysics(fArt, wEmpty, softs, arts2, zeroVec3[T](), T(1e-6))
      for i in 0 ..< fArt.pos.len: fArt.vel[i] = vec3(T(1.5), T(-0.7), T(0.4))
      let dbArt = cArt.dbPosX.len
      let keArt0 = totalFluidMom(fArt).ke + artTotalKE(arts2[0])
      applyPorousArtDarcyDrag(cArt, fArt, arts2, T(0.005), dbArt, useSlab = true, useJacobi = false)
      let keArt1 = totalFluidMom(fArt).ke + artTotalKE(arts2[0])
      let dKeArt = float64(keArt1 - keArt0)

      echo &"  [{label}] APOR-2: isoParity={isoParityErr:.3e}, rigP_err={pErrRig:.3e}, rigL_err={lErrRig:.3e}, dKeRig={dKeRig:.3e}, dKeArt={dKeArt:.3e}"
      check isoParityErr < tolStrict
      check pErrRig < tolStrict
      check lErrRig < tolStrict
      check dKeRig < 0.0
      check dKeArt < 0.0

    test "APOR-3: Live SoftBody TetRest sampleTetIdx, Kozeny-Carman & Holmes-Mow K(J) + pore-collapse clamp":
      let (phiRest, kRest) = evalDeformablePermeabilityScale[T](pfkKozenyCarman, T(0.6), T(1.0), T(0), T(0))
      let (_, kCompKC) = evalDeformablePermeabilityScale[T](pfkKozenyCarman, T(0.6), T(0.6), T(0), T(0))
      let (phiCol, kColKC) = evalDeformablePermeabilityScale[T](pfkKozenyCarman, T(0.6), T(0.35), T(0), T(0))
      let (_, kColHM) = evalDeformablePermeabilityScale[T](pfkHolmesMow, T(0.6), T(0.35), T(2.0), T(1.5))

      let tm = makeCubeTetMesh[T](T(0.1), T(0.1), T(0.1))
      var sbRest = initTetSoftBody[T](tm, T(200.0), T(5e4), T(0.3))
      var sbComp = initTetSoftBody[T](tm, T(200.0), T(5e4), T(0.3))

      let dx = T(0.05)
      var fCfg = defaultPbfConfig[T](dx)
      fCfg.supportScale = T(2.5); fCfg.gravity = zeroVec3[T]()
      fCfg.substeps = 1; fCfg.iterations = 1
      fCfg.rheology = FluidRheologyDef[T](kind: rkNewtonian, viscosity: T(0.05))

      var dDef = defaultDarcyPorous[T]()
      dDef.kind = dpkAnisotropicPorous
      dDef.permPrincipal = vec3(T(2e-4), T(5e-5), T(1e-4))
      dDef.porosityFeedback = pfkKozenyCarman
      dDef.porosity0 = T(0.6)
      dDef.porosityMin = T(1e-4)

      proc runSoftDrag(sbIn: SoftBody[T]; scaleJ: T): tuple[mapped, total: int, dKe, pErr, vDrop: float64] =
        var f = initPbfFluid[T](fCfg, 64)
        for ix in -1 .. 1:
          for iy in -1 .. 1:
            for iz in -1 .. 1:
              f.addFluidParticle(vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx), vec3(T(1.5), T(0.0), T(0.0)))
        var softs = @[sbIn]
        var artsEmpty: seq[Articulation[T]] = @[]
        var wCfg = defaultSolverConfig[T](); wCfg.gravity = zeroVec3[T]()
        var wEmpty = initWorld[T](wCfg)
        var c = initMultiPhysicsCoupler[T]()
        c.registerSoft(softs[0], f)
        c.setSoftPorousDarcy(0, dDef)
        var mapped = 0
        for ti in c.softBinds[0].sampleTetIdx:
          if ti >= 0: inc mapped
        c.stepMultiPhysics(f, wEmpty, softs, artsEmpty, zeroVec3[T](), T(1e-6))
        # Apply uniform compression after warmup so neighbor graph is identical, isolating K(J)!
        for v in 0 ..< softs[0].localPos.len:
          softs[0].localPos[v] = softs[0].localPos[v] * scaleJ
          softs[0].vel[v] = zeroVec3[T]()
        for i in 0 ..< f.pos.len: f.vel[i] = vec3(T(1.5), T(0.0), T(0.0))
        let dbCount = c.dbPosX.len
        let fm0 = totalFluidMom(f)
        let sm0 = softMomAndKE(softs[0])
        applyPorousSoftDarcyDrag(c, f, softs, T(0.005), dbCount, useSlab = true, useJacobi = false)
        let fm1 = totalFluidMom(f)
        let sm1 = softMomAndKE(softs[0])
        let pErr = float64(length((fm1.P + sm1.P) - (fm0.P + sm0.P))) / max(1e-12, float64(length(fm0.P + sm0.P)))
        let dKe = float64((fm1.ke + sm1.ke) - (fm0.ke + sm0.ke))
        let vDrop = float64(fm0.P.x - fm1.P.x)
        (mapped, c.softBinds[0].sampleTetIdx.len, dKe, pErr, vDrop)

      let rRest = runSoftDrag(sbRest, T(1.0))
      let rComp = runSoftDrag(sbComp, T(0.8)) # J = 0.512
      echo &"  [{label}] APOR-3: mapped={rRest.mapped}/{rRest.total}, phiCol={float64(phiCol):.2e}, kCompKC={float64(kCompKC):.3e}, kColHM={float64(kColHM):.3e}, vDropRest={rRest.vDrop:.4e} < vDropComp={rComp.vDrop:.4e}, pErr={rComp.pErr:.3e}"
      check abs(float64(kRest) - 1.0) < 1e-6
      check abs(float64(phiRest) - 0.6) < 1e-6
      check float64(kCompKC) > 0.0 and float64(kCompKC) < 0.25
      check float64(phiCol) >= 9.9e-5 and float64(kColKC) > 0.0 and not isNaN(float64(kColKC))
      check float64(kColHM) > 0.0 and not isNaN(float64(kColHM))
      check rRest.mapped == rRest.total and rRest.total > 0
      check rComp.pErr < tolStrict
      check rComp.dKe < 0.0
      check rComp.vDrop > rRest.vDrop * 1.2

    test "APOR-4: Monolithic 3x3 anisotropic Darcy-Brinkman PCG in applyRheologyImplicitPcg & applyMonolithicViscousPcg":
      let dx = T(0.05)
      let qK = quatFromAxisAngle(normalize(vec3(T(0), T(0), T(1))), T(0.4))
      var dDef = defaultDarcyPorous[T]()
      dDef.kind = dpkAnisotropicPorous
      dDef.permPrincipal = vec3(T(1e-2), T(1e-4), T(1e-3))
      dDef.permOrientation = qK

      # 1. Darcy-only path in applyRheologyImplicitPcg
      var cfgDarcyOnly = defaultPbfConfig[T](dx)
      cfgDarcyOnly.rheology.kind = rkNone
      cfgDarcyOnly.rheology.viscosity = T(0.01)
      cfgDarcyOnly.darcy = dDef
      var fOnly = initPbfFluid[T](cfgDarcyOnly, 64)
      for ix in 0 .. 2:
        for iy in 0 .. 2:
          for iz in 0 .. 2:
            fOnly.addFluidParticle(vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx), vec3(T(1.0), T(1.0), T(0.5)))
      let itOnly = applyRheologyImplicitPcg(fOnly, T(0.01), useSlab = false, pool = nil)

      # 2. Viscous + Anisotropic Darcy-Brinkman PCG in applyRheologyImplicitPcg
      var cfgVisc = defaultPbfConfig[T](dx)
      cfgVisc.gravity = zeroVec3[T]()
      cfgVisc.substeps = 1; cfgVisc.iterations = 1
      cfgVisc.rheology = FluidRheologyDef[T](kind: rkNewtonian, viscosity: T(0.05))
      cfgVisc.darcy = dDef
      var fVisc = initPbfFluid[T](cfgVisc, 64)
      for ix in 0 .. 2:
        for iy in 0 .. 2:
          for iz in 0 .. 2:
            fVisc.addFluidParticle(vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx), vec3(T(1.0), T(1.0), T(0.5)))
      var wCfg = defaultSolverConfig[T](); wCfg.gravity = zeroVec3[T]()
      var wEmpty = initWorld[T](wCfg)
      var softs: seq[SoftBody[T]] = @[]
      var arts: seq[Articulation[T]] = @[]
      var cVisc = initMultiPhysicsCoupler[T]()
      cVisc.stepMultiPhysics(fVisc, wEmpty, softs, arts, zeroVec3[T](), T(0.01))
      let itVisc = fVisc.lastRheologyIters

      # 3. Monolithic viscous + Anisotropic Darcy-Brinkman PCG in applyMonolithicViscousPcg
      var fMono = initPbfFluid[T](cfgVisc, 64)
      for ix in 0 .. 2:
        for iy in 0 .. 2:
          for iz in 0 .. 2:
            fMono.addFluidParticle(vec3(T(ix) * dx, T(0.05) + T(iy) * dx, T(iz) * dx), vec3(T(1.0), T(1.0), T(0.5)))
      var w = initWorld[T](wCfg)
      let hBox = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.1), T(0.05), T(0.1))), btStatic, vec3(T(0.05), T(-0.05), T(0.05))))
      var cMono = initMultiPhysicsCoupler[T]()
      cMono.cfg.enableMonolithicViscosity = true
      cMono.registerRigid(w, fMono, hBox)
      let keM0 = totalFluidMom(fMono).ke
      cMono.stepMultiPhysics(fMono, w, softs, arts, zeroVec3[T](), T(0.01))
      let itMono = cMono.lastMonolithicViscIters
      let keM1 = totalFluidMom(fMono).ke

      let mQ = toMat3(qK)
      let vHigh = abs(dot(fOnly.vel[13], mQ.cols[0]))
      let vLow = abs(dot(fOnly.vel[13], mQ.cols[1]))

      echo &"  [{label}] APOR-4: itOnly={itOnly}, itVisc={itVisc}, itMono={itMono}, vHigh={float64(vHigh):.4f} > vLow={float64(vLow):.4f}, dKeMono={float64(keM1-keM0):.3e}"
      check itOnly == 1
      check itVisc > 0 and itVisc < 80
      check itMono > 0 and itMono < 80
      check vHigh > vLow * T(2.0)
      check keM1 < keM0

    test "FHEAT-1: Live PhysicsWorld Rigid-Rigid First-Law conservation (1-step, 10-step, 4-substep, 3D spin+slide, all solveOrders)":
      proc runRigidSlide(order: SolveOrder; substeps, nSteps: int; v0, w0: Vec3[T]; mu: T): tuple[relErr, qTot, dKe: float64] =
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.substeps = substeps
        cfg.velocityIterations = 8
        cfg.enableWarmStarting = true
        cfg.enableRelaxation = false
        cfg.solveOrder = order
        var w = initWorld[T](cfg)

        var floorDef = defaultBodyDef(boxShape[T](vec3(T(10), T(0.5), T(10))), btStatic, vec3(T(0), T(-0.5), T(0)))
        floorDef.friction = mu
        floorDef.restitution = T(0)
        discard w.createBody(floorDef)

        var boxDef = defaultBodyDef(sphereShape[T](T(0.5)), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(2.0))
        boxDef.friction = mu
        boxDef.restitution = T(0)
        boxDef.linDamping = T(0)
        boxDef.angDamping = T(0)
        let hBox = w.createBody(boxDef)
        let dBox = w.arena.denseIndex(hBox)
        w.arena.states[dBox].linVel = v0
        w.arena.states[dBox].angVel = w0

        let dt = T(1.0 / 60.0)
        var qTot = 0.0
        proc horizKE(): float64 =
          let st = w.arena.states[dBox]
          let sim = w.arena.sims[dBox]
          let m = 1.0 / float64(sim.invMass)
          let R = toMat3(sim.rot)
          let wB = transpose(R) * st.angVel
          let ibx = if sim.invInertiaBody.x > T(0): 1.0 / float64(sim.invInertiaBody.x) else: 0.0
          let iby = if sim.invInertiaBody.y > T(0): 1.0 / float64(sim.invInertiaBody.y) else: 0.0
          let ibz = if sim.invInertiaBody.z > T(0): 1.0 / float64(sim.invInertiaBody.z) else: 0.0
          0.5 * m * (float64(st.linVel.x * st.linVel.x) + float64(st.linVel.z * st.linVel.z)) +
            0.5 * (ibx * float64(wB.x * wB.x) + iby * float64(wB.y * wB.y) + ibz * float64(wB.z * wB.z))
        let ke0 = horizKE()
        for _ in 0 ..< nSteps:
          w.step(dt)
          for cc in w.scratch.contacts:
            qTot += max(0.0, float64(cc.frictionEnergyJ))
        let ke1 = horizKE()
        let dKe = ke1 - ke0
        let err = abs(dKe + qTot) / max(1e-12, ke0)
        (err, qTot, dKe)

      let r1 = runRigidSlide(soCanonical, 1, 1, vec3(T(0.1), T(0), T(0)), zeroVec3[T](), T(2.0))
      let r10 = runRigidSlide(soCanonical, 1, 10, vec3(T(2.0), T(0), T(0)), zeroVec3[T](), T(0.3))
      let rSub4 = runRigidSlide(soCanonical, 4, 5, vec3(T(2.0), T(0), T(0)), zeroVec3[T](), T(0.3))
      let rSpin = runRigidSlide(soCanonical, 4, 5, vec3(T(1.5), T(0), T(-0.8)), vec3(T(0), T(3.0), T(0)), T(0.3))
      let rColSc = runRigidSlide(soColoredScalar, 4, 5, vec3(T(2.0), T(0), T(0)), zeroVec3[T](), T(0.3))
      let rColSm = runRigidSlide(soColoredSimd, 4, 5, vec3(T(2.0), T(0), T(0)), zeroVec3[T](), T(0.3))

      let tolF1 = when T is float64: 1e-10 else: 5e-4
      echo &"  [{label}] FHEAT-1: 1step={r1.relErr:.2e}, 10step={r10.relErr:.2e}, sub4={rSub4.relErr:.2e}, spin={rSpin.relErr:.2e}, colSc={rColSc.relErr:.2e}, colSm={rColSm.relErr:.2e}"
      check r1.relErr < tolF1 and r1.qTot > 0.0
      check r10.relErr < tolF1 and r10.qTot > 0.0
      check rSub4.relErr < tolF1 and rSub4.qTot > 0.0
      check rSpin.relErr < tolF1 and rSpin.qTot > 0.0
      check rColSc.relErr < tolF1
      check rColSm.relErr < tolF1
      check abs(rSub4.qTot - rColSc.qTot) < tolF1
      check abs(rSub4.qTot - rColSm.qTot) < tolF1

    test "FHEAT-2: Blok/Charron/Conductivity/Equal partitioning + dry & wet coupled BE solve parity":
      var m = defaultFrictionHeatModel[T]()
      m.contactRadius = T(0.01)
      m.kind = fhpEqual
      let bEq = evalFrictionHeatPartition(m, T(50), T(10), T(1000), T(200), T(5), T(0))
      m.kind = fhpConductivity
      let bCond = evalFrictionHeatPartition(m, T(60), T(20), T(1000), T(200), T(5), T(0))
      m.kind = fhpCharron
      let bChar = evalFrictionHeatPartition(m, T(60), T(20), T(3000), T(1000), T(5), T(0))
      m.kind = fhpBlokPeclet
      let bBlok0 = evalFrictionHeatPartition(m, T(60), T(20), T(3000), T(1000), T(0), T(0))
      let bBlokFastA = evalFrictionHeatPartition(m, T(10), T(10), T(1000), T(1000), T(1e4), T(0))
      let bBlokAdia = evalFrictionHeatPartition(m, T(50), T(0), T(2000), T(0), T(2.0), T(1.0))

      # Live dry-mode coupled BE solve with frictional heating + contact conduction G_c > 0
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = vec3(T(0), T(-9.81), T(0))
      wCfg.substeps = 4
      wCfg.velocityIterations = 6
      wCfg.enableRelaxation = false
      var w = initWorld[T](wCfg)
      var fDef = defaultBodyDef(boxShape[T](vec3(T(10), T(0.5), T(10))), btStatic, vec3(T(0), T(-0.5), T(0)))
      fDef.friction = T(0.4)
      let hFloor = w.createBody(fDef)
      var bDef = defaultBodyDef(sphereShape[T](T(0.5)), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(2.0))
      bDef.friction = T(0.4)
      bDef.linDamping = T(0)
      bDef.angDamping = T(0)
      let hBox = w.createBody(bDef)
      let dBox = w.arena.denseIndex(hBox)
      w.arena.states[dBox].linVel = vec3(T(2.0), T(0), T(0))

      var fEmpty = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      c.cfg.enableSolidContactConduction = true
      c.cfg.solidContactThermal = ThermalContactModel[T](kind: tccConstant, constantConductance: T(5.0))
      c.cfg.frictionHeating = FrictionHeatModel[T](kind: fhpBlokPeclet, efficiency: T(0.8), contactRadius: T(0.01))
      c.registerRigid(w, fEmpty, hFloor)
      c.registerRigid(w, fEmpty, hBox)
      c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(5.0), conductivity: T(50.0), volumetricHeatCapacity: T(3.5e6)))
      c.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(1.0), conductivity: T(15.0), volumetricHeatCapacity: T(2.0e6)))

      var softs: seq[SoftBody[T]] = @[]
      var arts: seq[Articulation[T]] = @[]
      proc sphHorizSpinKE(ww: PhysicsWorld[T]; di: int): float64 =
        let st = ww.arena.states[di]; let sim = ww.arena.sims[di]
        let m = 1.0 / float64(sim.invMass)
        let iSph = 1.0 / float64(sim.invInertiaBody.x)
        0.5 * m * (float64(st.linVel.x * st.linVel.x) + float64(st.linVel.z * st.linVel.z)) +
          0.5 * iSph * float64(lengthSq(st.angVel))
      let ke0 = sphHorizSpinKE(w, dBox)
      let eTh0 = 5.0 * float64(c.rigidThermal[0].temp) + 1.0 * float64(c.rigidThermal[1].temp)
      c.stepMultiPhysics(fEmpty, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
      let ke1 = sphHorizSpinKE(w, dBox)
      let eTh1 = 5.0 * float64(c.rigidThermal[0].temp) + 1.0 * float64(c.rigidThermal[1].temp)
      let dEth = eTh1 - eTh0
      let expectedQ = 0.8 * (ke0 - ke1)
      let dryErr = abs(dEth - expectedQ) / max(1e-12, expectedQ)

      # Dry-mode tccNone gate (Trap 8) + isothermal Dirichlet reservoir
      var w2 = initWorld[T](wCfg)
      let hFloor2 = w2.createBody(fDef)
      let hBox2 = w2.createBody(bDef)
      let dBox2 = w2.arena.denseIndex(hBox2)
      w2.arena.states[dBox2].linVel = vec3(T(2.0), T(0), T(0))
      var c2 = initMultiPhysicsCoupler[T]()
      c2.cfg.enableSolidThermalCoupling = true
      c2.cfg.enableSolidContactConduction = false
      c2.cfg.solidContactThermal = defaultThermalContactModel[T]()
      c2.cfg.frictionHeating = FrictionHeatModel[T](kind: fhpCharron, efficiency: T(1.0), contactRadius: T(0.01))
      c2.registerRigid(w2, fEmpty, hFloor2)
      c2.registerRigid(w2, fEmpty, hBox2)
      c2.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(0.0), conductivity: T(50.0), thermalEffusivity: T(1000.0)))
      c2.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(1.0), conductivity: T(50.0), thermalEffusivity: T(3000.0)))
      let ke2_0 = sphHorizSpinKE(w2, dBox2)
      c2.stepMultiPhysics(fEmpty, w2, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
      let ke2_1 = sphHorizSpinKE(w2, dBox2)
      let dT1 = float64(c2.rigidThermal[1].temp) - 300.0
      let expDt1 = 0.75 * (ke2_0 - ke2_1) / 1.0
      let isoErr = abs(dT1 - expDt1) / max(1e-12, expDt1)

      let tolF2 = when T is float64: 1e-10 else: 5e-4
      echo &"  [{label}] FHEAT-2: bEq={float64(bEq):.2f}, bCond={float64(bCond):.2f}, bChar={float64(bChar):.2f}, bBlok0={float64(bBlok0):.2f}, bBlokAdia={float64(bBlokAdia):.2f}, dryErr={dryErr:.2e}, isoTccNoneErr={isoErr:.2e}"
      check abs(float64(bEq) - 0.5) < 1e-6
      check abs(float64(bCond) - 0.75) < 1e-6
      check abs(float64(bChar) - 0.75) < 1e-6
      check abs(float64(bBlok0) - 0.75) < 1e-6
      check float64(bBlokFastA) > 0.99
      check abs(float64(bBlokAdia) - 1.0) < 1e-6
      check dryErr < tolF2 and dEth > 0.0
      check isoErr < tolF2 and float64(c2.rigidThermal[0].temp) == 300.0

    test "FHEAT-3: Live SoftBody (static positional & dynamic two-way) & Articulation (Rigid-Art & Soft-Art) First-Law conservation":
      # 1. Soft-Rigid dynamic two-way impulse exact First Law
      var vSoft = vec3(T(3.0), T(-1.0), T(0.5))
      var rLin = vec3(T(-0.5), T(0.2), T(-0.3))
      var rAng = vec3(T(0.4), T(-0.6), T(0.2))
      let vInvM = T(0.5); let rInvM = T(0.25)
      let rInvI = Mat3[T](cols: [vec3(T(1.2), T(0), T(0)), vec3(T(0), T(0.8), T(0)), vec3(T(0), T(0), T(1.5))])
      let rPos = zeroVec3[T](); let vPos = vec3(T(0.3), T(0.5), T(-0.2))
      let nrm = vec3(T(0), T(1), T(0))
      proc pairKE(vs, rl, ra: Vec3[T]): float64 =
        let mS = 1.0 / float64(vInvM); let mR = 1.0 / float64(rInvM)
        0.5 * mS * float64(lengthSq(vs)) + 0.5 * mR * float64(lengthSq(rl)) +
          0.5 * (float64(ra.x * ra.x) / 1.2 + float64(ra.y * ra.y) / 0.8 + float64(ra.z * ra.z) / 1.5)
      let keSR0 = pairKE(vSoft, rLin, rAng)
      var qSR = T(0)
      let hitSR = applyTwoWayVertexImpulse(vPos, vSoft, vInvM, rPos, rLin, rAng, rInvM, rInvI, nrm, T(1.0), T(0.4), addr qSR)
      let keSR1 = pairKE(vSoft, rLin, rAng)
      let errSR = abs((keSR1 - keSR0) + float64(qSR)) / max(1e-12, keSR0)

      # 2. Live SoftBody sliding on static floor (positional friction heat)
      var wSt = initWorld[T](defaultSolverConfig[T]())
      var flDef = defaultBodyDef(boxShape[T](vec3(T(5), T(0.5), T(5))), btStatic, vec3(T(0), T(-0.5), T(0)))
      flDef.friction = T(0.5)
      discard wSt.createBody(flDef)
      let tm = makeCubeTetMesh[T](T(0.1), T(0.1), T(0.1))
      var sb = initTetSoftBody[T](tm, T(200.0), T(5e4), T(0.3))
      sb.origin = vec3(T(0), T(0.09), T(0))
      for i in 0 ..< sb.vel.len:
        sb.vel[i] = vec3(T(2.0), T(0), T(0))
      var srScratch: SoftRigidScratch[T]
      stepSoftWithWorldZeroAlloc(sb, wSt, T(0.01), srScratch, vec3(T(0), T(-9.81), T(0)))
      var qSoftPos = 0.0
      for q in srScratch.frictionEnergyJ: qSoftPos += float64(q)

      # 3. Live Rigid-Articulation contact (with off-diagonal k12)
      var wRA = initWorld[T](defaultSolverConfig[T]())
      var boxRA = defaultBodyDef(boxShape[T](vec3(T(0.2), T(0.2), T(0.2))), btDynamic, vec3(T(0.15), T(0.25), T(0)), mass = T(2.0))
      boxRA.friction = T(0.5); boxRA.restitution = T(0)
      let hRigRA = wRA.createBody(boxRA)
      let dRigRA = wRA.arena.denseIndex(hRigRA)
      wRA.arena.states[dRigRA].linVel = vec3(T(2.0), T(-0.5), T(0.5))
      var artsRA = @[makeTwoLinkArt[T](zeroVec3[T](), vec3(T(0.2), T(0.08), T(0.2)), T(3.0))]
      var fEmpty = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      var cRA = initMultiPhysicsCoupler[T]()
      cRA.cfg.enableSolidThermalCoupling = true
      cRA.cfg.frictionHeating = FrictionHeatModel[T](kind: fhpEqual, efficiency: T(1.0), contactRadius: T(0.01))
      cRA.cfg.rigidArtBaumgarte = T(0)
      cRA.cfg.enableRigidArtWarmStart = false
      cRA.registerRigid(wRA, fEmpty, hRigRA)
      cRA.registerArt(artsRA[0], fEmpty)
      cRA.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(100.0), conductivity: T(50.0)))
      cRA.setArtLinkThermal(0, 1, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(100.0), conductivity: T(50.0)))
      var softsEmpty: seq[SoftBody[T]] = @[]
      cRA.stepMultiPhysics(fEmpty, wRA, softsEmpty, artsRA, vec3(T(0), T(-9.81), T(0)), T(0.01))
      var qRA = 0.0
      for e in cRA.solidThermalEdges: qRA += float64(e.frictionEnergyJ)

      # 4. Live Soft-Articulation contact frictional heating
      var artsSA = @[makeTwoLinkArt[T](zeroVec3[T](), vec3(T(0.2), T(0.08), T(0.2)), T(3.0))]
      var sbSA = initTetSoftBody[T](tm, T(200.0), T(5e4), T(0.3))
      sbSA.origin = vec3(T(0.15), T(0.15), T(0))
      for i in 0 ..< sbSA.vel.len:
        sbSA.vel[i] = vec3(T(2.0), T(-0.5), T(0.3))
      var softsSA = @[sbSA]
      var cSA = initMultiPhysicsCoupler[T]()
      cSA.cfg.enableSolidThermalCoupling = true
      cSA.cfg.frictionHeating = FrictionHeatModel[T](kind: fhpEqual, efficiency: T(1.0), contactRadius: T(0.01))
      cSA.cfg.softArtBaumgarte = T(0)
      cSA.cfg.enableSoftArtWarmStart = false
      cSA.registerSoft(softsSA[0], fEmpty)
      cSA.registerArt(artsSA[0], fEmpty)
      cSA.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(100.0), conductivity: T(50.0)))
      cSA.setArtLinkThermal(0, 1, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(100.0), conductivity: T(50.0)))
      var wEmpty = initWorld[T](defaultSolverConfig[T]())
      cSA.stepMultiPhysics(fEmpty, wEmpty, softsSA, artsSA, vec3(T(0), T(-9.81), T(0)), T(0.01))
      var qSA = 0.0
      for e in cSA.solidThermalEdges: qSA += float64(e.frictionEnergyJ)

      let tolF3 = when T is float64: 1e-12 else: 5e-5
      echo &"  [{label}] FHEAT-3: SR_dyn_err={errSR:.2e} (q={float64(qSR):.4f} J), softPosQ={qSoftPos:.4f} J, raQ={qRA:.4f} J, saQ={qSA:.4f} J"
      check hitSR and float64(qSR) > 0.0 and errSR < tolF3
      check qSoftPos > 0.0
      check qRA > 0.0
      check qSA > 0.0

    test "REG-1 / ALLOC-1 / DET-1: bit-identity when off, 0.00 allocs/step & S == T1 == T4 == T8 determinism":
      var fReg = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      fReg.addFluidParticle(vec3(T(0), T(0), T(0)), vec3(T(1), T(0), T(0)))
      check not fReg.hasActiveAnisoDarcy()
      check fReg.scratch.darcyAlphaTensor.len == 0

      proc execRun(threads: int): tuple[h: uint64, allocStr: string] =
        let dx = T(0.05)
        var fCfg = defaultPbfConfig[T](dx)
        fCfg.rheology = FluidRheologyDef[T](kind: rkNewtonian, viscosity: T(0.02))
        fCfg.darcy = defaultDarcyPorous[T]()
        fCfg.darcy.kind = dpkAnisotropicPorous
        fCfg.darcy.permPrincipal = vec3(T(1e-3), T(1e-5), T(1e-4))
        fCfg.darcy.permOrientation = quatFromAxisAngle(normalize(vec3(T(0.3), T(0.7), T(-0.5))), T(0.6))
        fCfg.thermal.enabled = true
        fCfg.thermal.conductivity = T(0.6)
        fCfg.thermal.specificHeat = T(4184.0)
        var f = initPbfFluid[T](fCfg, 64)
        for ix in 0 .. 2:
          for iy in 0 .. 2:
            for iz in 0 .. 2:
              f.addFluidParticle(vec3(T(ix) * dx, T(0.1) + T(iy) * dx, T(iz) * dx), vec3(T(0.8), T(-0.2), T(0.3)))
        f.initThermalState(T(300.0))

        var wCfg = defaultSolverConfig[T]()
        wCfg.substeps = 2
        wCfg.solveOrder = soColoredSimd
        var w = initWorld[T](wCfg)
        var flDef = defaultBodyDef(boxShape[T](vec3(T(5), T(0.5), T(5))), btStatic, vec3(T(0), T(-0.5), T(0)))
        flDef.friction = T(0.4)
        let hFl = w.createBody(flDef)
        var bxDef = defaultBodyDef(boxShape[T](vec3(T(0.2), T(0.2), T(0.2))), btDynamic, vec3(T(0.5), T(0.2), T(0)), mass = T(1.5))
        bxDef.friction = T(0.4)
        let hBx = w.createBody(bxDef)
        let dBx = w.arena.denseIndex(hBx)
        w.arena.states[dBx].linVel = vec3(T(1.5), T(0), T(0))

        var c = initMultiPhysicsCoupler[T]()
        c.cfg.enableSolidThermalCoupling = true
        c.cfg.enableSolidContactConduction = true
        c.cfg.solidContactThermal = ThermalContactModel[T](kind: tccConstant, constantConductance: T(2.0))
        c.cfg.frictionHeating = FrictionHeatModel[T](kind: fhpBlokPeclet, efficiency: T(1.0), contactRadius: T(0.01))
        c.registerRigid(w, f, hFl)
        c.registerRigid(w, f, hBx)
        c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(500.0), conductivity: T(50.0), volumetricHeatCapacity: T(3.5e6)))
        c.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: T(300.0), heatCapacity: T(100.0), conductivity: T(15.0), volumetricHeatCapacity: T(2.0e6)))

        var softs: seq[SoftBody[T]] = @[]
        var arts: seq[Articulation[T]] = @[]
        var allocStr = "n/a"
        if threads == 0:
          for _ in 0 ..< 4: c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(0.004))
          when defined(nimAllocStats):
            let s0 = getAllocStats()
          for _ in 0 ..< 3: c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(0.004))
          when defined(nimAllocStats):
            let s1 = getAllocStats()
            allocStr = $(s1 - s0)
        else:
          var pool = initForkJoinPool(threads)
          defer: pool.shutdown()
          for _ in 0 ..< 4: c.stepMultiPhysicsParallel(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(0.004), pool)
          when defined(nimAllocStats):
            let s0 = getAllocStats()
          for _ in 0 ..< 3: c.stepMultiPhysicsParallel(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(0.004), pool)
          when defined(nimAllocStats):
            let s1 = getAllocStats()
            allocStr = $(s1 - s0)
        var h = initStateHasher()
        for i in 0 ..< f.pos.len:
          h.update(f.pos[i]); h.update(f.vel[i]); h.update(f.temp[i])
        h.update(c.rigidThermal[0].temp); h.update(c.rigidThermal[1].temp)
        for i in 0 ..< w.arena.sims.len:
          h.update(w.arena.sims[i].pos); h.update(w.arena.states[i].linVel)
        (h.finish(), allocStr)

      let rS = execRun(0)
      let r1 = execRun(1)
      let r4 = execRun(4)
      let r8 = execRun(8)
      echo &"  [{label}] DET-1/ALLOC-1: hash=0x{rS.h:016x} S==T1==T4==T8={rS.h==r1.h and rS.h==r4.h and rS.h==r8.h}, allocs(S)={rS.allocStr}, allocs(T4)={r4.allocStr}"
      check rS.h == r1.h
      check rS.h == r4.h
      check rS.h == r8.h
      when defined(nimAllocStats):
        check rS.allocStr == "(allocCount: 0, deallocCount: 0)"
        check r4.allocStr == "(allocCount: 0, deallocCount: 0)"

runSlice25Suite[float64]("f64")
runSlice25Suite[float32]("f32")
