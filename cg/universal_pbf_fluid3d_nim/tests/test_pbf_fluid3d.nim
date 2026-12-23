import std/[math, unittest, algorithm]
import ../src/pbf_fluid3d_lib

proc verifyKernels[T: SomeFloat]() =
  let h = T(0.25)
  let nInt = 1000
  let dr = h / T(nInt)
  let intTol = when T is float32: 2e-4 else: 2e-5
  let fdEps = when T is float32: T(1e-4) else: T(1e-7)
  let fdTol = when T is float32: 1e-3 else: 1e-6

  for kind in [fkWendlandC2, fkCubicSpline, fkPoly6Spiky]:
    let k = initFluidKernel[T](h, kind)
    var integral = 0.0
    for i in 0 ..< nInt:
      let r = (T(i) + T(0.5)) * dr
      integral += 4.0 * PI * float64(r) * float64(r) * float64(evalW(k, r)) * float64(dr)
    check abs(integral - 1.0) < intTol
    let g0 = evalGradW(k, zeroPbfVec3[T](), T(0))
    check isFinite(g0) and length(g0) == T(0)
    if kind != fkPoly6Spiky:
      let rv = pbfVec3(T(0.08), T(-0.05), T(0.06))
      let ga = evalGradW(k, rv, length(rv))
      let gfd = pbfVec3(
        (evalW(k, length(rv + pbfVec3(fdEps, T(0), T(0)))) - evalW(k, length(rv - pbfVec3(fdEps, T(0), T(0))))) / (T(2) * fdEps),
        (evalW(k, length(rv + pbfVec3(T(0), fdEps, T(0)))) - evalW(k, length(rv - pbfVec3(T(0), fdEps, T(0))))) / (T(2) * fdEps),
        (evalW(k, length(rv + pbfVec3(T(0), T(0), fdEps))) - evalW(k, length(rv - pbfVec3(T(0), T(0), fdEps)))) / (T(2) * fdEps),
      )
      check float64(length(ga - gfd)) / float64(length(gfd)) < fdTol

suite "universal-pbf-fluid3d-nim":
  test "3D kernel normalization & gradient accuracy (f32 & f64)":
    verifyKernels[float32]()
    verifyKernels[float64]()

  test "Akinci Psi_b and boundary samplers":
    let sp = 0.05
    let k = initFluidKernel[float64](2.1 * sp, fkWendlandC2)
    let sph = sampleSphereBoundary(0.15, sp, insetHalfSpacing = true)
    let box = sampleBoxBoundary(pbfVec3(0.005, 0.10, 0.10), sp, insetHalfSpacing = true)
    let cap = sampleCapsuleBoundary(0.10, 0.08, sp, insetHalfSpacing = true)
    check sph.len >= 12
    check box.len >= 8
    check cap.len >= 12
    let psi = computeAkinciPsi(sph, k, 1000.0)
    check psi.len == sph.len
    for v in psi:
      check v > 0.0

  test "3D tank settling, zero pairing, and deterministic state hash":
    proc runSettling(): (uint64, float64) =
      let sp = 0.05
      var cfg = defaultPbfConfig[float64](sp)
      cfg.substeps = 2
      cfg.iterations = 6
      var f = initPbfFluid[float64](cfg, 125)
      f.addFluidBox(zeroPbfVec3[float64](), 5, 5, 5)
      let tank = sampleTankBoundary(zeroPbfVec3[float64](), pbfVec3(0.25, 0.40, 0.25), sp)
      f.setStaticBoundaries(tank)
      f.reserveFluidScratch(f.pos.len, tank.len)
      for _ in 0 ..< 30:
        f.step(1.0 / 60.0)
      var dMin = 1e9
      for i in 0 ..< f.pos.len:
        check isFinite(f.pos[i]) and isFinite(f.vel[i])
        for j in i + 1 ..< f.pos.len:
          dMin = min(dMin, length(f.pos[i] - f.pos[j]))
      (fluidStateHash(f), dMin / sp)

    let (h1, d1) = runSettling()
    let (h2, _) = runSettling()
    check h1 == h2
    check d1 > 0.50

  test "Morton Z-order periodic sort preserves momentum, particleIds bijection, and determinism":
    let sp = 0.05
    var cfg = defaultPbfConfig[float64](sp)
    cfg.mortonSortInterval = 4
    var f = initPbfFluid[float64](cfg, 125)
    f.addFluidBox(zeroPbfVec3[float64](), 5, 5, 5)
    f.particleIds = newSeq[int32](f.pos.len)
    for i in 0 ..< f.pos.len:
      f.particleIds[i] = int32(i)
      f.vel[i] = pbfVec3(0.2 * sin(float64(i)), -0.1, 0.1 * cos(float64(i)))
    var p0 = zeroPbfVec3[float64]()
    for v in f.vel: p0 = p0 + v * f.particleMass
    f.sortParticlesMorton()
    var p1 = zeroPbfVec3[float64]()
    var seen = newSeq[bool](f.pos.len)
    for i in 0 ..< f.pos.len:
      p1 = p1 + f.vel[i] * f.particleMass
      let id = int(f.particleIds[i])
      check id >= 0 and id < f.pos.len and not seen[id]
      seen[id] = true
    check length(p1 - p0) < 1e-13
    let tank = sampleTankBoundary(zeroPbfVec3[float64](), pbfVec3(0.25, 0.40, 0.25), sp)
    f.setStaticBoundaries(tank)
    for _ in 0 ..< 10:
      f.step(1.0 / 60.0)
    check fluidStateHash(f) != 0'u64

  test "ContigSlab normal (96) & forced-overflow (16) exactness and physical equivalence (f32 & f64)":
    proc verifySlab[T: SomeFloat]() =
      let sp = T(0.05)
      for maxSlab in [96'i32, 16'i32]:
        var cfg = defaultPbfConfig[T](sp)
        cfg.substeps = 2; cfg.iterations = 4
        cfg.useSlabSimd = true; cfg.slabMaxPerParticle = maxSlab
        var f = initPbfFluid[T](cfg, 216)
        f.addFluidBox(zeroPbfVec3[T](), 6, 6, 6)
        let tank = sampleTankBoundary(zeroPbfVec3[T](), pbfVec3(T(0.45), T(0.45), T(0.45)), sp)
        f.setStaticBoundaries(tank)
        f.reserveFluidScratch(f.pos.len, tank.len)
        f.step(T(1.0 / 60.0))

        let nf = f.pos.len
        for i in 0 ..< nf:
          f.scratch.pred[i] = f.pos[i]
          f.scratch.predX[i] = f.pos[i].x; f.scratch.predY[i] = f.pos[i].y; f.scratch.predZ[i] = f.pos[i].z
        f.fluidGrid.rebuildFluidGridSoa(
          f.scratch.predX.toOpenArray(0, nf - 1),
          f.scratch.predY.toOpenArray(0, nf - 1),
          f.scratch.predZ.toOpenArray(0, nf - 1),
        )
        f.scratch.ffSlab.maxSlab = maxSlab
        f.fluidGrid.queryFluidNeighborsSlab(
          f.scratch.predX.toOpenArray(0, nf - 1),
          f.scratch.predY.toOpenArray(0, nf - 1),
          f.scratch.predZ.toOpenArray(0, nf - 1),
          f.kernel.h, true, f.scratch.ffSlab,
        )
        f.fluidGrid.queryFluidNeighbors(
          f.scratch.pred.toOpenArray(0, nf - 1),
          f.scratch.pred.toOpenArray(0, nf - 1),
          f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
        )
        for i in 0 ..< nf:
          var a: seq[int32] = @[]
          for j in f.fluidNeighbors(i): a.add(j)
          var b: seq[int32] = @[]
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]): b.add(f.scratch.ffIdx[k])
          a.sort(); b.sort()
          check a == b
        if maxSlab == 16'i32:
          check f.scratch.ffSlab.hasOverflow
        else:
          check not f.scratch.ffSlab.hasOverflow

      # Physical equivalence: useSlabSimd = true vs false
      var cfgA = defaultPbfConfig[T](sp); cfgA.useSlabSimd = true; cfgA.iterations = 4
      var cfgB = cfgA; cfgB.useSlabSimd = false
      var fA = initPbfFluid[T](cfgA, 125); var fB = initPbfFluid[T](cfgB, 125)
      fA.addFluidBox(zeroPbfVec3[T](), 5, 5, 5); fB.addFluidBox(zeroPbfVec3[T](), 5, 5, 5)
      let tank = sampleTankBoundary(zeroPbfVec3[T](), pbfVec3(T(0.35), T(0.40), T(0.35)), sp)
      fA.setStaticBoundaries(tank); fB.setStaticBoundaries(tank)
      fA.step(T(1.0 / 60.0)); fB.step(T(1.0 / 60.0))
      var maxDiff = T(0)
      for i in 0 ..< fA.pos.len:
        maxDiff = max(maxDiff, length(fA.pos[i] - fB.pos[i]))
      let tol = when T is float64: T(1e-13) else: T(1e-5)
      check maxDiff < tol

    verifySlab[float32]()
    verifySlab[float64]()

  test "v1.3.0 Multiphase volume-fraction XPBD-PBF, Cleary XSPH, cohesion, Morton & CFL (f32 & f64)":
    proc verifyV13[T: SomeFloat]() =
      let sp = T(0.05)
      let dt = T(1.0 / 60.0)
      # 1. 50:1 density ratio zero-g stability
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = zeroPbfVec3[T]()
      cfg.substeps = 2; cfg.iterations = 6
      var f50 = initPbfFluid[T](cfg, 256)
      let pL = f50.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.02), vorticityEps: T(0)))
      let pH = f50.addFluidPhase(FluidPhaseDef[T](restDensity: T(50000.0), xsphViscosity: T(0.02), vorticityEps: T(0)))
      f50.addFluidBox(pbfVec3(T(0.05), T(0.05), T(0.05)), 3, 3, 3, pL)
      f50.addFluidBox(pbfVec3(T(0.20), T(0.05), T(0.05)), 3, 3, 3, pH)
      let tank = sampleTankBoundary(zeroPbfVec3[T](), pbfVec3(T(0.40), T(0.25), T(0.25)), sp, layers = 1, openTop = false)
      f50.setStaticBoundaries(tank)
      for _ in 0 ..< 15: f50.step(dt)
      for i in 0 ..< f50.pos.len:
        check f50.vel[i].isFinite
        check length(f50.vel[i]) < T(2.0)

      # 2. 10:1 momentum conservation (PBF + Cleary XSPH + Akinci cohesion)
      var fm = initPbfFluid[T](cfg, 128)
      let mL = fm.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.05), vorticityEps: T(0)))
      let mH = fm.addFluidPhase(FluidPhaseDef[T](restDensity: T(5000.0), xsphViscosity: T(0.02), vorticityEps: T(0)))
      fm.setPhaseCohesion(mL, mL, T(0.15))
      fm.setPhaseCohesion(mH, mH, T(0.15))
      fm.setPhaseCohesion(mL, mH, T(0.05))
      fm.addFluidBox(pbfVec3(T(0.0), T(0.0), T(0.0)), 3, 3, 3, mL, vel = pbfVec3(T(1.5), T(0), T(0)))
      fm.addFluidBox(pbfVec3(T(0.20), T(0.04), T(0.02)), 3, 3, 3, mH, vel = pbfVec3(T(-0.8), T(0), T(0)))
      var p0 = zeroPbfVec3[T]()
      for i in 0 ..< fm.pos.len: p0 = p0 + fm.vel[i] * fm.pMass[i]
      for _ in 0 ..< 15: fm.step(dt)
      var p1 = zeroPbfVec3[T]()
      for i in 0 ..< fm.pos.len: p1 = p1 + fm.vel[i] * fm.pMass[i]
      let tolP = when T is float64: T(1e-11) else: T(1e-3)
      check length(p1 - p0) < tolP

      # 3. Single-phase parity
      var cfgS = defaultPbfConfig[T](sp)
      cfgS.xsphViscosity = T(0); cfgS.vorticityEps = T(0)
      var fs = initPbfFluid[T](cfgS, 128)
      var fm1 = initPbfFluid[T](cfgS, 128)
      let p0Id = fm1.addFluidPhase(FluidPhaseDef[T](restDensity: cfgS.restDensity, xsphViscosity: T(0), vorticityEps: T(0)))
      fs.addFluidBox(pbfVec3(T(0.05), T(0.05), T(0.05)), 4, 4, 4)
      fm1.addFluidBox(pbfVec3(T(0.05), T(0.05), T(0.05)), 4, 4, 4, p0Id)
      fs.setStaticBoundaries(tank); fm1.setStaticBoundaries(tank)
      for _ in 0 ..< 3: fs.step(dt); fm1.step(dt)
      var maxD = T(0)
      for i in 0 ..< fs.pos.len: maxD = max(maxD, length(fs.pos[i] - fm1.pos[i]))
      let tolEq = when T is float64: T(1e-13) else: T(1e-5)
      check maxD < tolEq

      # 4. CFL Design A & Design B jet containment
      for mode in [pcmFrameLevel, pcmMidFrame]:
        var cCfg = defaultPbfConfig[T](sp)
        cCfg.gravity = zeroPbfVec3[T]()
        cCfg.enableCfl = true; cCfg.cflMode = mode; cCfg.cflMaxSubsteps = 24
        var fc = initPbfFluid[T](cCfg, 128)
        fc.addFluidBox(pbfVec3(T(0.10), T(0.10), T(0.10)), 3, 3, 3, vel = pbfVec3(T(15.0), T(0), T(0)))
        let jTank = sampleTankBoundary(zeroPbfVec3[T](), pbfVec3(T(0.40), T(0.35), T(0.35)), sp, layers = 1, openTop = false)
        fc.setStaticBoundaries(jTank)
        for _ in 0 ..< 6: fc.step(dt)
        for p in fc.pos:
          check p.x <= T(0.42) and p.x >= T(-0.02)

    verifyV13[float32]()
    verifyV13[float64]()


  test "v1.5.0 implicit Cleary-Monaghan Delta-T PCG & Voller-Prakash latent heat":
    proc verifyV15[T: SomeFloat]() =
      let sp = T(0.05)
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = zeroPbfVec3[T]()
      var f = initPbfFluid[T](cfg, 64)
      f.addFluidBox(pbfVec3(T(0), T(0), T(0)), 4, 3, 3)
      var tp = defaultPbfThermalPhase[T]()
      tp.conductivity = T(150.0); tp.specificHeat = T(1000.0)
      tp.latentHeat = T(50000.0); tp.tSolidus = T(1002.0); tp.tLiquidus = T(1006.0)
      var ts = initPbfThermalState(f, tp, T(1000.0))
      for i in 0 ..< f.pos.len:
        let t0 = if f.pos[i].x < T(0.075): T(1000.0) else: T(1010.0)
        ts.temp[i] = t0
        ts.enthalpy[i] = pbfEnthalpyFromTemp(tp, t0)
        ts.liquidFrac[i] = pbfEvalEnthalpy(tp, ts.enthalpy[i]).liquidFrac
      var h0 = T(0)
      for h in ts.enthalpy: h0 += h
      let iters = applyPbfThermalImplicitPcg(f, ts, tp, T(0.1))
      check iters > 0
      var h1 = T(0)
      for i in 0 ..< f.pos.len:
        h1 += ts.enthalpy[i]
        check ts.temp[i] >= T(1000.0) - T(1e-4) and ts.temp[i] <= T(1010.0) + T(1e-4)
      let relH = abs(h1 - h0) / abs(h0)
      check relH < (when T is float32: T(1e-5) else: T(1e-13))
    verifyV15[float32]()
    verifyV15[float64]()

  test "v1.6.0 symmetric thermal expansion, CSS Marangoni & stiff Stefan-Boltzmann surface BCs":
    proc verifyV16[T: SomeFloat]() =
      let sp = T(0.05)
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = zeroPbfVec3[T]()
      var f = initPbfFluid[T](cfg, 64)
      for ix in -1 .. 1:
        for iy in -1 .. 1:
          for iz in -1 .. 1:
            f.addFluidParticle(pbfVec3(T(ix) * sp * T(0.95), T(iy) * sp * T(0.95), T(iz) * sp * T(0.95)))
      var tp = defaultPbfThermalPhase[T]()
      tp.specificHeat = T(500.0)
      var ts = initPbfThermalState(f, tp, T(300.0))
      for i in 0 ..< f.pos.len:
        ts.temp[i] = T(300.0) + T(60.0) * (f.pos[i].x / sp)
        ts.enthalpy[i] = pbfEnthalpyFromTemp(tp, ts.temp[i])
      var surf = initPbfSurfaceState[T](f.pos.len)

      # Symmetric thermal expansion momentum conservation
      var com0 = zeroPbfVec3[T]()
      for p in f.pos: com0 = com0 + p
      var bExp = defaultPbfBuoyancy[T]()
      bExp.kind = pbkThermalExpansion; bExp.beta = T(2e-3); bExp.tRef = T(300.0)
      applyPbfThermalExpansionIter(f, ts, surf, bExp)
      var com1 = zeroPbfVec3[T]()
      for p in f.pos: com1 = com1 + p
      let tol = when T is float32: T(1e-5) else: T(1e-13)
      check length(com1 - com0) <= tol

      # Conservative CSS Marangoni linear momentum conservation
      computePbfSurfaceUnityGrad(f, surf)
      var mar = defaultPbfMarangoni[T]()
      mar.enabled = true; mar.sigmaT = T(-2e-3); mar.tRef = T(300.0)
      applyPbfMarangoniCss(f, ts, surf, mar, T(1e-3))
      var pSum = zeroPbfVec3[T]()
      for v in f.vel: pSum = pSum + v * f.particleMass
      check length(pSum) <= tol

      # Stiff Stefan-Boltzmann radiation stays > T_amb
      var sbc = defaultPbfThermalSurfaceBc[T]()
      sbc.enabled = true; sbc.emissivity = T(0.9); sbc.tAmbient = T(300.0)
      for i in 0 ..< f.pos.len:
        ts.temp[i] = T(1500.0)
        ts.enthalpy[i] = pbfEnthalpyFromTemp(tp, T(1500.0))
      let iters = applyPbfThermalSurfaceBcStep(f, ts, tp, surf, sbc, T(50.0))
      check iters > 0
      for i in 0 ..< f.pos.len:
        check ts.temp[i] > T(300.0)
    verifyV16[float32]()
    verifyV16[float64]()

  test "v1.7.0 interfacial Hu-Adams CSS conservation, Carman-Kozeny arrest & multi-physics CFL (f32 & f64)":
    proc verifyV17[T: SomeFloat]() =
      let sp = T(0.05)
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = zeroPbfVec3[T]()
      var f = initPbfFluid[T](cfg, 64)
      var phaseId: seq[uint16] = @[]
      var pMass: seq[T] = @[]
      var temp: seq[T] = @[]
      let phaseRho0 = @[T(1000), T(10000)] # 10:1 density ratio
      for ix in 0 ..< 4:
        for iy in 0 ..< 3:
          for iz in 0 ..< 3:
            let pid = if ix < 2: 0'u16 else: 1'u16
            f.addFluidParticle(pbfVec3(T(ix) * sp, T(iy) * sp, T(iz) * sp))
            phaseId.add(pid)
            pMass.add(phaseRho0[int(pid)] * sp * sp * sp)
            temp.add(T(300) + T(20) * T(ix))
      var pMat = newSeq[PbfInterfacialPairDef[T]](4)
      for k in 0 ..< 4: pMat[k] = defaultPbfInterfacialPair[T]()
      pMat[1].sigma0 = T(0.05); pMat[1].sigmaT = T(-0.0005); pMat[1].tRef = T(300)
      pMat[2] = pMat[1]
      applyPbfInterfacialCss(f, phaseId, pMass, phaseRho0, pMat, temp, T(0.001))
      var pSum = zeroPbfVec3[T]()
      for i in 0 ..< f.vel.len: pSum = pSum + f.vel[i] * pMass[i]
      let tol = when T is float32: T(1e-6) else: T(1e-13)
      check length(pSum) <= tol

      # Carman-Kozeny Darcy arrest at fl = 0
      f.vel[0] = pbfVec3(T(1.0), T(0), T(0))
      var d = defaultPbfDarcy[T](); d.kind = pdkMushyCarmanKozeny; d.mushyCoeff = T(1.6e6); d.mushyEps = T(1e-3)
      var fl = newSeq[T](f.vel.len) # all 0.0 (solid)
      applyPbfDarcyArrest(f, d, fl, T(6093), T(0), T(0.01))
      check length(f.vel[0]) < T(1e-3)

      # Multi-physics CFL raises nSub on stiff capillary
      var mp = defaultPbfMultiPhysicsCfl[T](); mp.enableCapillary = true
      let nSub = computePbfMultiPhysicsCflSubsteps(T(1) / T(60), T(0.01), T(0.021), T(0), T(9.81), T(0), T(0), T(100), T(0.5), T(0), T(0.45), 1, 64, mp)
      check nSub == 4
    verifyV17[float32]()
    verifyV17[float64]()

  test "v1.8.0: TL-CSS wetting, Robin-Cleary wall conductance & lockstep static-boundary Morton sort (f32 & f64)":
    proc verifyV18[T: SomeFloat]() =
      let w60 = initPbfWettingModel[T](T(0.0728), T(60.0) * T(PI) / T(180.0))
      let fTl = evalPbfTripleLineYoungForce(T(1e-6), w60.sigma0, cos(w60.contactAngleRad), T(100.0), w60.xiWallTl, pbfVec3(T(0), T(0), T(1)), pbfVec3(T(-10), T(0), T(0)))
      check fTl.z > T(0) and abs(fTl.x) <= T(1e-12)
      check evalPbfRobinWallConductance(T(10), T(0), T(0), T(0.01), T(0.5)) == T(0)
      check evalPbfRobinWallConductance(T(10), T(400), T(50), T(0.01), T(0.5)) > T(0)
      # Lockstep Morton sort bijection
      var pos = @[pbfVec3(T(0.2), T(0), T(0)), pbfVec3(T(0.0), T(0), T(0)), pbfVec3(T(0.1), T(0), T(0))]
      var psi = @[T(1), T(2), T(3)]
      var tmp = @[T(400), T(300), T(350)]
      var cnd = @[T(400), T(0), T(1.5)]
      var rob = @[T(10), T(20), T(30)]
      var flx = @[T(100), T(200), T(300)]
      var nrm = @[pbfVec3(T(1), T(0), T(0)), pbfVec3(T(0), T(1), T(0)), pbfVec3(T(0), T(0), T(1))]
      sortPbfStaticBoundariesMortonLockstep(pos, psi, tmp, cnd, rob, flx, nrm, T(0.05))
      check pos[0].x == T(0.0) and psi[0] == T(2) and tmp[0] == T(300) and cnd[0] == T(0) and rob[0] == T(20) and flx[0] == T(200) and nrm[0].y == T(1)
    verifyV18[float32]()
    verifyV18[float64]()

test "v1.9.0: Dynamic TL-CSS wetting Galilean invariance & thermocapillary sensitivity (f32 & f64)":
  proc runV19[T: SomeFloat]() =
    var cfg = defaultPbfConfig[T](T(0.05))
    cfg.restDensity = T(1000.0)
    var fRest = initPbfFluid[T](cfg, 4)
    var fBoost = initPbfFluid[T](cfg, 4)
    fRest.pos = @[pbfVec3(T(0.0), T(0.05), T(0.0)), pbfVec3(T(0.05), T(0.05), T(0.0))]
    fRest.vel = @[pbfVec3(T(0.2), T(0.0), T(0.0)), pbfVec3(T(0.2), T(0.0), T(0.0))]
    let boost = pbfVec3(T(1.5), T(-0.7), T(0.4))
    fBoost.pos = fRest.pos
    fBoost.vel = @[fRest.vel[0] + boost, fRest.vel[1] + boost]
    let dPos = @[pbfVec3(T(0.0), T(0.0), T(0.0)), pbfVec3(T(0.05), T(0.0), T(0.0))]
    let dPsi = @[T(0.125), T(0.125)]
    let dVelRest = @[zeroPbfVec3[T](), zeroPbfVec3[T]()]
    let dVelBoost = @[boost, boost]
    var w = initPbfWettingModel[T](T(0.0728), T(80.0) * T(PI) / T(180.0))
    w.thetaRecRad = T(50.0) * T(PI) / T(180.0)
    w.thetaAdvRad = T(110.0) * T(PI) / T(180.0)
    w.hysteresisVelScale = T(0.01)
    w.coxVoinovLogRatio = T(8.0)
    w.coxVoinovViscosity = T(0.001)
    var outRest, outBoost: seq[PbfVec3[T]]
    applyPbfDynamicTripleLineWetting(fRest, w, dPos, dPsi, dVelRest, newSeq[T](0), T(0.001), T(0.001), outRest)
    applyPbfDynamicTripleLineWetting(fBoost, w, dPos, dPsi, dVelBoost, newSeq[T](0), T(0.001), T(0.001), outBoost)
    let tol = when T is float32: T(1e-6) else: T(1e-14)
    for i in 0 ..< outRest.len:
      check length(outRest[i] - outBoost[i]) <= tol
    check length(outRest[0]) > T(0)
  runV19[float32]()
  runV19[float64]()

suite "v1.10.0 Anisotropic SPD Darcy-Forchheimer Arrest":
  test "Anisotropic principal permeability tensor refraction & float32/float64 parity":
    var f64 = initPbfFluid[float64]()
    addFluidParticle(f64, pbfVec3(0.0, 0.0, 0.0), pbfVec3(1.0, 1.0, 0.0))
    var d64 = defaultPbfDarcy[float64]()
    d64.kind = pdkAnisotropicPorous
    d64.permPrincipal = pbfVec3(1e-3, 1e-5, 1e-4)
    d64.forchheimer = 0.25
    applyPbfAnisoDarcyArrest(f64, d64, 1000.0, 1.0, 0.1)
    check f64.vel[0].x > f64.vel[0].y * 3.0 and f64.vel[0].x < 1.0

    var f32 = initPbfFluid[float32]()
    addFluidParticle(f32, pbfVec3(0.0'f32, 0.0'f32, 0.0'f32), pbfVec3(1.0'f32, 1.0'f32, 0.0'f32))
    var d32 = defaultPbfDarcy[float32]()
    d32.kind = pdkAnisotropicPorous
    d32.permPrincipal = pbfVec3(1e-3'f32, 1e-5'f32, 1e-4'f32)
    d32.forchheimer = 0.25'f32
    applyPbfAnisoDarcyArrest(f32, d32, 1000.0'f32, 1.0'f32, 0.1'f32)
    check abs(float64(f32.vel[0].x) - f64.vel[0].x) < 1e-5

  test "v1.11.0: Conservative P1/Rosseland T^4 fluid-fluid radiative pair exchange (f64 & f32)":
    let pm = PbfParticipatingMediaDef[float64](kind: pbfPmkP1Diffusion, absorptionKappa: 1.0, extinctionBeta: 2.0, enableP1FluidDiffusion: true)
    check hasPbfParticipatingP1(pm)
    let w = evalPbfP1PairExchange(2.0, 2.0, 0.01, 0.01, 10.0, 0.04, 1e-4)
    check w > 0.0
    let (qIJ, jMaj) = evalPbfP1FluxAndMajorant(w, 900.0, 600.0)
    let (qJI, jMajJI) = evalPbfP1FluxAndMajorant(w, 600.0, 900.0)
    check abs(qIJ + qJI) < 1e-14
    check abs(jMaj - jMajJI) < 1e-14
    check jMaj > 0.0 and qIJ > 0.0
    let w32 = evalPbfP1PairExchange(2.0'f32, 2.0'f32, 0.01'f32, 0.01'f32, 10.0'f32, 0.04'f32, 1e-4'f32)
    let (q32, _) = evalPbfP1FluxAndMajorant(w32, 900.0'f32, 600.0'f32)
    check abs(float64(q32) - qIJ) / qIJ < 1e-5

  test "v1.12.0: Vapor-plume buoyancy, Harmathy/SN semi-implicit drag, Ranz-Marshall condensation & flux-limited P1":
    var vp = defaultPbfVaporPlume[float64]()
    vp.buoyancyKind = pbfVbkVirtualMass; vp.enableDrag = true; vp.enableCondensation = true
    let ab = evalPbfVaporBuoyancyAccel(vp, 1.0, pbfVec3(0.0, -9.81, 0.0))
    check ab.y > 18.0 and ab.y <= 19.63
    check abs(evalPbfHarmathyTerminalVel(vp, 9.81) - 0.239708) < 1e-3
    let damp = evalPbfSemiImplicitDragFactor(vp, 1.0, 0.2, 9.81, 0.01)
    check damp > 0.0 and damp < 1.0
    check evalPbfRanzMarshallCondConductance(vp, 0.02, 0.0, 8e-6, 8e-6, 0.1) > 0.0
    check evalPbfFluxLimitedP1Weight(0.05, 8e-6, 8e-6, true) <= pow(8e-6, 2.0 / 3.0) + 1e-12
    check evalPbfFluxLimitedP1Weight(0.05, 8e-6, 8e-6, false) == 0.05

  test "v1.13.0: Conservative M-matrix species conductance, suction-clamped pressure & logistic Schnerr-Sauer":
    let g = evalPbfSpeciesPairConductance(0.0004, 0.04, 8e-6, 8e-6, 2e-5)
    check g > 0.0
    check evalPbfSpeciesPairConductance(0.0020, 0.04, 8e-6, 8e-6, 2e-5) == 0.0
    let pStag = evalPbfLocalCavPressure(0.0, 8e-6, 1e-3, 101325.0, 100.0, 998.0, 10.0, 1.0, pbfVec3(0.0, 0.0, 0.0), pbfVec3(0.0, 0.0, 0.0))
    let pSuc = evalPbfLocalCavPressure(0.0, 8e-6, 1e-3, 101325.0, 100.0, 998.0, 10.0, 1.0, pbfVec3(16.0, 0.0, 0.0), pbfVec3(0.0, 0.0, 0.0))
    check abs(pStag - 101325.0) < 1e-9 and pSuc < 101325.0
    let ssGrow = evalPbfSchnerrSauerLogistic(0.0, 500.0, 2338.0, 1e-4, 998.0, 0.02, 1.0, 0.2, 1e11, 1e-3)
    check ssGrow.fv > 0.0 and ssGrow.alphaV > 0.0 and ssGrow.alphaV < 1.0
    let ssCond = evalPbfSchnerrSauerLogistic(ssGrow.fv, 101325.0, 2338.0, 1e-4, 998.0, 0.02, 1.0, 0.2, 1e11, 1e-2)
    check ssCond.alphaV < ssGrow.alphaV

  test "v1.14.0: Bounded exponential-Euler soot kinetics & exothermic combustion heat release":
    var so = defaultPbfSootKinetics[float64]()
    so.enabled = true
    let st = stepPbfSootAndCombustion(so, 1e-6, 0.05, 0.23, 1400.0, 0.01, 0.01)
    check st.fvNew >= 0.0 and st.fvNew <= so.fvMax
    check st.yFuelNew >= 0.0 and st.yFuelNew < 0.05
    check st.yOxNew >= 0.0 and st.yOxNew < 0.23
    check st.qCombJ > 0.0

suite "Slice 33 Lazy Cavitation Acoustic Telemetry & Morton Permutation (v1.15.0)":
  test "ensure, permute, and clear preserve particle telemetry":
    var tel = PbfCavitationTelemetry[float64]()
    ensurePbfCavitationTelemetry(tel, 4)
    tel.acImpulseSigned = @[-1.0, 2.0, -3.0, 4.0]
    tel.eAcoustic = @[0.1, 0.2, 0.3, 0.4]
    tel.sPeak = @[10.0, 20.0, 30.0, 40.0]
    tel.tPeakRel = @[1e-5, 2e-5, 3e-5, 4e-5]
    permutePbfCavitationTelemetry(tel, [3, 1, 0, 2])
    check tel.acImpulseSigned == @[4.0, 2.0, -1.0, -3.0]
    check tel.eAcoustic == @[0.4, 0.2, 0.1, 0.3]
    check tel.sPeak == @[40.0, 20.0, 10.0, 30.0]
    clearPbfCavitationTelemetry(tel)
    check tel.acImpulseSigned == @[0.0, 0.0, 0.0, 0.0]

  test "Slice 34: 2-step species Morton permutation & 2-pass flux-limited upwind thermophoresis":
    var sp: PbfTwoStepSpeciesSoa[float64]
    ensurePbfTwoStepSpecies(sp, 3)
    sp.coFrac = @[0.01, 0.02, 0.03]
    sp.co2Frac = @[0.10, 0.20, 0.30]
    permutePbfTwoStepSpecies(sp, [2, 0, 1])
    check sp.coFrac == @[0.03, 0.01, 0.02]
    check sp.co2Frac == @[0.30, 0.10, 0.20]

    # 2-cell stiff 50x-CFL volume conservation + positivity + cold-wall deposition
    var fv = @[5e-5, 5e-5]
    let vol = @[1e-4, 1e-4]
    let csrOff = @[0'i32, 1'i32, 2'i32]
    let csrIdx = @[1'i32, 0'i32]
    let uRates = @[-2e-3, 2e-3]
    let wRates = @[1e-3, 0.0]
    var wFoul = @[0.0, 0.0]
    var sc: PbfThermophoresisScratch[float64]
    let v0 = vol[0] * fv[0] + vol[1] * fv[1]
    stepPbfFluxLimitedUpwindThermophoresis(fv, vol, csrOff, csrIdx, uRates, wRates, 5.0, sc, wFoul)
    let v1 = vol[0] * fv[0] + vol[1] * fv[1] + wFoul[0] + wFoul[1]
    check fv[0] >= 0.0 and fv[1] >= 0.0
    check wFoul[0] > 0.0 and wFoul[1] == 0.0
    check abs(v1 - v0) / v0 < 1e-14

  test "Slice 35 (v1.17.0): Bjerknes Morton permutation & 2-pass wall soot burn-off conservation":
    var bj: PbfBjerknesSoa[float64]
    ensurePbfBjerknesSoa(bj, 3)
    bj.cavVdotMean = @[1.0, 2.0, 3.0]
    bj.cavSMeanPrev = @[-0.5, 0.25, 0.75]
    permutePbfBjerknesSoa(bj, [2, 0, 1])
    check bj.cavVdotMean == @[3.0, 1.0, 2.0]
    check bj.cavSMeanPrev == @[0.75, -0.5, 0.25]
    let fMass = @[0.01, 0.01]
    var fYO2 = @[0.20, 0.20]
    var fCo = @[0.0, 0.0]
    var fCo2 = @[0.0, 0.0]
    var fQ = @[0.0, 0.0]
    var wVol = @[1e-6]
    let sbOff = @[0'i32, 1'i32, 2'i32]
    let sbIdx = @[0'i32, 0'i32]
    let sbW = @[0.6, 0.4]
    var sc: PbfWallBurnOffScratch
    let mC0 = 1800.0 * wVol[0]
    stepPbfTwoPassWallBurnOff(fMass, fYO2, fCo, fCo2, fQ, sbOff, sbIdx, sbW, wVol, @[5e-4], @[2.664], @[0.0], @[3.664], @[3.276e7], 1800.0, 10.0, sc)
    let mCBurned = mC0 - 1800.0 * wVol[0]
    let mCO2Made = fMass[0] * fCo2[0] + fMass[1] * fCo2[1]
    check mCBurned > 0.0
    check fYO2[0] >= 0.0 and fYO2[1] >= 0.0
    check abs(mCO2Made - 3.664 * mCBurned) < 1e-12

  test "Slice 36 (v1.18.0) wall-cake spallation volume & momentum conservation":
    let fMass = @[1.0e-5, 1.0e-5]
    let fVol = @[1.0e-5, 1.0e-5]
    var fVel = @[pbfVec3(5.0, 0.0, 0.0), pbfVec3(5.0, 0.0, 0.0)]
    var fSoot = @[0.0, 0.0]
    var fPart = @[0.0, 0.0]
    var wVol = @[2.0e-8]
    let sbOff = @[0'i32, 1'i32, 2'i32]
    let sbIdx = @[0'i32, 0'i32]
    let sbW = @[1.0, 1.0]
    let pInit = fMass[0] * fVel[0].x + fMass[1] * fVel[1].x
    var sc: PbfWallSpallationScratch
    applyPbfWallSpallationExchange(
      fMass, fVol, fVel, fSoot, fPart, wVol, sbOff, sbIdx, sbW,
      @[2.0e-9], @[6.0e-9], 1800.0, 0.25, true, sc,
    )
    let vFluid = (fSoot[0] + fPart[0]) * fVol[0] + (fSoot[1] + fPart[1]) * fVol[1]
    check abs((wVol[0] + vFluid) - 2.0e-8) < 1e-20
    let pAfter = (fMass[0] + 1800.0 * (fSoot[0] + fPart[0]) * fVol[0]) * fVel[0].x +
                 (fMass[1] + 1800.0 * (fSoot[1] + fPart[1]) * fVol[1]) * fVel[1].x
    check abs(pAfter - pInit) / pInit < 1e-14

  test "Slice 37 deterministic 2-pass upwind flake drift & wall re-deposition (v1.19.0)":
    let h = 0.04
    let fPos = @[pbfVec3(0.0, 0.03, 0.0), pbfVec3(0.0, 0.01, 0.0)]
    let fVol = @[1e-6, 1e-6]
    let vpm = @[pbfVec3(0.0, -0.05, 0.0), pbfVec3(0.0, -0.05, 0.0)]
    var alpha = @[0.02, 0.01]
    let wPos = @[pbfVec3(0.0, 0.0, 0.0)]
    let wNrm = @[pbfVec3(0.0, 1.0, 0.0)]
    let wArea = @[4e-4]
    let wTurb = @[0.0]
    let wStick = @[0.8]
    var wFoul = @[0.0]
    let ffOff = @[0'i32, 1'i32, 2'i32]
    let ffIdx = @[1'i32, 0'i32]
    let sbOff = @[0'i32, 0'i32, 1'i32]
    let sbIdx = @[0'i32]
    var sc: PbfFlakeDriftScratch
    let vInit = fVol[0] * alpha[0] + fVol[1] * alpha[1]
    for _ in 0 ..< 20:
      applyPbfFlakeDriftExchange(fPos, fVol, vpm, alpha, wPos, wNrm, wArea, wTurb, wStick, wFoul, ffOff, ffIdx, sbOff, sbIdx, h, 0.01, true, sc)
    let vEnd = fVol[0] * alpha[0] + fVol[1] * alpha[1] + wFoul[0]
    check abs(vEnd - vInit) / vInit < 1e-14
    check alpha[0] >= 0.0 and alpha[1] >= 0.0
    check wFoul[0] > 0.0

suite "Shields bed resuspension pickup":
  test "conservative bed -> fluid pickup with packing headroom":
    let fVol = @[1e-6, 1e-6]
    var fAlpha = @[0.0, 0.0]
    var fBins = newSeq[array[PbfMaxBedBins, float64]](2)
    var bed = @[[1e-7, 1e-7, 1e-7, 0.0]]
    var bedTot = @[3e-7]
    let req = @[[1e-9, 1e-9, 0.0, 0.0]]
    let sbOff = @[0'i32, 1, 2]
    let sbIdx = @[0'i32, 0]
    let sbW = @[1.0, 1.0]
    var sc: PbfBedResuspensionScratch
    let v0 = fVol[0]*fAlpha[0] + fVol[1]*fAlpha[1] + bedTot[0]
    for _ in 0 ..< 5:
      applyPbfShieldsBedPickup(fVol, fAlpha, fBins, bed, bedTot, req, sbOff, sbIdx, sbW, 3, 0.6, sc)
    let v1 = fVol[0]*fAlpha[0] + fVol[1]*fAlpha[1] + bedTot[0]
    check abs(v1 - v0) / v0 < 1e-14
    check bed[0][0] < 1e-7 and bed[0][2] == 1e-7
    check fBins[0][0] > 0.0 and abs(fBins[0][0] - fBins[1][0]) < 1e-18
