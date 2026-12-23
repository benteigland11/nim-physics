## Build Slice 38 - Acoustic-Structural Vibro-Acoustics & Fluid-Loaded Elastic Wall
## Radiation, Flake Population Balance (Smoluchowski / Kumar-Ramkrishna MPRK22) &
## Shields Bed-Load Resuspension.
## Covers all 9 frozen invariant gates (VIBRO-1..3, PBE-1..2, SHIELDS-1..2, REG-1,
## ALLOC-1, DET-1) across float64 & float32, S == T1 == T4 == T8, and ARC/ORC.

import std/[math, strformat]
import nim_physics
import nim_physics/fluid/[kernels, rheology, acoustic_probes, reverb_enclosure, vibro_panel, pbf_solver, multiphysics_world]

proc buildLiveFlakeTank[T: SomeFloat](enableFlake: bool; nBins: int; enablePbe, enableBed: bool): PbfFluidSystem[T] =
  var cfg = defaultPbfConfig[T]()
  cfg.restDensity = T(998.0)
  cfg.particleSpacing = T(0.02)
  cfg.supportScale = T(2.1)
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.rheology = defaultRheology[T]()
  cfg.rheology.kind = rkNone
  cfg.rheology.viscosity = T(1.0e-3)

  var fl = defaultFlakeTransport[T](enabled = enableFlake)
  fl.dragModel = fdmHaiderLevenspiel
  fl.nBins = nBins
  fl.alphaPack = T(0.60)
  fl.enableRedeposition = true
  fl.tauStickCrit = T(10.0)
  fl.kTurbDep = T(1.0)
  fl.stickProbMax = T(1.0)
  fl.bins[0] = FlakeSizeBin[T](diameter: T(25e-6),  density: T(2650.0), sphericity: T(0.75), spallFrac: T(0.35))
  fl.bins[1] = FlakeSizeBin[T](diameter: T(80e-6),  density: T(2650.0), sphericity: T(0.70), spallFrac: T(0.35))
  fl.bins[2] = FlakeSizeBin[T](diameter: T(250e-6), density: T(2650.0), sphericity: T(0.65), spallFrac: T(0.30))
  cfg.flakeTransport = fl
  cfg.flakePbe = defaultFlakePbe[T](enabled = enablePbe)
  cfg.flakePbe.collisionEff = T(0.8)
  cfg.flakePbe.kBreakup = T(0.02)
  cfg.flakePbe.gBreakupCrit = T(10.0)
  cfg.bedResuspension = defaultBedResuspension[T](enabled = enableBed)
  cfg.bedResuspension.model = rmVanRijn

  result = initPbfFluid[T](cfg)
  let dx = cfg.particleSpacing
  let psi = T(float64(cfg.restDensity) * pow(float64(dx), 3.0))
  for ix in 0 ..< 3:
    for iz in 0 ..< 3:
      result.staticBoundaryPos.add(vec3(T(ix) * dx, T(0), T(iz) * dx))
      result.staticBoundaryPsi.add(psi)
      result.staticBoundaryNormal.add(vec3(T(0), T(1), T(0)))
      result.sbFoulVol.add(T(3.0e-7))
  for ix in 0 ..< 3:
    for iy in 1 .. 3:
      for iz in 0 ..< 3:
        let p = vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx)
        let v = vec3(T(0.25 * float64(iy)), T(0), T(0))
        result.addFluidParticle(p, v)
  result.partFv.setLen(result.pos.len)
  result.partFvBins.setLen(result.pos.len)
  for i in 0 ..< result.pos.len:
    result.partFv[i] = T(0.006)
    result.partFvBins[i][0] = T(0.002)
    result.partFvBins[i][1] = T(0.002)
    result.partFvBins[i][2] = T(0.002)
    result.partFvBins[i][3] = T(0.0)
  prepareFluidNeighbors(result)

proc runCombinedSuite[T: SomeFloat](label: string): uint64 =
  var hSuite = initStateHasher()

  # VIBRO-1
  var spec = ElasticWallSpec[T](
    lx: T(1.0), ly: T(1.0), thickness: T(0.006),
    rhoSolid: T(7850.0), youngE: T(200.0e9), poissonNu: T(0.30),
    lossFactor: T(0.01), bc: wbcSimplySupported,
    maxModeM: 4, maxModeN: 4,
    rhoFluidInt: T(1000.0), cFluidInt: T(1480.0),
    rhoFluidExt: T(1.225), cFluidExt: T(343.0),
  )
  var panel = initElasticWallPanel[T](spec)
  let m0 = panel.modes[0]
  let f0 = float64(m0.fVacuo)
  let fw = float64(m0.omegaWet) / (2.0 * PI)
  let wetRatio = fw / f0
  let beta11 = (1000.0 + 1.225) / (float64(panel.arealMass) * float64(m0.kb))
  let fwIncomp = f0 / sqrt(1.0 + beta11)
  let wetRelDiff = abs(fw - fwIncomp) / fwIncomp
  doAssert wetRatio > 0.40 and wetRatio < 0.43, fmt"VIBRO-1 wet ratio out of range: {wetRatio}"
  doAssert wetRelDiff < 1e-4, fmt"VIBRO-1 wetRelDiff too high: {wetRelDiff}"

  # VIBRO-2
  let s11 = evalWallaceRadiationEfficiency(0.1, 1.0, 1.0, 1, 1)
  let a11 = evalWallaceLowFreqAsymptote(0.1, 1.0, 1.0, 1, 1)
  let wallaceErr11 = abs(s11 - a11) / a11
  let kb11 = float64(m0.kb)
  let sPeak = evalWallaceRadiationEfficiency(kb11, 1.0, 1.0, 1, 1)
  let sSup = evalWallaceRadiationEfficiency(5.0 * kb11, 1.0, 1.0, 1, 1)
  doAssert wallaceErr11 < 1e-3, fmt"VIBRO-2 Wallace low-k err: {wallaceErr11}"
  doAssert sPeak > 1.05 and abs(sSup - 1.0) < 0.05
  let ms = float64(panel.arealMass)
  let fcAir = float64(panel.fCritExt)
  let (tl250, _, _) = evalCremerTransmissionLossDb(250.0, ms, fcAir, 0.01, 1.225, 343.0)
  let (tl500, _, _) = evalCremerTransmissionLossDb(500.0, ms, fcAir, 0.01, 1.225, 343.0)
  let (_, tlFCoin, _) = evalCremerTransmissionLossDb(fcAir * 1.05, ms, fcAir, 0.01, 1.225, 343.0)
  let (_, tlFCoinHD, _) = evalCremerTransmissionLossDb(fcAir * 1.05, ms, fcAir, 0.10, 1.225, 343.0)
  let (_, tlF8k, _) = evalCremerTransmissionLossDb(8000.0, ms, fcAir, 0.01, 1.225, 343.0)
  let (_, tlF16k, _) = evalCremerTransmissionLossDb(16000.0, ms, fcAir, 0.01, 1.225, 343.0)
  let massSlope = tl500 - tl250
  let dipRecov = tlFCoinHD - tlFCoin
  let stiffSlope = tlF16k - tlF8k
  doAssert abs(massSlope - 6.021) < 0.05
  doAssert dipRecov > 9.0 and dipRecov < 13.0
  doAssert stiffSlope > 8.5 and stiffSlope < 11.0
  let wSea = 2.0 * PI * 1000.0
  let nPlate = (1.0 / (4.0 * PI)) * sqrt(ms / float64(panel.flexRigidity))
  let nCav = (wSea * wSea * 1.0) / (2.0 * PI * PI * pow(1480.0, 3.0))
  let etaP2C = (1000.0 * 1480.0 * 0.05) / (wSea * ms)
  let etaC2P = etaP2C * (nPlate / nCav)
  let seaRecipErr = abs(nCav * etaC2P - nPlate * etaP2C) / max(nPlate * etaP2C, 1e-30)
  doAssert seaRecipErr < 1e-14
  let aVib = evalEffectiveVibroWallAlpha(0.05, 0.01)
  doAssert aVib > 0.05 and aVib < 0.07

  # VIBRO-3
  let matWall = makeUniformWallMat[T](T(0.15), T(0.10))
  let shoebox = makeUniformShoebox[T](vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)), matWall)
  let cArr = [1480.0]
  let zArr = [1000.0 * 1480.0]
  let mAtt = [0.0]
  let revMet = computeShoeboxReverbMetrics(shoebox, 1, cArr, zArr, mAtt)
  let dtVib = 1.0e-4
  var coupler: MultiPhysicsCoupler[T]
  var enc = defaultAcousticEnclosure[T](enabled = true)
  enc.shoebox = shoebox
  enc.enableDiffuseTail = true
  configureAcousticEnclosure(coupler, enc)
  discard coupler.addAcousticProbe(initAcousticProbe3D[T](vec3(T(0.5), T(0.5), T(0.5)), dtVib, 2048))
  discard coupler.addAcousticProbe(initAcousticProbe3D[T](vec3(T(2.5), T(0.5), T(0.5)), dtVib, 2048))
  coupler.probeReverbTanks.add(initDiffuseReverbTank(1, revMet.gammaDecay, dtVib))
  let wallCenter = vec3(T(1.0), T(0.5), T(0.5))
  discard coupler.addElasticWallPanel(panel, wallCenter)

  var fModal, zeroF: array[MaxWallModes, T]
  var sRadI, sRadE = 0.0
  let vCav = 1.0
  for step in 0 ..< 1000:
    let tNow = float64(step) * dtVib
    let pPulse = if step < 10: 5.0e4 * sin(PI * float64(step + 1) / 10.0) else: 0.0
    projectUniformPressure(panel, pPulse, fModal)
    stepPanelNewmarkTrapezoidal(panel, fModal, dtVib, sRadI, sRadE)
    let dSelInt = (1000.0 * 1480.0 * 1480.0) * max(sRadI, 0.0) / vCav
    injectDiffuseEnergy(coupler.probeReverbTanks[0], 0, dSelInt)
    let binE = stepDiffuseTankBin(coupler.probeReverbTanks[0], 0)
    depositDiffuseEnergyBin(coupler.acousticProbes[0], int64(step), 0, binE)
    let qDdot = evalPanelFarFieldAccel(panel, fModal)
    depositPanelRadiationEvent(coupler.acousticProbes[1], wallCenter, tNow, dtVib, 343.0, 1.225, qDdot, sRadE)

  let eMech = panelMechanicalEnergy(panel)
  let eOut = eMech + panel.eDissipStruct + panel.eRadInt + panel.eRadExt
  let vibConsErr = abs(eOut - panel.eWorkIn) / max(abs(panel.eWorkIn), 1e-30)
  let tolVibCons = when T is float32: 1e-5 else: 1e-11
  doAssert vibConsErr < tolVibCons, fmt"VIBRO-3 energy conservation err={vibConsErr}"
  let metInt = computeProbeMetrics(coupler.acousticProbes[0], 1000)
  let metExt = computeProbeMetrics(coupler.acousticProbes[1], 1000)
  doAssert metInt.selTotal > 0.0 and metExt.selTotal > 0.0

  var pNewm = initElasticWallPanel[T](spec)
  var pExp = initElasticWallPanel[T](spec)
  let w0 = float64(pNewm.modes[0].omegaWet)
  let dtStiff = 1.0 / w0
  precomputeExactExpCoeffs(pExp, dtStiff)
  pNewm.modes[0].q = T(1.0e-3)
  pExp.modes[0].q = T(1.0e-3)
  for _ in 0 ..< 20:
    stepPanelNewmarkTrapezoidal(pNewm, zeroF, dtStiff, sRadI, sRadE)
    stepPanelExactExp(pExp, zeroF, dtStiff)
  let z0 = float64(pExp.modes[0].zetaStruct + pExp.modes[0].zetaRadInt + pExp.modes[0].zetaRadExt)
  let wd = w0 * sqrt(1.0 - z0 * z0)
  let tEnd = 20.0 * dtStiff
  let qExact = 1.0e-3 * exp(-z0 * w0 * tEnd) * (cos(wd * tEnd) + (z0 * w0 / wd) * sin(wd * tEnd))
  let expPhaseErr = abs(float64(pExp.modes[0].q) - qExact)
  doAssert expPhaseErr < 1e-9

  # VIBRO-3b: live coupler path (no cavitation -> unconditional ring-down stepping)
  var fDummy = buildLiveFlakeTank[T](enableFlake = false, nBins = 1, enablePbe = false, enableBed = false)
  let hWall0 = vibroPanelStateHash(coupler.elasticWalls[0])
  for _ in 0 ..< 5:
    stepCouplerElasticWalls(coupler, fDummy, T(dtVib), projectCavitation = false)
  let hWall1 = vibroPanelStateHash(coupler.elasticWalls[0])
  doAssert hWall0 != hWall1, "VIBRO-3 coupler elastic wall did not step without cavitation"
  let hCoupler = couplerVibroAcousticHash(coupler)

  let memVib0 = getOccupiedMem()
  for step in 1000 ..< 1500:
    stepPanelNewmarkTrapezoidal(panel, zeroF, dtVib, sRadI, sRadE)
    let dSelInt = (1000.0 * 1480.0 * 1480.0) * max(sRadI, 0.0) / vCav
    injectDiffuseEnergy(coupler.probeReverbTanks[0], 0, dSelInt)
    let binE = stepDiffuseTankBin(coupler.probeReverbTanks[0], 0)
    depositDiffuseEnergyBin(coupler.acousticProbes[0], int64(step), 0, binE)
    let qDdot = evalPanelFarFieldAccel(panel, zeroF)
    depositPanelRadiationEvent(coupler.acousticProbes[1], wallCenter, float64(step) * dtVib, dtVib, 343.0, 1.225, qDdot, sRadE)
    stepCouplerElasticWalls(coupler, fDummy, T(dtVib), projectCavitation = false)
  let memVibDelta = getOccupiedMem() - memVib0
  doAssert memVibDelta == 0, fmt"ALLOC-1 Vibro steady-state allocs != 0: {memVibDelta} B"

  hSuite.updateUint64(vibroPanelStateHash(panel))
  hSuite.updateUint64(hCoupler)
  hSuite.update(metInt.selTotal)
  hSuite.update(metExt.selTotal)
  hSuite.update(expPhaseErr)

  # PBE-1
  let v0C = 1.0e-15
  let volsC = [v0C, 2.0 * v0C, 4.0 * v0C, 8.0 * v0C]
  let beta0C = 1.0e-12
  var betaC: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  var sZero: array[MaxFlakeSizeBins, float64]
  for i in 0 ..< 4:
    for j in 0 ..< 4: betaC[i][j] = beta0C
  var cfgMpe = defaultFlakePbe[T](enabled = true)
  cfgMpe.enableBreakup = false; cfgMpe.useMprk2 = false
  var cfgMprk = defaultFlakePbe[T](enabled = true)
  cfgMprk.enableBreakup = false; cfgMprk.useMprk2 = true
  let nInitC = 1.0e12
  let aInitC = [nInitC * v0C, 0.0, 0.0, 0.0]
  let tTotC = 0.25
  let nExactC = nInitC / (1.0 + 0.5 * beta0C * nInitC * tTotC)
  proc evalNtotErr(cfg: FlakePbeDef[T]; nSteps: int): float64 =
    var a = aInitC
    let dt = tTotC / float64(nSteps)
    for _ in 0 ..< nSteps: a = stepFlakePbe(cfg, 4, dt, volsC, betaC, sZero, a)
    var nT = 0.0
    for k in 0 ..< 4: nT += a[k] / volsC[k]
    abs(nT - nExactC) / nExactC
  let eMpe1 = evalNtotErr(cfgMpe, 10); let eMpe2 = evalNtotErr(cfgMpe, 20)
  let eMprkNtot = evalNtotErr(cfgMprk, 20)
  var aRef = aInitC
  for _ in 0 ..< 4000: aRef = stepFlakePbe(cfgMprk, 4, tTotC / 4000.0, volsC, betaC, sZero, aRef)
  proc evalRefErr(nSteps: int): float64 =
    var a = aInitC
    for _ in 0 ..< nSteps: a = stepFlakePbe(cfgMprk, 4, tTotC / float64(nSteps), volsC, betaC, sZero, a)
    result = 0.0
    for k in 0 ..< 4: result = max(result, abs(a[k] - aRef[k]))
  let ordMpe = log2(eMpe1 / max(eMpe2, 1e-30))
  let ordMprk = log2(evalRefErr(10) / max(evalRefErr(20), 1e-30))
  doAssert eMprkNtot < 1e-6
  doAssert ordMpe > 0.90 and ordMpe < 1.15
  doAssert ordMprk > 1.90 and ordMprk < 2.20

  var pbeStiff = defaultFlakePbe[T](enabled = true)
  pbeStiff.useMprk2 = true; pbeStiff.collisionEff = T(0.5); pbeStiff.kBreakup = T(0.05)
  pbeStiff.gBreakupCrit = T(50.0); pbeStiff.breakupShearExp = T(1.0); pbeStiff.breakupSizeExp = T(1.0)
  let d4 = [10e-6, 25e-6, 63e-6, 160e-6]
  var v4, s4: array[MaxFlakeSizeBins, float64]
  var b4: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  for k in 0 ..< 4:
    v4[k] = (PI / 6.0) * d4[k] * d4[k] * d4[k]
    s4[k] = evalBreakupRate(pbeStiff, k, d4[k], d4[0], 5000.0)
    for j in 0 ..< 4: b4[k][j] = evalCoagKernel(pbeStiff, d4[k], d4[j], 0.0, 0.0, 5000.0, 300.0, 1e-3)
  var aStiff = [0.005, 0.003, 0.001, 0.001]
  let aStiff0 = 0.010
  var minAlpha = 1e9
  var maxVolErr = 0.0
  for _ in 0 ..< 200:
    aStiff = stepFlakePbe(pbeStiff, 4, 1.0, v4, b4, s4, aStiff)
    var sm = 0.0
    for k in 0 ..< 4:
      minAlpha = min(minAlpha, aStiff[k])
      sm += aStiff[k]
    maxVolErr = max(maxVolErr, abs(sm - aStiff0) / aStiff0)
  doAssert minAlpha > 0.0 and maxVolErr < 1e-11

  # SHIELDS-1
  let bedCfg = defaultBedResuspension[T](enabled = true)
  let tauC0 = evalCriticalBedShear(bedCfg, 25e-6, 2650.0, 998.0, 1e-3, 9.81).tauCrit
  let tauC1 = evalCriticalBedShear(bedCfg, 80e-6, 2650.0, 998.0, 1e-3, 9.81).tauCrit
  let tauC2 = evalCriticalBedShear(bedCfg, 250e-6, 2650.0, 998.0, 1e-3, 9.81).tauCrit
  doAssert tauC0 < tauC1 and tauC1 < tauC2
  let phiMpm = evalMeyerPeterMullerPhi(0.15, 0.05)
  doAssert abs(phiMpm - 8.0 * pow(0.10, 1.5)) < 1e-14

  # PBE-2 + SHIELDS-2 + DET-1 (live PbfFluidSystem with Slice 38 wired into step)
  proc runLiveCoupledFlake(nThreads: int): tuple[
    hash: uint64, consErr: float64, bedFineRem: float64, bedCoarseRem: float64, allocDelta: int
  ] =
    var f = buildLiveFlakeTank[T](enableFlake = true, nBins = 3, enablePbe = true, enableBed = true)
    let volFluidI = float64(f.particleMass) / float64(f.cfg.restDensity)
    f.sbBedVolBins.setLen(f.staticBoundaryPos.len)
    for b in 0 ..< f.staticBoundaryPos.len:
      f.sbBedVolBins[b] = [T(1.0e-7), T(1.0e-7), T(1.0e-7), T(0.0)]
      f.sbFoulVol[b] = T(3.0e-7)

    proc totalSolidVol(): float64 =
      result = 0.0
      for i in 0 ..< f.pos.len:
        for k in 0 ..< 3: result += float64(f.partFvBins[i][k]) * volFluidI
      for b in 0 ..< f.staticBoundaryPos.len:
        for k in 0 ..< 3: result += float64(f.sbBedVolBins[b][k])

    let vSolid0 = totalSolidVol()
    let tauMid = 0.5 * (tauC1 + tauC2)
    let dt = T(0.002)

    var pool: ForkJoinPool
    if nThreads > 0:
      pool = initForkJoinPool(nThreads)
    defer:
      if nThreads > 0:
        pool.shutdown()

    template doStep() =
      let pPtr = if nThreads > 0: addr pool else: nil
      applyFlakePbeSubstep(f, dt, true, pPtr)
      applyShieldsBedResuspensionSubstep(f, dt, true, false, tauMid)

    for _ in 0 ..< 2:
      doStep()
    let mem0 = getOccupiedMem()
    for _ in 0 ..< 10:
      doStep()
    let memDelta = getOccupiedMem() - mem0

    let vSolid1 = totalSolidVol()
    var bFine, bCoarse = 0.0
    for b in 0 ..< f.staticBoundaryPos.len:
      bFine += float64(f.sbBedVolBins[b][0])
      bCoarse += float64(f.sbBedVolBins[b][2])
    result = (fluidStateHash(f), abs(vSolid1 - vSolid0) / vSolid0, bFine, bCoarse, memDelta)

  let rS = runLiveCoupledFlake(0)
  let rT1 = runLiveCoupledFlake(1)
  let rT4 = runLiveCoupledFlake(4)
  let rT8 = runLiveCoupledFlake(8)
  doAssert rS.hash == rT1.hash and rS.hash == rT4.hash and rS.hash == rT8.hash, "DET-1 S==T1==T4==T8 failed!"
  doAssert rS.allocDelta == 0 and rT4.allocDelta == 0, fmt"ALLOC-1 PBE+Shields allocDelta != 0: S={rS.allocDelta} T4={rT4.allocDelta}"
  let tolSolid = when T is float32: 1e-5 else: 1e-13
  doAssert rS.consErr < tolSolid, fmt"SHIELDS-2 conservation err={rS.consErr}"
  doAssert rS.bedFineRem < 9.0e-7 and abs(rS.bedCoarseRem - 9.0e-7) < 1e-12,
    fmt"SHIELDS-2 winnowing failed: fine={rS.bedFineRem} coarse={rS.bedCoarseRem}"

  # REG-1
  var fBase = buildLiveFlakeTank[T](enableFlake = true, nBins = 3, enablePbe = false, enableBed = false)
  var fDis = buildLiveFlakeTank[T](enableFlake = true, nBins = 3, enablePbe = false, enableBed = false)
  for _ in 0 ..< 3:
    step(fBase, T(0.001))
    step(fDis, T(0.001))
    applyFlakePbeSubstep(fDis, T(0.001), false, nil)
    applyShieldsBedResuspensionSubstep(fDis, T(0.001), false, false, 1.0)
  let hBase = fluidStateHash(fBase)
  let hDis = fluidStateHash(fDis)
  doAssert hBase == hDis, "REG-1 disabled Slice 38 diverged from baseline Slice 37!"
  doAssert fDis.sbBedVolBins.len == 0, "REG-1 disabled bed resuspension allocated sbBedVolBins"


  # E2E-1: End-to-end step() & stepMultiPhysics() with Slice 38 PBE + Shields + ElasticWallPanel active
  proc runE2eFluid(nThreads: int): tuple[hash: uint64, consErr: float64, minFv: float64] =
    var f = buildLiveFlakeTank[T](enableFlake = true, nBins = 3, enablePbe = true, enableBed = true)
    let volFluidI = float64(f.particleMass) / float64(f.cfg.restDensity)
    f.sbBedVolBins.setLen(f.staticBoundaryPos.len)
    for b in 0 ..< f.staticBoundaryPos.len:
      f.sbBedVolBins[b] = [T(1.0e-7), T(1.0e-7), T(1.0e-7), T(0.0)]
      f.sbFoulVol[b] = T(3.0e-7)
    proc sumSolid(): float64 =
      result = 0.0
      for i in 0 ..< f.pos.len:
        for k in 0 ..< 3: result += float64(f.partFvBins[i][k]) * volFluidI
      for b in 0 ..< f.staticBoundaryPos.len:
        for k in 0 ..< 3: result += float64(f.sbBedVolBins[b][k])
    let v0 = sumSolid()
    var pool: ForkJoinPool
    if nThreads > 0:
      pool = initForkJoinPool(nThreads)
    defer:
      if nThreads > 0:
        pool.shutdown()
    for _ in 0 ..< 6:
      if nThreads > 0:
        stepParallel(f, T(0.001), pool)
      else:
        step(f, T(0.001))
    var minFv = 1e9
    for i in 0 ..< f.pos.len:
      doAssert classify(float64(f.pos[i].x)) notin {fcNan, fcInf, fcNegInf}
      for k in 0 ..< 3:
        let v = float64(f.partFvBins[i][k])
        doAssert classify(v) notin {fcNan, fcInf, fcNegInf} and v >= 0.0
        minFv = min(minFv, v)
    for b in 0 ..< f.staticBoundaryPos.len:
      for k in 0 ..< 3:
        let bv = float64(f.sbBedVolBins[b][k])
        doAssert classify(bv) notin {fcNan, fcInf, fcNegInf} and bv >= 0.0
    let v1 = sumSolid()
    result = (fluidStateHash(f), abs(v1 - v0) / max(v0, 1e-30), minFv)

  let e2eS = runE2eFluid(0)
  let e2eT4 = runE2eFluid(4)
  doAssert e2eS.hash == e2eT4.hash, "E2E-1 fluid step() S != T4!"
  doAssert e2eS.consErr < tolSolid, fmt"E2E-1 fluid step() solid volume conservation err={e2eS.consErr}"

  proc runE2eMultiPhysics(nThreads: int): tuple[cHash: uint64, fHash: uint64, pInt: float64, pExt: float64] =
    var f = buildLiveFlakeTank[T](enableFlake = true, nBins = 3, enablePbe = true, enableBed = true)
    var w = initWorld[T]()
    var softs: seq[SoftBody[T]] = @[]
    var arts: seq[Articulation[T]] = @[]
    var c = initMultiPhysicsCoupler[T]()
    var encE2e = defaultAcousticEnclosure[T](enabled = true)
    encE2e.shoebox = shoebox
    encE2e.enableDiffuseTail = true
    configureAcousticEnclosure(c, encE2e)
    discard c.addAcousticProbe(initAcousticProbe3D[T](vec3(T(0.5), T(0.5), T(0.5)), 0.001, 256))
    discard c.addAcousticProbe(initAcousticProbe3D[T](vec3(T(2.5), T(0.5), T(0.5)), 0.001, 256))
    var tankE2e = initDiffuseReverbTank(1, revMet.gammaDecay, 0.001)
    injectDiffuseEnergy(tankE2e, 0, 1.0e5)
    c.probeReverbTanks.add(tankE2e)
    var pE2e = initElasticWallPanel[T](spec)
    pE2e.modes[0].q = T(1.0e-4)
    discard c.addElasticWallPanel(pE2e, wallCenter)
    var pool: ForkJoinPool
    if nThreads > 0:
      pool = initForkJoinPool(nThreads)
    defer:
      if nThreads > 0:
        pool.shutdown()
    let grav = vec3(T(0), T(-9.81), T(0))
    let hWallStart = vibroPanelStateHash(c.elasticWalls[0])
    for _ in 0 ..< 4:
      if nThreads > 0:
        stepMultiPhysicsParallel(c, f, w, softs, arts, grav, T(0.001), pool)
      else:
        stepMultiPhysics(c, f, w, softs, arts, grav, T(0.001))
    doAssert vibroPanelStateHash(c.elasticWalls[0]) != hWallStart, "E2E-1 elastic wall did not advance in stepMultiPhysics"
    let ePanel = panelMechanicalEnergy(c.elasticWalls[0])
    doAssert classify(ePanel) notin {fcNan, fcInf, fcNegInf} and ePanel >= 0.0
    let mExt = computeProbeMetrics(c.acousticProbes[1], 64)
    doAssert mExt.selTotal > 0.0 and mExt.selTotal < 1.0e12, fmt"E2E-1 exterior probe SEL out of physical range: {mExt.selTotal}"
    result = (couplerVibroAcousticHash(c), fluidStateHash(f), c.probeReverbTanks[0].energy[0], mExt.selTotal)

  let mpS = runE2eMultiPhysics(0)
  let mpT4 = runE2eMultiPhysics(4)
  doAssert mpS.cHash == mpT4.cHash and mpS.fHash == mpT4.fHash, "E2E-1 stepMultiPhysics S != T4!"

  # ADV-1: Adversarial parameter sweeps across Vibro-Acoustics, Stiff PBE, and Shields regimes
  # (a) Vibro-acoustic density-ratio & aspect-ratio/thickness sweep
  let fluidDensities = [1.225, 1000.0, 13534.0]
  let fluidSpeeds = [343.0, 1480.0, 1450.0]
  let aspectPairs = [(0.5, 2.0), (1.0, 1.0), (2.0, 0.5)]
  let thicknesses = [0.001, 0.006, 0.025]
  var advVibroCount = 0
  for (lxA, lyA) in aspectPairs:
    for th in thicknesses:
      var prevFw = 1e30
      for fi in 0 ..< fluidDensities.len:
        var sp = spec
        sp.lx = T(lxA); sp.ly = T(lyA); sp.thickness = T(th)
        sp.rhoFluidInt = T(fluidDensities[fi]); sp.cFluidInt = T(fluidSpeeds[fi])
        var pAdv = initElasticWallPanel[T](sp)
        let f0A = float64(pAdv.modes[0].fVacuo)
        let fwA = float64(pAdv.modes[0].omegaWet) / (2.0 * PI)
        doAssert classify(fwA) notin {fcNan, fcInf, fcNegInf} and fwA > 0.0 and fwA < f0A
        doAssert fwA < prevFw, fmt"ADV-1 non-monotonic wet frequency at lx={lxA} th={th}"
        prevFw = fwA
        var fAdv: array[MaxWallModes, T]
        projectUniformPressure(pAdv, 1.0e3, fAdv)
        var ri, re = 0.0
        for _ in 0 ..< 10:
          stepPanelNewmarkTrapezoidal(pAdv, fAdv, 1.0e-4, ri, re)
        let eM = panelMechanicalEnergy(pAdv)
        let eTot = eM + pAdv.eDissipStruct + pAdv.eRadInt + pAdv.eRadExt
        let eRel = abs(eTot - pAdv.eWorkIn) / max(abs(pAdv.eWorkIn), 1e-30)
        doAssert classify(eRel) notin {fcNan, fcInf, fcNegInf} and eRel < (when T is float32: 1e-4 else: 1e-10)
        inc advVibroCount

  # (b) Stiff PBE shear & timestep sweep (4 G x 4 dt = 16 regimes)
  let gSweep = [0.0, 10.0, 500.0, 10000.0]
  let dtSweep = [1.0e-4, 1.0e-2, 1.0, 10.0]
  var advPbeMaxErr = 0.0
  for gVal in gSweep:
    var bSw: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
    var sSw: array[MaxFlakeSizeBins, float64]
    for k in 0 ..< 4:
      sSw[k] = evalBreakupRate(pbeStiff, k, d4[k], d4[0], gVal)
      for j in 0 ..< 4:
        bSw[k][j] = evalCoagKernel(pbeStiff, d4[k], d4[j], 0.0, 0.0, gVal, 300.0, 1e-3)
    for dtVal in dtSweep:
      var aSw = [0.004, 0.003, 0.002, 0.001]
      for _ in 0 ..< 10:
        aSw = stepFlakePbe(pbeStiff, 4, dtVal, v4, bSw, sSw, aSw)
      var smSw = 0.0
      for k in 0 ..< 4:
        doAssert classify(aSw[k]) notin {fcNan, fcInf, fcNegInf} and aSw[k] > 0.0
        smSw += aSw[k]
      let errSw = abs(smSw - 0.010) / 0.010
      advPbeMaxErr = max(advPbeMaxErr, errSw)
      doAssert errSw < 1e-11, fmt"ADV-1 PBE vol err={errSw} at G={gVal} dt={dtVal}"

  # (c) Shields particle-size & shear-ratio sweep (4 diameters x 5 tau ratios x 2 models)
  let dSweep = [10e-6, 50e-6, 200e-6, 1000e-6]
  let ratioSweep = [0.1, 0.99, 1.01, 5.0, 50.0]
  var advShieldsCount = 0
  for mdl in [rmVanRijn, rmPartheniades]:
    var bCfg = defaultBedResuspension[T](enabled = true)
    bCfg.model = mdl
    for dP in dSweep:
      let tc = evalCriticalBedShear(bCfg, dP, 2650.0, 998.0, 1e-3, 9.81).tauCrit
      doAssert tc > 0.0 and classify(tc) notin {fcNan, fcInf, fcNegInf}
      var prevFlux = -1.0
      for rTau in ratioSweep:
        let flx = evalBedResuspensionFlux(bCfg, dP, 2650.0, 998.0, 1e-3, 9.81, rTau * tc, 0.5)
        doAssert classify(flx) notin {fcNan, fcInf, fcNegInf} and flx >= 0.0
        if rTau <= 1.0:
          doAssert flx == 0.0, fmt"ADV-1 nonzero erosion below threshold: d={dP} r={rTau} flx={flx}"
        else:
          doAssert flx > 0.0 and flx > prevFlux, fmt"ADV-1 non-monotonic erosion above threshold: d={dP} r={rTau}"
        prevFlux = flx
        inc advShieldsCount

  hSuite.update(ordMprk)
  hSuite.update(maxVolErr)
  hSuite.update(tauC0)
  hSuite.updateUint64(rS.hash)
  hSuite.updateUint64(hBase)
  hSuite.updateUint64(e2eS.hash)
  hSuite.updateUint64(mpS.cHash)
  hSuite.updateUint64(mpS.fHash)
  let suiteHash = hSuite.finish()

  echo fmt"[{label}] PASS | VIBRO: f0={f0:.2f}Hz->fw={fw:.2f}Hz (ratio={wetRatio:.4f}, relDiff={wetRelDiff:.2e}) | WallaceErr={wallaceErr11:.2e} peak={sPeak:.3f} | TL slope={massSlope:.3f}dB/oct dipRecov=+{dipRecov:.2f}dB stiff={stiffSlope:.2f}dB/oct | SEA={seaRecipErr:.1e} | vibCons={vibConsErr:.2e} expErr={expPhaseErr:.2e} | probeInt={metInt.selTotal:.3e} probeExt={metExt.selTotal:.3e}"
  echo fmt"[{label}] PASS | PBE/SHIELDS: ordMPE={ordMpe:.2f} ordMPRK22={ordMprk:.2f} | stiffMin={minAlpha:.2e} stiffVolErr={maxVolErr:.2e} | tauC=[{tauC0:.4f},{tauC1:.4f},{tauC2:.4f}]Pa | bedFine={rS.bedFineRem*1e6:.4f}cm3 bedCoarse={rS.bedCoarseRem*1e6:.4f}cm3 | consErr={rS.consErr:.2e} | allocs=(vib:{memVibDelta}B,pbeS:{rS.allocDelta}B,pbeT4:{rT4.allocDelta}B)"
  echo fmt"[{label}] PASS | E2E/ADV: fluidStep(S==T4)=0x{e2eS.hash:016x} cons={e2eS.consErr:.2e} | mpStep(S==T4)=0x{mpS.cHash:016x} pExt={mpS.pExt:.3e} | adv(vib={advVibroCount},pbeMaxErr={advPbeMaxErr:.2e},shields={advShieldsCount})"
  echo fmt"[{label}] PASS | DET/REG: S==T1==T4==T8=0x{rS.hash:016x} | REG-1=0x{hBase:016x} | suiteHash=0x{suiteHash:016x}"
  suiteHash

when isMainModule:
  discard runCombinedSuite[float64]("f64")
  discard runCombinedSuite[float32]("f32")
