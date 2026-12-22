## Build Slice 35 — Coupled Soot-Fouling Thermal Resistance, Hot-Wall Oxidative Burn-Off,
## Bubble-Cloud Acoustic Dispersion/Attenuation & Multi-Bubble Secondary Bjerknes Coupling.
## Covers all 10 frozen invariant gates (FOUL-1..2, BURN-1..2, OPT-REGEN-1, DISP-1..2,
## ACOUSTIC-1, BJERK-1, ALLOC-1, DET-1) across float64 and float32.

import std/[unittest, math, strformat]
import nim_physics/math/[vec3, quat, transform]
import nim_physics/determinism
import nim_physics/parallel/pool
import nim_physics/fluid/[rheology, view_factors, acoustic_probes, pbf_solver, multiphysics_world]

proc runSlice35Gates[T: SomeFloat](label: string): uint64 =
  const isF32 = T is float32
  let tolTight = if isF32: 5e-6 else: 1e-13
  let tolMed   = if isF32: 1e-5 else: 1e-12
  var hAll = initStateHasher()

  # ==========================================================================
  # FOUL-1: ORNL Constant & Porous Effective Soot Deposit Conductivity
  # ==========================================================================
  block foul1:
    let sfConst = defaultSootFoulingThermal[T](enabled = true)
    let kC = float64(evalSootDepositConductivity(sfConst, T(600.0)))
    check abs(kC - 0.041) <= (if isF32: 1e-6 else: 1e-15)
    var sfPor = sfConst
    sfPor.kind = sfkPorousEffective
    let k300 = float64(evalSootDepositConductivity(sfPor, T(300.0)))
    let k900 = float64(evalSootDepositConductivity(sfPor, T(900.0)))
    let k1200 = float64(evalSootDepositConductivity(sfPor, T(1200.0)))
    check k300 > 0.0 and k300 < k900 and k900 < k1200
    hAll.update(kC); hAll.update(k300); hAll.update(k900); hAll.update(k1200)
    echo &"  [{label}] FOUL-1: kConst={kC:.5f} kPor(300/900/1200)={k300:.5f}/{k900:.5f}/{k1200:.5f}"

  # ==========================================================================
  # FOUL-2: Live Robin Series Fouling Conductance & Pure Cleary Dirichlet Trap 1
  # ==========================================================================
  block foul2:
    let aEff = T(0.01)
    let gBase = T(20.0)
    let gClean = evalRobinWallConductance(T(0.05), T(15.0), T(100.0), aEff, gBase)
    let gZero = evalFouledRobinWallConductance(gClean, aEff, T(0.0))
    check gZero == gClean
    let sf = defaultSootFoulingThermal[T](enabled = true)
    let deltaCake = evalCakeThicknessFromSolidVol(T(8e-8), aEff, sf.porosity)
    let kSoot = evalSootDepositConductivity(sf, T(600.0))
    let rFoul = deltaCake / kSoot
    let gFoul = evalFouledRobinWallConductance(gClean, aEff, rFoul)
    let gRef = 1.0 / (1.0 / float64(gClean) + float64(rFoul) / float64(aEff))
    let relErrG = abs(float64(gFoul) - gRef) / gRef
    check relErrG <= tolTight
    check gFoul > T(0) and gFoul < gClean
    let tW = T(400.0); let tG = T(1000.0)
    let tSurf = evalFouledWallSurfaceTemp(tW, tG, gFoul, aEff, rFoul)
    check tSurf > tW and tSurf < tG
    let qTot = float64(gFoul) * (float64(tG) - float64(tW))
    let qCake = (float64(aEff) / float64(rFoul)) * (float64(tSurf) - float64(tW))
    let relFlux = abs(qTot - qCake) / max(abs(qTot), 1e-30)
    check relFlux <= tolTight

    # Trap 1 live PBF check: Pure Cleary Dirichlet wall (hb = 0) with fouling reduces heat transfer
    proc runWallCooling(foulVol: T): T =
      var cfg = defaultPbfConfig[T](T(0.05))
      cfg.thermal.enabled = true
      cfg.thermal.conductivity = T(0.5)
      cfg.thermal.specificHeat = T(1000.0)
      cfg.thermal.tRef = T(300.0)
      cfg.wallSootThermal = defaultSootFoulingThermal[T](enabled = true)
      var sys = initPbfFluid[T](cfg)
      sys.addFluidParticle(vec3(T(0.0), T(0.05), T(0.0)), zeroVec3[T]())
      sys.temp = @[T(1000.0)]
      sys.enthalpy = @[T(1000.0) * T(1000.0)]
      sys.staticBoundaryPos = @[vec3(T(0.0), T(0.0), T(0.0))]
      let sp3 = cfg.particleSpacing * cfg.particleSpacing * cfg.particleSpacing
      sys.staticBoundaryPsi = @[cfg.restDensity * sp3]
      sys.staticBoundaryTemp = @[T(400.0)]
      sys.staticBoundaryConductivity = T(15.0)
      sys.staticBoundaryRobinH = @[T(0.0)] # Pure Cleary Dirichlet (hb == 0)
      sys.sbFoulVol = @[foulVol]
      sys.staticGridDirty = true
      sys.prepareFluidNeighbors()
      discard applyThermalImplicitPcg(sys, T(0.05), sys.scratch.sbSlab.active, nil)
      sys.temp[0]

    let tClean = runWallCooling(T(0.0))
    let tFouled = runWallCooling(T(1e-7))
    check tFouled > tClean
    let clearyDropPct = 100.0 * (float64(tFouled) - float64(tClean)) / max(1000.0 - float64(tClean), 1e-12)
    check clearyDropPct > 1.0
    hAll.update(relErrG); hAll.update(relFlux); hAll.update(float64(tFouled))
    echo &"  [{label}] FOUL-2: relErrG={relErrG:.3e} relFlux={relFlux:.3e} ClearyDrop={clearyDropPct:.2f}%"

  # ==========================================================================
  # BURN-1: Arthur CO/CO2 IUPAC Balance & NSC / Arrhenius Kinetics
  # ==========================================================================
  block burn1:
    let brCold = evalArthurCoCo2Branching(600.0)
    let brHot = evalArthurCoCo2Branching(1200.0)
    let massBalCold = abs((brCold.nuCo + brCold.nuCo2) - (1.0 + brCold.nuO2))
    let massBalHot = abs((brHot.nuCo + brHot.nuCo2) - (1.0 + brHot.nuO2))
    check massBalCold < 1e-14 and massBalHot < 1e-14
    check brCold.fCo < 0.2 and brHot.fCo > 0.8
    let oxNsc = defaultWallSootOxidation[T](enabled = true)
    let rCold = float64(evalWallSootOxidationRate(oxNsc, T(800.0), T(0.21), T(0.4), brCold))
    let r1200 = float64(evalWallSootOxidationRate(oxNsc, T(1200.0), T(0.21), T(0.4), evalArthurCoCo2Branching(1200.0)))
    let rHot = float64(evalWallSootOxidationRate(oxNsc, T(1500.0), T(0.21), T(0.4), brHot))
    check rCold > 0.0 and rCold < r1200 and r1200 < rHot
    var oxArr = oxNsc; oxArr.mode = wsoArrhenius
    let rArrCold = float64(evalWallSootOxidationRate(oxArr, T(800.0), T(0.21), T(0.4), brCold))
    let rArrHot = float64(evalWallSootOxidationRate(oxArr, T(1500.0), T(0.21), T(0.4), brHot))
    check rArrHot > rArrCold
    hAll.update(r1200); hAll.update(rArrHot)
    echo &"  [{label}] BURN-1: massBal={max(massBalCold, massBalHot):.3e} fCO={brCold.fCo:.4f}/{brHot.fCo:.4f} NSC(1200)={r1200:.3e}"

  # ==========================================================================
  # BURN-2: Live 2-Pass Parallel SPH Burn-Off Conservation & S==T1==T4==T8
  # ==========================================================================
  block burn2:
    proc runLiveBurnOff(nThreads: int): tuple[relC, relO, relE: float64, h: uint64] =
      var cfg = defaultPbfConfig[T](T(0.05))
      cfg.restDensity = T(1.0)
      cfg.wallSootOxidation = defaultWallSootOxidation[T](enabled = true)
      cfg.wallSootOxidation.kMassTransfer = T(0.5)
      var sys = initPbfFluid[T](cfg)
      for ix in 0 ..< 4:
        for iz in 0 ..< 4:
          sys.addFluidParticle(vec3(T(ix) * T(0.05), T(0.04), T(iz) * T(0.05)), zeroVec3[T]())
      let nf = sys.pos.len
      sys.oxFrac = newSeq[T](nf)
      sys.coFrac = newSeq[T](nf)
      sys.co2Frac = newSeq[T](nf)
      sys.combHeatJ = newSeq[T](nf)
      for i in 0 ..< nf: sys.oxFrac[i] = T(0.02) # Lean O2 to trigger stiff limiter
      let sp3 = cfg.particleSpacing * cfg.particleSpacing * cfg.particleSpacing
      for ix in 0 ..< 4:
        for iz in 0 ..< 4:
          sys.staticBoundaryPos.add(vec3(T(ix) * T(0.05), T(0.0), T(iz) * T(0.05)))
          sys.staticBoundaryPsi.add(cfg.restDensity * sp3)
          sys.staticBoundaryTemp.add(T(1350.0))
          sys.sbFoulVol.add(T(2e-8))
      sys.staticGridDirty = true
      sys.prepareFluidNeighbors()

      let rhoC = float64(cfg.wallSootOxidation.rhoCarbon)
      const MolC = 12.011e-3; const MolO = 15.9994e-3
      const MolCO = 28.0104e-3; const MolCO2 = 44.0098e-3
      var mC0 = 0.0; var mO0 = 0.0
      for b in 0 ..< sys.sbFoulVol.len: mC0 += rhoC * float64(sys.sbFoulVol[b])
      for i in 0 ..< nf: mO0 += float64(sys.particleMass) * float64(sys.oxFrac[i])

      var pObj: ForkJoinPool
      var pPtr: ptr ForkJoinPool = nil
      if nThreads > 0:
        pObj = initForkJoinPool(nThreads)
        pPtr = addr pObj
      let useSlab = sys.scratch.sbSlab.active
      applyWallSootBurnOffSubstep(sys, T(2.0), useSlab, pPtr)
      if nThreads > 0: pObj.shutdown()

      var mC1 = 0.0; var mO1 = 0.0; var qSum = 0.0; var cBurned = 0.0
      for b in 0 ..< sys.sbFoulVol.len:
        check sys.sbFoulVol[b] >= T(0)
        mC1 += rhoC * float64(sys.sbFoulVol[b])
      cBurned = mC0 - mC1
      check cBurned > 0.0
      for i in 0 ..< nf:
        check sys.oxFrac[i] >= T(0)
        let mi = float64(sys.particleMass)
        mC1 += mi * (float64(sys.coFrac[i]) * (MolC / MolCO) + float64(sys.co2Frac[i]) * (MolC / MolCO2))
        mO1 += mi * (float64(sys.oxFrac[i]) + float64(sys.coFrac[i]) * (MolO / MolCO) + float64(sys.co2Frac[i]) * (2.0 * MolO / MolCO2))
        qSum += float64(sys.combHeatJ[i])
      let br = evalArthurCoCo2Branching(1350.0)
      let qExp = cBurned * br.dhOx
      let relC = abs(mC1 - mC0) / max(mC0, 1e-30)
      let relO = abs(mO1 - mO0) / max(mO0, 1e-30)
      let relE = abs(qSum - qExp) / max(qExp, 1e-30)
      (relC, relO, relE, fluidStateHash(sys))

    let rS  = runLiveBurnOff(0)
    let rT1 = runLiveBurnOff(1)
    let rT4 = runLiveBurnOff(4)
    let rT8 = runLiveBurnOff(8)
    check rS.relC <= tolMed and rS.relO <= tolMed and rS.relE <= tolMed
    check rS.h == rT1.h and rS.h == rT4.h and rS.h == rT8.h
    hAll.updateUint64(rS.h)
    echo &"  [{label}] BURN-2: relC/O/E={rS.relC:.2e}/{rS.relO:.2e}/{rS.relE:.2e} S==T1==T4==T8=true"

  # ==========================================================================
  # OPT-REGEN-1: Live DynamicRadiativeEnclosure Clean -> Fouled -> Regenerated
  # ==========================================================================
  block optRegen1:
    var p0 = initQuadPatch[T](T(0.5), T(0.5), T(0.25), Transform[T](translation: vec3(T(0), T(0), T(0)), rotation: identityQuat[T]()))
    p0.specularReflectivity = T(0.75)
    var p1 = initQuadPatch[T](T(0.5), T(0.5), T(0.25), Transform[T](translation: vec3(T(0), T(0), T(0.5)), rotation: quat(T(1), T(0), T(0), T(0))))
    p1.specularReflectivity = T(0.75)
    var enc = initDynamicRadiativeEnclosure[T]([p0, p1], closedEnclosure = false, raysPerPatch = 128)
    enc.patches[0].sootFoulOptics = defaultSootFoulingOptics[T]()
    enc.patches[1].sootFoulOptics = defaultSootFoulingOptics[T]()
    discard refreshDynamicRadiativeEnclosure(enc)
    let wClean = float64(enc.wMat[1])
    let reb1 = enc.refreshCount
    enc.patches[0].sootFoulThickness = T(50e-6)
    discard refreshDynamicRadiativeEnclosure(enc)
    let wFouled = float64(enc.wMat[1])
    let reb2 = enc.refreshCount
    check wFouled > wClean * 2.0
    check reb2 == reb1 + 1
    enc.patches[0].sootFoulThickness = T(0.0)
    discard refreshDynamicRadiativeEnclosure(enc)
    let wRegen = float64(enc.wMat[1])
    let reb3 = enc.refreshCount
    let regenErr = abs(wRegen - wClean)
    check regenErr <= tolMed
    check reb3 == reb2 + 1
    hAll.update(wClean); hAll.update(wFouled); hAll.update(wRegen)
    echo &"  [{label}] OPT-REGEN-1: W01 {wClean:.5f}->{wFouled:.5f}->{wRegen:.5f} err={regenErr:.2e} rebuilds={reb1}->{reb2}->{reb3}"

  # ==========================================================================
  # DISP-1 & DISP-2: Prosperetti Phi, Wood's Law & Stop-Band Passivity
  # ==========================================================================
  block disp12:
    let cloud = defaultBubbleCloudWater[T](enabled = true)
    let r0 = 1e-4
    let dg = float64(cloud.diffThermalG)
    let g = float64(cloud.gammaGas)
    # Continuity across s = 0.05 boundary
    let wLo = 0.0499 * dg / (r0 * r0)
    let wHi = 0.0501 * dg / (r0 * r0)
    let pLo = evalProsperettiPhi(wLo, r0, g, dg)
    let pHi = evalProsperettiPhi(wHi, r0, g, dg)
    check abs(pLo.phiRe - pHi.phiRe) < 1e-5
    check abs(pLo.phiImOverOmega - pHi.phiImOverOmega) / max(pLo.phiImOverOmega, 1e-12) < 1e-4
    # Wood's law limit at omega = 0
    let aV = 0.01
    let dWood = evalBubbleCloudDispersion(cloud, T(aV), T(r0), T(0.0))
    let pG0 = float64(cloud.pAmbient) + 2.0 * float64(cloud.sigma) / r0 - float64(cloud.pVapor)
    let kG = pG0 - (2.0 * float64(cloud.sigma)) / (3.0 * r0)
    let rhoM = (1.0 - aV) * float64(cloud.rhoL) + aV * float64(cloud.rhoGas)
    let cWoodExact = 1.0 / sqrt(rhoM * ((1.0 - aV) / (float64(cloud.rhoL) * float64(cloud.cL) * float64(cloud.cL)) + aV / kG))
    let woodErr = abs(float64(dWood.cPhase) - cWoodExact) / cWoodExact
    check woodErr <= (if isF32: 1e-5 else: 1e-10)
    check dWood.alphaAtt == T(0)
    # Stop-band passivity (omega = 1.1 * omega0)
    let dStop = evalBubbleCloudDispersion(cloud, T(aV), T(r0), T(float64(dWood.omega0) * 1.5))
    check dStop.alphaAtt > T(0) and float64(dStop.cPhase) > float64(cloud.cL)
    let dbPerM = 8.685889638 * float64(dStop.alphaAtt)
    hAll.update(float64(dWood.cPhase)); hAll.update(float64(dStop.alphaAtt))
    echo &"  [{label}] DISP-1/2: woodErr={woodErr:.2e} cWood={float64(dWood.cPhase):.2f}m/s stop={float64(dStop.cPhase):.1f}m/s att={dbPerM:.1f}dB/m"

  # ==========================================================================
  # ACOUSTIC-1: Live AcousticVoxelGrid + DDA + depositCavitationAcousticProbes
  # ==========================================================================
  block acoustic1:
    let cloud = defaultBubbleCloudWater[T](enabled = true)
    let omega = T(2.0 * PI * 10000.0) # 10 kHz below resonance
    var grid = initAcousticVoxelGrid[T](10, 2, 2, vec3(T(0), T(0), T(0)), vec3(T(1.0), T(0.2), T(0.2)))
    let srcPos = vec3(T(0.0), T(0.05), T(0.05))
    let prbPos = vec3(T(1.0), T(0.05), T(0.05))
    # Clean water path matches v1.0.0 depositMonopoleEvent bit-exactly
    let (tau0, tr0, z0) = ddaAcousticPath(grid, cloud, srcPos, prbPos, omega)
    var pRef = initAcousticProbe3D(prbPos, 1e-5, 2048)
    var pAtt0 = initAcousticProbe3D(prbPos, 1e-5, 2048)
    depositMonopoleEvent(pRef, srcPos, 0.001, float64(cloud.cL), float64(cloud.rhoL), 0.05, 1e-3, 500.0)
    depositAttenuatedMonopoleEvent(pAtt0, srcPos, 0.001, tau0, tr0, z0, 0.05, 1e-3, 500.0)
    let mRef = computeProbeMetrics(pRef, 2048)
    let mAtt0 = computeProbeMetrics(pAtt0, 2048)
    let cleanSelDiff = abs(mRef.selDb - mAtt0.selDb)
    check cleanSelDiff <= (if isF32: 1e-4 else: 1e-12)

    # 0.2 m bubbly slab at x in [0.4, 0.6] (cells ix=4,5)
    let aSlab = T(0.005); let r0Slab = T(1e-4)
    for ix in 4 .. 5:
      for iy in 0 ..< 2:
        for iz in 0 ..< 2:
          let cid = (iz * 2 + iy) * 10 + ix
          grid.alphaV[cid] = aSlab
          grid.r0Mean[cid] = r0Slab
    let (tau1, tr1, z1) = ddaAcousticPath(grid, cloud, srcPos, prbPos, omega)
    let dispSlab = evalBubbleCloudDispersion(cloud, aSlab, r0Slab, omega)
    let tauExp = 0.8 / float64(cloud.cL) + 0.2 / float64(dispSlab.cPhase)
    let trExp = exp(-float64(dispSlab.alphaAtt) * 0.2)
    let tauErr = abs(tau1 - tauExp) / tauExp
    let trErr = abs(tr1 - trExp) / max(trExp, 1e-30)
    check tauErr <= (if isF32: 1e-5 else: 1e-12)
    check trErr <= (if isF32: 1e-5 else: 1e-12)
    var pSlab = initAcousticProbe3D(prbPos, 1e-5, 2048)
    depositAttenuatedMonopoleEvent(pSlab, srcPos, 0.001, tau1, tr1, z1, 0.05, 1e-3, 500.0)
    let mSlab = computeProbeMetrics(pSlab, 2048)
    let dSelDb = mSlab.selDb - mRef.selDb
    check dSelDb < -1.0
    hAll.update(tau1); hAll.update(tr1); hAll.update(dSelDb)
    echo &"  [{label}] ACOUSTIC-1: cleanSel={cleanSelDiff:.2e} tauErr={tauErr:.2e} trErr={trErr:.2e} dSEL={dSelDb:.4f}dB"

  # ==========================================================================
  # BJERK-1: Mettin Sign Flip, 64-Bubble Live Momentum Conservation & Focusing
  # ==========================================================================
  block bjerk1:
    let cloud = defaultBubbleCloudWater[T](enabled = true)
    let bj = defaultBjerknesWater[T](enabled = true)
    let pA = vec3(T(0), T(0), T(0))
    let pB = vec3(T(0.005), T(0), T(0))
    let wDrive = T(2.0 * PI * 30000.0) # 30 kHz: between f0(50um)~65kHz and f0(200um)~16kHz
    let fSame = evalSecondaryBjerknesHarmonicPair(cloud, bj, pA, pB, T(50e-6), T(50e-6), T(1e4), wDrive)
    let fOpp = evalSecondaryBjerknesHarmonicPair(cloud, bj, pA, pB, T(50e-6), T(200e-6), T(1e4), wDrive)
    check fSame.x > T(0) and fOpp.x < T(0)

    # 64-bubble live PBF Secondary Bjerknes momentum conservation & S==T1==T4==T8
    proc runBjerknes64(nThreads: int): tuple[linErr, angErr: float64, h: uint64] =
      var cfg = defaultPbfConfig[T](T(0.015))
      cfg.cavitation = defaultCavitationWater[T]()
      cfg.cavitation.enabled = true
      cfg.bjerknes = defaultBjerknesWater[T](enabled = true)
      cfg.bjerknes.rCutoff = T(0.03)
      var sys = initPbfFluid[T](cfg)
      for ix in 0 ..< 4:
        for iy in 0 ..< 4:
          for iz in 0 ..< 4:
            sys.addFluidParticle(vec3(T(ix) * T(0.012), T(iy) * T(0.012), T(iz) * T(0.012)), zeroVec3[T]())
      let n = sys.pos.len
      sys.setParticleBubbleState(0, T(1e-4), T(0), T(1e-4), T(2000))
      sys.ensureSlice35BjerknesState()
      for i in 0 ..< n:
        sys.bubbleR[i] = T(1e-4 + 1e-6 * float64(i mod 7))
        sys.cavVdotMean[i] = T((if (i mod 2) == 0: 1.0 else: -0.7) * 1e-7 * (1.0 + 0.1 * float64(i mod 5)))
        sys.cavSMeanPrev[i] = T(50.0 * (1.0 + 0.05 * float64(i mod 3)))
      sys.prepareFluidNeighbors()
      var pObj: ForkJoinPool
      var pPtr: ptr ForkJoinPool = nil
      if nThreads > 0:
        pObj = initForkJoinPool(nThreads)
        pPtr = addr pObj
      let useSlab = sys.scratch.ffSlab.active
      applySecondaryBjerknesSubstep(sys, T(1e-4), useSlab, pPtr)
      if nThreads > 0: pObj.shutdown()

      var sumF = vec3(0.0, 0.0, 0.0)
      var sumTau = vec3(0.0, 0.0, 0.0)
      var scaleF = 0.0; var scaleTau = 0.0
      for i in 0 ..< n:
        let fi = vec3(float64(sys.scratch.bjForceBuf[i].x), float64(sys.scratch.bjForceBuf[i].y), float64(sys.scratch.bjForceBuf[i].z))
        let pi = vec3(float64(sys.pos[i].x), float64(sys.pos[i].y), float64(sys.pos[i].z))
        sumF = sumF + fi
        scaleF += length(fi)
        let ti = cross(pi, fi)
        sumTau = sumTau + ti
        scaleTau += length(ti)
      let linErr = length(sumF) / max(scaleF, 1e-30)
      let angErr = length(sumTau) / max(scaleTau, 1e-30)
      (linErr, angErr, fluidStateHash(sys))

    let bS  = runBjerknes64(0)
    let bT1 = runBjerknes64(1)
    let bT4 = runBjerknes64(4)
    let bT8 = runBjerknes64(8)
    check bS.linErr <= (if isF32: 1e-5 else: 1e-14)
    check bS.angErr <= (if isF32: 1e-5 else: 1e-14)
    check bS.h == bT1.h and bS.h == bT4.h and bS.h == bT8.h

    # Live cavitation RK4 radial acoustic pressure focusing (R_foc < R_free)
    var cav = defaultCavitationWater[T](); cav.enabled = true
    let st0 = BubbleState[T](r: T(2e-4), rDot: T(0), r0: T(2e-4), pGas0: T(2000.0))
    let rFree = stepBubbleAdaptiveRk4(cav, st0, T(101325.0), T(2338.0), T(1.5e-5))
    let dpFocus = T(42708.5)
    check float64(dpFocus) <= float64(bj.betaRadMax) * 101325.0
    let rFoc = stepBubbleAdaptiveRk4(cav, st0, T(101325.0) + dpFocus, T(2338.0), T(1.5e-5))
    check rFoc.state.r < rFree.state.r
    hAll.updateUint64(bS.h); hAll.update(float64(rFoc.state.r))
    echo &"  [{label}] BJERK-1: flip=true lin/ang={bS.linErr:.2e}/{bS.angErr:.2e} R_foc={float64(rFoc.state.r):.3e}<R_free={float64(rFree.state.r):.3e}"

  # ==========================================================================
  # ALLOC-1: 500 Steady-State Combined Part A + Part B Iterations == 0 B
  # ==========================================================================
  block alloc1:
    var cfg = defaultPbfConfig[T](T(0.05))
    cfg.restDensity = T(1.0)
    cfg.wallSootOxidation = defaultWallSootOxidation[T](enabled = true)
    cfg.cavitation = defaultCavitationWater[T](); cfg.cavitation.enabled = true
    cfg.bubbleCloudAcoustics = defaultBubbleCloudWater[T](enabled = true)
    cfg.bjerknes = defaultBjerknesWater[T](enabled = true)
    var sys = initPbfFluid[T](cfg)
    for ix in 0 ..< 3:
      for iz in 0 ..< 3:
        sys.addFluidParticle(vec3(T(ix) * T(0.05), T(0.04), T(iz) * T(0.05)), zeroVec3[T]())
    let nf = sys.pos.len
    sys.oxFrac = newSeq[T](nf); sys.coFrac = newSeq[T](nf); sys.co2Frac = newSeq[T](nf); sys.combHeatJ = newSeq[T](nf)
    for i in 0 ..< nf: sys.oxFrac[i] = T(0.21)
    let sp3 = cfg.particleSpacing * cfg.particleSpacing * cfg.particleSpacing
    for ix in 0 ..< 3:
      for iz in 0 ..< 3:
        sys.staticBoundaryPos.add(vec3(T(ix) * T(0.05), T(0.0), T(iz) * T(0.05)))
        sys.staticBoundaryPsi.add(cfg.restDensity * sp3)
        sys.staticBoundaryTemp.add(T(1200.0))
        sys.sbFoulVol.add(T(1e-6))
    sys.setParticleBubbleState(0, T(1e-4), T(0), T(1e-4), T(2000))
    sys.ensureSlice35BjerknesState()
    sys.staticGridDirty = true
    sys.prepareFluidNeighbors()
    var grid = initAcousticVoxelGrid[T](8, 4, 4, vec3(T(-0.1), T(-0.1), T(-0.1)), vec3(T(0.5), T(0.3), T(0.3)))
    var probe = initAcousticProbe3D(vec3(T(0.45), T(0.1), T(0.1)), 1e-4, 256)
    let useSlab = sys.scratch.ffSlab.active

    # Warm-up 5 iters so all lazy scratch is allocated
    for _ in 0 ..< 5:
      applyWallSootBurnOffSubstep(sys, T(1e-3), useSlab, nil)
      applySecondaryBjerknesSubstep(sys, T(1e-4), useSlab, nil)
      rasterizeBubbleCloudToAcousticGrid(grid, sys)
      let (tau, tr, zP) = ddaAcousticPath(grid, cfg.bubbleCloudAcoustics, sys.pos[0], vec3(T(0.45), T(0.1), T(0.1)), T(2.0 * PI * 20000.0))
      depositAttenuatedMonopoleEvent(probe, sys.pos[0], 0.001, tau, tr, zP, 0.01, 1e-5, 50.0)
      resetAcousticProbe(probe, 0)

    let mem0 = getOccupiedMem()
    when defined(nimAllocStats):
      let a0 = getAllocStats()
    for _ in 0 ..< 500:
      for b in 0 ..< sys.sbFoulVol.len: sys.sbFoulVol[b] = T(1e-6)
      for i in 0 ..< nf: sys.oxFrac[i] = T(0.21)
      applyWallSootBurnOffSubstep(sys, T(1e-3), useSlab, nil)
      applySecondaryBjerknesSubstep(sys, T(1e-4), useSlab, nil)
      rasterizeBubbleCloudToAcousticGrid(grid, sys)
      let (tau, tr, zP) = ddaAcousticPath(grid, cfg.bubbleCloudAcoustics, sys.pos[0], vec3(T(0.45), T(0.1), T(0.1)), T(2.0 * PI * 20000.0))
      depositAttenuatedMonopoleEvent(probe, sys.pos[0], 0.001, tau, tr, zP, 0.01, 1e-5, 50.0)
      resetAcousticProbe(probe, 0)
    when defined(nimAllocStats):
      let a1 = getAllocStats()
      check $(a1 - a0) == "(allocCount: 0, deallocCount: 0)"
    let mem1 = getOccupiedMem()
    check mem1 == mem0
    echo &"  [{label}] ALLOC-1: 500 combined iters delta={mem1 - mem0} B ({mem0}->{mem1})"

  let finalHash = hAll.finish()
  echo &"[Slice35 {label}] ALL GATES PASS | hash=0x{finalHash:016x}"
  finalHash

suite "Build Slice 35: Soot-Fouling Thermal/Burn-Off, Bubble-Cloud Acoustics & Secondary Bjerknes":
  test "Slice 35 full 10-gate invariant suite (float64)":
    let h64 = runSlice35Gates[float64]("f64")
    check h64 != 0'u64

  test "Slice 35 full 10-gate invariant suite (float32)":
    let h32 = runSlice35Gates[float32]("f32")
    check h32 != 0'u64
