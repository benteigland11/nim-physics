## Build Slice 34 — Multi-Step Combustion Kinetics, Talbot (1980) Soot Thermophoresis,
## Per-Band Spectral Fresnel (eta_b, k_b), Selective Coatings & Spectral Soot-Fouling Coupling.
## Covers frozen test gates S34-1 .. S34-11 across float64 and float32.

import std/[unittest, math, strformat]
import nim_physics/math/[vec3, quat, transform]
import nim_physics/determinism
import nim_physics/parallel/pool
import nim_physics/fluid/[rheology, view_factors, pbf_solver, multiphysics_world]

proc runSlice34Gates[T: SomeFloat](label: string): uint64 =
  const isF32 = T is float32
  let tolTight = if isF32: 1e-6 else: 1e-14
  let tolMed   = if isF32: 1e-5 else: 1e-13
  var hAll = initStateHasher()

  # ==========================================================================
  # S34-1, S34-2, S34-3: 2-Step IUPAC Conservation, First Law, Quenching, Dissoc
  # ==========================================================================
  block gate123:
    let comb = defaultMethaneTwoStep[T]()
    let eInit = evalElementalMassFractions(comb, T(0.055), T(0.22), T(0.0), T(0.0), T(0.0))
    var yf = T(0.055); var yo2 = T(0.22); var yco = T(0.0); var yco2 = T(0.0); var yh2o = T(0.0)
    let mass = T(1.25)
    let cp = 1200.0
    var tempK = 1600.0
    let eTot0 = float64(mass) * cp * tempK + evalChemicalEnthalpyJ(comb, yf, yco, mass)
    var maxElemErr = 0.0
    var maxFlErr = 0.0

    for step in 0 ..< 200:
      let r = stepTwoStepCombustionRiccati(comb, yf, yo2, yco, yco2, yh2o, T(tempK), mass, T(5e-4))
      yf = r.yFuel; yo2 = r.yO2; yco = r.yCO; yco2 = r.yCO2; yh2o = r.yH2O
      tempK += float64(r.qCombJ) / (float64(mass) * cp)
      let eCur = evalElementalMassFractions(comb, yf, yo2, yco, yco2, yh2o)
      maxElemErr = max(maxElemErr, abs(eCur.yC - eInit.yC))
      maxElemErr = max(maxElemErr, abs(eCur.yH - eInit.yH))
      maxElemErr = max(maxElemErr, abs(eCur.yO - eInit.yO))
      maxElemErr = max(maxElemErr, abs(eCur.yTot - eInit.yTot))
      let eTotCur = float64(mass) * cp * tempK + evalChemicalEnthalpyJ(comb, yf, yco, mass)
      maxFlErr = max(maxFlErr, abs(eTotCur - eTot0) / abs(eTot0))

    # Endothermic CO2 dissociation at 2600 K (Q < 0)
    let rDiss = stepTwoStepCombustionRiccati(comb, T(0.0), T(0.0), T(0.0), T(0.25), T(0.10), T(2600.0), T(1.0), T(0.05))
    let eD0 = evalElementalMassFractions(comb, T(0.0), T(0.0), T(0.0), T(0.25), T(0.10))
    let eD1 = evalElementalMassFractions(comb, rDiss.yFuel, rDiss.yO2, rDiss.yCO, rDiss.yCO2, rDiss.yH2O)
    maxElemErr = max(maxElemErr, max(abs(eD1.yC - eD0.yC), max(abs(eD1.yH - eD0.yH), abs(eD1.yO - eD0.yO))))
    let hD0 = evalChemicalEnthalpyJ(comb, T(0.0), T(0.0), T(1.0))
    let hD1 = evalChemicalEnthalpyJ(comb, rDiss.yFuel, rDiss.yCO, T(1.0))
    maxFlErr = max(maxFlErr, abs((hD1 - hD0) + float64(rDiss.qCombJ)) / max(1.0, abs(float64(rDiss.qCombJ))))

    # Cold-wall CO quenching (950 K) vs hot-core burnout (1800 K)
    let rCold = stepTwoStepCombustionRiccati(comb, T(0.0), T(0.15), T(0.05), T(0.05), T(0.10), T(950.0), T(1.0), T(0.02))
    let rHot  = stepTwoStepCombustionRiccati(comb, T(0.0), T(0.15), T(0.05), T(0.05), T(0.10), T(1800.0), T(1.0), T(0.02))

    check maxElemErr <= tolTight
    check maxFlErr <= tolTight
    check float64(rDiss.qCombJ) < -1000.0
    check float64(rCold.yCO) > 10.0 * float64(rHot.yCO)
    echo &"  [{label}] S34-1..3: maxElemErr={maxElemErr:.3e} maxFlErr={maxFlErr:.3e} qDiss2600={float64(rDiss.qCombJ):.2f}J yCO(950/1800)={float64(rCold.yCO):.5f}/{float64(rHot.yCO):.5f}"

    # Trap 2 live check: 2-step combustion enabled WITHOUT sootOptical feeds combHeatJ into PBF thermal PCG
    var cfg = defaultPbfConfig[T](T(0.05))
    cfg.restDensity = T(1.0)
    cfg.thermal = defaultThermalPhase[T]()
    cfg.thermal.enabled = true
    cfg.thermal.tRef = T(2600.0)
    cfg.thermal.specificHeat = T(1200.0)
    cfg.thermal.conductivity = T(0.05)
    cfg.twoStepComb = defaultMethaneTwoStep[T]()
    cfg.sootOptical.enabled = false
    var f = initPbfFluid[T](cfg)
    f.addFluidParticle(vec3(T(0), T(0), T(0)), zeroVec3[T]())
    f.setParticleTwoStepSpecies(0, T(0.0), T(0.0), T(0.0), T(0.25), T(0.10))
    # Trap 7 check: late particle addition keeps coFrac/co2Frac/h2oFrac synchronized
    f.addFluidParticle(vec3(T(0.2), T(0), T(0)), zeroVec3[T]())
    check f.coFrac.len == 2 and f.co2Frac.len == 2 and f.h2oFrac.len == 2
    f.temp = @[T(2600.0), T(950.0)]
    f.enthalpy = @[enthalpyFromTemp(cfg.thermal, T(2600.0)), enthalpyFromTemp(cfg.thermal, T(950.0))]
    applyTwoStepCombustionSubstep(f, T(0.05))
    check float64(f.combHeatJ[0]) < 0.0  # Endothermic dissociation heat sink
    hAll.update(float64(rDiss.qCombJ))
    hAll.update(float64(rCold.yCO))
    hAll.update(float64(rHot.yCO))

  # ==========================================================================
  # S34-4 & S34-5: Talbot K_th, Stiff 50x-CFL SPH Thermophoresis, Cold/Hot Wall
  #                Fouling & Trap 6 Fouling-Dirty Enclosure Refresh
  # ==========================================================================
  block gate45:
    let kCont = evalTalbotKth(1e-4, 0.1)
    let kFree = evalTalbotKth(1e4, 0.1)
    check kCont > 0.05 and kCont < 0.25
    check kFree > 0.50 and kFree < 0.60

    # Build a 3D SPH column between a cold wall (x = 0, Tw = 350 K) and hot wall (x = L, Tw = 1900 K)
    proc buildThermophoreticFluid(nThreads: int): tuple[hash: uint64, relVolErr, minFv, foulCold, foulHot: float64, fSys: PbfFluidSystem[T]] =
      let sp = T(0.02)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(0.35)
      cfg.rheology = defaultRheology[T]()
      cfg.rheology.viscosity = T(4e-5)
      cfg.sootThermophoresis = defaultSootThermophoresis[T]()
      cfg.sootThermophoresis.enabled = true
      var f = initPbfFluid[T](cfg)
      let nx = 8
      for ix in 0 ..< nx:
        f.addFluidParticle(vec3(T(float64(ix + 1) * float64(sp)), T(0), T(0)), zeroVec3[T]())
      f.temp.setLen(nx)
      f.ensureSlice32SootState()
      for ix in 0 ..< nx:
        f.temp[ix] = T(400.0 + 1400.0 * (float64(ix) / float64(nx - 1)))
        f.sootFv[ix] = T(5e-5)
      # Cold wall at x = 0 (idx 0), hot wall at x = (nx + 1)*sp (idx 1)
      f.staticBoundaryPos = @[vec3(T(0), T(0), T(0)), vec3(T(float64(nx + 1) * float64(sp)), T(0), T(0))]
      f.staticBoundaryPsi = @[f.particleMass, f.particleMass]
      f.staticBoundaryTemp = @[T(350.0), T(1900.0)]
      # Populate predicted positions, rho, and CSR neighbor lists directly
      f.scratch.predX.setLen(nx); f.scratch.predY.setLen(nx); f.scratch.predZ.setLen(nx); f.scratch.rho.setLen(nx)
      for i in 0 ..< nx:
        f.scratch.predX[i] = f.pos[i].x; f.scratch.predY[i] = f.pos[i].y; f.scratch.predZ[i] = f.pos[i].z
        f.scratch.rho[i] = cfg.restDensity
      let h2 = f.kernel.h * f.kernel.h
      f.scratch.ffSlab.active = false
      f.scratch.ffOff = newSeq[int32](nx + 1)
      f.scratch.ffIdx.setLen(0)
      f.scratch.sbOff = newSeq[int32](nx + 1)
      f.scratch.sbIdx.setLen(0)
      for i in 0 ..< nx:
        f.scratch.ffOff[i] = int32(f.scratch.ffIdx.len)
        for j in 0 ..< nx:
          if i != j and lengthSq(f.pos[i] - f.pos[j]) < h2:
            f.scratch.ffIdx.add(int32(j))
        f.scratch.sbOff[i] = int32(f.scratch.sbIdx.len)
        for b in 0 ..< f.staticBoundaryPos.len:
          if lengthSq(f.pos[i] - f.staticBoundaryPos[b]) < h2:
            f.scratch.sbIdx.add(int32(b))
      f.scratch.ffOff[nx] = int32(f.scratch.ffIdx.len)
      f.scratch.sbOff[nx] = int32(f.scratch.sbIdx.len)

      let vi = float64(f.particleMass) / float64(cfg.restDensity)
      var initVol = 0.0
      for i in 0 ..< nx: initVol += vi * float64(f.sootFv[i])

      var poolObj: ForkJoinPool
      var pPtr: ptr ForkJoinPool = nil
      if nThreads > 0:
        poolObj = initForkJoinPool(nThreads)
        pPtr = addr poolObj
      # Stiff 50x-CFL stress steps (dt = 2.0 s)
      for step in 0 ..< 20:
        applySootThermophoresisSubstep(f, T(2.0), false, pPtr)
      if nThreads > 0: poolObj.shutdown()

      var endVol = float64(f.sbFoulVol[0]) + float64(f.sbFoulVol[1])
      var minFv = 1e9
      for i in 0 ..< nx:
        let fv = float64(f.sootFv[i])
        endVol += vi * fv
        if fv < minFv: minFv = fv
      (fluidStateHash(f), abs(endVol - initVol) / initVol, minFv, float64(f.sbFoulVol[0]), float64(f.sbFoulVol[1]), f)

    let rS  = buildThermophoreticFluid(0)
    let rT1 = buildThermophoreticFluid(1)
    let rT4 = buildThermophoreticFluid(4)
    let rT8 = buildThermophoreticFluid(8)
    check rS.relVolErr <= tolTight
    check rS.minFv >= 0.0
    check rS.foulCold > 0.0
    check rS.foulHot == 0.0
    check rS.hash == rT1.hash and rS.hash == rT4.hash and rS.hash == rT8.hash
    echo &"  [{label}] S34-4..5: kCont={kCont:.5f} kFree={kFree:.5f} relVolErr={rS.relVolErr:.3e} minFv={rS.minFv:.3e} foulCold={rS.foulCold:.3e} foulHot={rS.foulHot:.1f}"
    hAll.update(rS.foulCold)
    hAll.update(float64(rS.hash and 0xffffffff'u64))

    # Trap 6: syncWallSootFoulingToEnclosure triggers fouling-dirty refresh
    let qId = identityQuat[T]()
    let pFoul = @[
      RadiativePatch[T](kind: rpkQuad, thermalKind: 0'u8, thermalOwn: 0'i32, thermalSub: 0'i32,
        worldXform: Transform[T](translation: vec3(T(0), T(0), T(0)), rotation: qId),
        hx: T(0.1), hy: T(0.1), emissivity: T(0.05), active: true, sootFoulOptics: defaultSootFoulingOptics[T]()),
      RadiativePatch[T](kind: rpkQuad, thermalKind: 0'u8, thermalOwn: 1'i32, thermalSub: 0'i32,
        worldXform: Transform[T](translation: vec3(T(0.18), T(0), T(0)), rotation: quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(PI))),
        hx: T(0.1), hy: T(0.1), emissivity: T(0.85), active: true, sootFoulOptics: defaultSootFoulingOptics[T]()),
    ]
    var enc = initDynamicRadiativeEnclosure[T](pFoul, closedEnclosure = true, raysPerPatch = 32)
    enc.foulDirtyEps = T(1e-12)
    check refreshDynamicRadiativeEnclosure(enc, nil, forceRefresh = true)
    let c0 = enc.refreshCount
    check not refreshDynamicRadiativeEnclosure(enc, nil, forceRefresh = false)  # cache hit
    var coupler = initMultiPhysicsCoupler[T]()
    syncWallSootFoulingToEnclosure(coupler, rS.fSys, enc)
    check float64(enc.patches[0].sootFoulThickness) > 0.0
    check float64(enc.patches[1].sootFoulThickness) == 0.0
    check refreshDynamicRadiativeEnclosure(enc, nil, forceRefresh = false)  # Trap 6 dirty refresh!
    check enc.refreshCount == c0 + 1
    check not refreshDynamicRadiativeEnclosure(enc, nil, forceRefresh = false)  # cache hit after snapshot

  # ==========================================================================
  # S34-6: Cancellation-Free Fresnel Far-IR Metal, Brewster, TIR, k->0+
  # ==========================================================================
  block gate6:
    let (rM, eM) = evalFresnelExact(fmkConductor, T(0.7), T(0), T(0.05), T(80.0))
    let (_, eM64) = evalFresnelExact(fmkConductor, 0.7'f64, 0.0'f64, 0.05'f64, 80.0'f64)
    check abs(float64(eM) - eM64) / eM64 <= tolTight
    check abs(float64(rM) + float64(eM) - 1.0) <= tolTight

    # TIR for internal reflection n = 0.6 at grazing mu = 0.5 (sin^2 = 0.75 > 0.36)
    let (rTir, eTir) = evalFresnelExact(fmkDielectric, T(0.5), T(0), T(0.6), T(0))
    check float64(rTir) == 1.0 and float64(eTir) == 0.0

    # k -> 0+ continuity between fmkConductor and fmkDielectric
    let (rD, eD) = evalFresnelExact(fmkDielectric, T(0.6), T(0), T(1.5), T(0))
    let (rC0, eC0) = evalFresnelExact(fmkConductor, T(0.6), T(0), T(1.5), T(0))
    check abs(float64(rD) - float64(rC0)) <= tolTight
    check abs(float64(eD) - float64(eC0)) <= tolTight

    # Brewster angle for dielectric n = 1.5: cos(theta_B) = 1 / sqrt(1 + n^2) -> R_p == 0, R = 0.5 * R_s
    let nB = 1.5
    let muB = 1.0 / sqrt(1.0 + nB * nB)
    let (rB, _) = evalFresnelExact(fmkDielectric, T(muB), T(0), T(nB), T(0))
    let sin2B = 1.0 - muB * muB
    let cosT = sqrt(1.0 - sin2B / (nB * nB))
    let rsExact = (muB - nB * cosT) / (muB + nB * cosT)
    check abs(float64(rB) - 0.5 * rsExact * rsExact) <= tolTight
    echo &"  [{label}] S34-6: metalRelErr={abs(float64(eM) - eM64) / eM64:.3e} brewsterErr={abs(float64(rB) - 0.5 * rsExact * rsExact):.3e}"
    hAll.update(float64(eM))

  # ==========================================================================
  # S34-7: 4-Band Planck Partition Sum, Derivative Sum & FD Agreement
  # ==========================================================================
  block gate7:
    let pModel = initPlanckBandModel[T]([1.5, 3.0, 8.0], [0.8, 2.2, 5.0, 12.0])
    for tk in [300.0, 900.0, 1500.0, 3000.0, 5778.0]:
      let a = evalWsggWeights(pModel, tk)
      let da = evalWsggWeightDeriv(pModel, tk)
      var sumA = 0.0; var sumDa = 0.0
      for b in 0 ..< 4:
        sumA += a[b]; sumDa += da[b]
      check abs(sumA - 1.0) <= 1e-14
      check abs(sumDa) <= 1e-14
      let hFd = 1e-4 * tk
      let aP = evalWsggWeights(pModel, tk + hFd)
      let aM = evalWsggWeights(pModel, tk - hFd)
      for b in 0 ..< 4:
        let fd = (aP[b] - aM[b]) / (2.0 * hFd)
        check abs(da[b] - fd) <= 1e-10

  # ==========================================================================
  # S34-8 & S34-9: Live 3D Dissimilar Spectral + Soot-Fouled Anisotropic Cavity
  #                + SW vs FIR Fouling Darkening + Exact Directional Kirchhoff
  # ==========================================================================
  block gate89:
    let goldEta = [0.47, 1.2, 4.5, 14.0]
    let goldK   = [2.83, 14.0, 32.0, 75.0]
    let repLam  = [0.8, 2.2, 5.0, 12.0]
    let deltaTest = 2.0e-6
    var maxKirchErr = 0.0
    var darkSW = 0.0; var darkFIR = 0.0
    for b in 0 ..< 4:
      let (rSub, _) = evalFresnelExact(fmkConductor, 0.8'f64, 0.0, goldEta[b], goldK[b])
      let (rSoot, _) = evalFresnelExact(fmkConductor, 0.8'f64, 0.0, 1.75, 0.65)
      let kappaB = 1.0e6 * (1.0 / repLam[b])
      let (rFoul, epsFoul) = evalSootFouledOptics(rSub, rSoot, 0.8, kappaB, deltaTest)
      maxKirchErr = max(maxKirchErr, abs(rFoul + epsFoul - 1.0))
      let frac = (epsFoul - (1.0 - rSub)) / max((1.0 - rSoot) - (1.0 - rSub), 1e-12)
      if b == 0: darkSW = frac
      if b == 3: darkFIR = frac
    check maxKirchErr <= 1e-14
    check darkSW > 2.5 * darkFIR
    hAll.update(darkSW)
    hAll.update(darkFIR)

    # Closed 6-wall 3D spectral + soot-fouled anisotropic cube cavity
    let half = T(0.5)
    let wallXforms = [
      Transform[T](translation: vec3(T(0), T(0), -half), rotation: identityQuat[T]()),
      Transform[T](translation: vec3(T(0), T(0),  half), rotation: quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))),
      Transform[T](translation: vec3(-half, T(0), T(0)), rotation: quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.5 * PI))),
      Transform[T](translation: vec3( half, T(0), T(0)), rotation: quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(-0.5 * PI))),
      Transform[T](translation: vec3(T(0), -half, T(0)), rotation: quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(-0.5 * PI))),
      Transform[T](translation: vec3(T(0),  half, T(0)), rotation: quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(0.5 * PI))),
    ]
    var cubePatches = newSeq[RadiativePatch[T]](6)
    for i in 0 ..< 6:
      cubePatches[i] = RadiativePatch[T](
        kind: rpkQuad, thermalKind: 0'u8, thermalOwn: int32(i), thermalSub: 0'i32,
        worldXform: wallXforms[i], hx: half, hy: half, emissivity: T(0.7), active: true
      )
    var enc = initDynamicRadiativeEnclosure[T](cubePatches, closedEnclosure = true, raysPerPatch = 128)
    enc.wsgg = initPlanckBandModel[T]([1.5, 3.0, 8.0], repLam)

    # Wall 0: Pure fouled Gold conductor (rho_d = 0!) with anisotropic roughness
    enc.patches[0].hasSpectralOptics = true
    enc.patches[0].specularRoughness = T(0.15)
    enc.patches[0].specularRoughnessY = T(0.35)
    enc.patches[0].sootFoulThickness = T(deltaTest)
    enc.patches[0].sootFoulOptics = defaultSootFoulingOptics[T]()
    for b in 0 ..< 4:
      enc.patches[0].spectralBands[b] = SpectralBandOptics[T](
        fresnelKind: fmkConductor, eta: T(goldEta[b]), k: T(goldK[b]), rho0: T(0), epsBase: T(1.0)
      )
    # Wall 1: Selective solar absorber
    let selEps = [0.94, 0.85, 0.08, 0.05]
    enc.patches[1].hasSpectralOptics = true
    for b in 0 ..< 4:
      enc.patches[1].spectralBands[b] = SpectralBandOptics[T](
        fresnelKind: fmkConstant, rho0: T(0.04), epsBase: T(selEps[b] * 0.96)
      )
    # Wall 2: Radiative cooler
    let colEps = [0.08, 0.12, 0.90, 0.94]
    enc.patches[2].hasSpectralOptics = true
    for b in 0 ..< 4:
      enc.patches[2].spectralBands[b] = SpectralBandOptics[T](
        fresnelKind: fmkConstant, rho0: T(0.04), epsBase: T(colEps[b] * 0.96)
      )
    # Walls 3..5: Clean dielectric / gray walls
    enc.patches[3].hasSpectralOptics = true
    for b in 0 ..< 4:
      enc.patches[3].spectralBands[b] = SpectralBandOptics[T](
        fresnelKind: fmkDielectric, eta: T(1.5), k: T(0), rho0: T(0), epsBase: T(1.0)
      )

    check refreshDynamicRadiativeEnclosure(enc, nil, forceRefresh = true)
    check enc.maxTelescopingErr <= tolMed

    # Verify exact symmetry (maxRec == 0.0) and exact isothermal equilibrium (maxIsoQ == 0.0 W)
    let nP = 6
    var maxRec = 0.0
    for b in 0 ..< 4:
      let off = b * nP * nP
      for i in 0 ..< nP:
        for j in (i + 1) ..< nP:
          maxRec = max(maxRec, abs(float64(enc.wMatBands[off + i * nP + j]) - float64(enc.wMatBands[off + j * nP + i])))
    check maxRec == 0.0

    var maxIsoQ = 0.0
    var dummyHits = 0
    for i in 0 ..< nP:
      var qI = 0.0
      for j in 0 ..< nP:
        if i == j: continue
        var wb: array[MaxWsggBands, float64]
        for b in 0 ..< 4: wb[b] = float64(enc.wMatBands[b * nP * nP + i * nP + j])
        let (_, flx) = evalWsggEdgeLinearization(enc.wsgg, wb, 1200.0, 1200.0, dummyHits)
        qI += flx
      maxIsoQ = max(maxIsoQ, abs(qI))
    check maxIsoQ == 0.0
    echo &"  [{label}] S34-8..9: maxTele={enc.maxTelescopingErr:.3e} maxRec={maxRec:.1e} maxIsoQ={maxIsoQ:.1e}W darkSW={darkSW*100:.2f}% darkFIR={darkFIR*100:.2f}% kirchErr={maxKirchErr:.1e}"
    hAll.update(float64(enc.wMatBands[0 * nP * nP + 0 * nP + 1]))
    hAll.update(float64(enc.wMatBands[3 * nP * nP + 0 * nP + 1]))

    # ========================================================================
    # S34-10 & S34-11: Solar Irradiation Equilibrium (Dirichlet Diag-Tangent),
    #                  40-Step Closed-Enclosure First Law & Zero Steady-State Allocs
    # ========================================================================
    proc solveSolarEq(epsArr: array[4, float64]): tuple[tEq: float64, iters: int] =
      var wSun, wSky: array[MaxWsggBands, float64]
      for b in 0 ..< 4:
        wSun[b] = epsArr[b] * 5.0e-4
        wSky[b] = epsArr[b] * (1.0 - 5.0e-4)
      var t = 300.0
      var it = 0
      for k in 1 .. 40:
        it = k
        let (gS, fS) = evalMultiBandDirichletFluxAndDiagTan(enc.wsgg, wSun, t, 5778.0)
        let (gK, fK) = evalMultiBandDirichletFluxAndDiagTan(enc.wsgg, wSky, t, 3.0)
        let dtStep = -(fS + fK) / max(gS + gK, 1e-30)
        t = max(10.0, t + dtStep)
        if abs(dtStep) < 1e-10: break
      (t, it)

    let eqGray = solveSolarEq([0.50, 0.50, 0.50, 0.50])
    let eqSel  = solveSolarEq(selEps)
    let eqCool = solveSolarEq(colEps)
    check eqSel.tEq > eqGray.tEq + 200.0
    check eqCool.tEq < eqGray.tEq - 300.0
    check eqGray.iters <= 15 and eqSel.iters <= 25 and eqCool.iters <= 10
    hAll.update(eqSel.tEq)
    hAll.update(eqCool.tEq)

    # 40-step closed-enclosure First Law + zero steady-state allocations
    var tNodes = @[1800.0, 1200.0, 600.0, 900.0, 1100.0, 750.0]
    var tNext  = @[1800.0, 1200.0, 600.0, 900.0, 1100.0, 750.0]
    let cap = 2500.0
    let dtRad = 0.05
    var eInit = 0.0
    for i in 0 ..< nP: eInit += cap * tNodes[i]

    # Warmup 1 step so any lazy runtime init is done
    discard refreshDynamicRadiativeEnclosure(enc, nil, forceRefresh = true)
    when defined(nimAllocStats):
      let a0 = getAllocStats()
    let mem0 = getOccupiedMem()
    for step in 0 ..< 40:
      for i in 0 ..< nP: tNext[i] = tNodes[i]
      for pic in 0 ..< 12:
        var maxRes = 0.0
        var qNet: array[6, float64]
        var gDiag: array[6, float64]
        for i in 0 ..< nP:
          qNet[i] = cap * (tNext[i] - tNodes[i])
          gDiag[i] = cap
        for i in 0 ..< nP:
          for j in (i + 1) ..< nP:
            var wb: array[MaxWsggBands, float64]
            for b in 0 ..< 4: wb[b] = float64(enc.wMatBands[b * nP * nP + i * nP + j])
            let (gM, flx) = evalWsggEdgeLinearization(enc.wsgg, wb, tNext[i], tNext[j], dummyHits)
            qNet[i] += dtRad * flx
            qNet[j] -= dtRad * flx
            gDiag[i] += dtRad * gM
            gDiag[j] += dtRad * gM
        for i in 0 ..< nP:
          let stepT = -qNet[i] / gDiag[i]
          tNext[i] += stepT
          maxRes = max(maxRes, abs(stepT))
        if maxRes < 1e-12: break
      for i in 0 ..< nP: tNodes[i] = tNext[i]
    let mem1 = getOccupiedMem()
    when defined(nimAllocStats):
      let a1 = getAllocStats()
      check $(a1 - a0) == "(allocCount: 0, deallocCount: 0)"
    check mem1 == mem0

    var eEnd = 0.0
    for i in 0 ..< nP:
      eEnd += cap * tNodes[i]
      hAll.update(tNodes[i])
    let radFlErr = abs(eEnd - eInit) / eInit
    check radFlErr <= tolMed
    echo &"  [{label}] S34-10..11: solarEq gray={eqGray.tEq:.2f}K({eqGray.iters}it) sel={eqSel.tEq:.2f}K({eqSel.iters}it) cool={eqCool.tEq:.2f}K({eqCool.iters}it) radFlErr={radFlErr:.3e}"

    # Parallel enclosure refresh determinism: S == T1 == T4 == T8
    proc hashEncRefresh(nThreads: int): uint64 =
      var e2 = enc
      var pObj: ForkJoinPool
      var pPtr: ptr ForkJoinPool = nil
      if nThreads > 0:
        pObj = initForkJoinPool(nThreads)
        pPtr = addr pObj
      discard refreshDynamicRadiativeEnclosure(e2, pPtr, forceRefresh = true)
      if nThreads > 0: pObj.shutdown()
      var hh = initStateHasher()
      for v in e2.wMatBands: hh.update(float64(v))
      hh.finish()

    let hS  = hashEncRefresh(0)
    let hT1 = hashEncRefresh(1)
    let hT4 = hashEncRefresh(4)
    let hT8 = hashEncRefresh(8)
    check hS == hT1 and hS == hT4 and hS == hT8
    hAll.update(float64(hS and 0xffffffff'u64))

  let finalHash = hAll.finish()
  echo &"[Slice34 {label}] ALL GATES S34-1..S34-11 PASS | hash=0x{finalHash:016x}"
  finalHash

suite "Build Slice 34: Multi-Step Combustion, Soot Thermophoresis & Spectral Fresnel Coatings":
  test "S34-1..S34-11 full invariant suite (float64)":
    let h64 = runSlice34Gates[float64]("f64")
    check h64 != 0'u64

  test "S34-1..S34-11 full invariant suite (float32)":
    let h32 = runSlice34Gates[float32]("f32")
    check h32 != 0'u64
