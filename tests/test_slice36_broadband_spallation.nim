## Build Slice 36 — Multi-Frequency Broadband Acoustic Attenuation, ISO 18405 Spectral
## Hydrophone PSD & Dynamic Wall-Cake Spallation / Shear Erosion / Thermal-Shock Delamination.
## Covers all 11 frozen invariant gates (G1..G11) across float64 and float32.

import std/[unittest, math, strformat]
import nim_physics/math/[vec3, quat, transform]
import nim_physics/determinism
import nim_physics/parallel/pool
import nim_physics/fluid/[rheology, view_factors, acoustic_probes, pbf_solver, multiphysics_world]

proc buildSpallChannel[T: SomeFloat](isothermal: bool; useRheoMu: bool; mode = wseCombinedSpallation): PbfFluidSystem[T] =
  var cfg = defaultPbfConfig[T]()
  cfg.restDensity = T(1.2)
  cfg.particleSpacing = T(0.02)
  cfg.supportScale = T(2.1)
  cfg.gravity = zeroVec3[T]()
  cfg.rheology = defaultRheology[T]()
  cfg.rheology.kind = rkNone
  cfg.rheology.viscosity = T(0.02)
  cfg.wallSootSpallation = defaultWallSootSpallation[T](enabled = true)
  cfg.wallSootSpallation.mode = mode
  cfg.wallSootSpallation.tauCrit0 = T(5.0)
  cfg.wallSootSpallation.erodibilityM = T(2.0e-4)
  cfg.wallSootSpallation.kSpall = T(1.5)
  cfg.wallSootSpallation.betaKs = T(0.08)
  cfg.wallSootSpallation.gammaSpall = T(1.5)
  cfg.wallSootSpallation.deltaWeakRef = T(2.0e-4)
  cfg.wallSootSpallation.enableThermalShock = not isothermal
  cfg.wallSootSpallation.fineToPartFrac = T(0.1)
  cfg.wallSootSpallation.flakeToPartFrac = T(0.9)
  cfg.wallSootSpallation.applyDragImpulse = true
  var f = initPbfFluid[T](cfg)
  let sp = cfg.particleSpacing
  var sbPos: seq[Vec3[T]] = @[]
  var sbNorm: seq[Vec3[T]] = @[]
  var sbPsi: seq[T] = @[]
  let psi = T(float64(cfg.restDensity) * pow(float64(sp), 3.0))
  for ix in 0 ..< 6:
    for iz in 0 ..< 4:
      sbPos.add(vec3(T(ix) * sp, T(0), T(iz) * sp))
      sbNorm.add(vec3(T(0), T(1), T(0)))
      sbPsi.add(psi)
  f.staticBoundaryPos = sbPos
  f.staticBoundaryNormal = sbNorm
  f.staticBoundaryPsi = sbPsi
  f.sbFoulVol = newSeq[T](sbPos.len)
  for b in 0 ..< sbPos.len:
    f.sbFoulVol[b] = T(1.5e-8)
  if not isothermal:
    f.staticBoundaryTemp = newSeq[T](sbPos.len)
    for b in 0 ..< sbPos.len: f.staticBoundaryTemp[b] = T(350.0)
  for ix in 0 ..< 6:
    for iy in 1 .. 2:
      for iz in 0 ..< 4:
        f.addFluidParticle(
          vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp),
          vec3(T(8.0 * float64(iy)), T(0), T(0)),
        )
  if not isothermal:
    f.temp = newSeq[T](f.pos.len)
    for i in 0 ..< f.pos.len: f.temp[i] = T(950.0)
  if useRheoMu:
    f.scratch.rheoMuEff = newSeq[T](f.pos.len)
    for i in 0 ..< f.pos.len: f.scratch.rheoMuEff[i] = T(0.04) # 2x effective viscosity
  # Build CSR static-boundary neighbor list directly for clean substep tests
  let nf = f.pos.len
  f.scratch.sbOff.setLen(nf + 1)
  f.scratch.sbIdx.setLen(0)
  let h = f.kernel.h
  for i in 0 ..< nf:
    f.scratch.sbOff[i] = int32(f.scratch.sbIdx.len)
    for b in 0 ..< sbPos.len:
      if length(f.pos[i] - sbPos[b]) < h:
        f.scratch.sbIdx.add(int32(b))
  f.scratch.sbOff[nf] = int32(f.scratch.sbIdx.len)
  f

proc runSlice36Gates[T: SomeFloat](label: string): uint64 =
  const isF32 = T is float32
  let tolTight = if isF32: 1e-5 else: 1e-13
  let tolBand  = if isF32: 1e-5 else: 1e-14
  var hAll = initStateHasher()

  # ==========================================================================
  # G1: IEC 61260-1 Decidecade/Octave Band Bank & Blake (1986) Weight Sum
  # ==========================================================================
  let bank = initAcousticBandBank[T](abkDecidecade, 0, 16, 1000.0)
  var weights: array[MaxAcousticBands, float64]
  evalCavitationBandWeights(bank, 2.0e-4, 101325.0, 998.2, 1.4, weights)
  var wSum = 0.0
  for b in 0 ..< bank.nBands:
    check weights[b] >= 0.0
    wSum += weights[b]
  let wSumErr = abs(wSum - 1.0)
  check wSumErr < (if isF32: 1e-6 else: 1e-14)
  hAll.update(wSum)
  echo &"  [{label}] G1: Blake weight sumErr={wSumErr:.3e}"

  # ==========================================================================
  # G2 & G3: Causal Multi-Band 3D DDA Minnaert Notch & Exactness vs 16x Single-Band
  # ==========================================================================
  var cloudCfg = defaultBubbleCloudWater[T](enabled = true)
  var grid = initAcousticVoxelGrid[T](
    8, 4, 4, vec3(T(0.0), T(0.0), T(0.0)), vec3(T(0.8), T(0.4), T(0.4))
  )
  for iz in 0 ..< 4:
    for iy in 0 ..< 4:
      for ix in 2 ..< 6:
        let cid = (iz * 4 + iy) * 8 + ix
        grid.alphaV[cid] = T(0.005)
        grid.r0Mean[cid] = T(2.0e-4) # Minnaert f0 ~ 16.3 kHz (band 12: 15.85 kHz)
  var cache: AcousticBandVoxelCache[T]
  ensureAcousticBandVoxelCache(cache, 8, 4, 4, bank.nBands, grid.bMin, grid.bMax)
  precomputeAcousticBandCache(cache, grid.alphaV, grid.r0Mean, bank, cloudCfg)

  let srcPos = vec3(T(0.05), T(0.2), T(0.2))
  let probePos = vec3(T(0.75), T(0.2), T(0.2))
  var mbRes: MultiBandPathResult
  ddaAcousticPathMultiBand(cache, cloudCfg, srcPos, probePos, mbRes)
  check mbRes.nBands == 16
  let dbPass = -20.0 / ln(10.0) * mbRes.optDepth[0]
  let dbNotch = -20.0 / ln(10.0) * mbRes.optDepth[12]
  check dbNotch < dbPass - 100.0
  let dist = float64(length(probePos - srcPos))
  let tauVacuum = dist / float64(cloudCfg.cL)
  for b in 0 ..< bank.nBands:
    # Causal arrival speed c_arr <= c_L => tauArr >= dist / c_L
    check mbRes.tauArr[b] >= tauVacuum - 1e-12
    hAll.update(mbRes.tauArr[b])
    hAll.update(mbRes.ampTrans[b])

  # G3: Compare single-pass multi-band optDepth & ampTrans vs 16x single-band ddaAcousticPath
  var maxTransErr = 0.0
  for b in 0 ..< bank.nBands:
    let (_, trRef, _) = ddaAcousticPath(grid, cloudCfg, srcPos, probePos, bank.omegaRad[b])
    let err = abs(mbRes.ampTrans[b] - trRef)
    if err > maxTransErr: maxTransErr = err
  check maxTransErr < tolTight
  echo &"  [{label}] G2/G3: pass(1kHz)={dbPass:.2f} dB notch(15.85kHz)={dbNotch:.2f} dB maxTransErr={maxTransErr:.3e}"

  # ==========================================================================
  # G4: Live MultiPhysicsCoupler Broadband Deposition + Welch Hann PSD Parseval & Band-Sum
  # ==========================================================================
  block g4:
    var coupler = MultiPhysicsCoupler[T]()
    coupler.acousticGrid = grid
    coupler.setAcousticBandBank(bank)
    var pr = initAcousticProbe3D[T](probePos, 1.0e-5, 2048)
    coupler.acousticProbes.add(pr)
    var cfg = defaultPbfConfig[T]()
    cfg.cavitation = defaultCavitationWater[T]()
    cfg.cavitation.enabled = true
    cfg.bubbleCloudAcoustics = cloudCfg
    var fCav = initPbfFluid[T](cfg)
    fCav.addFluidParticle(srcPos, zeroVec3[T]())
    # Add live bubble screen particles spanning grid cells ix in 2..<6, iy in 1..2, iz in 1..2 (dx = 0.1 m)
    for ix in 2 ..< 6:
      for iy in 1 .. 2:
        for iz in 1 .. 2:
          fCav.addFluidParticle(vec3(T((float64(ix) + 0.5) * 0.1), T((float64(iy) + 0.5) * 0.1), T((float64(iz) + 0.5) * 0.1)), zeroVec3[T]())
    let nCav = fCav.pos.len
    fCav.vaporFrac = newSeq[T](nCav)
    fCav.bubbleR0 = newSeq[T](nCav)
    fCav.cavAcImpulseSigned = newSeq[T](nCav)
    fCav.cavEAcoustic = newSeq[T](nCav)
    fCav.cavSPeak = newSeq[T](nCav)
    fCav.cavTPeakRel = newSeq[T](nCav)
    fCav.bubbleR0[0] = T(2.0e-4)
    fCav.cavAcImpulseSigned[0] = T(0.05)
    fCav.cavEAcoustic[0] = T(0.8)
    fCav.cavSPeak[0] = T(120.0)
    fCav.cavTPeakRel[0] = T(0.0)
    for k in 1 ..< nCav:
      fCav.vaporFrac[k] = T(1.0e-3)
      fCav.bubbleR0[k] = T(2.0e-4)
    depositCavitationAcousticProbes(coupler, fCav)
    check coupler.acousticProbes[0].totalMultiBandDeposits == 1'i64
    check computeProbeBandSelDb(coupler.acousticProbes[0], 0) >
          computeProbeBandSelDb(coupler.acousticProbes[0], 12) + 50.0
    var sc = initSpectralPsdScratch(512, wkHann)
    var workBuf = newSeq[float64](1024)
    var summary: BandSpectralSummary
    computeProbeWelchPsd(coupler.acousticProbes[0], 0, 1024, workBuf, bank, sc, summary)
    let parsevalRel = abs(summary.msPsdTotal - summary.msTimeWeighted) / max(summary.msTimeWeighted, 1e-30)
    let bandSumRel = abs((summary.msInBands + summary.msOutOfBand) - summary.msPsdTotal) / max(summary.msPsdTotal, 1e-30)
    check parsevalRel < 1e-13
    check bandSumRel < 1e-14
    hAll.update(summary.msPsdTotal)
    echo &"  [{label}] G4: Parseval={parsevalRel:.3e} BandSum={bandSumRel:.3e} band0SEL={computeProbeBandSelDb(coupler.acousticProbes[0], 0):.2f} dB"

  # ==========================================================================
  # G5, G6, G7: Wall-Shear Sensitivity (2x rheoMuEff), Lazy Clean-Fluid sootFv/partFv,
  # Discrete Volume Conservation & Full-Inertial-Mass Momentum Conservation
  # ==========================================================================
  block g567:
    var fIso = buildSpallChannel[T](isothermal = true, useRheoMu = false)
    var fRheo = buildSpallChannel[T](isothermal = true, useRheoMu = true)
    # Trap 2: sootFv and partFv start at len 0; Trap 5: staticBoundaryTemp is len 0!
    check fIso.sootFv.len == 0
    check fIso.partFv.len == 0
    check fIso.staticBoundaryTemp.len == 0
    var vWall0 = 0.0
    for v in fIso.sbFoulVol: vWall0 += float64(v)
    var pInit = 0.0
    for i in 0 ..< fIso.pos.len:
      pInit += float64(fIso.particleMass) * float64(fIso.vel[i].x)
    for _ in 0 ..< 15:
      applyWallSootSpallationSubstep(fIso, T(0.01), useSlab = false)
      applyWallSootSpallationSubstep(fRheo, T(0.01), useSlab = false)
    check fIso.sootFv.len == fIso.pos.len
    check fIso.partFv.len == fIso.pos.len
    var vWallIso = 0.0; var vWallRheo = 0.0
    for v in fIso.sbFoulVol: vWallIso += float64(v)
    for v in fRheo.sbFoulVol: vWallRheo += float64(v)
    check vWallRheo < vWallIso
    check vWallIso < 0.85 * vWall0

    let vi = float64(fIso.particleMass) / float64(fIso.cfg.restDensity)
    let rhoC = float64(fIso.cfg.wallSootSpallation.rhoCarbon)
    var vFluid = 0.0
    var pAfter = 0.0
    for i in 0 ..< fIso.pos.len:
      let fvTot = float64(fIso.sootFv[i]) + float64(fIso.partFv[i])
      vFluid += fvTot * vi
      pAfter += (float64(fIso.particleMass) + rhoC * vi * fvTot) * float64(fIso.vel[i].x)
    let volErr = abs((vWallIso + vFluid) - vWall0) / vWall0
    let momErr = abs(pAfter - pInit) / max(abs(pInit), 1e-30)
    check volErr < tolTight
    check momErr < tolTight
    hAll.update(vWallIso); hAll.update(vWallRheo); hAll.update(pAfter)
    echo &"  [{label}] G5/G6/G7: vIso/v0={vWallIso/vWall0:.4f} vRheo/v0={vWallRheo/vWall0:.4f} volErr={volErr:.3e} momErr={momErr:.3e}"

  # ==========================================================================
  # G8: Analytical ODE Exactness (Partheniades, Kern-Seaton, Loo-Bridgwater Thermal Shock)
  # ==========================================================================
  block g8:
    var cfgKs = defaultWallSootSpallation[T](enabled = true)
    cfgKs.mode = wseKernSeaton
    cfgKs.tauCrit0 = T(4.0)
    cfgKs.deltaWeakRef = T(0.0) # constant tauCritEff = 4.0 for exact analytical check
    cfgKs.betaKs = T(0.05)
    let v0 = 2.0e-8; let aP = 4.0e-4; let tauW = 14.0; let dt = 0.25
    let lam = 0.05 * (tauW - 4.0)
    let dvAna = v0 * (1.0 - exp(-lam * dt))
    let rKs = evalWallSootSpallationStep(cfgKs, v0, aP, tauW, 0.0, dt)
    let odeErr = abs(rKs.dvTotal - dvAna) / dvAna
    check odeErr < tolTight

    var cfgTh = defaultWallSootSpallation[T](enabled = true)
    cfgTh.enableThermalShock = true
    cfgTh.tauCrit0 = T(50.0) # high mechanical threshold
    cfgTh.eCakePa = T(5.0e7)
    cfgTh.gCritJm2 = T(0.005)
    let rNoTh = evalWallSootSpallationStep(cfgTh, 1.5e-8, aP, 2.0, 0.0, 0.05)
    let rWithTh = evalWallSootSpallationStep(cfgTh, 1.5e-8, aP, 2.0, 600.0, 0.05)
    check rNoTh.dvTotal == 0.0
    check rWithTh.xiThermal > 1.0
    check rWithTh.dvTotal > 0.0
    hAll.update(rKs.dvTotal); hAll.update(rWithTh.dvTotal)
    echo &"  [{label}] G8: KS odeErr={odeErr:.3e} xiTh={rWithTh.xiThermal:.3f} thShockDv={rWithTh.dvTotal:.3e}"

  # ==========================================================================
  # G9: Coupled Fouled Wall Thermal Conductance & Solid-Column Optical Restoration
  # ==========================================================================
  block g9:
    let aPatch = T(4.0e-4)
    let sf = defaultSootFoulingThermal[T](enabled = true)
    let gClean = evalRobinWallConductance(T(0.02), T(15.0), T(100.0), aPatch, T(2.0))
    let vThick = T(1.5e-8)
    let vThin = T(1.5e-9)
    let rThick = evalCakeThicknessFromSolidVol(vThick, aPatch, sf.porosity) / evalSootDepositConductivity(sf, T(600.0))
    let rThin = evalCakeThicknessFromSolidVol(vThin, aPatch, sf.porosity) / evalSootDepositConductivity(sf, T(600.0))
    let gThick = evalFouledRobinWallConductance(gClean, aPatch, rThick)
    let gThin = evalFouledRobinWallConductance(gClean, aPatch, rThin)
    let gRatio = float64(gThin) / max(float64(gThick), 1e-30)
    check gRatio > 1.5

    # Trap 11: solid-column thickness delta_s = V_solid / A_patch for Beer-Lambert optics
    let dSThick = float64(vThick) / float64(aPatch)
    let dSThin = float64(vThin) / float64(aPatch)
    let oThick = evalSootFouledOptics(0.75, 0.05, 1.0, 2.5e4, dSThick)
    let oThin = evalSootFouledOptics(0.75, 0.05, 1.0, 2.5e4, dSThin)
    let dRefl = oThin.refl - oThick.refl
    check dRefl > 0.25
    hAll.update(gRatio); hAll.update(dRefl)
    echo &"  [{label}] G9: G_eff ratio={gRatio:.2f}x refl={oThick.refl:.4f}->{oThin.refl:.4f} (dRefl=+{dRefl:.4f})"

  # ==========================================================================
  # G10 & G11: (0, 0) Steady-State Allocs & Bitwise Parallel Determinism (S==T1==T4==T8)
  # ==========================================================================
  block g1011:
    var fS = buildSpallChannel[T](isothermal = false, useRheoMu = true)
    var fT1 = buildSpallChannel[T](isothermal = false, useRheoMu = true)
    var fT4 = buildSpallChannel[T](isothermal = false, useRheoMu = true)
    var fT8 = buildSpallChannel[T](isothermal = false, useRheoMu = true)
    var p1 = initForkJoinPool(1)
    var p4 = initForkJoinPool(4)
    var p8 = initForkJoinPool(8)
    defer:
      shutdown(p1); shutdown(p4); shutdown(p8)
    # Warm up 1 step (lazy buffers)
    applyWallSootSpallationSubstep(fS, T(0.01), useSlab = false, nil)
    applyWallSootSpallationSubstep(fT1, T(0.01), useSlab = false, addr p1)
    applyWallSootSpallationSubstep(fT4, T(0.01), useSlab = false, addr p4)
    applyWallSootSpallationSubstep(fT8, T(0.01), useSlab = false, addr p8)

    var sc = initSpectralPsdScratch(512, wkHann)
    var workBuf = newSeq[float64](512)
    var summary: BandSpectralSummary
    var pr = initAcousticProbe3D[T](probePos, 1.0e-5, 512)
    let mem0 = getOccupiedMem()
    var allocStr = "(nimAllocStats disabled)"
    when defined(nimAllocStats):
      let a0 = getAllocStats()
    for _ in 0 ..< 50:
      applyWallSootSpallationSubstep(fS, T(0.005), useSlab = false, nil)
      ddaAcousticPathMultiBand(cache, cloudCfg, srcPos, probePos, mbRes)
      depositMultiBandMonopoleEvent(pr, srcPos, 0.0, mbRes.nBands, mbRes.tauArr, mbRes.ampTrans, mbRes.zProbe, weights, 0.01, 0.1, 10.0)
      computeProbeWelchPsd(pr, 0, 512, workBuf, bank, sc, summary)
      resetAcousticProbe(pr)
    let mem1 = getOccupiedMem()
    when defined(nimAllocStats):
      let a1 = getAllocStats()
      allocStr = $(a1 - a0)
      check allocStr == "(allocCount: 0, deallocCount: 0)"
    check mem1 == mem0

    for _ in 0 ..< 50:
      applyWallSootSpallationSubstep(fT1, T(0.005), useSlab = false, addr p1)
      applyWallSootSpallationSubstep(fT4, T(0.005), useSlab = false, addr p4)
      applyWallSootSpallationSubstep(fT8, T(0.005), useSlab = false, addr p8)
    let hS = fluidStateHash(fS)
    let h1 = fluidStateHash(fT1)
    let h4 = fluidStateHash(fT4)
    let h8 = fluidStateHash(fT8)
    check hS == h1
    check hS == h4
    check hS == h8
    hAll.update(float64(hS and 0xFFFF_FFFF'u64))
    hAll.update(float64(hS shr 32))
    echo &"  [{label}] G10/G11: {allocStr} memDelta={mem1 - mem0} B S==T1==T4==T8=0x{hS:016x}"

  hAll.finish()

suite "Build Slice 36: Broadband Acoustics, ISO 18405 Welch PSD & Wall-Cake Spallation":
  test "All 11 numerical invariant gates pass for float64":
    let h64 = runSlice36Gates[float64]("f64")
    echo &"  [f64] COMBINED_HASH=0x{h64:016x}"
    check h64 != 0'u64

  test "All 11 numerical invariant gates pass for float32":
    let h32 = runSlice36Gates[float32]("f32")
    echo &"  [f32] COMBINED_HASH=0x{h32:016x}"
    check h32 != 0'u64
