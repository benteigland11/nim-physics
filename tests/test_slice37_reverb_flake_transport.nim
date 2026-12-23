## Build Slice 37 — Reverberant Enclosure Acoustics (Allen-Berkley ISM, Borish Patches,
## Eyring-Norris RT60, Impulse-Invariant DiffuseReverbTank, ISO 3382-1 Schroeder EDC)
## & Spalled Flake Transport, Slip Settling & Secondary Wall Re-Deposition.
## Covers all 8 frozen invariant gates (REV-1..5, FLAKE-1..2, DET-1) plus steady-state
## (0, 0) allocations across float64 & float32, S == T1 == T4 == T8, and ARC/ORC.

import std/[unittest, math, strformat]
import nim_physics/math/[vec3, quat, transform]
import nim_physics/determinism
import nim_physics/parallel/pool
import nim_physics/fluid/[rheology, view_factors, acoustic_probes, reverb_enclosure, pbf_solver, multiphysics_world]

proc buildFlakeCoupledColumn[T: SomeFloat](nBins: int; enableSpall: bool): PbfFluidSystem[T] =
  var cfg = defaultPbfConfig[T]()
  cfg.restDensity = T(998.0)
  cfg.particleSpacing = T(0.02)
  cfg.supportScale = T(2.1)
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.rheology = defaultRheology[T]()
  cfg.rheology.kind = rkNone
  cfg.rheology.viscosity = T(1.0e-3)

  if enableSpall:
    cfg.wallSootSpallation = defaultWallSootSpallation[T](enabled = true)
    cfg.wallSootSpallation.mode = wseCombinedSpallation
    cfg.wallSootSpallation.tauCrit0 = T(0.5)
    cfg.wallSootSpallation.erodibilityM = T(2.0e-4)
    cfg.wallSootSpallation.kSpall = T(2.0)
    cfg.wallSootSpallation.gammaSpall = T(1.2)
    cfg.wallSootSpallation.fineToPartFrac = T(0.2)
    cfg.wallSootSpallation.flakeToPartFrac = T(0.8)
    cfg.wallSootSpallation.applyDragImpulse = false

  var fl = defaultFlakeTransport[T](enabled = true)
  fl.dragModel = fdmHaiderLevenspiel
  fl.nBins = nBins
  fl.alphaPack = T(0.60)
  fl.enableRedeposition = true
  fl.tauStickCrit = T(10.0)
  fl.kTurbDep = T(1.0)
  fl.stickProbMax = T(1.0)
  fl.bins[0] = FlakeSizeBin[T](diameter: T(50e-6),  density: T(1800.0), sphericity: T(0.50), spallFrac: T(0.30))
  fl.bins[1] = FlakeSizeBin[T](diameter: T(150e-6), density: T(1800.0), sphericity: T(0.45), spallFrac: T(0.40))
  fl.bins[2] = FlakeSizeBin[T](diameter: T(350e-6), density: T(1800.0), sphericity: T(0.40), spallFrac: T(0.30))
  cfg.flakeTransport = fl

  var f = initPbfFluid[T](cfg)
  let dx = cfg.particleSpacing
  let psi = T(float64(cfg.restDensity) * pow(float64(dx), 3.0))

  # Floor static boundary particles at y = 0
  for ix in 0 ..< 4:
    for iz in 0 ..< 4:
      f.staticBoundaryPos.add(vec3(T(ix) * dx, T(0), T(iz) * dx))
      f.staticBoundaryNormal.add(vec3(T(0), T(1), T(0)))
      f.staticBoundaryPsi.add(psi)
  f.sbFoulVol = newSeq[T](f.staticBoundaryPos.len)
  if enableSpall:
    for b in 0 ..< f.sbFoulVol.len:
      f.sbFoulVol[b] = T(2.0e-9)

  # 4 x 8 x 4 fluid column above floor
  for iy in 1 .. 8:
    for ix in 0 ..< 4:
      for iz in 0 ..< 4:
        let vx = if enableSpall and iy == 1: T(4.0) else: T(0.0)
        f.addFluidParticle(vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx), vec3(vx, T(0), T(0)))

  let nf = f.pos.len
  f.partFv = newSeq[T](nf)
  for i in 0 ..< nf:
    if float64(f.pos[i].y) >= 4.5 * float64(dx):
      f.partFv[i] = T(0.015)

  # Build CSR fluid-fluid & fluid-wall neighbor lists directly for deterministic operator verification
  let h2 = f.kernel.h2
  f.scratch.ffOff.setLen(nf + 1)
  f.scratch.ffIdx.setLen(0)
  for i in 0 ..< nf:
    f.scratch.ffOff[i] = int32(f.scratch.ffIdx.len)
    for j in 0 ..< nf:
      if i == j: continue
      if lengthSq(f.pos[j] - f.pos[i]) < h2:
        f.scratch.ffIdx.add(int32(j))
  f.scratch.ffOff[nf] = int32(f.scratch.ffIdx.len)

  f.scratch.sbOff.setLen(nf + 1)
  f.scratch.sbIdx.setLen(0)
  let ns = f.staticBoundaryPos.len
  for i in 0 ..< nf:
    f.scratch.sbOff[i] = int32(f.scratch.sbIdx.len)
    for b in 0 ..< ns:
      if lengthSq(f.staticBoundaryPos[b] - f.pos[i]) < h2:
        f.scratch.sbIdx.add(int32(b))
  f.scratch.sbOff[nf] = int32(f.scratch.sbIdx.len)
  f

proc runSlice37Gates[T: SomeFloat](label: string): uint64 =
  const isF32 = T is float32
  var hAll = initStateHasher()

  # ==========================================================================
  # REV-1: Paris (1928) absorption limits & matched peak + wall reflection
  # ==========================================================================
  let aRigid = evalParisStatAbsorption(1e12, 1.5e6)
  let aFree = evalParisStatAbsorption(1e-12, 1.5e6)
  let aMatch = evalParisStatAbsorption(1.5e6, 1.5e6)
  let aMatchExact = 8.0 * (1.5 - 2.0 * ln(2.0))
  check aRigid < 2e-5
  check aFree < 1e-15
  check abs(aMatch - aMatchExact) < 1e-14
  let rFree = evalWallPressureRefl(makeImpedanceWallMat[T](T(413.0), T(0.0)), 0, 0.8, 1.5e6)
  check rFree.rSpec < -0.99
  hAll.update(aMatch)

  # ==========================================================================
  # REV-2: Signed-phase Lloyd's Mirror comb depth + live Welch PSD Parseval
  # ==========================================================================
  let fs = 400_000.0
  let dtBin = 1.0 / fs
  let nSamp = 2048
  var pr = initAcousticProbe3D[T](vec3(T(3.0), T(1.0), T(0.0)), dtBin, nSamp)
  let src = vec3(T(0.0), T(1.0), T(0.0))
  let srcImg = vec3(T(0.0), T(-1.0), T(0.0))
  let rDir = float64(length(vec3(T(3.0), T(1.0), T(0.0)) - src))
  let rRef = float64(length(vec3(T(3.0), T(1.0), T(0.0)) - srcImg))
  let cWater = 1500.0; let zWater = 1.5e6
  depositReflectedMultiBandEvent(pr, rDir, 0.0, 1, [rDir / cWater], [1.0], [zWater], [1.0], 1.0, 10.0, 100.0)
  depositReflectedMultiBandEvent(pr, rRef, 0.0, 1, [rRef / cWater], [-1.0], [zWater], [1.0], 1.0, 10.0, 100.0)
  var wav = newSeq[float64](nSamp)
  extractProbeWaveform(pr, 0, nSamp, wav)
  let bank = initAcousticBandBank[T](abkDecidecade, 0, 16, 1000.0)
  var psdSc = initSpectralPsdScratch(nSamp, wkRect)
  var psdSum: BandSpectralSummary
  computeWelchPsd(wav, dtBin, 1e-6, bank, psdSc, psdSum, nSamp)
  let parsevalRelErr = abs(psdSum.msPsdTotal - psdSum.msTimeWeighted) / max(psdSum.msTimeWeighted, 1e-60)
  check parsevalRelErr < 1e-12
  let dTau = (rRef - rDir) / cWater
  let fPeak = 0.5 / dTau
  let fNotch = 1.0 / dTau
  func evalDftMagSq(x: openArray[float64]; fHz, dt: float64): float64 =
    var re = 0.0; var im = 0.0
    for k in 0 ..< x.len:
      let ang = 2.0 * PI * fHz * float64(k) * dt
      re += x[k] * cos(ang)
      im -= x[k] * sin(ang)
    re * re + im * im
  let pPeak = evalDftMagSq(wav, fPeak, dtBin)
  let pNotch = evalDftMagSq(wav, fNotch, dtBin)
  let combDepthDb = 10.0 * log10(max(pPeak, 1e-60) / max(pNotch, 1e-60))
  let analyticalCombDb = 20.0 * log10((1.0 / rDir + 1.0 / rRef) / (1.0 / rDir - 1.0 / rRef))
  check abs(combDepthDb - analyticalCombDb) < 0.15
  hAll.update(combDepthDb)

  # ==========================================================================
  # REV-3: Folded interior multi-segment bubble-cloud DDA (Trap 4)
  # ==========================================================================
  let bMin = vec3(T(0.0), T(0.0), T(0.0))
  let bMax = vec3(T(2.0), T(2.0), T(2.0))
  var cloudCfg = defaultBubbleCloudWater[T](enabled = true)
  var grid = initAcousticVoxelGrid[T](8, 8, 8, bMin, bMax)
  # Place dense resonant bubble cloud in interior [0.5, 1.5]^3
  for iz in 2 ..< 6:
    for iy in 2 ..< 6:
      for ix in 2 ..< 6:
        let cid = (iz * 8 + iy) * 8 + ix
        grid.alphaV[cid] = T(0.005)
        grid.r0Mean[cid] = T(2.0e-4)
  var cache: AcousticBandVoxelCache[T]
  ensureAcousticBandVoxelCache(cache, 8, 8, 8, bank.nBands, bMin, bMax)
  precomputeAcousticBandCache(cache, grid.alphaV, grid.r0Mean, bank, cloudCfg)
  var mAtten: array[MaxReverbBands, float64]
  computeMeanCloudBandAttenuation(cache, mAtten)
  check mAtten[12] > 0.5 # Band 12 ~ 15.85 kHz near Minnaert resonance

  let sPos = vec3(T(0.3), T(0.4), T(1.0))
  let rPos = vec3(T(1.7), T(1.6), T(1.0))
  var foldedPts: array[MaxFoldedWaypoints, Vec3[T]]
  let nPts = buildShoeboxFoldedPath(sPos, rPos, bMin, bMax, 1, 1, 0, foldedPts)
  check nPts == 4
  var segLen = 0.0
  for k in 0 ..< (nPts - 1):
    segLen += float64(length(foldedPts[k + 1] - foldedPts[k]))
  let sImg = vec3(
    T(mirrorCoord1D(float64(sPos.x), 0.0, 2.0, 1)),
    T(mirrorCoord1D(float64(sPos.y), 0.0, 2.0, 1)),
    sPos.z,
  )
  check abs(segLen - float64(length(rPos - sImg))) < (if isF32: 1e-4 else: 1e-12)
  var msRes: MultiBandPathResult
  ddaAcousticPathMultiSegment(cache, cloudCfg, foldedPts, nPts, msRes)
  check msRes.optDepth[12] > 1.0
  check msRes.ampTrans[12] < exp(-1.0)
  hAll.update(msRes.optDepth[12])

  # ==========================================================================
  # REV-4: Borish planar baffle occlusion hit / miss + live coupler blocking
  # ==========================================================================
  let baffle = AcousticWallPatch[T](
    center: reverbVec3(T(1.0), T(1.0), T(1.0)),
    normal: reverbVec3(T(1.0), T(0.0), T(0.0)),
    tangentU: reverbVec3(T(0.0), T(1.0), T(0.0)),
    tangentV: reverbVec3(T(0.0), T(0.0), T(1.0)),
    halfU: T(0.4),
    halfV: T(0.4),
    mat: makeUniformWallMat[T](T(0.1), T(0.0)),
    occluderOnly: true,
  )
  var tH = 0.0
  var pH = zeroVec3[T]()
  let hitBaf = rayIntersectsQuadPatch(vec3(T(0.3), T(1.0), T(1.0)), vec3(T(1.7), T(1.0), T(1.0)), baffle, tH, pH)
  let missBaf = rayIntersectsQuadPatch(vec3(T(0.3), T(1.8), T(1.0)), vec3(T(1.7), T(1.8), T(1.0)), baffle, tH, pH)
  check hitBaf and (not missBaf)

  # ==========================================================================
  # REV-5: Eyring-Norris RT60 vs Schroeder T20 + DiffuseReverbTank conservation
  # ==========================================================================
  let box = makeUniformShoebox[T](vec3(T(0), T(0), T(0)), vec3(T(4), T(3), T(2.5)), makeUniformWallMat[T](T(0.20), T(0.30)))
  let met = computeShoeboxReverbMetrics(box, 1, [343.0], [413.0], [0.0])
  let dtT = 0.001
  var tank = initDiffuseReverbTank(1, [met.gammaDecay[0]], dtT)
  injectDiffuseEnergy(tank, 0, 100.0)
  var ir = newSeq[float64](3000)
  for k in 0 ..< 3000:
    ir[k] = stepDiffuseTankBin(tank, 0)
  let tankErr = abs((tank.totalDrained[0] + tank.energy[0]) - tank.totalInjected[0]) / tank.totalInjected[0]
  check tankErr < 1e-14
  let sch = computeSchroederMetrics(ir, dtT, 0)
  check sch.valid
  check abs(sch.t20 - met.rt60Eyring[0]) / met.rt60Eyring[0] < 0.02
  check sch.r2T20 > 0.99999
  hAll.update(met.rt60Eyring[0])
  hAll.update(sch.t20)

  # Live MultiPhysicsCoupler reverberant enclosure test (single-carrier Trap 5 + 0 B steady-state allocs)
  var fCavCfg = defaultPbfConfig[T]()
  fCavCfg.cavitation = defaultCavitationWater[T]()
  fCavCfg.cavitation.enabled = true
  var fCav = initPbfFluid[T](fCavCfg)
  fCav.addFluidParticle(vec3(T(0.5), T(1.0), T(1.0)), zeroVec3[T]())
  fCav.cavAcImpulseSigned = @[T(0.05)]
  fCav.cavEAcoustic = @[T(1.0)]
  fCav.cavSPeak = @[T(500.0)]
  fCav.cavTPeakRel = @[T(0.0)]

  var coupler: MultiPhysicsCoupler[T]
  coupler.simTime = 0.0
  coupler.acousticProbes.add(initAcousticProbe3D[T](vec3(T(1.5), T(1.0), T(1.0)), 1e-4, 1024))
  var enc = defaultAcousticEnclosure[T](enabled = true)
  enc.shoebox = makeUniformShoebox[T](bMin, bMax, makeUniformWallMat[T](T(0.15), T(0.25)))
  enc.maxIsmOrder = 2
  enc.enableDiffuseTail = true
  enc.useCloudForIsm = false
  coupler.configureAcousticEnclosure(enc)
  depositCavitationAcousticProbes(coupler, fCav)
  check coupler.acousticProbes[0].totalDeposited == int64(imageSourceCount(2))
  check coupler.probeReverbTanks.len == 1
  check coupler.probeReverbTanks[0].totalInjected[0] > 0.0
  # Steady-state allocation check on reverberant coupler deposition + drain
  let memRevBefore = getOccupiedMem()
  for step in 1 .. 5:
    coupler.simTime = float64(step) * 1e-4
    depositCavitationAcousticProbes(coupler, fCav)
  let memRevAfter = getOccupiedMem()
  let dMemRev = memRevAfter - memRevBefore
  check dMemRev == 0

  # Verify baffle blocks direct path in live coupler
  var couplerBaf: MultiPhysicsCoupler[T]
  couplerBaf.simTime = 0.0
  couplerBaf.acousticProbes.add(initAcousticProbe3D[T](vec3(T(1.5), T(1.0), T(1.0)), 1e-4, 1024))
  var encBaf = defaultAcousticEnclosure[T](enabled = true)
  encBaf.shoebox = makeUniformShoebox[T](bMin, bMax, makeUniformWallMat[T](T(0.15), T(0.25)))
  encBaf.maxIsmOrder = 0
  encBaf.enableDiffuseTail = false
  encBaf.baffles.add(baffle)
  couplerBaf.configureAcousticEnclosure(encBaf)
  depositCavitationAcousticProbes(couplerBaf, fCav)
  check couplerBaf.acousticProbes[0].totalDeposited == 0'i64

  # ==========================================================================
  # FLAKE-1: Non-spherical Haider-Levenspiel drag & Wallis-Kynch peak alpha*
  # ==========================================================================
  let vSph = evalFlakeTerminalSpeed(fdmHaiderLevenspiel, 200e-6, 1800.0, 1.0, 998.0, 1e-3, 9.81)
  let vFlk = evalFlakeTerminalSpeed(fdmHaiderLevenspiel, 200e-6, 1800.0, 0.45, 998.0, 1e-3, 9.81)
  check vFlk.vTerm > 0.0 and vFlk.vTerm < vSph.vTerm
  let nRz = evalRichardsonZakiExp(vFlk.reP)
  let aStar = 0.60 / (nRz + 2.0)
  let jPeak = aStar * evalFlakeDriftVelScalar(vFlk.vTerm, 1800.0, 998.0, aStar, 0.60, nRz)
  let jLeft = (0.7 * aStar) * evalFlakeDriftVelScalar(vFlk.vTerm, 1800.0, 998.0, 0.7 * aStar, 0.60, nRz)
  let jRight = (1.3 * aStar) * evalFlakeDriftVelScalar(vFlk.vTerm, 1800.0, 998.0, 1.3 * aStar, 0.60, nRz)
  check jPeak > jLeft and jPeak > jRight
  hAll.update(vFlk.vTerm)

  # ==========================================================================
  # FLAKE-2 & DET-1: Coupled Spallation -> 3-bin Settling -> Wall Re-Deposition
  #                  + S == T1 == T4 == T8 + 0 B steady-state allocs
  # ==========================================================================
  proc runCoupledFlake(nThreads: int): tuple[hash: uint64, relErr: float64, foulSum: float64, coarseBias: float64, minAlpha: float64, dMem: int] =
    var f = buildFlakeCoupledColumn[T](nBins = 3, enableSpall = true)
    var pool: ForkJoinPool
    var pPtr: ptr ForkJoinPool = nil
    if nThreads > 0:
      pool = initForkJoinPool(nThreads)
      pPtr = addr pool
    let vi = float64(f.particleMass) / float64(f.cfg.restDensity)
    var initSolidVol = 0.0
    for i in 0 ..< f.pos.len:
      initSolidVol += vi * float64(f.partFv[i])
    for b in 0 ..< f.sbFoulVol.len:
      initSolidVol += float64(f.sbFoulVol[b])

    # Warm-up 1 step to lazily allocate partFvBins & scratch
    applyWallSootSpallationSubstep(f, T(0.01), false, pPtr)
    applyFlakeTransportSubstep(f, T(0.01), f.cfg.gravity, false, true, pPtr)

    let memB = getOccupiedMem()
    for _ in 0 ..< 19:
      applyWallSootSpallationSubstep(f, T(0.01), false, pPtr)
      applyFlakeTransportSubstep(f, T(0.01), f.cfg.gravity, false, true, pPtr)
    let memA = getOccupiedMem()

    if nThreads > 0:
      pool.shutdown()

    var endFluidVol = 0.0; var endWallVol = 0.0; var minA = 1e30
    var yFine = 0.0; var wFine = 0.0; var yCoarse = 0.0; var wCoarse = 0.0
    for i in 0 ..< f.pos.len:
      endFluidVol += vi * (float64(f.partFv[i]) + (if f.sootFv.len == f.pos.len: float64(f.sootFv[i]) else: 0.0))
      minA = min(minA, float64(f.partFv[i]))
      yFine += float64(f.pos[i].y) * float64(f.partFvBins[i][0])
      wFine += float64(f.partFvBins[i][0])
      yCoarse += float64(f.pos[i].y) * float64(f.partFvBins[i][2])
      wCoarse += float64(f.partFvBins[i][2])
    for b in 0 ..< f.sbFoulVol.len:
      endWallVol += float64(f.sbFoulVol[b])
    let relErr = abs((endFluidVol + endWallVol) - initSolidVol) / initSolidVol
    let coarseBias = (yFine / max(wFine, 1e-30)) - (yCoarse / max(wCoarse, 1e-30))
    (fluidStateHash(f), relErr, endWallVol, coarseBias, minA, memA - memB)

  let rS = runCoupledFlake(0)
  let rT1 = runCoupledFlake(1)
  let rT4 = runCoupledFlake(4)
  let rT8 = runCoupledFlake(8)
  check rS.hash == rT1.hash
  check rS.hash == rT4.hash
  check rS.hash == rT8.hash
  let tolCons = if isF32: 2e-6 else: 1e-14
  check rS.relErr < tolCons
  check rS.minAlpha >= 0.0
  check rS.foulSum > 0.0
  check rS.coarseBias > 0.0
  check rS.dMem == 0

  # Trap 7 & Trap 10: 1-bin mode keeps partFvBins.len == 0 and works with hasFreshSpallTau = false
  var f1Bin = buildFlakeCoupledColumn[T](nBins = 1, enableSpall = false)
  applyFlakeTransportSubstep(f1Bin, T(0.01), f1Bin.cfg.gravity, false, false, nil)
  check f1Bin.partFvBins.len == 0
  check f1Bin.sbFoulVol.len == f1Bin.staticBoundaryPos.len

  hAll.updateUint64(rS.hash)
  let suiteHash = hAll.finish()
  echo &"[{label}] REV-2 Lloyd={combDepthDb:.2f}dB (exact {analyticalCombDb:.2f}dB, Parseval={parsevalRelErr:.2e}) | REV-3 opt12={msRes.optDepth[12]:.3f} | REV-5 RT60={met.rt60Eyring[0]:.4f}s T20={sch.t20:.4f}s R2={sch.r2T20:.6f} tankErr={tankErr:.2e} | FLAKE-1 vFlk={vFlk.vTerm*1e3:.3f}mm/s | FLAKE-2 consErr={rS.relErr:.2e} foul={rS.foulSum:.3e} bias={rS.coarseBias*1e3:.3f}mm | allocs=(rev:{dMemRev}B, flk:{rS.dMem}B) | DET-1 S==T1==T4==T8=0x{rS.hash:016x} | suite=0x{suiteHash:016x}"
  suiteHash

suite "Build Slice 37: Reverberant Enclosure Acoustics & Spalled Flake Transport":
  test "float64 all 8 gates (REV-1..5, FLAKE-1..2, DET-1, 0B allocs)":
    let h64 = runSlice37Gates[float64]("f64")
    check h64 != 0'u64

  test "float32 all 8 gates (REV-1..5, FLAKE-1..2, DET-1, 0B allocs)":
    let h32 = runSlice37Gates[float32]("f32")
    check h32 != 0'u64
