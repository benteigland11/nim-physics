## Build Slice 32 Test Suite (Cycle 127)
## Verifies all 8 frozen gates in both float64 and float32 against live src/nim_physics:
##   SOOT-1, SOOT-2, PART-1, COMB-1, ROUGH-1, ROUGH-2, ROUGH-3, REG-1 / ALLOC-1 / DET-1

import std/[math, strformat, unittest]
import ../src/nim_physics

func testU01(state: var uint64): float64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  let r = z xor (z shr 31)
  (float64(r shr 11) + 0.5) * (1.0 / 9007199254740992.0)

proc buildCubePatches[T: SomeFloat](rhoSide, alphaSide: T; ndf: MicrofacetNdfKind = mnkGgx): array[6, RadiativePatch[T]] =
  let half = T(0.5)
  result[0] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(0)), vec3(T(0), T(0), T(0))))
  result[1] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI)), vec3(T(0), T(0), T(1))))
  result[2] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(PI / 2.0)), vec3(T(-0.5), T(0), T(0.5))))
  result[3] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(-PI / 2.0)), vec3(T(0.5), T(0), T(0.5))))
  result[4] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(-PI / 2.0)), vec3(T(0), T(-0.5), T(0.5))))
  result[5] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI / 2.0)), vec3(T(0), T(0.5), T(0.5))))
  for p in 2 ..< 6:
    result[p].specularReflectivity = rhoSide
    result[p].specularRoughness = alphaSide
    result[p].microfacetNdf = ndf

proc runSlice32Gates[T: SomeFloat](label: string; numThreads: int; runMcRecip: bool): uint64 =
  var h = initStateHasher()
  var pool: ForkJoinPool
  var poolPtr: ptr ForkJoinPool = nil
  if numThreads > 0:
    pool = initForkJoinPool(numThreads)
    poolPtr = addr pool
  defer:
    if poolPtr != nil: pool.shutdown()

  # --- Gate SOOT-1: Pentagamma / Felske-Tien / 2-band Gauss-Planck ---
  let pg1 = evalPentagamma(1.0)
  doAssert abs(pg1 - PI * PI * PI * PI / 15.0) < 1e-13, fmt"SOOT-1 pg1={pg1}"
  let slope0 = (evalSootTotalEmissivityExact(1e-6) - evalSootTotalEmissivityExact(0.0)) / 1e-6
  doAssert abs(slope0 - SootPlanckFactor) < 1e-4, fmt"SOOT-1 slope0={slope0}"
  let c0Ref = evalSootC0[T](T(1.75), T(0.58))
  doAssert abs(float64(c0Ref) - 4.3389) < 0.05, fmt"SOOT-1 c0={float64(c0Ref)}"
  let mSoot2 = initWsggSootGaussPlanck2[T](T(4.3389), T(1500.0))
  var maxErrFT = 0.0
  var maxErrGP2 = 0.0
  var maxRelGP2 = 0.0
  for k in 0 .. 200:
    let xi = pow(10.0, -3.0 + 4.30103 * float64(k) / 200.0)
    let eEx = evalSootTotalEmissivityExact(xi)
    let eFT = 1.0 - exp(-SootFelskeTienFactor * xi)
    let fvL = xi * PlanckC2 / (4.3389 * 1500.0)
    let eGP2 = evalWsggTotalEmissivity(mSoot2, 1500.0, fvL)
    maxErrFT = max(maxErrFT, abs(eFT - eEx))
    maxErrGP2 = max(maxErrGP2, abs(eGP2 - eEx))
    if eEx > 1e-9: maxRelGP2 = max(maxRelGP2, abs(eGP2 - eEx) / eEx)
  doAssert maxErrFT <= 0.065, fmt"SOOT-1 maxErrFT={maxErrFT}"
  doAssert maxErrGP2 <= 0.022 and maxRelGP2 <= 0.023, fmt"SOOT-1 GP2 abs={maxErrGP2} rel={maxRelGP2}"
  h.update(maxErrFT); h.update(maxErrGP2)

  # --- Gate SOOT-2: Band-0-inclusive gas + soot superposition + pure-soot DDA cell ---
  let mGas = initWsggPreset[T](wpkSmithRatio2, pWc = T(0.2))
  let tGas = 1500.0
  let pWcL = 0.2 * 1.5
  let kContL = 0.45 * 1.5
  let epsGas = evalWsggTotalEmissivity(mGas, tGas, pWcL)
  let epsCont = 1.0 - exp(-kContL)
  let epsMix = evalWsggSuperposedEmissivity(mGas, tGas, pWcL, kContL)
  let epsTheory = epsGas + epsCont - epsGas * epsCont
  let supErr = abs(epsMix - epsTheory)
  doAssert supErr < 1e-13, fmt"SOOT-2 supErr={supErr}"
  h.update(epsMix)

  # Trap 1 live check: pure-soot voxel cell (pWc == 0, sigTr == 0, kCont > 0) must absorb in band 0
  var vgSoot = initVoxelMediaGrid[T](2, 2, 2, 1, vec3(T(-0.5), T(-0.5), T(0.0)), vec3(T(0.5), T(0.5), T(1.0)))
  vgSoot.kappaCont.setLen(8)
  for c in 0 ..< 8: vgSoot.kappaCont[c] = T(0.75)
  var kBandsArr: array[MaxWsggBands, float64]
  for b in 0 .. mGas.nAbsBands: kBandsArr[b] = float64(mGas.kBand[b])
  var bTr: array[MaxWsggBands, float64]
  var bZAbs: array[MaxWsggBands, array[MaxParticipatingZones, float64]]
  var bScat: array[MaxWsggBands, float64]
  for b in 0 .. mGas.nAbsBands: bTr[b] = 1.0
  ddaAccumulateRayMultiBandScatter(
    vgSoot, vec3(T(0), T(0), T(0.01)), vec3(T(0), T(0), T(1)), T(0.98),
    kBandsArr, mGas.nAbsBands, bTr, bZAbs, bScat
  )
  let expectedB0Abs = 1.0 - exp(-0.75 * 0.98)
  let ddaTol = when T is float32: 1e-5 else: 1e-11
  doAssert abs(bZAbs[0][0] - expectedB0Abs) < ddaTol, fmt"SOOT-2 Trap1 pure-soot DDA band0={bZAbs[0][0]} exp={expectedB0Abs}"
  h.update(bZAbs[0][0])

  # --- Gate PART-1: C^inf Rayleigh -> Mie -> Geometric crossover ---
  var so = defaultSootOptical[T]()
  so.enabled = true
  so.c0 = evalSootC0[T](T(1.75), T(0.58))
  so.grayFactor = T(SootPlanckFactor)
  let kSootRay = float64(evalSootGrayKappa(so, T(1e-5), T(1500.0)))
  var pc = defaultParticleCloudOptical[T]()
  pc.enabled = true
  pc.diamM = T(10.0e-9)
  let optRay = evalParticleCloudOptics(pc, T(1e-5), T(1500.0))
  let rayRelErr = abs(float64(optRay.kappaA) - kSootRay) / kSootRay
  doAssert rayRelErr < 0.01, fmt"PART-1 Rayleigh err={rayRelErr}"
  pc.diamM = T(200.0e-6)
  let optGeo = evalParticleCloudOptics(pc, T(1e-5), T(1500.0))
  let qExtGeo = float64(optGeo.qAbs) + float64(optGeo.qSca)
  doAssert abs(qExtGeo - 2.0) < 1e-4, fmt"PART-1 Geo Q_ext={qExtGeo}"
  doAssert float64(optGeo.sigmaTr) > 0.0 and float64(optGeo.g) > 0.8 and float64(optGeo.g) < 1.0
  h.update(rayRelErr); h.update(qExtGeo)

  # --- Gate COMB-1: Live PbfFluidSystem + MultiPhysicsCoupler dual-commit First-Law + Morton + Rasterizer ---
  var cfg = defaultPbfConfig[T](T(0.1))
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 1
  cfg.iterations = 2
  cfg.thermal = defaultThermalPhase[T]()
  cfg.thermal.enabled = true
  cfg.thermal.specificHeat = T(1200.0)
  cfg.thermal.conductivity = T(0.5)
  cfg.thermal.tRef = T(1400.0)
  cfg.sootOptical = so
  cfg.sootOptical.diffusivity = T(1e-4)
  cfg.particleCloud = pc
  var f = initPbfFluid[T](cfg)
  f.addFluidBox(vec3(T(-0.15), T(-0.15), T(0.2)), 3, 3, 3)
  let nf = f.pos.len
  f.ensureThermalScratch(nf)
  for i in 0 ..< nf:
    f.temp[i] = T(1400.0)
    f.enthalpy[i] = enthalpyFromTemp(cfg.thermal, T(1400.0))
    f.setParticleSootState(i, T(1e-6), T(0.05), T(0.23))
    f.setParticleCloudFv(i, T(5e-6))
    f.scratch.rho[i] = cfg.restDensity
    f.scratch.predX[i] = f.pos[i].x
    f.scratch.predY[i] = f.pos[i].y
    f.scratch.predZ[i] = f.pos[i].z
  # Build fluid neighbor slab once so soot diffusion PCG runs over live neighbors
  f.fluidGrid.rebuildFluidGridSoa(f.scratch.predX, f.scratch.predY, f.scratch.predZ)
  if poolPtr != nil:
    queryFluidNeighborsSlabParallel(f.fluidGrid, f.scratch.predX, f.scratch.predY, f.scratch.predZ, f.kernel.h, true, f.scratch.ffSlab, poolPtr[])
  else:
    queryFluidNeighborsSlab(f.fluidGrid, f.scratch.predX, f.scratch.predY, f.scratch.predZ, f.kernel.h, true, f.scratch.ffSlab)

  var mcCfg = defaultMultiPhysicsConfig[T]()
  mcCfg.enableSolidThermalCoupling = false
  var mc = initMultiPhysicsCoupler[T](mcCfg)
  let dtComb = T(0.005)
  var e0 = 0.0
  for i in 0 ..< nf: e0 += float64(f.particleMass) * float64(f.enthalpy[i])
  var totComb = 0.0
  for _ in 0 ..< 5:
    discard applySootKineticsAndDiffusionSubstep(f, dtComb, true, poolPtr)
    for i in 0 ..< nf:
      doAssert f.sootFv[i] >= T(0) and f.sootFv[i] <= so.fvMax
      totComb += float64(f.combHeatJ[i])
    discard applyCoupledThermalImplicitPcg(mc, f, dtComb, 0, true, poolPtr)
  var e1 = 0.0
  for i in 0 ..< nf: e1 += float64(f.particleMass) * float64(f.enthalpy[i])
  doAssert totComb > 0.0, "COMB-1 must release positive exothermic combustion heat"
  let combFirstLaw = abs((e1 - e0) - totComb) / max(1.0, totComb + abs(e0))
  let flTol = when T is float32: 1e-4 else: 1e-12
  doAssert combFirstLaw < flTol, fmt"COMB-1 coupled First-Law err={combFirstLaw}"
  h.update(totComb); h.update(e1)

  # Trap 6 check: Morton sort preserves soot/cloud/fuel/ox/comb sums identically
  var sumSootBefore = 0.0; var sumPartBefore = 0.0
  for i in 0 ..< nf:
    sumSootBefore += float64(f.sootFv[i])
    sumPartBefore += float64(f.partFv[i])
  f.sortParticlesMorton()
  var sumSootAfter = 0.0; var sumPartAfter = 0.0
  for i in 0 ..< nf:
    sumSootAfter += float64(f.sootFv[i])
    sumPartAfter += float64(f.partFv[i])
  doAssert abs(sumSootBefore - sumSootAfter) <= 1e-12 * max(1.0, sumSootBefore), "Trap 6 Morton soot conservation"
  doAssert abs(sumPartBefore - sumPartAfter) <= 1e-12 * max(1.0, sumPartBefore), "Trap 6 Morton cloud conservation"

  # Trap 2 check: evalWsggFluxLimitedP1Edge with kContI/kContJ > 0 activates band 0 conductance
  var nonMono = 0
  let p1NoCont = evalWsggFluxLimitedP1Edge(mGas, 0.0, 0.0, 0.0, 0.0, 1500.0, 1000.0, 1e-3, 1e-3, 1e-4, true, nonMono, 0.0, 0.0)
  let p1WithCont = evalWsggFluxLimitedP1Edge(mGas, 0.0, 0.0, 0.0, 0.0, 1500.0, 1000.0, 1e-3, 1e-3, 1e-4, true, nonMono, 0.5, 0.5)
  doAssert p1NoCont.flux == 0.0 and p1WithCont.flux > 0.0 and p1WithCont.gEff > 0.0, "Trap 2 kCont P1 band-0 activation"

  # --- Gate ROUGH-1: Direct Helmholtz reciprocity for GGX & Beckmann ---
  # Verify erfinvApprox accuracy & non-negative smithLambdaBeckmann
  for x in [-0.99, -0.5, 0.0, 0.5, 0.99]:
    let y = erfinvApprox(x)
    doAssert abs(erf(y) - x) < 1e-14, fmt"erfinvApprox err at {x}"
  for mu in [0.05, 0.2, 0.5, 0.9, 0.999]:
    doAssert smithLambdaBeckmann(mu, 0.5) >= 0.0, "smithLambdaBeckmann non-negative"
    doAssert smithLambdaGgx(mu, 0.5) >= 0.0, "smithLambdaGgx non-negative"

  var ggxRecErr = 0.0
  var bkmRecErr = 0.0
  if runMcRecip:
    for ndf in [mnkGgx, mnkBeckmann]:
      var rng = 0x123456789abcdef0'u64 xor uint64(ord(ndf) + 1)
      let nMc = 400_000
      var cAB = 0; var cBA = 0
      for _ in 0 ..< nMc:
        let muA = 0.85 + 0.15 * testU01(rng)
        let woA = vec3(sqrt(max(0.0, 1.0 - muA * muA)), 0.0, muA)
        let resA = sampleHeitzMicroWalkLocal(woA, 0.80, ndf, rng)
        doAssert resA.wiLocal.z > 0.0
        if resA.wiLocal.z >= 0.10 and resA.wiLocal.z <= 0.25: inc cAB

        let muB = 0.10 + 0.15 * testU01(rng)
        let woB = vec3(sqrt(max(0.0, 1.0 - muB * muB)), 0.0, muB)
        let resB = sampleHeitzMicroWalkLocal(woB, 0.80, ndf, rng)
        doAssert resB.wiLocal.z > 0.0
        if resB.wiLocal.z >= 0.85 and resB.wiLocal.z <= 1.0: inc cBA
      let fAB = 0.925 * (float64(cAB) / float64(nMc))
      let fBA = 0.175 * (float64(cBA) / float64(nMc))
      let recErr = abs(fAB - fBA) / max(1e-12, 0.5 * (fAB + fBA))
      doAssert recErr < 0.02, fmt"ROUGH-1 {ndf} recErr={recErr}"
      if ndf == mnkGgx: ggxRecErr = recErr else: bkmRecErr = recErr
      h.update(fAB); h.update(fBA)

  # --- Gate ROUGH-2 & ROUGH-3 & ALLOC-1: Live DynamicRadiativeEnclosure rough specular + soot voxel grid ---
  let nP = 6
  let nB = mGas.nAbsBands + 1
  let aW = evalWsggWeights(mGas, 1500.0)

  # 1) Mirror fast-path bit-identity (alpha == 0.0 vs alpha == 1e-5)
  var encMir0 = initDynamicRadiativeEnclosure(buildCubePatches[T](T(0.85), T(0.0)), raysPerPatch = 256, closedEnclosure = true)
  encMir0.wsgg = mGas
  encMir0.mediaKappaCont = T(0.35)
  discard refreshDynamicRadiativeEnclosure(encMir0, poolPtr, forceRefresh = true)

  var encMirEps = initDynamicRadiativeEnclosure(buildCubePatches[T](T(0.85), T(1e-5)), raysPerPatch = 256, closedEnclosure = true)
  encMirEps.wsgg = mGas
  encMirEps.mediaKappaCont = T(0.35)
  discard refreshDynamicRadiativeEnclosure(encMirEps, poolPtr, forceRefresh = true)

  for k in 0 ..< encMir0.wMatBands.len:
    doAssert encMir0.wMatBands[k] == encMirEps.wMatBands[k], "ROUGH-2 Trap 5 mirror fast-path bit-identity failed"

  var w01Mir = 0.0
  for b in 0 ..< nB: w01Mir += aW[b] * float64(encMir0.wMatBands[b * nP * nP + 0 * nP + 1])

  # 2) Rough GGX & Beckmann enclosure with live soot/cloud rasterized VoxelMediaGrid
  var encRgh = initDynamicRadiativeEnclosure(buildCubePatches[T](T(0.85), T(0.60), mnkGgx), raysPerPatch = 256, closedEnclosure = true)
  encRgh.wsgg = mGas
  encRgh.mediaKappaCont = T(0.35)
  discard refreshDynamicRadiativeEnclosure(encRgh, poolPtr, forceRefresh = true)
  var w01Ggx = 0.0
  for b in 0 ..< nB: w01Ggx += aW[b] * float64(encRgh.wMatBands[b * nP * nP + 0 * nP + 1])
  doAssert w01Ggx < w01Mir, fmt"ROUGH-2 GGX monotonic failed: mir={w01Mir} ggx={w01Ggx}"
  doAssert encRgh.maxTelescopingErr <= 1e-13, fmt"ROUGH-3 GGX maxTele={encRgh.maxTelescopingErr}"

  var encBkm = initDynamicRadiativeEnclosure(buildCubePatches[T](T(0.85), T(0.60), mnkBeckmann), raysPerPatch = 256, closedEnclosure = true)
  encBkm.wsgg = mGas
  encBkm.mediaKappaCont = T(0.35)
  discard refreshDynamicRadiativeEnclosure(encBkm, poolPtr, forceRefresh = true)
  var w01Bkm = 0.0
  for b in 0 ..< nB: w01Bkm += aW[b] * float64(encBkm.wMatBands[b * nP * nP + 0 * nP + 1])
  doAssert w01Bkm < w01Mir, fmt"ROUGH-2 Beckmann monotonic failed: mir={w01Mir} bkm={w01Bkm}"
  doAssert encBkm.maxTelescopingErr <= 1e-13, fmt"ROUGH-3 Beckmann maxTele={encBkm.maxTelescopingErr}"

  # Verify Weighted Sinkhorn closure on rough enclosure bands
  var maxSinkErr = 0.0
  var tmpSym = newSeq[T](nP * nP)
  var tmpRem = newSeq[T](nP)
  for b in 0 ..< nB:
    for i in 0 ..< nP:
      tmpRem[i] = encRgh.rawSgBands[b * nP + i] + encRgh.rawScatBands[b * nP + i] + encRgh.rawSaBands[b * nP + i]
    let sk = projectSpecularWeightedSinkhornZeroAlloc(
      encRgh.areasBuf, encRgh.rhoSBuf,
      encRgh.rawSsBands.toOpenArray(b * nP * nP, (b + 1) * nP * nP - 1),
      tmpRem, nP, true, tmpSym, encRgh.hottelScratch, 500, 1e-13
    )
    doAssert sk.maxRecipErr == 0.0
    maxSinkErr = max(maxSinkErr, sk.maxWeightedClosureErr)
  let sinkTol = when T is float32: 1e-6 else: 1e-11
  doAssert maxSinkErr <= sinkTol, fmt"ROUGH-3 sinkErr={maxSinkErr}"

  # Trap 7: Dual-channel dirty gating on rasterizeSootAndCloudToVoxelGrid + ALLOC-1 steady-state
  var vgDyn = initVoxelMediaGrid[T](4, 4, 4, 1, vec3(T(-0.5), T(-0.5), T(0.0)), vec3(T(0.5), T(0.5), T(1.0)))
  encRgh.voxelGrid = addr vgDyn
  let d1 = rasterizeSootAndCloudToVoxelGrid(vgDyn, encRgh, f)
  doAssert d1 and encRgh.mediaDirty, "Trap 7 first rasterize must mark mediaDirty"
  discard refreshDynamicRadiativeEnclosure(encRgh, poolPtr, forceRefresh = true)
  let d2 = rasterizeSootAndCloudToVoxelGrid(vgDyn, encRgh, f)
  doAssert (not d2) and (not encRgh.mediaDirty), "Trap 7 unchanged rasterize must not dirty"

  # Steady-state ALLOC-1 check under -d:nimAllocStats
  when defined(nimAllocStats):
    let a0 = getAllocStats()
  discard rasterizeSootAndCloudToVoxelGrid(vgDyn, encRgh, f)
  discard refreshDynamicRadiativeEnclosure(encRgh, poolPtr, forceRefresh = true)
  discard applySootKineticsAndDiffusionSubstep(f, dtComb, true, poolPtr)
  when defined(nimAllocStats):
    let a1 = getAllocStats()
    let da = a1 - a0
    let daStr = $da
    doAssert daStr == "(0, 0)" or daStr == "(allocCount: 0, deallocCount: 0)", fmt"ALLOC-1 failed: {daStr}"

  # --- Gate REG-1: Inactive Slice 32 features keep lazy arrays empty ---
  var cfgOff = defaultPbfConfig[T](T(0.1))
  var fOff = initPbfFluid[T](cfgOff)
  fOff.addFluidBox(vec3(T(0), T(0), T(0)), 2, 2, 2)
  fOff.step(T(0.005))
  doAssert fOff.sootFv.len == 0 and fOff.partFv.len == 0 and fOff.fuelFrac.len == 0 and fOff.oxFrac.len == 0 and fOff.combHeatJ.len == 0, "REG-1 lazy arrays must stay len 0 when disabled"

  h.update(w01Mir); h.update(w01Ggx); h.update(w01Bkm); h.update(encRgh.maxTelescopingErr); h.updateUint64(f.fluidStateHash())
  if numThreads == 0:
    echo fmt"  [{label}] SOOT-1: FT={maxErrFT:.5f} GP2={maxErrGP2:.5f} ({maxRelGP2*100:.2f}%) | SOOT-2: supErr={supErr:.2e} | PART-1: rayErr={rayRelErr:.2e} QextGeo={qExtGeo:.6f}"
    echo fmt"  [{label}] COMB-1: FL={combFirstLaw:.2e} | ROUGH-1: GGX={ggxRecErr*100:.3f}% BKM={bkmRecErr*100:.3f}% | ROUGH-2/3: W01 {w01Mir:.5f}->{w01Ggx:.5f}(GGX)/{w01Bkm:.5f}(BKM) maxTele={encRgh.maxTelescopingErr:.2e} sinkErr={maxSinkErr:.2e}"
  h.finish()

suite "Build Slice 32 — Soot/Particle-Cloud WSGGM Coupling & Rough-Specular Microfacet Enclosures":
  test "float64 all 8 gates + DET-1 (S == T1 == T4 == T8) + ALLOC-1":
    let hS = runSlice32Gates[float64]("f64", 0, true)
    let h1 = runSlice32Gates[float64]("f64", 1, false)
    let h4 = runSlice32Gates[float64]("f64", 4, false)
    let h8 = runSlice32Gates[float64]("f64", 8, false)
    # Note: hS included ROUGH-1 MC hashes; compare parallel determinism with identical runMcRecip=false
    let hS0 = runSlice32Gates[float64]("f64-det", 0, false)
    check hS0 == h1
    check h1 == h4
    check h4 == h8
    echo fmt"  [f64] DET-1 hash: 0x{hS0:016x} (S == T1 == T4 == T8) | full=0x{hS:016x}"

  test "float32 all 8 gates + DET-1 (S == T1 == T4 == T8) + ALLOC-1":
    let hS = runSlice32Gates[float32]("f32", 0, true)
    let h1 = runSlice32Gates[float32]("f32", 1, false)
    let h4 = runSlice32Gates[float32]("f32", 4, false)
    let h8 = runSlice32Gates[float32]("f32", 8, false)
    let hS0 = runSlice32Gates[float32]("f32-det", 0, false)
    check hS0 == h1
    check h1 == h4
    check h4 == h8
    echo fmt"  [f32] DET-1 hash: 0x{hS0:016x} (S == T1 == T4 == T8) | full=0x{hS:016x}"
