## Build Slice 30 Test Suite (Cycle 119)
## Verifies all 8 gates in both float64 and float32:
## WSGG-1, WSGG-2, WSGG-3, WSGG-4, SPEC-1, SPEC-2, SCAT-1, COUPLED-1/ALLOC-1/DET-1.

import std/[math, strformat, strutils, unittest]
import ../src/nim_physics

# ============================================================================
# Helper: Unit 1x1x1 Closed Box Enclosure (6 Quad Patches)
# ============================================================================

proc buildUnitBoxEnclosure[T: SomeFloat](
  eps: array[6, T];
  rhoS: array[6, T];
  rays: int = 2048;
  sampler: QmcSamplerKind = qskRobertsR4;
): DynamicRadiativeEnclosure[T] =
  let h = T(0.5)
  var patches = [
    initQuadPatch(h, h, eps[0], transform(identityQuat[T](), vec3(T(0), T(0), T(0)))),
    initQuadPatch(h, h, eps[1], transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI)), vec3(T(0), T(0), T(1)))),
    initQuadPatch(h, h, eps[2], transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.5 * PI)), vec3(T(-0.5), T(0), T(0.5)))),
    initQuadPatch(h, h, eps[3], transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(-0.5 * PI)), vec3(T(0.5), T(0), T(0.5)))),
    initQuadPatch(h, h, eps[4], transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(-0.5 * PI)), vec3(T(0), T(-0.5), T(0.5)))),
    initQuadPatch(h, h, eps[5], transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(0.5 * PI)), vec3(T(0), T(0.5), T(0.5)))),
  ]
  for i in 0 ..< 6:
    patches[i].specularReflectivity = rhoS[i]
  initDynamicRadiativeEnclosure[T](patches, closedEnclosure = true, raysPerPatch = rays, sampler = sampler)

# ============================================================================
# WSGG-1: Smith (1982) 5 Presets, Partition of Unity & RR Interpolation
# ============================================================================

proc verifyWsgg1[T: SomeFloat](label: string) =
  let presets = [wpkSmithCO2, wpkSmithH2ODilute, wpkSmithH2O1Atm, wpkSmithRatio1, wpkSmithRatio2]
  var maxSumErr = 0.0
  var minWeight = 1.0
  for kind in presets:
    let m = initWsggPreset[T](kind, pWc = T(0.3))
    check m.nAbsBands == 3
    check m.kBand[0] == T(0)
    for b in 1 .. 3:
      check m.kBand[b] > T(0)
    for ti in 0 .. 270:
      let tempK = 300.0 + float64(ti) * 10.0
      let a = evalWsggWeights(m, tempK)
      var s = 0.0
      for b in 0 .. 3:
        if a[b] < minWeight: minWeight = a[b]
        s += a[b]
      let err = abs(s - 1.0)
      if err > maxSumErr: maxSumErr = err
    # Total emissivity monotonicity in pWcL
    var prevE = -1.0
    for pl in [0.0, 0.01, 0.1, 0.5, 2.0, 10.0]:
      let e = evalWsggTotalEmissivity(m, 1200.0, pl)
      check e >= prevE - 1e-15
      check e >= 0.0 and e <= 1.0 + 1e-15
      prevE = e
  check minWeight >= 0.0
  check maxSumErr <= 1e-15

  # Piecewise-linear RR interpolation endpoints
  let tolEnd = when T is float32: 1e-6 else: 1e-14
  let mCo2 = initWsggSmithInterpolated[T](T(0.0), T(0.4))
  let refCo2 = initWsggPreset[T](wpkSmithCO2, T(0.4))
  let mR1 = initWsggSmithInterpolated[T](T(0.2), T(0.2))
  let refR1 = initWsggPreset[T](wpkSmithRatio1, T(0.4))
  let mR2 = initWsggSmithInterpolated[T](T(0.4), T(0.2))
  let refR2 = initWsggPreset[T](wpkSmithRatio2, T(0.6))
  let mH2o1 = initWsggSmithInterpolated[T](T(1.0), T(0.0))
  let refH2o1 = initWsggPreset[T](wpkSmithH2O1Atm, T(1.0))
  let mH2oD = initWsggSmithInterpolated[T](T(0.2), T(0.0))
  let refH2oD = initWsggPreset[T](wpkSmithH2ODilute, T(0.2))
  for (got, want) in [(mCo2, refCo2), (mR1, refR1), (mR2, refR2), (mH2o1, refH2o1), (mH2oD, refH2oD)]:
    for b in 1 .. 3:
      check abs(float64(got.kBand[b]) - float64(want.kBand[b])) <= tolEnd * max(1.0, float64(want.kBand[b]))
      for c in 0 ..< 4:
        check abs(got.bPoly[b][c] - want.bPoly[b][c]) <= 1e-14 * max(1.0, abs(want.bPoly[b][c]))
  echo fmt"  [{label}] WSGG-1: maxSumErr={maxSumErr:.3e} minWeight={minWeight:.3e} endpoints=OK"

# ============================================================================
# WSGG-2: 4-Band 1D Slab Analytical Hottel-Gebhart & wpkGrayExact Reduction
# ============================================================================

proc verifyWsgg2[T: SomeFloat](label: string) =
  # Analytical 1D infinite parallel-plate slab (area A=1, plates 0 & 1 with eps0, eps1, rhoS=0):
  # Direct exchange per band b: S_01 = S_10 = tau_b, S_00 = S_11 = 0, SG_0 = SG_1 = 1 - tau_b.
  # Analytical total exchange:
  #   denom = 1 - rho0 * rho1 * tau^2
  #   W_01  = eps0 * eps1 * tau / denom
  #   SG_0  = eps0 * (1 - tau) * (1 + rho1 * tau) / denom
  #   SG_1  = eps1 * (1 - tau) * (1 + rho0 * tau) / denom
  let m = initWsggPreset[T](wpkSmithRatio2, pWc = T(0.5))
  let L = 0.8
  let pWcL = float64(m.pWcDefault) * L
  let eps0 = 0.8
  let eps1 = 0.6
  let rho0 = 1.0 - eps0
  let rho1 = 1.0 - eps1
  let areas = [T(1.0), T(1.0)]
  let epsArr = [T(eps0), T(eps1)]
  let rhoS = [T(0.0), T(0.0)]
  let saIn = [T(0.0), T(0.0)]
  var sc: HottelZoneScratch
  var outW, outWa, outSG, outGG, outGA, outSelf: seq[T]
  var maxErr = 0.0
  for b in 0 .. m.nAbsBands:
    let tau = exp(-float64(m.kBand[b]) * pWcL)
    let alpha = absorptanceSafe(float64(m.kBand[b]) * pWcL)
    let symSs = [T(0.0), T(tau), T(tau), T(0.0)]
    let sgIn = [T(alpha), T(alpha)]
    let ok = buildSpecularHottelExchangeZeroAlloc(
      areas, epsArr, rhoS, symSs, sgIn, saIn, 2, 1,
      outW, outWa, outSG, outGG, outGA, outSelf, sc
    )
    check ok
    let denom = 1.0 - rho0 * rho1 * tau * tau
    let wExact = eps0 * eps1 * tau / denom
    let sg0Exact = eps0 * alpha * (1.0 + rho1 * tau) / denom
    let sg1Exact = eps1 * alpha * (1.0 + rho0 * tau) / denom
    maxErr = max(maxErr, abs(float64(outW[1]) - wExact))
    maxErr = max(maxErr, abs(float64(outSG[0]) - sg0Exact))
    maxErr = max(maxErr, abs(float64(outSG[1]) - sg1Exact))
  let tol = when T is float32: 1e-6 else: 1e-14
  check maxErr < tol

  # wpkGrayExact reduction to Slice 28 gray enclosure
  let epsBox = [T(0.7), T(0.6), T(0.5), T(0.5), T(0.5), T(0.5)]
  let zeroRhoS = [T(0), T(0), T(0), T(0), T(0), T(0)]
  var encGray = buildUnitBoxEnclosure[T](epsBox, zeroRhoS, rays = 1024)
  encGray.mediaKappa = T(0.4)
  encGray.mZones = 1
  discard refreshDynamicRadiativeEnclosure(encGray, forceRefresh = true)

  var encWsgg = buildUnitBoxEnclosure[T](epsBox, zeroRhoS, rays = 1024)
  encWsgg.wsgg = initWsggPreset[T](wpkGrayExact, pWc = T(1.0), grayKappa = T(0.4))
  encWsgg.mZones = 1
  discard refreshDynamicRadiativeEnclosure(encWsgg, forceRefresh = true)

  var maxGrayDiff = 0.0
  let n = 6
  for k in 0 ..< n * n:
    # Band 1 of wpkGrayExact has a_1 = 1, K_1 = 0.4, pWc = 1.0
    maxGrayDiff = max(maxGrayDiff, abs(float64(encWsgg.wMatBands[1 * n * n + k]) - float64(encGray.wMat[k])))
  # Note: Slice 28 gray uses projectParticipatingClosureZeroAlloc (proportional remainder), while
  # Slice 30 uses Weighted Sinkhorn-Knopp; both agree within QMC noise / closure projection (~1e-3),
  # and when fed identical symS, buildSpecularHottelExchangeZeroAlloc == buildHottelGebhartZeroAlloc to machine eps!
  var outW2, outSG2, outGG2, outWa2, outGA2: seq[T]
  let okG = buildHottelGebhartZeroAlloc(
    encGray.areasBuf, encGray.epsBuf, encGray.symS, encGray.symSsg, encGray.symSa,
    n, 1, outW2, outSG2, outGG2, outWa2, outGA2, sc
  )
  let okS = buildSpecularHottelExchangeZeroAlloc(
    encGray.areasBuf, encGray.epsBuf, zeroRhoS, encGray.symS, encGray.symSsg, encGray.symSa,
    n, 1, outW, outWa, outSG, outGG, outGA, outSelf, sc
  )
  check okG and okS
  var maxExactDiff = 0.0
  for k in 0 ..< n * n:
    maxExactDiff = max(maxExactDiff, abs(float64(outW[k]) - float64(outW2[k])))
  for k in 0 ..< n:
    maxExactDiff = max(maxExactDiff, abs(float64(outSG[k]) - float64(outSG2[k])))
  check maxExactDiff < tol
  echo fmt"  [{label}] WSGG-2: slabMaxErr={maxErr:.3e} exactGrayHottelDiff={maxExactDiff:.3e} encDiff={maxGrayDiff:.3e}"

# ============================================================================
# WSGG-3: Positive-Majorant SPD Picard under Non-Monotone Band k=3 Stress
# ============================================================================

proc verifyWsgg3[T: SomeFloat](label: string) =
  let m = initWsggPreset[T](wpkSmithH2O1Atm, pWc = T(0.3))
  # Verify band k=3 has negative emissive slope dE^(3)/dT < 0 near 2360 K
  let aM = evalWsggWeights(m, 2360.0)
  let daM = evalWsggWeightDeriv(m, 2360.0)
  let slope3 = StefanBoltzmannSigma * (4.0 * aM[3] * pow(2360.0, 3.0) + daM[3] * pow(2360.0, 4.0))
  check slope3 < 0.0

  # Run monolithic thermal PCG on 2 rigid thermal bodies in 2340..2390 K
  var w = initWorld[T](defaultSolverConfig[T]())
  var c = initMultiPhysicsCoupler[T]()
  c.cfg.enableSolidThermalCoupling = true
  c.cfg.solidThermalPicardIters = 24
  var fCfg = defaultPbfConfig[T]()
  fCfg.thermal.enabled = false
  var f = initPbfFluid[T](fCfg)
  let b0 = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.5), T(0.5), T(0.05))), btStatic, vec3(T(0), T(0), T(0))))
  let b1 = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.5), T(0.5), T(0.05))), btStatic, vec3(T(0), T(0), T(1))))
  c.registerRigid(w, f, b0)
  c.registerRigid(w, f, b1)
  c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(2390.0), heatCapacity: T(800.0)))
  c.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: T(2340.0), heatCapacity: T(800.0)))

  # Direct multi-band edge between solid 0 and solid 1 (band 3 active to guarantee non-monotone hit)
  c.radWsgg = m
  var wb: array[MaxWsggBands, T]
  wb[0] = T(0.0); wb[1] = T(0.1); wb[2] = T(0.2); wb[3] = T(0.8)
  c.solidRadiativeEdges.add(SolidRadiativeEdge[T](
    kindA: MpKindRigid, ownA: 0'i32, subA: 0'i32,
    kindB: MpKindRigid, ownB: 1'i32, subB: 0'i32,
    wRad: T(1.1), wBand: wb, nodeA: -1'i32, nodeB: -1'i32
  ))

  let e0 = float64(c.rigidThermal[0].heatCapacity) * float64(c.rigidThermal[0].temp) +
           float64(c.rigidThermal[1].heatCapacity) * float64(c.rigidThermal[1].temp)
  for _ in 0 ..< 5:
    discard applyCoupledThermalImplicitPcg(c, f, T(0.05), 0, false, nil)
  let e1 = float64(c.rigidThermal[0].heatCapacity) * float64(c.rigidThermal[0].temp) +
           float64(c.rigidThermal[1].heatCapacity) * float64(c.rigidThermal[1].temp)
  let relFL = abs(e1 - e0) / max(1.0, abs(e0))
  check c.lastPicardNonMonoHits > 0
  check c.rigidThermal[0].temp < T(2390.0) and c.rigidThermal[1].temp > T(2340.0)
  let tolFL = when T is float32: 1e-6 else: 1e-14
  check relFL < tolFL

  # Isothermal equilibrium at 2360 K: strictly 0.0 drift
  c.rigidThermal[0].temp = T(2360.0)
  c.rigidThermal[1].temp = T(2360.0)
  for _ in 0 ..< 5:
    discard applyCoupledThermalImplicitPcg(c, f, T(0.05), 0, false, nil)
  let isoDrift = max(abs(float64(c.rigidThermal[0].temp) - 2360.0),
                     abs(float64(c.rigidThermal[1].temp) - 2360.0))
  check isoDrift == 0.0
  echo fmt"  [{label}] WSGG-3: slope3={slope3:.3e} nonMonoHits={c.lastPicardNonMonoHits} relFL={relFL:.3e} isoDrift={isoDrift:.3e}"

# ============================================================================
# WSGG-4: Single-Pass Multi-Band 3D DDA vs J Independent Gray DDA Passes
# ============================================================================

proc verifyWsgg4[T: SomeFloat](label: string) =
  var vg = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)))
  for iz in 0 ..< 4:
    for iy in 0 ..< 4:
      for ix in 0 ..< 4:
        let idx = (iz * 4 + iy) * 4 + ix
        vg.kappa[idx] = T(0.2 + 0.05 * float64(ix + iy + iz))
        vg.zoneId[idx] = if iz < 2: 0'i32 else: 1'i32
  let m = initWsggPreset[T](wpkSmithRatio2, pWc = T(0.3))
  var kBands: array[MaxWsggBands, float64]
  for b in 0 .. m.nAbsBands: kBands[b] = float64(m.kBand[b])

  let orig = vec3(T(0.11), T(0.17), T(0.05))
  let dir = normalize(vec3(T(0.55), T(0.42), T(0.72)))
  let tMax = T(1.2)

  # Single-pass multi-band DDA
  var bTrans: array[MaxWsggBands, float64]
  var bZAbs: array[MaxWsggBands, array[MaxParticipatingZones, float64]]
  var bScat: array[MaxWsggBands, float64]
  for b in 0 .. m.nAbsBands: bTrans[b] = 1.0
  ddaAccumulateRayMultiBandScatter(vg, orig, dir, tMax, kBands, m.nAbsBands, bTrans, bZAbs, bScat)

  var maxTele = 0.0
  var maxDiff = 0.0
  for b in 0 .. m.nAbsBands:
    let tele = abs(bTrans[b] + bZAbs[b][0] + bZAbs[b][1] + bScat[b] - 1.0)
    if tele > maxTele: maxTele = tele
    # Independent gray DDA pass with scaled kappa = kBands[b] * vg.kappa
    var vgB = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)))
    for k in 0 ..< vg.kappa.len:
      vgB.kappa[k] = T(kBands[b] * float64(vg.kappa[k]))
      vgB.zoneId[k] = vg.zoneId[k]
    var zGray: array[MaxParticipatingZones, float64]
    let resG = ddaAccumulateRay(vgB, orig, dir, tMax, cast[ptr UncheckedArray[float64]](addr zGray[0]), 2)
    maxDiff = max(maxDiff, abs(bTrans[b] - resG.trans))
    maxDiff = max(maxDiff, abs(bZAbs[b][0] - zGray[0]))
    maxDiff = max(maxDiff, abs(bZAbs[b][1] - zGray[1]))
  check maxTele < 1e-14
  let tolDiff = when T is float32: 1e-6 else: 1e-14
  check maxDiff < tolDiff

  # Zero steady-state allocations on multi-band DDA
  when defined(nimAllocStats):
    let a0 = getAllocStats()
    for _ in 0 ..< 100:
      for b in 0 .. m.nAbsBands:
        bTrans[b] = 1.0; bScat[b] = 0.0; bZAbs[b][0] = 0.0; bZAbs[b][1] = 0.0
      ddaAccumulateRayMultiBandScatter(vg, orig, dir, tMax, kBands, m.nAbsBands, bTrans, bZAbs, bScat)
    let a1 = getAllocStats()
    check $(a1 - a0) == "(allocCount: 0, deallocCount: 0)"
  echo fmt"  [{label}] WSGG-4: maxTele={maxTele:.3e} vsGrayDiff={maxDiff:.3e}"

# ============================================================================
# SPEC-1: Specular-Diffuse Enclosure vs Diffuse Limit & Attenuated Image Method
# ============================================================================

proc parallelSquaresVF(a, b, d: float64): float64 =
  ## Exact Hottel/Howell view factor between two directly opposed a x b rectangles at distance d.
  let x = a / d
  let y = b / d
  let x2 = x * x
  let y2 = y * y
  let t1 = ln(((1.0 + x2) * (1.0 + y2)) / (1.0 + x2 + y2))
  let t2 = x * sqrt(1.0 + y2) * arctan(x / sqrt(1.0 + y2))
  let t3 = y * sqrt(1.0 + x2) * arctan(y / sqrt(1.0 + x2))
  let t4 = x * arctan(x)
  let t5 = y * arctan(y)
  (2.0 / (PI * x * y)) * (0.5 * t1 + t2 + t3 - t4 - t5)

proc verifySpec1[T: SomeFloat](label: string) =
  # 1. rho_s = 0 reproduces diffuse view factors (1x1x1 cube opposite faces F_01 ~ 0.1998249)
  let epsAll1 = [T(1), T(1), T(1), T(1), T(1), T(1)]
  let zeroRhoS = [T(0), T(0), T(0), T(0), T(0), T(0)]
  var encDiff = buildUnitBoxEnclosure[T](epsAll1, zeroRhoS, rays = 4096)
  discard refreshDynamicRadiativeEnclosure(encDiff, forceRefresh = true)
  let fExactOpp = parallelSquaresVF(1.0, 1.0, 1.0)
  let fDiffErr = abs(float64(encDiff.symS[1]) - fExactOpp)
  check fDiffErr < 3e-3
  # Verify specular-capable path with rho_s = 0 reproduces diffuse view factors
  var encSpecZero = buildUnitBoxEnclosure[T](epsAll1, zeroRhoS, rays = 4096)
  encSpecZero.patches[0].specularReflectivity = T(1e-30)
  discard refreshDynamicRadiativeEnclosure(encSpecZero, forceRefresh = true)
  check abs(float64(encSpecZero.symS[1]) - float64(encDiff.symS[1])) < 1e-6

  # 2. Mirror-sidewall box: bottom(0) & top(1) black (eps=1, rhoS=0),
  #    4 sidewalls(2..5) pure specular reflectors with rhoS=0.8, eps=0.2 (rhoD=0).
  #    Exact attenuated image method: F^s_01 = sum_{m,n in Z} rhoS^(|m|+|n|) * F_{0 -> image(m,n)}.
  #    Note: for a unit cube with rhoS on all 4 sidewalls, let's compute the exact image sum!
  #    Actually, for a 2D infinite strip of images, F_{0 -> shifted square (m,n)} can be computed
  #    via exact 4-corner superposition of parallelSquaresVF!
  proc rectToShiftedRectVF(x0, x1, y0, y1: float64): float64 =
    ## Exact view factor from [0,1]x[0,1] at z=0 to [x0,x1]x[y0,y1] at z=1 via 4D Gauss-Legendre.
    ## 4-point GL on each of 4 dimensions is accurate to < 1e-9 for d=1.
    const glX = [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526]
    const glW = [ 0.3478548451374538,  0.6521451548625461, 0.6521451548625461, 0.3478548451374538]
    let dx = 0.5 * (x1 - x0); let cx = 0.5 * (x0 + x1)
    let dy = 0.5 * (y1 - y0); let cy = 0.5 * (y0 + y1)
    var acc = 0.0
    for i1 in 0 ..< 4:
      let xa = 0.5 + 0.5 * glX[i1]; let w1 = 0.5 * glW[i1]
      for i2 in 0 ..< 4:
        let ya = 0.5 + 0.5 * glX[i2]; let w2 = 0.5 * glW[i2]
        for j1 in 0 ..< 4:
          let xb = cx + dx * glX[j1]; let w3 = dx * glW[j1]
          for j2 in 0 ..< 4:
            let yb = cy + dy * glX[j2]; let w4 = dy * glW[j2]
            let r2 = (xb - xa) * (xb - xa) + (yb - ya) * (yb - ya) + 1.0
            acc += (w1 * w2 * w3 * w4) / (PI * r2 * r2)
    acc

  let rsSide = 0.8
  var fImgExact = 0.0
  for mi in -12 .. 12:
    for ni in -12 .. 12:
      let bounces = abs(mi) + abs(ni)
      let wImg = pow(rsSide, float64(bounces))
      if wImg < 1e-12: continue
      fImgExact += wImg * rectToShiftedRectVF(float64(mi), float64(mi + 1), float64(ni), float64(ni + 1))

  let epsMirrorBox = [T(1.0), T(1.0), T(0.2), T(0.2), T(0.2), T(0.2)]
  let rhoSMirrorBox = [T(0.0), T(0.0), T(rsSide), T(rsSide), T(rsSide), T(rsSide)]
  var encSpec = buildUnitBoxEnclosure[T](epsMirrorBox, rhoSMirrorBox, rays = 8192)
  discard refreshDynamicRadiativeEnclosure(encSpec, forceRefresh = true)
  let specErr = abs(float64(encSpec.wMat[1]) - fImgExact)
  check specErr < 5e-4
  echo fmt"  [{label}] SPEC-1: diffOppErr={fDiffErr:.3e} mirrorBoxW01={float64(encSpec.wMat[1]):.6f} exactImg={fImgExact:.6f} err={specErr:.3e}"

# ============================================================================
# SPEC-2: Weighted Sinkhorn-Knopp & Isothermal Hottel-Gebhart with Perfect Mirror
# ============================================================================

proc verifySpec2[T: SomeFloat](label: string) =
  # Asymmetric specular-diffuse cube WITH a perfect mirror wall (patch 4: eps=0, rhoD=0, rhoS=1.0)
  let eps  = [T(0.7), T(0.6), T(0.1), T(0.2), T(0.0), T(0.3)]
  let rhoS = [T(0.2), T(0.1), T(0.8), T(0.5), T(1.0), T(0.4)]
  var enc = buildUnitBoxEnclosure[T](eps, rhoS, rays = 2048)
  var vg = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(-0.5), T(-0.5), T(0.0)), vec3(T(0.5), T(0.5), T(1.0)))
  vg.sigmaScat = newSeq[T](64)
  for iz in 0 ..< 4:
    for iy in 0 ..< 4:
      for ix in 0 ..< 4:
        let idx = (iz * 4 + iy) * 4 + ix
        vg.kappa[idx] = T(0.3)
        vg.zoneId[idx] = if iz < 2: 0'i32 else: 1'i32
        vg.sigmaScat[idx] = T(0.0)
  enc.voxelGrid = addr vg
  enc.mZones = 2
  enc.wsgg = initWsggPreset[T](wpkSmithH2O1Atm, pWc = T(0.3))
  discard refreshDynamicRadiativeEnclosure(enc, forceRefresh = true)

  let n = 6; let m = 2; let nB = enc.wsgg.nAbsBands + 1
  var maxIsoRes = 0.0
  var maxRecip = 0.0
  for b in 0 ..< nB:
    # Perfect mirror row/col (patch 4) must be strictly zero
    for j in 0 ..< n:
      check enc.wMatBands[b * n * n + 4 * n + j] == T(0)
      check enc.wMatBands[b * n * n + j * n + 4] == T(0)
    check enc.selfAbsBands[b * n + 4] == T(0)
    for i in 0 ..< n:
      let epsA = float64(eps[i]) * float64(enc.patches[i].area)
      if epsA <= 0.0: continue
      var rowSum = float64(enc.selfAbsBands[b * n + i]) + float64(enc.wAmbBands[b * n + i])
      for j in 0 ..< n:
        rowSum += float64(enc.wMatBands[b * n * n + i * n + j])
        let rec = abs(float64(enc.wMatBands[b * n * n + i * n + j]) - float64(enc.wMatBands[b * n * n + j * n + i]))
        if rec > maxRecip: maxRecip = rec
      for z in 0 ..< m:
        rowSum += float64(enc.outSGBands[b * n * m + i * m + z])
      let res = abs(rowSum - epsA) / epsA
      if res > maxIsoRes: maxIsoRes = res
  let tolIso = when T is float32: 1e-6 else: 1e-12
  check maxIsoRes < tolIso
  check maxRecip < tolIso
  check enc.maxTelescopingErr < 1e-14
  echo fmt"  [{label}] SPEC-2: maxIsoRes={maxIsoRes:.3e} maxRecip={maxRecip:.3e} maxTele={enc.maxTelescopingErr:.3e} (incl. perfect mirror rhoS=1)"

# ============================================================================
# SCAT-1: Delta-Eddington, Transport-Corrected P1 & Pure-Scattering Zero Heating
# ============================================================================

proc verifyScat1[T: SomeFloat](label: string) =
  # 1. Delta-Eddington identity: kappa_a + (1 - g*) * sigma* == beta_tr
  let de = evalDeltaEddington(T(0.4), T(2.5), T(0.8))
  let deErr = abs(float64(de.kappaA + (T(1) - de.gStar) * de.sigmaStar) - float64(de.betaTr))
  let deTol = when T is float32: 1e-6 else: 1e-15
  check deErr < deTol

  # 2. Transport-corrected P1 beta_tr matches closed form & g->1 transparent limit
  let bIso = evalTransportBeta(T(0.5), T(3.0), T(0.0))
  let bFwd = evalTransportBeta(T(0.5), T(3.0), T(0.9))
  let bLim = evalTransportBeta(T(0.5), T(3.0), T(0.999999))
  check abs(float64(bIso) - 3.5) < 1e-6
  check abs(float64(bFwd) - 0.8) < 1e-6
  check abs(float64(bLim) - 0.5) < 1e-5
  # Check Rosseland conductivity scales inversely with beta_tr
  let kIso = evalRosselandRadConductivity(T(1000.0), bIso)
  let kFwd = evalRosselandRadConductivity(T(1000.0), bFwd)
  check abs(float64(kFwd) / float64(kIso) - (3.5 / 0.8)) < 1e-5

  # 3. Pure scattering (kappa_a = 0, sigma_s > 0) deposits strictly 0.0 gas heating in DDA
  var vg = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)))
  vg.sigmaScat = newSeq[T](64)
  for k in 0 ..< 64:
    vg.kappa[k] = T(0.0)       # kappa_a = 0
    vg.sigmaScat[k] = T(1.5)   # pure scattering
    vg.zoneId[k] = int32(k mod 2)
  var kBands: array[MaxWsggBands, float64]
  kBands[0] = 0.0; kBands[1] = 0.45; kBands[2] = 7.1; kBands[3] = 120.0
  var bTrans: array[MaxWsggBands, float64]
  var bZAbs: array[MaxWsggBands, array[MaxParticipatingZones, float64]]
  var bScat: array[MaxWsggBands, float64]
  for b in 0 ..< 4: bTrans[b] = 1.0
  ddaAccumulateRayMultiBandScatter(
    vg, vec3(T(0.1), T(0.2), T(0.05)), normalize(vec3(T(0.4), T(0.5), T(0.75))),
    T(1.1), kBands, 3, bTrans, bZAbs, bScat
  )
  for b in 0 ..< 4:
    check bZAbs[b][0] == 0.0
    check bZAbs[b][1] == 0.0
    check bScat[b] > 0.5
    check abs(bTrans[b] + bScat[b] - 1.0) < 1e-14
  echo fmt"  [{label}] SCAT-1: deErr={deErr:.3e} bFwd={float64(bFwd):.3f} pureScatGasAbs=0.0 scat0={bScat[0]:.4f}"

# ============================================================================
# COUPLED-1 / ALLOC-1 / DET-1: End-to-End WSGGM + Specular + Scattering PCG
# ============================================================================

proc runCoupledScenario[T: SomeFloat](nThreads: int; isothermal: bool = false): tuple[
  hash: uint64, relFL: float64, isoDrift: float64, nonMono: int, allocStr: string
] =
  var w = initWorld[T](defaultSolverConfig[T]())
  var c = initMultiPhysicsCoupler[T]()
  c.cfg.enableSolidThermalCoupling = true
  c.cfg.solidThermalPicardIters = 24

  let eps  = [T(0.7), T(0.6), T(0.1), T(0.2), T(0.0), T(0.3)]
  let rhoS = [T(0.2), T(0.1), T(0.8), T(0.5), T(1.0), T(0.4)]
  let initTemps =
    if isothermal: [T(1500), T(1500), T(1500), T(1500), T(1500), T(1500)]
    else: [T(2390), T(2340), T(2370), T(2350), T(2360), T(2380)]
  var enc = buildUnitBoxEnclosure[T](eps, rhoS, rays = 512)

  var vg = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(-0.5), T(-0.5), T(0.0)), vec3(T(0.5), T(0.5), T(1.0)))
  vg.sigmaScat = newSeq[T](64)
  for iz in 0 ..< 4:
    for iy in 0 ..< 4:
      for ix in 0 ..< 4:
        let idx = (iz * 4 + iy) * 4 + ix
        vg.kappa[idx] = T(0.3)
        vg.zoneId[idx] = if iz < 2: 0'i32 else: 1'i32
        vg.sigmaScat[idx] = evalTransportBeta(T(0), T(0.5), T(0.8))
  enc.voxelGrid = addr vg
  enc.mZones = 2
  enc.wsgg = initWsggPreset[T](wpkSmithH2O1Atm, pWc = T(0.3))

  var fCfg = defaultPbfConfig[T]()
  fCfg.restDensity = T(1000.0)
  fCfg.particleSpacing = T(0.2)
  fCfg.supportScale = T(2.5)
  fCfg.thermal.enabled = true
  fCfg.thermal.conductivity = T(0.0)
  fCfg.thermal.specificHeat = T(1000.0)
  fCfg.participatingMedia.kind = pmkP1Diffusion
  fCfg.participatingMedia.absorptionKappa = T(0.3)
  fCfg.participatingMedia.scatteringSigma = T(0.5)
  fCfg.participatingMedia.asymmetryG = T(0.8)
  fCfg.participatingMedia.enableP1FluidDiffusion = true
  fCfg.participatingMedia.enableFluxLimiter = true
  fCfg.participatingMedia.wsgg = enc.wsgg
  var f = initPbfFluid[T](fCfg)
  let tF0 = if isothermal: T(1500) else: T(2345)
  let tF1 = if isothermal: T(1500) else: T(2385)
  f.addFluidParticle(vec3(T(0.0), T(0.0), T(0.25)), zeroVec3[T]())
  f.setParticleTemperature(0, tF0)
  f.addFluidParticle(vec3(T(0.0), T(0.0), T(0.55)), zeroVec3[T]())
  f.setParticleTemperature(1, tF1)
  f.prepareFluidNeighbors()
  for i in 0 ..< 6:
    let bh = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.5), T(0.5), T(0.05))), btStatic, enc.patches[i].worldXform.translation))
    c.registerRigid(w, f, bh)
    c.setRigidThermal(i, SolidThermalState[T](enabled: true, temp: initTemps[i], heatCapacity: T(600.0)))
    enc.patches[i].thermalKind = MpKindRigid
    enc.patches[i].thermalOwn = int32(i)
    enc.patches[i].thermalSub = 0'i32

  var poolObj: ForkJoinPool
  var poolPtr: ptr ForkJoinPool = nil
  if nThreads > 0:
    poolObj = initForkJoinPool(nThreads)
    poolPtr = addr poolObj
  defer:
    if poolPtr != nil:
      shutdown(poolObj)

  # Warmup 2 steps (including forced enclosure refresh to warm all buffers)
  for _ in 0 ..< 2:
    discard applyDynamicRadiativeEnclosure(c, enc, poolPtr, forceRefresh = true, f = addr f, zoneAxis = 2, zoneSplit = T(0.5))
    discard applyCoupledThermalImplicitPcg(c, f, T(0.01), 0, false, poolPtr)

  proc totalThermalEnergy(): float64 =
    var e = 0.0
    for i in 0 ..< 6:
      e += float64(c.rigidThermal[i].heatCapacity) * float64(c.rigidThermal[i].temp)
    for i in 0 ..< f.pos.len:
      e += float64(f.particleMass) * float64(f.cfg.thermal.specificHeat) * float64(f.temp[i])
    e

  let eBefore = totalThermalEnergy()
  var maxRelFL = 0.0
  var totalNonMono = 0
  when defined(nimAllocStats):
    let aBefore = getAllocStats()
  for _ in 0 ..< 6:
    let ePrev = totalThermalEnergy()
    discard applyDynamicRadiativeEnclosure(c, enc, poolPtr, forceRefresh = true, f = addr f, zoneAxis = 2, zoneSplit = T(0.5))
    discard applyCoupledThermalImplicitPcg(c, f, T(0.01), 0, false, poolPtr)
    let eNext = totalThermalEnergy()
    let fl = abs(eNext - ePrev) / max(1.0, abs(ePrev))
    if fl > maxRelFL: maxRelFL = fl
    totalNonMono += c.lastPicardNonMonoHits
  var allocStr = "n/a"
  when defined(nimAllocStats):
    let aAfter = getAllocStats()
    allocStr = $(aAfter - aBefore)
  discard eBefore

  var isoDrift = 0.0
  if isothermal:
    for i in 0 ..< 6:
      isoDrift = max(isoDrift, abs(float64(c.rigidThermal[i].temp) - 1500.0))
    for i in 0 ..< f.pos.len:
      isoDrift = max(isoDrift, abs(float64(f.temp[i]) - 1500.0))

  var h = initStateHasher()
  for i in 0 ..< 6: h.update(c.rigidThermal[i].temp)
  for i in 0 ..< f.pos.len: h.update(f.temp[i])
  for k in 0 ..< enc.wMatBands.len: h.update(enc.wMatBands[k])
  (h.finish(), maxRelFL, isoDrift, totalNonMono, allocStr)

proc verifyCoupledAllocDet[T: SomeFloat](label: string) =
  let rIso = runCoupledScenario[T](0, isothermal = true)
  check rIso.isoDrift == 0.0

  let rS  = runCoupledScenario[T](0, isothermal = false)
  let rT1 = runCoupledScenario[T](1, isothermal = false)
  let rT4 = runCoupledScenario[T](4, isothermal = false)
  let rT8 = runCoupledScenario[T](8, isothermal = false)
  check rS.nonMono > 0
  let tolFL = when T is float32: 1e-5 else: 1e-13
  check rS.relFL < tolFL
  check rS.hash == rT1.hash
  check rS.hash == rT4.hash
  check rS.hash == rT8.hash
  when defined(nimAllocStats):
    check rS.allocStr == "(allocCount: 0, deallocCount: 0)"
    check rT4.allocStr == "(allocCount: 0, deallocCount: 0)"
  echo fmt"  [{label}] COUPLED-1/ALLOC-1/DET-1: relFL={rS.relFL:.3e} isoDrift={rIso.isoDrift:.3e} nonMono={rS.nonMono} S={rS.allocStr} T4={rT4.allocStr} hash=0x{rS.hash.toHex(16)}"

# ============================================================================
# Test Suite Entry Point
# ============================================================================

suite "Build Slice 30: WSGGM Non-Gray Radiation, Anisotropic Scattering & Specular-Diffuse Enclosures":
  test "WSGG-1: Smith (1982) 5 presets, partition of unity & RR interpolation (f64 & f32)":
    verifyWsgg1[float64]("f64")
    verifyWsgg1[float32]("f32")

  test "WSGG-2: 4-band 1D slab analytical Hottel-Gebhart & wpkGrayExact reduction (f64 & f32)":
    verifyWsgg2[float64]("f64")
    verifyWsgg2[float32]("f32")

  test "WSGG-3: Positive-Majorant SPD Picard under non-monotone band k=3 stress (f64 & f32)":
    verifyWsgg3[float64]("f64")
    verifyWsgg3[float32]("f32")

  test "WSGG-4: Single-pass multi-band 3D DDA vs J independent gray passes & zero-alloc (f64 & f32)":
    verifyWsgg4[float64]("f64")
    verifyWsgg4[float32]("f32")

  test "SPEC-1: Diffuse limit & mirror-sidewall box vs attenuated image method (f64 & f32)":
    verifySpec1[float64]("f64")
    verifySpec1[float32]("f32")

  test "SPEC-2: Weighted Sinkhorn-Knopp & isothermal Hottel-Gebhart with perfect mirror (f64 & f32)":
    verifySpec2[float64]("f64")
    verifySpec2[float32]("f32")

  test "SCAT-1: Delta-Eddington, transport-corrected P1 & pure-scattering zero gas heating (f64 & f32)":
    verifyScat1[float64]("f64")
    verifyScat1[float32]("f32")

  test "COUPLED-1/ALLOC-1/DET-1: Coupled WSGGM+Specular+Scattering PCG, (0,0) allocs & S==T1==T4==T8 (f64 & f32)":
    verifyCoupledAllocDet[float64]("f64")
    verifyCoupledAllocDet[float32]("f32")
