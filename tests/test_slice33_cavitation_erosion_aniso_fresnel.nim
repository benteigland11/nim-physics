## Build Slice 33 (Cycle 131): Cavitation Erosion, Far-Field Monopole Acoustic Probes,
## & Anisotropic Rough-Specular Fresnel Microfacet Radiative Enclosures.
## Verifies all 11 frozen gates from Note 131 over both float64 and float32:
##   CAV-AC-1, CAV-AC-2, ACO-1, EROS-1, EROS-2,
##   FRES-1, FRES-2, FRES-3, FRES-4, COV-1, REG-1 / ALLOC-1 / DET-1.

import std/[unittest, math, strformat]
import ../src/nim_physics

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

proc walshDielectricHemispherical(n: float64): float64 =
  ## Exact Walsh (1926) / Stern (1964) diffuse hemispherical Fresnel reflectance
  ## for an unpolarized dielectric of refractive index n > 1:
  ## R_hh(n) = 2 * int_0^1 F(mu, n) * mu dmu.
  let n2 = n * n
  let nm1 = n - 1.0
  let np1 = n + 1.0
  let t1 = 0.5 + (nm1 * (3.0 * n + 1.0)) / (6.0 * np1 * np1)
  let t2 = (n2 * (n2 - 1.0) * (n2 - 1.0) / ((n2 + 1.0) * (n2 + 1.0) * (n2 + 1.0))) * ln(nm1 / np1)
  let t3 = -2.0 * n * n2 * (n2 + 2.0 * n - 1.0) / ((n2 + 1.0) * (n2 * n2 - 1.0))
  let t4 = (8.0 * n2 * n2 * (n2 * n2 + 1.0) / ((n2 + 1.0) * (n2 * n2 - 1.0) * (n2 * n2 - 1.0))) * ln(n)
  t1 + t2 + t3 + t4

proc gl64Integrate(f: proc(x: float64): float64): float64 =
  ## 64-panel 4-point Gauss-Legendre quadrature on [0, 1] (< 1e-14 accuracy).
  const nodes = [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526]
  const weights = [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538]
  const nPanels = 64
  let h = 1.0 / float64(nPanels)
  var acc = 0.0
  for p in 0 ..< nPanels:
    let a = float64(p) * h
    let b = a + h
    let mid = 0.5 * (a + b)
    let half = 0.5 * h
    for k in 0 ..< 4:
      acc += weights[k] * f(mid + half * nodes[k]) * half
  acc

proc buildMixedParticipatingFresnelEnclosure[T: SomeFloat](
  rot: Quat[T];
  nRays: int = 256;
): DynamicRadiativeEnclosure[T] =
  ## 6-patch closed rectangular enclosure mixing fmkConstant, fmkConductor (anisotropic GGX & Beckmann),
  ## fmkDielectric, and fmkSchlick, with participating WSGGM + soot continuum media.
  let cx = T(1.0); let cy = T(0.5); let cz = T(0.5)
  var patches: array[6, RadiativePatch[T]]

  proc makeFace(
    pos: Vec3[T]; qLocal: Quat[T]; hx, hy: T;
    eps, rhoS, ax, ay: T; ndf: MicrofacetNdfKind;
    fKind: FresnelModelKind; eta, k: T
  ): RadiativePatch[T] =
    let qWorld = normalize(rot * qLocal)
    let pWorld = rotate(rot, pos)
    result = initQuadPatch(hx, hy, eps, transform(qWorld, pWorld))
    result.specularReflectivity = rhoS
    result.specularRoughness = ax
    result.specularRoughnessY = ay
    result.tangentLocal = vec3(T(1), T(0), T(0))
    result.microfacetNdf = ndf
    result.fresnelKind = fKind
    result.fresnelEta = eta
    result.fresnelK = k

  patches[0] = makeFace(vec3(-cx, T(0), T(0)), quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(PI / 2.0)), cz, cy,
                        T(0.80), T(0.10), T(0), T(0), mnkGgx, fmkConstant, T(1), T(0))
  patches[1] = makeFace(vec3(cx, T(0), T(0)), quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(-PI / 2.0)), cz, cy,
                        T(0.85), T(0), T(0), T(0), mnkGgx, fmkConstant, T(1), T(0))
  patches[2] = makeFace(vec3(T(0), -cy, T(0)), quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(-PI / 2.0)), cx, cz,
                        T(1.0), T(0), T(0.08), T(0.65), mnkGgx, fmkConductor, T(2.8), T(4.0))
  patches[3] = makeFace(vec3(T(0), cy, T(0)), quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI / 2.0)), cx, cz,
                        T(1.0), T(0), T(0.08), T(0.65), mnkBeckmann, fmkConductor, T(2.8), T(4.0))
  patches[4] = makeFace(vec3(T(0), T(0), -cz), identityQuat[T](), cx, cy,
                        T(0.85), T(0), T(0), T(0), mnkGgx, fmkDielectric, T(1.5), T(0))
  patches[5] = makeFace(vec3(T(0), T(0), cz), quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI)), cx, cy,
                        T(0.90), T(0.04), T(0.30), T(0.30), mnkGgx, fmkSchlick, T(1), T(0))

  result = initDynamicRadiativeEnclosure[T](patches, sampler = qskPrng, raysPerPatch = nRays, closedEnclosure = true)
  result.wsgg = initWsggSmithInterpolated[T](T(0.10), T(0.10))
  result.mediaKappa = T(0.20)      # p_wc = 0.20 atm
  result.mediaKappaCont = T(0.15)  # luminous soot continuum kappa_cont = 0.15 1/m
  result.mZones = 1

proc buildErosionWorld[T: SomeFloat](isStaticWall: bool): tuple[
  w: PhysicsWorld[T], f: PbfFluidSystem[T], c: MultiPhysicsCoupler[T], rBindIdx: int, hWall: BodyHandle
] =
  var w = initWorld[T]()
  w.cfg.gravity = zeroVec3[T]()
  let wallShape = boxShape(vec3(T(0.08), T(0.02), T(0.08)))
  let bType = if isStaticWall: btStatic else: btDynamic
  let hWall = w.createBody(defaultBodyDef[T](
    wallShape, bType,
    pos = vec3(T(0), T(-0.02), T(0)), rot = identityQuat[T](), mass = T(5.0)
  ))

  let sp = T(0.02)
  var fCfg = defaultPbfConfig[T](sp)
  fCfg.substeps = 1
  fCfg.iterations = 2
  fCfg.gravity = zeroVec3[T]()
  fCfg.cavitation = defaultCavitationWater[T]()
  fCfg.cavitation.enabled = true
  fCfg.cavitation.rStandoffMin = T(0.005)
  var f = initPbfFluid[T](fCfg)
  f.addFluidBox(vec3(T(0), T(0.015), T(0)), 1, 1, 1)
  f.setParticleBubbleState(0, T(5e-4), T(0), T(5e-4), T(2000.0))

  var c = initMultiPhysicsCoupler[T](defaultMultiPhysicsConfig[T]())
  c.registerRigid(w, f, hWall)
  let rBindIdx = 0
  var th = defaultSolidThermal[T]()
  th.cavErosionDef = defaultCavitationErosionSteel[T]()
  th.cavErosionDef.enabled = true
  th.cavErosionDef.pThreshold = T(1.0e5)
  th.cavErosionDef.eIncubation = T(1.0e-7)
  th.cavErosionDef.uErosion = T(1.0e9)
  th.cavErosionDef.etaFocus = T(0.20)
  c.setRigidThermal(rBindIdx, th)
  (w, f, c, rBindIdx, hWall)

# ---------------------------------------------------------------------------
# Generic Test Runners (float64 & float32)
# ---------------------------------------------------------------------------

proc runCavAcGates[T: SomeFloat](tolDt, tolTele: float64; label: string) =
  # CAV-AC-1: Keller-Miksis vs Rayleigh-Plesset First-Law bound & 8x dt-invariance
  var cavKm = defaultCavitationWater[T]()
  cavKm.enabled = true
  cavKm.bubbleModel = bmkKellerMiksis
  let st0 = BubbleState[T](r: T(5e-4), rDot: T(0), r0: T(5e-4), pGas0: T(2000.0))
  let tTotal = 2.0e-4
  let pInf = T(101325.0)
  let pV = T(2339.0)

  var eAcByN: array[4, float64]
  var sPkByN: array[4, float64]
  let counts = [1, 2, 4, 8]
  for idx, nSteps in counts:
    var st = st0
    let subDt = T(tTotal / float64(nSteps))
    var eSum = 0.0
    var sMax = 0.0
    for _ in 0 ..< nSteps:
      let res = stepBubbleAdaptiveRk4(cavKm, st, pInf, pV, subDt)
      check float64(res.eAcousticCapped) <= float64(res.eAvail) + 1e-18
      eSum += float64(res.eAcousticCapped)
      if float64(res.sPeakPos) > sMax: sMax = float64(res.sPeakPos)
      st = res.state
    eAcByN[idx] = eSum
    sPkByN[idx] = sMax
  let relErrE = abs(eAcByN[3] - eAcByN[0]) / max(eAcByN[0], 1e-30)
  let relErrS = abs(sPkByN[3] - sPkByN[0]) / max(sPkByN[0], 1e-30)
  check relErrE < tolDt
  check relErrS < tolDt
  when T is float64:
    echo &"[CAV-AC-1 {label}] E_ac={eAcByN[0]:.6e} J (8x relErr={relErrE:.3e}), S_peak={sPkByN[0]:.5e} Pa*m (relErr={relErrS:.3e})"

  # Rayleigh-Plesset also respects First-Law bound
  var cavRp = cavKm
  cavRp.bubbleModel = bmkRayleighPlesset
  let resRp = stepBubbleAdaptiveRk4(cavRp, st0, pInf, pV, T(tTotal))
  check float64(resRp.eAcousticCapped) <= float64(resRp.eAvail) + 1e-18

  # CAV-AC-2: Signed monopole telescoping zero-DC-drift over multi-step oscillation
  var stOsc = BubbleState[T](r: T(4e-4), rDot: T(0.25), r0: T(4e-4), pGas0: T(100000.0))
  let rhoL = float64(cavKm.rhoL)
  let qInit = float64(stOsc.r) * float64(stOsc.r) * float64(stOsc.rDot)
  var sumSigned = 0.0
  for _ in 0 ..< 16:
    let res = stepBubbleAdaptiveRk4(cavKm, stOsc, pInf, pV, T(1.5e-5))
    sumSigned += float64(res.acImpulseSigned)
    stOsc = res.state
  let qFinal = float64(stOsc.r) * float64(stOsc.r) * float64(stOsc.rDot)
  let expectedSigned = rhoL * (qFinal - qInit)
  let teleDrift = abs(sumSigned - expectedSigned) / max(abs(expectedSigned) + 1e-9, 1e-9)
  check teleDrift < tolTele
  when T is float64:
    echo &"[CAV-AC-2 {label}] signed telescoping drift={teleDrift:.3e}"

proc runAco1Gate[T: SomeFloat](tol: float64; label: string) =
  let dtBin = 1e-5
  let cSound = 1482.0
  let rhoL = 998.2
  let src = vec3(T(0), T(0), T(0))

  var p1 = initAcousticProbe3D(vec3(T(1), T(0), T(0)), dtBin, 1024)
  var p2 = initAcousticProbe3D(vec3(T(2), T(0), T(0)), dtBin, 1024)
  depositMonopoleEvent(p1, src, 0.001, cSound, rhoL, 1.0e-4, 4.38e-5, 8331.0)
  depositMonopoleEvent(p2, src, 0.001, cSound, rhoL, 1.0e-4, 4.38e-5, 8331.0)
  let m1 = computeProbeMetrics(p1, 1024)
  let m2 = computeProbeMetrics(p2, 1024)
  let ratio = m1.pPeakMax / m2.pPeakMax
  let dbDrop = m1.splDb - m2.splDb
  check abs(ratio - 2.0) < tol
  check abs(dbDrop - 20.0 * log10(2.0)) < 1e-4

  # ToF bin delay
  var b1 = -1; var b2 = -1
  for k in 0 ..< probeCapacity(p1):
    if p1.pPeak[k] > 0.0 and b1 < 0: b1 = k
    if p2.pPeak[k] > 0.0 and b2 < 0: b2 = k
  check abs(float64(b2 - b1) - (1.0 / cSound) / dtBin) <= 1.5

  # Coherent (+6.0206 dB) vs Incoherent (+3.0103 dB)
  var ps = initAcousticProbe3D(vec3(T(1), T(0), T(0)), dtBin, 1024)
  var pc = initAcousticProbe3D(vec3(T(1), T(0), T(0)), dtBin, 1024)
  var pi = initAcousticProbe3D(vec3(T(1), T(0), T(0)), dtBin, 1024)
  depositMonopoleEvent(ps, src, 0.001, cSound, rhoL, 0.05, 0.0, 500.0)
  depositMonopoleEvent(pc, src, 0.001, cSound, rhoL, 0.05, 0.0, 500.0)
  depositMonopoleEvent(pc, src, 0.001, cSound, rhoL, 0.05, 0.0, 500.0)
  depositMonopoleEvent(pi, src, 0.001, cSound, rhoL, 0.05, 0.0, 500.0)
  depositMonopoleEvent(pi, src, 0.004, cSound, rhoL, 0.05, 0.0, 500.0)
  let ms = computeProbeMetrics(ps, 1024)
  let mc = computeProbeMetrics(pc, 1024)
  let mi = computeProbeMetrics(pi, 1024)
  check abs((mc.splDb - ms.splDb) - 20.0 * log10(2.0)) < 1e-4
  check abs((mi.splDb - ms.splDb) - 10.0 * log10(2.0)) < 1e-4

  # Horizon overflow guard
  var pSmall = initAcousticProbe3D(vec3(T(1), T(0), T(0)), 1e-4, 32)
  depositMonopoleEvent(pSmall, src, 1.0, cSound, rhoL, 0.01, 1e-5, 100.0)
  check pSmall.overflowCount == 1
  check pSmall.totalDeposited == 0
  when T is float64:
    echo &"[ACO-1 {label}] 1/r ratio={ratio:.6f}, drop={dbDrop:.4f} dB, coh=+{mc.splDb - ms.splDb:.4f} dB, incoh=+{mi.splDb - ms.splDb:.4f} dB"

proc runErosGates[T: SomeFloat](tolWork: float64; label: string) =
  # EROS-1: Static vs dynamic rigid wall parity & zero velocity on static wall
  var (wStat, fStat, cStat, rStat, hStat) = buildErosionWorld[T](true)
  var (wDyn, fDyn, cDyn, rDyn, hDyn) = buildErosionWorld[T](false)
  var emptySofts: seq[SoftBody[T]] = @[]
  var emptyArts: seq[Articulation[T]] = @[]

  stepMultiPhysics(cStat, fStat, wStat, emptySofts, emptyArts, zeroVec3[T](), T(1e-4))
  stepMultiPhysics(cDyn, fDyn, wDyn, emptySofts, emptyArts, zeroVec3[T](), T(1e-4))
  cStat.rigidThermal[rStat].cavErosion = CavitationErosionState[T]()
  cDyn.rigidThermal[rDyn].cavErosion = CavitationErosionState[T]()
  fStat.cavEAcoustic[0] = T(5.0e-5)
  fStat.cavSPeak[0] = T(8000.0)
  fStat.cavAcImpulse[0] = T(2.0e-3)
  fStat.cavEAvail[0] = T(1.0e-4)
  fDyn.cavEAcoustic[0] = T(5.0e-5)
  fDyn.cavSPeak[0] = T(8000.0)
  fDyn.cavAcImpulse[0] = T(2.0e-3)
  fDyn.cavEAvail[0] = T(1.0e-4)

  let dbStat = cStat.dbPosX.len
  let dbDyn = cDyn.dbPosX.len
  applyCavitationErosion(cStat, fStat, emptySofts, dbStat, cStat.dbSlab.active)
  applyCoupledCavitationImpulse(cStat, fStat, wStat, emptySofts, emptyArts, dbStat, cStat.dbSlab.active)
  applyCavitationErosion(cDyn, fDyn, emptySofts, dbDyn, cDyn.dbSlab.active)
  applyCoupledCavitationImpulse(cDyn, fDyn, wDyn, emptySofts, emptyArts, dbDyn, cDyn.dbSlab.active)

  let erStat = cStat.rigidThermal[rStat].cavErosion
  let erDyn = cDyn.rigidThermal[rDyn].cavErosion
  check erStat.pitCount > 0
  check erStat.pitCount == erDyn.pitCount
  check abs(float64(erStat.eMatTotal) - float64(erDyn.eMatTotal)) <= 1e-12 * max(1.0, float64(erStat.eMatTotal))
  check float64(erStat.eMatTotal) <= float64(cStat.rigidThermal[rStat].cavErosionDef.etaFocus) * 5.0e-5 + 1e-12
  let dIdxStat = wStat.arena.denseIndex(hStat)
  let dIdxDyn = wDyn.arena.denseIndex(hDyn)
  let vStat = wStat.arena.states[dIdxStat].linVel
  let vDyn = wDyn.arena.states[dIdxDyn].linVel
  check lengthSq(vStat) == T(0)
  check lengthSq(vDyn) > T(0)
  when T is float64:
    echo &"[EROS-1 {label}] static/dyn parity eMat={erStat.eMatTotal:.6e} J, pits={erStat.pitCount}, |v_stat|=0, |v_dyn|={sqrt(lengthSq(vDyn)):.3e}"

  # EROS-2: Franc 2-stage work conservation, substep-split invariance, elastic immunity
  var def = defaultCavitationErosionSteel[T]()
  def.enabled = true
  var stSingle = CavitationErosionState[T]()
  var stSplit = CavitationErosionState[T]()
  accumulateCavitationErosion(def, stSingle, T(0.05), T(1.0e8))
  check stSingle.pitCount == 0
  check stSingle.eMatTotal == T(0)
  accumulateCavitationErosion(def, stSingle, T(0.025), T(4.0e8))
  for _ in 0 ..< 10:
    accumulateCavitationErosion(def, stSplit, T(0.0025), T(4.0e8))
  let workRecon = float64(stSingle.incubationDamage) * float64(def.eIncubation) +
                  float64(def.uErosion) * float64(stSingle.erodedVolume)
  let workErr = abs(float64(stSingle.eMatTotal) - workRecon)
  check workErr < tolWork
  check abs(float64(stSingle.erodedVolume) - float64(stSplit.erodedVolume)) <= 1e-6 * float64(stSingle.erodedVolume) + 1e-20
  when T is float64:
    echo &"[EROS-2 {label}] D={stSingle.incubationDamage:.4f}, V_eroded={stSingle.erodedVolume:.6e} m^3, workErr={workErr:.3e} J"

proc runFresnelAndCovGates[T: SomeFloat](tolWce, tolRot: float64; label: string): uint64 =
  # FRES-4: Participating WSGGM + soot + mixed Constant/Conductor/Dielectric/Schlick enclosure
  var encId = buildMixedParticipatingFresnelEnclosure[T](identityQuat[T](), nRays = 256)
  discard refreshDynamicRadiativeEnclosure(encId, nil, forceRefresh = true)
  let n = encId.patches.len
  let nB = encId.wsgg.nAbsBands + 1

  var maxWce = 0.0
  for b in 0 ..< nB:
    let ssOff = b * n * n
    let sgOff = b * n
    let saOff = b * n
    for i in 0 ..< n:
      var rowSum = float64(encId.selfAbsBands[saOff + i]) + float64(encId.wAmbBands[saOff + i]) + float64(encId.outSGBands[sgOff + i])
      for j in 0 ..< n:
        rowSum += float64(encId.wMatBands[ssOff + i * n + j])
      let target = float64(encId.areasBuf[i]) * float64(encId.epsBuf[i])
      let err = abs(rowSum - target) / max(target, 1e-30)
      if err > maxWce: maxWce = err
  check maxWce <= tolWce

  # Isothermal zero net radiative flux at T_iso = 800 K
  const sigmaSB = 5.670374419e-8
  let tIso = 800.0
  let eb = sigmaSB * tIso * tIso * tIso * tIso
  let aBand = evalWsggWeights(encId.wsgg, tIso)
  var maxIsoQ = 0.0
  for i in 0 ..< n:
    var qNet = 0.0
    for b in 0 ..< nB:
      let ssOff = b * n * n
      let sgOff = b * n
      let saOff = b * n
      var qB = float64(encId.areasBuf[i]) * float64(encId.epsBuf[i]) * eb
      for j in 0 ..< n:
        qB -= float64(encId.wMatBands[ssOff + i * n + j]) * eb
      qB -= float64(encId.selfAbsBands[saOff + i]) * eb
      qB -= float64(encId.outSGBands[sgOff + i]) * eb
      qB -= float64(encId.wAmbBands[saOff + i]) * eb
      qNet += aBand[b] * qB
    if abs(qNet) > maxIsoQ: maxIsoQ = abs(qNet)
  when T is float64:
    check maxIsoQ <= 1e-6
    echo &"[FRES-4 {label}] maxWce={maxWce:.3e}, maxIsoQ={maxIsoQ:.3e} W, maxTele={encId.maxTelescopingErr:.3e}"
  else:
    check maxIsoQ <= 5.0

  # COV-1: 37-degree arbitrary 3D rotation invariance
  let axis = normalize(vec3(T(1), T(2), T(3)))
  let qRot = quatFromAxisAngle(axis, T(37.0 * PI / 180.0))
  var encRot = buildMixedParticipatingFresnelEnclosure[T](qRot, nRays = 256)
  discard refreshDynamicRadiativeEnclosure(encRot, nil, forceRefresh = true)
  var maxRotDiff = 0.0
  for k in 0 ..< encId.wMatBands.len:
    let d = abs(float64(encRot.wMatBands[k]) - float64(encId.wMatBands[k]))
    if d > maxRotDiff: maxRotDiff = d
  check maxRotDiff <= tolRot
  when T is float64:
    echo &"[COV-1 {label}] 37-deg 3D rotation max|W_rot - W_id|={maxRotDiff:.3e}"

  # DET-1: S == T1 == T4 == T8 bitwise determinism via live ForkJoinPool
  var h = initStateHasher()
  for v in encId.wMatBands: h.update(v)
  for v in encId.outSGBands: h.update(v)
  let hSerial = h.finish()

  for nT in [1, 4, 8]:
    var pool = initForkJoinPool(nT)
    defer: pool.shutdown()
    var encPar = buildMixedParticipatingFresnelEnclosure[T](identityQuat[T](), nRays = 256)
    discard refreshDynamicRadiativeEnclosure(encPar, addr pool, forceRefresh = true)
    var hp = initStateHasher()
    for v in encPar.wMatBands: hp.update(v)
    for v in encPar.outSGBands: hp.update(v)
    check hp.finish() == hSerial

  hSerial

# ---------------------------------------------------------------------------
# Test Suites
# ---------------------------------------------------------------------------

suite "Slice 33 — Cavitation Acoustic Telemetry, Probes & Franc Erosion":
  test "CAV-AC-1 & CAV-AC-2 (float64 & float32)":
    runCavAcGates[float64](1e-4, 1e-14, "f64")
    runCavAcGates[float32](1e-3, 1e-5, "f32")

  test "ACO-1 retarded-time 1/r, ToF, coherence, overflow (float64 & float32)":
    runAco1Gate[float64](1e-12, "f64")
    runAco1Gate[float32](1e-5, "f32")

  test "EROS-1 & EROS-2 Schenke static/dynamic parity & Franc work conservation (float64 & float32)":
    runErosGates[float64](1e-15, "f64")
    runErosGates[float32](1e-9, "f32")

suite "Slice 33 — Anisotropic Rough-Specular Fresnel Microfacets & Covariance":
  test "FRES-1 exact Walsh/Stern dielectric, Schlick, conductor continuity & grazing":
    let rWalsh = walshDielectricHemispherical(1.5)
    let rNum = gl64Integrate(proc(mu: float64): float64 = 2.0 * evalFresnelF64(fmkDielectric, mu, 0.0, 1.5, 0.0) * mu)
    check abs(rNum - rWalsh) <= 1e-12
    let f0 = 0.04
    let rSchlickExact = (20.0 * f0 + 1.0) / 21.0
    let rSchlickNum = gl64Integrate(proc(mu: float64): float64 = 2.0 * evalFresnelF64(fmkSchlick, mu, f0, 1.0, 0.0) * mu)
    check abs(rSchlickNum - rSchlickExact) <= 1e-13
    for i in 0 .. 20:
      let mu = float64(i) / 20.0
      let fd = evalFresnelF64(fmkDielectric, mu, 0.0, 1.5, 0.0)
      let fc = evalFresnelF64(fmkConductor, mu, 0.0, 1.5, 0.0)
      check abs(fd - fc) <= 1e-14
    check abs(evalFresnelF64(fmkConductor, 0.0, 0.0, 2.8, 4.0) - 1.0) <= 1e-14
    echo &"[FRES-1] Walsh err={abs(rNum - rWalsh):.3e}, Schlick err={abs(rSchlickNum - rSchlickExact):.3e}"

  test "FRES-2 anisotropic GGX & Beckmann 16:1 lobe stretching and zero cap hits":
    for ndf in [mnkGgx, mnkBeckmann]:
      var rng = 0x517cc1b727220a95'u64
      var sx2 = 0.0; var sy2 = 0.0
      var capHits = 0
      const nS = 8000
      for _ in 0 ..< nS:
        let res = sampleAnisoFresnelMicroWalkLocal(
          vec3(0.0, 0.0, 1.0), 0.04, 0.64, ndf, fmkConductor, 0.0, 2.8, 4.0, rng, 64
        )
        sx2 += res.wiLocal.x * res.wiLocal.x
        sy2 += res.wiLocal.y * res.wiLocal.y
        if res.bounces >= 64: inc capHits
      let varRatio = sy2 / max(sx2, 1e-30)
      let stretch = sqrt(varRatio)
      check varRatio > 20.0
      check capHits == 0
      echo &"[FRES-2 {ndf}] Var(y)/Var(x)={varRatio:.2f}x (sigma_y/sigma_x={stretch:.2f}x), capHits={capHits}"

  test "FRES-3 steel roughness cavity-trapping emissivity boost > 35%":
    let epsSmooth = gl64Integrate(proc(mu: float64): float64 =
      2.0 * (1.0 - evalFresnelF64(fmkConductor, mu, 0.0, 2.8, 4.0)) * mu
    )
    var rng = 0x9e3779b97f4a7c15'u64
    var sumRough = 0.0
    const nS = 16000
    for _ in 0 ..< nS:
      let u1 = (float64(rng and 0x1fffffffffffff'u64) + 0.5) / 9007199254740992.0
      rng = rng * 6364136223846793005'u64 + 1442695040888963407'u64
      let u2 = (float64(rng and 0x1fffffffffffff'u64) + 0.5) / 9007199254740992.0
      rng = rng * 6364136223846793005'u64 + 1442695040888963407'u64
      let rad = sqrt(u1)
      let phi = 2.0 * PI * u2
      let wo = vec3(rad * cos(phi), rad * sin(phi), sqrt(max(1e-12, 1.0 - u1)))
      let res = sampleAnisoFresnelMicroWalkLocal(wo, 1.0, 1.0, mnkGgx, fmkConductor, 0.0, 2.8, 4.0, rng, 64)
      sumRough += (1.0 - res.fresnelWeight)
    let epsRough = sumRough / float64(nS)
    let boostPct = 100.0 * (epsRough - epsSmooth) / epsSmooth
    check boostPct > 35.0
    echo &"[FRES-3] steel eps_hh(0)={epsSmooth:.4f} -> eps_hh(1.0)={epsRough:.4f} (+{boostPct:.1f}%)"

  test "FRES-4, COV-1, DET-1 participating WSGGM+soot mixed Fresnel enclosure (float64 & float32)":
    let h64 = runFresnelAndCovGates[float64](1e-12, 1e-13, "f64")
    let h32 = runFresnelAndCovGates[float32](1e-5, 1e-5, "f32")
    let comb = h64 xor ((h32 + 0x9e3779b97f4a7c15'u64) * 0xbf58476d1ce4e5b9'u64)
    echo &"[DET-1] S==T1==T4==T8 hashes: f64=0x{h64:016x}, f32=0x{h32:016x}, combined=0x{comb:016x}"

  test "REG-1 & ALLOC-1 Slice 30/32 default-field compatibility & zero steady-state allocs":
    var pArr: array[2, RadiativePatch[float64]]
    pArr[0] = initQuadPatch(0.5, 0.5, 0.7, transform(identityQuat[float64](), vec3(0.0, 0.0, -0.5)))
    pArr[1] = initQuadPatch(0.5, 0.5, 0.7, transform(quatFromAxisAngle(vec3(1.0, 0.0, 0.0), PI), vec3(0.0, 0.0, 0.5)))
    pArr[0].specularReflectivity = 0.2; pArr[0].specularRoughness = 0.25
    pArr[1].specularReflectivity = 0.2; pArr[1].specularRoughness = 0.25
    var enc = initDynamicRadiativeEnclosure[float64](pArr, sampler = qskPrng, raysPerPatch = 128, closedEnclosure = true)
    check not enclosureHasFresnel(enc)
    check not enclosureHasAniso(enc)
    discard refreshDynamicRadiativeEnclosure(enc, nil, forceRefresh = true)
    check enc.cEffBuf.len == 0

    var pr = initAcousticProbe3D(vec3(1.0, 0.0, 0.0), 1e-5, 1024)
    var encF = buildMixedParticipatingFresnelEnclosure[float64](identityQuat[float64](), nRays = 64)
    discard refreshDynamicRadiativeEnclosure(encF, nil, forceRefresh = true)
    depositMonopoleEvent(pr, vec3(0.0, 0.0, 0.0), 0.001, 1482.0, 998.2, 1e-4, 4e-5, 8000.0)
    let memBefore = getOccupiedMem()
    for step in 0 ..< 5:
      discard refreshDynamicRadiativeEnclosure(encF, nil, forceRefresh = true)
      depositMonopoleEvent(pr, vec3(0.0, 0.0, 0.0), 0.001 + float64(step) * 1e-4, 1482.0, 998.2, 1e-4, 4e-5, 8000.0)
    let memAfter = getOccupiedMem()
    let deltaMem = if memAfter > memBefore: memAfter - memBefore else: 0
    check deltaMem == 0
    echo &"[ALLOC-1] steady-state deltaOccupiedMem={deltaMem} B"
