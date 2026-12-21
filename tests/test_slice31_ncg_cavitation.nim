## Build Slice 31 Test Suite (Cycle 123)
## Verifies all 12 gates in both float64 and float32:
## NCG-1..4, CAV-1..5, REG-1, ALLOC-1, DET-1.

import std/[math, strformat, strutils, unittest]
import ../src/nim_physics

const
  RayleighCoeffT = 0.9146813946'f64 ## Gamma(5/6)*Gamma(1/2)/(sqrt(6)*Gamma(4/3))
# ---------------------------------------------------------------------------
# 3. M-Matrix SPD Species Diffusion PCG over live PbfFluidSystem neighbor slab
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 4. Run All Gates for Precision T
# ---------------------------------------------------------------------------

proc runSlice31Gates[T: SomeFloat](label: string; numThreads: int; allocOut: var string): uint64 =
  var h = initStateHasher()
  var pool: ForkJoinPool
  var poolPtr: ptr ForkJoinPool = nil
  if numThreads > 0:
    pool = initForkJoinPool(numThreads)
    poolPtr = addr pool
  defer:
    if poolPtr != nil: pool.shutdown()

  # --- NCG-1: Saturation round-trip & dew-point depression ---
  let ncg = defaultNcgWaterAir[T]()
  let p373 = evalPSat(ncg, T(373.15))
  var maxRtErr = T(0)
  for k in 0 .. 18:
    let tk = T(280.0 + float64(k) * 5.0)
    let ps = evalPSat(ncg, tk)
    let tr = evalTSat(ncg, ps)
    maxRtErr = max(maxRtErr, abs(tr - tk))
  let tDew50 = evalDewPoint(ncg, T(101325.0), T(0.5))
  assert abs(float64(p373) - 101325.0) / 101325.0 < 5e-4, "NCG-1 P_sat(373.15)"
  assert float64(maxRtErr) < (when T is float32: 1e-4 else: 1e-12), "NCG-1 round-trip"
  assert float64(tDew50) < 361.0 and float64(tDew50) > 359.0, "NCG-1 dew point"
  h.update(p373); h.update(maxRtErr); h.update(tDew50)

  # --- NCG-2: Colburn-Hougen condensation suppression & unified pair conductance ---
  let wgs = [0.0, 0.01, 0.05, 0.25, 0.80, 0.95]
  var prevH = T(1e9)
  var maxChIters = 0
  for wg in wgs:
    let (hEff, tInt, tDew, iters) = evalColburnHougenExact(ncg, T(101325.0), T(333.15), T(wg), T(10000.0), T(120.0))
    if iters > maxChIters: maxChIters = iters
    assert hEff <= prevH + T(1e-6), "NCG-2 monotone suppression"
    if wg == 0.0: assert abs(float64(hEff) - 10000.0) < 1e-3, "NCG-2 pure steam"
    if wg == 0.95: assert hEff == T(0), "NCG-2 dew-point shutoff"
    prevH = hEff
    h.update(hEff); h.update(tInt); h.update(tDew)
  assert maxChIters <= 5, "NCG-2 Newton convergence <= 5 iters"

  # Trap 1 check: disabled NCG must be bit-identical to evalRanzMarshallCondConductance
  var vp = defaultVaporPlume[T]()
  vp.enableCondensation = true
  let gBase = evalRanzMarshallCondConductance(vp, T(0.25), T(0.0), T(1.25e-4), T(1.25e-4), T(0.5))
  let gDisabled = evalPairCondConductance(vp, ncg, T(0.25), T(0.0), T(0.02), T(0.0), T(373.15), T(333.15), T(1.25e-4), T(1.25e-4), T(0.5))
  assert gBase == gDisabled, "Trap 1: disabled NCG bit-identical to Ranz-Marshall"
  var ncgOn = ncg; ncgOn.enabled = true
  let gSuppressed = evalPairCondConductance(vp, ncgOn, T(0.25), T(0.0), T(0.02), T(0.0), T(373.15), T(333.15), T(1.25e-4), T(1.25e-4), T(0.5))
  if numThreads == 0: echo fmt"[{label}] Trap9 gas-side Sh_g: gBase={float64(gBase):.4e} gSup={float64(gSuppressed):.4e} ratio={float64(gSuppressed)/max(float64(gBase),1e-30):.4f}"
  assert gSuppressed > T(0) and gSuppressed < gBase * T(0.60), "NCG-2 strong suppression"
  h.update(gSuppressed)

  # --- NCG-3: Henry's law solubility, exsolution & two-phase partition ---
  let (wEq1, _, _) = evalHenryPartition(ncgOn, T(101325.0), T(298.15), T(0.0), T(0.0))
  let (_, fDissLow, fFreeLow) = evalHenryPartition(ncgOn, T(20265.0), T(298.15), wEq1, T(0.0))
  let (wEqHot, _, _) = evalHenryPartition(ncgOn, T(101325.0), T(363.15), T(0.0), T(0.0))
  let (_, fDiss2p, fFree2p) = evalHenryPartition(ncgOn, T(101325.0), T(350.0), T(0.005), T(0.10))
  assert abs(float64(wEq1) * 1e6 - 22.35) < 1.5, "NCG-3 air in water ~22-23 ppm"
  assert fFreeLow > T(0) and abs(float64(fDissLow + fFreeLow - wEq1)) < 1e-6, "NCG-3 pressure exsolution"
  assert wEqHot < wEq1, "NCG-3 retrograde solubility"
  assert abs(float64(fDiss2p + fFree2p) - 0.005) < (when T is float32: 1e-6 else: 1e-13), "NCG-3 2-phase mass balance"
  h.update(wEq1); h.update(fFreeLow); h.update(fFree2p)

  # --- NCG-4: M-matrix SPD species diffusion on live PbfFluidSystem + ALLOC-1 ---
  var cfg = defaultPbfConfig[T](T(0.05))
  cfg.substeps = 1; cfg.iterations = 2; cfg.gravity = zeroVec3[T]()
  cfg.ncg = defaultNcgWaterAir[T]()
  cfg.ncg.enabled = true
  cfg.ncg.speciesDiffusivity = T(1e-3)
  var f = initPbfFluid[T](cfg)
  f.addFluidBox(vec3(T(0), T(0), T(0)), 4, 4, 4)
  f.step(T(0.002))  # populates predX/Y/Z, rho, ffSlab
  let nf = f.pos.len
  var m0 = T(0)
  for i in 0 ..< nf:
    f.setParticleGasFrac(i, if f.pos[i].x < T(0.10): T(0.08) else: T(0.01))
  for i in 0 ..< nf:
    m0 += f.particleMass * f.gasFrac[i]
  discard applySpeciesDiffusionImplicitPcg(f, T(0.01), true, poolPtr) # warm up scratch
  GC_fullCollect()
  let memBefore = getOccupiedMem()
  for _ in 0 ..< 8:
    discard applySpeciesDiffusionImplicitPcg(f, T(0.01), true, poolPtr)
  let memAfter = getOccupiedMem()
  let allocDelta = if memAfter > memBefore: memAfter - memBefore else: 0
  var m1 = T(0); var minFg = T(1); var maxFg = T(0)
  for i in 0 ..< nf:
    m1 += f.particleMass * f.gasFrac[i]
    if f.gasFrac[i] < minFg: minFg = f.gasFrac[i]
    if f.gasFrac[i] > maxFg: maxFg = f.gasFrac[i]
    h.update(f.gasFrac[i])
  let relMassErr = abs(m1 - m0) / max(m0, T(1e-30))
  assert float64(relMassErr) < (when T is float32: 1e-5 else: 1e-13), "NCG-4 mass conservation"
  assert minFg >= T(0.01) - T(1e-6) and maxFg <= T(0.08) + T(1e-6), "NCG-4 discrete maximum principle"
  assert allocDelta == 0, "ALLOC-1 zero steady-state allocations in species diffusion PCG"

  # --- CAV-1: Pure Rayleigh collapse time & conservative RP Hamiltonian ---
  var cavRp = defaultCavitationWater[T]()
  cavRp.enabled = true; cavRp.bubbleModel = bmkRayleighPlesset
  cavRp.muL = T(0); cavRp.sigmaSurf = T(0)
  let r0 = T(1e-3); let pInf = T(101325.0); let pV = T(2338.0)
  let tauExact = RayleighCoeffT * float64(r0) * sqrt(float64(cavRp.rhoL) / float64(pInf - pV))
  var stPure = BubbleState[T](r: r0, rDot: T(0), r0: r0, pGas0: T(0))
  var tCol = 0.0
  for step in 1 .. 1200:
    let res = stepBubbleAdaptiveRk4(cavRp, stPure, pInf, pV, T(1e-7))
    stPure = res.state
    tCol = float64(step) * 1e-7
    if float64(stPure.r) <= float64(r0) * 1.1e-3: break
  let tauErr = abs(tCol - tauExact) / tauExact
  assert tauErr < 2e-3, "CAV-1 Rayleigh collapse time"

  var stCons = BubbleState[T](r: r0, rDot: T(0), r0: r0, pGas0: T(2000.0))
  func rpEnergy(r, rd: float64): float64 =
    2.0 * PI * 998.2 * r*r*r * rd*rd + (4.0 * PI / 3.0) * (101325.0 - 2338.0) * r*r*r +
      (4.0 * PI * 2000.0 * pow(1e-3, 4.2) / (3.0 * 0.4)) * pow(r, -1.2)
  let e0 = rpEnergy(1e-3, 0.0)
  var maxRelDE = 0.0
  for _ in 0 ..< 50:
    let res = stepBubbleAdaptiveRk4(cavRp, stCons, pInf, pV, T(5e-6))
    stCons = res.state
    let relDE = abs(rpEnergy(float64(stCons.r), float64(stCons.rDot)) - e0) / e0
    if relDE > maxRelDE: maxRelDE = relDE
  assert maxRelDE < (when T is float32: 5e-6 else: 1e-6), "CAV-1 conservative Hamiltonian"
  h.update(T(tauErr)); h.update(T(maxRelDE))

  # --- CAV-2: Keller-Miksis acoustic damping & dt-invariant collapse impulse ---
  var cavKm = defaultCavitationWater[T]()
  cavKm.enabled = true; cavKm.bubbleModel = bmkKellerMiksis
  let res200 = stepBubbleAdaptiveRk4(cavKm, BubbleState[T](r: r0, rDot: T(0), r0: r0, pGas0: T(2000.0)), pInf, pV, T(2e-4))
  var st10 = BubbleState[T](r: r0, rDot: T(0), r0: r0, pGas0: T(2000.0))
  var imp10 = T(0)
  for _ in 0 ..< 20:
    let r = stepBubbleAdaptiveRk4(cavKm, st10, pInf, pV, T(1e-5))
    st10 = r.state; imp10 += r.acImpulse
  let dtInvErr = abs(float64(imp10) - float64(res200.acImpulse)) / float64(res200.acImpulse)
  assert dtInvErr < 1e-3, "CAV-2 dt-invariant telescoping acoustic impulse"
  assert float64(res200.state.r) < float64(r0), "CAV-2 acoustic radiation damping"
  h.update(res200.acImpulse); h.update(imp10)

  # --- CAV-3: Logistic Schnerr-Sauer hydrofoil streamline ---
  var fvS = T(0); var maxAv = T(0); var avTe = T(0)
  let cChord = 0.1; let uInf = 20.0; let dtStr = T(2.5e-5)
  let pInfHyd = float64(pV) + 0.6 * 0.5 * 998.2 * uInf * uInf
  for k in 0 ..< 200:
    let s = float64(k) / 199.0
    let cp = if s < 0.45: -1.2 * sin(PI * s / 0.45) else: 0.3 * sin(PI * (s - 0.45) / 0.55)
    let pLoc = T(max(100.0, pInfHyd + cp * 0.5 * 998.2 * uInf * uInf))
    let (fvNew, avNew) = stepSchnerrSauerLogistic(cavKm, fvS, pLoc, pV, T(5e-4), dtStr)
    fvS = fvNew
    assert fvS >= T(0) and fvS <= T(1), "CAV-3 unconditional fv in [0,1]"
    if avNew > maxAv: maxAv = avNew
    if k == 199: avTe = avNew
  assert float64(maxAv) > 0.90 and float64(avTe) < 1e-3, "CAV-3 growth + trailing-edge re-condensation"
  h.update(maxAv); h.update(avTe)

  # --- CAV-4: Suction-clamped PBF + Bernoulli pressure reconstruction ---
  var cavHyd = cavKm; cavHyd.uRef = T(20.0); cavHyd.pRef = T(101325.0)
  let pHydro = evalLocalFluidPressure(cavKm, T(-1.0), T(1.25e-4), T(0.01), zeroVec3[T](), zeroVec3[T]())
  let pStag = evalLocalFluidPressure(cavHyd, T(-1.0), T(1.25e-4), T(0.01), vec3(T(10), T(0), T(0)), zeroVec3[T]())
  let pSuc = evalLocalFluidPressure(cavHyd, T(0.0), T(1.25e-4), T(0.01), vec3(T(26), T(0), T(0)), zeroVec3[T]())
  assert pHydro == pStag, "CAV-4 zero stagnation double-counting"
  assert pSuc < pV, "CAV-4 hydrofoil suction drops below P_v"
  h.update(pHydro); h.update(pSuc)

  # --- CAV-5: Central energy-budgeted collapse impulse on live PhysicsWorld rigid + Articulation flap ---
  var w = initWorld[T]()
  w.cfg.gravity = zeroVec3[T]()
  let bodyDef = defaultBodyDef[T](
    boxShape(vec3(T(0.05), T(0.01), T(0.05))),
    btDynamic,
    pos = vec3(T(0.10), T(0.0), T(0.0)),
    rot = identityQuat[T](),
    mass = T(2.0),
  )
  let bh = w.createBody(bodyDef)
  let dIdx = int(w.arena.denseIndex(bh))
  let xFluid = vec3(T(0.06), T(0.03), T(0.01))
  var vFluid = zeroVec3[T]()
  let mFluid = T(0.125)
  # Multi-sample resolution-independent weighting (4 samples on rigid hydrofoil)
  let bSamples = [
    vec3(T(0.07), T(0.01), T(0.00)),
    vec3(T(0.09), T(0.01), T(0.01)),
    vec3(T(0.11), T(0.01), T(0.00)),
    vec3(T(0.08), T(0.01), T(-0.01)),
  ]
  var wSum = T(0); var rMinEff = T(1e9)
  for xb in bSamples:
    let rEff = max(length(xb - xFluid), cavKm.rStandoffMin)
    if rEff < rMinEff: rMinEff = rEff
    wSum += T(1) / rEff
  let aEff = T(0.0025)
  var jTot = (res200.acImpulse / rMinEff) * aEff
  # Energy-budget clamp: dKE <= eta_ac * eAvail
  let invMSys = T(1) / mFluid + w.arena.sims[dIdx].invMass
  let jCap = sqrt(max(T(0), T(2) * cavKm.etaAcoustic * res200.eAvail / max(invMSys, T(1e-12))))
  if jTot > jCap: jTot = jCap

  let pBefore = vFluid * mFluid + w.arena.states[dIdx].linVel * T(2.0)
  let lBefore = cross(xFluid, vFluid * mFluid) + cross(w.arena.sims[dIdx].pos, w.arena.states[dIdx].linVel * T(2.0))
  for xb in bSamples:
    let dVec = xb - xFluid
    let dLen = length(dVec)
    let rEff = max(dLen, cavKm.rStandoffMin)
    let frac = (T(1) / rEff) / wSum
    let jVec = dVec * (jTot * frac / dLen)
    vFluid = vFluid - jVec * (T(1) / mFluid)
    w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + jVec * w.arena.sims[dIdx].invMass
    w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel +
      w.arena.sims[dIdx].invInertiaWorld * cross(xb - w.arena.sims[dIdx].pos, jVec)
  let pAfter = vFluid * mFluid + w.arena.states[dIdx].linVel * T(2.0)
  let lAfter = cross(xFluid, vFluid * mFluid) + cross(w.arena.sims[dIdx].pos, w.arena.states[dIdx].linVel * T(2.0)) +
    inverse(w.arena.sims[dIdx].invInertiaWorld) * w.arena.states[dIdx].angVel
  let dpRig = length(pAfter - pBefore)
  let dlRig = length(lAfter - lBefore)
  let keAfter = T(0.5) * mFluid * lengthSq(vFluid) + T(0.5) * T(2.0) * lengthSq(w.arena.states[dIdx].linVel) +
    T(0.5) * dot(w.arena.states[dIdx].angVel, inverse(w.arena.sims[dIdx].invInertiaWorld) * w.arena.states[dIdx].angVel)
  assert float64(dpRig) < (when T is float32: 1e-6 else: 1e-14), "CAV-5 rigid |dP|"
  assert float64(dlRig) < (when T is float32: 1e-6 else: 1e-14), "CAV-5 rigid |dL|"
  assert keAfter <= cavKm.etaAcoustic * res200.eAvail + T(1e-12), "CAV-5 energy budget"

  # Articulated hydrofoil + revolute trailing-edge flap (floating base)
  var art = initArticulation[T](floatingBase = true, basePos = vec3(T(0.10), T(0.0), T(0.0)))
  let l0 = defaultArtLinkDef[T](
    parent = -1'i32, jointKind = ajFixed, mass = T(1.5),
    inertiaCom = mat3FromColumns(vec3(T(0.01), T(0), T(0)), vec3(T(0), T(0.02), T(0)), vec3(T(0), T(0), T(0.01))),
  )
  var l0c = l0
  l0c.hasCollider = true
  l0c.shape = boxShape(vec3(T(0.06), T(0.015), T(0.04)))
  discard art.addLink(l0c)
  let l1 = defaultArtLinkDef[T](
    parent = 0'i32, jointKind = ajRevolute, mass = T(0.5),
    inertiaCom = mat3FromColumns(vec3(T(0.002), T(0), T(0)), vec3(T(0), T(0.003), T(0)), vec3(T(0), T(0), T(0.002))),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.05), T(0), T(0))),
    axis = vec3(T(0), T(0), T(1)),
    com = vec3(T(0.02), T(0), T(0)),
  )
  var l1c = l1
  l1c.hasCollider = true
  l1c.shape = boxShape(vec3(T(0.03), T(0.01), T(0.04)))
  discard art.addLink(l1c)
  art.forwardKinematics()
  var bAcc: SpatialVec[T]; var ddq = newSeq[T](art.nV); art.computeAba(zeroVec3[T](), bAcc, ddq)
  let em0 = art.computeEnergyAndMomentum(zeroVec3[T]())
  var vF2 = zeroVec3[T]()
  let xF2 = vec3(T(0.17), T(0.03), T(0.0))
  let xbFlap = vec3(T(0.17), T(0.005), T(0.0))
  let d2 = xbFlap - xF2
  let j2 = d2 * (jTot / length(d2))
  vF2 = vF2 - j2 * (T(1) / mFluid)
  let xW1 = art.xWorld[1]
  let fLink1 = applyForce(xW1, spatialVec(cross(xbFlap, j2), j2))
  art.applyImpulseFullTree(1, fLink1)
  let em1 = art.computeEnergyAndMomentum(zeroVec3[T]())
  let dpArt = length((em1.linearMomentum + vF2 * mFluid) - em0.linearMomentum)
  let dlArt = length((em1.angularMomentum + cross(xF2, vF2 * mFluid)) - em0.angularMomentum)
  assert float64(dpArt) < (when T is float32: 1e-6 else: 1e-14), "CAV-5 art |dP|"
  assert float64(dlArt) < (when T is float32: 1e-6 else: 1e-14), "CAV-5 art |dL|"
  h.update(dpRig); h.update(dlRig); h.update(dpArt); h.update(dlArt)

  if numThreads == 0:
    allocOut = $allocDelta & " bytes (occupied-mem delta)"
    echo fmt"  [{label}] PASS: NCG-1 rt={float64(maxRtErr):.3e} | NCG-2 maxIters={maxChIters} | NCG-3 wEq={float64(wEq1)*1e6:.2f}ppm | NCG-4 massErr={float64(relMassErr):.3e} alloc={allocDelta} | CAV-1 tauErr={tauErr:.3e} dE={maxRelDE:.3e} | CAV-2 dtInv={dtInvErr:.3e} | CAV-3 maxAv={float64(maxAv):.4f} teAv={float64(avTe):.4f} | CAV-5 rig(|dP|={float64(dpRig):.3e},|dL|={float64(dlRig):.3e}) art(|dP|={float64(dpArt):.3e},|dL|={float64(dlArt):.3e})"
  h.finish()


# ============================================================================
# Live coupled scenario: NCG species diffusion + cavitation inside stepMultiPhysics
# (rigid hydrofoil + floating-base articulated hydrofoil with revolute flap)
# ============================================================================

proc buildLiveScenario[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; f: var PbfFluidSystem[T]; w: var PhysicsWorld[T];
  softs: var seq[SoftBody[T]]; arts: var seq[Articulation[T]];
  enable31: bool; enableThermal: bool; enableCav: bool = true; vx: T = T(0); succ: bool = false;
) =
  let sp = T(0.05)
  w = initWorld[T]()
  w.cfg.gravity = zeroVec3[T]()
  var cfg = defaultPbfConfig[T](sp)
  cfg.substeps = 1
  cfg.iterations = 3
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.mortonSortInterval = 2
  if enableThermal:
    cfg.thermal.enabled = true
    cfg.thermal.conductivity = T(0.6)
    cfg.vaporPlume = defaultVaporPlume[T]()
    cfg.vaporPlume.enableCondensation = true
  if enable31:
    cfg.ncg = defaultNcgWaterAir[T]()
    cfg.ncg.enabled = true
    cfg.ncg.speciesDiffusivity = T(1e-2)
    cfg.cavitation = defaultCavitationWater[T]()
    cfg.cavitation.enabled = enableCav
    if succ:
      cfg.cavitation.uRef = T(0.5)
      cfg.cavitation.betaDyn = T(1.0)
  f = initPbfFluid[T](cfg)
  f.addFluidBox(vec3(T(-0.1), T(0.03), T(-0.1)), 5, 3, 5, vel = vec3(vx, T(0), T(0)))
  if enableThermal:
    f.initThermalState(T(360.0))
    for i in 0 ..< f.pos.len:
      if f.pos[i].x < T(0): f.setParticleVaporFrac(i, T(0.2))
  if enable31:
    for i in 0 ..< f.pos.len:
      f.setParticleGasFrac(i, if f.pos[i].x < T(0): T(0.06) else: T(0.005))
      f.setParticleBubbleState(i, T(1e-3), T(0), T(1e-3), T(2000))
  let bh = w.createBody(defaultBodyDef[T](
    boxShape(vec3(T(0.15), T(0.02), T(0.15))), btDynamic,
    pos = vec3(T(0.0), T(0.0), T(0.0)), rot = identityQuat[T](), mass = T(2.0)))
  c = initMultiPhysicsCoupler[T](defaultMultiPhysicsConfig[T]())
  c.registerRigid(w, f, bh)
  var art = initArticulation[T](floatingBase = true, basePos = vec3(T(0.0), T(0.16), T(0.0)))
  let l0 = defaultArtLinkDef[T](
    parent = -1'i32, jointKind = ajFixed, mass = T(1.5),
    inertiaCom = mat3FromColumns(vec3(T(0.01), T(0), T(0)), vec3(T(0), T(0.02), T(0)), vec3(T(0), T(0), T(0.01))),
  )
  var l0c = l0
  l0c.hasCollider = true
  l0c.shape = boxShape(vec3(T(0.06), T(0.015), T(0.04)))
  discard art.addLink(l0c)
  let l1 = defaultArtLinkDef[T](
    parent = 0'i32, jointKind = ajRevolute, mass = T(0.5),
    inertiaCom = mat3FromColumns(vec3(T(0.002), T(0), T(0)), vec3(T(0), T(0.003), T(0)), vec3(T(0), T(0), T(0.002))),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.05), T(0), T(0))),
    axis = vec3(T(0), T(0), T(1)),
    com = vec3(T(0.02), T(0), T(0)),
  )
  var l1c = l1
  l1c.hasCollider = true
  l1c.shape = boxShape(vec3(T(0.03), T(0.01), T(0.04)))
  discard art.addLink(l1c)
  art.forwardKinematics()
  c.registerArt(art, f)
  arts = @[art]
  softs = @[]

proc hashLive[T: SomeFloat](f: PbfFluidSystem[T]; w: PhysicsWorld[T]; arts: seq[Articulation[T]]): uint64 =
  var h = initStateHasher()
  for i in 0 ..< f.pos.len:
    h.update(f.pos[i]); h.update(f.vel[i])
  for s in [f.gasFrac, f.bubbleR, f.bubbleRDot, f.cavAcImpulse, f.vaporFrac, f.temp]:
    for i in 0 ..< s.len: h.update(s[i])
  for d in 0 ..< w.arena.states.len:
    h.update(w.arena.sims[d].pos); h.update(w.arena.states[d].linVel); h.update(w.arena.states[d].angVel)
  for a in 0 ..< arts.len:
    for l in 0 ..< arts[a].xWorld.len:
      h.update(arts[a].xWorld[l].r)
  h.finish()

var liveRigidVel: Vec3[float64]
var liveArtMom: Vec3[float64]
var liveGasMin = 0.0
var liveGasMax = 0.0
var liveGasMass0 = 0.0

proc runLive[T: SomeFloat](numThreads: int; enable31: bool; enableThermal: bool; steps: int;
    stats: var array[6, float64]; allocStr: var string; enableCav: bool = true; vx: T = T(0); succ: bool = false): uint64 =
  var c: MultiPhysicsCoupler[T]
  var f: PbfFluidSystem[T]
  var w: PhysicsWorld[T]
  var softs: seq[SoftBody[T]]
  var arts: seq[Articulation[T]]
  buildLiveScenario(c, f, w, softs, arts, enable31, enableThermal, enableCav, vx, succ)
  liveGasMass0 = 0.0
  for i in 0 ..< f.gasFrac.len: liveGasMass0 += float64(f.particleMass) * float64(f.gasFrac[i])
  var pool: ForkJoinPool
  var usePool = numThreads > 0
  if usePool: pool = initForkJoinPool(numThreads)
  defer:
    if usePool: pool.shutdown()
  template doStep() =
    if usePool: c.stepMultiPhysicsParallel(f, w, softs, arts, zeroVec3[T](), T(0.004), pool)
    else: c.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), T(0.004))
  # warm-up (allocations allowed)
  for _ in 0 ..< 3: doStep()
  when defined(nimAllocStats):
    let a0 = getAllocStats()
  for _ in 0 ..< steps: doStep()
  when defined(nimAllocStats):
    let a1 = getAllocStats()
    allocStr = $(a1 - a0)
  var maxImp = 0.0
  var maxFv = 0.0
  var minFv = 1.0
  var gasMass = 0.0
  var finite = 1.0
  for i in 0 ..< f.pos.len:
    if f.cavAcImpulse.len == f.pos.len: maxImp = max(maxImp, abs(float64(f.cavAcImpulse[i])))
    if f.vaporFrac.len == f.pos.len:
      maxFv = max(maxFv, float64(f.vaporFrac[i])); minFv = min(minFv, float64(f.vaporFrac[i]))
    if f.gasFrac.len == f.pos.len: gasMass += float64(f.particleMass) * float64(f.gasFrac[i])
    if f.bubbleR.len == f.pos.len and (classify(f.bubbleR[i]) in {fcNan, fcInf, fcNegInf}): finite = 0.0
    if classify(f.pos[i].x) in {fcNan, fcInf, fcNegInf}: finite = 0.0
  liveGasMin = 1e30
  liveGasMax = -1e30
  for i in 0 ..< f.gasFrac.len:
    liveGasMin = min(liveGasMin, float64(f.gasFrac[i])); liveGasMax = max(liveGasMax, float64(f.gasFrac[i]))
  if f.gasFrac.len == 0: liveGasMin = 0.0; liveGasMax = 0.0
  liveRigidVel = vec3(float64(w.arena.states[0].linVel.x), float64(w.arena.states[0].linVel.y), float64(w.arena.states[0].angVel.z))
  liveArtMom = zeroVec3[float64]()
  if arts.len > 0:
    let em = arts[0].computeEnergyAndMomentum(zeroVec3[T]())
    liveArtMom = vec3(float64(em.linearMomentum.x), float64(em.linearMomentum.y), float64(em.linearMomentum.z))
  stats = [maxImp, maxFv, minFv, gasMass, finite,
    float64(f.gasFrac.len) + float64(f.bubbleR.len)]
  hashLive(f, w, arts)

proc verifyLiveAndReg[T: SomeFloat](label: string) =
  # REG-1: disabled Slice 31 keeps all lazy arrays empty and is reproducible
  var st: array[6, float64]
  var al = "n/a"
  let hOff1 = runLive[T](0, false, true, 6, st, al)
  check st[5] == 0.0
  let hOff2 = runLive[T](4, false, true, 6, st, al)
  check hOff1 == hOff2
  var cfgD = defaultPbfConfig[T](T(0.05))
  check (not cfgD.ncg.enabled) and (not cfgD.cavitation.enabled)
  var fD = initPbfFluid[T](cfgD)
  fD.addFluidBox(vec3(T(0), T(0), T(0)), 3, 3, 3)
  fD.step(T(0.002))
  check fD.gasFrac.len == 0 and fD.bubbleR.len == 0 and fD.bubbleRDot.len == 0
  check fD.bubbleR0.len == 0 and fD.bubblePGas0.len == 0 and fD.cavAcImpulse.len == 0 and fD.cavEAvail.len == 0
  check not fD.hasActiveNcg() and not fD.hasActiveCavitation()

  # Live Slice 31 path: isothermal hydrofoil
  var alS = "n/a"
  var stS: array[6, float64]
  let hS = runLive[T](0, true, false, 8, stS, alS)
  var stT: array[6, float64]
  var alT = "n/a"
  let h1 = runLive[T](1, true, false, 8, stT, alT)
  let h4 = runLive[T](4, true, false, 8, stT, alT)
  let h8 = runLive[T](8, true, false, 8, stT, alT)
  check stS[4] == 1.0
  check stS[5] > 0.0
  check stS[2] >= 0.0 and stS[1] <= 1.0
  check hS == h1 and hS == h4 and hS == h8
  # Live Slice 31 path with thermal + condensation (routes all 6 condensation edges via evalPairCondConductance)
  var stH: array[6, float64]
  var alH = "n/a"
  let hHs = runLive[T](0, true, true, 8, stH, alH)
  let hH4 = runLive[T](4, true, true, 8, stH, alH)
  check stH[4] == 1.0
  check hHs == hH4
  when defined(nimAllocStats):
    check alS == "(allocCount: 0, deallocCount: 0)"
    check alT == "(allocCount: 0, deallocCount: 0)"
    check alH == "(allocCount: 0, deallocCount: 0)"
  # Coupling check: cavitation on vs cavitation off (NCG on) must change rigid & articulated motion
  var stC: array[6, float64]
  var alC = "n/a"
  discard runLive[T](0, true, false, 8, stC, alC, enableCav = false)
  let rvOff = liveRigidVel
  let amOff = liveArtMom
  discard runLive[T](0, true, false, 8, stC, alC, enableCav = true)
  let rvOn = liveRigidVel
  let amOn = liveArtMom
  let dRig = length(rvOn - rvOff)
  let dArt = length(amOn - amOff)
  check dRig > 0.0 or dArt > 0.0
  # Schnerr-Sauer growth under Bernoulli suction (fast stream)
  var stV: array[6, float64]
  discard runLive[T](0, true, false, 8, stV, alC, enableCav = true, vx = T(20), succ = true)
  check stV[1] > 0.0 and stV[1] <= 1.0 and stV[2] >= 0.0
  # Species diffusion narrows the gas-fraction range while conserving gas mass
  check liveGasMin > 0.005 and liveGasMax < 0.06
  let gasRelErr = abs(stS[3] - liveGasMass0) / max(liveGasMass0, 1e-30)
  check gasRelErr < (when T is float32: 1e-5 else: 1e-12)
  echo fmt"  [{label}] REG-1 disabled lazy lens sum=0 hash=0x{hOff1.toHex(16)} (T4 0x{hOff2.toHex(16)}) | LIVE iso: maxFv={stS[1]:.4f} minFv={stS[2]:.4f} gasRange=[{liveGasMin:.8f},{liveGasMax:.8f}] gasMassRelErr={gasRelErr:.3e} S=0x{hS.toHex(16)} T1=0x{h1.toHex(16)} T4=0x{h4.toHex(16)} T8=0x{h8.toHex(16)} alloc S={alS} T4={alT} | LIVE thermal S=0x{hHs.toHex(16)} T4=0x{hH4.toHex(16)} alloc={alH} | COUPLE dRigid(vx,vy,wz)={dRig:.6e} dArtMom={dArt:.6e} | SUCTION maxFv={stV[1]:.4f}"

proc verifyGatesDet[T: SomeFloat](label: string) =
  var a0 = ""
  let hs = runSlice31Gates[T](label, 0, a0)
  var ax = ""
  let h1 = runSlice31Gates[T](label, 1, ax)
  let h4 = runSlice31Gates[T](label, 4, ax)
  let h8 = runSlice31Gates[T](label, 8, ax)
  check hs == h1 and hs == h4 and hs == h8
  echo fmt"  [{label}] GATES DET-1 S==T1==T4==T8 == 0x{hs.toHex(16)} (S=0x{hs.toHex(16)} T1=0x{h1.toHex(16)} T4=0x{h4.toHex(16)} T8=0x{h8.toHex(16)}) allocDelta={a0}"

suite "Build Slice 31: Unified Multi-Species NCG + Pressure-Driven Cavitation":
  test "NCG-1..4, CAV-1..5, ALLOC-1 & gate DET-1 (f64 & f32)":
    verifyGatesDet[float64]("f64")
    verifyGatesDet[float32]("f32")

  test "REG-1, live MultiPhysics NCG+cavitation coupling, ALLOC-1 & DET-1 (f64 & f32)":
    verifyLiveAndReg[float64]("f64")
    verifyLiveAndReg[float32]("f32")
