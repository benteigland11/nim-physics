## Build Slice 29 Test Suite (Cycle 115)
## Verifies all 9 gates in both float64 and float32:
## BOIL-1, BOIL-2, PLUME-1, PLUME-2, COND-1, OPT-1, REG-1, ALLOC-1, DET-1.

import std/[math, strformat, strutils, unittest]
import ../src/nim_physics

# ============================================================================
# Helper: 1D Neumann-Stefan Vaporization Front (BOIL-1)
# ============================================================================

proc solveStefanLambda(ste: float64): float64 =
  ## Solves lambda * exp(lambda^2) * erf(lambda) = Ste / sqrt(pi) via Newton-bisection.
  let rhs = ste / sqrt(PI)
  var lo = 0.0
  var hi = 5.0
  for _ in 0 ..< 80:
    let mid = 0.5 * (lo + hi)
    let f = mid * exp(mid * mid) * erf(mid) - rhs
    if f < 0.0: lo = mid else: hi = mid
  0.5 * (lo + hi)

proc runNeumannStefan1D[T: SomeFloat](): float64 =
  ## 1D finite-volume enthalpy-method verification against exact Neumann-Stefan similarity solution.
  ## Vaporizing slab [0, L] initially saturated liquid at T_sat, wall at x=0 held at T_w = T_sat + 50 K.
  const nCells = 200
  let L = 0.02 # 20 mm
  let dx = L / float64(nCells)
  let rho = 1.0 # normalized vapor density for 1D conduction-controlled Stefan front
  let cpV = 2000.0
  let kV = 0.04
  let alphaV = kV / (rho * cpV)
  let lv = 2.0e5
  let tSat = 373.15
  let dTw = 50.0
  let tWall = tSat + dTw
  let ste = cpV * dTw / lv
  let lam = solveStefanLambda(ste)

  var tp = defaultThermalPhase[T]()
  tp.enabled = true
  tp.conductivity = T(kV)
  tp.specificHeat = T(cpV)
  tp.latentHeatVap = T(lv)
  tp.tBoilLo = T(tSat)
  tp.tBoilHi = T(tSat + 1e-4)
  tp.specificHeatVapor = T(cpV)
  tp.conductivityVapor = T(kV)

  var h = newSeq[T](nCells)
  let hSat = enthalpyFromTemp3Phase(tp, T(tSat), T(0))
  for i in 0 ..< nCells: h[i] = hSat

  # Explicit conservative FV with stable Fourier number Fo = 0.25
  let dt = 0.25 * dx * dx / alphaV
  let tEnd = 0.08
  let nSteps = int(round(tEnd / dt))
  var hNext = newSeq[T](nCells)
  for _ in 0 ..< nSteps:
    for i in 0 ..< nCells:
      let ti = float64(evalEnthalpyState3Phase(tp, h[i]).temp)
      let qLeft = if i == 0: kV * (tWall - ti) / (0.5 * dx)
                  else: kV * (float64(evalEnthalpyState3Phase(tp, h[i - 1]).temp) - ti) / dx
      let qRight = if i == nCells - 1: 0.0
                   else: kV * (float64(evalEnthalpyState3Phase(tp, h[i + 1]).temp) - ti) / dx
      hNext[i] = h[i] + T((dt / (rho * dx)) * (qLeft + qRight))
    for i in 0 ..< nCells: h[i] = hNext[i]

  # Front location x_s = sum_i fv_i * dx
  var xNum = 0.0
  for i in 0 ..< nCells:
    xNum += float64(evalEnthalpyState3Phase(tp, h[i]).vaporFrac) * dx
  let tActual = float64(nSteps) * dt
  let xExact = 2.0 * lam * sqrt(alphaV * tActual)
  abs(xNum - xExact) / xExact

# ============================================================================
# Helper: BOIL-1
# ============================================================================

proc verifyBoil1[T: SomeFloat](label: string) =
  var tp = defaultThermalPhase[T]()
  tp.enabled = true
  tp.conductivity = T(0.679)
  tp.specificHeat = T(4216.0)
  tp.latentHeat = T(333500.0)
  tp.tSolidus = T(272.15)
  tp.tLiquidus = T(274.15)
  tp.latentHeatVap = T(2.257e6)
  tp.tBoilLo = T(373.15)
  tp.tBoilHi = T(373.65)
  tp.specificHeatVapor = T(2080.0)
  tp.conductivityVapor = T(0.025)

  # Strict monotonicity across all 3 phases + exact round-trip
  var prevH = T(-1e30)
  for k in 0 .. 200:
    let temp = T(250.0 + float64(k) * 1.0)
    let h = enthalpyFromTemp3Phase(tp, temp)
    check h > prevH
    prevH = h
    let st = evalEnthalpyState3Phase(tp, h)
    check abs(float64(st.temp) - float64(temp)) < (when T is float32: 2e-3 else: 1e-9)
    check st.dH_dT > T(0)
    if temp < tp.tSolidus:
      check st.liquidFrac == T(0) and st.vaporFrac == T(0)
    elif temp > tp.tLiquidus and temp < tp.tBoilLo:
      check st.liquidFrac == T(1) and st.vaporFrac == T(0)
    elif temp > tp.tBoilHi:
      check st.liquidFrac == T(0) and st.vaporFrac == T(1)

  # Vapor fraction seeding inside boiling band
  let hSeed = enthalpyFromTemp3Phase(tp, tp.tBoilLo, T(0.35))
  let stSeed = evalEnthalpyState3Phase(tp, hSeed)
  check abs(float64(stSeed.vaporFrac) - 0.35) < (when T is float32: 1e-4 else: 1e-12)
  check abs(float64(stSeed.liquidFrac + stSeed.vaporFrac) - 1.0) < (when T is float32: 1e-5 else: 1e-12)
  check evalPhaseConductivity3Phase(tp, T(0)) == tp.conductivity
  check abs(float64(evalPhaseConductivity3Phase(tp, T(1))) - float64(tp.conductivityVapor)) < 1e-6

  # 1D Neumann-Stefan vaporization front
  let stefanErr = runNeumannStefan1D[T]()
  check stefanErr < 0.005

  # C0 Nukiyama water @ 1 atm landmarks
  let boil = waterAtmNukiyamaBoiling[T]()
  check abs(boil.qChf64 / 1e6 - 1.1078) < 0.002
  check abs(boil.dTChf64 - 19.90) < 0.10
  check abs(boil.qMin64 / 1e3 - 19.016) < 0.05
  check abs(boil.dTLeid64 - 85.94) < 0.10

  # C0 continuity at CHF & Leidenfrost + strictly positive majorant in transition regime
  let epsT = when T is float32: T(1e-4) else: T(1e-9)
  let c0Tol = when T is float32: 1e-4 else: 1e-7
  let (qChfL, _, rChfL) = evalNukiyamaFluxAndMajorant(boil, boil.tSat + T(boil.dTChf64) - epsT)
  let (qChfR, _, rChfR) = evalNukiyamaFluxAndMajorant(boil, boil.tSat + T(boil.dTChf64) + epsT)
  let jumpChf = abs(float64(qChfL) - float64(qChfR)) / boil.qChf64
  check rChfL == brNucleate and rChfR == brTransition
  check jumpChf < c0Tol

  let (qMinL, hTrans, rMinL) = evalNukiyamaFluxAndMajorant(boil, boil.tSat + T(boil.dTLeid64) - epsT)
  let (qMinR, hFilm, rMinR) = evalNukiyamaFluxAndMajorant(boil, boil.tSat + T(boil.dTLeid64) + epsT)
  let jumpLeid = abs(float64(qMinL) - float64(qMinR)) / boil.qMin64
  check rMinL == brTransition and rMinR == brFilm
  check jumpLeid < c0Tol
  check hTrans > T(0) and hFilm > T(0)

  echo fmt"  [{label}] BOIL-1: StefanErr={stefanErr*100:.3f}% | CHF={boil.qChf64/1e6:.4f} MW/m^2 @ {boil.dTChf64:.2f}K | Leid={boil.qMin64/1e3:.3f} kW/m^2 @ {boil.dTLeid64:.2f}K | C0 jumps={jumpChf:.2e}/{jumpLeid:.2e}"

# ============================================================================
# Helper: BOIL-2 (Coupled Rigid Solid + Boiling Water Quench in MultiPhysicsCoupler)
# ============================================================================

proc verifyBoil2[T: SomeFloat](label: string) =
  let sp = T(0.04)
  var w = initWorld[T]()
  w.cfg.gravity = zeroVec3[T]()
  # Thin heated copper plate at y in [-0.04, 0.0]
  let plateH = w.createBody(BodyDef[T](
    kind: btStatic,
    pos: vec3(T(0), T(-0.02), T(0)),
    rot: identityQuat[T](),
    shape: boxShape(vec3(T(0.12), T(0.02), T(0.12))),
  ))

  var cfg = defaultPbfConfig[T](sp)
  cfg.restDensity = T(958.4)
  cfg.substeps = 1
  cfg.iterations = 4
  cfg.gravity = zeroVec3[T]()
  cfg.thermal.enabled = true
  cfg.thermal.conductivity = T(0.679)
  cfg.thermal.specificHeat = T(4216.0)
  cfg.thermal.latentHeatVap = T(2.257e6)
  cfg.thermal.tBoilLo = T(373.15)
  cfg.thermal.tBoilHi = T(373.65)
  cfg.thermal.specificHeatVapor = T(2080.0)
  cfg.thermal.conductivityVapor = T(0.025)
  cfg.thermal.tRef = T(373.15)
  cfg.boiling = waterAtmNukiyamaBoiling[T](T(0.25))

  var f = initPbfFluid[T](cfg)
  for ix in -1 .. 1:
    for iz in -1 .. 1:
      for iy in 0 .. 1:
        f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp + sp * T(0.6), T(iz) * sp))
  f.initThermalState(T(373.15))

  var mc = defaultMultiPhysicsConfig[T]()
  mc.enableSolidThermalCoupling = true
  var c = initMultiPhysicsCoupler[T](mc)
  c.registerRigid(w, f, plateH)
  c.setRigidThermal(0, SolidThermalState[T](
    enabled: true, temp: T(465.0), heatCapacity: T(12.0), conductivity: T(380.0)
  ))
  var softs: seq[SoftBody[T]] = @[]
  var arts: seq[Articulation[T]] = @[]

  let nf = f.pos.len
  var regimeMask = 0
  var maxRelFL = 0.0
  var maxVapor = 0.0
  let dt = T(0.01)
  for _ in 0 ..< 80:
    let (_, _, reg) = evalNukiyamaFluxAndMajorant(cfg.boiling, c.rigidThermal[0].temp)
    regimeMask = regimeMask or (1 shl ord(reg))
    var eBefore = float64(c.rigidThermal[0].heatCapacity) * float64(c.rigidThermal[0].temp)
    for i in 0 ..< nf:
      eBefore += float64(f.particleMass) * float64(f.enthalpy[i])

    c.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), dt)

    var eAfter = float64(c.rigidThermal[0].heatCapacity) * float64(c.rigidThermal[0].temp)
    for i in 0 ..< nf:
      eAfter += float64(f.particleMass) * float64(f.enthalpy[i])
      if float64(f.vaporFrac[i]) > maxVapor: maxVapor = float64(f.vaporFrac[i])
    let relFL = abs(eAfter - eBefore) / max(abs(eBefore), 1.0)
    if relFL > maxRelFL: maxRelFL = relFL

  var regimes = 0
  for b in 1 .. 3: # Nucleate, Transition, Film
    if (regimeMask and (1 shl b)) != 0: inc regimes
  check regimes == 3
  check maxVapor > 0.0
  let flTol = when T is float32: 1e-5 else: 1e-13
  check maxRelFL < flTol
  echo fmt"  [{label}] BOIL-2: regimes={regimes}/3 (Film->Trans->Nuc) | Tw_end={float64(c.rigidThermal[0].temp):.2f}K | maxFv={maxVapor:.5f} | maxRelFL={maxRelFL:.3e}"

# ============================================================================
# Helper: PLUME-1 & PLUME-2
# ============================================================================

proc verifyPlume1And2[T: SomeFloat](label: string) =
  var vp = defaultVaporPlume[T]()
  vp.buoyancyKind = vbkMixtureBoussinesq
  vp.enableDrag = true
  let gVec = vec3(T(0), T(-9.81), T(0))

  # Void fraction monotonicity & slip ratio S > 1 reduces alpha_v
  let a0 = evalVoidFraction(T(0.0), vp.rhoL, vp.rhoV, T(1.0))
  let aSmall = evalVoidFraction(T(0.001), vp.rhoL, vp.rhoV, T(1.0))
  let aSlip = evalVoidFraction(T(0.001), vp.rhoL, vp.rhoV, T(2.0))
  let a1 = evalVoidFraction(T(1.0), vp.rhoL, vp.rhoV, T(1.0))
  check a0 == T(0) and a1 == T(1)
  check aSmall > T(0.5) and aSlip < aSmall

  # Buoyancy bounds: vbkMixtureBoussinesq <= 1g, vbkVirtualMass <= 2g
  let abMix = evalVaporBuoyancyAccel(vp, T(1.0), gVec)
  check float64(length(abMix)) / 9.81 <= 1.001
  vp.buoyancyKind = vbkVirtualMass
  let abVm = evalVaporBuoyancyAccel(vp, T(1.0), gVec)
  let maxBuoyG = float64(length(abVm)) / 9.81
  check maxBuoyG > 1.8 and maxBuoyG <= 2.001

  # Live stepPbfFluid with vapor buoyancy + Morton sort preserving vaporFrac
  let sp = T(0.04)
  var cfg = defaultPbfConfig[T](sp)
  cfg.restDensity = T(958.4)
  cfg.substeps = 1
  cfg.iterations = 4
  cfg.mortonSortInterval = 1
  cfg.vaporPlume = vp
  var f = initPbfFluid[T](cfg)
  for iy in 0 ..< 4:
    for ix in 0 ..< 2:
      f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp + sp, T(0)))
  f.setParticleVaporFrac(0, T(0.05))
  f.setParticleVaporFrac(1, T(0.05))
  var fvSumBefore = 0.0
  for i in 0 ..< f.pos.len: fvSumBefore += float64(f.vaporFrac[i])
  for _ in 0 ..< 5:
    f.step(T(0.01))
  var fvSumAfter = 0.0
  var maxVel = 0.0
  for i in 0 ..< f.pos.len:
    fvSumAfter += float64(f.vaporFrac[i])
    let vm = float64(length(f.vel[i]))
    if vm > maxVel: maxVel = vm
  check abs(fvSumAfter - fvSumBefore) < 1e-6 # Morton sort preserved vaporFrac
  check maxVel < 10.0 # Zero PBF density explosion

  # PLUME-2: Harmathy terminal vel + stiff d_b = 0.2 mm semi-implicit drag + pairwise momentum conservation
  let vHarm = float64(evalHarmathyTerminalVel(vp, T(9.81)))
  check abs(vHarm - 0.239708) < 1e-3

  var vpFine = vp
  vpFine.bubbleDiameter = T(0.0002) # 0.2 mm stiff bubble
  vpFine.buoyancyKind = vbkVirtualMass
  let aBuoyFine = float64(evalVaporBuoyancyAccel(vpFine, T(1.0), gVec).y)
  var v = T(0)
  let dtStiff = T(0.01)
  for _ in 0 ..< 200:
    let vStar = v + T(aBuoyFine) * dtStiff
    let damp = evalSemiImplicitDragFactor(vpFine, T(1.0), abs(v), T(9.81), dtStiff)
    v = vStar * damp
  # Analytical equilibrium: aBuoyFine == tauInv(v_eq) * v_eq
  let vNum = float64(v)
  let reEq = float64(vpFine.rhoL) * vNum * float64(vpFine.bubbleDiameter) / float64(vpFine.muL)
  let cdEq = (24.0 / reEq) * (1.0 + 0.15 * pow(reEq, 0.687))
  let mEff = float64(vpFine.rhoV) + float64(vpFine.virtualMassCvm) * float64(vpFine.rhoL)
  let aDragEq = (0.75 * cdEq * float64(vpFine.rhoL) * vNum * vNum) / (float64(vpFine.bubbleDiameter) * mEff)
  let termRelErr = abs(aDragEq - aBuoyFine) / aBuoyFine
  check termRelErr < 1e-3

  # Pairwise momentum conservation
  var cfgPair = defaultPbfConfig[T](sp)
  cfgPair.vaporPlume = vp
  cfgPair.vaporPlume.enablePairwiseDrag = true
  var fp = initPbfFluid[T](cfgPair)
  fp.addFluidParticle(vec3(T(0), T(0), T(0)), vec3(T(0), T(0.8), T(0)))
  fp.addFluidParticle(vec3(T(0), sp * T(0.9), T(0)), vec3(T(0), T(-0.2), T(0)))
  fp.setParticleVaporFrac(0, T(0.1))
  fp.setParticleVaporFrac(1, T(0.0))
  let pBefore = fp.vel[0] * fp.particleMass + fp.vel[1] * fp.particleMass
  fp.applyPairwiseLiquidVaporDrag(T(0.01))
  let pAfter = fp.vel[0] * fp.particleMass + fp.vel[1] * fp.particleMass
  let momErr = float64(length(pAfter - pBefore)) / max(float64(length(pBefore)), 1e-12)
  check momErr < (when T is float32: 1e-5 else: 1e-13)
  check fp.vel[0].y < T(0.8) and fp.vel[1].y > T(-0.2)

  echo fmt"  [{label}] PLUME-1/2: maxBuoy={maxBuoyG:.4f}g | vHarm={vHarm:.6f} m/s | stiffEqErr={termRelErr:.2e} | pairMomErr={momErr:.2e}"

# ============================================================================
# Helper: COND-1 (Symmetric Ranz-Marshall Subcooled Condensation in SPD PCG)
# ============================================================================

proc verifyCond1[T: SomeFloat](label: string) =
  let sp = T(0.02)
  var cfg = defaultPbfConfig[T](sp)
  cfg.restDensity = T(958.4)
  cfg.thermal.enabled = true
  cfg.thermal.conductivity = T(0.679)
  cfg.thermal.specificHeat = T(4216.0)
  cfg.thermal.latentHeatVap = T(2.257e6)
  cfg.thermal.tBoilLo = T(373.15)
  cfg.thermal.tBoilHi = T(373.65)
  cfg.thermal.specificHeatVapor = T(2080.0)
  cfg.thermal.conductivityVapor = T(0.025)
  cfg.vaporPlume = defaultVaporPlume[T]()
  cfg.vaporPlume.enableCondensation = true

  var f = initPbfFluid[T](cfg)
  # 2 neighboring particles: 0 = saturated steam-water mixture (fv=0.02), 1 = subcooled liquid (340 K)
  f.addFluidParticle(vec3(T(0), T(0), T(0)), vec3(T(0), T(0.2), T(0)))
  f.addFluidParticle(vec3(T(0), sp, T(0)), vec3(T(0), T(0), T(0)))
  f.initThermalState(T(340.0))
  f.setParticleVaporFrac(0, T(0.02))
  f.prepareFluidNeighbors()

  let eInit = float64(f.particleMass) * (float64(f.enthalpy[0]) + float64(f.enthalpy[1]))
  var prevFv = float64(f.vaporFrac[0])
  var monotone = true
  var maxRelFL = 0.0
  for step in 0 ..< 60:
    let stepDt = if step < 20: T(0.01) else: T(5.0)
    discard applyThermalImplicitPcg(f, stepDt, f.cfg.useSlabSimd, nil)
    let curFv = float64(f.vaporFrac[0])
    if curFv > prevFv + 1e-12: monotone = false
    prevFv = curFv
    let eNow = float64(f.particleMass) * (float64(f.enthalpy[0]) + float64(f.enthalpy[1]))
    let relFL = abs(eNow - eInit) / max(abs(eInit), 1.0)
    if relFL > maxRelFL: maxRelFL = relFL

  check monotone
  check prevFv < 0.02 # Condensed!
  # Finite-bath equilibrium check: average enthalpy hEq = (H0 + H1)/2
  let hEq = T(0.5) * (f.enthalpy[0] + f.enthalpy[1])
  let tEq = evalEnthalpyState3Phase(cfg.thermal, hEq).temp
  check abs(float64(f.temp[0]) - float64(tEq)) < 1.0
  check abs(float64(f.temp[1]) - float64(tEq)) < 1.0
  check maxRelFL < (when T is float32: 1e-5 else: 1e-13)
  echo fmt"  [{label}] COND-1: fv 0.02 -> {prevFv:.6f} (monotone={monotone}) | T=({float64(f.temp[0]):.2f},{float64(f.temp[1]):.2f}) vs Teq={float64(tEq):.2f} | maxRelFL={maxRelFL:.3e}"

# ============================================================================
# Helper: OPT-1 (Voxel Rasterization + kappaDirtyEps + Flux-Limited P1)
# ============================================================================

proc verifyOpt1[T: SomeFloat](label: string) =
  let vo = VaporOpticalDef[T](
    enabled: true, kappaLiquid: T(120.0), kappaVapor: T(0.5),
    betaLiquid: T(200.0), betaVapor: T(0.5),
    kappaDirtyEps: T(2.0), enableFluxLimiter: true,
  )
  let vp = defaultVaporPlume[T]()

  # 1. Blackbody bound compliance & Rosseland bit-identity
  let vol = T(0.02 * 0.02 * 0.02)
  let aFace = pow(float64(vol), 2.0 / 3.0)
  let wDiffThin = T(0.05) # optically thin steam wDiff >> A_face (4e-4)
  let wLim = evalFluxLimitedP1Weight(wDiffThin, vol, vol, true)
  let wUnlim = evalFluxLimitedP1Weight(wDiffThin, vol, vol, false)
  check float64(wLim) <= aFace * (1.0 + 1e-6)
  check wUnlim == wDiffThin # exact bit-identity when disabled

  # 2. Voxel rasterization + kappaDirtyEps cache hit rate >= 50%
  var vGrid = initVoxelMediaGrid[T](2, 4, 2, 2, vec3(T(-0.04), T(0.0), T(-0.04)), vec3(T(0.04), T(0.32), T(0.04)))
  var enc = DynamicRadiativeEnclosure[T](mediaDirty: false)
  let sp = T(0.02)
  var cfg = defaultPbfConfig[T](sp)
  cfg.vaporOptical = vo
  cfg.vaporPlume = vp
  var f = initPbfFluid[T](cfg)
  for iy in 0 ..< 8:
    f.addFluidParticle(vec3(T(0), sp * (T(iy) + T(0.5)), T(0)))
  f.vaporFrac.setLen(f.pos.len)

  var refreshes = 0
  var hits = 0
  for step in 0 ..< 40:
    # Slowly ramp vapor fraction on particle 3 so kappa changes gradually
    f.vaporFrac[3] = T(float64(step) * 0.00005)
    enc.mediaDirty = false
    let dirty = rasterizeFluidVaporToVoxelGrid(vGrid, enc, f, vo, vp)
    if dirty:
      check enc.mediaDirty
      inc refreshes
    else:
      check not enc.mediaDirty
      inc hits
  let hitRate = float64(hits) / 40.0
  check hitRate >= 0.50
  echo fmt"  [{label}] OPT-1: wLim/Aface={float64(wLim)/aFace:.4f} (<=1.0) | voxRefreshes={refreshes}/40 hits={hits}/40 ({hitRate*100:.1f}%)"

# ============================================================================
# Helper: REG-1 (Slice 28 Regression & 0-byte vaporFrac overhead)
# ============================================================================

proc verifyReg1[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.thermal.enabled = true
  cfg.thermal.conductivity = T(0.6)
  cfg.thermal.specificHeat = T(4184.0)
  cfg.participatingMedia = ParticipatingMediaDef[T](
    kind: pmkP1Diffusion, absorptionKappa: T(50.0), extinctionBeta: T(100.0),
    enableP1FluidDiffusion: true, enableFluxLimiter: false,
  )
  var f1 = initPbfFluid[T](cfg)
  var f2 = initPbfFluid[T](cfg)
  for ix in 0 ..< 2:
    for iy in 0 ..< 2:
      f1.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(0)))
      f2.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(0)))
  f1.initThermalState(T(300.0)); f1.setParticleTemperature(0, T(380.0))
  f2.initThermalState(T(300.0)); f2.setParticleTemperature(0, T(380.0))
  check f1.vaporFrac.len == 0 # Strict 0-byte overhead
  check not f1.hasActiveBoiling()
  check not f1.hasActiveVaporPlume()
  check not f1.hasActiveCondensation()
  check not f1.hasActiveVaporOptical()

  for _ in 0 ..< 5:
    f1.step(T(0.01))
    f2.step(T(0.01))
  check f1.vaporFrac.len == 0
  let h1 = fluidStateHash(f1)
  let h2 = fluidStateHash(f2)
  check h1 == h2
  echo fmt"  [{label}] REG-1: vaporFrac.len={f1.vaporFrac.len} | hash=0x{h1.toHex(16)}"

# ============================================================================
# Helper: ALLOC-1 & DET-1 (Full Live Coupled Boiling+Plume+Cond+Optical Loop)
# ============================================================================

proc runDetAllocScenario[T: SomeFloat](nThreads: int): tuple[hash: uint64, allocStr: string] =
  let sp = T(0.02)
  var cfg = defaultPbfConfig[T](sp)
  cfg.restDensity = T(958.4)
  cfg.substeps = 1
  cfg.iterations = 4
  cfg.thermal.enabled = true
  cfg.thermal.conductivity = T(0.679)
  cfg.thermal.specificHeat = T(4216.0)
  cfg.thermal.latentHeatVap = T(2.257e6)
  cfg.thermal.tBoilLo = T(373.15)
  cfg.thermal.tBoilHi = T(373.65)
  cfg.thermal.specificHeatVapor = T(2080.0)
  cfg.thermal.conductivityVapor = T(0.025)
  cfg.thermal.tRef = T(373.15)
  cfg.boiling = waterAtmNukiyamaBoiling[T](T(0.25))
  cfg.vaporPlume = defaultVaporPlume[T]()
  cfg.vaporPlume.buoyancyKind = vbkVirtualMass
  cfg.vaporPlume.enableDrag = true
  cfg.vaporPlume.enableCondensation = true
  cfg.vaporOptical = VaporOpticalDef[T](
    enabled: true, kappaLiquid: T(120.0), kappaVapor: T(0.5),
    betaLiquid: T(200.0), betaVapor: T(0.5),
    kappaDirtyEps: T(2.0), enableFluxLimiter: true,
  )

  var f = initPbfFluid[T](cfg)
  for iy in 0 ..< 8:
    f.addFluidParticle(vec3(T(0), sp * (T(iy) + T(0.5)), T(0)))
  f.initThermalState(T(373.15))
  for iy in 4 ..< 8:
    f.setParticleTemperature(iy, T(355.0))
  f.setParticleVaporFrac(3, T(0.005))

  # Add static hot wall at y = 0
  f.setStaticBoundaries([vec3(T(0), T(0), T(0))])
  f.staticBoundaryTemp = @[T(460.0)]
  f.staticBoundaryConductivity = T(380.0)
  f.prepareFluidNeighbors()

  var vGrid = initVoxelMediaGrid[T](2, 4, 2, 2, vec3(T(-0.04), T(0.0), T(-0.04)), vec3(T(0.04), T(0.32), T(0.04)))
  var enc = DynamicRadiativeEnclosure[T](mediaDirty: false)

  var poolObj: ForkJoinPool
  var poolPtr: ptr ForkJoinPool = nil
  if nThreads > 0:
    poolObj = initForkJoinPool(nThreads)
    poolPtr = addr poolObj
  defer:
    if poolPtr != nil:
      shutdown(poolObj)

  # Warmup
  for _ in 0 ..< 2:
    if poolPtr != nil:
      f.stepParallel(T(0.005), poolObj)
    else:
      f.step(T(0.005))
    discard rasterizeFluidVaporToVoxelGrid(vGrid, enc, f, cfg.vaporOptical, cfg.vaporPlume)

  when defined(nimAllocStats):
    let before = getAllocStats()
  for _ in 0 ..< 10:
    if poolPtr != nil:
      f.stepParallel(T(0.005), poolObj)
    else:
      f.step(T(0.005))
    discard rasterizeFluidVaporToVoxelGrid(vGrid, enc, f, cfg.vaporOptical, cfg.vaporPlume)
  var allocStr = "n/a"
  when defined(nimAllocStats):
    let after = getAllocStats()
    allocStr = $(after - before)

  var h = initStateHasher()
  h.updateUint64(fluidStateHash(f))
  for c in 0 ..< vGrid.kappa.len:
    h.update(vGrid.kappa[c])
  (h.finish(), allocStr)

proc verifyAllocAndDet[T: SomeFloat](label: string) =
  let rS = runDetAllocScenario[T](0)
  let rT1 = runDetAllocScenario[T](1)
  let rT4 = runDetAllocScenario[T](4)
  let rT8 = runDetAllocScenario[T](8)
  check rS.hash == rT1.hash
  check rS.hash == rT4.hash
  check rS.hash == rT8.hash
  when defined(nimAllocStats):
    check rS.allocStr == "(allocCount: 0, deallocCount: 0)"
    check rT4.allocStr == "(allocCount: 0, deallocCount: 0)"
  echo fmt"  [{label}] ALLOC-1/DET-1: S={rS.allocStr} T4={rT4.allocStr} | hash S=0x{rS.hash.toHex(16)} T1=0x{rT1.hash.toHex(16)} T4=0x{rT4.hash.toHex(16)} T8=0x{rT8.hash.toHex(16)}"

# ============================================================================
# Test Suite Entry Point
# ============================================================================

suite "Build Slice 29: Conjugate Boiling, Vapor-Plume Buoyancy, Condensation & Optical Coupling":
  test "BOIL-1: 3-phase enthalpy, 1D Neumann-Stefan front & C0 Nukiyama landmarks (f64 & f32)":
    verifyBoil1[float64]("f64")
    verifyBoil1[float32]("f32")

  test "BOIL-2: Coupled solid-wall quench across Film->Transition->CHF->Nucleate (f64 & f32)":
    verifyBoil2[float64]("f64")
    verifyBoil2[float32]("f32")

  test "PLUME-1 & PLUME-2: Void-fraction buoyancy, Harmathy/SN stiff drag & pairwise momentum (f64 & f32)":
    verifyPlume1And2[float64]("f64")
    verifyPlume1And2[float32]("f32")

  test "COND-1: Symmetric Ranz-Marshall subcooled bulk condensation in SPD PCG (f64 & f32)":
    verifyCond1[float64]("f64")
    verifyCond1[float32]("f32")

  test "OPT-1: Vapor-fraction voxel rasterization, kappaDirtyEps gating & flux-limited P1 (f64 & f32)":
    verifyOpt1[float64]("f64")
    verifyOpt1[float32]("f32")

  test "REG-1: Slice 28 regression & 0-byte vaporFrac overhead when disabled (f64 & f32)":
    verifyReg1[float64]("f64")
    verifyReg1[float32]("f32")

  test "ALLOC-1 & DET-1: Steady-state (0, 0) allocs & S==T1==T4==T8 bitwise determinism (f64 & f32)":
    verifyAllocAndDet[float64]("f64")
    verifyAllocAndDet[float32]("f32")
