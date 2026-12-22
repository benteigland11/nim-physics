## Cycle 141 (Slot 1) Live Verification Prototype:
## Dynamic Wall-Cake Spallation, Mechanical Shear Erosion & Thermal-Shock Delamination
##
## Imports live nim_physics modules:
##   - src/nim_physics/math/vec3
##   - src/nim_physics/fluid/rheology (SootFoulingThermalDef, evalOneMinusExpNegOverX,
##       evalSootDepositConductivity, evalCakeThicknessFromSolidVol, evalFouledRobinWallConductance)
##   - src/nim_physics/parallel/pool (ForkJoinPool)
##   - src/nim_physics/determinism (StateHasher)

import std/[math, strformat]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/determinism

type
  WallSootErosionMode* = enum
    wsePartheniades         ## Partheniades (1965) thresholded linear excess-shear surface erosion
    wseKernSeaton           ## Kern & Seaton (1959) mass- & shear-proportional asymptotic removal
    wseCombinedSpallation   ## Partheniades surface abrasion + chunk/flake spallation + Loo-Bridgwater thermal shock

  WallSootSpallationDef*[T: SomeFloat] = object
    enabled*: bool
    mode*: WallSootErosionMode
    rhoCarbon*: T           ## Solid carbon skeleton density [kg/m^3] (default 1800.0)
    porosity*: T            ## Cake void fraction phi_s in [0, 0.999) (default 0.96, matches SootFoulingThermalDef)
    tauCrit0*: T            ## Base critical wall shear stress [Pa] (default 5.0; EGR/soot range 0.5-15 Pa)
    erodibilityM*: T        ## Partheniades erodibility M_e [kg/(m^2*s)] (default 1.0e-4)
    erosionExp*: T          ## Excess-shear exponent p_e >= 1 (default 1.0)
    betaKs*: T              ## Kern-Seaton removal coeff [1/(Pa*s)] (default 1.0e-3)
    gammaSpall*: T          ## Flake spallation threshold multiplier tau_spall / tau_crit_eff > 1 (default 2.0)
    kSpall*: T              ## Flake spallation burst rate [1/s] (default 0.5)
    deltaWeakRef*: T        ## Thickness mud-cracking weakening scale delta_ref [m] (<= 0 disables; default 2.0e-4)
    # Loo & Bridgwater (1985) thermal-shock elastic strain-energy delamination parameters
    enableThermalShock*: bool
    eCakePa*: T             ## Porous soot cake Young's modulus E_c [Pa] (default 1.0e7)
    nuCake*: T              ## Cake Poisson's ratio nu_c in [0, 0.49] (default 0.25)
    deltaAlphaTh*: T        ## Differential thermal expansion |alpha_wall - alpha_cake| [1/K] (default 1.0e-5)
    gCritJm2*: T            ## Interfacial fracture toughness G_c [J/m^2] (default 0.02)
    kThermalDelam*: T       ## Spontaneous thermal-shock delamination rate [1/s] for xi_th > 1 (default 2.0)
    minTauCritFrac*: T      ## Floor on (1 - xi_th) weakening factor before delamination (default 0.05)
    # Wall-shear estimator & re-entrainment routing
    yMinFracH*: T           ## Grazing wall-normal clamp y_min = yMinFracH * h (default 0.25)
    cTurbFriction*: T       ## Optional turbulent skin-friction C_f (0 = pure laminar; default 0.0)
    fineToPartFrac*: T      ## Fraction of surface-eroded volume routed to partFv (default 0.0 -> sootFv)
    flakeToPartFrac*: T     ## Fraction of flake/thermal-spalled volume routed to partFv (default 1.0 -> partFv)
    fvCap*: T               ## Max combined (sootFv + partFv) per fluid particle (default 0.25)
    applyDragImpulse*: bool ## Momentum-conserving entrainment drag dv = -(dm/(m+dm))*v (default true)

  WallSootSpallationStepResult* = object
    dvSoot*: float64
    dvPart*: float64
    dvTotal*: float64
    tauCritEff*: float64
    xiThermal*: float64
    deltaCake*: float64

func defaultWallSootSpallation*[T: SomeFloat](enabled = false): WallSootSpallationDef[T] {.inline.} =
  WallSootSpallationDef[T](
    enabled: enabled,
    mode: wseCombinedSpallation,
    rhoCarbon: T(1800.0),
    porosity: T(0.96),
    tauCrit0: T(5.0),
    erodibilityM: T(1.0e-4),
    erosionExp: T(1.0),
    betaKs: T(1.0e-3),
    gammaSpall: T(2.0),
    kSpall: T(0.5),
    deltaWeakRef: T(2.0e-4),
    enableThermalShock: false,
    eCakePa: T(1.0e7),
    nuCake: T(0.25),
    deltaAlphaTh: T(1.0e-5),
    gCritJm2: T(0.02),
    kThermalDelam: T(2.0),
    minTauCritFrac: T(0.05),
    yMinFracH: T(0.25),
    cTurbFriction: T(0.0),
    fineToPartFrac: T(0.0),
    flakeToPartFrac: T(1.0),
    fvCap: T(0.25),
    applyDragImpulse: true,
  )

func evalThermalShockRatio*[T: SomeFloat](
  cfg: WallSootSpallationDef[T]; deltaCake, deltaTK: float64
): float64 {.inline.} =
  ## Loo & Bridgwater (1985) stored elastic strain energy release rate ratio:
  ##   G_th = E_c * (deltaAlpha * deltaT)^2 * delta_cake / (2 * (1 - nu_c))
  ##   xi_th = G_th / G_c
  if not cfg.enableThermalShock or deltaCake <= 0.0 or deltaTK <= 0.0:
    return 0.0
  let eC = max(float64(cfg.eCakePa), 0.0)
  let nuC = clamp(float64(cfg.nuCake), 0.0, 0.49)
  let dAlpha = max(float64(cfg.deltaAlphaTh), 0.0)
  let gC = max(float64(cfg.gCritJm2), 1e-12)
  let epsTh = dAlpha * abs(deltaTK)
  let gTh = (eC * epsTh * epsTh * deltaCake) / (2.0 * (1.0 - nuC))
  gTh / gC

func evalEffectiveCriticalShear*[T: SomeFloat](
  cfg: WallSootSpallationDef[T]; deltaCake, xiTh: float64
): float64 {.inline.} =
  ## Base tau_crit0 weakened by thickness mud-cracking f_delta = 1 / (1 + delta/delta_ref)
  ## and thermal-shock softening max(minTauCritFrac, 1 - xi_th).
  let tau0 = max(float64(cfg.tauCrit0), 0.0)
  if tau0 <= 0.0: return 0.0
  let dRef = float64(cfg.deltaWeakRef)
  let fDelta = if dRef > 0.0 and deltaCake > 0.0: 1.0 / (1.0 + deltaCake / dRef) else: 1.0
  let fTh = if cfg.enableThermalShock:
              max(clamp(float64(cfg.minTauCritFrac), 1e-4, 1.0), 1.0 - max(xiTh, 0.0))
            else:
              1.0
  tau0 * fDelta * fTh

func evalWallSootSpallationStep*[T: SomeFloat](
  cfg: WallSootSpallationDef[T];
  vSolid, aPatch, tauW, deltaTK, dt: float64;
): WallSootSpallationStepResult {.inline.} =
  ## Exact affine exponential-Euler step for dV/dt = -lambda * V - vDotSurf:
  ##   dV = clamp((lambda * V + vDotSurf) * dt * (1 - exp(-lambda * dt))/(lambda * dt), 0, V)
  ## Reuses live evalCakeThicknessFromSolidVol & evalOneMinusExpNegOverX from rheology.nim.
  if (not cfg.enabled) or vSolid <= 0.0 or aPatch <= 0.0 or dt <= 0.0:
    return
  let rhoC = max(float64(cfg.rhoCarbon), 1.0)
  let deltaCake = float64(evalCakeThicknessFromSolidVol(T(vSolid), T(aPatch), cfg.porosity))
  let xiTh = evalThermalShockRatio(cfg, deltaCake, deltaTK)
  let tauCritEff = evalEffectiveCriticalShear(cfg, deltaCake, xiTh)
  let tauPos = max(tauW, 0.0)

  var vDotSurf = 0.0
  var lamFlake = 0.0

  case cfg.mode
  of wsePartheniades:
    if tauCritEff > 0.0 and tauPos > tauCritEff:
      let excess = tauPos / tauCritEff - 1.0
      let pExp = max(float64(cfg.erosionExp), 1.0)
      let mDotAreal = max(float64(cfg.erodibilityM), 0.0) * pow(excess, pExp)
      vDotSurf = (mDotAreal * aPatch) / rhoC
    elif tauCritEff <= 0.0 and tauPos > 0.0:
      let mDotAreal = max(float64(cfg.erodibilityM), 0.0) * tauPos
      vDotSurf = (mDotAreal * aPatch) / rhoC

  of wseKernSeaton:
    if tauPos > tauCritEff:
      lamFlake = max(float64(cfg.betaKs), 0.0) * (tauPos - tauCritEff)

  of wseCombinedSpallation:
    # 1. Surface abrasion (Partheniades)
    if tauCritEff > 0.0 and tauPos > tauCritEff:
      let excess = tauPos / tauCritEff - 1.0
      let pExp = max(float64(cfg.erosionExp), 1.0)
      let mDotAreal = max(float64(cfg.erodibilityM), 0.0) * pow(excess, pExp)
      vDotSurf = (mDotAreal * aPatch) / rhoC
    # 2. Hydrodynamic flake spallation above tau_spall = gammaSpall * tau_crit_eff
    let tauSpall = max(float64(cfg.gammaSpall), 1.01) * tauCritEff
    if tauSpall > 0.0 and tauPos > tauSpall:
      lamFlake += max(float64(cfg.kSpall), 0.0) * (tauPos / tauSpall - 1.0)
    # 3. Loo-Bridgwater spontaneous thermal-shock delamination for xi_th > 1
    if cfg.enableThermalShock and xiTh > 1.0:
      lamFlake += max(float64(cfg.kThermalDelam), 0.0) * (xiTh - 1.0)

  let factor = evalOneMinusExpNegOverX(lamFlake * dt)
  let dvFlakeRaw = (lamFlake * vSolid) * dt * factor
  let dvSurfRaw = vDotSurf * dt * factor
  let dvRaw = dvFlakeRaw + dvSurfRaw
  let dvTot = clamp(dvRaw, 0.0, vSolid)

  var dvSurf = 0.0
  var dvFlake = 0.0
  if dvRaw > 0.0 and dvTot > 0.0:
    let scale = dvTot / dvRaw
    dvSurf = dvSurfRaw * scale
    dvFlake = dvFlakeRaw * scale

  let fFinePart = clamp(float64(cfg.fineToPartFrac), 0.0, 1.0)
  let fFlakePart = clamp(float64(cfg.flakeToPartFrac), 0.0, 1.0)
  let dvPart = dvSurf * fFinePart + dvFlake * fFlakePart
  let dvSoot = max(0.0, dvTot - dvPart)

  result = WallSootSpallationStepResult(
    dvSoot: dvSoot,
    dvPart: dvPart,
    dvTotal: dvTot,
    tauCritEff: tauCritEff,
    xiThermal: xiTh,
    deltaCake: deltaCake,
  )

# ============================================================================
# Wendland C2 3D SPH Kernel & Deterministic 2-Pass Parallel PBF Spallation
# ============================================================================

func wendlandC2[T: SomeFloat](r, h: T): float64 {.inline.} =
  if r >= h or h <= T(0): return 0.0
  let q = float64(r) / float64(h)
  let u = 1.0 - q
  let sigma = 21.0 / (2.0 * PI * float64(h) * float64(h) * float64(h))
  sigma * (u * u * u * u) * (1.0 + 4.0 * q)

type
  SpallationWorld[T: SomeFloat] = object
    nf, ns: int
    h: T
    rho0: T
    pMass: T
    mu: T
    pos: seq[Vec3[T]]
    vel: seq[Vec3[T]]
    rho: seq[T]
    temp: seq[T]
    sootFv: seq[T]
    partFv: seq[T]
    sbPos: seq[Vec3[T]]
    sbNormal: seq[Vec3[T]]
    sbPsi: seq[T]
    sbTemp: seq[T]
    sbFoulVol: seq[T]
    # CSR i -> b neighbor list (mirrors PbfFluidSystem.scratch.sbOff / sbIdx)
    sbOff: seq[int32]
    sbIdx: seq[int32]
    # Preallocated scratch (0 B steady-state allocs)
    wWsum: seq[float64]
    wTauSum: seq[float64]
    wTgSum: seq[float64]
    wDvSootReq: seq[float64]
    wDvPartReq: seq[float64]
    fPhi: seq[float64]
    fDvSootIn: seq[float64]
    fDvPartIn: seq[float64]

  SpallCtx[T: SomeFloat] = object
    nf, ns: int
    dt64: float64
    h, h2, rho0, pMass, mu: T
    cfg: WallSootSpallationDef[T]
    pos, vel: ptr UncheckedArray[Vec3[T]]
    rho, temp, sootFv, partFv: ptr UncheckedArray[T]
    sbPos, sbNormal: ptr UncheckedArray[Vec3[T]]
    sbPsi, sbTemp, sbFoulVol: ptr UncheckedArray[T]
    sbOff, sbIdx: ptr UncheckedArray[int32]
    wWsum, wTauSum, wTgSum, wDvSootReq, wDvPartReq: ptr UncheckedArray[float64]
    fPhi, fDvSootIn, fDvPartIn: ptr UncheckedArray[float64]

func spallWallKernelW[T: SomeFloat](c: ptr SpallCtx[T]; i, b: int): float64 {.inline.} =
  let dx = c.pos[i].x - c.sbPos[b].x
  let dy = c.pos[i].y - c.sbPos[b].y
  let dz = c.pos[i].z - c.sbPos[b].z
  let r2 = dx * dx + dy * dy + dz * dz
  if r2 >= c.h2: return 0.0
  wendlandC2(sqrt(r2), c.h)

func evalLocalWallShear[T: SomeFloat](c: ptr SpallCtx[T]; i, b: int): float64 {.inline.} =
  ## Local laminar + optional turbulent skin-friction wall shear estimator on pair (i, b).
  let rx = float64(c.pos[i].x) - float64(c.sbPos[b].x)
  let ry = float64(c.pos[i].y) - float64(c.sbPos[b].y)
  let rz = float64(c.pos[i].z) - float64(c.sbPos[b].z)
  let r = sqrt(rx * rx + ry * ry + rz * rz)
  var nx = float64(c.sbNormal[b].x)
  var ny = float64(c.sbNormal[b].y)
  var nz = float64(c.sbNormal[b].z)
  let nLen2 = nx * nx + ny * ny + nz * nz
  if nLen2 > 1e-12:
    let invN = 1.0 / sqrt(nLen2)
    nx *= invN; ny *= invN; nz *= invN
  elif r > 1e-12:
    let invR = 1.0 / r
    nx = rx * invR; ny = ry * invR; nz = rz * invR
  else:
    return 0.0

  let rDotN = rx * nx + ry * ny + rz * nz
  let yMin = max(float64(c.cfg.yMinFracH) * float64(c.h), 1e-9)
  let yEff = if rDotN > 0.0: max(rDotN, yMin) else: max(r, yMin)

  let vx = float64(c.vel[i].x)
  let vy = float64(c.vel[i].y)
  let vz = float64(c.vel[i].z)
  let vDotN = vx * nx + vy * ny + vz * nz
  let vtx = vx - vDotN * nx
  let vty = vy - vDotN * ny
  let vtz = vz - vDotN * nz
  let vt = sqrt(vtx * vtx + vty * vty + vtz * vtz)

  let tauLam = max(float64(c.mu), 0.0) * (vt / yEff)
  let cf = max(float64(c.cfg.cTurbFriction), 0.0)
  let tauTurb = if cf > 0.0: 0.5 * cf * max(float64(c.rho[i]), 0.0) * vt * vt else: 0.0
  tauLam + tauTurb

proc spallPass1bWorker[T: SomeFloat](startB, endB: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpallCtx[T]](user)
  let invRho0 = 1.0 / max(float64(c.rho0), 1e-12)
  for b in startB ..< endB:
    let vSolid = float64(c.sbFoulVol[b])
    let wSum = c.wWsum[b]
    if vSolid <= 0.0 or wSum <= 1e-30:
      c.wDvSootReq[b] = 0.0
      c.wDvPartReq[b] = 0.0
      continue
    let tauW = c.wTauSum[b] / wSum
    let tg = c.wTgSum[b] / wSum
    let dT = abs(tg - float64(c.sbTemp[b]))
    let vb = max(float64(c.sbPsi[b]) * invRho0, 1e-18)
    let aPatch = pow(vb, 2.0 / 3.0)
    let st = evalWallSootSpallationStep(c.cfg, vSolid, aPatch, tauW, dT, c.dt64)
    c.wDvSootReq[b] = st.dvSoot
    c.wDvPartReq[b] = st.dvPart

proc spallPass1cWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpallCtx[T]](user)
  let fvCap = clamp(float64(c.cfg.fvCap), 1e-6, 0.95)
  for i in startI ..< endI:
    var inSoot = 0.0
    var inPart = 0.0
    for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[e])
      let wSum = c.wWsum[b]
      let dvTot = c.wDvSootReq[b] + c.wDvPartReq[b]
      if wSum > 1e-30 and dvTot > 0.0:
        let w = spallWallKernelW(c, i, b)
        if w > 0.0:
          let frac = w / wSum
          inSoot += frac * c.wDvSootReq[b]
          inPart += frac * c.wDvPartReq[b]
    c.fDvSootIn[i] = inSoot
    c.fDvPartIn[i] = inPart
    let inTot = inSoot + inPart
    if inTot > 0.0:
      let vi = float64(c.pMass) / max(float64(c.rho[i]), 1e-12)
      let curFv = float64(c.sootFv[i]) + float64(c.partFv[i])
      let headroomVol = vi * max(0.0, fvCap - curFv)
      c.fPhi[i] = if inTot > headroomVol: headroomVol / inTot else: 1.0
    else:
      c.fPhi[i] = 1.0

proc spallPass2aWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpallCtx[T]](user)
  let rhoC = max(float64(c.cfg.rhoCarbon), 1.0)
  for i in startI ..< endI:
    let phiI = c.fPhi[i]
    let dvS = phiI * c.fDvSootIn[i]
    let dvP = phiI * c.fDvPartIn[i]
    let dvTot = dvS + dvP
    if dvTot > 0.0:
      let vi = float64(c.pMass) / max(float64(c.rho[i]), 1e-12)
      let invVi = 1.0 / max(vi, 1e-30)
      let prevFv = float64(c.sootFv[i]) + float64(c.partFv[i])
      c.sootFv[i] = T(float64(c.sootFv[i]) + dvS * invVi)
      c.partFv[i] = T(float64(c.partFv[i]) + dvP * invVi)
      if c.cfg.applyDragImpulse:
        let mOld = float64(c.pMass) + rhoC * vi * prevFv
        let dm = rhoC * dvTot
        let scale = mOld / (mOld + dm)
        c.vel[i] = vec3(
          T(float64(c.vel[i].x) * scale),
          T(float64(c.vel[i].y) * scale),
          T(float64(c.vel[i].z) * scale),
        )

proc buildStaticNbrs[T: SomeFloat](w: var SpallationWorld[T]) =
  w.sbOff.setLen(w.nf + 1)
  w.sbIdx.setLen(0)
  let h2 = w.h * w.h
  for i in 0 ..< w.nf:
    w.sbOff[i] = int32(w.sbIdx.len)
    for b in 0 ..< w.ns:
      let dx = w.pos[i].x - w.sbPos[b].x
      let dy = w.pos[i].y - w.sbPos[b].y
      let dz = w.pos[i].z - w.sbPos[b].z
      if dx * dx + dy * dy + dz * dz < h2:
        w.sbIdx.add(int32(b))
  w.sbOff[w.nf] = int32(w.sbIdx.len)

proc ensureScratch[T: SomeFloat](w: var SpallationWorld[T]) =
  if w.wWsum.len != w.ns:
    w.wWsum.setLen(w.ns); w.wTauSum.setLen(w.ns); w.wTgSum.setLen(w.ns)
    w.wDvSootReq.setLen(w.ns); w.wDvPartReq.setLen(w.ns)
  if w.fPhi.len != w.nf:
    w.fPhi.setLen(w.nf); w.fDvSootIn.setLen(w.nf); w.fDvPartIn.setLen(w.nf)

proc applyWallSootSpallationSubstep*[T: SomeFloat](
  w: var SpallationWorld[T]; cfg: WallSootSpallationDef[T]; dt: T;
  poolPtr: ptr ForkJoinPool = nil
) =
  if not cfg.enabled or w.nf == 0 or w.ns == 0 or dt <= T(0): return
  w.ensureScratch()
  for b in 0 ..< w.ns:
    w.wWsum[b] = 0.0; w.wTauSum[b] = 0.0; w.wTgSum[b] = 0.0
    w.wDvSootReq[b] = 0.0; w.wDvPartReq[b] = 0.0

  var ctx = SpallCtx[T](
    nf: w.nf, ns: w.ns, dt64: float64(dt),
    h: w.h, h2: w.h * w.h, rho0: w.rho0, pMass: w.pMass, mu: w.mu,
    cfg: cfg,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr w.pos[0]),
    vel: cast[ptr UncheckedArray[Vec3[T]]](addr w.vel[0]),
    rho: cast[ptr UncheckedArray[T]](addr w.rho[0]),
    temp: cast[ptr UncheckedArray[T]](addr w.temp[0]),
    sootFv: cast[ptr UncheckedArray[T]](addr w.sootFv[0]),
    partFv: cast[ptr UncheckedArray[T]](addr w.partFv[0]),
    sbPos: cast[ptr UncheckedArray[Vec3[T]]](addr w.sbPos[0]),
    sbNormal: cast[ptr UncheckedArray[Vec3[T]]](addr w.sbNormal[0]),
    sbPsi: cast[ptr UncheckedArray[T]](addr w.sbPsi[0]),
    sbTemp: cast[ptr UncheckedArray[T]](addr w.sbTemp[0]),
    sbFoulVol: cast[ptr UncheckedArray[T]](addr w.sbFoulVol[0]),
    sbOff: cast[ptr UncheckedArray[int32]](addr w.sbOff[0]),
    sbIdx: if w.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr w.sbIdx[0]) else: nil,
    wWsum: cast[ptr UncheckedArray[float64]](addr w.wWsum[0]),
    wTauSum: cast[ptr UncheckedArray[float64]](addr w.wTauSum[0]),
    wTgSum: cast[ptr UncheckedArray[float64]](addr w.wTgSum[0]),
    wDvSootReq: cast[ptr UncheckedArray[float64]](addr w.wDvSootReq[0]),
    wDvPartReq: cast[ptr UncheckedArray[float64]](addr w.wDvPartReq[0]),
    fPhi: cast[ptr UncheckedArray[float64]](addr w.fPhi[0]),
    fDvSootIn: cast[ptr UncheckedArray[float64]](addr w.fDvSootIn[0]),
    fDvPartIn: cast[ptr UncheckedArray[float64]](addr w.fDvPartIn[0]),
  )

  # Pass 1a: Canonical serial i -> b wall-shear & gas-temp gather (zero races, S==T1==T4==T8)
  for i in 0 ..< w.nf:
    let ti = float64(w.temp[i])
    for e in int(w.sbOff[i]) ..< int(w.sbOff[i + 1]):
      let b = int(w.sbIdx[e])
      let wk = spallWallKernelW(addr ctx, i, b)
      if wk > 0.0:
        w.wWsum[b] += wk
        w.wTauSum[b] += wk * evalLocalWallShear(addr ctx, i, b)
        w.wTgSum[b] += wk * ti

  # Pass 1b (parallel over b) & Pass 1c (parallel over i) & Pass 2a (parallel over i)
  if poolPtr != nil:
    poolPtr[].parallelFor(w.ns, 32, spallPass1bWorker[T], addr ctx)
    poolPtr[].parallelFor(w.nf, 64, spallPass1cWorker[T], addr ctx)
    poolPtr[].parallelFor(w.nf, 64, spallPass2aWorker[T], addr ctx)
  else:
    spallPass1bWorker[T](0, w.ns, addr ctx)
    spallPass1cWorker[T](0, w.nf, addr ctx)
    spallPass2aWorker[T](0, w.nf, addr ctx)

  # Pass 2b: Canonical serial i -> b subtraction of exact accepted volume (exact conservation)
  for i in 0 ..< w.nf:
    let phiI = w.fPhi[i]
    for e in int(w.sbOff[i]) ..< int(w.sbOff[i + 1]):
      let b = int(w.sbIdx[e])
      let wSum = w.wWsum[b]
      let dvTot = w.wDvSootReq[b] + w.wDvPartReq[b]
      if wSum > 1e-30 and dvTot > 0.0:
        let wk = spallWallKernelW(addr ctx, i, b)
        if wk > 0.0:
          let accepted = (wk / wSum) * dvTot * phiI
          w.sbFoulVol[b] = T(max(0.0, float64(w.sbFoulVol[b]) - accepted))

proc initChannelWorld[T: SomeFloat](
  gammaDot: float64; initFoulPerNode: float64; useExplicitNormal = true;
  tGasK = 800.0; tWallK = 350.0
): SpallationWorld[T] =
  let dx = 0.01
  let h = T(0.025)
  let rho0 = T(1.2)
  let pMass = T(1.2 * dx * dx * dx)
  result = SpallationWorld[T](
    h: h, rho0: rho0, pMass: pMass, mu: T(0.05),
  )
  # 8 x 8 static boundary wall on y = 0
  for ix in 0 ..< 8:
    for iz in 0 ..< 8:
      result.sbPos.add(vec3(T(float64(ix) * dx), T(0.0), T(float64(iz) * dx)))
      result.sbNormal.add(if useExplicitNormal: vec3(T(0.0), T(1.0), T(0.0)) else: zeroVec3[T]())
      result.sbPsi.add(T(1.2 * dx * dx * dx))
      result.sbTemp.add(T(tWallK))
      result.sbFoulVol.add(T(initFoulPerNode))
  result.ns = result.sbPos.len
  # 8 x 4 x 8 = 256 fluid particles in Couette shear v_x(y) = gammaDot * y
  for ix in 0 ..< 8:
    for iy in 1 .. 4:
      for iz in 0 ..< 8:
        let y = float64(iy) * dx
        result.pos.add(vec3(T(float64(ix) * dx), T(y), T(float64(iz) * dx)))
        result.vel.add(vec3(T(gammaDot * y), T(0.0), T(0.0)))
        result.rho.add(rho0)
        result.temp.add(T(tGasK))
        result.sootFv.add(T(0.0))
        result.partFv.add(T(0.0))
  result.nf = result.pos.len
  result.buildStaticNbrs()
  result.ensureScratch()

proc totalSolidVol[T: SomeFloat](w: SpallationWorld[T]): float64 =
  result = 0.0
  for b in 0 ..< w.ns:
    result += float64(w.sbFoulVol[b])
  for i in 0 ..< w.nf:
    let vi = float64(w.pMass) / max(float64(w.rho[i]), 1e-12)
    result += vi * (float64(w.sootFv[i]) + float64(w.partFv[i]))

proc updateWorld[T: SomeFloat](h: var StateHasher; w: SpallationWorld[T]) =
  for b in 0 ..< w.ns:
    h.update(float64(w.sbFoulVol[b]))
  for i in 0 ..< w.nf:
    h.update(float64(w.sootFv[i]))
    h.update(float64(w.partFv[i]))
    h.update(float64(w.vel[i].x))
    h.update(float64(w.vel[i].y))
    h.update(float64(w.vel[i].z))

proc hashWorld[T: SomeFloat](w: SpallationWorld[T]): uint64 =
  var h = initStateHasher()
  updateWorld(h, w)
  h.finish()

proc runSuite[T: SomeFloat](label: string) =
  echo &"\n==================== {label} ===================="
  var sh = initStateHasher()

  # --- T1: Exact Laminar Couette Wall-Shear Estimator ---
  let gammaDot = 200.0 # tau_exact = mu * gammaDot = 0.05 * 200 = 10.0 Pa
  let tauExact = 0.05 * gammaDot
  var wExp = initChannelWorld[T](gammaDot, 1e-9, useExplicitNormal = true)
  var cfgT1 = defaultWallSootSpallation[T](enabled = true)
  # Run Pass 1a via a zero-dt or dry check: compute wTauSum/wWsum directly
  var ctx1 = SpallCtx[T](
    nf: wExp.nf, ns: wExp.ns, dt64: 0.0, h: wExp.h, h2: wExp.h * wExp.h,
    rho0: wExp.rho0, pMass: wExp.pMass, mu: wExp.mu, cfg: cfgT1,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr wExp.pos[0]),
    vel: cast[ptr UncheckedArray[Vec3[T]]](addr wExp.vel[0]),
    rho: cast[ptr UncheckedArray[T]](addr wExp.rho[0]),
    temp: cast[ptr UncheckedArray[T]](addr wExp.temp[0]),
    sootFv: cast[ptr UncheckedArray[T]](addr wExp.sootFv[0]),
    partFv: cast[ptr UncheckedArray[T]](addr wExp.partFv[0]),
    sbPos: cast[ptr UncheckedArray[Vec3[T]]](addr wExp.sbPos[0]),
    sbNormal: cast[ptr UncheckedArray[Vec3[T]]](addr wExp.sbNormal[0]),
    sbPsi: cast[ptr UncheckedArray[T]](addr wExp.sbPsi[0]),
    sbTemp: cast[ptr UncheckedArray[T]](addr wExp.sbTemp[0]),
    sbFoulVol: cast[ptr UncheckedArray[T]](addr wExp.sbFoulVol[0]),
    sbOff: cast[ptr UncheckedArray[int32]](addr wExp.sbOff[0]),
    sbIdx: cast[ptr UncheckedArray[int32]](addr wExp.sbIdx[0]),
  )
  for b in 0 ..< wExp.ns: wExp.wWsum[b] = 0.0; wExp.wTauSum[b] = 0.0
  for i in 0 ..< wExp.nf:
    for e in int(wExp.sbOff[i]) ..< int(wExp.sbOff[i + 1]):
      let b = int(wExp.sbIdx[e])
      let wk = spallWallKernelW(addr ctx1, i, b)
      if wk > 0.0:
        wExp.wWsum[b] += wk
        wExp.wTauSum[b] += wk * evalLocalWallShear(addr ctx1, i, b)
  var maxTauRelErr = 0.0
  for b in 0 ..< wExp.ns:
    let tauB = wExp.wTauSum[b] / wExp.wWsum[b]
    maxTauRelErr = max(maxTauRelErr, abs(tauB - tauExact) / tauExact)

  # Grazing particle clamp test: y = 1e-6 m < yMin = 0.25*h = 0.00625 m
  wExp.pos[0] = vec3(T(0.0), T(1e-6), T(0.0))
  wExp.vel[0] = vec3(T(1.0), T(0.0), T(0.0))
  let tauGrazing = evalLocalWallShear(addr ctx1, 0, 0)
  let tauGrazingExpected = 0.05 * (1.0 / (0.25 * 0.025)) # = 8.0 Pa (bounded, not 5e4 Pa!)
  let grazingErr = abs(tauGrazing - tauGrazingExpected) / tauGrazingExpected
  # Fallback geometric normal check (when staticBoundaryNormal is zero):
  # Fluid particle directly above wall node (0, y, 0) with v = (gammaDot*y, 0, 0) -> n_geom = (0, 1, 0) -> exact tauExact!
  var wFall = initChannelWorld[T](gammaDot, 1e-9, useExplicitNormal = false)
  var ctxFall = ctx1
  ctxFall.pos = cast[ptr UncheckedArray[Vec3[T]]](addr wFall.pos[0])
  ctxFall.vel = cast[ptr UncheckedArray[Vec3[T]]](addr wFall.vel[0])
  ctxFall.sbPos = cast[ptr UncheckedArray[Vec3[T]]](addr wFall.sbPos[0])
  ctxFall.sbNormal = cast[ptr UncheckedArray[Vec3[T]]](addr wFall.sbNormal[0])
  let tauFallbackDirect = evalLocalWallShear(addr ctxFall, 0, 0)
  let fallbackErr = abs(tauFallbackDirect - tauExact) / tauExact
  echo &"[T1 SHEAR] Couette maxRelErr={maxTauRelErr:.3e} | FallbackDirectErr={fallbackErr:.3e} | GrazingClamp={tauGrazing:.6f} Pa (expected={tauGrazingExpected:.6f}, err={grazingErr:.3e})"
  when T is float64:
    doAssert maxTauRelErr < 1e-13
    doAssert grazingErr < 1e-13
  else:
    doAssert maxTauRelErr < 1e-5
    doAssert grazingErr < 1e-5
  sh.update(maxTauRelErr); sh.update(tauGrazing)

  # --- T2: Partheniades (1965) Threshold Sharpness & Monotonicity ---
  var cfgP = defaultWallSootSpallation[T](enabled = true)
  cfgP.mode = wsePartheniades
  cfgP.tauCrit0 = T(5.0)
  cfgP.deltaWeakRef = T(0.0) # disable thickness weakening for pure analytical check
  cfgP.erodibilityM = T(2.0e-4)
  cfgP.erosionExp = T(1.0)
  let aP = 1.0e-4
  let v0P = 1.0e-7
  let dtP = 0.1
  let ratios = [0.0, 0.5, 0.9999, 1.0, 1.0001, 1.5, 2.0, 4.0]
  var prevDv = -1.0
  var maxParthErr = 0.0
  for r in ratios:
    let st = evalWallSootSpallationStep(cfgP, v0P, aP, r * 5.0, 0.0, dtP)
    let exactDv = if r <= 1.0: 0.0 else: min(v0P, (2.0e-4 * (r - 1.0) * aP / 1800.0) * dtP)
    if r <= 1.0:
      doAssert st.dvTotal == 0.0
    else:
      maxParthErr = max(maxParthErr, abs(st.dvTotal - exactDv) / exactDv)
    doAssert st.dvTotal >= prevDv
    prevDv = st.dvTotal
  # Depletion clamp test
  let stDep = evalWallSootSpallationStep(cfgP, 1.0e-12, aP, 50.0, 0.0, 10.0)
  doAssert stDep.dvTotal == 1.0e-12
  echo &"[T2 PARTHENIADES] Exact zero below tauCrit, monotonic, maxSlopeRelErr={maxParthErr:.3e}, depletionClampOK=true"
  sh.update(maxParthErr)

  # --- T3: Kern & Seaton (1959) Exact Analytical Asymptotic ODE & dt-Invariance ---
  var cfgKS = defaultWallSootSpallation[T](enabled = true)
  cfgKS.mode = wseKernSeaton
  cfgKS.tauCrit0 = T(0.0) # classical Kern-Seaton
  cfgKS.betaKs = T(0.02)  # 1/(Pa*s)
  let tauKS = 5.0         # lambda = beta * tau = 0.1 1/s
  let mDotDep = 1.0e-4    # kg/(m^2*s)
  let mInf = mDotDep / (0.02 * tauKS) # 1.0e-3 kg/m^2
  let tEnd = 30.0
  # Compare pure decay from m0 = mInf (exact exponential) at dt=0.01 vs dt=1.0
  var vSmall = (mInf * aP) / 1800.0
  for step in 0 ..< 3000:
    let st = evalWallSootSpallationStep(cfgKS, vSmall, aP, tauKS, 0.0, 0.01)
    vSmall -= st.dvTotal
  var vLarge = (mInf * aP) / 1800.0
  for step in 0 ..< 30:
    let st = evalWallSootSpallationStep(cfgKS, vLarge, aP, tauKS, 0.0, 1.0)
    vLarge -= st.dvTotal
  let vExactDecay = ((mInf * aP) / 1800.0) * exp(-0.1 * tEnd)
  let ksErrSmall = abs(vSmall - vExactDecay) / vExactDecay
  let ksErrLarge = abs(vLarge - vExactDecay) / vExactDecay

  # Coupled deposition + Kern-Seaton asymptotic approach (midpoint / Strang split)
  var vAsym = 0.0
  let vDepStep = (mDotDep * aP / 1800.0) * 0.01
  for step in 0 ..< 5000: # t = 50 s -> 1 - exp(-5) = 0.993262
    vAsym += 0.5 * vDepStep
    let st = evalWallSootSpallationStep(cfgKS, vAsym, aP, tauKS, 0.0, 0.01)
    vAsym -= st.dvTotal
    vAsym += 0.5 * vDepStep
  let mAsymNum = (vAsym * 1800.0) / aP
  let mAsymExact = mInf * (1.0 - exp(-0.1 * 50.0))
  let ksAsymErr = abs(mAsymNum - mAsymExact) / mAsymExact
  echo &"[T3 KERN-SEATON] Decay err(dt=0.01)={ksErrSmall:.3e}, err(dt=1.0)={ksErrLarge:.3e} | Asymptotic(50s) err={ksAsymErr:.3e}"
  when T is float64:
    doAssert ksErrSmall < 1e-12
    doAssert ksErrLarge < 1e-12
    doAssert ksAsymErr < 1e-6
  else:
    doAssert ksErrSmall < 1e-5
    doAssert ksErrLarge < 1e-5
    doAssert ksAsymErr < 1e-4
  sh.update(ksErrLarge); sh.update(ksAsymErr)

  # --- T4: Loo & Bridgwater (1985) Thermal-Shock & Thickness Weakening ---
  var cfgTh = defaultWallSootSpallation[T](enabled = true)
  cfgTh.mode = wseCombinedSpallation
  cfgTh.enableThermalShock = true
  cfgTh.tauCrit0 = T(10.0)
  cfgTh.deltaWeakRef = T(2.0e-4)
  cfgTh.eCakePa = T(1.0e8)
  cfgTh.nuCake = T(0.25)
  cfgTh.deltaAlphaTh = T(1.2e-5)
  cfgTh.gCritJm2 = T(0.02)
  cfgTh.kThermalDelam = T(2.0)

  # Thin cake (delta = 5e-5 m) vs thick cake (delta = 4e-4 m) at deltaT = 600 K:
  # G_th = 1e8 * (1.2e-5 * 600)^2 * delta / 1.5 = 3456.0 * delta
  # At delta = 5e-5 -> G_th = 0.1728 > 0.02; let's test deltaT = 200 K (G_th = 384*delta):
  #   delta=4e-5 -> G_th=0.01536 -> xi=0.768 (< 1, softened but no zero-shear spall)
  #   delta=1e-4 -> G_th=0.03840 -> xi=1.920 (> 1, spontaneous zero-shear delamination!)
  let vSub = (1.0 - 0.96) * 4.0e-5 * aP
  let vSup = (1.0 - 0.96) * 1.0e-4 * aP
  let stSub = evalWallSootSpallationStep(cfgTh, vSub, aP, 0.0, 200.0, 0.1)
  let stSup = evalWallSootSpallationStep(cfgTh, vSup, aP, 0.0, 200.0, 0.1)
  let xiSubExact = (1.0e8 * pow(1.2e-5 * 200.0, 2.0) * 4.0e-5) / (1.5 * 0.02)
  let xiSupExact = (1.0e8 * pow(1.2e-5 * 200.0, 2.0) * 1.0e-4) / (1.5 * 0.02)
  let xiErr = abs(stSup.xiThermal - xiSupExact) / xiSupExact
  doAssert stSub.xiThermal < 1.0 and stSub.dvTotal == 0.0
  doAssert stSub.tauCritEff < 10.0 # weakened by both thickness & thermal stress
  doAssert stSup.xiThermal > 1.0 and stSup.dvTotal > 0.0 and stSup.dvPart == stSup.dvTotal
  echo &"[T4 THERMAL-SHOCK] Subcrit(xi={stSub.xiThermal:.4f}, tauCritEff={stSub.tauCritEff:.4f} Pa, dV={stSub.dvTotal:.3e}) | Supercrit(xi={stSup.xiThermal:.4f}, err={xiErr:.3e}, zeroShearSpall={stSup.dvTotal/vSup*100.0:.2f}%)"
  sh.update(stSub.tauCritEff); sh.update(stSup.dvTotal)

  # --- T5: Full 3D Coupled PBF Spallation, Capacity Limiter, Conservation, Drag & Thermal/Optical Restore ---
  var cfg3D = defaultWallSootSpallation[T](enabled = true)
  cfg3D.mode = wseCombinedSpallation
  cfg3D.tauCrit0 = T(4.0)
  cfg3D.gammaSpall = T(2.0) # tauSpall = 8.0 Pa; Couette tauW = 12.5 Pa > tauSpall
  cfg3D.erodibilityM = T(5.0e-4)
  cfg3D.kSpall = T(1.5)
  cfg3D.enableThermalShock = true
  cfg3D.eCakePa = T(5.0e7)
  cfg3D.deltaAlphaTh = T(1.0e-5)
  cfg3D.gCritJm2 = T(0.05)
  cfg3D.fvCap = T(0.02) # tight capacity cap to exercise Pass 1c limiter!
  cfg3D.applyDragImpulse = true

  let initFoul = 2.0e-8 # solid vol per boundary node (delta_cake = 2e-8 / (0.04 * 1e-4) = 5 mm thick!)
  var wS = initChannelWorld[T](250.0, initFoul, useExplicitNormal = true, tGasK = 900.0, tWallK = 350.0)
  let vTot0 = totalSolidVol(wS)

  # Record initial momentum, kinetic energy, fouled thermal conductance, and optical Beer-Lambert transmittance
  var px0 = 0.0; var ek0 = 0.0
  for i in 0 ..< wS.nf:
    let vx = float64(wS.vel[i].x)
    px0 += float64(wS.pMass) * vx
    ek0 += 0.5 * float64(wS.pMass) * vx * vx

  let sfTh = defaultSootFoulingThermal[T](enabled = true)
  let kCake = evalSootDepositConductivity(sfTh, T(625.0))
  let aNode = T(1.0e-4)
  let gClean = T(0.01) # W/K per patch
  let dCake0 = evalCakeThicknessFromSolidVol(wS.sbFoulVol[27], aNode, sfTh.porosity)
  let gEff0 = evalFouledRobinWallConductance(gClean, aNode, dCake0 / kCake)
  let beerTrans0 = exp(-5.0e5 * float64(wS.sbFoulVol[27]) / float64(aNode)) # optical soot transmittance

  for step in 0 ..< 20:
    applyWallSootSpallationSubstep(wS, cfg3D, T(0.05), nil)

  let vTot1 = totalSolidVol(wS)
  let volConsErr = abs(vTot1 - vTot0) / vTot0
  var maxFvSum = 0.0; var totSootV = 0.0; var totPartV = 0.0
  var px1 = 0.0; var ek1 = 0.0
  for i in 0 ..< wS.nf:
    let sFv = float64(wS.sootFv[i]); let pFv = float64(wS.partFv[i])
    doAssert sFv >= 0.0 and pFv >= 0.0
    maxFvSum = max(maxFvSum, sFv + pFv)
    let vi = float64(wS.pMass) / float64(wS.rho[i])
    totSootV += vi * sFv; totPartV += vi * pFv
    let mEff = float64(wS.pMass) + 1800.0 * vi * (sFv + pFv)
    let vx = float64(wS.vel[i].x)
    px1 += mEff * vx
    ek1 += 0.5 * mEff * vx * vx
  for b in 0 ..< wS.ns:
    doAssert float64(wS.sbFoulVol[b]) >= 0.0

  doAssert maxFvSum <= float64(cfg3D.fvCap) + 1e-6
  doAssert totSootV > 0.0 and totPartV > 0.0 # both fine sootFv and coarse flake partFv populated
  doAssert ek1 <= ek0 + 1e-12 # strictly dissipative entrainment drag

  let dCake1 = evalCakeThicknessFromSolidVol(wS.sbFoulVol[27], aNode, sfTh.porosity)
  let gEff1 = evalFouledRobinWallConductance(gClean, aNode, dCake1 / kCake)
  let beerTrans1 = exp(-5.0e5 * float64(wS.sbFoulVol[27]) / float64(aNode))
  doAssert float64(gEff1) > float64(gEff0) # thermal conductance restored!
  doAssert beerTrans1 > beerTrans0         # optical surface restored!

  # Parallel determinism S == T1 == T4 == T8
  let hashS = hashWorld(wS)
  var hashesPar: array[3, uint64]
  let tCounts = [1, 4, 8]
  for ti in 0 ..< 3:
    var pool = initForkJoinPool(tCounts[ti])
    var wP = initChannelWorld[T](250.0, initFoul, useExplicitNormal = true, tGasK = 900.0, tWallK = 350.0)
    for step in 0 ..< 20:
      applyWallSootSpallationSubstep(wP, cfg3D, T(0.05), addr pool)
    hashesPar[ti] = hashWorld(wP)
    shutdown(pool)
    doAssert hashesPar[ti] == hashS

  echo &"[T5 3D-COUPLED] volConsErr={volConsErr:.3e} | max(soot+part)={maxFvSum:.6f} <= cap({float64(cfg3D.fvCap):.3f}) | sootV={totSootV:.3e}, partV={totPartV:.3e}"
  let momErr = abs(px1 - px0) / max(abs(px0), 1e-30)
  echo &"[T5 DRAG+RESTORE] momConsErr={momErr:.3e}, dKE={ek1 - ek0:.3e} J (<=0) | G_eff: {float64(gEff0):.4e} -> {float64(gEff1):.4e} W/K ({float64(gEff1)/float64(gEff0):.2f}x) | OptTrans: {beerTrans0:.3e} -> {beerTrans1:.3e}"
  echo &"[T5 PARALLEL] S==T1==T4==T8 bitwise EXACT: 0x{hashS:016x}"
  when T is float64:
    doAssert volConsErr < 1e-14
  else:
    doAssert volConsErr < 1e-5
  updateWorld(sh, wS)

  # --- T6: Zero Steady-State Heap Allocations (500 Substeps) ---
  var wBench = initChannelWorld[T](250.0, initFoul, useExplicitNormal = true)
  applyWallSootSpallationSubstep(wBench, cfg3D, T(0.01), nil) # warmup
  let memBefore = getOccupiedMem()
  when defined(nimAllocStats):
    let stBefore = getAllocStats()
  for it in 0 ..< 500:
    # Reset wall fouling & fluid fv in-place so spallation stays active every iteration
    for b in 0 ..< wBench.ns: wBench.sbFoulVol[b] = T(initFoul)
    for i in 0 ..< wBench.nf: wBench.sootFv[i] = T(0.0); wBench.partFv[i] = T(0.0)
    applyWallSootSpallationSubstep(wBench, cfg3D, T(0.01), nil)
  let memDelta = getOccupiedMem() - memBefore
  when defined(nimAllocStats):
    let stDeltaStr = $(getAllocStats() - stBefore)
    echo &"[T6 ALLOC] 500 steady-state substeps: memDelta={memDelta} B, allocs={stDeltaStr}"
    doAssert stDeltaStr == "(allocCount: 0, deallocCount: 0)"
  else:
    echo &"[T6 ALLOC] 500 steady-state substeps: memDelta={memDelta} B"

  updateWorld(sh, wBench)
  let finalHash = sh.finish()
  echo &"[T6 HASH] {label} stateHash = 0x{finalHash:016x}"

when isMainModule:
  runSuite[float64]("float64")
  runSuite[float32]("float32")
