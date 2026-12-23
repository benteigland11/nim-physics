# Cycle 145 (Slot 1 — Build Slice 37 Research Part B) Live Prototype:
# Spalled Flake Transport, Slip Settling & Secondary Re-Deposition
# Imports live src/nim_physics modules and verifies T1..T7 in float64 & float32.

import std/[math, monotimes, times, strformat]
import nim_physics/math/vec3
import nim_physics/fluid/[kernels, rheology]
import nim_physics/determinism

const MaxFlakeSizeBins* = 4

type
  FlakeDragModel* = enum
    fdmStokes           ## Analytical Stokes law: Cd = 24 / Re_p
    fdmSchillerNaumann  ## Schiller & Naumann (1933) sphere drag + Newton plateau (0.44)
    fdmHaiderLevenspiel ## Haider & Levenspiel (1989) non-spherical platelet drag (psi in [0.2, 1])

  FlakeSizeBin*[T: SomeFloat] = object
    diameterM*: T       ## Volume-equivalent flake diameter d_p [m]
    sphericity*: T      ## Wadell sphericity psi in [0.2, 1.0] (1.0 = sphere, ~0.4-0.7 = flake)
    rhoFlake*: T        ## Apparent flake density [kg/m^3] (<= 0 falls back to cfg.rhoFlake)
    spallFrac*: T       ## Routing weight of newly spalled flakes into this bin (sum = 1)

  FlakeTransportDef*[T: SomeFloat] = object
    enabled*: bool
    dragModel*: FlakeDragModel
    flakeDiameterM*: T        ## Single-bin d_p [m], default 100e-6 (100 um)
    sphericity*: T            ## Single-bin Wadell sphericity psi, default 0.6
    rhoFlake*: T              ## Apparent flake density [kg/m^3], default 1200.0
    alphaPack*: T             ## Maximum packing volume fraction, default 0.50
    enableHindered*: bool     ## Richardson-Zaki (1954) / Rowe (1987) hindered settling, default true
    enableBuoyancyFeedback*: bool ## Mixture buoyancy acceleration on carrier fluid, default true
    enableWallRedeposit*: bool    ## Secondary re-deposition onto static walls, default true
    enableTurbImpaction*: bool    ## Wood (1981) turbulent eddy-impaction velocity, default false
    tauStickPa*: T            ## Critical shear stress for wall sticking [Pa], default 4.0
    stickProb0*: T            ## Baseline quiescent sticking probability in [0, 1], default 0.8
    stickExp*: T              ## Shear sticking decay exponent p_s >= 1, default 1.0
    requireColdWall*: bool    ## If true, zero re-deposition when Tw >= Tg, default false
    coldWallTempRefK*: T      ## Reference delta-T for cold-wall affinity [K], default 300.0
    coldWallAffinityBeta*: T  ## Cold-wall affinity slope beta >= 0, default 0.5
    coldWallAffinityMax*: T   ## Maximum cold-wall affinity multiplier >= 1, default 2.0
    wallGapMin*: T            ## Minimum wall gap clamp [m], default 1e-4
    nBins*: int32             ## 1 = single-bin partFv; 2..4 = polydisperse partFvBins
    bins*: array[MaxFlakeSizeBins, FlakeSizeBin[T]]

  FlakeTerminalResult* = object
    vTerm*: float64
    reP*: float64
    cd*: float64
    archimedes*: float64

func defaultFlakeTransport*[T: SomeFloat](enabled = false): FlakeTransportDef[T] {.inline.} =
  FlakeTransportDef[T](
    enabled: enabled,
    dragModel: fdmHaiderLevenspiel,
    flakeDiameterM: T(100.0e-6),
    sphericity: T(0.6),
    rhoFlake: T(1200.0),
    alphaPack: T(0.50),
    enableHindered: true,
    enableBuoyancyFeedback: true,
    enableWallRedeposit: true,
    enableTurbImpaction: false,
    tauStickPa: T(4.0),
    stickProb0: T(0.8),
    stickExp: T(1.0),
    requireColdWall: false,
    coldWallTempRefK: T(300.0),
    coldWallAffinityBeta: T(0.5),
    coldWallAffinityMax: T(2.0),
    wallGapMin: T(1.0e-4),
    nBins: 1'i32,
  )

func evalHaiderLevenspielCoeffs(psiIn: float64): tuple[a, b, c, d: float64] {.inline.} =
  let psi = clamp(psiIn, 0.2, 1.0)
  let psi2 = psi * psi
  let psi3 = psi2 * psi
  let a = exp(2.3288 - 6.4581 * psi + 2.4486 * psi2)
  let b = 0.0964 + 0.5565 * psi
  let c = exp(4.905 - 13.8944 * psi + 18.4222 * psi2 - 10.2599 * psi3)
  let d = exp(1.4681 + 12.2584 * psi - 20.7322 * psi2 + 15.8855 * psi3)
  (a, b, c, d)

func evalFlakeDragCoeff*(model: FlakeDragModel; rePIn, psiIn: float64): float64 {.inline.} =
  let re = max(rePIn, 1e-12)
  case model
  of fdmStokes:
    24.0 / re
  of fdmSchillerNaumann:
    if re <= 1000.0:
      (24.0 / re) * (1.0 + 0.15 * pow(re, 0.687))
    else:
      0.44
  of fdmHaiderLevenspiel:
    let (a, b, c, d) = evalHaiderLevenspielCoeffs(psiIn)
    (24.0 / re) * (1.0 + a * pow(re, b)) + c / (1.0 + d / re)

func evalFlakeTerminalSpeed*(
  model: FlakeDragModel;
  dP, psiIn, rhoP, rhoF, muF, gMag: float64;
): FlakeTerminalResult {.inline.} =
  if dP <= 0.0 or rhoF <= 0.0 or muF <= 0.0 or gMag <= 0.0:
    return FlakeTerminalResult()
  let dRho = abs(rhoP - rhoF)
  if dRho <= 0.0:
    return FlakeTerminalResult()
  let ar = (rhoF * dRho * gMag * dP * dP * dP) / (muF * muF)
  let rhs = (4.0 / 3.0) * ar
  var re: float64
  case model
  of fdmStokes:
    re = ar / 18.0
  of fdmSchillerNaumann:
    let reNewton = sqrt(rhs / 0.44)
    if reNewton > 1000.0 and 0.44 * 1000.0 * 1000.0 <= rhs:
      # Check if Schiller-Naumann at Re=1000 is below rhs
      let f1000 = 24.0 * 1000.0 * (1.0 + 0.15 * pow(1000.0, 0.687))
      if rhs >= f1000:
        re = reNewton
      else:
        re = min(ar / 18.0, 1000.0)
        for _ in 0 ..< 16:
          let rp = pow(max(re, 1e-18), 0.687)
          let f = 24.0 * re * (1.0 + 0.15 * rp) - rhs
          let df = 24.0 * (1.0 + 0.15 * 1.687 * rp)
          let step = f / df
          re = clamp(re - step, 1e-18, 1000.0)
          if abs(step) <= 1e-14 * max(re, 1e-18): break
    else:
      re = min(ar / 18.0, reNewton)
      for _ in 0 ..< 16:
        let rp = pow(max(re, 1e-18), 0.687)
        let f = 24.0 * re * (1.0 + 0.15 * rp) - rhs
        let df = 24.0 * (1.0 + 0.15 * 1.687 * rp)
        let step = f / df
        re = clamp(re - step, 1e-18, 1000.0)
        if abs(step) <= 1e-14 * max(re, 1e-18): break
  of fdmHaiderLevenspiel:
    let (a, b, c, d) = evalHaiderLevenspielCoeffs(psiIn)
    let reStokes = ar / 18.0
    let reNewton = sqrt(rhs / max(c, 0.2))
    re = min(reStokes, reNewton)
    if re <= 0.0: re = 1e-18
    for _ in 0 ..< 24:
      let r = max(re, 1e-18)
      let rb = pow(r, b)
      let denom = r + d
      let f = 24.0 * r * (1.0 + a * rb) + (c * r * r * r) / denom - rhs
      let df = 24.0 * (1.0 + a * (1.0 + b) * rb) + c * r * r * (2.0 * r + 3.0 * d) / (denom * denom)
      let step = f / df
      var nextRe = r - step
      if nextRe <= 0.0: nextRe = 0.5 * r
      re = nextRe
      if abs(step) <= 1e-14 * max(re, 1e-18): break
  let cd = evalFlakeDragCoeff(model, re, psiIn)
  let vTerm = (re * muF) / (rhoF * dP)
  FlakeTerminalResult(vTerm: vTerm, reP: re, cd: cd, archimedes: ar)

func evalRichardsonZakiExp*(reP: float64): float64 {.inline.} =
  ## Rowe (1987) smooth C^infty fit to Richardson & Zaki (1954):
  ## n_RZ -> 4.70 as Re_p -> 0; n_RZ -> 2.35 as Re_p -> inf.
  let t = 0.175 * pow(max(reP, 0.0), 0.75)
  (4.7 + 2.35 * t) / (1.0 + t)

func evalFlakeDriftVelScalar*(
  model: FlakeDragModel;
  dP, psiIn, rhoP, rhoF, muF, gMag, alphaTot, alphaPack: float64;
  enableHindered: bool;
): float64 {.inline.} =
  ## Signed scalar drift velocity along +g (positive = settling, negative = creaming).
  if alphaTot >= alphaPack or alphaPack <= 0.0:
    return 0.0
  let res = evalFlakeTerminalSpeed(model, dP, psiIn, rhoP, rhoF, muF, gMag)
  let sgn = if rhoP >= rhoF: 1.0 else: -1.0
  let hindrance =
    if enableHindered:
      let nRz = evalRichardsonZakiExp(res.reP)
      let voidRatio = clamp(1.0 - alphaTot / alphaPack, 0.0, 1.0)
      pow(voidRatio, nRz + 1.0)
    else:
      clamp(1.0 - alphaTot / alphaPack, 0.0, 1.0)
  sgn * res.vTerm * hindrance

func evalWoodTurbImpactionVel*(rhoP, dP, rhoF, muF, tauWall: float64): float64 {.inline.} =
  ## Wood (1981) turbulent eddy-impaction wall deposition velocity [m/s].
  if tauWall <= 0.0 or rhoF <= 0.0 or muF <= 0.0 or dP <= 0.0 or rhoP <= 0.0:
    return 0.0
  let uStar = sqrt(tauWall / rhoF)
  let tauPPlus = (rhoP * rhoF * dP * dP * uStar * uStar) / (18.0 * muF * muF)
  let vdPlus = min(0.13, 4.5e-4 * tauPPlus * tauPPlus)
  uStar * vdPlus

func evalFlakeWallStickingProb*[T: SomeFloat](
  cfg: FlakeTransportDef[T];
  tauWall, tFluidK, tWallK: float64;
): float64 {.inline.} =
  let tauStick = float64(cfg.tauStickPa)
  if tauStick <= 0.0 or tauWall >= tauStick:
    return 0.0
  if cfg.requireColdWall and tWallK >= tFluidK:
    return 0.0
  let p0 = clamp(float64(cfg.stickProb0), 0.0, 1.0)
  let pExp = max(float64(cfg.stickExp), 1.0)
  let shearFac = pow(clamp(1.0 - tauWall / tauStick, 0.0, 1.0), pExp)
  var coldFac = 1.0
  let tRef = float64(cfg.coldWallTempRefK)
  let beta = max(float64(cfg.coldWallAffinityBeta), 0.0)
  let cMax = max(float64(cfg.coldWallAffinityMax), 1.0)
  if tRef > 0.0 and beta > 0.0 and tFluidK > tWallK:
    coldFac = min(1.0 + beta * (tFluidK - tWallK) / tRef, cMax)
  clamp(p0 * shearFac * coldFac, 0.0, 1.0)

func wendlandC2GradOverR(r2, h: float64): float64 {.inline.} =
  ## Returns dW/dr / r (<= 0) for 3D Wendland C2 kernel.
  let h2 = h * h
  if r2 >= h2: return 0.0
  let q = sqrt(r2) / h
  let omq = 1.0 - q
  let alpha = 21.0 / (2.0 * PI * h2 * h)
  # W(q) = alpha * (1 - q)^4 * (4q + 1); dW/dq = -20 * alpha * q * (1 - q)^3
  # dW/dr / r = (dW/dq / h) / (q * h) = -20 * alpha * (1 - q)^3 / h^2
  -20.0 * alpha * (omq * omq * omq) / h2

# --- 3D Lattice Column Simulation Kernel (zero-alloc steady-state) ---
type
  ColSim[T: SomeFloat] = object
    nf, ns: int
    h, dx, vol: float64
    rhoF, muF: float64
    gVec: Vec3[float64]
    pos: seq[Vec3[float64]]
    temp: seq[float64]
    partFv: seq[T]
    partFvBins: seq[array[MaxFlakeSizeBins, T]]
    fvNext: seq[T]
    fvBinsNext: seq[array[MaxFlakeSizeBins, T]]
    phi: seq[float64]
    vDrift: seq[Vec3[float64]]
    # CSR neighbor lists
    ffOff, ffIdx: seq[int32]
    sbPos, sbNorm: seq[Vec3[float64]]
    sbVol, sbTemp, sbTau: seq[float64]
    sbFoulVol: seq[T]
    sbOff, sbIdx: seq[int32]

proc buildColumn[T: SomeFloat](nx, ny, nz: int; dx, h: float64; addWalls: bool; floorTau, floorTemp: float64): ColSim[T] =
  result.dx = dx
  result.h = h
  result.vol = dx * dx * dx
  result.rhoF = 1.2
  result.muF = 1.8e-5
  result.gVec = vec3(0.0, -9.81, 0.0)
  for ix in 0 ..< nx:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        result.pos.add(vec3((float64(ix) + 0.5) * dx, (float64(iy) + 0.5) * dx, (float64(iz) + 0.5) * dx))
        result.temp.add(600.0)
  result.nf = result.pos.len
  result.partFv = newSeq[T](result.nf)
  result.partFvBins = newSeq[array[MaxFlakeSizeBins, T]](result.nf)
  result.fvNext = newSeq[T](result.nf)
  result.fvBinsNext = newSeq[array[MaxFlakeSizeBins, T]](result.nf)
  result.phi = newSeq[float64](result.nf)
  result.vDrift = newSeq[Vec3[float64]](result.nf)

  if addWalls:
    # Floor layers (iy = -1, -2) with upward normal +y, and Ceiling layers (iy = ny, ny+1) with downward normal -y
    for layer in 1 .. 2:
      for ix in 0 ..< nx:
        for iz in 0 ..< nz:
          # Floor
          result.sbPos.add(vec3((float64(ix) + 0.5) * dx, (-float64(layer) + 0.5) * dx, (float64(iz) + 0.5) * dx))
          result.sbNorm.add(vec3(0.0, 1.0, 0.0))
          result.sbVol.add(result.vol)
          result.sbTemp.add(floorTemp)
          result.sbTau.add(floorTau)
          result.sbFoulVol.add(T(0))
          # Ceiling
          result.sbPos.add(vec3((float64(ix) + 0.5) * dx, (float64(ny + layer - 1) + 0.5) * dx, (float64(iz) + 0.5) * dx))
          result.sbNorm.add(vec3(0.0, -1.0, 0.0))
          result.sbVol.add(result.vol)
          result.sbTemp.add(floorTemp)
          result.sbTau.add(0.0)
          result.sbFoulVol.add(T(0))
  result.ns = result.sbPos.len

  let h2 = h * h
  result.ffOff = newSeq[int32](result.nf + 1)
  for i in 0 ..< result.nf:
    result.ffOff[i] = int32(result.ffIdx.len)
    for j in 0 ..< result.nf:
      if j == i: continue
      let d = result.pos[i] - result.pos[j]
      if d.x*d.x + d.y*d.y + d.z*d.z < h2:
        result.ffIdx.add(int32(j))
  result.ffOff[result.nf] = int32(result.ffIdx.len)

  result.sbOff = newSeq[int32](result.nf + 1)
  for i in 0 ..< result.nf:
    result.sbOff[i] = int32(result.sbIdx.len)
    for b in 0 ..< result.ns:
      let d = result.pos[i] - result.sbPos[b]
      if d.x*d.x + d.y*d.y + d.z*d.z < h2:
        result.sbIdx.add(int32(b))
  result.sbOff[result.nf] = int32(result.sbIdx.len)

proc stepFlakeTransportBin[T: SomeFloat](
  s: var ColSim[T];
  cfg: FlakeTransportDef[T];
  dt: float64;
  binIdx: int;
  dP, psi, rhoP: float64;
  useBins: bool;
) =
  let nf = s.nf
  let gMag = sqrt(s.gVec.x*s.gVec.x + s.gVec.y*s.gVec.y + s.gVec.z*s.gVec.z)
  let gHat = if gMag > 0.0: vec3(s.gVec.x/gMag, s.gVec.y/gMag, s.gVec.z/gMag) else: vec3(0.0, 0.0, 0.0)
  let aPack = float64(cfg.alphaPack)
  let invPack = if aPack > 1e-12: 1.0 / aPack else: 0.0

  # Precompute per-particle drift velocity using total partFv for Masliyah-Lockett-Bassoon hindrance
  for i in 0 ..< nf:
    let alphaTot = float64(s.partFv[i])
    let vs = evalFlakeDriftVelScalar(cfg.dragModel, dP, psi, rhoP, s.rhoF, s.muF, gMag, alphaTot, aPack, cfg.enableHindered)
    s.vDrift[i] = vec3(vs * gHat.x, vs * gHat.y, vs * gHat.z)

  template getFv(idx: int): float64 =
    if useBins: float64(s.partFvBins[idx][binIdx]) else: float64(s.partFv[idx])

  # Pass 1: total outgoing rate & positivity limiter phi[i]
  for i in 0 ..< nf:
    var outRate = 0.0
    for e in int(s.ffOff[i]) ..< int(s.ffOff[i + 1]):
      let j = int(s.ffIdx[e])
      let dx = s.pos[j].x - s.pos[i].x
      let dy = s.pos[j].y - s.pos[i].y
      let dz = s.pos[j].z - s.pos[i].z
      let r2 = dx*dx + dy*dy + dz*dz
      let gw = -wendlandC2GradOverR(r2, s.h)
      let vx = 0.5 * (s.vDrift[i].x + s.vDrift[j].x)
      let vy = 0.5 * (s.vDrift[i].y + s.vDrift[j].y)
      let vz = 0.5 * (s.vDrift[i].z + s.vDrift[j].z)
      let u = 2.0 * s.vol * s.vol * gw * (vx*dx + vy*dy + vz*dz)
      if u > 0.0:
        let headroomJ = clamp(1.0 - float64(s.partFv[j]) * invPack, 0.0, 1.0)
        outRate += u * headroomJ
    if cfg.enableWallRedeposit and s.ns > 0:
      for e in int(s.sbOff[i]) ..< int(s.sbOff[i + 1]):
        let b = int(s.sbIdx[e])
        let dx = s.pos[i].x - s.sbPos[b].x
        let dy = s.pos[i].y - s.sbPos[b].y
        let dz = s.pos[i].z - s.sbPos[b].z
        let r2 = dx*dx + dy*dy + dz*dz
        let gw = -wendlandC2GradOverR(r2, s.h)
        let n = s.sbNorm[b]
        let dNorm = dx*n.x + dy*n.y + dz*n.z
        if dNorm > 0.0:
          let vGrav = max(0.0, -(s.vDrift[i].x*n.x + s.vDrift[i].y*n.y + s.vDrift[i].z*n.z))
          let vTurb = if cfg.enableTurbImpaction: evalWoodTurbImpactionVel(rhoP, dP, s.rhoF, s.muF, s.sbTau[b]) else: 0.0
          let pStick = evalFlakeWallStickingProb(cfg, s.sbTau[b], s.temp[i], s.sbTemp[b])
          let vEff = pStick * (vGrav + vTurb)
          if vEff > 0.0:
            outRate += 2.0 * s.vol * s.sbVol[b] * gw * dNorm * vEff
    let denom = dt * outRate
    s.phi[i] = if denom > s.vol: s.vol / denom else: 1.0

  # Pass 2: conservative fluid-fluid & fluid-wall update
  for i in 0 ..< nf:
    var netVol = 0.0
    let fvI = getFv(i)
    for e in int(s.ffOff[i]) ..< int(s.ffOff[i + 1]):
      let j = int(s.ffIdx[e])
      let dx = s.pos[j].x - s.pos[i].x
      let dy = s.pos[j].y - s.pos[i].y
      let dz = s.pos[j].z - s.pos[i].z
      let r2 = dx*dx + dy*dy + dz*dz
      let gw = -wendlandC2GradOverR(r2, s.h)
      let vx = 0.5 * (s.vDrift[i].x + s.vDrift[j].x)
      let vy = 0.5 * (s.vDrift[i].y + s.vDrift[j].y)
      let vz = 0.5 * (s.vDrift[i].z + s.vDrift[j].z)
      let u = 2.0 * s.vol * s.vol * gw * (vx*dx + vy*dy + vz*dz)
      if u > 0.0:
        let headroomJ = clamp(1.0 - float64(s.partFv[j]) * invPack, 0.0, 1.0)
        netVol -= dt * s.phi[i] * (u * headroomJ) * fvI
      elif u < 0.0:
        let headroomI = clamp(1.0 - float64(s.partFv[i]) * invPack, 0.0, 1.0)
        netVol += dt * s.phi[j] * ((-u) * headroomI) * getFv(j)
    if cfg.enableWallRedeposit and s.ns > 0 and fvI > 0.0:
      for e in int(s.sbOff[i]) ..< int(s.sbOff[i + 1]):
        let b = int(s.sbIdx[e])
        let dx = s.pos[i].x - s.sbPos[b].x
        let dy = s.pos[i].y - s.sbPos[b].y
        let dz = s.pos[i].z - s.sbPos[b].z
        let r2 = dx*dx + dy*dy + dz*dz
        let gw = -wendlandC2GradOverR(r2, s.h)
        let n = s.sbNorm[b]
        let dNorm = dx*n.x + dy*n.y + dz*n.z
        if dNorm > 0.0:
          let vGrav = max(0.0, -(s.vDrift[i].x*n.x + s.vDrift[i].y*n.y + s.vDrift[i].z*n.z))
          let vTurb = if cfg.enableTurbImpaction: evalWoodTurbImpactionVel(rhoP, dP, s.rhoF, s.muF, s.sbTau[b]) else: 0.0
          let pStick = evalFlakeWallStickingProb(cfg, s.sbTau[b], s.temp[i], s.sbTemp[b])
          let vEff = pStick * (vGrav + vTurb)
          if vEff > 0.0:
            let dV = dt * s.phi[i] * (2.0 * s.vol * s.sbVol[b] * gw * dNorm * vEff) * fvI
            netVol -= dV
            s.sbFoulVol[b] = s.sbFoulVol[b] + T(dV)
    let newFv = max(0.0, fvI + netVol / s.vol)
    if useBins:
      s.fvBinsNext[i][binIdx] = T(newFv)
    else:
      s.fvNext[i] = T(newFv)

proc stepFlakeTransport[T: SomeFloat](s: var ColSim[T]; cfg: FlakeTransportDef[T]; dt: float64) =
  if cfg.nBins <= 1:
    stepFlakeTransportBin(s, cfg, dt, 0, float64(cfg.flakeDiameterM), float64(cfg.sphericity), float64(cfg.rhoFlake), false)
    for i in 0 ..< s.nf:
      s.partFv[i] = s.fvNext[i]
  else:
    let nb = min(int(cfg.nBins), MaxFlakeSizeBins)
    for k in 0 ..< nb:
      let b = cfg.bins[k]
      let rhoK = if float64(b.rhoFlake) > 0.0: float64(b.rhoFlake) else: float64(cfg.rhoFlake)
      stepFlakeTransportBin(s, cfg, dt, k, float64(b.diameterM), float64(b.sphericity), rhoK, true)
    for i in 0 ..< s.nf:
      var tot = 0.0
      for k in 0 ..< nb:
        s.partFvBins[i][k] = s.fvBinsNext[i][k]
        tot += float64(s.partFvBins[i][k])
      s.partFv[i] = T(tot)

proc runSuite[T: SomeFloat](label: string) =
  echo &"=== Flake Transport & Re-Deposition Prototype [{label}] ==="
  let rhoF = 1.2; let muF = 1.8e-5; let gMag = 9.81; let rhoP = 1200.0

  # T1: Stokes, Schiller-Naumann, Haider-Levenspiel terminal speed + Archimedes residual
  var maxStokesErr = 0.0
  var maxSnRes = 0.0
  var maxHlRes = 0.0
  for dP in [5e-6, 20e-6, 100e-6, 500e-6, 2e-3, 5e-3]:
    let st = evalFlakeTerminalSpeed(fdmStokes, dP, 1.0, rhoP, rhoF, muF, gMag)
    let exactSt = (rhoP - rhoF) * dP * dP * gMag / (18.0 * muF)
    maxStokesErr = max(maxStokesErr, abs(st.vTerm - exactSt) / exactSt)

    let sn = evalFlakeTerminalSpeed(fdmSchillerNaumann, dP, 1.0, rhoP, rhoF, muF, gMag)
    let snRes = abs(sn.cd * sn.reP * sn.reP - (4.0/3.0)*sn.archimedes) / ((4.0/3.0)*sn.archimedes)
    maxSnRes = max(maxSnRes, snRes)

    for psi in [1.0, 0.8, 0.6, 0.4, 0.25]:
      let hl = evalFlakeTerminalSpeed(fdmHaiderLevenspiel, dP, psi, rhoP, rhoF, muF, gMag)
      let hlRes = abs(hl.cd * hl.reP * hl.reP - (4.0/3.0)*hl.archimedes) / ((4.0/3.0)*hl.archimedes)
      maxHlRes = max(maxHlRes, hlRes)

  let vSphere = evalFlakeTerminalSpeed(fdmHaiderLevenspiel, 500e-6, 1.0, rhoP, rhoF, muF, gMag).vTerm
  let vFlake06 = evalFlakeTerminalSpeed(fdmHaiderLevenspiel, 500e-6, 0.6, rhoP, rhoF, muF, gMag).vTerm
  let vFlake04 = evalFlakeTerminalSpeed(fdmHaiderLevenspiel, 500e-6, 0.4, rhoP, rhoF, muF, gMag).vTerm
  let vCream = evalFlakeDriftVelScalar(fdmSchillerNaumann, 100e-6, 1.0, 0.5, rhoF, muF, gMag, 0.0, 0.5, true)
  assert maxStokesErr < 1e-14
  assert maxSnRes < 1e-13
  assert maxHlRes < 1e-13
  assert vFlake04 < vFlake06 and vFlake06 < vSphere
  assert vCream < 0.0
  echo &"T1 StokesErr={maxStokesErr:.3e} SN_ArRes={maxSnRes:.3e} HL_ArRes={maxHlRes:.3e} v500um(1.0/0.6/0.4)={vSphere:.4f}/{vFlake06:.4f}/{vFlake04:.4f} m/s cream={vCream:.4f}"

  # T2: Richardson-Zaki & Kynch flux curve
  let nRz0 = evalRichardsonZakiExp(1e-6)
  let nRzInf = evalRichardsonZakiExp(1e8)
  let nRzMid = evalRichardsonZakiExp(10.0)
  let aPack = 0.50
  let alphaStar = aPack / (nRzMid + 2.0)
  let jStar = alphaStar * pow(1.0 - alphaStar / aPack, nRzMid + 1.0)
  let jLeft = (alphaStar * 0.99) * pow(1.0 - (alphaStar * 0.99) / aPack, nRzMid + 1.0)
  let jRight = (alphaStar * 1.01) * pow(1.0 - (alphaStar * 1.01) / aPack, nRzMid + 1.0)
  let jAtPack = evalFlakeDriftVelScalar(fdmHaiderLevenspiel, 100e-6, 0.6, rhoP, rhoF, muF, gMag, aPack, aPack, true)
  assert abs(nRz0 - 4.70) < 1e-4 and abs(nRzInf - 2.35) < 1e-4
  assert jStar > jLeft and jStar > jRight and jAtPack == 0.0
  echo &"T2 nRz(0/10/inf)={nRz0:.4f}/{nRzMid:.4f}/{nRzInf:.4f} alphaStar={alphaStar:.5f} jAtPack={jAtPack:.1f}"

  # T3: 3D SPH Upwind Drift-Flux Center-of-Mass Settling Speed & Conservation
  var sim = buildColumn[T](7, 15, 7, 0.02, 0.04, false, 0.0, 300.0)
  var cfg = defaultFlakeTransport[T](enabled = true)
  cfg.dragModel = fdmSchillerNaumann
  cfg.flakeDiameterM = T(80.0e-6)
  cfg.sphericity = T(1.0)
  cfg.rhoFlake = T(1200.0)
  cfg.enableWallRedeposit = false
  let y0 = 10.5 * sim.dx
  let sig = 1.6 * sim.dx
  var vol0 = 0.0; var yCm0 = 0.0
  let x0 = 3.5 * sim.dx
  let z0 = 3.5 * sim.dx
  let sigXZ = 0.8 * sim.dx
  for i in 0 ..< sim.nf:
    let dx0 = sim.pos[i].x - x0
    let dy = sim.pos[i].y - y0
    let dz0 = sim.pos[i].z - z0
    let fv = 1.0e-4 * exp(-0.5 * ((dy*dy)/(sig*sig) + (dx0*dx0 + dz0*dz0)/(sigXZ*sigXZ)))
    sim.partFv[i] = T(fv)
    vol0 += sim.vol * float64(sim.partFv[i])
    yCm0 += sim.vol * float64(sim.partFv[i]) * sim.pos[i].y
  yCm0 /= vol0
  let vAnalytic = evalFlakeDriftVelScalar(cfg.dragModel, 80e-6, 1.0, 1200.0, sim.rhoF, sim.muF, 9.81, 0.0, 0.5, true)
  let dtT3 = 0.005
  for _ in 0 ..< 40:
    stepFlakeTransport(sim, cfg, dtT3)
  var vol1 = 0.0; var yCm1 = 0.0; var minFv = 1e9; var maxFv = 0.0
  for i in 0 ..< sim.nf:
    let fv = float64(sim.partFv[i])
    vol1 += sim.vol * fv
    yCm1 += sim.vol * fv * sim.pos[i].y
    minFv = min(minFv, fv)
    maxFv = max(maxFv, fv)
  yCm1 /= vol1
  let consErrT3 = abs(vol1 - vol0) / vol0
  let vMeas = (yCm0 - yCm1) / (40.0 * dtT3)
  let speedRelErr = abs(vMeas - vAnalytic) / vAnalytic
  assert consErrT3 < (when T is float64: 1e-14 else: 1e-5)
  assert minFv >= 0.0 and maxFv <= 0.5
  assert speedRelErr < 0.025
  # Aggressive CFL > 5 positivity & packing-cap stress check
  var simCfl = buildColumn[T](5, 9, 5, 0.02, 0.04, false, 0.0, 300.0)
  for i in 0 ..< simCfl.nf: simCfl.partFv[i] = T(0.35)
  let cflVol0 = float64(simCfl.nf) * simCfl.vol * 0.35
  for _ in 0 ..< 10: stepFlakeTransport(simCfl, cfg, 0.25)
  var cflVol1 = 0.0; var cflMin = 1e9; var cflMax = 0.0
  for i in 0 ..< simCfl.nf:
    let fv = float64(simCfl.partFv[i])
    cflVol1 += simCfl.vol * fv; cflMin = min(cflMin, fv); cflMax = max(cflMax, fv)
  let cflCons = abs(cflVol1 - cflVol0) / cflVol0
  assert cflMin >= 0.0 and cflMax <= float64(cfg.alphaPack) + 1e-12
  assert cflCons < (when T is float64: 1e-14 else: 1e-5)
  echo &"T3 consErr={consErrT3:.3e} vAnalytic={vAnalytic:.5f} vMeas={vMeas:.5f} relErr={speedRelErr*100.0:.2f}% cflMin={cflMin:.3f} cflMax={cflMax:.3f} cflCons={cflCons:.3e}"

  # T4: Polydisperse 3-Bin Gravitational Sorting
  var sim4 = buildColumn[T](5, 15, 5, 0.02, 0.04, false, 0.0, 300.0)
  var cfg4 = defaultFlakeTransport[T](enabled = true)
  cfg4.enableWallRedeposit = false
  cfg4.nBins = 3
  cfg4.bins[0] = FlakeSizeBin[T](diameterM: T(15e-6), sphericity: T(0.6), rhoFlake: T(1200.0), spallFrac: T(0.3))
  cfg4.bins[1] = FlakeSizeBin[T](diameterM: T(60e-6), sphericity: T(0.6), rhoFlake: T(1200.0), spallFrac: T(0.4))
  cfg4.bins[2] = FlakeSizeBin[T](diameterM: T(160e-6), sphericity: T(0.5), rhoFlake: T(1200.0), spallFrac: T(0.3))
  var binVol0: array[3, float64]
  for i in 0 ..< sim4.nf:
    let dy = sim4.pos[i].y - 10.5 * sim4.dx
    let g = 1.0e-3 * exp(-0.5 * (dy*dy) / (sig*sig))
    for k in 0 ..< 3:
      sim4.partFvBins[i][k] = T(g)
      binVol0[k] += sim4.vol * float64(sim4.partFvBins[i][k])
    sim4.partFv[i] = T(3.0 * g)
  for _ in 0 ..< 30:
    stepFlakeTransport(sim4, cfg4, 0.004)
  var binVol1: array[3, float64]
  var binYcm: array[3, float64]
  var maxSyncErr = 0.0
  for i in 0 ..< sim4.nf:
    var sBin = 0.0
    for k in 0 ..< 3:
      let fv = float64(sim4.partFvBins[i][k])
      binVol1[k] += sim4.vol * fv
      binYcm[k] += sim4.vol * fv * sim4.pos[i].y
      sBin += fv
    maxSyncErr = max(maxSyncErr, abs(float64(sim4.partFv[i]) - sBin))
  var maxBinCons = 0.0
  for k in 0 ..< 3:
    binYcm[k] /= binVol1[k]
    maxBinCons = max(maxBinCons, abs(binVol1[k] - binVol0[k]) / binVol0[k])
  assert binYcm[2] < binYcm[1] and binYcm[1] < binYcm[0]
  assert maxBinCons < (when T is float64: 1e-14 else: 1e-5)
  echo &"T4 Ycm(15/60/160um)={binYcm[0]:.4f}/{binYcm[1]:.4f}/{binYcm[2]:.4f} m maxBinCons={maxBinCons:.3e} syncErr={maxSyncErr:.3e}"

  # T5: Secondary Re-Deposition onto Quiescent Cold Floor vs Ceiling & High-Shear Floor
  proc runWallCase(fTau, fTemp: float64; reqCold: bool): tuple[floorVol, ceilVol, consErr: float64] =
    var s5 = buildColumn[T](5, 8, 5, 0.02, 0.04, true, fTau, fTemp)
    var c5 = defaultFlakeTransport[T](enabled = true)
    c5.flakeDiameterM = T(120e-6)
    c5.requireColdWall = reqCold
    var vInit = 0.0
    for i in 0 ..< s5.nf:
      s5.partFv[i] = T(1.0e-3)
      vInit += s5.vol * float64(s5.partFv[i])
    for _ in 0 ..< 50:
      stepFlakeTransport(s5, c5, 0.005)
    var vFluid = 0.0; var vFloor = 0.0; var vCeil = 0.0
    for i in 0 ..< s5.nf: vFluid += s5.vol * float64(s5.partFv[i])
    for b in 0 ..< s5.ns:
      if s5.sbNorm[b].y > 0.0: vFloor += float64(s5.sbFoulVol[b])
      else: vCeil += float64(s5.sbFoulVol[b])
    (vFloor, vCeil, abs(vFluid + vFloor + vCeil - vInit) / vInit)

  let coldQ = runWallCase(0.0, 300.0, false)
  let isoQ = runWallCase(0.0, 600.0, false)
  let hiShear = runWallCase(6.0, 300.0, false)
  let hotGate = runWallCase(0.0, 600.0, true)
  let vTurbVert = evalWoodTurbImpactionVel(1200.0, 100e-6, 1.2, 1.8e-5, 2.0)
  assert coldQ.floorVol > isoQ.floorVol and isoQ.floorVol > 0.0
  assert coldQ.ceilVol == 0.0 and hiShear.floorVol == 0.0 and hotGate.floorVol == 0.0
  assert coldQ.consErr < (when T is float64: 1e-14 else: 1e-5)
  assert vTurbVert > 0.0
  echo &"T5 coldFloor={coldQ.floorVol:.4e} isoFloor={isoQ.floorVol:.4e} hiShear={hiShear.floorVol:.1f} hotGate={hotGate.floorVol:.1f} ceil={coldQ.ceilVol:.1f} consErr={coldQ.consErr:.3e} woodVturb={vTurbVert:.4e}"

  # T6: Closed-Loop Spallation -> Transport -> Downstream Cold-Wall Re-Deposition
  var spCfg = defaultWallSootSpallation[T](enabled = true)
  var s6 = buildColumn[T](5, 8, 5, 0.02, 0.04, true, 0.5, 300.0)
  var c6 = defaultFlakeTransport[T](enabled = true)
  c6.flakeDiameterM = T(120e-6)
  var upstreamCakeVol = 1.0e-7 # m^3 solid carbon on upstream high-shear wall
  let aPatch = s6.dx * s6.dx
  var fineSootVol = 0.0
  let totalInit = upstreamCakeVol
  for step in 0 ..< 40:
    let sp = evalWallSootSpallationStep(spCfg, upstreamCakeVol, aPatch, 15.0, 0.0, 0.005)
    upstreamCakeVol -= sp.dvTotal
    fineSootVol += sp.dvSoot
    # Inject spalled flakes into top-layer fluid particles (iy = 6)
    var topCount = 0
    for i in 0 ..< s6.nf:
      if s6.pos[i].y > 6.0 * s6.dx: inc topCount
    let addPerP = sp.dvPart / (float64(topCount) * s6.vol)
    for i in 0 ..< s6.nf:
      if s6.pos[i].y > 6.0 * s6.dx:
        s6.partFv[i] = s6.partFv[i] + T(addPerP)
    stepFlakeTransport(s6, c6, 0.005)
  var fluidPartVol = 0.0; var downCakeVol = 0.0
  for i in 0 ..< s6.nf: fluidPartVol += s6.vol * float64(s6.partFv[i])
  for b in 0 ..< s6.ns: downCakeVol += float64(s6.sbFoulVol[b])
  let closedConsErr = abs((upstreamCakeVol + fineSootVol + fluidPartVol + downCakeVol) - totalInit) / totalInit
  assert downCakeVol > 0.0 and upstreamCakeVol < totalInit
  assert closedConsErr < (when T is float64: 1e-14 else: 1e-5)
  echo &"T6 closedLoop upRem={upstreamCakeVol:.3e} fine={fineSootVol:.3e} susp={fluidPartVol:.3e} downDep={downCakeVol:.3e} consErr={closedConsErr:.3e}"

  # T7: Steady-State Zero-Alloc Timing & Bitwise Hash
  var s7 = buildColumn[T](5, 10, 5, 0.02, 0.04, true, 0.5, 300.0)
  for i in 0 ..< s7.nf: s7.partFv[i] = T(5.0e-4)
  # Warm-up
  stepFlakeTransport(s7, c6, 0.005)
  let memBefore = getOccupiedMem()
  let t0 = getMonoTime()
  for _ in 0 ..< 200:
    stepFlakeTransport(s7, c6, 0.005)
  let elapsedUs = float64((getMonoTime() - t0).inNanoseconds) / 1000.0 / 200.0
  let memAfter = getOccupiedMem()
  var h = initStateHasher()
  for i in 0 ..< s7.nf: h.update(s7.partFv[i])
  for b in 0 ..< s7.ns: h.update(s7.sbFoulVol[b])
  assert memAfter == memBefore
  echo &"T7 us/step={elapsedUs:.2f} allocDeltaB={memAfter - memBefore} hash=0x{h.finish():016x}"

when isMainModule:
  runSuite[float64]("float64")
  runSuite[float32]("float32")
