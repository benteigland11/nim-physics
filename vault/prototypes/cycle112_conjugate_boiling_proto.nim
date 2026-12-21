## Cycle 112 (Slot 0) Live Prototype v2:
## 3-Phase Conservative Enthalpy (Solid -> Liquid -> Vapor), Analytical Neumann-Stefan
## Vaporization Front, Full Nukiyama Pool Boiling Curve (Water 1 atm),
## Monolithic SPD Thermal PCG Trap Stress Tests (Stiff Nucleate + Negative-Slope Transition),
## Float32 Incremental-dH Cancellation Cure, Zero-Alloc & Bitwise Determinism Verification.

import std/[math, strformat]
import ../../src/nim_physics/determinism

const
  SigmaSB = 5.670374419e-8

type
  ThermalPhase3Def*[T: SomeFloat] = object
    enabled*: bool
    conductivity*: T
    specificHeat*: T
    latentHeat*: T
    tSolidus*: T
    tLiquidus*: T
    tRef*: T
    latentHeatVap*: T
    tSat*: T
    boilBandWidth*: T
    cpVapor*: T
    kVapor*: T

  EnthalpyState3*[T: SomeFloat] = object
    temp*: T
    liquidFrac*: T
    vaporFrac*: T
    dH_dT*: T

  BoilingRegime* = enum
    brSubcooled
    brNucleate
    brTransition
    brFilm

  WallBoilingDef*[T: SomeFloat] = object
    enabled*: bool
    tSat*: T
    latentHeatVap*: T
    rhoLiquid*: T
    rhoVapor*: T
    cpLiquid*: T
    cpVapor*: T
    muLiquid*: T
    muVapor*: T
    kLiquid*: T
    kVapor*: T
    surfaceTension*: T
    gravityMag*: T
    rohsenowCsf*: T
    rohsenowN*: T
    zuberC*: T
    berensonCmin*: T
    berensonCfilm*: T
    filmEmissivity*: T

  BoilingCurveSummary*[T: SomeFloat] = object
    qChf*: T
    dtChf*: T
    qMin*: T
    dtLeid*: T
    rohsenowCoeff*: T
    transExp*: T          ## Precomputed negative power-law exponent m < 0 (avoids ln() in hot loop!)

  BoilingEval*[T: SomeFloat] = object
    regime*: BoilingRegime
    qFlux*: T
    dqDt*: T
    secantH*: T

func diffT4Factored*[T: SomeFloat](ta, tb: T): T {.inline.} =
  (ta - tb) * (ta + tb) * (ta * ta + tb * tb)

# ==============================================================================
# 1. Three-Phase Conservative Enthalpy (Solid -> Liquid -> Vapor)
# ==============================================================================

func enthalpyFromTemp3*[T: SomeFloat](tp: ThermalPhase3Def[T]; temp: T): T {.inline.} =
  let cpL = max(tp.specificHeat, T(1e-12))
  let hasFus = tp.latentHeat > T(0) and tp.tLiquidus > tp.tSolidus
  let hasVap = tp.latentHeatVap > T(0) and tp.boilBandWidth > T(0)
  let cpV = if tp.cpVapor > T(0): tp.cpVapor else: cpL

  var hFus = T(0)
  if hasFus:
    let flFus = clamp((temp - tp.tSolidus) / (tp.tLiquidus - tp.tSolidus), T(0), T(1))
    hFus = tp.latentHeat * flFus

  if not hasVap:
    return cpL * temp + hFus

  let tBoilLo = tp.tSat
  let tBoilHi = tp.tSat + tp.boilBandWidth
  let hSatL = cpL * tBoilLo + (if hasFus: tp.latentHeat else: T(0))
  let cpMix = T(0.5) * (cpL + cpV)
  let cEffBoil = cpMix + tp.latentHeatVap / tp.boilBandWidth
  let hSatV = hSatL + cEffBoil * tp.boilBandWidth

  if temp <= tBoilLo:
    cpL * temp + hFus
  elif temp >= tBoilHi:
    hSatV + cpV * (temp - tBoilHi)
  else:
    hSatL + cEffBoil * (temp - tBoilLo)

func evalEnthalpyState3*[T: SomeFloat](tp: ThermalPhase3Def[T]; H: T): EnthalpyState3[T] {.inline.} =
  let cpL = max(tp.specificHeat, T(1e-12))
  let hasFus = tp.latentHeat > T(0) and tp.tLiquidus > tp.tSolidus
  let hasVap = tp.latentHeatVap > T(0) and tp.boilBandWidth > T(0)
  let cpV = if tp.cpVapor > T(0): tp.cpVapor else: cpL

  if hasVap:
    let tBoilLo = tp.tSat
    let tBoilHi = tp.tSat + tp.boilBandWidth
    let hSatL = cpL * tBoilLo + (if hasFus: tp.latentHeat else: T(0))
    let cpMix = T(0.5) * (cpL + cpV)
    let cEffBoil = cpMix + tp.latentHeatVap / tp.boilBandWidth
    let hSatV = hSatL + cEffBoil * tp.boilBandWidth
    if H >= hSatV:
      let temp = tBoilHi + (H - hSatV) / cpV
      return EnthalpyState3[T](temp: temp, liquidFrac: T(0), vaporFrac: T(1), dH_dT: cpV)
    elif H > hSatL:
      let fv = (H - hSatL) / (hSatV - hSatL)
      let temp = tBoilLo + fv * tp.boilBandWidth
      return EnthalpyState3[T](temp: temp, liquidFrac: T(1) - fv, vaporFrac: fv, dH_dT: cEffBoil)

  if not hasFus:
    return EnthalpyState3[T](temp: H / cpL, liquidFrac: T(1), vaporFrac: T(0), dH_dT: cpL)
  let hS = cpL * tp.tSolidus
  let hL = cpL * tp.tLiquidus + tp.latentHeat
  if H <= hS:
    EnthalpyState3[T](temp: H / cpL, liquidFrac: T(0), vaporFrac: T(0), dH_dT: cpL)
  elif H >= hL:
    EnthalpyState3[T](temp: (H - tp.latentHeat) / cpL, liquidFrac: T(1), vaporFrac: T(0), dH_dT: cpL)
  else:
    let dT = tp.tLiquidus - tp.tSolidus
    let cEff = cpL + tp.latentHeat / dT
    let fl = (H - hS) / (hL - hS)
    let temp = tp.tSolidus + fl * dT
    EnthalpyState3[T](temp: temp, liquidFrac: fl, vaporFrac: T(0), dH_dT: cEff)

# ==============================================================================
# 2. Nukiyama Pool Boiling Curve
# ==============================================================================

func water1AtmBoilingDef*[T: SomeFloat](): WallBoilingDef[T] =
  WallBoilingDef[T](
    enabled: true,
    tSat: T(373.15),
    latentHeatVap: T(2.257e6),
    rhoLiquid: T(958.4),
    rhoVapor: T(0.5977),
    cpLiquid: T(4216.0),
    cpVapor: T(2080.0),
    muLiquid: T(2.818e-4),
    muVapor: T(1.227e-5),
    kLiquid: T(0.679),
    kVapor: T(0.0251),
    surfaceTension: T(0.0589),
    gravityMag: T(9.81),
    rohsenowCsf: T(0.013),
    rohsenowN: T(1.0),
    zuberC: T(0.1309),
    berensonCmin: T(0.09),
    berensonCfilm: T(0.425),
    filmEmissivity: T(0.8),
  )

func precomputeBoilingCurve*[T: SomeFloat](b: WallBoilingDef[T]): BoilingCurveSummary[T] =
  let
    L = float64(b.latentHeatVap)
    rhoL = float64(b.rhoLiquid)
    rhoV = float64(b.rhoVapor)
    dRho = max(rhoL - rhoV, 1e-9)
    cpL = float64(b.cpLiquid)
    muL = float64(b.muLiquid)
    muV = float64(b.muVapor)
    kL = float64(b.kLiquid)
    kV = float64(b.kVapor)
    sig = max(float64(b.surfaceTension), 1e-12)
    g = max(float64(b.gravityMag), 1e-9)
    csf = max(float64(b.rohsenowCsf), 1e-6)
    nPr = float64(b.rohsenowN)

  let prL = cpL * muL / max(kL, 1e-12)
  let capScale = sqrt(g * dRho / sig)
  let baseFactor = cpL / (csf * L * pow(prL, nPr))
  let kNuc = muL * L * capScale * (baseFactor * baseFactor * baseFactor)

  let qChf = float64(b.zuberC) * L * rhoV * pow(sig * g * dRho / (rhoV * rhoV), 0.25)
  let dtChf = pow(qChf / max(kNuc, 1e-30), 1.0 / 3.0)

  let rhoSum = rhoL + rhoV
  let qMin = float64(b.berensonCmin) * L * rhoV * pow(sig * g * dRho / (rhoSum * rhoSum), 0.25)

  let dtLeidRaw =
    0.127 * (rhoV * L / max(kV, 1e-12)) *
    pow(g * dRho / rhoSum, 2.0 / 3.0) *
    pow(sig / (g * dRho), 0.5) *
    pow(muV / (g * dRho), 1.0 / 3.0)
  let dtLeid = max(dtLeidRaw, dtChf * 1.5)
  let m = ln(qMin / qChf) / ln(dtLeid / dtChf)

  BoilingCurveSummary[T](
    qChf: T(qChf),
    dtChf: T(dtChf),
    qMin: T(qMin),
    dtLeid: T(dtLeid),
    rohsenowCoeff: T(kNuc),
    transExp: T(m),
  )

func evalWallBoiling*[T: SomeFloat](
  b: WallBoilingDef[T]; s: BoilingCurveSummary[T]; tWall: T
): BoilingEval[T] =
  let dt = tWall - b.tSat
  if not b.enabled or dt <= T(0):
    return BoilingEval[T](regime: brSubcooled, qFlux: T(0), dqDt: T(0), secantH: T(0))

  if dt <= s.dtChf:
    let q = s.rohsenowCoeff * dt * dt * dt
    let dq = T(3) * s.rohsenowCoeff * dt * dt
    return BoilingEval[T](regime: brNucleate, qFlux: q, dqDt: dq, secantH: s.rohsenowCoeff * dt * dt)

  if dt < s.dtLeid:
    let ratio = float64(dt) / float64(s.dtChf)
    let q = T(float64(s.qChf) * pow(ratio, float64(s.transExp)))
    let dq = s.transExp * q / dt
    return BoilingEval[T](regime: brTransition, qFlux: q, dqDt: dq, secantH: q / dt)

  let l0 = float64(b.latentHeatVap) + 0.5 * float64(b.cpVapor) * float64(s.dtLeid)
  let lCur = float64(b.latentHeatVap) + 0.5 * float64(b.cpVapor) * float64(dt)
  let qConv = T(float64(s.qMin) * pow(float64(dt) / float64(s.dtLeid), 0.75) * pow(lCur / l0, 0.25))
  let dqConv = qConv * (T(0.75) / dt + T(0.125) * b.cpVapor / T(lCur))

  let qRad =
    if b.filmEmissivity > T(0):
      let ramp = clamp((dt - s.dtLeid) / max(s.dtLeid * T(0.25), T(1.0)), T(0), T(1))
      ramp * b.filmEmissivity * T(SigmaSB) * diffT4Factored(tWall, b.tSat)
    else:
      T(0)
  let dqRad =
    if b.filmEmissivity > T(0):
      let ramp = clamp((dt - s.dtLeid) / max(s.dtLeid * T(0.25), T(1.0)), T(0), T(1))
      ramp * T(4) * b.filmEmissivity * T(SigmaSB) * tWall * tWall * tWall
    else:
      T(0)

  let q = qConv + qRad
  BoilingEval[T](regime: brFilm, qFlux: q, dqDt: dqConv + dqRad, secantH: q / dt)

# ==============================================================================
# 3. Monolithic SPD Thermal PCG Trap Stress Tests
# ==============================================================================

type
  BoilingLinearization* = enum
    blNaiveTangent
    blPositiveSecant
    blPositiveMajorant

proc runStressQuench[T: SomeFloat](
  label, caseName: string;
  mode: BoilingLinearization;
  useIncrementalDH: bool;
  tWall0: T;
  cWall: T;
  areaTotal: T;
  dt: T;
  nSteps: int;
  checkAllocs: bool = false
): tuple[ok: bool, spdBroken: bool, maxPic: int, maxRes: float64, rel1st: float64, hash: uint64] =
  let b = water1AtmBoilingDef[T]()
  let s = precomputeBoilingCurve(b)
  let tp = ThermalPhase3Def[T](
    enabled: true,
    conductivity: b.kLiquid,
    specificHeat: b.cpLiquid,
    latentHeat: T(0),
    tSolidus: T(273.15),
    tLiquidus: T(273.15),
    tRef: b.tSat,
    latentHeatVap: b.latentHeatVap,
    tSat: b.tSat,
    boilBandWidth: T(1.0),
    cpVapor: b.cpVapor,
    kVapor: b.kVapor,
  )

  const nFluid = 16
  const nTotal = nFluid + 1
  let areaPerP = areaTotal / T(nFluid)
  let mFluid = T(0.01)
  let gFF = T(0.5)
  let gBaseWF = T(0.2)

  var tWall = tWall0
  var H = newSeq[T](nFluid)
  for i in 0 ..< nFluid:
    H[i] = enthalpyFromTemp3(tp, b.tSat)

  let eInit = float64(cWall) * float64(tWall) + float64(nFluid) * float64(mFluid) * float64(H[0])

  var dH = newSeq[T](nFluid)
  var hIter = newSeq[T](nFluid)
  var temp = newSeq[T](nTotal)
  var cEff = newSeq[T](nFluid)
  var diag = newSeq[T](nTotal)
  var rhs = newSeq[T](nTotal)
  var x = newSeq[T](nTotal)
  var r = newSeq[T](nTotal)
  var z = newSeq[T](nTotal)
  var p = newSeq[T](nTotal)
  var ap = newSeq[T](nTotal)

  var maxPicardIters = 0
  var maxRelRes = 0.0
  var spdBroken = false
  var regimeSeen: set[BoilingRegime] = {}

  when defined(nimAllocStats):
    var allocBefore = getAllocStats()

  for step in 0 ..< nSteps:
    when defined(nimAllocStats):
      if step == 1:
        allocBefore = getAllocStats()

    var dTw = T(0)
    var twIter = tWall
    for i in 0 ..< nFluid:
      dH[i] = T(0)
      hIter[i] = H[i]

    var itersUsed = 0
    for pic in 0 ..< 50:
      itersUsed = pic + 1
      for i in 0 ..< nFluid:
        let st =
          if useIncrementalDH: evalEnthalpyState3(tp, H[i] + dH[i])
          else: evalEnthalpyState3(tp, hIter[i])
        temp[i] = st.temp
        cEff[i] = st.dH_dT
      twIter = if useIncrementalDH: tWall + dTw else: twIter
      temp[nFluid] = twIter

      let ev = evalWallBoiling(b, s, twIter)
      regimeSeen.incl(ev.regime)

      let gBoil =
        case mode
        of blNaiveTangent:
          areaPerP * ev.dqDt
        of blPositiveSecant:
          areaPerP * ev.secantH
        of blPositiveMajorant:
          # Positive majorant: >= max(h_sec, |dq/dT|) guarantees SPD & global contraction
          # even in negative-slope transition boiling (dq/dT < 0) and steep cubic nucleate!
          areaPerP * max(ev.secantH, abs(ev.dqDt))

      for i in 0 ..< nFluid:
        let qCond = gBaseWF * (twIter - temp[i])
        let qBoil = areaPerP * ev.qFlux
        var qNb = T(0)
        var dFF = T(0)
        if i > 0:
          qNb += gFF * (temp[i - 1] - temp[i])
          dFF += gFF
        if i + 1 < nFluid:
          qNb += gFF * (temp[i + 1] - temp[i])
          dFF += gFF
        let storageTerm =
          if useIncrementalDH: mFluid * dH[i] / dt
          else: mFluid * (hIter[i] - H[i]) / dt
        rhs[i] = qCond + qBoil + qNb - storageTerm
        diag[i] = mFluid * cEff[i] / dt + gBaseWF + dFF

      var qWallOut = T(0)
      for i in 0 ..< nFluid:
        qWallOut += gBaseWF * (twIter - temp[i]) + areaPerP * ev.qFlux
      let wallStorage =
        if useIncrementalDH: cWall * dTw / dt
        else: cWall * (twIter - tWall) / dt
      rhs[nFluid] = -qWallOut - wallStorage
      diag[nFluid] = cWall / dt + T(nFluid) * (gBaseWF + gBoil)

      if diag[nFluid] <= T(0):
        spdBroken = true
        break

      var resNorm = 0.0
      for i in 0 ..< nTotal:
        resNorm = max(resNorm, abs(float64(rhs[i])) / max(float64(diag[i]), 1e-12))
      if resNorm < (when T is float64: 1e-12 else: 1e-5):
        maxRelRes = max(maxRelRes, resNorm)
        break
      if pic == 49:
        maxRelRes = max(maxRelRes, resNorm)

      for i in 0 ..< nTotal:
        x[i] = T(0)
        r[i] = rhs[i]
        z[i] = r[i] / diag[i]
        p[i] = z[i]
      var rzOld = T(0)
      for i in 0 ..< nTotal: rzOld += r[i] * z[i]

      for cg in 0 ..< 40:
        if float64(rzOld) < 1e-30: break
        var apWall = diag[nFluid] * p[nFluid]
        for i in 0 ..< nFluid:
          var v = diag[i] * p[i] - gBaseWF * p[nFluid]
          if i > 0: v -= gFF * p[i - 1]
          if i + 1 < nFluid: v -= gFF * p[i + 1]
          ap[i] = v
          apWall -= gBaseWF * p[i]
        ap[nFluid] = apWall

        var pAp = T(0)
        for i in 0 ..< nTotal: pAp += p[i] * ap[i]
        if pAp <= T(0):
          spdBroken = true
          break
        let alpha = rzOld / pAp
        for i in 0 ..< nTotal:
          x[i] += alpha * p[i]
          r[i] -= alpha * ap[i]
        var rMax = 0.0
        for i in 0 ..< nTotal:
          rMax = max(rMax, abs(float64(r[i])) / max(float64(diag[i]), 1e-12))
        if rMax < (when T is float64: 1e-13 else: 1e-6):
          break
        var rzNew = T(0)
        for i in 0 ..< nTotal:
          z[i] = r[i] / diag[i]
          rzNew += r[i] * z[i]
        let beta = rzNew / rzOld
        for i in 0 ..< nTotal:
          p[i] = z[i] + beta * p[i]
        rzOld = rzNew

      if spdBroken: break

      if useIncrementalDH:
        dTw += x[nFluid]
        for i in 0 ..< nFluid:
          dH[i] += cEff[i] * x[i]
      else:
        twIter += x[nFluid]
        for i in 0 ..< nFluid:
          hIter[i] += cEff[i] * x[i]

    if spdBroken: break
    maxPicardIters = max(maxPicardIters, itersUsed)

    let twCommit = if useIncrementalDH: tWall + dTw else: twIter
    let evCommit = evalWallBoiling(b, s, twCommit)
    for i in 0 ..< nFluid:
      let st =
        if useIncrementalDH: evalEnthalpyState3(tp, H[i] + dH[i])
        else: evalEnthalpyState3(tp, hIter[i])
      temp[i] = st.temp
    var qWallTotal = T(0)
    for i in 0 ..< nFluid:
      let qCond = gBaseWF * (twCommit - temp[i])
      let qBoil = areaPerP * evCommit.qFlux
      var qNb = T(0)
      if i > 0: qNb += gFF * (temp[i - 1] - temp[i])
      if i + 1 < nFluid: qNb += gFF * (temp[i + 1] - temp[i])
      H[i] += (dt / mFluid) * (qCond + qBoil + qNb)
      qWallTotal += qCond + qBoil
    tWall -= (dt / cWall) * qWallTotal

  when defined(nimAllocStats):
    if checkAllocs:
      let allocAfter = getAllocStats()
      echo fmt"    [{label}] steady-state allocs ({nSteps - 1} steps): {$(allocAfter - allocBefore)}"

  var eFinal = float64(cWall) * float64(tWall)
  var avgFv = 0.0
  for i in 0 ..< nFluid:
    eFinal += float64(mFluid) * float64(H[i])
    avgFv += float64(evalEnthalpyState3(tp, H[i]).vaporFrac) / float64(nFluid)
  let relFirstLaw = abs(eFinal - eInit) / max(abs(eInit), 1e-12)

  var hasher = initStateHasher()
  hasher.update(tWall)
  for i in 0 ..< nFluid: hasher.update(H[i])

  let ok = (not spdBroken) and (maxRelRes < (when T is float64: 1e-10 else: 1e-4))
  echo fmt"  [{label}|{caseName:<14}] mode={mode:<18} incDH={useIncrementalDH:<5} ok={ok:<5} spdBrk={spdBroken:<5} pic={maxPicardIters:2d} res={maxRelRes:.2e} 1stLaw={relFirstLaw:.2e} Tw={float64(tWall):.2f}K fv={avgFv:.4f} reg={regimeSeen} hash=0x{hasher.finish():016x}"
  (ok, spdBroken, maxPicardIters, maxRelRes, relFirstLaw, hasher.finish())

proc runAll[T: SomeFloat](label: string) =
  echo fmt"================ {label} ================"
  # Case 1: Thin foil full quench sweeping ALL 4 regimes (Film -> Transition -> Nucleate -> Subcooled)
  # cWall = 1.925 J/K (5 g copper foil), A = 0.01 m^2, dt = 0.02 s -> cWall/dt = 96.25 W/K
  # Near CHF->Transition cliff, A*|dq/dT| ~= 470 W/K >> cWall/dt = 96.25 W/K!
  for mode in [blNaiveTangent, blPositiveSecant, blPositiveMajorant]:
    discard runStressQuench[T](label, "ThinFoilQuench", mode, true, T(600.0), T(1.925), T(0.01), T(0.02), 250,
                               checkAllocs = (mode == blPositiveMajorant))

  # Case 2: Stiff nucleate shock (Tw0 = 392 K, near CHF, A*dq/dT ~= 1650 W/K >> cWall/dt = 96.25 W/K)
  # Compare Secant (1/3 of slope -> overshoots/oscillates!) vs Majorant (exact/upper slope -> monotone!)
  for mode in [blPositiveSecant, blPositiveMajorant]:
    discard runStressQuench[T](label, "StiffNucleate", mode, true, T(392.0), T(1.925), T(0.01), T(0.02), 40)

  # Case 3: Float32 cancellation comparison (raw hIter - H vs incremental dH)
  when T is float32:
    discard runStressQuench[T](label, "F32-RawH", blPositiveMajorant, false, T(600.0), T(1.925), T(0.01), T(0.02), 250)
    discard runStressQuench[T](label, "F32-IncDH", blPositiveMajorant, true, T(600.0), T(1.925), T(0.01), T(0.02), 250)

when isMainModule:
  runAll[float64]("f64")
  runAll[float32]("f32")
