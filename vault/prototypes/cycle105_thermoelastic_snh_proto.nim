## Cycle 105 (Slot 1) Prototype:
## Active Thermal Expansion F_th(T) & Gough-Joule / Kelvin Thermoelastic Coupling in XPBD SNH Soft Bodies.

import std/[math, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/soft/[mesh, constraints, soft_body, xpbd_simd]
import ../../src/nim_physics/fluid/rheology

type
  ThermalExpansionKind* = enum
    texNone
    texIsotropicExp
    texIsotropicLinear

  ThermalExpansionModel*[T: SomeFloat] = object
    kind*: ThermalExpansionKind
    alphaL*: T    ## linear CTE [1/K]
    tRef*: T      ## reference (stress-free) temperature [K]
    minStretch*: T ## lower clamp > 0 (default 0.25)
    maxStretch*: T ## upper clamp > 1 (default 4.0)

  SnhStrainSummary* = object
    ## Centered float64-accumulated SNH strain invariants for O(1) thermal PCG evaluation.
    sumVolDF*: float64   ## sum V0 * (||F||_F^2 - 3)
    sumVolDJ1*: float64  ## sum V0 * (J - 1)
    sumVolDJ2*: float64  ## sum V0 * (J - 1)^2
    totalVol*: float64   ## sum V0

  SnhThermoEval* = object
    eEl*: float64        ## E_el(x, T) = phi(T) * W_0(F_e)
    dEdT*: float64       ## dE_el/dT |_x
    d2EdT2*: float64     ## d^2 E_el / dT^2 |_x
    uEl*: float64        ## U_el = E_el - T * dE_el/dT
    uComp*: float64      ## Mayer counterterm internal energy
    dUCompdT*: float64   ## dU_comp/dT = 9 * K_snh * V0 * alphaL^2 * T (at phi_ref)
    sEl*: float64        ## S_el = -dE_el/dT

func initIsoExp*[T: SomeFloat](alphaL, tRef: T; minS: T = T(0.25); maxS: T = T(4.0)): ThermalExpansionModel[T] =
  ThermalExpansionModel[T](kind: texIsotropicExp, alphaL: alphaL, tRef: tRef, minStretch: minS, maxStretch: maxS)

func evalThermalStretch*[T: SomeFloat](m: ThermalExpansionModel[T]; temp: T): T {.inline.} =
  if m.kind == texNone or m.alphaL == T(0):
    return T(1)
  let dT = temp - m.tRef
  let raw =
    if m.kind == texIsotropicExp:
      let x = clamp(float64(m.alphaL) * float64(dT), -10.0, 10.0)
      T(exp(x))
    else:
      T(1) + m.alphaL * dT
  let lo = if m.minStretch > T(0): m.minStretch else: T(0.25)
  let hi = if m.maxStretch > lo: m.maxStretch else: T(4.0)
  clamp(raw, lo, hi)

func evalThermalStretchRate*[T: SomeFloat](m: ThermalExpansionModel[T]; temp: T): float64 {.inline.} =
  ## Returns alpha_eff(T) = theta'(T) / theta(T), zero if clamped or disabled.
  if m.kind == texNone or m.alphaL == T(0):
    return 0.0
  let dT = float64(temp) - float64(m.tRef)
  let a = float64(m.alphaL)
  let lo = if m.minStretch > T(0): float64(m.minStretch) else: 0.25
  let hi = if m.maxStretch > T(lo): float64(m.maxStretch) else: 4.0
  if m.kind == texIsotropicExp:
    let raw = exp(clamp(a * dT, -10.0, 10.0))
    if raw <= lo or raw >= hi: return 0.0
    return a
  else:
    let raw = 1.0 + a * dT
    if raw <= lo or raw >= hi: return 0.0
    return a / raw

proc solveSnhCoupledThermo*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  tet: TetRest[T];
  gamma, dtSub: T;
  invStiffScale: T = T(1);
  invThermalStretch: T = T(1);
) {.inline.} =
  let h2 = dtSub * dtSub
  let x0 = pos[tet.v[0]]
  let ds = mat3FromColumns(pos[tet.v[1]] - x0, pos[tet.v[2]] - x0, pos[tet.v[3]] - x0)
  let fRaw = ds * tet.dmInv
  let f = if invThermalStretch == T(1): fRaw else: fRaw * invThermalStretch
  let qT = if invThermalStretch == T(1): transpose(tet.dmInv) else: transpose(tet.dmInv) * invThermalStretch

  let fSq = lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2))
  let rs = sqrt(fSq)

  var gd0, gd1, gd2, gd3: Vec3[T]
  var cD = T(0)
  if rs > T(1e-12):
    let invR = T(1) / rs
    let mD = f * qT
    gd1 = mD.col(0) * invR
    gd2 = mD.col(1) * invR
    gd3 = mD.col(2) * invR
    gd0 = -(gd1 + gd2 + gd3)
    cD = rs

  let cH = determinant(f) - gamma
  let cof = mat3FromColumns(
    cross(f.col(1), f.col(2)),
    cross(f.col(2), f.col(0)),
    cross(f.col(0), f.col(1)),
  )
  let mH = cof * qT
  let gh1 = mH.col(0)
  let gh2 = mH.col(1)
  let gh3 = mH.col(2)
  let gh0 = -(gh1 + gh2 + gh3)

  let w0 = invMass[tet.v[0]]
  let w1 = invMass[tet.v[1]]
  let w2 = invMass[tet.v[2]]
  let w3 = invMass[tet.v[3]]

  let aD = if invStiffScale == T(1): tet.alphaD else: tet.alphaD * invStiffScale
  let aH = if invStiffScale == T(1): tet.alphaH else: tet.alphaH * invStiffScale
  let a11 = w0 * lengthSq(gd0) + w1 * lengthSq(gd1) + w2 * lengthSq(gd2) + w3 * lengthSq(gd3) + aD / h2
  let a22 = w0 * lengthSq(gh0) + w1 * lengthSq(gh1) + w2 * lengthSq(gh2) + w3 * lengthSq(gh3) + aH / h2
  let a12 = w0 * dot(gd0, gh0) + w1 * dot(gd1, gh1) + w2 * dot(gd2, gh2) + w3 * dot(gd3, gh3)

  const ScaleThresh = when T is float32: T(1e15) else: T(1e140)
  let maxDiag = max(a11, a22)
  var dlD, dlH: T
  if maxDiag > ScaleThresh:
    let invS = T(1) / maxDiag
    let a11n = a11 * invS
    let a22n = a22 * invS
    let a12n = a12 * invS
    let detN = a11n * a22n - a12n * a12n
    if detN <= T(1e-30) or not isFinite(detN):
      return
    let invDetN = invS / detN
    dlD = (-a22n * cD + a12n * cH) * invDetN
    dlH = (a12n * cD - a11n * cH) * invDetN
  else:
    let det = a11 * a22 - a12 * a12
    if det <= T(1e-30) or not isFinite(det):
      return
    let invDet = T(1) / det
    dlD = (-a22 * cD + a12 * cH) * invDet
    dlH = (a12 * cD - a11 * cH) * invDet
  if not (isFinite(dlD) and isFinite(dlH)):
    return

  pos[tet.v[0]] = pos[tet.v[0]] + (gd0 * dlD + gh0 * dlH) * w0
  pos[tet.v[1]] = pos[tet.v[1]] + (gd1 * dlD + gh1 * dlH) * w1
  pos[tet.v[2]] = pos[tet.v[2]] + (gd2 * dlD + gh2 * dlH) * w2
  pos[tet.v[3]] = pos[tet.v[3]] + (gd3 * dlD + gh3 * dlH) * w3

func computeSnhStrainSummary*[T: SomeFloat](sb: SoftBody[T]): SnhStrainSummary =
  for i in 0 ..< sb.tets.len:
    let tet = sb.tets[i]
    let x0 = sb.localPos[tet.v[0]]
    let ds = mat3FromColumns(
      sb.localPos[tet.v[1]] - x0,
      sb.localPos[tet.v[2]] - x0,
      sb.localPos[tet.v[3]] - x0,
    )
    let f = ds * tet.dmInv
    let f0 = f.col(0); let f1 = f.col(1); let f2 = f.col(2)
    let c0x = float64(f0.x); let c0y = float64(f0.y); let c0z = float64(f0.z)
    let c1x = float64(f1.x); let c1y = float64(f1.y); let c1z = float64(f1.z)
    let c2x = float64(f2.x); let c2y = float64(f2.y); let c2z = float64(f2.z)
    let fSq = (c0x*c0x + c0y*c0y + c0z*c0z) + (c1x*c1x + c1y*c1y + c1z*c1z) + (c2x*c2x + c2y*c2y + c2z*c2z)
    let detF =
      c0x * (c1y * c2z - c1z * c2y) -
      c1x * (c0y * c2z - c0z * c2y) +
      c2x * (c0y * c1z - c0z * c1y)
    let v0 = float64(tet.restVol)
    let dJ = detF - 1.0
    result.sumVolDF += v0 * (fSq - 3.0)
    result.sumVolDJ1 += v0 * dJ
    result.sumVolDJ2 += v0 * dJ * dJ
    result.totalVol += v0

func evalSnhThermoO1*(
  sum: SnhStrainSummary;
  mu0, lam0: float64;
  temp: float64;
  phi, dPhi, d2Phi: float64;
  expModel: ThermalExpansionModel[float64];
  useMayerComp: bool = true;
): SnhThermoEval =
  let gamma = 1.0 + mu0 / lam0
  let vTot = sum.totalVol
  let alphaEff = evalThermalStretchRate(expModel, temp)
  var r, u, s, s2, s3, s6: float64
  if expModel.kind == texIsotropicExp and expModel.alphaL != 0.0:
    let x = clamp(-expModel.alphaL * (temp - expModel.tRef), -10.0, 10.0)
    let lo = if expModel.minStretch > 0.0: expModel.minStretch else: 0.25
    let hi = if expModel.maxStretch > lo: expModel.maxStretch else: 4.0
    let thetaRaw = exp(-x)
    if thetaRaw <= lo or thetaRaw >= hi:
      let theta = clamp(thetaRaw, lo, hi)
      s = 1.0 / theta
      r = s - 1.0
      u = s * s * s - 1.0
    else:
      r = exp(x) - 1.0
      # Use Taylor for |x| < 1e-4 to avoid exp(x)-1 cancellation
      if abs(x) < 1e-4:
        r = x * (1.0 + x * (0.5 + x * (1.0/6.0 + x / 24.0)))
        let x3 = 3.0 * x
        u = x3 * (1.0 + x3 * (0.5 + x3 * (1.0/6.0 + x3 / 24.0)))
      else:
        u = exp(3.0 * x) - 1.0
      s = 1.0 + r
  else:
    let theta = evalThermalStretch(expModel, temp)
    s = 1.0 / theta
    r = s - 1.0
    u = s * s * s - 1.0
  s2 = s * s
  s3 = s2 * s
  s6 = s3 * s3

  # Exact cancellation-free W_0(s * F)
  let w0 =
    0.5 * mu0 * s2 * sum.sumVolDF +
    0.5 * lam0 * s6 * sum.sumVolDJ2 +
    (lam0 * u - mu0) * s3 * sum.sumVolDJ1 +
    0.5 * (lam0 * u * u - mu0 * r * r * (3.0 + 2.0 * r)) * vTot

  # Exact virial V_0 = sum V0 * [mu0 * ||F_e||^2 + 3 * lam0 * J_e * (J_e - gamma)]
  # Cancellation-free form around F = I, s = 1:
  # mu0 * s^2 * (3 + dF) + 3 * lam0 * s^3 * (1 + dJ) * (s^3 * (1 + dJ) - 1 - mu0/lam0)
  # = mu0 * s^2 * dF + 3 * lam0 * s^6 * dJ2 + 3 * (2 * lam0 * s^3 - lam0 - mu0) * s^3 * dJ1
  #   + 3 * (lam0 * s^3 * u + mu0 * (s^2 - s^3)) * vTot
  # Notice s^2 - s^3 = -s^2 * r, and s^3 * u - s^2 * r * (mu0/lam0) vanishes at r=0!
  let virial0 =
    mu0 * s2 * sum.sumVolDF +
    3.0 * lam0 * s6 * sum.sumVolDJ2 +
    3.0 * (lam0 * (2.0 * s3 - 1.0) - mu0) * s3 * sum.sumVolDJ1 +
    3.0 * (lam0 * s3 * u - mu0 * s2 * r) * vTot

  # dW_0/dT = -alphaEff * virial0
  let dW0dT = -alphaEff * virial0

  # d^2 W_0 / dT^2 = alphaEff^2 * sum V0 * [2 * mu0 * ||F_e||^2 + 9 * lam0 * J_e * (2 * J_e - gamma)]
  # (for exponential theta where d(alphaEff)/dT = 0; exact!)
  let sumF2 = sum.sumVolDF + 3.0 * vTot
  let sumJ2 = sum.sumVolDJ2 + 2.0 * sum.sumVolDJ1 + vTot
  let sumJ1 = sum.sumVolDJ1 + vTot
  let d2W0dT2 =
    if alphaEff != 0.0:
      alphaEff * alphaEff * (2.0 * mu0 * s2 * sumF2 + 9.0 * lam0 * (2.0 * s6 * sumJ2 - gamma * s3 * sumJ1))
    else:
      0.0

  let eEl = phi * w0
  let dEdT = dPhi * w0 + phi * dW0dT
  let d2EdT2 = d2Phi * w0 + 2.0 * dPhi * dW0dT + phi * d2W0dT2

  var uComp = 0.0
  var dUCompdT = 0.0
  if useMayerComp and expModel.kind != texNone and expModel.alphaL != 0.0:
    let kSnh = lam0 - mu0 / 3.0
    let c9 = 9.0 * kSnh * vTot * expModel.alphaL * expModel.alphaL
    uComp = 0.5 * c9 * (temp * temp - expModel.tRef * expModel.tRef)
    dUCompdT = c9 * temp

  result = SnhThermoEval(
    eEl: eEl,
    dEdT: dEdT,
    d2EdT2: d2EdT2,
    uEl: eEl - temp * dEdT,
    uComp: uComp,
    dUCompdT: dUCompdT,
    sEl: -dEdT,
  )

proc makeUnitCube[T: SomeFloat](E, nu, density: T): SoftBody[T] =
  let bm = boxTetMesh[T](1, 1, 1, vec3(T(1), T(1), T(1)))
  initTetSoftBody[T](bm, density, E, nu)

proc runAll[T: SomeFloat](label: string) =
  echo fmt"================ {label} ================"
  var sh = initStateHasher()

  # --- EXP 1: Free Thermal Expansion (Heating & Cooling) ---
  block exp1:
    var sb = makeUnitCube[T](T(1e5), T(0.35), T(1000.0))
    let expM = initIsoExp[T](T(2e-4), T(300.0))
    let tHot = T(800.0)
    let thetaHot = evalThermalStretch(expM, tHot)
    let invThetaHot = T(1) / thetaHot
    let dtSub = T(0.002)
    for step in 0 ..< 250:
      for i in 0 ..< sb.localPos.len:
        sb.prevLocalPos[i] = sb.localPos[i]
        sb.localPos[i] = sb.localPos[i] + sb.vel[i] * dtSub
      for iter in 0 ..< 8:
        for t in 0 ..< sb.tets.len:
          solveSnhCoupledThermo(sb.localPos, sb.invMass, sb.tets[t], sb.snhGamma, dtSub, T(1), invThetaHot)
      for i in 0 ..< sb.localPos.len:
        sb.vel[i] = (sb.localPos[i] - sb.prevLocalPos[i]) * (T(1) / dtSub) * T(0.92)
    let vHot = float64(totalVolume(sb))
    let vExactHot = exp(3.0 * 2e-4 * 500.0)
    let relErrHot = abs(vHot - vExactHot) / vExactHot

    let tCold = T(100.0)
    let invThetaCold = T(1) / evalThermalStretch(expM, tCold)
    for step in 0 ..< 250:
      for i in 0 ..< sb.localPos.len:
        sb.prevLocalPos[i] = sb.localPos[i]
        sb.localPos[i] = sb.localPos[i] + sb.vel[i] * dtSub
      for iter in 0 ..< 8:
        for t in 0 ..< sb.tets.len:
          solveSnhCoupledThermo(sb.localPos, sb.invMass, sb.tets[t], sb.snhGamma, dtSub, T(1), invThetaCold)
      for i in 0 ..< sb.localPos.len:
        sb.vel[i] = (sb.localPos[i] - sb.prevLocalPos[i]) * (T(1) / dtSub) * T(0.92)
    let vCold = float64(totalVolume(sb))
    let vExactCold = exp(3.0 * 2e-4 * (-200.0))
    let relErrCold = abs(vCold - vExactCold) / vExactCold
    echo fmt"EXP1 FreeExp: V_hot={vHot:.7f} (exact {vExactHot:.7f}, relErr={relErrHot:.3e}) | V_cold={vCold:.7f} (exact {vExactCold:.7f}, relErr={relErrCold:.3e})"
    sh.update(T(vHot)); sh.update(T(vCold))

  # --- EXP 2: Clamped-Cube Thermal Stress & K_snh = lambda - mu/3 ---
  block exp2:
    let E = 70e9
    let nu = 0.33
    let (mu0, lam0, gamma) = lameParams[float64](E, nu)
    let kSnh = lam0 - mu0 / 3.0
    let kLin = lam0 + 2.0 * mu0 / 3.0
    let alphaL = 2.3e-5
    let dT = 1.0 # small dT linearized check
    let theta = exp(alphaL * dT)
    let s = 1.0 / theta
    # Exact SNH PK1 hydrostatic stress P_xx = s * (mu0 * s + lam0 * (s^3 - gamma) * s^2)
    let pSnh = s * (mu0 * s + lam0 * (s*s*s - gamma) * s * s)
    let pLinSnh = -3.0 * kSnh * alphaL * dT
    let pLinStd = -3.0 * kLin * alphaL * dT
    echo fmt"EXP2 ClampedStress(dT=1K): P_SNH={pSnh:.6e} Pa | -3*K_snh*a*dT={pLinSnh:.6e} (relErr={abs(pSnh-pLinSnh)/abs(pSnh):.3e}) | naive -3*K_std*a*dT={pLinStd:.6e} (WRONG by {abs(pSnh-pLinStd)/abs(pSnh)*100:.2f}%!)"

  # --- EXP 3: f32 Cancellation Trap & Cure for O(1) SNH Energy ---
  block exp3:
    var sb = makeUnitCube[T](T(70e9), T(0.33), T(2700.0))
    # Tiny uniaxial strain 1e-3
    for i in 0 ..< sb.localPos.len:
      sb.localPos[i].x = sb.localPos[i].x * T(1.001)
    let (mu0, lam0, gamma) = lameParams[float64](70e9, 0.33)
    let expM64 = initIsoExp[float64](2.3e-5, 300.0)
    let tTest = 300.01
    let sum = computeSnhStrainSummary(sb)
    let ev = evalSnhThermoO1(sum, mu0, lam0, tTest, 1.0, 0.0, 0.0, expM64, true)
    # Direct float64 ground truth over tets
    let sExact = exp(-2.3e-5 * 0.01)
    var wDirect64 = 0.0
    for i in 0 ..< sb.tets.len:
      let tet = sb.tets[i]
      let x0 = sb.localPos[tet.v[0]]
      let ds = mat3FromColumns(sb.localPos[tet.v[1]] - x0, sb.localPos[tet.v[2]] - x0, sb.localPos[tet.v[3]] - x0)
      let f = ds * tet.dmInv
      let f0 = f.col(0); let f1 = f.col(1); let f2 = f.col(2)
      let fSq = (float64(f0.x)^2 + float64(f0.y)^2 + float64(f0.z)^2 +
                 float64(f1.x)^2 + float64(f1.y)^2 + float64(f1.z)^2 +
                 float64(f2.x)^2 + float64(f2.y)^2 + float64(f2.z)^2) * sExact * sExact
      let detF = float64(determinant(f)) * sExact * sExact * sExact
      let dH = detF - gamma
      wDirect64 += 0.5 * float64(tet.restVol) * (mu0 * (fSq - 3.0) + lam0 * dH * dH - mu0 * mu0 / lam0)
    # Naive T-precision uncentered formula
    var accF = T(0); var iJ1 = T(0); var iJ2 = T(0); var vT = T(0)
    for i in 0 ..< sb.tets.len:
      let tet = sb.tets[i]
      let x0 = sb.localPos[tet.v[0]]
      let ds = mat3FromColumns(sb.localPos[tet.v[1]] - x0, sb.localPos[tet.v[2]] - x0, sb.localPos[tet.v[3]] - x0)
      let f = ds * tet.dmInv
      let fSq = lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2))
      let detF = determinant(f)
      accF += tet.restVol * fSq; iJ1 += tet.restVol * detF; iJ2 += tet.restVol * detF * detF; vT += tet.restVol
    let sT = T(sExact); let s2T = sT*sT; let s3T = s2T*sT; let s6T = s3T*s3T
    let muT = T(mu0); let lamT = T(lam0); let gamT = T(gamma)
    let wNaive = float64(T(0.5)*muT*s2T*accF + T(0.5)*lamT*s6T*iJ2 - lamT*gamT*s3T*iJ1 + T(0.5)*(lamT - muT)*vT)
    echo fmt"EXP3 O(1)Energy: direct64={wDirect64:.8e} | centeredO1={ev.eEl:.8e} (relErr={abs(ev.eEl-wDirect64)/abs(wDirect64):.3e}) | naiveUncentered={wNaive:.8e} (relErr={abs(wNaive-wDirect64)/abs(wDirect64):.3e})"

  # --- EXP 4: Lord Kelvin Thermoelastic Effect (Aluminum Adiabatic Stretch & Release) ---
  block exp4:
    let E = 70e9; let nu = 0.33
    let (mu0, lam0, _) = lameParams[float64](E, nu)
    let alphaL = 2.3e-5
    let cv = 2.42e6 # J/K for 1 m^3 Al
    let t0 = 300.0
    let expM = initIsoExp[float64](alphaL, t0)
    var sb = makeUnitCube[T](T(E), T(nu), T(2700.0))
    let restPos = sb.localPos
    let nSteps = 40
    let epsMax = 0.002 # 0.2% uniaxial strain (Poisson-relaxed laterally)
    let nuEff = (lam0 - mu0) / (2.0 * (lam0 - mu0) + 2.0 * mu0) # linear SNH Poisson ratio at F=I: (lam-mu)/(2*lam)
    var temp = t0
    var sumPrev = computeSnhStrainSummary(sb)
    var evPrev = evalSnhThermoO1(sumPrev, mu0, lam0, temp, 1.0, 0.0, 0.0, expM, true)
    var wExtAccum = 0.0
    let u0 = cv * t0 + evPrev.uComp + evPrev.uEl
    let s0 = cv * ln(t0 / t0) + evPrev.sEl # plus S_comp(t0)=0
    var tAtPeak = t0
    var peakMaxFirstLaw = 0.0

    # Ramp up (0..nSteps-1) then ramp down (nSteps..2*nSteps-1)
    for step in 0 ..< 2 * nSteps:
      let frac = if step < nSteps: float64(step + 1) / float64(nSteps) else: float64(2 * nSteps - 1 - step) / float64(nSteps)
      let ex = epsMax * frac
      let ey = -nuEff * ex
      for i in 0 ..< sb.localPos.len:
        sb.localPos[i] = vec3(restPos[i].x * T(1.0 + ex), restPos[i].y * T(1.0 + ey), restPos[i].z * T(1.0 + ey))
      let sumNew = computeSnhStrainSummary(sb)
      let evPostAtOldT = evalSnhThermoO1(sumNew, mu0, lam0, temp, 1.0, 0.0, 0.0, expM, true)
      let dW = evPostAtOldT.eEl - evPrev.eEl
      wExtAccum += dW
      # Solve adiabatic thermal balance: C_V*(T_new - T_old) + dU_comp + U_el(x_new, T_new) - U_el(x_old, T_old) = dW
      let target = cv * temp + evPrev.uComp + evPrev.uEl + dW
      var tStar = temp
      for it in 0 ..< 12:
        let evS = evalSnhThermoO1(sumNew, mu0, lam0, tStar, 1.0, 0.0, 0.0, expM, true)
        let res = cv * tStar + evS.uComp + evS.uEl - target
        let jac = max(cv + evS.dUCompdT - tStar * evS.d2EdT2, 0.5 * cv)
        let dT = -res / jac
        tStar += dT
        if abs(dT) <= 1e-13 * max(1.0, abs(tStar)): break
      temp = tStar
      sumPrev = sumNew
      evPrev = evalSnhThermoO1(sumPrev, mu0, lam0, temp, 1.0, 0.0, 0.0, expM, true)
      let uNow = cv * temp + evPrev.uComp + evPrev.uEl
      let flErr = abs((uNow - u0) - wExtAccum) / max(1.0, abs(u0))
      if flErr > peakMaxFirstLaw: peakMaxFirstLaw = flErr
      if step == nSteps - 1: tAtPeak = temp

    # Analytical Kelvin cooling at uniaxial strain epsMax: sigma_xx = E_snh * epsMax
    let eSnh = mu0 * (3.0 * (lam0 - mu0) + 2.0 * mu0) / ((lam0 - mu0) + mu0)
    let dtKelvinAna = -(alphaL * t0 / cv) * (eSnh * epsMax)
    let dtPeakNum = tAtPeak - t0
    let sCompFinal = 9.0 * (lam0 - mu0 / 3.0) * 1.0 * alphaL * alphaL * (temp - t0)
    let sFinal = cv * ln(temp / t0) + sCompFinal + evPrev.sEl
    echo fmt"EXP4 Kelvin(Al): dT_peak={dtPeakNum:.6f} K (Kelvin analytical={dtKelvinAna:.6f} K, relErr={abs(dtPeakNum-dtKelvinAna)/abs(dtKelvinAna):.3e}) | return T-T0={temp-t0:.3e} K | FirstLaw={peakMaxFirstLaw:.3e} | cycle dS={sFinal-s0:.3e} J/K"
    sh.update(T(tAtPeak)); sh.update(T(temp))

  # --- EXP 5: Gough-Joule Effect (Ideal Entropic Rubber Adiabatic Stretch & Release) ---
  block exp5:
    let E0 = 2.0e6; let nu = 0.45
    let (mu0, lam0, _) = lameParams[float64](E0, nu)
    let cv = 1.8e6
    let t0 = 300.0
    let expNone = ThermalExpansionModel[float64](kind: texNone, alphaL: 0.0, tRef: t0)
    var sb = makeUnitCube[T](T(E0), T(nu), T(1100.0))
    let restPos = sb.localPos
    let nSteps = 50
    let lamMax = 1.5 # 50% stretch (incompressible-ish: ly = lz = 1/sqrt(lam))
    var temp = t0
    var sumPrev = computeSnhStrainSummary(sb)
    var evPrev = evalSnhThermoO1(sumPrev, mu0, lam0, temp, temp / t0, 1.0 / t0, 0.0, expNone, false)
    var wExtAccum = 0.0
    let u0 = cv * t0 + evPrev.uEl
    var tAtPeak = t0
    var maxFl = 0.0
    for step in 0 ..< 2 * nSteps:
      let frac = if step < nSteps: float64(step + 1) / float64(nSteps) else: float64(2 * nSteps - 1 - step) / float64(nSteps)
      let lx = 1.0 + (lamMax - 1.0) * frac
      let ly = 1.0 / sqrt(lx)
      for i in 0 ..< sb.localPos.len:
        sb.localPos[i] = vec3(restPos[i].x * T(lx), restPos[i].y * T(ly), restPos[i].z * T(ly))
      let sumNew = computeSnhStrainSummary(sb)
      let evPostAtOldT = evalSnhThermoO1(sumNew, mu0, lam0, temp, temp / t0, 1.0 / t0, 0.0, expNone, false)
      let dW = evPostAtOldT.eEl - evPrev.eEl
      wExtAccum += dW
      let target = cv * temp + evPrev.uEl + dW
      var tStar = temp
      for it in 0 ..< 8:
        let evS = evalSnhThermoO1(sumNew, mu0, lam0, tStar, tStar / t0, 1.0 / t0, 0.0, expNone, false)
        let res = cv * tStar + evS.uEl - target
        let jac = max(cv - tStar * evS.d2EdT2, 0.5 * cv)
        let dT = -res / jac
        tStar += dT
        if abs(dT) <= 1e-13 * max(1.0, abs(tStar)): break
      temp = tStar
      sumPrev = sumNew
      evPrev = evalSnhThermoO1(sumPrev, mu0, lam0, temp, temp / t0, 1.0 / t0, 0.0, expNone, false)
      let flErr = abs((cv * temp + evPrev.uEl - u0) - wExtAccum) / max(1.0, abs(u0))
      if flErr > maxFl: maxFl = flErr
      if step == nSteps - 1: tAtPeak = temp
    echo fmt"EXP5a Gough-Joule(Rubber 50% stretch): dT_peak=+{tAtPeak-t0:.6f} K (heats up!) | return T-T0={temp-t0:.3e} K | FirstLaw={maxFl:.3e} | U_el(peak)={evPrev.uEl:.3e}"
    # EXP 5b: Dead-weight constant tension on entropic rubber (phi = T/T0): heating from 300K -> 450K causes CONTRACTION!
    var sbG = makeUnitCube[T](T(1e5), T(0.45), T(1000.0))
    # Pin x = -0.5 face; apply constant tensile force F_ext on x = +0.5 face
    var posXVerts: seq[int] = @[]
    for i in 0 ..< sbG.localPos.len:
      if sbG.localPos[i].x < T(0): sbG.pinVertex(i)
      else: posXVerts.add(i)
    let fPerVert = T(5000.0) # 20 kN total tension on 1 m^2 face
    let dtG = T(0.002)
    proc relaxRubber(sbR: var SoftBody[T]; phiScale: T): float64 =
      let invPhi = T(1) / phiScale
      for step in 0 ..< 400:
        for i in 0 ..< sbR.localPos.len:
          sbR.prevLocalPos[i] = sbR.localPos[i]
          if sbR.invMass[i] > T(0):
            sbR.localPos[i] = sbR.localPos[i] + sbR.vel[i] * dtG
        for idx in posXVerts:
          sbR.localPos[idx].x = sbR.localPos[idx].x + fPerVert * sbR.invMass[idx] * dtG * dtG
        for iter in 0 ..< 8:
          for t in 0 ..< sbR.tets.len:
            solveSnhCoupledThermo(sbR.localPos, sbR.invMass, sbR.tets[t], sbR.snhGamma, dtG, invPhi, T(1))
        for i in 0 ..< sbR.localPos.len:
          if sbR.invMass[i] > T(0):
            sbR.vel[i] = (sbR.localPos[i] - sbR.prevLocalPos[i]) * (T(1) / dtG) * T(0.90)
      var meanX = 0.0
      for idx in posXVerts: meanX += float64(sbR.localPos[idx].x)
      meanX / float64(posXVerts.len) + 0.5
    let len300 = relaxRubber(sbG, T(1.0))
    let len450 = relaxRubber(sbG, T(1.5))
    echo fmt"EXP5b Gough-Joule Contraction(constant 20kN): L(300K)={len300:.6f} m -> L(450K)={len450:.6f} m (dL={len450-len300:.6f} m, CONTRACTS on heating!)"
    sh.update(T(len300)); sh.update(T(len450))
    sh.update(T(tAtPeak)); sh.update(T(temp))

  # --- EXP 6: High-eta_th (eta=2.5 > 1) Negative Heat Capacity Trap vs Mayer Cure + 2-Body Coupled Monolithic PCG ---
  block exp6:
    let E = 1e8; let nu = 0.35
    let (mu0, lam0, _) = lameParams[float64](E, nu)
    let kSnh = lam0 - mu0 / 3.0
    let cv = 1.0e5
    let t0 = 300.0
    # Choose alphaL so eta_th = 9 * K_snh * alphaL^2 * t0 / cv = 2.5 (> 1!)
    let alphaL = sqrt(2.5 * cv / (9.0 * kSnh * t0))
    let expM = initIsoExp[float64](alphaL, t0)
    var sb = makeUnitCube[T](T(E), T(nu), T(1000.0))
    let sum = computeSnhStrainSummary(sb) # clamped at F = I
    let evUncomp = evalSnhThermoO1(sum, mu0, lam0, t0, 1.0, 0.0, 0.0, expM, false)
    let evComp = evalSnhThermoO1(sum, mu0, lam0, t0, 1.0, 0.0, 0.0, expM, true)
    let cFUncomp = cv - t0 * evUncomp.d2EdT2
    let cFComp = cv + evComp.dUCompdT - t0 * evComp.d2EdT2
    echo fmt"EXP6a High-eta(2.5) Trap: uncomp C_F={cFUncomp:.3e} J/K (NEGATIVE -> UNSTABLE!) | Mayer-comp C_F={cFComp:.3e} J/K (EXACT C_V={cv:.3e}!)"

    # Coupled 2-body monolithic SPD thermal PCG: Body 0 = hot rigid heater (500K), Body 1 = clamped thermoelastic soft body (300K, eta=2.5)
    let c0 = 2.0e5; let gCond = 500.0; let wRad = 0.5; let dt = 0.5
    var tA = 500.0; var tB = 300.0
    let uInit = c0 * tA + cv * tB + evComp.uComp + evComp.uEl
    var maxIters = 0
    for step in 0 ..< 20:
      let tA0 = tA; let tB0 = tB
      let evB0 = evalSnhThermoO1(sum, mu0, lam0, tB0, 1.0, 0.0, 0.0, expM, true)
      var tAs = tA0; var tBs = tB0
      var itUsed = 0
      for pic in 0 ..< 20:
        itUsed = pic + 1
        let evBs = evalSnhThermoO1(sum, mu0, lam0, tBs, 1.0, 0.0, 0.0, expM, true)
        let fluxCond = dt * gCond * (tAs - tBs)
        let fluxRad = dt * 5.670374419e-8 * wRad * diffT4Factored(tAs, tBs)
        let tMax = max(tAs, tBs)
        let dtGr = dt * 4.0 * 5.670374419e-8 * wRad * tMax * tMax * tMax
        let dtG = dt * gCond + dtGr
        let rA = -(c0 * (tAs - tA0) + fluxCond + fluxRad)
        let rB = -(cv * (tBs - tB0) + (evBs.uComp - evB0.uComp) + (evBs.uEl - evB0.uEl) - fluxCond - fluxRad)
        let dA = c0 + dtG
        let dB = max(cv + evBs.dUCompdT - tBs * evBs.d2EdT2, 0.5 * cv) + dtG
        let det = dA * dB - dtG * dtG
        let dTa = (dB * rA + dtG * rB) / det
        let dTb = (dtG * rA + dA * rB) / det
        tAs += dTa; tBs += dTb
        if max(abs(dTa), abs(dTb)) <= 1e-12 * max(1.0, max(tAs, tBs)): break
      if itUsed > maxIters: maxIters = itUsed
      tA = tAs; tB = tBs
    let evBFin = evalSnhThermoO1(sum, mu0, lam0, tB, 1.0, 0.0, 0.0, expM, true)
    let uFin = c0 * tA + cv * tB + evBFin.uComp + evBFin.uEl
    let relFL = abs(uFin - uInit) / abs(uInit)
    echo fmt"EXP6b Coupled2Body(eta=2.5,Cond+Rad): T_A={tA:.4f}K T_B={tB:.4f}K | maxPicard={maxIters} | FirstLaw={relFL:.3e}"
    sh.update(T(tA)); sh.update(T(tB))

  echo fmt"DET HASH ({label}): 0x{sh.finish():016X}"

runAll[float64]("float64")
runAll[float32]("float32")
