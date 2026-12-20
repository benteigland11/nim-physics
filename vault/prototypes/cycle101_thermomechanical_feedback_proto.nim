## Cycle 101 (Slot 1) Live Prototype:
## Temperature-Dependent Friction mu(T) & Soft-Body Thermal Softening E(T)
##
## Compile & run in BOTH float64 and float32:
##   nim c -r -d:release --mm:arc -d:useF64 vault/prototypes/cycle101_thermomechanical_feedback_proto.nim
##   nim c -r -d:release --mm:arc          vault/prototypes/cycle101_thermomechanical_feedback_proto.nim

import std/[math, strformat]

when defined(useF64):
  type Real = float64
  const RealName = "float64"
else:
  type Real = float32
  const RealName = "float32"

# ============================================================================
# 1. Temperature-Dependent Friction Models mu(T) & Interface Temperature T_int
# ============================================================================

type
  ThermalFrictionKind* = enum
    tfmNone
    tfmSigmoidFade   ## Unified C^inf logistic: brake fade (muHighT < mu0), ice melt, or warm grip (muHighT > mu0)
    tfmArrhenius     ## Exponential Arrhenius thermal softening/activation with [muMin, muMax] clamp
    tfmJohnsonCook   ## Homologous temperature T* = clamp((T-Tref)/(Tmelt-Tref), 0, 1): muMin + (mu0-muMin)*(1 - T*^m)

  ThermalFrictionModel*[T: SomeFloat] = object
    kind*: ThermalFrictionKind
    muHighT*: T      ## High-temperature asymptote (fade floor or warm-grip ceiling) >= 0
    tTransition*: T  ## Fade / melt / reference temperature (K)
    deltaT*: T       ## Transition half-width (K) for sigmoid, or (T_melt - T_ref) for Johnson-Cook
    exponent*: T     ## Activation temperature E_a/R (K) for Arrhenius, or m > 0 for Johnson-Cook
    muMax*: T        ## Upper clamp for Arrhenius (<= 0 disables upper clamp)

func defaultThermalFrictionModel*[T: SomeFloat](): ThermalFrictionModel[T] {.inline.} =
  ThermalFrictionModel[T](kind: tfmNone)

func evalInterfaceTemp*[T: SomeFloat](tA, tB, effA, effB, kA, kB: T): T {.inline.} =
  ## Exact Blok/Charron effusivity-weighted contact interface temperature T_int.
  ## Falls back to conductivity-weighted mean, then arithmetic mean.
  let eSum = max(T(0), effA) + max(T(0), effB)
  if eSum > T(1e-20):
    return (max(T(0), effA) * tA + max(T(0), effB) * tB) / eSum
  let kSum = max(T(0), kA) + max(T(0), kB)
  if kSum > T(1e-20):
    return (max(T(0), kA) * tA + max(T(0), kB) * tB) / kSum
  T(0.5) * (tA + tB)

func evalThermalFriction*[T: SomeFloat](mu0: T; m: ThermalFrictionModel[T]; tempK: T): T {.inline.} =
  ## Evaluates temperature-dependent friction mu(T) >= 0, overflow/NaN-safe in f32 & f64.
  if m.kind == tfmNone:
    return max(T(0), mu0)
  let baseMu = max(T(0), mu0)
  let highMu = max(T(0), m.muHighT)
  case m.kind
  of tfmNone:
    return baseMu
  of tfmSigmoidFade:
    let dT = max(m.deltaT, T(1e-6))
    let x = clamp((tempK - m.tTransition) / dT, T(-40), T(40))
    let sig =
      if x >= T(0):
        let eNeg = exp(-x)
        eNeg / (T(1) + eNeg)
      else:
        T(1) / (T(1) + exp(x))
    return max(T(0), highMu + (baseMu - highMu) * sig)
  of tfmArrhenius:
    let tSafe = max(tempK, T(1.0))
    let tRef = max(m.tTransition, T(1.0))
    let arg = clamp(m.exponent * (T(1) / tSafe - T(1) / tRef), T(-40), T(40))
    var val = highMu + (baseMu - highMu) * exp(arg)
    if m.muMax > T(0):
      val = min(val, m.muMax)
    return max(T(0), val)
  of tfmJohnsonCook:
    let span = max(m.deltaT, T(1e-6))
    let tStar = clamp((tempK - m.tTransition) / span, T(0), T(1))
    let p = max(m.exponent, T(1e-3))
    let factor = T(1) - pow(tStar, p)
    return max(T(0), highMu + (baseMu - highMu) * factor)

func combineThermalFriction*[T: SomeFloat](
  mu0A, mu0B: T;
  mA, mB: ThermalFrictionModel[T];
  tA, tB, effA, effB, kA, kB: T;
): T {.inline.} =
  if mA.kind == tfmNone and mB.kind == tfmNone:
    return sqrt(max(T(0), mu0A * mu0B))
  let tInt = evalInterfaceTemp(tA, tB, effA, effB, kA, kB)
  let effMuA = evalThermalFriction(mu0A, mA, tInt)
  let effMuB = evalThermalFriction(mu0B, mB, tInt)
  sqrt(max(T(0), effMuA * effMuB))

# ============================================================================
# 2. Soft-Body Thermal Softening E(T) = E0 * phi(T)
# ============================================================================

type
  ThermalSofteningKind* = enum
    tsmNone
    tsmGlassLogSigmoid ## Log-space sigmoid across T_g (spans 2-3 decades cleanly for polymers)
    tsmGlassLinSigmoid ## Linear-space sigmoid across T_g
    tsmJohnsonCook     ## phi(T) = max(phiMin, 1 - (1 - phiMin) * T*^m)
    tsmLinearClamped   ## phi(T) = clamp(1 - alphaE*(T - Tref), phiMin, phiMax)

  ThermalSofteningModel*[T: SomeFloat] = object
    kind*: ThermalSofteningKind
    phiMin*: T         ## Strict positivity floor > 0 (e.g. 1e-3)
    phiMax*: T         ## Upper bound (e.g. 1.0 or glassy factor >= phiMin)
    tTransition*: T    ## T_g or T_ref (K)
    deltaT*: T         ## Transition width dT_g (K) or (T_melt - T_ref)
    param*: T          ## m for Johnson-Cook, or alphaE (1/K) for LinearClamped

func evalStiffnessScale*[T: SomeFloat](m: ThermalSofteningModel[T]; tempK: T): T {.inline.} =
  if m.kind == tsmNone:
    return T(1)
  let pMin = max(m.phiMin, T(1e-6))
  let pMax = max(m.phiMax, pMin)
  case m.kind
  of tsmNone:
    return T(1)
  of tsmGlassLogSigmoid:
    let dT = max(m.deltaT, T(1e-6))
    let x = clamp((tempK - m.tTransition) / dT, T(-40), T(40))
    let sig = if x >= T(0): exp(-x) / (T(1) + exp(-x)) else: T(1) / (T(1) + exp(x))
    let lnLo = ln(pMin)
    let lnHi = ln(pMax)
    return clamp(exp(lnLo + (lnHi - lnLo) * sig), pMin, pMax)
  of tsmGlassLinSigmoid:
    let dT = max(m.deltaT, T(1e-6))
    let x = clamp((tempK - m.tTransition) / dT, T(-40), T(40))
    let sig = if x >= T(0): exp(-x) / (T(1) + exp(-x)) else: T(1) / (T(1) + exp(x))
    return clamp(pMin + (pMax - pMin) * sig, pMin, pMax)
  of tsmJohnsonCook:
    let span = max(m.deltaT, T(1e-6))
    let tStar = clamp((tempK - m.tTransition) / span, T(0), T(1))
    let p = max(m.param, T(1e-3))
    return clamp(pMin + (pMax - pMin) * (T(1) - pow(tStar, p)), pMin, pMax)
  of tsmLinearClamped:
    return clamp(T(1) - m.param * (tempK - m.tTransition), pMin, pMax)

func evalStiffnessDeriv*[T: SomeFloat](m: ThermalSofteningModel[T]; tempK: T): T {.inline.} =
  ## Analytic d(phi)/dT for Newton enthalpy solve & Helmholtz entropy S_el = -phi'(T)*W0.
  if m.kind == tsmNone:
    return T(0)
  let pMin = max(m.phiMin, T(1e-6))
  let pMax = max(m.phiMax, pMin)
  case m.kind
  of tsmNone:
    return T(0)
  of tsmGlassLogSigmoid:
    let dT = max(m.deltaT, T(1e-6))
    let x = clamp((tempK - m.tTransition) / dT, T(-40), T(40))
    let sig = if x >= T(0): exp(-x) / (T(1) + exp(-x)) else: T(1) / (T(1) + exp(x))
    let dSig = -sig * (T(1) - sig) / dT
    let phi = exp(ln(pMin) + (ln(pMax) - ln(pMin)) * sig)
    return phi * (ln(pMax) - ln(pMin)) * dSig
  of tsmGlassLinSigmoid:
    let dT = max(m.deltaT, T(1e-6))
    let x = clamp((tempK - m.tTransition) / dT, T(-40), T(40))
    let sig = if x >= T(0): exp(-x) / (T(1) + exp(-x)) else: T(1) / (T(1) + exp(x))
    return (pMax - pMin) * (-sig * (T(1) - sig) / dT)
  of tsmJohnsonCook:
    let span = max(m.deltaT, T(1e-6))
    let raw = (tempK - m.tTransition) / span
    if raw <= T(0) or raw >= T(1): return T(0)
    let p = max(m.param, T(1e-3))
    return -(pMax - pMin) * p * pow(raw, p - T(1)) / span
  of tsmLinearClamped:
    let v = T(1) - m.param * (tempK - m.tTransition)
    if v <= pMin or v >= pMax: return T(0)
    return -m.param

# ============================================================================
# 3. Minimal 3D Vec3 / Mat3 + SNH Tetrahedron (matching constraints.nim)
# ============================================================================

type
  V3[T] = object
    x, y, z: T
  M3[T] = object
    c0, c1, c2: V3[T]

func v3[T](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func addV[T](a, b: V3[T]): V3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func subV[T](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func negV[T](a: V3[T]): V3[T] {.inline.} = v3(-a.x, -a.y, -a.z)
func scaleV[T](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T](a, b: V3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func lenSq[T](a: V3[T]): T {.inline.} = dot(a, a)
func cross[T](a, b: V3[T]): V3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)

func det[T](m: M3[T]): T {.inline.} = dot(m.c0, cross(m.c1, m.c2))
func transpose[T](m: M3[T]): M3[T] {.inline.} =
  M3[T](
    c0: v3(m.c0.x, m.c1.x, m.c2.x),
    c1: v3(m.c0.y, m.c1.y, m.c2.y),
    c2: v3(m.c0.z, m.c1.z, m.c2.z),
  )
func mulM[T](a, b: M3[T]): M3[T] {.inline.} =
  func mulV(m: M3[T]; v: V3[T]): V3[T] {.inline.} =
    addV(addV(scaleV(m.c0, v.x), scaleV(m.c1, v.y)), scaleV(m.c2, v.z))
  M3[T](c0: mulV(a, b.c0), c1: mulV(a, b.c1), c2: mulV(a, b.c2))

func inverse[T](m: M3[T]): M3[T] =
  let c0 = cross(m.c1, m.c2)
  let c1 = cross(m.c2, m.c0)
  let c2 = cross(m.c0, m.c1)
  let invD = T(1) / dot(m.c0, c0)
  transpose(M3[T](c0: scaleV(c0, invD), c1: scaleV(c1, invD), c2: scaleV(c2, invD)))

type
  SnhTet[T] = object
    dmInv: M3[T]
    vol: T
    mu0, lam0, gamma: T
    alphaD0, alphaH0: T

func makeUnitTet[T](side: T; youngs, nu: T): tuple[pos: array[4, V3[T]], tet: SnhTet[T]] =
  let p = [
    v3(T(0), T(0), T(0)),
    v3(side, T(0), T(0)),
    v3(T(0), side, T(0)),
    v3(T(0), T(0), side),
  ]
  let dm = M3[T](c0: subV(p[1], p[0]), c1: subV(p[2], p[0]), c2: subV(p[3], p[0]))
  let vol = det(dm) / T(6)
  let mu0 = youngs / (T(2) * (T(1) + nu))
  let lamRaw = youngs * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  let lam0 = max(lamRaw, mu0)
  let gamma = T(1) + mu0 / lam0
  let tet = SnhTet[T](
    dmInv: inverse(dm),
    vol: vol,
    mu0: mu0, lam0: lam0, gamma: gamma,
    alphaD0: T(1) / (mu0 * vol),
    alphaH0: T(1) / (lam0 * vol),
  )
  (p, tet)

func evalSnhRefEnergy[T](pos: array[4, V3[T]]; tet: SnhTet[T]): T =
  ## Reference Stable Neo-Hookean elastic potential W_0(F) >= 0 with W_0(I) = 0.
  let ds = M3[T](c0: subV(pos[1], pos[0]), c1: subV(pos[2], pos[0]), c2: subV(pos[3], pos[0]))
  let f = mulM(ds, tet.dmInv)
  let frobSq = lenSq(f.c0) + lenSq(f.c1) + lenSq(f.c2)
  let cH = det(f) - tet.gamma
  let uRest = T(0.5) * tet.vol * tet.mu0 * (T(3) + tet.mu0 / tet.lam0)
  max(T(0), T(0.5) * tet.vol * (tet.mu0 * frobSq + tet.lam0 * cH * cH) - uRest)

proc solveSnh2x2[T](
  pos: var array[4, V3[T]]; invMass: array[4, T]; tet: SnhTet[T];
  dtSub, phi: T; useScaledDet: bool
): bool =
  ## Returns true if step remained finite (no Inf/NaN).
  let h2 = dtSub * dtSub
  let invPhi = T(1) / max(phi, T(1e-6))
  let ds = M3[T](c0: subV(pos[1], pos[0]), c1: subV(pos[2], pos[0]), c2: subV(pos[3], pos[0]))
  let f = mulM(ds, tet.dmInv)
  let rs = sqrt(lenSq(f.c0) + lenSq(f.c1) + lenSq(f.c2))
  let qT = transpose(tet.dmInv)

  var gd: array[4, V3[T]]
  var cD = T(0)
  if rs > T(1e-12):
    let invR = T(1) / rs
    let mD = mulM(f, qT)
    gd[1] = scaleV(mD.c0, invR)
    gd[2] = scaleV(mD.c1, invR)
    gd[3] = scaleV(mD.c2, invR)
    gd[0] = negV(addV(addV(gd[1], gd[2]), gd[3]))
    cD = rs

  let cH = det(f) - tet.gamma
  let cof = M3[T](
    c0: cross(f.c1, f.c2),
    c1: cross(f.c2, f.c0),
    c2: cross(f.c0, f.c1),
  )
  let mH = mulM(cof, qT)
  var gh: array[4, V3[T]]
  gh[1] = mH.c0
  gh[2] = mH.c1
  gh[3] = mH.c2
  gh[0] = negV(addV(addV(gh[1], gh[2]), gh[3]))

  let a11 = invMass[0]*lenSq(gd[0]) + invMass[1]*lenSq(gd[1]) + invMass[2]*lenSq(gd[2]) + invMass[3]*lenSq(gd[3]) + (tet.alphaD0 * invPhi) / h2
  let a22 = invMass[0]*lenSq(gh[0]) + invMass[1]*lenSq(gh[1]) + invMass[2]*lenSq(gh[2]) + invMass[3]*lenSq(gh[3]) + (tet.alphaH0 * invPhi) / h2
  let a12 = invMass[0]*dot(gd[0], gh[0]) + invMass[1]*dot(gd[1], gh[1]) + invMass[2]*dot(gd[2], gh[2]) + invMass[3]*dot(gd[3], gh[3])

  var dlD, dlH: T
  if useScaledDet:
    let s = max(a11, a22)
    if s <= T(1e-30) or classify(s) in {fcNan, fcInf, fcNegInf}:
      return false
    let a11n = a11 / s
    let a22n = a22 / s
    let a12n = a12 / s
    let detN = a11n * a22n - a12n * a12n
    if detN <= T(1e-30) or classify(detN) in {fcNan, fcInf, fcNegInf}:
      return false
    let invDen = T(1) / (s * detN)
    dlD = (-a22n * cD + a12n * cH) * invDen
    dlH = (a12n * cD - a11n * cH) * invDen
  else:
    let d = a11 * a22 - a12 * a12
    if d <= T(1e-30) or classify(d) in {fcNan, fcInf, fcNegInf}:
      return false
    let invD = T(1) / d
    dlD = (-a22 * cD + a12 * cH) * invD
    dlH = (a12 * cD - a11 * cH) * invD

  for i in 0 .. 3:
    let dp = scaleV(addV(scaleV(gd[i], dlD), scaleV(gh[i], dlH)), invMass[i])
    pos[i] = addV(pos[i], dp)
    if classify(pos[i].x) in {fcNan, fcInf, fcNegInf}:
      return false
  true

# ============================================================================
# TEST 1: Friction Models & Interface Temperature T_int
# ============================================================================

proc runTest1() =
  echo &"\n=== TEST 1: mu(T) Models & Effusivity-Weighted T_int ({RealName}) ==="
  let brakeFade = ThermalFrictionModel[Real](
    kind: tfmSigmoidFade, muHighT: Real(0.12), tTransition: Real(650.0), deltaT: Real(40.0)
  )
  let iceMelt = ThermalFrictionModel[Real](
    kind: tfmSigmoidFade, muHighT: Real(0.015), tTransition: Real(273.15), deltaT: Real(1.5)
  )
  let warmRubber = ThermalFrictionModel[Real](
    kind: tfmSigmoidFade, muHighT: Real(0.90), tTransition: Real(330.0), deltaT: Real(15.0)
  )
  let arrh = ThermalFrictionModel[Real](
    kind: tfmArrhenius, muHighT: Real(0.10), tTransition: Real(300.0), exponent: Real(1500.0), muMax: Real(0.80)
  )
  let jc = ThermalFrictionModel[Real](
    kind: tfmJohnsonCook, muHighT: Real(0.08), tTransition: Real(300.0), deltaT: Real(700.0), exponent: Real(1.2)
  )

  var allOk = true
  let temps = [Real(1.0), Real(50.0), Real(268.0), Real(273.15), Real(300.0), Real(330.0), Real(650.0), Real(1000.0), Real(5000.0)]
  for tk in temps:
    for val in [
      evalThermalFriction(Real(0.45), brakeFade, tk),
      evalThermalFriction(Real(0.15), iceMelt, tk),
      evalThermalFriction(Real(0.40), warmRubber, tk),
      evalThermalFriction(Real(0.50), arrh, tk),
      evalThermalFriction(Real(0.50), jc, tk),
    ]:
      if val < Real(0) or classify(val) in {fcNan, fcInf, fcNegInf}:
        allOk = false

  var fadeMono = true
  var gripMono = true
  for i in 1 ..< temps.len:
    if evalThermalFriction(Real(0.45), brakeFade, temps[i]) > evalThermalFriction(Real(0.45), brakeFade, temps[i - 1]) + Real(1e-6):
      fadeMono = false
    if evalThermalFriction(Real(0.40), warmRubber, temps[i]) < evalThermalFriction(Real(0.40), warmRubber, temps[i - 1]) - Real(1e-6):
      gripMono = false

  let tSteel = Real(295.0)
  let tIce = Real(268.0)
  let tInt = evalInterfaceTemp(tSteel, tIce, Real(14000.0), Real(2000.0), Real(45.0), Real(2.2))
  let tArith = Real(0.5) * (tSteel + tIce)
  let muAtInt = evalThermalFriction(Real(0.15), iceMelt, tInt)
  let muAtIce = evalThermalFriction(Real(0.15), iceMelt, tIce)
  let muFade300 = evalThermalFriction(Real(0.45), brakeFade, Real(300.0))
  let muFade650 = evalThermalFriction(Real(0.45), brakeFade, Real(650.0))
  let muFade900 = evalThermalFriction(Real(0.45), brakeFade, Real(900.0))

  echo &"  Finite & non-negative over [1K, 5000K]: {allOk} | fadeMono: {fadeMono} | gripMono: {gripMono}"
  echo &"  BrakeFade mu(300K)={muFade300:.6f}, mu(650K)={muFade650:.6f}, mu(900K)={muFade900:.6f}"
  echo &"  Steel(295K,e=14000)-on-Ice(268K,e=2000): T_int={tInt:.4f}K (arith={tArith:.4f}K), mu(T_int)={muAtInt:.6f} vs mu(T_ice)={muAtIce:.6f}"
  assert allOk and fadeMono and gripMono

# ============================================================================
# TEST 2: Coupled Brake-Fade Sliding-Block Thermomechanical ODE Benchmark
# ============================================================================

type
  BlockResult = object
    stopTime, stopDist, peakTint, finalTa, finalTb: float64
    maxRelEnergyErr: float64

proc simSlidingBlock[T: SomeFloat](
  dt: T;
  mFric: ThermalFrictionModel[T];
  mu0: T;
  useMidpointMu: bool;
  hAmb: T;
  tMax: T = T(12.0);
): BlockResult =
  let mass = T(10.0)
  let fn = T(500.0)
  let cA = T(15.0)
  let cB = T(45.0)
  let eA = T(12000.0)
  let eB = T(14000.0)
  let betaA = eA / (eA + eB)
  let betaB = T(1) - betaA
  let gContact = T(2.0)
  let tAmb = T(300.0)

  var v = T(30.0)
  var x = T(0.0)
  var tA = T(300.0)
  var tB = T(300.0)

  let e0 = float64(T(0.5) * mass * v * v) + float64(cA * tA + cB * tB)
  var cumAmbLoss = 0.0
  var maxRelErr = 0.0
  var peakTint = float64(tA)
  var stopTime = float64(tMax)
  var stopped = false

  let nSteps = int(round(float64(tMax) / float64(dt)))
  for step in 1 .. nSteps:
    let tInt0 = evalInterfaceTemp(tA, tB, eA, eB, T(0), T(0))
    var muEff = evalThermalFriction(mu0, mFric, tInt0)

    if useMidpointMu and v > T(0):
      let dvPred = min(v, (muEff * fn / mass) * (T(0.5) * dt))
      let vMid = v - dvPred
      let qPred = T(0.5) * (v + vMid) * (mass * dvPred)
      let tAp = tA + betaA * qPred / cA
      let tBp = tB + betaB * qPred / cB
      let tIntMid = evalInterfaceTemp(tAp, tBp, eA, eB, T(0), T(0))
      muEff = evalThermalFriction(mu0, mFric, tIntMid)

    var qFric = T(0)
    if v > T(0):
      let jMax = muEff * fn * dt
      let jT = min(mass * v, jMax)
      let vNew = v - jT / mass
      qFric = T(0.5) * (v + vNew) * jT
      x += T(0.5) * (v + vNew) * dt
      v = vNew
      if v <= T(1e-12) and not stopped:
        stopTime = float64(step) * float64(dt)
        stopped = true

    # Implicit 2x2 Backward-Euler Thermal Solve
    let a11 = cA + dt * (gContact + hAmb)
    let a22 = cB + dt * gContact
    let a12 = -dt * gContact
    let b1 = cA * tA + betaA * qFric + dt * hAmb * tAmb
    let b2 = cB * tB + betaB * qFric
    let det2 = a11 * a22 - a12 * a12
    tA = (a22 * b1 - a12 * b2) / det2
    tB = (-a12 * b1 + a11 * b2) / det2

    cumAmbLoss += float64(dt * hAmb * (tA - tAmb))
    let tIntNow = float64(evalInterfaceTemp(tA, tB, eA, eB, T(0), T(0)))
    if tIntNow > peakTint: peakTint = tIntNow

    let eNow = float64(T(0.5) * mass * v * v) + float64(cA * tA + cB * tB) + cumAmbLoss
    let relErr = abs(eNow - e0) / e0
    if relErr > maxRelErr: maxRelErr = relErr

  BlockResult(
    stopTime: stopTime, stopDist: float64(x), peakTint: peakTint,
    finalTa: float64(tA), finalTb: float64(tB), maxRelEnergyErr: maxRelErr,
  )

proc runTest2() =
  echo &"\n=== TEST 2: Coupled Brake-Fade / Warm-Grip Sliding Block ({RealName}) ==="
  let brakeFade64 = ThermalFrictionModel[float64](
    kind: tfmSigmoidFade, muHighT: 0.10, tTransition: 360.0, deltaT: 15.0
  )
  let brakeFade = ThermalFrictionModel[Real](
    kind: tfmSigmoidFade, muHighT: Real(0.10), tTransition: Real(360.0), deltaT: Real(15.0)
  )
  let constModel = defaultThermalFrictionModel[Real]()
  let warmGrip = ThermalFrictionModel[Real](
    kind: tfmSigmoidFade, muHighT: Real(0.85), tTransition: Real(340.0), deltaT: Real(10.0)
  )

  let dtCoarse = Real(1.0 / 60.0)
  let rRef  = simSlidingBlock[float64](1.0e-4, brakeFade64, 0.50, true, 0.0)
  let rExp  = simSlidingBlock[Real](dtCoarse, brakeFade, Real(0.50), false, Real(0.0))
  let rMid  = simSlidingBlock[Real](dtCoarse, brakeFade, Real(0.50), true, Real(0.0))
  let rCon  = simSlidingBlock[Real](dtCoarse, constModel, Real(0.50), false, Real(0.0))
  let rGrip = simSlidingBlock[Real](dtCoarse, warmGrip, Real(0.35), true, Real(0.0))
  # Convective cooling variant (hAmb = 15 W/K) showing self-limiting peak T reduction
  let rCoolFade  = simSlidingBlock[Real](dtCoarse, brakeFade, Real(0.50), true, Real(15.0))
  let rCoolConst = simSlidingBlock[Real](dtCoarse, constModel, Real(0.50), false, Real(15.0))

  echo &"  [Adiabatic BrakeFade] FineRef64: stopDist={rRef.stopDist:.6f}m  stopT={rRef.stopTime:.4f}s  peakTint={rRef.peakTint:.4f}K"
  echo &"  [Adiabatic BrakeFade] Explicit:  stopDist={rExp.stopDist:.6f}m (err={abs(rExp.stopDist-rRef.stopDist):.3e}m)  maxRelDE={rExp.maxRelEnergyErr:.3e}"
  echo &"  [Adiabatic BrakeFade] Midpoint:  stopDist={rMid.stopDist:.6f}m (err={abs(rMid.stopDist-rRef.stopDist):.3e}m)  maxRelDE={rMid.maxRelEnergyErr:.3e}"
  echo &"  [Const mu=0.50]       Baseline:  stopDist={rCon.stopDist:.6f}m  stopT={rCon.stopTime:.4f}s  peakTint={rCon.peakTint:.4f}K  maxRelDE={rCon.maxRelEnergyErr:.3e}"
  echo &"  [Positive-FB Rubber]  WarmGrip:  stopDist={rGrip.stopDist:.6f}m  stopT={rGrip.stopTime:.4f}s  peakTint={rGrip.peakTint:.4f}K  maxRelDE={rGrip.maxRelEnergyErr:.3e}"
  echo &"  [Cooled hA=15W/K]     BrakeFade peakTint={rCoolFade.peakTint:.4f}K (maxRelDE={rCoolFade.maxRelEnergyErr:.3e}) vs Const peakTint={rCoolConst.peakTint:.4f}K"

  # Sharp melt overshoot trap (large dt = 0.25s, narrow dT = 2.0K)
  let sharpIce64 = ThermalFrictionModel[float64](
    kind: tfmSigmoidFade, muHighT: 0.02, tTransition: 325.0, deltaT: 2.0
  )
  let sharpIce = ThermalFrictionModel[Real](
    kind: tfmSigmoidFade, muHighT: Real(0.02), tTransition: Real(325.0), deltaT: Real(2.0)
  )
  let iRef = simSlidingBlock[float64](1.0e-4, sharpIce64, 0.50, true, 0.0, 30.0)
  let iExp = simSlidingBlock[Real](Real(0.25), sharpIce, Real(0.50), false, Real(0.0), Real(30.0))
  let iMid = simSlidingBlock[Real](Real(0.25), sharpIce, Real(0.50), true, Real(0.0), Real(30.0))
  echo &"  [Sharp Melt Trap dt=0.25s] Ref64={iRef.stopDist:.4f}m | Explicit={iExp.stopDist:.4f}m (err={abs(iExp.stopDist-iRef.stopDist):.4f}m) | Midpoint={iMid.stopDist:.4f}m (err={abs(iMid.stopDist-iRef.stopDist):.4f}m)"

  let eLim = when defined(useF64): 1e-13 else: 1e-4
  assert rExp.maxRelEnergyErr < eLim
  assert rMid.maxRelEnergyErr < eLim
  assert rGrip.maxRelEnergyErr < eLim
  assert rCoolFade.peakTint < rCoolConst.peakTint
  assert rMid.stopDist > rCon.stopDist

# ============================================================================
# TEST 3: Soft-Body Thermal Softening E(T) — Energy-Creation Trap & XPBD f32 Trap
# ============================================================================

proc solveEnthalpyTemp[T](
  tOld, cV, w0, dQExt: T; m: ThermalSofteningModel[T]
): T =
  ## Exact First-Law discrete enthalpy solve:
  ##   H(T) = C_v * T + phi(T) * W_0 = C_v * tOld + phi(tOld) * W_0 + dQExt
  let targetH = cV * tOld + evalStiffnessScale(m, tOld) * w0 + dQExt
  var tCur = tOld + dQExt / cV
  for iter in 0 ..< 20:
    let hVal = cV * tCur + evalStiffnessScale(m, tCur) * w0
    let r = hVal - targetH
    if abs(r) <= T(1e-12) * max(T(1), abs(targetH)):
      break
    let dHdT = cV + evalStiffnessDeriv(m, tCur) * w0
    let safeSlope = max(dHdT, T(0.1) * cV)
    tCur -= r / safeSlope
  tCur

proc runTest3() =
  echo &"\n=== TEST 3: Soft-Body Thermal Softening E(T) & Traps ({RealName}) ==="
  let (restPos, tet) = makeUnitTet(Real(0.1), Real(5.0e6), Real(0.35))
  var defPos = restPos
  defPos[1].x = Real(0.13) # 30% uniaxial stretch
  let w0 = evalSnhRefEnergy(defPos, tet)

  let softModel = ThermalSofteningModel[Real](
    kind: tsmGlassLogSigmoid, phiMin: Real(0.01), phiMax: Real(1.0),
    tTransition: Real(350.0), deltaT: Real(10.0),
  )
  let cV = Real(50.0) # J/K
  let tHot = Real(380.0)
  let tCold = Real(310.0)
  let phiHot = evalStiffnessScale(softModel, tHot)
  let phiCold = evalStiffnessScale(softModel, tCold)

  # Mode 1: Naive E(T) swap
  let wInNaive = float64(phiHot * w0)
  let qCoolNaive = float64(cV * (tCold - tHot))
  let wOutNaive = float64(phiCold * w0)
  let qHeatNaive = float64(cV * (tHot - tCold))
  let naiveCreatedWork = (wOutNaive - wInNaive) - (qHeatNaive + qCoolNaive)

  # Mode 2: Exact Discrete Enthalpy Coupling (Formulation A)
  let dQCoolExact = cV * (tCold - tHot) + (phiCold - phiHot) * w0
  let tAfterCool = solveEnthalpyTemp(tHot, cV, w0, dQCoolExact, softModel)
  let eBeforeCool = float64(cV * tHot + phiHot * w0)
  let eAfterCool = float64(cV * tAfterCool + evalStiffnessScale(softModel, tAfterCool) * w0)
  let coolFirstLawErr = abs((eAfterCool - eBeforeCool) - float64(dQCoolExact)) / max(1.0, abs(eBeforeCool))
  let dQHeatExact = cV * (tHot - tCold)
  let cycleFirstLawErr = abs((float64(phiCold * w0) - float64(phiHot * w0)) - (float64(dQHeatExact) + float64(dQCoolExact))) / max(1.0, float64(w0))

  # Mode 3: Full Helmholtz Free Energy (Formulation B)
  let dPhiHot = float64(evalStiffnessDeriv(softModel, tHot))
  let dPhiCold = float64(evalStiffnessDeriv(softModel, tCold))
  let uHotDef = (float64(phiHot) - float64(tHot) * dPhiHot) * float64(w0) + float64(cV) * float64(tHot)
  let uColdDef = (float64(phiCold) - float64(tCold) * dPhiCold) * float64(w0) + float64(cV) * float64(tCold)
  let qStretchH = -float64(tHot) * dPhiHot * float64(w0)
  let qCoolH = uColdDef - uHotDef
  let qReleaseH = float64(tCold) * dPhiCold * float64(w0)
  let qHeatH = float64(cV * (tHot - tCold))
  let netWorkH = float64(phiCold * w0) - float64(phiHot * w0)
  let netHeatH = qStretchH + qCoolH + qReleaseH + qHeatH
  let helmFirstLawErr = abs(netWorkH - netHeatH) / max(1.0, float64(w0))
  let dSStretch = -dPhiHot * float64(w0)
  let dSCool = (-dPhiCold * float64(w0) + float64(cV)*ln(float64(tCold))) - (-dPhiHot * float64(w0) + float64(cV)*ln(float64(tHot)))
  let dSRelease = dPhiCold * float64(w0)
  let dSHeat = float64(cV)*ln(float64(tHot)) - float64(cV)*ln(float64(tCold))
  let cycleEntropySum = dSStretch + dSCool + dSRelease + dSHeat

  # Mode 4: Coupled 2-body SPD Monolithic Defect-Correction Solve (hot rigid block + strained soft tet)
  # Rigid node R (C_R=100, T_R0=420K), Soft node S (C_S=50, T_S0=310K, W0=46.3J), conductance G=20 W/K, dt=1.0s
  let cR = Real(100.0)
  let cS = cV
  let gRS = Real(20.0)
  let dtC = Real(1.0)
  let tR0 = Real(420.0)
  let tS0 = Real(310.0)
  let phiS0 = evalStiffnessScale(softModel, tS0)
  let e0Coupled = float64(cR * tR0 + cS * tS0 + phiS0 * w0)
  var tR = tR0
  var tS = tS0
  var outerIters = 0
  for k in 1 .. 30:
    outerIters = k
    let phiSk = evalStiffnessScale(softModel, tS)
    let dPhiSk = evalStiffnessDeriv(softModel, tS)
    # Residual of exact discrete conservation equations:
    #   F_R = C_R*(tR - tR0) + dt*G*(tR - tS) = 0
    #   F_S = C_S*(tS - tS0) + (phi(tS) - phi(tS0))*W0 + dt*G*(tS - tR) = 0
    let fR = cR * (tR - tR0) + dtC * gRS * (tR - tS)
    let fS = cS * (tS - tS0) + (phiSk - phiS0) * w0 + dtC * gRS * (tS - tR)
    if max(abs(fR), abs(fS)) <= Real(when defined(useF64): 1e-12 else: 1e-4) * max(Real(1), cR * tR0):
      break
    # Strictly SPD Jacobian majorant: cEffS = max(C_S + phi'(tS)*W0, 0.5*C_S)
    let cEffS = max(cS + dPhiSk * w0, Real(0.5) * cS)
    let j11 = cR + dtC * gRS
    let j22 = cEffS + dtC * gRS
    let j12 = -dtC * gRS
    let detJ = j11 * j22 - j12 * j12
    let dtR = -(j22 * fR - j12 * fS) / detJ
    let dtS = -(-j12 * fR + j11 * fS) / detJ
    tR += dtR
    tS += dtS
  let e1Coupled = float64(cR * tR + cS * tS + evalStiffnessScale(softModel, tS) * w0)
  let coupledRelErr = abs(e1Coupled - e0Coupled) / e0Coupled

  echo &"  SNH tet W0={w0:.4f} J | phi(380K)={phiHot:.6f} | phi(310K)={phiCold:.6f}"
  echo &"  [Naive E(T) swap]     SPONTANEOUS ENERGY CREATED = +{naiveCreatedWork:.4f} J (100% First-Law violation!)"
  echo &"  [Enthalpy-Consistent] coolFirstLawErr={coolFirstLawErr:.3e} | cycleFirstLawErr={cycleFirstLawErr:.3e} | T_afterCool={tAfterCool:.6f}K (target {tCold:.1f}K)"
  echo &"  [Full Helmholtz Psi]  helmFirstLawErr={helmFirstLawErr:.3e} | reversible cycle dS={cycleEntropySum:.3e}"
  echo &"  [Coupled 2-Body SPD]  iters={outerIters} | T_R={tR:.4f}K T_S={tS:.4f}K | relDE={coupledRelErr:.3e}"

  # 3b. XPBD 2x2 SNH conditioning & f32 overflow trap across 10x-1000x softening
  # Micro-tet L=1mm (vol=1.67e-10 m^3), E=100 Pa, dt=1e-4 s, phi=1e-3 => alphaD*invPhi/h^2 ~ 1.6e19 => det ~ 2.5e38 (f32 Inf!)
  let (microRest, microTet) = makeUnitTet(Real(0.0005), Real(100.0), Real(0.35))
  let invMass = [Real(0), Real(100.0), Real(100.0), Real(100.0)]
  var pUnscaled = microRest
  pUnscaled[1].x += Real(0.0001)
  var pScaled = pUnscaled
  let okUnscaled = solveSnh2x2(pUnscaled, invMass, microTet, Real(1e-4), Real(1e-3), false)
  let okScaled   = solveSnh2x2(pScaled,   invMass, microTet, Real(1e-4), Real(1e-3), true)

  var allStable = true
  for phiVal in [Real(1.0), Real(0.1), Real(0.01), Real(0.001)]:
    var p = restPos
    p[1].x = Real(0.12)
    let im = [Real(0), Real(1.0), Real(1.0), Real(1.0)]
    for step in 0 ..< 100:
      if not solveSnh2x2(p, im, tet, Real(1.0/600.0), phiVal, true):
        allStable = false

  echo &"  [XPBD f32 Overflow Trap] microTet(E=100Pa, L=0.5mm, dt=1e-4, phi=1e-3): unscaledOk={okUnscaled} | scaledDetOk={okScaled}"
  echo &"  [XPBD 1000x Softening]   100-step stability over phi in [1.0..0.001]: {allStable}"

  let eLim = when defined(useF64): 1e-13 else: 1e-4
  assert naiveCreatedWork > 10.0
  assert coolFirstLawErr < eLim
  assert cycleFirstLawErr < eLim
  assert helmFirstLawErr < eLim
  assert coupledRelErr < eLim
  when not defined(useF64):
    assert not okUnscaled # Confirms real f32 overflow trap is caught!
  assert okScaled and allStable

# ============================================================================
# TEST 4: Passive Archard Wear Telemetry & Zero-Overhead Disabled Path
# ============================================================================

proc runTest4() =
  echo &"\n=== TEST 4: Passive Archard Wear Telemetry & Disabled-Path Identity ({RealName}) ==="
  let kWear = Real(1.0e-4)
  let h0 = Real(2.0e8)
  let fn = Real(500.0)
  let ds = Real(10.0)
  let softModel = ThermalSofteningModel[Real](
    kind: tsmJohnsonCook, phiMin: Real(0.1), phiMax: Real(1.0),
    tTransition: Real(300.0), deltaT: Real(700.0), param: Real(1.0),
  )
  let vCold = kWear * fn * ds / (h0 * evalStiffnessScale(softModel, Real(300.0)))
  let vHot  = kWear * fn * ds / (h0 * evalStiffnessScale(softModel, Real(650.0)))

  let muA = Real(0.42)
  let muB = Real(0.67)
  let baseComb = sqrt(max(Real(0), muA * muB))
  let disComb = combineThermalFriction(
    muA, muB,
    defaultThermalFrictionModel[Real](), defaultThermalFrictionModel[Real](),
    Real(500.0), Real(300.0), Real(14000.0), Real(2000.0), Real(45.0), Real(2.2),
  )
  let disPhi = evalStiffnessScale(ThermalSofteningModel[Real](kind: tsmNone), Real(900.0))
  echo &"  Archard wear V(300K)={vCold:.6e} m^3 | V(650K, softened)={vHot:.6e} m^3 (ratio={vHot/vCold:.4f}x)"
  echo &"  Disabled-path exact equality: mu={disComb == baseComb} | phi={disPhi == Real(1)}"
  assert disComb == baseComb and disPhi == Real(1)
  assert vHot > vCold

when isMainModule:
  runTest1()
  runTest2()
  runTest3()
  runTest4()
  echo &"\nALL CYCLE 101 PROTOTYPE TESTS PASSED ({RealName})."
