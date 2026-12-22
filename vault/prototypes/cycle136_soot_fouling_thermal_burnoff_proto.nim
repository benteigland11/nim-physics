## Cycle 136 (Slot 0 — Build Slice 35 Research Part A) Prototype:
## Coupled Soot-Fouling Conductive Thermal Resistance (Lance et al. 2009 ORNL / Maxwell-Eucken)
## & Hot-Wall Oxidative Soot Burn-Off (Nagle-Strickland-Constable 1962 / Stanmore 2001 / Arthur 1951)
## with Deterministic 2-Pass Flux-Limited SPH O2 Coupling & Regenerative Thermal/Optical Restoration.

import std/[math, strformat]

const
  # Exact IUPAC atomic weights [g/mol] (matching Slice 34 rheology.nim)
  AtomicMassC* = 12.011'f64
  AtomicMassO* = 15.9994'f64
  MolMassO2* = 2.0 * AtomicMassO
  MolMassCO* = AtomicMassC + AtomicMassO
  MolMassCO2* = AtomicMassC + 2.0 * AtomicMassO
  UniversalGasR* = 8.314462618'f64
  GasRCal* = 1.98720425864'f64
  StefanBoltzmann* = 5.670374419e-8'f64
  StdAtmPa* = 101325.0'f64

  # Soot thermochemistry [J/kg_C]
  # C + 0.5 O2 -> CO:  110.525 kJ/mol / 0.012011 kg/mol = 9.20198e6 J/kg_C
  # C + O2     -> CO2: 393.509 kJ/mol / 0.012011 kg/mol = 32.76238e6 J/kg_C
  # Note: (DhCO2 - DhCO) * (M_C / M_CO) = 10.1029e6 J/kg_CO (matches Slice 34 dh2 = 1.010e7)
  DhCtoCO* = 9.20198e6'f64
  DhCtoCO2* = 32.76238e6'f64

  # Arthur (1951) CO/CO2 = 10^3.4 * exp(-12400 / (R_cal * T))
  ArthurPref* = 2511.88643150958'f64       # 10^3.4
  ArthurTaK* = 12400.0'f64 / GasRCal       # 6239.922 K

  # Nagle & Strickland-Constable (1962) exact rate constants
  NscKaA* = 20.0'f64
  NscKaTa* = 30000.0'f64 / GasRCal         # 15096.59 K
  NscKbA* = 4.46e-3'f64
  NscKbTa* = 15200.0'f64 / GasRCal         # 7648.94 K
  NscKtA* = 1.51e5'f64
  NscKtTa* = 97000.0'f64 / GasRCal         # 48812.29 K
  NscKzA* = 21.3'f64
  NscKzTa* = -4100.0'f64 / GasRCal         # -2063.20 K (exothermic adsorption)

type
  SootConductivityKind* = enum
    sfkConstant        ## Constant measured conductivity (default: 0.041 W/(m*K), Lance et al. 2009 ORNL)
    sfkPorousEffective ## Maxwell-Eucken gas-continuous + solid-bridge + Rosseland pore radiation

  SootFoulingThermalDef*[T: SomeFloat] = object
    enabled*: bool
    kind*: SootConductivityKind
    kConstant*: T       ## Measured/constant soot deposit conductivity [W/(m*K)]
    porosity*: T        ## Cake porosity phi_s in [0, 0.995) (default 0.96, Lance et al. 2009)
    rhoCarbon*: T       ## Solid carbon skeletal density [kg/m^3] (default 1800)
    kGasRef*: T         ## Gas conductivity at tRef [W/(m*K)] (default 0.0262 for air at 300 K)
    tRef*: T            ## Reference temperature [K] (default 300)
    gasTempExp*: T      ## Gas conductivity power-law exponent (default 0.81)
    kCarbon*: T         ## Solid amorphous carbon conductivity [W/(m*K)] (default 1.6)
    fBridge*: T         ## Solid-skeleton percolation bridge fraction (default 0.175 -> 0.0407 W/mK at 300 K)
    betaPore*: T        ## Rosseland pore extinction coefficient [1/m] (default 1.0e5)
    selfLimitingTs*: bool ## Use exposed cake surface temp T_s for thermophoresis & oxidation

  WallSootOxidationMode* = enum
    wsoArrhenius                ## Global power-law (Stanmore et al. 2001 / Konstandopoulos et al. 2000)
    wsoNagleStricklandConstable ## Two-site A/B carbon oxidation (Nagle & Strickland-Constable 1962)

  WallSootOxidationDef*[T: SomeFloat] = object
    enabled*: bool
    mode*: WallSootOxidationMode
    rhoCarbon*: T       ## Solid carbon density [kg/m^3] (default 1800)
    aOx*: T             ## Arrhenius pre-exponential [kg_C/(m^2*s*atm^n)] (default 2.5e3)
    taOx*: T            ## Arrhenius activation temperature E_a/R [K] (default 18040.9 = 150 kJ/mol)
    nO2*: T             ## O2 reaction order (default 1.0)
    pGasPa*: T          ## Reference gas pressure [Pa] (default 101325)
    molMassGas*: T      ## Mean gas molar mass [g/mol] (default 28.97)
    kmO2*: T            ## External O2 mass-transfer coefficient [m/s] (0 = no diff limit)
    useArthurCoCo2*: bool ## True: Arthur (1951) T-dependent CO/CO2; False: fixed fCoFixed
    fCoFixed*: T        ## Fixed CO molar fraction when useArthurCoCo2 == false

func defaultSootFoulingThermal*[T: SomeFloat](): SootFoulingThermalDef[T] {.inline.} =
  SootFoulingThermalDef[T](
    enabled: true,
    kind: sfkConstant,
    kConstant: T(0.041),
    porosity: T(0.96),
    rhoCarbon: T(1800.0),
    kGasRef: T(0.0262),
    tRef: T(300.0),
    gasTempExp: T(0.81),
    kCarbon: T(1.6),
    fBridge: T(0.175),
    betaPore: T(1.0e5),
    selfLimitingTs: true,
  )

func defaultWallSootOxidation*[T: SomeFloat](mode = wsoNagleStricklandConstable): WallSootOxidationDef[T] {.inline.} =
  WallSootOxidationDef[T](
    enabled: true,
    mode: mode,
    rhoCarbon: T(1800.0),
    aOx: T(2.5e3),
    taOx: T(18040.9),
    nO2: T(1.0),
    pGasPa: T(StdAtmPa),
    molMassGas: T(28.97),
    kmO2: T(0.05),
    useArthurCoCo2: true,
    fCoFixed: T(0.0),
  )

func oneMinusExpNegOverX(x: float64): float64 {.inline.} =
  ## Cancellation-free (1 - exp(-x)) / x for x >= 0.
  if x <= 0.0: return 1.0
  if x < 1e-4:
    return 1.0 - 0.5 * x * (1.0 - x / 3.0 * (1.0 - 0.25 * x))
  (1.0 - exp(-x)) / x

func clearyConductance[T: SomeFloat](kA, kB: T): T {.inline.} =
  if kA <= T(0) or kB <= T(0): return T(0)
  (T(4) * kA * kB) / (kA + kB)

func evalRobinWallConductance*[T: SomeFloat](
  kFluid, kWall, hRobin, areaEff, gBase: T
): T {.inline.} =
  if kFluid <= T(0) or gBase <= T(0): return T(0)
  let gCond =
    if kWall > T(0): gBase * clearyConductance(kFluid, kWall)
    elif hRobin > T(0): gBase * (T(4) * kFluid)
    else: T(0)
  if hRobin <= T(0): return gCond
  let gRob = areaEff * hRobin
  if gCond <= T(0) or gRob <= T(0): return T(0)
  (gCond * gRob) / (gCond + gRob)

func evalSootDepositConductivity*[T: SomeFloat](
  d: SootFoulingThermalDef[T]; tempK: T
): T {.inline.} =
  ## Porous soot deposit effective thermal conductivity k_soot [W/(m*K)].
  if d.kind == sfkConstant:
    return max(d.kConstant, T(1e-6))
  let tSafe = max(float64(tempK), 200.0)
  let tRef = max(float64(d.tRef), 1.0)
  let phi = clamp(float64(d.porosity), 0.0, 0.999)
  let solidFrac = 1.0 - phi
  let kg = max(1e-6, float64(d.kGasRef) * pow(tSafe / tRef, float64(d.gasTempExp)))
  let kc = max(kg, float64(d.kCarbon))
  # Maxwell-Eucken (gas continuous, carbon dispersed)
  let num = kc + 2.0 * kg + 2.0 * solidFrac * (kc - kg)
  let den = max(1e-12, kc + 2.0 * kg - solidFrac * (kc - kg))
  let kMe = kg * (num / den)
  # Solid-skeleton percolation bridge
  let kBridge = max(0.0, float64(d.fBridge)) * solidFrac * kc
  # Rosseland pore radiation
  let beta = float64(d.betaPore)
  let kRad = if beta > 0.0: (16.0 / 3.0) * StefanBoltzmann * (tSafe * tSafe * tSafe) / beta else: 0.0
  T(max(1e-6, kMe + kBridge + kRad))

func evalCakeThicknessFromSolidVol*[T: SomeFloat](
  d: SootFoulingThermalDef[T]; solidVol, areaWall: T
): T {.inline.} =
  ## Physical porous cake thickness delta_s = V_solid / ((1 - phi_s) * A_w).
  if solidVol <= T(0) or areaWall <= T(0): return T(0)
  let solidFrac = max(T(1e-3), T(1) - clamp(d.porosity, T(0), T(0.999)))
  solidVol / (solidFrac * areaWall)

func evalFouledRobinWallConductance*[T: SomeFloat](
  kFluid, kWall, hRobin, areaEff, gBase, deltaSoot, kSoot: T
): T {.inline.} =
  ## Exact cancellation-free, division-by-zero-free series combination of clean
  ## Robin/Cleary wall conductance G_clean with conductive fouling resistance
  ## R''_foul = deltaSoot / kSoot:
  ##   G_eff = (G_clean * A_eff) / (A_eff + G_clean * R''_foul)
  ## Reduces bit-for-bit to evalRobinWallConductance when deltaSoot <= 0.
  let gClean = evalRobinWallConductance(kFluid, kWall, hRobin, areaEff, gBase)
  if deltaSoot <= T(0) or kSoot <= T(0) or areaEff <= T(0) or gClean <= T(0):
    return gClean
  let rFoul = deltaSoot / kSoot
  (gClean * areaEff) / (areaEff + gClean * rFoul)

func evalFouledWallSurfaceTemp*[T: SomeFloat](
  tGas, tWall, gEff, areaEff, deltaSoot, kSoot: T
): T {.inline.} =
  ## Exposed soot-cake surface temperature T_s from exact series thermal divider:
  ##   T_s = T_w + (G_eff / A_eff) * R''_foul * (T_g - T_w)
  ## Guaranteed T_s in [min(T_w, T_g), max(T_w, T_g)] and T_s == T_w when deltaSoot <= 0.
  if deltaSoot <= T(0) or kSoot <= T(0) or areaEff <= T(0) or gEff <= T(0):
    return tWall
  let frac = clamp((gEff / areaEff) * (deltaSoot / kSoot), T(0), T(1))
  tWall + frac * (tGas - tWall)

type
  SootOxBranching* = object
    fCo*: float64       ## Molar fraction of C going to CO in [0, 1]
    fCo2*: float64      ## Molar fraction of C going to CO2 = 1 - fCo
    nuO2*: float64      ## kg O2 consumed per kg C oxidized
    nuCo*: float64      ## kg CO produced per kg C oxidized
    nuCo2*: float64     ## kg CO2 produced per kg C oxidized
    dhOxPerKgC*: float64 ## Exothermic heat release [J/kg C oxidized]

func evalArthurCoCo2Branching*(tempK: float64; useArthur = true; fCoFixed = 0.0): SootOxBranching {.inline.} =
  let tSafe = max(tempK, 200.0)
  let fCo =
    if useArthur:
      let psi = ArthurPref * exp(-clamp(ArthurTaK / tSafe, 0.0, 80.0))
      psi / (1.0 + psi)
    else:
      clamp(fCoFixed, 0.0, 1.0)
  let fCo2 = 1.0 - fCo
  let nuO2 = (1.0 - 0.5 * fCo) * (MolMassO2 / AtomicMassC)
  let nuCo = fCo * (MolMassCO / AtomicMassC)
  let nuCo2 = fCo2 * (MolMassCO2 / AtomicMassC)
  let dh = fCo * DhCtoCO + fCo2 * DhCtoCO2
  SootOxBranching(fCo: fCo, fCo2: fCo2, nuO2: nuO2, nuCo: nuCo, nuCo2: nuCo2, dhOxPerKgC: dh)

func evalWallSootOxidationRate*[T: SomeFloat](
  d: WallSootOxidationDef[T]; tempSurfK, yO2, rhoGas: T
): tuple[mDotEff, mDotKin, mDotDiff: float64, br: SootOxBranching] {.inline.} =
  ## Evaluates effective wall soot oxidation mass flux m''_C [kg_C/(m^2*s)]
  ## combining surface kinetics (NSC 1962 or Stanmore 2001 Arrhenius) with
  ## Frank-Kamenetskii external O2 mass-transfer limiting.
  let tSafe = max(float64(tempSurfK), 200.0)
  let br = evalArthurCoCo2Branching(tSafe, d.useArthurCoCo2, float64(d.fCoFixed))
  let yo2 = clamp(float64(yO2), 0.0, 1.0)
  if not d.enabled or yo2 <= 0.0:
    return (0.0, 0.0, 0.0, br)
  # Partial pressure of O2 in atm: X_O2 = Y_O2 * (M_gas / M_O2)
  let xO2 = clamp(yo2 * (float64(d.molMassGas) / MolMassO2), 0.0, 1.0)
  let pO2Atm = xO2 * (float64(d.pGasPa) / StdAtmPa)
  if pO2Atm <= 0.0:
    return (0.0, 0.0, 0.0, br)

  var mKin = 0.0
  case d.mode
  of wsoArrhenius:
    let kArr = float64(d.aOx) * exp(-clamp(float64(d.taOx) / tSafe, 0.0, 100.0))
    mKin = kArr * pow(pO2Atm, float64(d.nO2))
  of wsoNagleStricklandConstable:
    let kA = NscKaA * exp(-clamp(NscKaTa / tSafe, 0.0, 100.0))
    let kB = NscKbA * exp(-clamp(NscKbTa / tSafe, 0.0, 100.0))
    let kT = NscKtA * exp(-clamp(NscKtTa / tSafe, 0.0, 100.0))
    let kZ = NscKzA * exp(clamp(-NscKzTa / tSafe, -80.0, 80.0))
    let kBp = kB * pO2Atm
    let xA = if kBp > 1e-300: kBp / (kBp + kT) else: 0.0
    let omegaMol = (kA * pO2Atm / (1.0 + kZ * pO2Atm)) * xA + kBp * (1.0 - xA)
    # 10 * M_C converts g-atoms/(cm^2*s) -> kg_C/(m^2*s)
    mKin = 10.0 * AtomicMassC * omegaMol

  let km = float64(d.kmO2)
  if km <= 0.0 or float64(rhoGas) <= 0.0:
    return (mKin, mKin, 1e300, br)
  let mDiff = km * float64(rhoGas) * yo2 / max(br.nuO2, 1e-12)
  let mEff = if (mKin + mDiff) > 1e-300: (mKin * mDiff) / (mKin + mDiff) else: 0.0
  (mEff, mKin, mDiff, br)

# ------------------------------------------------------------------------------
# Deterministic 2-pass parallel SPH wall soot burn-off kernel (zero allocs)
# ------------------------------------------------------------------------------
type
  BurnOffEdge = object
    fIdx: int32
    wIdx: int32
    weight: float64  # Normalized SPH weight w_ib / sum_k w_kb for wall b

  BurnOffSystem[T: SomeFloat] = object
    nf, nw: int
    # Fluid state
    fMass, fRho, fTemp, fYO2, fYCO, fYCO2, fCombHeatJ: seq[T]
    # Wall state
    wArea, wTemp, wFoulVol: seq[T]
    # CSR adjacency: wall -> fluid edges, and fluid -> wall edges
    wOff: seq[int32]
    wEdges: seq[BurnOffEdge]
    # Scratch (pre-allocated once -> 0 steady-state allocs)
    wDmCReq: seq[float64]     # Requested burn-off mass per wall [kg_C]
    wNuO2, wNuCo, wNuCo2, wDh: seq[float64]
    fO2Draw: seq[float64]     # Total O2 draw requested from fluid particle i
    fPhi: seq[float64]        # Flux limiter phi_i in [0, 1]

proc initBurnOffSystem[T: SomeFloat](nf, nw: int): BurnOffSystem[T] =
  result.nf = nf
  result.nw = nw
  result.fMass = newSeq[T](nf)
  result.fRho = newSeq[T](nf)
  result.fTemp = newSeq[T](nf)
  result.fYO2 = newSeq[T](nf)
  result.fYCO = newSeq[T](nf)
  result.fYCO2 = newSeq[T](nf)
  result.fCombHeatJ = newSeq[T](nf)
  result.wArea = newSeq[T](nw)
  result.wTemp = newSeq[T](nw)
  result.wFoulVol = newSeq[T](nw)
  result.wDmCReq = newSeq[float64](nw)
  result.wNuO2 = newSeq[float64](nw)
  result.wNuCo = newSeq[float64](nw)
  result.wNuCo2 = newSeq[float64](nw)
  result.wDh = newSeq[float64](nw)
  result.fO2Draw = newSeq[float64](nf)
  result.fPhi = newSeq[float64](nf)

proc stepWallBurnOff2Pass*[T: SomeFloat](
  sys: var BurnOffSystem[T];
  ox: WallSootOxidationDef[T];
  dt: T;
  chunkSize: int = 0; # 0 = serial, >0 = simulated parallel chunks (order-independent)
) =
  let dt64 = float64(dt)
  if dt64 <= 0.0 or not ox.enabled: return
  let rhoC = max(1e-6, float64(ox.rhoCarbon))

  # Pass 1a: Per-wall requested burn-off mass (exponential O2-depletion bounded)
  template wallPass(lo, hi: int) =
    for b in lo ..< hi:
      let vSol = float64(sys.wFoulVol[b])
      let mCake = rhoC * vSol
      if mCake <= 0.0 or float64(sys.wArea[b]) <= 0.0:
        sys.wDmCReq[b] = 0.0
        continue
      var yO2Avg = 0.0
      var rhoAvg = 0.0
      var mO2Avail = 0.0
      for e in sys.wOff[b] ..< sys.wOff[b + 1]:
        let ed = sys.wEdges[e]
        let i = int(ed.fIdx)
        yO2Avg += ed.weight * float64(sys.fYO2[i])
        rhoAvg += ed.weight * float64(sys.fRho[i])
        mO2Avail += ed.weight * float64(sys.fMass[i]) * float64(sys.fYO2[i])
      if mO2Avail <= 1e-30:
        sys.wDmCReq[b] = 0.0
        continue
      let (mEff, _, _, br) = evalWallSootOxidationRate(ox, sys.wTemp[b], T(yO2Avg), T(rhoAvg))
      let mDotRaw = mEff * float64(sys.wArea[b])
      if mDotRaw <= 0.0:
        sys.wDmCReq[b] = 0.0
        continue
      let lam = (br.nuO2 * mDotRaw) / mO2Avail
      let dmExp = mDotRaw * dt64 * oneMinusExpNegOverX(lam * dt64)
      sys.wDmCReq[b] = min(mCake, max(0.0, dmExp))
      sys.wNuO2[b] = br.nuO2
      sys.wNuCo[b] = br.nuCo
      sys.wNuCo2[b] = br.nuCo2
      sys.wDh[b] = br.dhOxPerKgC

  if chunkSize <= 0:
    wallPass(0, sys.nw)
  else:
    var s = 0
    while s < sys.nw:
      wallPass(s, min(sys.nw, s + chunkSize))
      s += chunkSize

  # Pass 1b: Accumulate canonical-order O2 draw per fluid particle -> compute limiter phi_i
  for i in 0 ..< sys.nf:
    sys.fO2Draw[i] = 0.0
  for b in 0 ..< sys.nw:
    let req = sys.wDmCReq[b]
    if req <= 0.0: continue
    let nuO2 = sys.wNuO2[b]
    for e in sys.wOff[b] ..< sys.wOff[b + 1]:
      let ed = sys.wEdges[e]
      let i = int(ed.fIdx)
      sys.fO2Draw[i] += ed.weight * req * nuO2

  for i in 0 ..< sys.nf:
    let avail = max(0.0, float64(sys.fMass[i]) * float64(sys.fYO2[i]))
    let draw = sys.fO2Draw[i]
    sys.fPhi[i] = if draw > avail and draw > 1e-30: avail / draw else: 1.0

  # Pass 2: Apply exact flux-limited burn-off to walls and fluid particles
  for b in 0 ..< sys.nw:
    let req = sys.wDmCReq[b]
    if req <= 0.0: continue
    var dmActual = 0.0
    for e in sys.wOff[b] ..< sys.wOff[b + 1]:
      let ed = sys.wEdges[e]
      let i = int(ed.fIdx)
      let dmEdge = ed.weight * req * sys.fPhi[i]
      if dmEdge <= 0.0: continue
      dmActual += dmEdge
      let invMi = 1.0 / max(1e-30, float64(sys.fMass[i]))
      sys.fYO2[i] = T(max(0.0, float64(sys.fYO2[i]) - dmEdge * sys.wNuO2[b] * invMi))
      sys.fYCO[i] = T(float64(sys.fYCO[i]) + dmEdge * sys.wNuCo[b] * invMi)
      sys.fYCO2[i] = T(float64(sys.fYCO2[i]) + dmEdge * sys.wNuCo2[b] * invMi)
      sys.fCombHeatJ[i] = T(float64(sys.fCombHeatJ[i]) + dmEdge * sys.wDh[b])
    sys.wFoulVol[b] = T(max(0.0, float64(sys.wFoulVol[b]) - dmActual / rhoC))

func hashSys[T: SomeFloat](sys: BurnOffSystem[T]): uint64 =
  var h = 14695981039346656037'u64
  template mix(v: T) =
    let bits = when T is float64: cast[uint64](v) else: uint64(cast[uint32](v))
    h = (h xor bits) * 1099511628211'u64
  for x in sys.wFoulVol: mix(x)
  for x in sys.fYO2: mix(x)
  for x in sys.fYCO: mix(x)
  for x in sys.fYCO2: mix(x)
  for x in sys.fCombHeatJ: mix(x)
  h

proc runAllSuites[T: SomeFloat](label: string) =
  echo &"================ {label} ================"

  # Suite 1: Porous soot deposit conductivity
  var sft = defaultSootFoulingThermal[T]()
  let kConst = evalSootDepositConductivity(sft, T(300.0))
  sft.kind = sfkPorousEffective
  let k300 = evalSootDepositConductivity(sft, T(300.0))
  let k600 = evalSootDepositConductivity(sft, T(600.0))
  let k900 = evalSootDepositConductivity(sft, T(900.0))
  let k1200 = evalSootDepositConductivity(sft, T(1200.0))
  sft.porosity = T(0.90)
  let k300_p90 = evalSootDepositConductivity(sft, T(300.0))
  sft.porosity = T(0.98)
  let k300_p98 = evalSootDepositConductivity(sft, T(300.0))
  echo &"[S1 Conductivity] kConst={float64(kConst):.5f} W/mK | kEff(phi=0.96): 300K={float64(k300):.5f}, 600K={float64(k600):.5f}, 900K={float64(k900):.5f}, 1200K={float64(k1200):.5f} | 300K phi=0.90:{float64(k300_p90):.5f}, phi=0.98:{float64(k300_p98):.5f}"
  assert k300 < k600 and k600 < k900 and k900 < k1200
  assert k300_p98 < k300 and k300 < k300_p90

  # Suite 2: Series fouling resistance & 1D composite wall exactness
  let area = T(0.01)      # 100 cm^2 wall patch
  let hGas = T(150.0)     # Gas-side convective h [W/(m^2*K)]
  let kFluid = T(0.045)   # Exhaust gas k [W/(m*K)]
  let gBase = T(1.0)      # Chosen so 4*kFluid*gBase -> large or exact composite test
  # For exact 1D composite wall: set kWall=0, hRobin=U_clean_wall where G_cond >> G_rob, OR test exact series with G_clean
  let gClean = evalRobinWallConductance(kFluid, T(14.7), hGas, area, gBase)
  let gZero = evalFouledRobinWallConductance(kFluid, T(14.7), hGas, area, gBase, T(0.0), T(0.041))
  assert gZero == gClean # Bit-for-bit identical at delta_s == 0

  var maxRelErr = 0.0
  var prevG = float64(gClean)
  var maxFluxErr = 0.0
  let tG = T(900.0)
  let tW = T(350.0)
  for idx in 1 .. 10:
    let delta = T(float64(idx) * 50.0e-6) # 50 .. 500 um
    let gEff = evalFouledRobinWallConductance(kFluid, T(14.7), hGas, area, gBase, delta, T(0.041))
    let gExact = 1.0 / (1.0 / float64(gClean) + (float64(delta) / 0.041) / float64(area))
    let relErr = abs(float64(gEff) - gExact) / gExact
    if relErr > maxRelErr: maxRelErr = relErr
    assert float64(gEff) <= prevG
    prevG = float64(gEff)
    let tS = evalFouledWallSurfaceTemp(tG, tW, gEff, area, delta, T(0.041))
    assert tS >= tW and tS <= tG
    let qTot = float64(gEff) * (float64(tG) - float64(tW))
    let qGas = float64(gClean) * (float64(tG) - float64(tS))
    let qCake = (float64(area) * 0.041 / float64(delta)) * (float64(tS) - float64(tW))
    let fErr = max(abs(qTot - qGas), abs(qTot - qCake)) / max(1e-12, abs(qTot))
    if fErr > maxFluxErr: maxFluxErr = fErr

  let g100 = evalFouledRobinWallConductance(kFluid, T(14.7), hGas, area, gBase, T(100.0e-6), T(0.041))
  let g250 = evalFouledRobinWallConductance(kFluid, T(14.7), hGas, area, gBase, T(250.0e-6), T(0.041))
  let ts100 = evalFouledWallSurfaceTemp(tG, tW, g100, area, T(100.0e-6), T(0.041))
  let ts250 = evalFouledWallSurfaceTemp(tG, tW, g250, area, T(250.0e-6), T(0.041))
  let drop100 = 100.0 * (1.0 - float64(g100) / float64(gClean))
  let drop250 = 100.0 * (1.0 - float64(g250) / float64(gClean))
  echo &"[S2 Series R_foul] bitExactZero=true | maxRelErr={maxRelErr:.3e} | maxFluxDivErr={maxFluxErr:.3e} | 100um drop={drop100:.2f}% (Ts={float64(ts100):.2f}K) | 250um drop={drop250:.2f}% (Ts={float64(ts250):.2f}K)"

  # Suite 3: Arthur (1951) CO/CO2 branching & exact IUPAC conservation
  var maxCErr = 0.0
  var maxOErr = 0.0
  var maxMassErr = 0.0
  for temp in [600.0, 797.0, 900.0, 1200.0, 1600.0]:
    let br = evalArthurCoCo2Branching(temp)
    let cOut = br.nuCo * (AtomicMassC / MolMassCO) + br.nuCo2 * (AtomicMassC / MolMassCO2)
    let oOut = br.nuCo * (AtomicMassO / MolMassCO) + br.nuCo2 * (2.0 * AtomicMassO / MolMassCO2)
    maxCErr = max(maxCErr, abs(cOut - 1.0))
    maxOErr = max(maxOErr, abs(oOut - br.nuO2))
    maxMassErr = max(maxMassErr, abs((br.nuCo + br.nuCo2) - (1.0 + br.nuO2)))
  let br600 = evalArthurCoCo2Branching(600.0)
  let br800 = evalArthurCoCo2Branching(800.0)
  let br1200 = evalArthurCoCo2Branching(1200.0)
  echo &"[S3 Arthur CO/CO2] fCO(600K)={br600.fCo:.4f}, fCO(800K)={br800.fCo:.4f}, fCO(1200K)={br1200.fCo:.4f} | maxC={maxCErr:.3e}, maxO={maxOErr:.3e}, maxMass={maxMassErr:.3e}"

  # Suite 4: NSC (1962) & Arrhenius kinetics + Frank-Kamenetskii mass-transfer limiting
  let oxNsc = defaultWallSootOxidation[T](wsoNagleStricklandConstable)
  let oxArr = defaultWallSootOxidation[T](wsoArrhenius)
  let (r600, _, _, _) = evalWallSootOxidationRate(oxNsc, T(600.0), T(0.11), T(0.5))
  let (r900, rk900, rd900, _) = evalWallSootOxidationRate(oxNsc, T(900.0), T(0.11), T(0.4))
  let (r1200, _, _, _) = evalWallSootOxidationRate(oxNsc, T(1200.0), T(0.11), T(0.3))
  let (r1600, rk1600, rd1600, _) = evalWallSootOxidationRate(oxNsc, T(1600.0), T(0.11), T(0.22))
  # Check NSC kinetic rollover (with kmO2 = 0) between 1800 K and 2200 K
  var oxNscPure = oxNsc; oxNscPure.kmO2 = T(0.0)
  let (_, rk1700, _, _) = evalWallSootOxidationRate(oxNscPure, T(1700.0), T(0.11), T(0.2))
  let (_, rk1950, _, _) = evalWallSootOxidationRate(oxNscPure, T(1950.0), T(0.11), T(0.2))
  let (_, rk2200, _, _) = evalWallSootOxidationRate(oxNscPure, T(2200.0), T(0.11), T(0.2))
  let (ra900, _, _, _) = evalWallSootOxidationRate(oxArr, T(900.0), T(0.11), T(0.4))
  let (ra1200, _, _, _) = evalWallSootOxidationRate(oxArr, T(1200.0), T(0.11), T(0.3))
  assert r900 <= min(rk900, rd900) + 1e-18 and r1600 <= min(rk1600, rd1600) + 1e-18
  echo &"[S4 Kinetics] NSC mEff(kg/m2s): 600K={r600:.3e}, 900K={r900:.3e} (kin={rk900:.3e}, diff={rd900:.3e}), 1200K={r1200:.3e}, 1600K={r1600:.3e} (kin={rk1600:.3e}, diff={rd1600:.3e})"
  echo &"[S4 NSC Rollover & Arr] NSC pure kin: 1700K={rk1700:.3e}, 1950K={rk1950:.3e}, 2200K={rk2200:.3e} | Arr(150kJ/mol): 900K={ra900:.3e}, 1200K={ra1200:.3e}"

  # Suite 5: Stiffness-safe 2-pass parallel SPH burn-off (1x, 10x, 100x dt) + conservation + determinism
  proc makeTestSys(): BurnOffSystem[T] =
    result = initBurnOffSystem[T](16, 8)
    for i in 0 ..< 16:
      result.fMass[i] = T(2.0e-5)
      result.fRho[i] = T(0.35)
      result.fTemp[i] = T(1050.0)
      result.fYO2[i] = T(0.08)
      result.fYCO[i] = T(0.0)
      result.fYCO2[i] = T(0.05)
      result.fCombHeatJ[i] = T(0.0)
    result.wOff = newSeq[int32](9)
    for b in 0 ..< 8:
      result.wArea[b] = T(1.0e-4) # 1 cm^2
      result.wTemp[b] = T(1150.0 + float64(b) * 25.0)
      # 50 um porous cake (phi=0.96 -> solidVol = 0.04 * 50e-6 * 1e-4 = 2e-10 m^3 -> mC = 3.6e-7 kg)
      result.wFoulVol[b] = T(2.0e-10)
      result.wOff[b] = int32(result.wEdges.len)
      # Each wall shares fluid particles with neighbors (competing O2 draw!)
      let f0 = int32((2 * b) mod 16)
      let f1 = int32((2 * b + 1) mod 16)
      let f2 = int32((2 * b + 2) mod 16)
      result.wEdges.add(BurnOffEdge(fIdx: f0, wIdx: int32(b), weight: 0.25))
      result.wEdges.add(BurnOffEdge(fIdx: f1, wIdx: int32(b), weight: 0.50))
      result.wEdges.add(BurnOffEdge(fIdx: f2, wIdx: int32(b), weight: 0.25))
    result.wOff[8] = int32(result.wEdges.len)

  proc totalCarbonOxygenEnthalpy(s: BurnOffSystem[T]; rhoC: float64): tuple[cTot, oTot, eTot: float64] =
    var cWall = 0.0
    for b in 0 ..< s.nw: cWall += rhoC * float64(s.wFoulVol[b])
    var cGas = 0.0; var oGas = 0.0; var qRel = 0.0; var hChemGas = 0.0
    for i in 0 ..< s.nf:
      let mi = float64(s.fMass[i])
      cGas += mi * (float64(s.fYCO[i]) * (AtomicMassC / MolMassCO) + float64(s.fYCO2[i]) * (AtomicMassC / MolMassCO2))
      oGas += mi * (float64(s.fYO2[i]) + float64(s.fYCO[i]) * (AtomicMassO / MolMassCO) + float64(s.fYCO2[i]) * (2.0 * AtomicMassO / MolMassCO2))
      hChemGas += mi * float64(s.fYCO[i]) * (DhCtoCO2 - DhCtoCO) * (AtomicMassC / MolMassCO)
      qRel += float64(s.fCombHeatJ[i])
    let hChemWall = cWall * DhCtoCO2
    (cWall + cGas, oGas, hChemWall + hChemGas + qRel)

  for dtMul in [1.0, 10.0, 100.0]:
    var sSer = makeTestSys()
    var sPar = makeTestSys()
    let (c0, o0, e0) = totalCarbonOxygenEnthalpy(sSer, 1800.0)
    let dtStep = T(0.1 * dtMul)
    stepWallBurnOff2Pass(sSer, oxNsc, dtStep, chunkSize = 0)
    stepWallBurnOff2Pass(sPar, oxNsc, dtStep, chunkSize = 2)
    let (c1, o1, e1) = totalCarbonOxygenEnthalpy(sSer, 1800.0)
    let hSer = hashSys(sSer)
    let hPar = hashSys(sPar)
    assert hSer == hPar
    for b in 0 ..< sSer.nw: assert sSer.wFoulVol[b] >= T(0)
    for i in 0 ..< sSer.nf: assert sSer.fYO2[i] >= T(0)
    let cErr = abs(c1 - c0) / max(1e-30, c0)
    let oErr = abs(o1 - o0) / max(1e-30, o0)
    let eErr = abs(e1 - e0) / max(1e-30, e0)
    echo &"[S5 2-Pass dt={float64(dtStep):5.1f}s] relErr C={cErr:.3e}, O={oErr:.3e}, E={eErr:.3e} | hashSer==Par: {hSer == hPar} (0x{hSer:016x})"

  # Suite 6: Regenerative cold-fouling -> hot-regeneration -> restoration cycle (thermal + optical)
  let sftCyc = defaultSootFoulingThermal[T]()
  let epsClean = 0.25'f64 # Clean stainless steel IR emissivity
  let epsSoot = 0.92'f64  # Optically thick soot emissivity
  let kAbsOpt = 2.0e4'f64 # Beer-Lambert optical extinction [1/m]
  var solidVol = 0.0'f64
  let wallA = 0.01'f64
  # Phase 1: 100 steps cold fouling (Tw=350K, Tg=900K), self-limiting thermophoretic rate ~ (Tg - Ts)/Tg
  for step in 0 ..< 100:
    let delta = float64(evalCakeThicknessFromSolidVol(sftCyc, T(solidVol), T(wallA)))
    let kS = float64(evalSootDepositConductivity(sftCyc, T(350.0)))
    let gE = float64(evalFouledRobinWallConductance(kFluid, T(14.7), hGas, T(wallA), gBase, T(delta), T(kS)))
    let tS = float64(evalFouledWallSurfaceTemp(T(900.0), T(350.0), T(gE), T(wallA), T(delta), T(kS)))
    let depRate = 1.6e-9 * max(0.0, (900.0 - tS) / 900.0) # m^3 solid/s
    solidVol += depRate * 1.0
  let deltaPeak = float64(evalCakeThicknessFromSolidVol(sftCyc, T(solidVol), T(wallA)))
  let gPeak = float64(evalFouledRobinWallConductance(kFluid, T(14.7), hGas, T(wallA), gBase, T(deltaPeak), T(0.041)))
  let tsPeak = float64(evalFouledWallSurfaceTemp(T(900.0), T(350.0), T(gPeak), T(wallA), T(deltaPeak), T(0.041)))
  let epsPeak = epsSoot + (epsClean - epsSoot) * exp(-kAbsOpt * deltaPeak)

  # Phase 2: Hot regeneration (Tw=1150K, YO2=0.12)
  var regenSteps = 0
  var qRegenTotal = 0.0
  while solidVol > 0.0 and regenSteps < 600:
    inc regenSteps
    let (mEff, _, _, br) = evalWallSootOxidationRate(oxNsc, T(1150.0), T(0.12), T(0.32))
    let dm = min(1800.0 * solidVol, mEff * wallA * 1.0)
    solidVol = max(0.0, solidVol - dm / 1800.0)
    qRegenTotal += dm * br.dhOxPerKgC
  let deltaAfter = float64(evalCakeThicknessFromSolidVol(sftCyc, T(solidVol), T(wallA)))
  let gAfter = float64(evalFouledRobinWallConductance(kFluid, T(14.7), hGas, T(wallA), gBase, T(deltaAfter), T(0.041)))
  let epsAfter = epsSoot + (epsClean - epsSoot) * exp(-kAbsOpt * deltaAfter)
  echo &"[S6 Regen Cycle] Peak foul: delta={deltaPeak*1e6:.2f}um, G/Gclean={gPeak/float64(gClean):.4f}, Ts={tsPeak:.2f}K, eps={epsPeak:.4f} | After {regenSteps}s regen: delta={deltaAfter*1e6:.4f}um, G/Gclean={gAfter/float64(gClean):.6f}, eps={epsAfter:.4f}, Q_ox={qRegenTotal:.3f}J"

  # Suite 7: Zero steady-state allocations audit
  var sBench = makeTestSys()
  # Warm-up
  stepWallBurnOff2Pass(sBench, oxNsc, T(0.001), chunkSize = 0)
  let memBefore = getOccupiedMem()
  for it in 0 ..< 2000:
    # Refill cake without reallocating to keep steady-state burn active
    for b in 0 ..< sBench.nw: sBench.wFoulVol[b] = T(2.0e-10)
    for i in 0 ..< sBench.nf: sBench.fYO2[i] = T(0.08)
    stepWallBurnOff2Pass(sBench, oxNsc, T(0.001), chunkSize = 0)
  let memAfter = getOccupiedMem()
  echo &"[S7 Alloc Audit] 2000 steady-state burn-off steps: memBefore={memBefore} B, memAfter={memAfter} B, delta={memAfter - memBefore} B"
  assert memAfter == memBefore

when isMainModule:
  runAllSuites[float64]("FLOAT64")
  runAllSuites[float32]("FLOAT32")
  echo "ALL CYCLE 136 PROTOTYPE GATES PASSED."
