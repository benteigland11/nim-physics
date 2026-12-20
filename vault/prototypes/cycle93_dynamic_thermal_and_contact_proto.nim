## Cycle 93 (Slot 1) Empirical Prototype:
## Heterogeneous Dynamic Thermal Boundaries & Conjugate Solid-Solid Contact Conduction
## Tests both float64 and float32 against exact analytical solutions.

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, quat]
import ../../src/nim_physics/fluid/[kernels, rheology]

type
  ThermalContactKind* = enum
    tccNone          ## No direct solid-solid contact conduction
    tccConstant      ## Constant pair conductance G_c = conductance (W/K) when F_n > 0
    tccCmyPlastic    ## Cooper-Mikic-Yovanovich (1969): 1.25 * k_s * (m/sigma) * A * (F_n / (A * H_c))^0.95
    tccHertzElastic  ## Holm (1958) / Batchelor-O'Brien (1977): 2 * k_s * (3 * F_n * R* / (4 * E*))^{1/3}

  ThermalContactModel*[T: SomeFloat] = object
    kind*: ThermalContactKind
    conductance*: T          ## G_0 (W/K) for tccConstant
    roughnessM*: T           ## RMS surface roughness sigma (m) for tccCmyPlastic (combined: sqrt(sA^2+sB^2))
    asperitySlope*: T        ## RMS asperity slope m (-) for tccCmyPlastic (combined: sqrt(mA^2+mB^2))
    microhardnessPa*: T      ## Vickers microhardness H_c (Pa) for tccCmyPlastic (combined: min(HA, HB))
    apparentAreaM2*: T       ## Reference apparent contact area A_app (m^2) for tccCmyPlastic
    effRadiusM*: T           ## Effective Hertz radius R* (m) for tccHertzElastic
    effModulusPa*: T         ## Effective Hertz modulus E* (Pa) for tccHertzElastic
    maxConductance*: T       ## Optional upper clamp G_max (W/K); <= 0 means unclamped

  SolidThermalEdge[T: SomeFloat] = object
    nodeA*, nodeB*: int32    ## nodeA >= 0; nodeB >= 0 for dynamic-dynamic, nodeB == -1 for dynamic-isothermal
    gVal*: T                 ## Conductance G_c (W/K)
    tFixed*: T               ## Fixed temperature T_B (K) when nodeB == -1

func harmonicConductivity[T: SomeFloat](kA, kB: T): T {.inline.} =
  if kA <= T(0) or kB <= T(0): return T(0)
  (T(2) * kA * kB) / (kA + kB)

func evalSolidContactConductance*[T: SomeFloat](
  m: ThermalContactModel[T];
  kA, kB, normalForceN: T;
): T {.inline.} =
  if m.kind == tccNone or normalForceN <= T(0):
    return T(0)
  var g = T(0)
  case m.kind
  of tccNone:
    return T(0)
  of tccConstant:
    g = max(m.conductance, T(0))
  of tccCmyPlastic:
    let ks = harmonicConductivity(kA, kB)
    if ks <= T(0) or m.roughnessM <= T(0) or m.asperitySlope <= T(0) or
       m.microhardnessPa <= T(0) or m.apparentAreaM2 <= T(0):
      return T(0)
    let pOverH = normalForceN / (m.apparentAreaM2 * m.microhardnessPa)
    g = T(1.25) * ks * (m.asperitySlope / m.roughnessM) * m.apparentAreaM2 * pow(pOverH, T(0.95))
  of tccHertzElastic:
    let ks = harmonicConductivity(kA, kB)
    if ks <= T(0) or m.effRadiusM <= T(0) or m.effModulusPa <= T(0):
      return T(0)
    let aH = cbrt((T(0.75) * normalForceN * m.effRadiusM) / m.effModulusPa)
    g = T(2) * ks * aH
  if m.maxConductance > T(0) and g > m.maxConductance:
    g = m.maxConductance
  g

proc solvePureSolidThermalPcg[T: SomeFloat](
  nNodes: int;
  cCap: openArray[T];
  t0: openArray[T];
  qSource: openArray[T];
  edges: openArray[SolidThermalEdge[T]];
  dt: T;
  maxIters: int = 200;
): tuple[tNew: seq[T]; iters: int; relResid: T] =
  var diag = newSeq[T](nNodes)
  var b = newSeq[T](nNodes)
  for k in 0 ..< nNodes:
    diag[k] = cCap[k]
    b[k] = dt * qSource[k]
  for e in edges:
    let dtG = dt * e.gVal
    if e.nodeB >= 0:
      let a = int(e.nodeA); let bIdx = int(e.nodeB)
      diag[a] += dtG; diag[bIdx] += dtG
      let flux = dtG * (t0[a] - t0[bIdx])
      b[a] -= flux; b[bIdx] += flux
    else:
      let a = int(e.nodeA)
      diag[a] += dtG
      b[a] -= dtG * (t0[a] - e.tFixed)

  var x = newSeq[T](nNodes)
  var r = b
  var z = newSeq[T](nNodes)
  var p = newSeq[T](nNodes)
  var ap = newSeq[T](nNodes)
  var bNorm2 = T(0)
  for k in 0 ..< nNodes:
    bNorm2 += b[k] * b[k]
    z[k] = r[k] / max(diag[k], T(1e-30))
    p[k] = z[k]
  let bNorm = sqrt(bNorm2)
  let rTol = when T is float32: T(1e-6) else: T(1e-13)
  if bNorm <= T(1e-30):
    return (@t0, 0, T(0))

  var rz = T(0)
  for k in 0 ..< nNodes: rz += r[k] * z[k]
  var it = 0
  var lastRel = T(0)
  while it < maxIters:
    var r2 = T(0)
    for k in 0 ..< nNodes: r2 += r[k] * r[k]
    lastRel = sqrt(r2) / bNorm
    if lastRel <= rTol: break
    for k in 0 ..< nNodes: ap[k] = cCap[k] * p[k]
    for e in edges:
      let dtG = dt * e.gVal
      if e.nodeB >= 0:
        let a = int(e.nodeA); let bIdx = int(e.nodeB)
        let f = dtG * (p[a] - p[bIdx])
        ap[a] += f; ap[bIdx] -= f
      else:
        let a = int(e.nodeA)
        ap[a] += dtG * p[a]
    var pap = T(0)
    for k in 0 ..< nNodes: pap += p[k] * ap[k]
    if pap <= T(1e-30): break
    let alpha = rz / pap
    var rzNew = T(0)
    for k in 0 ..< nNodes:
      x[k] += alpha * p[k]
      r[k] -= alpha * ap[k]
      z[k] = r[k] / max(diag[k], T(1e-30))
      rzNew += r[k] * z[k]
    if abs(rz) <= T(1e-30):
      inc it; break
    let beta = rzNew / rz
    for k in 0 ..< nNodes: p[k] = z[k] + beta * p[k]
    rz = rzNew
    inc it

  var tNew = newSeq[T](nNodes)
  for k in 0 ..< nNodes: tNew[k] = t0[k] + x[k]
  (tNew, it, lastRel)

proc runAll[T: SomeFloat](label: string) =
  echo "================================================================"
  echo "Precision: ", label
  echo "================================================================"

  # --- EXP 1: Subadditive Contact-Point Aggregation Trap ---
  block exp1:
    let kA = T(400.0); let kB = T(200.0) # Copper-Aluminum
    let fnTotal = T(100.0)
    let mConst = ThermalContactModel[T](kind: tccConstant, conductance: T(50.0))
    let mCmy = ThermalContactModel[T](
      kind: tccCmyPlastic,
      roughnessM: T(2e-6), asperitySlope: T(0.1),
      microhardnessPa: T(1.0e9), apparentAreaM2: T(1e-4),
    )
    let mHertz = ThermalContactModel[T](
      kind: tccHertzElastic,
      effRadiusM: T(0.05), effModulusPa: T(50.0e9),
    )
    let gConstExact = evalSolidContactConductance(mConst, kA, kB, fnTotal)
    let gCmyExact = evalSolidContactConductance(mCmy, kA, kB, fnTotal)
    let gHertzExact = evalSolidContactConductance(mHertz, kA, kB, fnTotal)
    echo "[EXP 1] Contact-point aggregation trap (Fn=100 N):"
    for nc in [1, 4, 20]:
      let fnPt = fnTotal / T(nc)
      var gConstNaive = T(0); var gCmyNaive = T(0); var gHertzNaive = T(0)
      for _ in 0 ..< nc:
        gConstNaive += evalSolidContactConductance(mConst, kA, kB, fnPt)
        gCmyNaive += evalSolidContactConductance(mCmy, kA, kB, fnPt)
        gHertzNaive += evalSolidContactConductance(mHertz, kA, kB, fnPt)
      echo &"  Nc={nc:2d}: Const naive/exact={gConstNaive/gConstExact:.4f} | CMY naive/exact={gCmyNaive/gCmyExact:.4f} | Hertz naive/exact={gHertzNaive/gHertzExact:.4f} (theory Nc^(2/3)={pow(float64(nc), 2.0/3.0):.4f})"

  # --- EXP 2: Dry-Mode Solid-Solid Analytical Benchmarks & Stiffness ---
  block exp2:
    echo "[EXP 2] Dry-mode solid-solid contact conduction (nf=0):"
    let c1 = T(100.0); let c2 = T(300.0); let gC = T(25.0)
    let tau = (c1 * c2) / ((c1 + c2) * gC) # = 3.0 s
    let t1_0 = T(400.0); let t2_0 = T(300.0)
    let e0 = c1 * t1_0 + c2 * t2_0
    let tEq = e0 / (c1 + c2) # = 325.0 K
    let edges = @[SolidThermalEdge[T](nodeA: 0, nodeB: 1, gVal: gC)]
    for dtOverTau in [0.01, 0.1, 1.0, 100.0, 1e5]:
      let dt = T(dtOverTau) * tau
      let (tNew, iters, relRes) = solvePureSolidThermalPcg(2, [c1, c2], [t1_0, t2_0], [T(0), T(0)], edges, dt)
      let dTExactBe = (t1_0 - t2_0) / (T(1) + dt / tau)
      let dTNum = tNew[0] - tNew[1]
      let beErr = abs(dTNum - dTExactBe) / max(abs(dTExactBe), T(1e-12))
      let eNew = c1 * tNew[0] + c2 * tNew[1]
      let eErr = abs(eNew - e0) / e0
      echo &"  dt/tau={dtOverTau:8.2e}: iters={iters:2d} dT_BE_relErr={beErr:.3e} |dE|/E0={eErr:.3e} T1={tNew[0]:.4f} T2={tNew[1]:.4f} (Teq={tEq:.1f})"

    # 10-body stiff chain (dt/tau = 1000)
    let nChain = 10
    var cChain = newSeq[T](nChain)
    var tChain = newSeq[T](nChain)
    var qChain = newSeq[T](nChain)
    var eChain = newSeq[SolidThermalEdge[T]]()
    var e0Chain = T(0)
    for k in 0 ..< nChain:
      cChain[k] = T(10.0) + T(k) * T(2.0)
      tChain[k] = T(300.0) + T(k) * T(20.0)
      e0Chain += cChain[k] * tChain[k]
    for k in 0 ..< nChain - 1:
      eChain.add SolidThermalEdge[T](nodeA: int32(k), nodeB: int32(k + 1), gVal: T(1e4))
    let (tChNew, itCh, resCh) = solvePureSolidThermalPcg(nChain, cChain, tChain, qChain, eChain, T(1.0))
    var e1Chain = T(0)
    for k in 0 ..< nChain: e1Chain += cChain[k] * tChNew[k]
    echo &"  10-body stiff chain (dt*G/C~1000): iters={itCh} relResid={resCh:.3e} |dE|/E0={abs(e1Chain-e0Chain)/e0Chain:.3e} spread={tChNew[^1]-tChNew[0]:.4e} K"

    # Dynamic solid contacting isothermal static solid (nodeB == -1)
    let eIso = @[SolidThermalEdge[T](nodeA: 0, nodeB: -1, gVal: T(20.0), tFixed: T(300.0))]
    let (tIso, itIso, _) = solvePureSolidThermalPcg(1, [T(100.0)], [T(400.0)], [T(0)], eIso, T(5.0))
    # tau = 100/20 = 5.0 -> dt/tau = 1.0 -> T_exact_BE = 300 + 100/2 = 350.0
    echo &"  Dynamic-to-isothermal (dt=tau): iters={itIso} T={tIso[0]:.6f} (exact BE 350.0, err={abs(tIso[0]-T(350.0)):.3e})"

  # --- EXP 3: CMY & Hertz Scaling Laws ---
  block exp3:
    let kA = T(400.0); let kB = T(100.0) # ks = 160.0
    let mCmy = ThermalContactModel[T](
      kind: tccCmyPlastic, roughnessM: T(1e-6), asperitySlope: T(0.1),
      microhardnessPa: T(5e8), apparentAreaM2: T(1e-4),
    )
    let g1 = evalSolidContactConductance(mCmy, kA, kB, T(10.0))
    let g2 = evalSolidContactConductance(mCmy, kA, kB, T(1000.0)) # 100x force
    let cmySlope = ln(float64(g2 / g1)) / ln(100.0)
    let mHertz = ThermalContactModel[T](kind: tccHertzElastic, effRadiusM: T(0.05), effModulusPa: T(50e9))
    let h1 = evalSolidContactConductance(mHertz, kA, kB, T(10.0))
    let h2 = evalSolidContactConductance(mHertz, kA, kB, T(1000.0))
    let hertzSlope = ln(float64(h2 / h1)) / ln(100.0)
    echo &"[EXP 3] Scaling laws: CMY exponent={cmySlope:.6f} (exact 0.950000, err={abs(cmySlope-0.95):.3e}) | Hertz exponent={hertzSlope:.6f} (exact 0.333333, err={abs(hertzSlope-1.0/3.0):.3e})"

  # --- EXP 4 & 5: 3D SPH Heterogeneous Dynamic Wall (Adiabatic, Robin, Flux, 3D Rotation, Q_s) ---
  block exp45:
    let dx = T(0.02)
    let h = T(2.0) * dx
    let kern = initFluidKernel[T](h)
    let h2 = kern.h2
    let eps2 = T(0.01) * h2
    let rho0 = T(1000.0)
    let vol = dx * dx * dx
    let mass = rho0 * vol
    let cp = T(4184.0)
    let kFl = T(0.6)
    let invXiDir = T(1) / T(XiWallFluxDirectedWendlandC2)

    # 3D patch: nx=6, nz=6 periodic-like interior check, wall at y=0, -dx (2 layers), fluid at y=+dx, +2dx, +3dx
    let nx = 6; let nz = 6; let nyF = 3; let nyW = 2
    var fPos = newSeq[Vec3[T]]()
    var wPos = newSeq[Vec3[T]]()
    var wNorm = newSeq[Vec3[T]]()
    var wCond = newSeq[T]()
    var wRobin = newSeq[T]()
    var wFlux = newSeq[T]()
    var wHalf = newSeq[int]() # 0 = x<3 (conducting), 1 = x>=3 (adiabatic)

    # Arbitrary 3D rotation to verify rotational invariance of directed area weighting!
    let rotQ = normalize(quatFromAxisAngle(normalize(vec3(T(0.3), T(0.7), T(-0.5))), T(1.13)))

    for ix in 0 ..< nx:
      for iz in 0 ..< nz:
        for iy in 1 .. nyF:
          let pLoc = vec3((T(ix) + T(0.5)) * dx, T(iy) * dx, (T(iz) + T(0.5)) * dx)
          fPos.add rotate(rotQ, pLoc)
        for iy in 0 ..< nyW:
          let pLoc = vec3((T(ix) + T(0.5)) * dx, -T(iy) * dx, (T(iz) + T(0.5)) * dx)
          wPos.add rotate(rotQ, pLoc)
          wNorm.add rotate(rotQ, vec3(T(0), T(1), T(0)))
          let isRight = ix >= nx div 2
          wHalf.add (if isRight: 1 else: 0)
          wCond.add (if isRight: T(0) else: T(50.0))
          wRobin.add (if isRight: T(0) else: T(200.0))
          wFlux.add (if isRight: T(0) else: T(5000.0))

    # Measure effective area A_eff for interior column (ix=1, iz=2..3) and total power for flux patch
    var totalAreaCond = T(0)
    var totalAreaAdia = T(0)
    var totalCondSum = T(0)
    var totalPowerFlux = T(0)
    let nf = fPos.len; let nw = wPos.len
    for i in 0 ..< nf:
      for b in 0 ..< nw:
        let diff = fPos[i] - wPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2 and r2 > T(1e-24):
          let r = sqrt(r2)
          let negWpor = (-kern.cGradW * (let d = T(1) - r * kern.invH; d * d * d))
          let dotN = dot(diff, wNorm[b])
          let aEff = if dotN > T(0): invXiDir * vol * vol * negWpor * dotN else: T(0)
          if wHalf[b] == 0:
            totalAreaCond += aEff
            let gBase = vol * vol * negWpor * r2 / (r2 + eps2)
            totalCondSum += evalRobinWallConductance(kFl, wCond[b], wRobin[b], aEff, gBase)
            totalPowerFlux += evalWallImposedFluxPower(wFlux[b], aEff)
          else:
            let gBase = vol * vol * negWpor * r2 / (r2 + eps2)
            let gAdia = evalRobinWallConductance(kFl, wCond[b], wRobin[b], aEff, gBase)
            totalAreaAdia += gAdia
    # Note: because boundary patch is finite 3x6 without periodic wrapping, check interior sample (ix=1, iz=2..3)
    # Wait: let's measure exact per-column area for an interior wall column (ix=1, iz=2) where full support is inside fluid!
    var colArea = T(0)
    for i in 0 ..< nf:
      for b in 0 ..< nw:
        # interior column b: ix=1, iz=2 -> in loop order: b_col = (1*nz + 2)*nyW + iy
        let bCol = b div nyW
        if bCol == 1 * nz + 2:
          let diff = fPos[i] - wPos[b]
          let r2 = lengthSq(diff)
          if r2 < h2 and r2 > T(1e-24):
            let negWpor = (-kern.cGradW * (let d = T(1) - sqrt(r2) * kern.invH; d * d * d))
            let dotN = dot(diff, wNorm[b])
            if dotN > T(0):
              colArea += invXiDir * vol * vol * negWpor * dotN
    let exactColArea = dx * dx
    let colAreaErr = abs(colArea - exactColArea) / exactColArea
    echo &"[EXP 4/5] 3D rotated heterogeneous dynamic wall (rotQ 1.13 rad):"
    echo &"  Interior column A_eff={colArea:.6e} vs exact dx^2={exactColArea:.6e} (relErr={colAreaErr*100:.4f}%)"
    echo &"  Adiabatic half total conductance={totalAreaAdia:.3e} (exact 0)"

    # Now solve coupled fluid + 3-solid (Rigid + Soft + Art) monolithic SPD PCG with:
    # - Fluid coupled to Rigid (node 0) via heterogeneous wall (half Robin+Cond, half adiabatic)
    # - Rigid (node 0) <-> Soft (node 1) via CMY plastic contact
    # - Soft (node 1) <-> Art (node 2) via Hertz elastic contact
    # - Closed system (Q_s = 0) -> exact machine-precision energy conservation!
    # - Open system (Q_s = 100 W on node 0) -> exact dE == dt * Q_s!
    let cSolid = [T(200.0), T(150.0), T(100.0)]
    let tSolid0 = [T(400.0), T(340.0), T(280.0)]
    let mCmy = ThermalContactModel[T](
      kind: tccCmyPlastic, roughnessM: T(2e-6), asperitySlope: T(0.1),
      microhardnessPa: T(1e9), apparentAreaM2: T(1e-4),
    )
    let mHertz = ThermalContactModel[T](kind: tccHertzElastic, effRadiusM: T(0.05), effModulusPa: T(50e9))
    let g01 = evalSolidContactConductance(mCmy, T(400.0), T(50.0), T(250.0))
    let g12 = evalSolidContactConductance(mHertz, T(50.0), T(200.0), T(80.0))
    let sEdges = @[
      SolidThermalEdge[T](nodeA: 0, nodeB: 1, gVal: g01),
      SolidThermalEdge[T](nodeA: 1, nodeB: 2, gVal: g12),
    ]

    # Precompute fluid-solid edges (fluid particle i <-> solid node 0)
    var gFlRigid = newSeq[T](nf)
    for i in 0 ..< nf:
      var gAcc = T(0)
      for b in 0 ..< nw:
        let diff = fPos[i] - wPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2 and r2 > T(1e-24):
          let negWpor = (-kern.cGradW * (let d = T(1) - sqrt(r2) * kern.invH; d * d * d))
          let dotN = dot(diff, wNorm[b])
          let aEff = if dotN > T(0): invXiDir * vol * vol * negWpor * dotN else: T(0)
          let gBase = vol * vol * negWpor * r2 / (r2 + eps2)
          gAcc += evalRobinWallConductance(kFl, wCond[b], wRobin[b], aEff, gBase)
      gFlRigid[i] = gAcc

    # Solve monolithic (nf + 3) system for Q_s = 0 and Q_s = 100 W
    for qVal in [T(0.0), T(100.0)]:
      let nTot = nf + 3
      var cTot = newSeq[T](nTot)
      var tTot0 = newSeq[T](nTot)
      var qTot = newSeq[T](nTot)
      for i in 0 ..< nf:
        cTot[i] = mass * cp
        tTot0[i] = T(300.0)
      for s in 0 ..< 3:
        cTot[nf + s] = cSolid[s]
        tTot0[nf + s] = tSolid0[s]
      qTot[nf + 0] = qVal
      var allEdges = newSeq[SolidThermalEdge[T]]()
      for i in 0 ..< nf:
        if gFlRigid[i] > T(0):
          allEdges.add SolidThermalEdge[T](nodeA: int32(i), nodeB: int32(nf + 0), gVal: gFlRigid[i])
      for e in sEdges:
        allEdges.add SolidThermalEdge[T](nodeA: int32(nf) + e.nodeA, nodeB: int32(nf) + e.nodeB, gVal: e.gVal)
      let dt = T(0.5)
      let (tOut, itTot, resTot) = solvePureSolidThermalPcg(nTot, cTot, tTot0, qTot, allEdges, dt)
      var eStart = T(0); var eEnd = T(0)
      for k in 0 ..< nTot:
        eStart += cTot[k] * tTot0[k]
        eEnd += cTot[k] * tOut[k]
      let dE = eEnd - eStart
      let expectedDE = dt * qVal
      let balErr = abs(dE - expectedDE) / eStart
      echo &"  [EXP 6] 4-domain monolithic (Qs={qVal:5.1f} W): iters={itTot:2d} relResid={resTot:.3e} |dE - dt*Qs|/E0={balErr:.3e} T_solids=({tOut[nf]:.3f}, {tOut[nf+1]:.3f}, {tOut[nf+2]:.3f})"

runAll[float64]("float64")
runAll[float32]("float32")
