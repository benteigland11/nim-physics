## Cycle 102 (Slot 2) — Build Slice 26 Combined Live Pre-Flight Prototype
## Verifies live integration of:
##   1. Note 101: Symmetrized Gebhart-Oppenheim Gray-Body Radiation + Howell View Factors
##      + Sinkhorn-Knopp + Monolithic SPD Max-Tangent Majorant + D_ii-normalized residual
##   2. Note 102: Temperature-Dependent Friction mu(T_int) + Energy-Consistent Soft-Body
##      Thermal Softening E(T) + Scale-Normalized f32-safe SNH determinant + Passive Archard Wear
##   3. Unified Monolithic Picard-PCG loop coupling Conduction + Gray Radiation + Soft Enthalpy
##      + Frictional Heating simultaneously with exact First-Law conservation & bitwise determinism.

import std/[math, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3]
import ../../src/nim_physics/soft/[mesh, soft_body, constraints]
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/determinism

when defined(useF64):
  type Real = float64
  const RealName = "float64"
else:
  type Real = float32
  const RealName = "float32"

# =============================================================================
# 1. Pure Math Primitives (Target: src/nim_physics/fluid/rheology.nim)
# =============================================================================

func diffT4Factored*[T: SomeFloat](ta, tb: T): T {.inline.} =
  ## Cancellation-free factored (ta^4 - tb^4) with exact bitwise antisymmetry.
  (ta - tb) * (ta + tb) * (ta * ta + tb * tb)

func viewFactorCoaxialDisks*[T: SomeFloat](r1, r2, h: T): T =
  ## Howell Catalog C-41: coaxial parallel disks of radii r1, r2 separated by h > 0.
  if r1 <= T(0) or r2 <= T(0) or h <= T(0): return T(0)
  let R1 = float64(r1) / float64(h)
  let R2 = float64(r2) / float64(h)
  let X = 1.0 + (1.0 + R2 * R2) / (R1 * R1)
  let f12 = 0.5 * (X - sqrt(max(0.0, X * X - 4.0 * (R2 * R2) / (R1 * R1))))
  T(clamp(f12, 0.0, 1.0))

func projectSymmetricViewFactors*[T: SomeFloat](
  areas: openArray[T];
  rawF: openArray[T];
  n: int;
  closedEnclosure: bool;
  outS: var seq[T];
  maxIters = 200;
  tol = 1e-13;
): tuple[iters: int, maxClosureErr: float64] =
  ## Symmetric Sinkhorn-Knopp reciprocity & closure projection preserving exact zeros.
  outS.setLen(n * n)
  var s64 = newSeq[float64](n * n)
  var a64 = newSeq[float64](n)
  for i in 0 ..< n: a64[i] = max(0.0, float64(areas[i]))
  for i in 0 ..< n:
    for j in i ..< n:
      let sij = 0.5 * (a64[i] * max(0.0, float64(rawF[i * n + j])) +
                       a64[j] * max(0.0, float64(rawF[j * n + i])))
      s64[i * n + j] = sij
      s64[j * n + i] = sij
  var d = newSeq[float64](n)
  var it = 0
  var maxErr = 0.0
  for iter in 0 ..< maxIters:
    it = iter + 1
    maxErr = 0.0
    var anyScale = false
    for i in 0 ..< n:
      var rs = 0.0
      for j in 0 ..< n: rs += s64[i * n + j]
      if a64[i] <= 0.0 or rs <= 0.0:
        d[i] = 1.0
      elif closedEnclosure:
        let err = abs(rs - a64[i]) / a64[i]
        if err > maxErr: maxErr = err
        d[i] = sqrt(a64[i] / rs)
        anyScale = true
      else:
        if rs > a64[i]:
          let err = (rs - a64[i]) / a64[i]
          if err > maxErr: maxErr = err
          d[i] = sqrt(a64[i] / rs)
          anyScale = true
        else:
          d[i] = 1.0
    if not anyScale or maxErr <= tol:
      break
    for i in 0 ..< n:
      let di = d[i]
      for j in i ..< n:
        let v = di * s64[i * n + j] * d[j]
        s64[i * n + j] = v
        s64[j * n + i] = v
  for k in 0 ..< n * n: outS[k] = T(s64[k])
  (it, maxErr)

proc buildGrayBodyExchangeMatrix*[T: SomeFloat](
  areas: openArray[T];
  emissivity: openArray[T];
  symS: openArray[T];
  n: int;
  outW: var seq[T];
  outWa: var seq[T];
): bool =
  ## Exact singularity-free symmetrized Gebhart-Oppenheim exchange matrix W & ambient w_a
  ## via float64-promoted dense SPD Cholesky of M = A - R^(1/2) S R^(1/2).
  outW.setLen(n * n)
  outWa.setLen(n)
  if n == 0: return true
  var a64 = newSeq[float64](n)
  var e64 = newSeq[float64](n)
  var rSqrt = newSeq[float64](n)
  var sa = newSeq[float64](n)
  var M = newSeq[float64](n * n)
  for i in 0 ..< n:
    a64[i] = max(0.0, float64(areas[i]))
    e64[i] = clamp(float64(emissivity[i]), 0.0, 1.0)
    rSqrt[i] = sqrt(max(0.0, 1.0 - e64[i]))
    var rowSum = 0.0
    for j in 0 ..< n: rowSum += max(0.0, float64(symS[i * n + j]))
    sa[i] = max(0.0, a64[i] - rowSum)
  for i in 0 ..< n:
    for j in 0 ..< n:
      let sij = max(0.0, float64(symS[i * n + j]))
      M[i * n + j] = (if i == j: a64[i] else: 0.0) - rSqrt[i] * sij * rSqrt[j]
  # Unpivoted Cholesky M = L L^T
  var L = newSeq[float64](n * n)
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = M[i * n + j]
      for k in 0 ..< j: s -= L[i * n + k] * L[j * n + k]
      if i == j:
        if s <= 1e-30: return false
        L[i * n + j] = sqrt(s)
      else:
        L[i * n + j] = s / L[j * n + j]
  template solveM(rhs: openArray[float64]; dst: var seq[float64]) =
    for i in 0 ..< n:
      var s = rhs[i]
      for k in 0 ..< i: s -= L[i * n + k] * dst[k]
      dst[i] = s / L[i * n + i]
    for i in countdown(n - 1, 0):
      var s = dst[i]
      for k in (i + 1) ..< n: s -= L[k * n + i] * dst[k]
      dst[i] = s / L[i * n + i]

  var rhs = newSeq[float64](n)
  var sol = newSeq[float64](n)
  # Columns of S R^(1/2)
  var Y = newSeq[float64](n * n) # Y[:, j] = M^-1 R^(1/2) S[:, j]
  for j in 0 ..< n:
    for i in 0 ..< n: rhs[i] = rSqrt[i] * max(0.0, float64(symS[i * n + j]))
    solveM(rhs, sol)
    for i in 0 ..< n: Y[i * n + j] = sol[i]
  for i in 0 ..< n:
    for j in i ..< n:
      var bounce = 0.0
      for k in 0 ..< n:
        bounce += max(0.0, float64(symS[i * n + k])) * rSqrt[k] * Y[k * n + j]
      let wij = max(0.0, e64[i] * e64[j] * (max(0.0, float64(symS[i * n + j])) + bounce))
      outW[i * n + j] = T(wij)
      outW[j * n + i] = T(wij)
  for i in 0 ..< n: rhs[i] = rSqrt[i] * sa[i]
  solveM(rhs, sol)
  for i in 0 ..< n:
    var bounce = 0.0
    for k in 0 ..< n: bounce += max(0.0, float64(symS[i * n + k])) * rSqrt[k] * sol[k]
    outWa[i] = T(max(0.0, e64[i] * (sa[i] + bounce)))
  true

# --- Note 102: Thermal Friction, Softening & Archard Wear ---
type
  ThermalFrictionKind* = enum tfmNone, tfmSigmoidFade, tfmArrhenius, tfmJohnsonCook
  ThermalFrictionModel*[T: SomeFloat] = object
    kind*: ThermalFrictionKind
    muHigh*, tTrans*, dT*, eaOverR*, tRef*, tMelt*, jcM*, muMax*: T

  ThermalSofteningKind* = enum tsmNone, tsmGlassLogSigmoid, tsmGlassLinSigmoid, tsmJohnsonCook, tsmLinearClamped
  ThermalSofteningModel*[T: SomeFloat] = object
    kind*: ThermalSofteningKind
    phiMin*, phiMax*, tGlass*, dT*, tRef*, tMelt*, jcM*, alphaE*: T

func safeSigmoid[T: SomeFloat](x: T): T {.inline.} =
  let xc = clamp(x, T(-40), T(40))
  if xc >= T(0):
    let e = exp(-xc)
    e / (T(1) + e)
  else:
    let e = exp(xc)
    T(1) / (T(1) + e)

func evalInterfaceTemp*[T: SomeFloat](tA, tB, eA, eB, kA, kB: T): T {.inline.} =
  let eSum = eA + eB
  if eSum > T(0): return (eA * tA + eB * tB) / eSum
  let kSum = kA + kB
  if kSum > T(0): return (kA * tA + kB * tB) / kSum
  T(0.5) * (tA + tB)

func evalThermalFriction*[T: SomeFloat](m: ThermalFrictionModel[T]; mu0, temp: T): T =
  if m.kind == tfmNone: return max(T(0), mu0)
  let cap = if m.muMax > T(0): m.muMax else: T(10)
  case m.kind
  of tfmNone: max(T(0), mu0)
  of tfmSigmoidFade:
    let dT = max(m.dT, T(1e-6))
    clamp(m.muHigh + (mu0 - m.muHigh) * safeSigmoid((temp - m.tTrans) / dT), T(0), cap)
  of tfmArrhenius:
    let tSafe = max(temp, T(1))
    let tRef = max(m.tRef, T(1))
    let ex = clamp(m.eaOverR * (T(1) / tSafe - T(1) / tRef), T(-40), T(40))
    clamp(m.muHigh + (mu0 - m.muHigh) * exp(ex), T(0), cap)
  of tfmJohnsonCook:
    let span = max(m.tMelt - m.tRef, T(1e-6))
    let ts = clamp((temp - m.tRef) / span, T(0), T(1))
    let pw = if m.jcM > T(0): pow(ts, m.jcM) else: ts
    clamp(m.muHigh + (mu0 - m.muHigh) * (T(1) - pw), T(0), cap)

func combineThermalFriction*[T: SomeFloat](
  mA: ThermalFrictionModel[T]; mu0A, tA, eA, kA: T;
  mB: ThermalFrictionModel[T]; mu0B, tB, eB, kB: T;
): T {.inline.} =
  if mA.kind == tfmNone and mB.kind == tfmNone:
    return sqrt(max(T(0), mu0A * mu0B))
  let tInt = evalInterfaceTemp(tA, tB, eA, eB, kA, kB)
  let muA = evalThermalFriction(mA, mu0A, tInt)
  let muB = evalThermalFriction(mB, mu0B, tInt)
  sqrt(max(T(0), muA * muB))

func evalStiffnessScale*[T: SomeFloat](m: ThermalSofteningModel[T]; temp: T): T =
  if m.kind == tsmNone: return T(1)
  let lo = max(m.phiMin, T(1e-6))
  let hi = max(m.phiMax, lo)
  case m.kind
  of tsmNone: T(1)
  of tsmGlassLogSigmoid:
    let dT = max(m.dT, T(1e-6))
    let s = safeSigmoid((temp - m.tGlass) / dT)
    exp(ln(lo) + (ln(hi) - ln(lo)) * s)
  of tsmGlassLinSigmoid:
    let dT = max(m.dT, T(1e-6))
    let s = safeSigmoid((temp - m.tGlass) / dT)
    lo + (hi - lo) * s
  of tsmJohnsonCook:
    let span = max(m.tMelt - m.tRef, T(1e-6))
    let ts = clamp((temp - m.tRef) / span, T(0), T(1))
    let pw = if m.jcM > T(0): pow(ts, m.jcM) else: ts
    lo + (hi - lo) * (T(1) - pw)
  of tsmLinearClamped:
    clamp(T(1) - m.alphaE * (temp - m.tRef), lo, hi)

func evalStiffnessDeriv*[T: SomeFloat](m: ThermalSofteningModel[T]; temp: T): T =
  if m.kind == tsmNone: return T(0)
  let lo = max(m.phiMin, T(1e-6))
  let hi = max(m.phiMax, lo)
  case m.kind
  of tsmNone: T(0)
  of tsmGlassLogSigmoid:
    let dT = max(m.dT, T(1e-6))
    let s = safeSigmoid((temp - m.tGlass) / dT)
    let phi = exp(ln(lo) + (ln(hi) - ln(lo)) * s)
    -phi * (ln(hi) - ln(lo)) * s * (T(1) - s) / dT
  of tsmGlassLinSigmoid:
    let dT = max(m.dT, T(1e-6))
    let s = safeSigmoid((temp - m.tGlass) / dT)
    -(hi - lo) * s * (T(1) - s) / dT
  of tsmJohnsonCook:
    let span = max(m.tMelt - m.tRef, T(1e-6))
    let ts = (temp - m.tRef) / span
    if ts <= T(0) or ts >= T(1): T(0)
    else:
      let mm = if m.jcM > T(0): m.jcM else: T(1)
      -(hi - lo) * mm * pow(ts, mm - T(1)) / span
  of tsmLinearClamped:
    let raw = T(1) - m.alphaE * (temp - m.tRef)
    if raw <= lo or raw >= hi: T(0) else: -m.alphaE

func evalArchardWearVolume*[T: SomeFloat](wearCoeff, normalForceSlip, hardness0, phiT: T): T {.inline.} =
  if wearCoeff <= T(0) or normalForceSlip <= T(0) or hardness0 <= T(0): return T(0)
  wearCoeff * normalForceSlip / max(hardness0 * max(phiT, T(1e-6)), T(1e-30))

# =============================================================================
# 2. Soft-Body Reference Strain Energy & Scale-Normalized f32-Safe SNH Step
# =============================================================================

func evalSoftBodyRefStrainEnergy*[T: SomeFloat](sb: SoftBody[T]): T =
  ## Reference Stable Neo-Hookean elastic energy W_0(F) at phi = 1, with W_0(I) = 0.
  let mu0 = sb.snhMu
  let lam0 = sb.snhLambda
  let gamma = sb.snhGamma
  if mu0 <= T(0) or lam0 <= T(0): return T(0)
  let restShift = mu0 * (T(3) + mu0 / lam0)
  var total = T(0)
  for i in 0 ..< sb.tets.len:
    let tet = sb.tets[i]
    let x0 = sb.localPos[tet.v[0]]
    let ds = mat3FromColumns(sb.localPos[tet.v[1]] - x0, sb.localPos[tet.v[2]] - x0, sb.localPos[tet.v[3]] - x0)
    let f = ds * tet.dmInv
    let fSq = lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2))
    let dH = determinant(f) - gamma
    let eTet = T(0.5) * tet.restVol * (mu0 * fSq + lam0 * dH * dH - restShift)
    if eTet > T(0): total += eTet
  total

proc solveSnhCoupledSafe*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  tet: TetRest[T];
  gamma, dtSub: T;
  invStiffScale: T = T(1);
): bool =
  ## Exact live solveStableNeoHookeanCoupled + invStiffScale + thresholded f32-safe determinant.
  let h2 = dtSub * dtSub
  let x0 = pos[tet.v[0]]
  let ds = mat3FromColumns(pos[tet.v[1]] - x0, pos[tet.v[2]] - x0, pos[tet.v[3]] - x0)
  let f = ds * tet.dmInv
  let rs = sqrt(lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2)))
  let qT = transpose(tet.dmInv)
  var gd0, gd1, gd2, gd3: Vec3[T]
  var cD = T(0)
  if rs > T(1e-12):
    let invR = T(1) / rs
    let mD = f * qT
    gd1 = mD.col(0) * invR; gd2 = mD.col(1) * invR; gd3 = mD.col(2) * invR
    gd0 = -(gd1 + gd2 + gd3)
    cD = rs
  let cH = determinant(f) - gamma
  let cof = mat3FromColumns(cross(f.col(1), f.col(2)), cross(f.col(2), f.col(0)), cross(f.col(0), f.col(1)))
  let mH = cof * qT
  let gh1 = mH.col(0); let gh2 = mH.col(1); let gh3 = mH.col(2)
  let gh0 = -(gh1 + gh2 + gh3)
  let w0 = invMass[tet.v[0]]; let w1 = invMass[tet.v[1]]
  let w2 = invMass[tet.v[2]]; let w3 = invMass[tet.v[3]]
  let a11 = w0 * lengthSq(gd0) + w1 * lengthSq(gd1) + w2 * lengthSq(gd2) + w3 * lengthSq(gd3) + (tet.alphaD * invStiffScale) / h2
  let a22 = w0 * lengthSq(gh0) + w1 * lengthSq(gh1) + w2 * lengthSq(gh2) + w3 * lengthSq(gh3) + (tet.alphaH * invStiffScale) / h2
  let a12 = w0 * dot(gd0, gh0) + w1 * dot(gd1, gh1) + w2 * dot(gd2, gh2) + w3 * dot(gd3, gh3)

  const ScaleThresh = when T is float32: T(1e15) else: T(1e140)
  let maxDiag = max(a11, a22)
  var dlD, dlH: T
  if maxDiag > ScaleThresh:
    let invS = T(1) / maxDiag
    let a11n = a11 * invS; let a22n = a22 * invS; let a12n = a12 * invS
    let detN = a11n * a22n - a12n * a12n
    if detN <= T(1e-30) or not isFinite(detN): return false
    let invDetN = invS / detN
    dlD = (-a22n * cD + a12n * cH) * invDetN
    dlH = (a12n * cD - a11n * cH) * invDetN
  else:
    let det = a11 * a22 - a12 * a12
    if det <= T(1e-30) or not isFinite(det): return false
    let invDet = T(1) / det
    dlD = (-a22 * cD + a12 * cH) * invDet
    dlH = (a12 * cD - a11 * cH) * invDet
  if not (isFinite(dlD) and isFinite(dlH)): return false
  pos[tet.v[0]] = pos[tet.v[0]] + (gd0 * dlD + gh0 * dlH) * w0
  pos[tet.v[1]] = pos[tet.v[1]] + (gd1 * dlD + gh1 * dlH) * w1
  pos[tet.v[2]] = pos[tet.v[2]] + (gd2 * dlD + gh2 * dlH) * w2
  pos[tet.v[3]] = pos[tet.v[3]] + (gd3 * dlD + gh3 * dlH) * w3
  true

# =============================================================================
# 3. Unified Monolithic SPD Thermal PCG (Conduction + Gray Radiation + Soft Enthalpy + Friction)
# =============================================================================

proc solveUnifiedMonolithicThermal*[T: SomeFloat](
  tState: var seq[T];
  cap: openArray[T]; # <= 0 = isothermal Dirichlet
  wRad: openArray[T]; # n x n symmetric Gebhart matrix
  wAmb: openArray[T];
  tAmb: T;
  gCond: openArray[T]; # n x n symmetric contact conductance
  qExtJ: openArray[T]; # dt*Q_s + Q_fric per node
  softModels: openArray[ThermalSofteningModel[T]];
  softW0: openArray[T];
  dt: T;
  maxPicard = 48;
): tuple[picIters: int, maxRelRes: T] =
  let n = tState.len
  let sigma = T(StefanBoltzmannSigma)
  var t0 = tState
  var tStar = tState
  var phi0 = newSeq[T](n)
  for i in 0 ..< n: phi0[i] = evalStiffnessScale(softModels[i], t0[i])
  var diag = newSeq[T](n)
  var rhs = newSeq[T](n)
  var deltaT = newSeq[T](n)
  var r = newSeq[T](n)
  var z = newSeq[T](n)
  var p = newSeq[T](n)
  var ap = newSeq[T](n)
  var gRad = newSeq[T](n * n)
  let tol = when T is float32: T(1e-5) else: T(1e-12)
  var lastRel = T(0)
  var picUsed = 0

  for pic in 0 ..< maxPicard:
    picUsed = pic + 1
    for i in 0 ..< n:
      if cap[i] <= T(0):
        diag[i] = T(1); rhs[i] = T(0)
        continue
      let phiI = evalStiffnessScale(softModels[i], tStar[i])
      let dPhiI = evalStiffnessDeriv(softModels[i], tStar[i])
      let cEff = max(cap[i] + dPhiI * softW0[i], T(0.5) * cap[i])
      diag[i] = cEff
      rhs[i] = -cap[i] * (tStar[i] - t0[i]) - (phiI - phi0[i]) * softW0[i] + qExtJ[i]
      if wAmb[i] > T(0):
        let ti = tStar[i]
        rhs[i] -= dt * sigma * wAmb[i] * diffT4Factored(ti, tAmb)
        diag[i] += dt * T(4) * sigma * wAmb[i] * ti * ti * ti

    for i in 0 ..< n:
      for j in (i + 1) ..< n:
        let gc = gCond[i * n + j]
        if gc > T(0):
          let dtG = dt * gc
          let flux = dtG * (tStar[i] - tStar[j])
          if cap[i] > T(0): diag[i] += dtG; rhs[i] -= flux
          if cap[j] > T(0): diag[j] += dtG; rhs[j] += flux
        let wij = wRad[i * n + j]
        if wij > T(0):
          let flux = dt * sigma * wij * diffT4Factored(tStar[i], tStar[j])
          if cap[i] > T(0) and cap[j] > T(0):
            let tMax = max(tStar[i], tStar[j])
            let dtGr = dt * T(4) * sigma * wij * tMax * tMax * tMax
            gRad[i * n + j] = dtGr; gRad[j * n + i] = dtGr
            diag[i] += dtGr; diag[j] += dtGr
            rhs[i] -= flux; rhs[j] += flux
          elif cap[i] > T(0):
            let ti = tStar[i]
            diag[i] += dt * T(4) * sigma * wij * ti * ti * ti
            rhs[i] -= flux
            gRad[i * n + j] = T(0); gRad[j * n + i] = T(0)
          elif cap[j] > T(0):
            let tj = tStar[j]
            diag[j] += dt * T(4) * sigma * wij * tj * tj * tj
            rhs[j] += flux
            gRad[i * n + j] = T(0); gRad[j * n + i] = T(0)
        else:
          gRad[i * n + j] = T(0); gRad[j * n + i] = T(0)

    # D_ii-normalized per-node residual check (Trap 4 cure)
    lastRel = T(0)
    for i in 0 ..< n:
      if cap[i] > T(0):
        let rel = abs(rhs[i]) / max(diag[i] * max(max(tStar[i], t0[i]), T(1)), T(1e-30))
        if rel > lastRel: lastRel = rel
    if lastRel <= tol:
      break

    # Jacobi-PCG on SPD M-matrix
    var rz = T(0)
    for i in 0 ..< n:
      deltaT[i] = T(0)
      r[i] = rhs[i]
      z[i] = if cap[i] > T(0): r[i] / max(diag[i], T(1e-30)) else: T(0)
      p[i] = z[i]
      rz += r[i] * z[i]
    for _ in 0 ..< 64:
      if rz <= T(1e-30): break
      var pap = T(0)
      for i in 0 ..< n:
        if cap[i] <= T(0): ap[i] = T(0); continue
        var s = diag[i] * p[i]
        for j in 0 ..< n:
          if j != i and cap[j] > T(0):
            s -= (dt * gCond[i * n + j] + gRad[i * n + j]) * p[j]
        ap[i] = s
        pap += p[i] * s
      if pap <= T(1e-30): break
      let alpha = rz / pap
      var rzNew = T(0)
      for i in 0 ..< n:
        deltaT[i] += alpha * p[i]
        r[i] -= alpha * ap[i]
        z[i] = if cap[i] > T(0): r[i] / max(diag[i], T(1e-30)) else: T(0)
        rzNew += r[i] * z[i]
      let beta = rzNew / rz
      for i in 0 ..< n: p[i] = z[i] + beta * p[i]
      rz = rzNew

    # Global conservative positivity damping (keeps T > 0 strictly without breaking conservation)
    var damp = T(1)
    for i in 0 ..< n:
      if cap[i] > T(0) and deltaT[i] < T(0):
        let maxDrop = T(0.5) * tStar[i]
        if -deltaT[i] > maxDrop:
          damp = min(damp, maxDrop / (-deltaT[i]))
    for i in 0 ..< n:
      if cap[i] > T(0): tStar[i] += damp * deltaT[i]

  tState = tStar
  (picUsed, lastRel)

# =============================================================================
# 4. Run Unified Pre-Flight Verification Suite
# =============================================================================

var h = initStateHasher()

# --- TEST A: Combined 3-Solid + Mirror Cavity (Radiation + Conduction + Soft Enthalpy + Brake-Fade Friction + Wear) ---
let boxMesh = boxTetMesh[Real](1, 1, 1, vec3(Real(0.2), Real(0.2), Real(0.2)))
var sb = initTetSoftBody[Real](boxMesh, Real(1000), Real(5e6), Real(0.35))
# Stretch soft body 30% along +X to store substantial reference elastic energy W0
for i in 0 ..< sb.localPos.len:
  sb.localPos[i].x = sb.localPos[i].x * Real(1.30)
let w0Soft = evalSoftBodyRefStrainEnergy(sb)
doAssert w0Soft > Real(10), "Expected positive strain energy on 30%-stretched live SoftBody"

# 4-surface closed cavity: 0=Hot Rigid (800K), 1=Strained Soft (310K), 2=Sliding Rigid (300K), 3=Perfect Mirror (eps=0)
let areas = @[Real(1.0), Real(1.0), Real(1.0), Real(1.0)]
let eps = @[Real(0.85), Real(0.70), Real(0.50), Real(0.0)]
let rawF = @[
  Real(0.0), Real(0.35), Real(0.35), Real(0.30),
  Real(0.35), Real(0.0), Real(0.35), Real(0.30),
  Real(0.35), Real(0.35), Real(0.0), Real(0.30),
  Real(0.30), Real(0.30), Real(0.40), Real(0.0),
]
var symS: seq[Real]
let skRes = projectSymmetricViewFactors(areas, rawF, 4, true, symS)
var wRad, wAmb: seq[Real]
doAssert buildGrayBodyExchangeMatrix(areas, eps, symS, 4, wRad, wAmb)
# Mirror row/col 3 must be identically 0 while boosting W_01, W_02, W_12
var mirrorMax = Real(0)
for j in 0 ..< 4: mirrorMax = max(mirrorMax, abs(wRad[3 * 4 + j]))
doAssert mirrorMax == Real(0)

# Extract 3-solid active submatrix (0, 1, 2)
var w3 = newSeq[Real](9)
for i in 0 ..< 3:
  for j in 0 ..< 3: w3[i * 3 + j] = wRad[i * 4 + j]
let wAmb3 = @[Real(0), Real(0), Real(0)]
var gCond3 = newSeq[Real](9)
gCond3[1 * 3 + 2] = Real(8.0); gCond3[2 * 3 + 1] = Real(8.0) # Contact conduction between Soft 1 & Rigid 2

let softMod = ThermalSofteningModel[Real](
  kind: tsmGlassLogSigmoid, phiMin: Real(0.01), phiMax: Real(1.0), tGlass: Real(350), dT: Real(12)
)
let noSoft = ThermalSofteningModel[Real](kind: tsmNone)
let softMods = @[noSoft, softMod, noSoft]
let softW0s = @[Real(0), w0Soft, Real(0)]

let brakeFade = ThermalFrictionModel[Real](
  kind: tfmSigmoidFade, muHigh: Real(0.12), tTrans: Real(420), dT: Real(30), muMax: Real(2.0)
)
let noFric = ThermalFrictionModel[Real](kind: tfmNone)

let caps = @[Real(50.0), Real(40.0), Real(60.0)]
var temps = @[Real(800.0), Real(310.0), Real(300.0)]
var vSlide = Real(25.0)
let mSlide = Real(10.0)
let fNorm = Real(500.0)
let dt = Real(1.0 / 60.0)
var wearVol = Real(0)

let eInit = caps[0] * temps[0] + caps[1] * temps[1] + caps[2] * temps[2] +
            evalStiffnessScale(softMod, temps[1]) * w0Soft + Real(0.5) * mSlide * vSlide * vSlide
var maxPicIters = 0
var maxRelRes = Real(0)

for step in 0 ..< 120:
  # Friction mu(T_int) between Soft 1 and Rigid 2 + Exact Midpoint Telescoping
  let muEff = combineThermalFriction(noFric, Real(0.45), temps[1], Real(1200), Real(0.5),
                                     brakeFade, Real(0.45), temps[2], Real(14000), Real(45.0))
  var qFric = Real(0)
  if vSlide > Real(0):
    let dv = min(vSlide, (muEff * fNorm / mSlide) * dt)
    let vNew = vSlide - dv
    qFric = Real(0.5) * mSlide * (vSlide * vSlide - vNew * vNew)
    vSlide = vNew
    # Passive Archard wear via Q_fric / mu_eff = F_n * ds
    let phiSoft = evalStiffnessScale(softMod, temps[1])
    wearVol += evalArchardWearVolume(Real(1e-4), qFric / max(muEff, Real(1e-12)), Real(1e8), phiSoft)
  let beta = Real(1200) / (Real(1200) + Real(14000))
  let qExt = @[Real(0), beta * qFric, (Real(1) - beta) * qFric]
  let res = solveUnifiedMonolithicThermal(temps, caps, w3, wAmb3, Real(300), gCond3, qExt, softMods, softW0s, dt)
  if res.picIters > maxPicIters: maxPicIters = res.picIters
  if res.maxRelRes > maxRelRes: maxRelRes = res.maxRelRes

let eFinal = caps[0] * temps[0] + caps[1] * temps[1] + caps[2] * temps[2] +
             evalStiffnessScale(softMod, temps[1]) * w0Soft + Real(0.5) * mSlide * vSlide * vSlide
let relFirstLaw = abs(eFinal - eInit) / eInit

# --- TEST B: 3-Plate Dirichlet Radiation Shield (1000 K / 400 K, dt = 1e6 s) ---
let aShield = @[Real(1.0), Real(1.0), Real(2.0)] # walls 0,1 + 2-sided shield 2
let eShield = @[Real(0.8), Real(0.5), Real(0.2)]
let fShield = @[
  Real(0.0), Real(0.0), Real(1.0),
  Real(0.0), Real(0.0), Real(1.0),
  Real(0.5), Real(0.5), Real(0.0),
]
var sSh, wSh, waSh: seq[Real]
discard projectSymmetricViewFactors(aShield, fShield, 3, true, sSh)
doAssert buildGrayBodyExchangeMatrix(aShield, eShield, sSh, 3, wSh, waSh)
var tSh = @[Real(1000.0), Real(400.0), Real(600.0)]
let capSh = @[Real(0.0), Real(0.0), Real(10.0)] # 0,1 Dirichlet
let zeroG = newSeq[Real](9)
let zeroQ = @[Real(0), Real(0), Real(0)]
let noSoft3 = @[noSoft, noSoft, noSoft]
let zeroW03 = @[Real(0), Real(0), Real(0)]
let shRes = solveUnifiedMonolithicThermal(tSh, capSh, wSh, waSh, Real(300), zeroG, zeroQ, noSoft3, zeroW03, Real(1e6))
# Exact analytical steady-state T3^4 = (W02*T0^4 + W12*T1^4)/(W02 + W12)
let t3Exact = pow((float64(wSh[0 * 3 + 2]) * pow(1000.0, 4.0) + float64(wSh[1 * 3 + 2]) * pow(400.0, 4.0)) /
                  (float64(wSh[0 * 3 + 2]) + float64(wSh[1 * 3 + 2])), 0.25)
let shRelErr = abs(float64(tSh[2]) - t3Exact) / t3Exact

# --- TEST C: Live SoftBody f32 Micro-Tet Overflow Cure + 1000x Softening + Bitwise Identity ---
let microMesh = boxTetMesh[Real](1, 1, 1, vec3(Real(5e-4), Real(5e-4), Real(5e-4)))
var sbMicro = initTetSoftBody[Real](microMesh, Real(1000), Real(100), Real(0.35))
sbMicro.localPos[0].x += Real(5e-5)
let microOk = solveSnhCoupledSafe(sbMicro.localPos, sbMicro.invMass, sbMicro.tets[0], sbMicro.snhGamma, Real(1e-4), Real(1000))
doAssert microOk, "Scale-normalized SNH determinant must succeed under 1000x softening on micro-tet"

# Bitwise identity check at normal stiffness (invStiffScale = 1) vs live constraints.solveStableNeoHookeanCoupled
var sbA = initTetSoftBody[Real](boxMesh, Real(1000), Real(5e6), Real(0.35))
var sbB = initTetSoftBody[Real](boxMesh, Real(1000), Real(5e6), Real(0.35))
sbA.localPos[0].x += Real(0.03); sbB.localPos[0].x += Real(0.03)
solveStableNeoHookeanCoupled(sbA.localPos, sbA.invMass, sbA.tets[0], sbA.snhGamma, Real(1.0 / 240.0))
discard solveSnhCoupledSafe(sbB.localPos, sbB.invMass, sbB.tets[0], sbB.snhGamma, Real(1.0 / 240.0), Real(1))
var exactBitwise = true
for i in 0 ..< sbA.localPos.len:
  if sbA.localPos[i] != sbB.localPos[i]: exactBitwise = false
doAssert exactBitwise, "Thresholded safe SNH must be 100% bitwise identical at normal stiffness"

# Coaxial disks Howell C-41 reciprocity check
let f12 = viewFactorCoaxialDisks(Real(0.5), Real(0.8), Real(0.6))
let f21 = viewFactorCoaxialDisks(Real(0.8), Real(0.5), Real(0.6))
let c41RecipErr = abs(float64(PI) * 0.25 * float64(f12) - float64(PI) * 0.64 * float64(f21))

# Hash everything for bitwise determinism verification
for t in temps: h.update(t)
h.update(vSlide); h.update(wearVol); h.update(tSh[2]); h.update(f12)
for p in sbMicro.localPos: h.update(p)

echo &"[{RealName}] COUP-1: T=({temps[0]:.3f}, {temps[1]:.3f}, {temps[2]:.3f}) K, phi1={evalStiffnessScale(softMod, temps[1]):.6f}, vEnd={vSlide:.4f} m/s, wear={wearVol:.4e} m^3"
echo &"[{RealName}] COUP-1: maxPic={maxPicIters}, maxRelRes={maxRelRes:.3e}, relFirstLaw={relFirstLaw:.3e}, SK_clos={skRes.maxClosureErr:.3e}"
echo &"[{RealName}] RAD-SHIELD: T3={tSh[2]:.6f} K (exact={t3Exact:.6f} K), relErr={shRelErr:.3e}, iters={shRes.picIters}, C41_recip={c41RecipErr:.3e}"
echo &"[{RealName}] TS-2: microOk={microOk}, normalBitwiseIdentical={exactBitwise}, W0={w0Soft:.4f} J"
echo &"[{RealName}] DET-HASH: 0x{h.finish():016x}"
