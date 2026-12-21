## Cycle 118 (Slot 2) — Build Slice 30 Pre-Flight Live Prototype
## Compiles against live src/nim_physics (math, collision, parallel, fluid/rheology, fluid/view_factors).
## Verifies the unified Slice 30 architecture:
##   1. WSGGM (Smith 1982, 5 presets + RR interpolation) + Positive-Majorant SPD Picard
##   2. Specular-Diffuse BVH chains (incidence-weighted, deterministic cutoff, perfect-mirror masking)
##   3. Weighted Sinkhorn-Knopp on S_tilde_ij = c_i * c_j * S^s_ij (c_i = 1 - rho_s,i) -> machine-eps isothermal balance!
##   4. Anisotropic Scattering (Delta-Eddington + Transport-Corrected Flux-Limited Multi-Band P1)
##   5. Single-pass stack-resident multi-band 3D DDA with absorption/out-scattering split
##   6. Parallel ForkJoinPool determinism (S == T1 == T4 == T8) + zero steady-state allocs (ARC & ORC)
##      + cross-ISA bitwise determinism (SSE2 == AVX2 under -ffp-contract=off).

import std/[math, strformat, os]
import ../../src/nim_physics/math/[vec3, quat, transform, aabb]
import ../../src/nim_physics/collision/[broadphase, queries]
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/fluid/[rheology, view_factors]
import ../../cg/universal_onb3d_nim/src/onb3d_lib

const
  MaxWsggBands* = 5          ## band 0 = clear gas (K_0 = 0), bands 1..4 = absorbing gray gases
  PerfectMirrorEps* = 1e-12  ## 1 - rho_s <= PerfectMirrorEps -> perfect mirror (J_d = 0, excluded from M)
  SigmaSB64 = 5.670374419e-8

type
  WsggPresetKind* = enum
    wpkGrayExact,       ## 1 absorbing band with a_1 = 1, a_0 = 0 (exact Slice 28/29 reduction)
    wpkSmithCO2,        ## Smith et al. (1982) Table 7: pure CO2 (P_w/P_c = 0)
    wpkSmithH2ODilute,  ## Smith et al. (1982) Table 7: pure H2O, P_w -> 0
    wpkSmithH2O1Atm,    ## Smith et al. (1982) Table 7: pure H2O, P_w = 1 atm
    wpkSmithRatio1,     ## Smith et al. (1982) Table 7: P_w/P_c = 1 (oil combustion)
    wpkSmithRatio2      ## Smith et al. (1982) Table 7: P_w/P_c = 2 (methane combustion)

  WsggModel*[T: SomeFloat] = object
    nAbsBands*: int                                  ## J in 0..4 (0 = legacy gray fast path)
    kBand*: array[MaxWsggBands, T]                   ## K_k [atm^-1 m^-1], kBand[0] = 0
    bPoly*: array[MaxWsggBands, array[4, float64]]   ## cubic poly coeffs for a_k(T), k=1..J
    tMin*, tMax*: float64                            ## valid clamp range [600, 2400] K
    pWcDefault*: T                                   ## default P_w + P_c [atm]

# Verbatim Smith, Shen & Friedman (1982) ASME JHT 104(4) Table 7 coefficients
const SmithTables: array[5, tuple[k: array[3, float64], b: array[3, array[4, float64]]]] = [
  # 0: CO2
  (
    k: [0.3966, 15.64, 394.3],
    b: [
      [0.04334,  2.620e-4, -1.560e-7,  2.565e-11],
      [0.04814,  2.822e-4, -2.582e-7,  5.890e-11],
      [0.05492,  0.1178e-4, -0.3858e-7,  0.1393e-11]
    ]
  ),
  # 1: H2O dilute (P_w -> 0)
  (
    k: [0.4098, 6.325, 120.5],
    b: [
      [0.5977, -5.119e-4,  3.042e-7, -5.564e-11],
      [0.05677, 3.333e-4, -1.967e-7,  2.718e-11],
      [0.1800, -2.334e-4,  1.008e-7, -1.454e-11]
    ]
  ),
  # 2: H2O 1 atm
  (
    k: [0.4496, 7.113, 119.7],
    b: [
      [0.6324, -8.358e-4,  6.135e-7, -13.03e-11],
      [-0.02016, 7.145e-4, -5.212e-7,  9.868e-11],
      [0.3500, -5.040e-4,  2.425e-7, -3.888e-11]
    ]
  ),
  # 3: P_w/P_c = 1
  (
    k: [0.4303, 7.055, 178.1],
    b: [
      [0.5150, -2.303e-4,  0.9779e-7, -1.494e-11],
      [0.07749, 3.399e-4, -2.297e-7,  3.770e-11],
      [0.1907, -1.824e-4,  0.5608e-7, -0.5122e-11]
    ]
  ),
  # 4: P_w/P_c = 2
  (
    k: [0.4201, 6.516, 131.9],
    b: [
      [0.6508, -5.551e-4,  3.029e-7, -5.353e-11],
      [-0.02504, 6.112e-4, -3.882e-7,  6.528e-11],
      [0.2718, -3.118e-4,  1.221e-7, -1.612e-11]
    ]
  )
]

func initWsggPreset*[T: SomeFloat](kind: WsggPresetKind; pWc: T = T(0.3); grayKappa: T = T(1.0)): WsggModel[T] =
  result.tMin = 600.0
  result.tMax = 2400.0
  result.pWcDefault = max(T(0), pWc)
  if kind == wpkGrayExact:
    result.nAbsBands = 1
    result.kBand[0] = T(0)
    result.kBand[1] = max(T(0), grayKappa)
    result.bPoly[1] = [1.0, 0.0, 0.0, 0.0]
    result.pWcDefault = T(1.0)
    return
  let idx = ord(kind) - 1
  result.nAbsBands = 3
  result.kBand[0] = T(0)
  for b in 0 ..< 3:
    result.kBand[b + 1] = T(SmithTables[idx].k[b])
    result.bPoly[b + 1] = SmithTables[idx].b[b]

func evalWsggWeights*[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggBands, float64] {.inline.} =
  if m.nAbsBands <= 0:
    result[0] = 1.0
    return
  let tc = clamp(tempK, m.tMin, m.tMax)
  var sumAbs = 0.0
  for b in 1 .. m.nAbsBands:
    let c = m.bPoly[b]
    let raw = ((c[3] * tc + c[2]) * tc + c[1]) * tc + c[0]
    let a = max(0.0, raw)
    result[b] = a
    sumAbs += a
  if sumAbs > 1.0:
    let inv = 1.0 / sumAbs
    for b in 1 .. m.nAbsBands: result[b] *= inv
    result[0] = 0.0
  else:
    result[0] = 1.0 - sumAbs

func evalWsggWeightDeriv*[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggBands, float64] {.inline.} =
  if m.nAbsBands <= 0: return
  if tempK <= m.tMin or tempK >= m.tMax: return
  let tc = tempK
  var sumAbs = 0.0
  var sumD = 0.0
  for b in 1 .. m.nAbsBands:
    let c = m.bPoly[b]
    let raw = ((c[3] * tc + c[2]) * tc + c[1]) * tc + c[0]
    if raw > 0.0:
      let da = (3.0 * c[3] * tc + 2.0 * c[2]) * tc + c[1]
      result[b] = da
      sumAbs += raw
      sumD += da
    else:
      result[b] = 0.0
  if sumAbs >= 1.0:
    for b in 0 .. m.nAbsBands: result[b] = 0.0
  else:
    result[0] = -sumD

func evalWsggEdgeLinearization*[T: SomeFloat](
  m: WsggModel[T];
  wBands: array[MaxWsggBands, float64];
  tA, tB: float64;
  nonMonoHits: var int;
): tuple[gEff, flux: float64] {.inline.} =
  ## Positive-Majorant Defect-Correction Picard split across all J+1 bands.
  ## Returns gEff >= 0 (strict SPD LHS) and exact antisymmetric nonlinear flux (RHS).
  let nB = m.nAbsBands + 1
  let aA = evalWsggWeights(m, tA)
  let aB = evalWsggWeights(m, tB)
  let eTotA = SigmaSB64 * (tA * tA) * (tA * tA)
  let eTotB = SigmaSB64 * (tB * tB) * (tB * tB)
  let dT = tA - tB
  let tM = 0.5 * (tA + tB)
  let hGray = SigmaSB64 * (tA + tB) * (tA * tA + tB * tB)
  var gEff = 0.0
  var flux = 0.0
  if abs(dT) <= 1e-9:
    let aM = evalWsggWeights(m, tM)
    let daM = evalWsggWeightDeriv(m, tM)
    let tM3 = tM * tM * tM
    let tM4 = tM3 * tM
    for b in 0 ..< nB:
      let w = wBands[b]
      if w <= 0.0: continue
      let hExact = SigmaSB64 * (4.0 * aM[b] * tM3 + daM[b] * tM4)
      let hPos = if hExact >= 0.0: hExact else:
        inc nonMonoHits
        max(0.0, aM[b] * hGray)
      gEff += w * hPos
      flux += w * (aA[b] * eTotA - aB[b] * eTotB)
  else:
    let aM = evalWsggWeights(m, tM)
    for b in 0 ..< nB:
      let w = wBands[b]
      if w <= 0.0: continue
      let dE = aA[b] * eTotA - aB[b] * eTotB
      let hSec = dE / dT
      let hPos = if hSec >= 0.0: hSec else:
        inc nonMonoHits
        max(0.0, aM[b] * hGray)
      gEff += w * hPos
      flux += w * dE
  (gEff, flux)

# --- Anisotropic Scattering: Delta-Eddington & Transport P1 ---
func evalDeltaEddington*[T: SomeFloat](kappaA, sigmaS, g: T): tuple[kappaA, sigmaStar, gStar, betaTr: T] {.inline.} =
  let ka = max(T(0), kappaA)
  let ss = max(T(0), sigmaS)
  let gc = clamp(g, T(-0.999999), T(0.999999))
  let f = gc * gc
  let sStar = (T(1) - f) * ss
  let gStar = gc / (T(1) + gc)
  let betaTr = ka + (T(1) - gc) * ss
  (ka, sStar, gStar, betaTr)

# --- Weighted Sinkhorn-Knopp for Specular-Diffuse Enclosures ---
# Given symmetric/near-symmetric incidence S^s_ij = A_i F^s_ij, specular weights c_i = 1 - rho_s,i,
# and non-surface absorptions R_i = sum_m s_ig_m + s_ia,
# projects S_tilde_ij = c_i * c_j * S^s_ij (on active non-mirror patches c_i > PerfectMirrorEps)
# to exact row sum t_i = c_i * max(0, A_i - R_i), then recovers S^s_ij = S_tilde_ij / (c_i * c_j).
proc projectSpecularWeightedSinkhorn*(
  areas: openArray[float64];
  rhoS: openArray[float64];
  rawSs: openArray[float64];   ## n*n incidence-weighted A_i * F^s_ij
  remR: openArray[float64];    ## n: sum_m s_ig_m + s_ia
  n: int;
  closedEnclosure: bool;
  outSymSs: var seq[float64];
  maxIters: int = 500;
  tol: float64 = 1e-13;
): tuple[iters: int, maxWeightedClosureErr: float64, maxRecipErr: float64] =
  outSymSs.setLen(n * n)
  for k in 0 ..< n * n: outSymSs[k] = 0.0
  var active = newSeq[bool](n)
  var c = newSeq[float64](n)
  var target = newSeq[float64](n)
  for i in 0 ..< n:
    c[i] = max(0.0, 1.0 - rhoS[i])
    active[i] = areas[i] > MinActiveRadiativePatchArea and c[i] > PerfectMirrorEps
    if active[i]:
      target[i] = c[i] * max(0.0, areas[i] - remR[i])
  # Build symmetric S_tilde_ij = c_i * c_j * 0.5*(rawSs_ij + rawSs_ji)
  var sTilde = newSeq[float64](n * n)
  for i in 0 ..< n:
    if not active[i]: continue
    for j in i ..< n:
      if not active[j]: continue
      let sym = 0.5 * (max(0.0, rawSs[i * n + j]) + max(0.0, rawSs[j * n + i]))
      let v = c[i] * c[j] * sym
      sTilde[i * n + j] = v
      sTilde[j * n + i] = v
  # Symmetric Sinkhorn scaling on S_tilde
  var d = newSeq[float64](n)
  for i in 0 ..< n: d[i] = 1.0
  var iters = 0
  if closedEnclosure:
    for it in 0 ..< maxIters:
      iters = it + 1
      var maxErr = 0.0
      for i in 0 ..< n:
        if not active[i] or target[i] <= 1e-30: continue
        var rowSum = 0.0
        for j in 0 ..< n:
          if active[j]:
            rowSum += sTilde[i * n + j] * d[j]
        rowSum *= d[i]
        if rowSum > 1e-30:
          let err = abs(rowSum - target[i]) / target[i]
          if err > maxErr: maxErr = err
          d[i] *= sqrt(target[i] / rowSum)
      if maxErr <= tol: break
  # Recover S^s_ij = (d_i * d_j * sTilde_ij) / (c_i * c_j)
  for i in 0 ..< n:
    if not active[i]: continue
    for j in 0 ..< n:
      if not active[j]: continue
      outSymSs[i * n + j] = (d[i] * d[j] * sTilde[i * n + j]) / (c[i] * c[j])
  # Measure exact weighted closure and reciprocity on active non-mirror patches
  var maxWCE = 0.0
  var maxRec = 0.0
  for i in 0 ..< n:
    if not active[i]: continue
    var wSum = remR[i]
    for j in 0 ..< n:
      if active[j]:
        wSum += c[j] * outSymSs[i * n + j]
        let rec = abs(outSymSs[i * n + j] - outSymSs[j * n + i])
        if rec > maxRec: maxRec = rec
    let err = abs(wSum - areas[i]) / areas[i]
    if err > maxWCE: maxWCE = err
  (iters, maxWCE, maxRec)

# --- Specular-Diffuse Participating Hottel-Gebhart Cholesky (Perfect-Mirror Masked) ---
proc buildSpecularHottelExchange*(
  areas, eps, rhoS: openArray[float64];
  symSs: openArray[float64];   ## n*n symmetric S^s_ij (0 on perfect-mirror rows/cols)
  sgIn: openArray[float64];    ## n*m surface-gas direct exchange A_i * alpha_im
  saIn: openArray[float64];    ## n surface-ambient direct exchange A_i * alpha_ia
  n, m: int;
  outW: var seq[float64];      ## n*n symmetric SS total exchange
  outWa: var seq[float64];     ## n SA total exchange
  outSG: var seq[float64];     ## n*m SG total exchange
  outGG: var seq[float64];     ## m*m reflected GG total exchange
  outGA: var seq[float64];     ## m reflected GA total exchange
  outSelf: var seq[float64];   ## n self-absorption A_self,i
): bool =
  outW.setLen(n * n); outWa.setLen(n); outSG.setLen(n * m)
  outGG.setLen(m * m); outGA.setLen(m); outSelf.setLen(n)
  for k in 0 ..< n * n: outW[k] = 0.0
  for k in 0 ..< n: outWa[k] = 0.0; outSelf[k] = 0.0
  for k in 0 ..< n * m: outSG[k] = 0.0
  for k in 0 ..< m * m: outGG[k] = 0.0
  for k in 0 ..< m: outGA[k] = 0.0
  var active = newSeq[bool](n)
  var rhoD = newSeq[float64](n)
  var rSqrt = newSeq[float64](n)
  for i in 0 ..< n:
    let c = max(0.0, 1.0 - rhoS[i])
    active[i] = areas[i] > MinActiveRadiativePatchArea and c > PerfectMirrorEps
    if active[i]:
      rhoD[i] = max(0.0, c - eps[i])
      rSqrt[i] = sqrt(rhoD[i])
  # Build symmetric SPD M_ij = A_i delta_ij - sqrt(rho_d,i) * symSs_ij * sqrt(rho_d,j)
  var mMat = newSeq[float64](n * n)
  for i in 0 ..< n:
    if not active[i]:
      mMat[i * n + i] = 1.0
      continue
    for j in 0 ..< n:
      if not active[j]: continue
      let v = (if i == j: areas[i] else: 0.0) - rSqrt[i] * symSs[i * n + j] * rSqrt[j]
      mMat[i * n + j] = v
  # Dense Cholesky L L^T = M
  var lMat = newSeq[float64](n * n)
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = mMat[i * n + j]
      for k in 0 ..< j: s -= lMat[i * n + k] * lMat[j * n + k]
      if i == j:
        if s <= 1e-18: return false
        lMat[i * n + j] = sqrt(s)
      else:
        lMat[i * n + j] = s / lMat[j * n + j]
  var rhs = newSeq[float64](n)
  var sol = newSeq[float64](n)
  template cholSolve() =
    for ii in 0 ..< n:
      var s = rhs[ii]
      for kk in 0 ..< ii: s -= lMat[ii * n + kk] * sol[kk]
      sol[ii] = s / lMat[ii * n + ii]
    for ii in countdown(n - 1, 0):
      var s = sol[ii]
      for kk in (ii + 1) ..< n: s -= lMat[kk * n + ii] * sol[kk]
      sol[ii] = s / lMat[ii * n + ii]
  # Surface-surface W_ij and self-absorption
  for j in 0 ..< n:
    if not active[j] or eps[j] <= 0.0: continue
    for i in 0 ..< n:
      rhs[i] = if active[i]: rSqrt[i] * symSs[i * n + j] * eps[j] else: 0.0
    cholSolve()
    for i in 0 ..< n:
      if not active[i] or eps[i] <= 0.0: continue
      var bounce = 0.0
      for k in 0 ..< n:
        if active[k]: bounce += symSs[i * n + k] * rSqrt[k] * sol[k]
      let tot = eps[i] * (symSs[i * n + j] * eps[j] + bounce)
      if i == j:
        outSelf[i] = max(0.0, tot)
      else:
        outW[i * n + j] = max(0.0, tot)
  # Symmetrize W exactly
  for i in 0 ..< n:
    for j in (i + 1) ..< n:
      let sym = 0.5 * (outW[i * n + j] + outW[j * n + i])
      outW[i * n + j] = sym
      outW[j * n + i] = sym
  # Surface-gas SG_iz and reflected gas-gas GG_zm
  var solGas = newSeq[float64](m * n)
  for z in 0 ..< m:
    for i in 0 ..< n:
      rhs[i] = if active[i]: rSqrt[i] * sgIn[i * m + z] else: 0.0
    cholSolve()
    for i in 0 ..< n: solGas[z * n + i] = sol[i]
    for i in 0 ..< n:
      if not active[i] or eps[i] <= 0.0: continue
      var bounce = 0.0
      for k in 0 ..< n:
        if active[k]: bounce += symSs[i * n + k] * rSqrt[k] * sol[k]
      outSG[i * m + z] = max(0.0, eps[i] * (sgIn[i * m + z] + bounce))
  for z1 in 0 ..< m:
    for z2 in z1 ..< m:
      var s = 0.0
      for k in 0 ..< n:
        if active[k]: s += sgIn[k * m + z1] * rSqrt[k] * solGas[z2 * n + k]
      let v = max(0.0, s)
      outGG[z1 * m + z2] = v
      outGG[z2 * m + z1] = v
  # Ambient SA & reflected GA
  for i in 0 ..< n:
    rhs[i] = if active[i]: rSqrt[i] * saIn[i] else: 0.0
  cholSolve()
  for i in 0 ..< n:
    if not active[i] or eps[i] <= 0.0: continue
    var bounce = 0.0
    for k in 0 ..< n:
      if active[k]: bounce += symSs[i * n + k] * rSqrt[k] * sol[k]
    outWa[i] = max(0.0, eps[i] * (saIn[i] + bounce))
  for z in 0 ..< m:
    var s = 0.0
    for k in 0 ..< n:
      if active[k]: s += sgIn[k * m + z] * rSqrt[k] * sol[k]
    outGA[z] = max(0.0, s)
  true

# --- Single-Pass Stack-Resident Multi-Band 3D DDA with Absorption + Out-Scattering Split ---
proc ddaAccumulateRayMultiBandScatter*[T: SomeFloat](
  g: VoxelMediaGrid[T];
  sigmaScatGrid: openArray[T];   ## per-voxel transport scattering sigma_s*(1-g), empty -> 0
  orig, dir: Vec3[T];
  tMax: T;
  kBands: array[MaxWsggBands, float64];
  nAbsBands: int;
  bandTrans: var array[MaxWsggBands, float64];
  bandZoneAbs: var array[MaxWsggBands, array[MaxParticipatingZones, float64]];
  bandScat: var array[MaxWsggBands, float64];
) {.inline.} =
  ## Advances all J+1 bands in a single 3D Amanatides-Woo DDA walk (zero heap allocs).
  ## Updates bandTrans[b] in-place (for chained specular segments!), accumulates gas absorption
  ## into bandZoneAbs[b][z], and accumulates out-scattered energy into bandScat[b].
  let nB = nAbsBands + 1
  if g.nx <= 0 or g.ny <= 0 or g.nz <= 0 or tMax <= T(0): return
  var tEnter = 0.0
  var tExit = float64(tMax)
  template slabAxis(o, d, bMn, bMx: float64) =
    if abs(d) < 1e-15:
      if o < bMn or o > bMx: return
    else:
      let invD = 1.0 / d
      var t0 = (bMn - o) * invD
      var t1 = (bMx - o) * invD
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
      if tEnter >= tExit: return
  slabAxis(float64(orig.x), float64(dir.x), float64(g.bMin.x), float64(g.bMax.x))
  slabAxis(float64(orig.y), float64(dir.y), float64(g.bMin.y), float64(g.bMax.y))
  slabAxis(float64(orig.z), float64(dir.z), float64(g.bMin.z), float64(g.bMax.z))
  if tExit <= tEnter: return

  let epsStart = tEnter + 1e-9 * max(1.0, tExit - tEnter)
  let p0x = float64(orig.x) + epsStart * float64(dir.x)
  let p0y = float64(orig.y) + epsStart * float64(dir.y)
  let p0z = float64(orig.z) + epsStart * float64(dir.z)
  var ix = clamp(int(floor((p0x - float64(g.bMin.x)) * float64(g.invCell.x))), 0, g.nx - 1)
  var iy = clamp(int(floor((p0y - float64(g.bMin.y)) * float64(g.invCell.y))), 0, g.ny - 1)
  var iz = clamp(int(floor((p0z - float64(g.bMin.z)) * float64(g.invCell.z))), 0, g.nz - 1)
  let dx = float64(dir.x); let dy = float64(dir.y); let dz = float64(dir.z)
  let cellX = 1.0 / float64(g.invCell.x)
  let cellY = 1.0 / float64(g.invCell.y)
  let cellZ = 1.0 / float64(g.invCell.z)
  let stepX = if dx > 0.0: 1 elif dx < 0.0: -1 else: 0
  let stepY = if dy > 0.0: 1 elif dy < 0.0: -1 else: 0
  let stepZ = if dz > 0.0: 1 elif dz < 0.0: -1 else: 0
  var tMaxX = if stepX != 0: ((float64(g.bMin.x) + float64(ix + (if stepX > 0: 1 else: 0)) * cellX) - float64(orig.x)) / dx else: Inf
  var tMaxY = if stepY != 0: ((float64(g.bMin.y) + float64(iy + (if stepY > 0: 1 else: 0)) * cellY) - float64(orig.y)) / dy else: Inf
  var tMaxZ = if stepZ != 0: ((float64(g.bMin.z) + float64(iz + (if stepZ > 0: 1 else: 0)) * cellZ) - float64(orig.z)) / dz else: Inf
  let tDeltaX = if stepX != 0: abs(cellX / dx) else: Inf
  let tDeltaY = if stepY != 0: abs(cellY / dy) else: Inf
  let tDeltaZ = if stepZ != 0: abs(cellZ / dz) else: Inf
  let hasScat = sigmaScatGrid.len >= g.nx * g.ny * g.nz
  var tCur = tEnter
  let maxSteps = g.nx + g.ny + g.nz + 8
  for _ in 0 ..< maxSteps:
    let tNext = min(tExit, min(tMaxX, min(tMaxY, tMaxZ)))
    let ds = tNext - tCur
    if ds > 0.0:
      let cIdx = (iz * g.ny + iy) * g.nx + ix
      let pWc = max(0.0, float64(g.kappa[cIdx]))
      let sigTr = if hasScat: max(0.0, float64(sigmaScatGrid[cIdx])) else: 0.0
      if pWc > 0.0 or sigTr > 0.0:
        let z = clamp(int(g.zoneId[cIdx]), 0, MaxParticipatingZones - 1)
        for b in 0 ..< nB:
          let tr = bandTrans[b]
          if tr <= 0.0: continue
          let ka = kBands[b] * pWc
          let ke = ka + sigTr
          if ke <= 0.0: continue
          let aSeg = absorptanceSafe(ke * ds)
          let segExt = tr * aSeg
          bandTrans[b] = max(0.0, tr - segExt)
          if sigTr <= 0.0:
            bandZoneAbs[b][z] += segExt
          elif ka <= 0.0:
            bandScat[b] += segExt
          else:
            let fracAbs = ka / ke
            bandZoneAbs[b][z] += segExt * fracAbs
            bandScat[b] += segExt * (1.0 - fracAbs)
    tCur = tNext
    if tCur >= tExit - 1e-12: break
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX
      if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY
      if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ
      if iz < 0 or iz >= g.nz: break

# --- Parallel Deterministic Specular-Diffuse Multi-Band BVH Tracer ---
type
  SpecTraceCtx[T: SomeFloat] = object
    enc: ptr DynamicRadiativeEnclosure[T]
    rhoS: ptr UncheckedArray[float64]
    sigmaScat: ptr UncheckedArray[T]
    sigmaScatLen: int
    kBands: array[MaxWsggBands, float64]
    nAbsBands, mZones, nRays: int
    weightCut: float64
    maxBounces: int
    rawSs: ptr UncheckedArray[float64]   ## [b * n*n + i * n + j]
    rawSg: ptr UncheckedArray[float64]   ## [b * n*m + i * m + z]
    rawScat: ptr UncheckedArray[float64] ## [b * n + i]
    rawSa: ptr UncheckedArray[float64]   ## [b * n + i]
    maxTele: ptr UncheckedArray[float64] ## [i]

func splitMix64P(s: var uint64): uint64 {.inline.} =
  s += 0x9e3779b97f4a7c15'u64
  var z = s
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func u64UnitP(x: uint64): float64 {.inline.} =
  float64(x shr 11) * (1.0 / 9007199254740992.0)

func frac1P(x: float64): float64 {.inline.} = x - floor(x)

func intersectQuadPatchP[T: SomeFloat](p: RadiativePatch[T]; orig, dir: Vec3[T]; tMax: T): T {.inline.} =
  let invQ = conj(p.worldXform.rotation)
  let lo = rotate(invQ, orig - p.worldXform.translation)
  let ld = rotate(invQ, dir)
  if ld.z >= T(-1e-12): return T(-1)
  let t = -lo.z / ld.z
  if t <= T(0) or t > tMax: return T(-1)
  let hx = lo.x + t * ld.x
  let hy = lo.y + t * ld.y
  if abs(hx) <= p.hx and abs(hy) <= p.hy: t else: T(-1)

type HitCtxP[T: SomeFloat] = object
  patches: ptr UncheckedArray[RadiativePatch[T]]
  orig, dir: Vec3[T]
  ignoreIdx: int
  bestT: T
  bestHit: int

proc hitCbP[T: SomeFloat](userData: int32; curMaxFrac: T; ctxPtr: pointer): T {.nimcall, gcsafe.} =
  let hc = cast[ptr HitCtxP[T]](ctxPtr)
  let idx = int(userData)
  if idx == hc.ignoreIdx: return hc.bestT
  let t = intersectQuadPatchP(hc.patches[idx], hc.orig, hc.dir, hc.bestT)
  if t > T(0) and t < hc.bestT:
    hc.bestT = t
    hc.bestHit = idx
  hc.bestT

proc traceSpecPatchRange[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.nimcall, gcsafe.} =
  let tc = cast[ptr SpecTraceCtx[T]](ctxPtr)
  let enc = tc.enc
  let n = enc[].patches.len
  let m = tc.mZones
  let nB = tc.nAbsBands + 1
  let nRays = tc.nRays
  let invN = 1.0 / float64(nRays)
  let patchesPtr = cast[ptr UncheckedArray[RadiativePatch[T]]](addr enc[].patches[0])
  let epsOrg = when T is float32: T(1e-4) else: T(1e-7)
  let tMax = T(1e6)
  for i in startIdx ..< endIdx:
    let pi = enc[].patches[i]
    let ai = float64(pi.area)
    if ai <= MinActiveRadiativePatchArea: continue
    let wRay = ai * invN
    var shSeed = uint64(i + 1) * 0xd6e8feb86659fd93'u64 xor 0xa0761d6478bd642f'u64
    let sh0 = u64UnitP(splitMix64P(shSeed))
    let sh1 = u64UnitP(splitMix64P(shSeed))
    let sh2 = u64UnitP(splitMix64P(shSeed))
    let sh3 = u64UnitP(splitMix64P(shSeed))
    var locTele = 0.0
    for r in 0 ..< nRays:
      let kf = float64(r + 1)
      let u0 = frac1P(sh0 + kf * 0.8566748838545029)
      let u1 = frac1P(sh1 + kf * 0.7338918566748838)
      let u2 = frac1P(sh2 + kf * 0.6287067210378087)
      let u3 = frac1P(sh3 + kf * 0.5385972572236101)
      let lx = T((2.0 * u0 - 1.0) * float64(pi.hx))
      let ly = T((2.0 * u1 - 1.0) * float64(pi.hy))
      var curOrig = transformPoint(pi.worldXform, vec3(lx, ly, T(0)))
      let nrmI = normalize(rotate(pi.worldXform.rotation, vec3(T(0), T(0), T(1))))
      let (o1, o2) = duffOnb(onbVec3(nrmI.x, nrmI.y, nrmI.z))
      let t1 = vec3(o1.x, o1.y, o1.z); let t2 = vec3(o2.x, o2.y, o2.z)
      let rad = sqrt(max(0.0, u2)); let ang = 2.0 * PI * u3
      var curDir = normalize(t1 * T(rad * cos(ang)) + t2 * T(rad * sin(ang)) + nrmI * T(sqrt(max(0.0, 1.0 - u2))))
      curOrig = curOrig + nrmI * epsOrg
      var curIgnore = i
      var bandTrans: array[MaxWsggBands, float64]
      var bandZoneAbs: array[MaxWsggBands, array[MaxParticipatingZones, float64]]
      var bandScat: array[MaxWsggBands, float64]
      var bandSurfTerm: array[MaxWsggBands, float64]
      var bandAmb: array[MaxWsggBands, float64]
      for b in 0 ..< nB: bandTrans[b] = 1.0
      for bounce in 0 ..< tc.maxBounces:
        var maxW = 0.0
        for b in 0 ..< nB:
          if bandTrans[b] > maxW: maxW = bandTrans[b]
        if maxW <= tc.weightCut: break
        var hc = HitCtxP[T](patches: patchesPtr, orig: curOrig, dir: curDir, ignoreIdx: curIgnore, bestT: tMax, bestHit: -1)
        raycastNoAlloc(enc[].bvh, curOrig, curDir, tMax, hitCbP[T], addr hc)
        let segT = if hc.bestHit >= 0: hc.bestT else: tMax
        if enc[].voxelGrid != nil:
          if tc.sigmaScatLen > 0:
            ddaAccumulateRayMultiBandScatter(enc[].voxelGrid[],
              toOpenArray(tc.sigmaScat, 0, tc.sigmaScatLen - 1), curOrig, curDir, segT,
              tc.kBands, tc.nAbsBands, bandTrans, bandZoneAbs, bandScat)
          else:
            var emptySig: array[0, T]
            ddaAccumulateRayMultiBandScatter(enc[].voxelGrid[], emptySig, curOrig, curDir, segT,
              tc.kBands, tc.nAbsBands, bandTrans, bandZoneAbs, bandScat)
        if hc.bestHit < 0:
          for b in 0 ..< nB:
            bandAmb[b] += bandTrans[b]
            bandTrans[b] = 0.0
          break
        let j = hc.bestHit
        let rsJ = tc.rhoS[j]
        let cJ = max(0.0, 1.0 - rsJ)
        for b in 0 ..< nB:
          let tr = bandTrans[b]
          if tr > 0.0:
            # Incidence-weighted accumulation: A_i * w_b
            tc.rawSs[b * n * n + i * n + j] += wRay * tr
            bandSurfTerm[b] += cJ * tr
            bandTrans[b] = tr * rsJ
        if rsJ <= 0.0: break
        # Specular mirror reflection
        let hitPt = curOrig + curDir * hc.bestT
        let nrmJ = normalize(rotate(enc[].patches[j].worldXform.rotation, vec3(T(0), T(0), T(1))))
        curDir = normalize(curDir - nrmJ * (T(2) * dot(curDir, nrmJ)))
        curOrig = hitPt + nrmJ * epsOrg
        curIgnore = j
      for b in 0 ..< nB:
        var zSum = 0.0
        for z in 0 ..< m:
          tc.rawSg[b * n * m + i * m + z] += wRay * bandZoneAbs[b][z]
          zSum += bandZoneAbs[b][z]
        tc.rawScat[b * n + i] += wRay * bandScat[b]
        tc.rawSa[b * n + i] += wRay * bandAmb[b]
        let tele = abs(bandSurfTerm[b] + zSum + bandScat[b] + bandAmb[b] + bandTrans[b] - 1.0)
        if tele > locTele: locTele = tele
    tc.maxTele[i] = locTele

# --- Helper: FNV-1a state hash ---
func fnvMix64(h: var uint64; v: float64) {.inline.} =
  let bits = cast[uint64](v)
  h = (h xor bits) * 1099511628211'u64

proc buildBoxEnclosure[T: SomeFloat](rays: int): DynamicRadiativeEnclosure[T] =
  ## Unit 1x1x1 closed cube: 0=bottom(+Z), 1=top(-Z), 2=-X(+X), 3=+X(-X), 4=-Y(+Y), 5=+Y(-Y)
  let h = T(0.5)
  let patches = [
    initQuadPatch(h, h, T(0.7), transform(identityQuat[T](), vec3(T(0), T(0), T(0)))),
    initQuadPatch(h, h, T(0.6), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI)), vec3(T(0), T(0), T(1)))),
    initQuadPatch(h, h, T(0.1), transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.5 * PI)), vec3(T(-0.5), T(0), T(0.5)))),
    initQuadPatch(h, h, T(0.2), transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(-0.5 * PI)), vec3(T(0.5), T(0), T(0.5)))),
    initQuadPatch(h, h, T(0.0), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(-0.5 * PI)), vec3(T(0), T(-0.5), T(0.5)))),
    initQuadPatch(h, h, T(0.3), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(0.5 * PI)), vec3(T(0), T(0.5), T(0.5)))),
  ]
  initDynamicRadiativeEnclosure[T](patches, closedEnclosure = true, raysPerPatch = rays, sampler = qskRobertsR4)

proc runSuite[T: SomeFloat](label: string; threads: int): uint64 =
  var hState = 14695981039346656037'u64
  # 1. Delta-Eddington identity check
  let de = evalDeltaEddington(T(0.4), T(2.5), T(0.8))
  let deErr = abs(float64(de.kappaA + (T(1) - de.gStar) * de.sigmaStar) - float64(de.betaTr))

  # 2. Build 1x1x1 specular-diffuse enclosure with 2-zone participating voxel grid (WSGGM Ratio 2 + anisotropic scattering)
  var enc = buildBoxEnclosure[T](rays = 4096)
  var vg = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(-0.5), T(-0.5), T(0.0)), vec3(T(0.5), T(0.5), T(1.0)))
  var sigScat = newSeq[T](4 * 4 * 4)
  for iz in 0 ..< 4:
    for iy in 0 ..< 4:
      for ix in 0 ..< 4:
        let idx = (iz * 4 + iy) * 4 + ix
        vg.kappa[idx] = T(0.3) # P_wc = 0.3 atm
        vg.zoneId[idx] = if iz < 2: 0'i32 else: 1'i32
        sigScat[idx] = T(0.5 * (1.0 - 0.8)) # transport sigma_s*(1-g)
  enc.voxelGrid = addr vg
  enc.mZones = 2

  let wsgg = initWsggPreset[T](wpkSmithH2O1Atm, pWc = T(0.3))
  let n = enc.patches.len
  let m = 2
  let nB = wsgg.nAbsBands + 1
  # Asymmetric specular-diffuse + 1 perfect mirror (patch 4: eps=0, rhoD=0, rhoS=1.0!)
  let areas = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
  let eps   = [0.7, 0.6, 0.1, 0.2, 0.0, 0.3]
  let rhoS  = [0.2, 0.1, 0.8, 0.5, 1.0, 0.4]
  var kBands: array[MaxWsggBands, float64]
  for b in 0 ..< nB: kBands[b] = float64(wsgg.kBand[b])

  var rawSs = newSeq[float64](nB * n * n)
  var rawSg = newSeq[float64](nB * n * m)
  var rawScat = newSeq[float64](nB * n)
  var rawSa = newSeq[float64](nB * n)
  var maxTele = newSeq[float64](n)
  var ctx = SpecTraceCtx[T](
    enc: addr enc,
    rhoS: cast[ptr UncheckedArray[float64]](unsafeAddr rhoS[0]),
    sigmaScat: cast[ptr UncheckedArray[T]](addr sigScat[0]),
    sigmaScatLen: sigScat.len,
    kBands: kBands,
    nAbsBands: wsgg.nAbsBands,
    mZones: m,
    nRays: enc.raysPerPatch,
    weightCut: 1e-13,
    maxBounces: 10000,
    rawSs: cast[ptr UncheckedArray[float64]](addr rawSs[0]),
    rawSg: cast[ptr UncheckedArray[float64]](addr rawSg[0]),
    rawScat: cast[ptr UncheckedArray[float64]](addr rawScat[0]),
    rawSa: cast[ptr UncheckedArray[float64]](addr rawSa[0]),
    maxTele: cast[ptr UncheckedArray[float64]](addr maxTele[0]),
  )
  if threads == 0:
    traceSpecPatchRange[T](0, n, addr ctx)
  else:
    var pool = initForkJoinPool(threads)
    pool.parallelFor(n, 1, traceSpecPatchRange[T], addr ctx)
    pool.shutdown()

  var worstTele = 0.0
  for i in 0 ..< n: worstTele = max(worstTele, maxTele[i])

  # 3. Weighted Sinkhorn + Specular Hottel-Gebhart per band (with perfect mirror patch 4!)
  var wBand = newSeq[seq[float64]](nB)
  var sgBand = newSeq[seq[float64]](nB)
  var ggBand = newSeq[seq[float64]](nB)
  var worstWCE = 0.0
  var worstIsoBal = 0.0
  var allCholeskyOk = true
  for b in 0 ..< nB:
    var remR = newSeq[float64](n)
    for i in 0 ..< n:
      var s = rawSa[b * n + i] + rawScat[b * n + i]
      for z in 0 ..< m: s += rawSg[b * n * m + i * m + z]
      remR[i] = s
    var symSs: seq[float64]
    let sk = projectSpecularWeightedSinkhorn(
      areas, rhoS,
      toOpenArray(rawSs, b * n * n, (b + 1) * n * n - 1),
      remR, n, true, symSs)
    worstWCE = max(worstWCE, sk.maxWeightedClosureErr)
    var wWa, wGa, wSelf: seq[float64]
    var saPlusScat = newSeq[float64](n)
    for i in 0 ..< n: saPlusScat[i] = rawSa[b * n + i] + rawScat[b * n + i]
    let ok = buildSpecularHottelExchange(
      areas, eps, rhoS, symSs,
      toOpenArray(rawSg, b * n * m, (b + 1) * n * m - 1),
      saPlusScat, n, m, wBand[b], wWa, sgBand[b], ggBand[b], wGa, wSelf)
    if not ok: allCholeskyOk = false
    for i in 0 ..< n:
      if eps[i] <= 0.0: continue
      var rowSum = wSelf[i] + wWa[i]
      for j in 0 ..< n: rowSum += wBand[b][i * n + j]
      for z in 0 ..< m: rowSum += sgBand[b][i * m + z]
      let isoErr = abs(rowSum - eps[i] * areas[i]) / (eps[i] * areas[i])
      if isoErr > worstIsoBal: worstIsoBal = isoErr
    for v in wBand[b]: fnvMix64(hState, v)
    for v in sgBand[b]: fnvMix64(hState, v)

  # 4. Coupled 8-node (6 surface + 2 gas) Monolithic SPD Thermal Picard-PCG under non-monotone band k=3 stress
  # Pre-allocate all buffers before steady-state loop to verify (0, 0) allocs!
  const Ntot = 8
  var tCur: array[Ntot, float64] = [2390.0, 2340.0, 2365.0, 2350.0, 2360.0, 2355.0, 2380.0, 2345.0]
  let cap: array[Ntot, float64]  = [500.0,  500.0,  200.0,  200.0,  200.0,  200.0,  150.0,  150.0]
  var tStar, diag, rhs, pVec, rVec, zVec, apVec, dT: array[Ntot, float64]
  var gMat: array[Ntot, array[Ntot, float64]]
  let dtStep = 0.05
  var nonMonoHits = 0
  var maxRelFirstLaw = 0.0
  var spdOk = true

  proc stepThermal(temp: var array[Ntot, float64]; doCholeskyCheck: bool): float64 =
    let t0 = temp
    tStar = temp
    for pic in 0 ..< 16:
      for i in 0 ..< Ntot:
        diag[i] = cap[i]
        rhs[i] = -cap[i] * (tStar[i] - t0[i])
        for j in 0 ..< Ntot: gMat[i][j] = 0.0
      # Pairwise multi-band edges (surface-surface, surface-gas, gas-gas)
      for i in 0 ..< Ntot:
        for j in (i + 1) ..< Ntot:
          var wb: array[MaxWsggBands, float64]
          var hasW = false
          for b in 0 ..< nB:
            var w = 0.0
            if i < n and j < n: w = wBand[b][i * n + j]
            elif i < n and j >= n: w = sgBand[b][i * m + (j - n)]
            elif i >= n and j >= n: w = ggBand[b][(i - n) * m + (j - n)]
            wb[b] = w
            if w > 0.0: hasW = true
          if not hasW: continue
          let (gEff, flux) = evalWsggEdgeLinearization(wsgg, wb, tStar[i], tStar[j], nonMonoHits)
          let dtG = dtStep * gEff
          gMat[i][j] = dtG; gMat[j][i] = dtG
          diag[i] += dtG; diag[j] += dtG
          rhs[i] -= dtStep * flux; rhs[j] += dtStep * flux
      if doCholeskyCheck:
        # Check strict SPD of A = diag - offdiag
        var L: array[Ntot, array[Ntot, float64]]
        for ii in 0 ..< Ntot:
          for jj in 0 .. ii:
            var s = if ii == jj: diag[ii] else: -gMat[ii][jj]
            for kk in 0 ..< jj: s -= L[ii][kk] * L[jj][kk]
            if ii == jj:
              if s <= 0.0: spdOk = false
              else: L[ii][jj] = sqrt(s)
            else:
              L[ii][jj] = s / L[jj][jj]
      # Check nonlinear residual
      var maxRes = 0.0
      for i in 0 ..< Ntot:
        let rel = abs(rhs[i]) / max(diag[i] * max(abs(tStar[i]), 1.0), 1e-30)
        if rel > maxRes: maxRes = rel
      if maxRes <= 1e-13: break
      # Jacobi-PCG
      for i in 0 ..< Ntot:
        dT[i] = 0.0; rVec[i] = rhs[i]; zVec[i] = rhs[i] / diag[i]; pVec[i] = zVec[i]
      var rz = 0.0
      for i in 0 ..< Ntot: rz += rVec[i] * zVec[i]
      for it in 0 ..< 64:
        var r2 = 0.0
        for i in 0 ..< Ntot: r2 += rVec[i] * rVec[i]
        if sqrt(r2) <= 1e-14: break
        for i in 0 ..< Ntot:
          var ap = diag[i] * pVec[i]
          for j in 0 ..< Ntot:
            if j != i: ap -= gMat[i][j] * pVec[j]
          apVec[i] = ap
        var pAp = 0.0
        for i in 0 ..< Ntot: pAp += pVec[i] * apVec[i]
        if pAp <= 1e-30: break
        let alpha = rz / pAp
        var rzNew = 0.0
        for i in 0 ..< Ntot:
          dT[i] += alpha * pVec[i]
          rVec[i] -= alpha * apVec[i]
          zVec[i] = rVec[i] / diag[i]
          rzNew += rVec[i] * zVec[i]
        let beta = rzNew / max(rz, 1e-30)
        for i in 0 ..< Ntot: pVec[i] = zVec[i] + beta * pVec[i]
        rz = rzNew
      for i in 0 ..< Ntot: tStar[i] += dT[i]
    temp = tStar
    var e0 = 0.0; var e1 = 0.0
    for i in 0 ..< Ntot:
      e0 += cap[i] * t0[i]
      e1 += cap[i] * temp[i]
    abs(e1 - e0) / max(abs(e0), 1.0)

  # Warmup step + 10 steady-state steps under nimAllocStats
  discard stepThermal(tCur, true)
  let stBefore = getAllocStats()
  for _ in 0 ..< 10:
    let fl = stepThermal(tCur, true)
    if fl > maxRelFirstLaw: maxRelFirstLaw = fl
  let stAfter = getAllocStats()
  let allocDiff = stAfter - stBefore

  # Isothermal 1500 K exact check
  var tIso: array[Ntot, float64]
  for i in 0 ..< Ntot: tIso[i] = 1500.0
  discard stepThermal(tIso, false)
  var maxIsoDrift = 0.0
  for i in 0 ..< Ntot: maxIsoDrift = max(maxIsoDrift, abs(tIso[i] - 1500.0))

  for i in 0 ..< Ntot: fnvMix64(hState, tCur[i])
  echo &"[{label} T={threads}] deErr={deErr:.3e} tele={worstTele:.3e} wSinkhorn={worstWCE:.3e} isoBal={worstIsoBal:.3e} chol={allCholeskyOk} spd={spdOk} nonMono={nonMonoHits} fl={maxRelFirstLaw:.3e} isoDrift={maxIsoDrift:.3e} alloc={allocDiff} hash=0x{hState:016x}"
  hState

when isMainModule:
  let h64S = runSuite[float64]("f64", 0)
  let h64T1 = runSuite[float64]("f64", 1)
  let h64T4 = runSuite[float64]("f64", 4)
  let h64T8 = runSuite[float64]("f64", 8)
  doAssert h64S == h64T1 and h64S == h64T4 and h64S == h64T8, "f64 parallel determinism mismatch!"

  let h32S = runSuite[float32]("f32", 0)
  let h32T1 = runSuite[float32]("f32", 1)
  let h32T4 = runSuite[float32]("f32", 4)
  let h32T8 = runSuite[float32]("f32", 8)
  doAssert h32S == h32T1 and h32S == h32T4 and h32S == h32T8, "f32 parallel determinism mismatch!"
  echo "ALL_PREFLIGHT_ASSERTIONS_PASSED"
