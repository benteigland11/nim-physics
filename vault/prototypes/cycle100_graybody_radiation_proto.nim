import std/[math, strformat]

const SigmaSB = 5.670374419e-8

# ==============================================================================
# 1. Exact 3D Analytical View Factors (Howell Catalog C-41, C-11, C-14)
# ==============================================================================

func viewFactorCoaxialDisks*[T: SomeFloat](r1, r2, h: T): T =
  if r1 <= T(0) or r2 <= T(0) or h <= T(0): return T(0)
  let R1 = float64(r1) / float64(h)
  let R2 = float64(r2) / float64(h)
  let X = 1.0 + (1.0 + R2 * R2) / (R1 * R1)
  let disc = max(0.0, X * X - 4.0 * (R2 * R2) / (R1 * R1))
  T(0.5 * (X - sqrt(disc)))

func viewFactorParallelRectangles*[T: SomeFloat](a, b, c: T): T =
  if a <= T(0) or b <= T(0) or c <= T(0): return T(0)
  let X = float64(a) / float64(c)
  let Y = float64(b) / float64(c)
  let x2 = X * X; let y2 = Y * Y
  let t1 = ln(sqrt(((1.0 + x2) * (1.0 + y2)) / (1.0 + x2 + y2)))
  let t2 = X * sqrt(1.0 + y2) * arctan(X / sqrt(1.0 + y2))
  let t3 = Y * sqrt(1.0 + x2) * arctan(Y / sqrt(1.0 + x2))
  let t4 = -X * arctan(X) - Y * arctan(Y)
  T((2.0 / (PI * X * Y)) * (t1 + t2 + t3 + t4))

func viewFactorPerpRectangles*[T: SomeFloat](w, h1, h2: T): T =
  if w <= T(0) or h1 <= T(0) or h2 <= T(0): return T(0)
  let H = float64(h2) / float64(w)
  let W = float64(h1) / float64(w)
  let H2 = H * H; let W2 = W * W; let s = H2 + W2
  let t1 = W * arctan(1.0 / W) + H * arctan(1.0 / H) - sqrt(s) * arctan(1.0 / sqrt(s))
  let termA = ln(((1.0 + W2) * (1.0 + H2)) / (1.0 + s))
  let termB = W2 * ln((W2 * (1.0 + s)) / ((1.0 + W2) * s))
  let termC = H2 * ln((H2 * (1.0 + s)) / ((1.0 + H2) * s))
  T((1.0 / (PI * W)) * (t1 + 0.25 * (termA + termB + termC)))

# ==============================================================================
# 2. Symmetric Sinkhorn-Knopp View-Factor Projection (Reciprocity + Closure)
# ==============================================================================

proc projectSymmetricViewFactors*[T: SomeFloat](
  areas: openArray[T];
  fRaw: openArray[T];
  closed: bool;
  sOut: var seq[T];
  sAmb: var seq[T];
  maxIters: int = 200;
  tol: float64 = 1e-14
): int =
  let n = areas.len
  sOut.setLen(n * n); sAmb.setLen(n)
  var S = newSeq[float64](n * n)
  var A = newSeq[float64](n)
  for i in 0 ..< n: A[i] = max(float64(areas[i]), 0.0)
  for i in 0 ..< n:
    for j in i ..< n:
      let sij = 0.5 * (A[i] * max(float64(fRaw[i * n + j]), 0.0) +
                       A[j] * max(float64(fRaw[j * n + i]), 0.0))
      S[i * n + j] = sij; S[j * n + i] = sij
  var iters = 0
  var d = newSeq[float64](n)
  for it in 0 ..< maxIters:
    iters = it + 1
    var maxErr = 0.0
    for i in 0 ..< n:
      var rs = 0.0
      for j in 0 ..< n: rs += S[i * n + j]
      if closed:
        if rs > 0.0 and A[i] > 0.0:
          let ratio = A[i] / rs
          maxErr = max(maxErr, abs(1.0 - ratio))
          d[i] = sqrt(ratio)
        else: d[i] = 1.0
      else:
        if rs > A[i] and rs > 0.0:
          maxErr = max(maxErr, (rs - A[i]) / max(A[i], 1e-30))
          d[i] = sqrt(A[i] / rs)
        else: d[i] = 1.0
    if maxErr <= tol: break
    for i in 0 ..< n:
      let di = d[i]
      for j in i ..< n:
        let v = S[i * n + j] * di * d[j]
        S[i * n + j] = v; S[j * n + i] = v
  for i in 0 ..< n:
    var rs = 0.0
    for j in 0 ..< n:
      sOut[i * n + j] = T(S[i * n + j]); rs += S[i * n + j]
    sAmb[i] = T(max(0.0, A[i] - rs))
  iters

# ==============================================================================
# 3. Exact Symmetrized Gebhart/Oppenheim Gray-Body Exchange Matrix W
# ==============================================================================

proc choleskyDecomposeF64(M: openArray[float64]; n: int; L: var seq[float64]): bool =
  L.setLen(n * n)
  for k in 0 ..< n * n: L[k] = 0.0
  for i in 0 ..< n:
    for j in 0 .. i:
      var sum = M[i * n + j]
      for k in 0 ..< j: sum -= L[i * n + k] * L[j * n + k]
      if i == j:
        if sum <= 0.0: return false
        L[i * n + j] = sqrt(sum)
      else:
        L[i * n + j] = sum / L[j * n + j]
  true

proc choleskySolveF64(L: openArray[float64]; n: int; rhs: openArray[float64]; x: var seq[float64]) =
  x.setLen(n)
  for i in 0 ..< n:
    var s = rhs[i]
    for k in 0 ..< i: s -= L[i * n + k] * x[k]
    x[i] = s / L[i * n + i]
  for i in countdown(n - 1, 0):
    var s = x[i]
    for k in (i + 1) ..< n: s -= L[k * n + i] * x[k]
    x[i] = s / L[i * n + i]

proc buildGrayBodyExchangeMatrix*[T: SomeFloat](
  areas: openArray[T];
  emissivities: openArray[T];
  sMat: openArray[T];
  wOut: var seq[T];
  wAmb: var seq[T]
): bool =
  let n = areas.len
  wOut.setLen(n * n); wAmb.setLen(n)
  var A = newSeq[float64](n)
  var E = newSeq[float64](n)
  var sqrtR = newSeq[float64](n)
  var S = newSeq[float64](n * n)
  var M = newSeq[float64](n * n)
  for i in 0 ..< n:
    A[i] = max(float64(areas[i]), 0.0)
    E[i] = clamp(float64(emissivities[i]), 0.0, 1.0)
    sqrtR[i] = sqrt(max(0.0, 1.0 - E[i]))
  for i in 0 ..< n:
    for j in 0 ..< n:
      let sij = 0.5 * (float64(sMat[i * n + j]) + float64(sMat[j * n + i]))
      S[i * n + j] = sij
      M[i * n + j] = (if i == j: A[i] else: 0.0) - sqrtR[i] * sij * sqrtR[j]
  var L: seq[float64]
  if not choleskyDecomposeF64(M, n, L): return false
  var rhs = newSeq[float64](n)
  var yCol = newSeq[float64](n)
  var W = newSeq[float64](n * n)
  for j in 0 ..< n:
    for i in 0 ..< n: rhs[i] = sqrtR[i] * S[i * n + j]
    choleskySolveF64(L, n, rhs, yCol)
    for i in 0 ..< n:
      var bounce = 0.0
      for k in 0 ..< n: bounce += S[i * n + k] * sqrtR[k] * yCol[k]
      W[i * n + j] = E[i] * (S[i * n + j] + bounce) * E[j]
  var sA = newSeq[float64](n)
  for i in 0 ..< n:
    var rs = 0.0
    for j in 0 ..< n: rs += S[i * n + j]
    sA[i] = max(0.0, A[i] - rs)
  for i in 0 ..< n: rhs[i] = sqrtR[i] * sA[i]
  choleskySolveF64(L, n, rhs, yCol)
  for i in 0 ..< n:
    var bounceA = 0.0
    for k in 0 ..< n: bounceA += S[i * n + k] * sqrtR[k] * yCol[k]
    wAmb[i] = T(max(0.0, E[i] * (sA[i] + bounceA)))
    for j in i ..< n:
      let wij = max(0.0, 0.5 * (W[i * n + j] + W[j * n + i]))
      wOut[i * n + j] = T(wij); wOut[j * n + i] = T(wij)
  true

# ==============================================================================
# 4. Factored T^4 - T^4 (Cancellation-Free) + Monolithic SPD Radiative-Conductive
#    Supports BOTH dynamic (C > 0) and isothermal Dirichlet (C <= 0) nodes!
# ==============================================================================

func diffT4Factored*[T: SomeFloat](ti, tj: T): T {.inline.} =
  ## Cancellation-free exact factorization: ti^4 - tj^4 = (ti - tj)*(ti + tj)*(ti^2 + tj^2).
  (ti - tj) * (ti + tj) * (ti * ti + tj * tj)

type RadLinMode = enum
  rlmSecant
  rlmMeanTangent
  rlmMaxTangent

proc solveSpdPcg[T: SomeFloat](
  n: int; A: openArray[T]; b: openArray[T]; x: var seq[T];
  maxIters: int = 200; tol: T = T(1e-13)
): int =
  x.setLen(n)
  var r = newSeq[T](n); var z = newSeq[T](n); var p = newSeq[T](n); var Ap = newSeq[T](n)
  var bNorm2 = T(0)
  for i in 0 ..< n:
    x[i] = T(0); r[i] = b[i]; bNorm2 += b[i] * b[i]
  if bNorm2 == T(0): return 0
  var rzOld = T(0)
  for i in 0 ..< n:
    let d = A[i * n + i]
    z[i] = if d > T(0): r[i] / d else: T(0)
    p[i] = z[i]; rzOld += r[i] * z[i]
  let rStop2 = tol * tol * bNorm2
  for it in 0 ..< maxIters:
    var pAp = T(0)
    for i in 0 ..< n:
      var s = T(0)
      for j in 0 ..< n: s += A[i * n + j] * p[j]
      Ap[i] = s; pAp += p[i] * s
    if pAp <= T(0): return it + 1
    let alpha = rzOld / pAp
    var rNorm2 = T(0)
    for i in 0 ..< n:
      x[i] += alpha * p[i]; r[i] -= alpha * Ap[i]; rNorm2 += r[i] * r[i]
    if rNorm2 <= rStop2: return it + 1
    var rzNew = T(0)
    for i in 0 ..< n:
      let d = A[i * n + i]
      z[i] = if d > T(0): r[i] / d else: T(0)
      rzNew += r[i] * z[i]
    let beta = rzNew / rzOld
    for i in 0 ..< n: p[i] = z[i] + beta * p[i]
    rzOld = rzNew
  maxIters

proc solveRadiativeStep*[T: SomeFloat](
  C: openArray[T];      # C[i] <= 0 => isothermal Dirichlet boundary node!
  T0: openArray[T];
  Gcond: openArray[T];
  W: openArray[T];
  wAmb: openArray[T];
  qSrc: openArray[T];
  tAmb: T;
  dt: T;
  mode: RadLinMode;
  tOut: var seq[T];
  maxPicard: int = 80;
  relTol: float64 = 1e-11
): tuple[iters: int; converged: bool; maxRelRes: float64; energyErr: float64; entropyGen: float64; maxIterEE: float64] =
  let nAll = C.len
  tOut.setLen(nAll)
  var dynMap = newSeq[int](nAll)
  var dynIdx: seq[int] = @[]
  for i in 0 ..< nAll:
    tOut[i] = T0[i]
    if C[i] > T(0):
      dynMap[i] = dynIdx.len
      dynIdx.add(i)
    else:
      dynMap[i] = -1
  let n = dynIdx.len
  if n == 0: return (0, true, 0.0, 0.0, 0.0, 0.0)

  var A = newSeq[T](n * n)
  var b = newSeq[T](n)
  var deltaT = newSeq[T](n)
  let sig = T(SigmaSB)
  var e0 = 0.0
  for di in 0 ..< n:
    let i = dynIdx[di]
    e0 += float64(C[i]) * float64(T0[i])
  var maxIterEE = 0.0
  var converged = false
  var lastRes = 0.0
  var iters = 0

  for pic in 0 ..< maxPicard:
    iters = pic + 1
    for k in 0 ..< n * n: A[k] = T(0)
    var maxRelR = 0.0
    for di in 0 ..< n:
      let i = dynIdx[di]
      A[di * n + di] = C[i]
      let ti = max(tOut[i], T(1e-6))
      var rhs = -C[i] * (tOut[i] - T0[i]) + dt * qSrc[i]
      if wAmb[i] > T(0):
        rhs -= dt * sig * wAmb[i] * diffT4Factored(ti, tAmb)
        let gAmb =
          if mode == rlmSecant: sig * wAmb[i] * (ti + tAmb) * (ti * ti + tAmb * tAmb)
          else: T(4) * sig * wAmb[i] * ti * ti * ti
        A[di * n + di] += dt * gAmb
      for j in 0 ..< nAll:
        if j == i: continue
        let dj = dynMap[j]
        let tj = max(tOut[j], T(1e-6))
        let gc = Gcond[i * nAll + j]
        if gc > T(0):
          rhs -= dt * gc * (tOut[i] - tOut[j])
          A[di * n + di] += dt * gc
          if dj >= 0: A[di * n + dj] -= dt * gc
        let wij = W[i * nAll + j]
        if wij > T(0):
          rhs -= dt * sig * wij * diffT4Factored(ti, tj)
          let gRad =
            if dj < 0:
              # Isothermal neighbor j: exact Newton diagonal 4*sigma*W*T_i^3 (SPD!)
              if mode == rlmSecant: sig * wij * (ti + tj) * (ti * ti + tj * tj)
              else: T(4) * sig * wij * ti * ti * ti
            else:
              case mode
              of rlmSecant: sig * wij * (ti + tj) * (ti * ti + tj * tj)
              of rlmMeanTangent: T(2) * sig * wij * (ti * ti * ti + tj * tj * tj)
              of rlmMaxTangent:
                let tm = max(ti, tj)
                T(4) * sig * wij * tm * tm * tm
          A[di * n + di] += dt * gRad
          if dj >= 0: A[di * n + dj] -= dt * gRad
      b[di] = rhs
      # Per-node relative temperature-equivalent residual (scale-invariant across 10^12 C ratios!)
      let nodeScale = max(float64(A[di * n + di]) * max(float64(ti), max(float64(T0[i]), 1.0)), 1e-30)
      let relR = abs(float64(rhs)) / nodeScale
      if relR > maxRelR: maxRelR = relR

    lastRes = maxRelR
    if lastRes <= relTol:
      converged = true
      break

    discard solveSpdPcg(n, A, b, deltaT, 200, when T is float32: T(1e-6) else: T(1e-13))

    # Global conservative positivity scaling: keeps sum_i C_i deltaT_i == 0
    var stepAlpha = T(1)
    for di in 0 ..< n:
      let i = dynIdx[di]
      if tOut[i] + stepAlpha * deltaT[di] < T(0.1) * tOut[i]:
        let lim = T(0.9) * tOut[i] / max(-deltaT[di], T(1e-30))
        if lim < stepAlpha: stepAlpha = lim
    for di in 0 ..< n:
      let i = dynIdx[di]
      tOut[i] += stepAlpha * deltaT[di]
      if not (float64(tOut[i]) > 0.0 and float64(tOut[i]) < 1e12):
        return (iters, false, 1e30, 1e30, 0.0, maxIterEE)

    var eNow = 0.0
    for di in 0 ..< n:
      let i = dynIdx[di]
      eNow += float64(C[i]) * float64(tOut[i])
    let iterEE = abs(eNow - e0) / max(abs(e0), 1.0)
    if iterEE > maxIterEE: maxIterEE = iterEE

  var eEnd = 0.0
  var sGen = 0.0
  for di in 0 ..< n:
    let i = dynIdx[di]
    eEnd += float64(C[i]) * float64(tOut[i])
  for i in 0 ..< nAll:
    let ti = float64(tOut[i])
    if float64(wAmb[i]) > 0.0:
      let ta = float64(tAmb)
      sGen += float64(dt) * SigmaSB * float64(wAmb[i]) * diffT4Factored(ti, ta) * (1.0/ta - 1.0/ti)
    for j in (i + 1) ..< nAll:
      let tj = float64(tOut[j])
      if float64(W[i * nAll + j]) > 0.0:
        sGen += float64(dt) * SigmaSB * float64(W[i * nAll + j]) * diffT4Factored(ti, tj) * (1.0/tj - 1.0/ti)
      if float64(Gcond[i * nAll + j]) > 0.0:
        sGen += float64(dt) * float64(Gcond[i * nAll + j]) * (ti - tj) * (1.0/tj - 1.0/ti)
  (iters, converged, lastRes, abs(eEnd - e0) / max(abs(e0), 1.0), sGen, maxIterEE)

proc runStress[T: SomeFloat](label: string) =
  echo "================================================================"
  echo "STRESS SUITE: ", label
  echo "================================================================"
  let tol = when T is float32: 1e-5 else: 1e-12

  # --- TEST A: Extreme Asymmetric Capacity Stiff Shock (Hot Foil C=1 @ 2500K vs Cold Wall C=1e5 @ 300K) ---
  block:
    let A = [T(1), T(1)]; let E = [T(0.9), T(0.9)]; let S = [T(0), T(1), T(1), T(0)]
    var W, wA: seq[T]
    doAssert buildGrayBodyExchangeMatrix(A, E, S, W, wA)
    let C = [T(1.0), T(1e5)]
    let T0 = [T(2500.0), T(300.0)]
    let G0 = [T(0), T(0), T(0), T(0)]
    let Q0 = [T(0), T(0)]
    for dtVal in [0.05, 1.0, 100.0]:
      echo fmt"[TA] Hot Foil (C=1, 2500K) vs Massive Cold Wall (C=1e5, 300K), dt={dtVal}s:"
      for m in [rlmSecant, rlmMeanTangent, rlmMaxTangent]:
        var tOut: seq[T]
        let r = solveRadiativeStep(C, T0, G0, W, wA, Q0, T(300), T(dtVal), m, tOut, 80, tol)
        echo fmt"     {m:<16}: iters={r.iters:2} conv={r.converged:<5} relR={r.maxRelRes:.2e} dE={r.energyErr:.2e} maxIterDE={r.maxIterEE:.2e} T=({float64(tOut[0]):.3f},{float64(tOut[1]):.3f})"

  # --- TEST B: Exact Dirichlet Radiation Shield (C1=0, C2=0, C3=10) ---
  block:
    let w13 = 1.0 / (1.0 / 0.5 + 1.0 / 0.5 - 1.0)
    let W = [T(0), T(0), T(w13), T(0), T(0), T(w13), T(w13), T(w13), T(0)]
    let wA = [T(0), T(0), T(0)]; let G0 = newSeq[T](9); let Q0 = [T(0), T(0), T(0)]
    let C = [T(0), T(0), T(10)] # Exact Dirichlet walls!
    let T0 = [T(1000), T(400), T(300)]
    var tOut: seq[T]
    let r = solveRadiativeStep(C, T0, G0, W, wA, Q0, T(300), T(1e6), rlmMaxTangent, tOut, 80, tol)
    let t3Exact = pow(0.5 * (pow(1000.0, 4.0) + pow(400.0, 4.0)), 0.25)
    let errShield = abs(float64(tOut[2]) - t3Exact) / t3Exact
    echo fmt"[TB] Exact Dirichlet Shield: T3={float64(tOut[2]):.6f} K (exact {t3Exact:.6f} K), relErr={errShield:.3e}, iters={r.iters}, conv={r.converged}"

  # --- TEST C: Factored vs Naive T^4 - T^4 Cancellation (T1=1000.001, T2=1000.0) ---
  block:
    let t1 = T(1000.001); let t2 = T(1000.0)
    let exact = diffT4Factored(float64(t1), float64(t2))
    let naive = (t1*t1)*(t1*t1) - (t2*t2)*(t2*t2)
    let fact = diffT4Factored(t1, t2)
    let errNaive = abs(float64(naive) - exact) / exact
    let errFact = abs(float64(fact) - exact) / exact
    echo fmt"[TC] Cancellation (1000.001^4 - 1000^4): naiveRelErr={errNaive:.3e}, factoredRelErr={errFact:.3e}"

  # --- TEST D: 6-Face Closed Cube with Heterogeneous Conduction + Gray-Body Radiation ---
  block:
    let fPar = float64(viewFactorParallelRectangles[float64](1.0, 1.0, 1.0))
    let fPerp = float64(viewFactorPerpRectangles[float64](1.0, 1.0, 1.0))
    var A = newSeq[T](6); var S = newSeq[T](36); var Gc = newSeq[T](36)
    for i in 0 ..< 6: A[i] = T(1)
    for i in 0 ..< 6:
      for j in 0 ..< 6:
        if i == j: S[i * 6 + j] = T(0)
        elif (i div 2) == (j div 2): S[i * 6 + j] = T(fPar)
        else:
          S[i * 6 + j] = T(fPerp)
          Gc[i * 6 + j] = T(2.5) # adjacent cube faces conduct thermally!
    let E = [T(0.1), T(0.9), T(0.4), T(0.7), T(0.25), T(1.0)]
    var W, wA: seq[T]
    doAssert buildGrayBodyExchangeMatrix(A, E, S, W, wA)
    let C = [T(50), T(200), T(100), T(150), T(80), T(120)]
    let T0 = [T(1800), T(300), T(900), T(400), T(1200), T(600)]
    let Q0 = newSeq[T](6)
    var tOut: seq[T]
    let r = solveRadiativeStep(C, T0, Gc, W, wA, Q0, T(300), T(10.0), rlmMaxTangent, tOut, 80, tol)
    echo fmt"[TD] 6-Face Closed Cube (Cond+GrayRad, dt=10s): iters={r.iters}, conv={r.converged}, relR={r.maxRelRes:.2e}, dE={r.energyErr:.2e}, maxIterDE={r.maxIterEE:.2e}, Sgen={r.entropyGen:.3e}"

runStress[float64]("float64")
runStress[float32]("float32")
