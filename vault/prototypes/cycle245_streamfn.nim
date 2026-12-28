## Cycle 245 prototype: Fenton (1988) Fourier stream-function steady waves, f64.
## Newton with forward-difference Jacobian + dense LU (partial pivot) + height stepping.
## Equations/unknowns exactly as Note 245 §3. Overflow-safe sinh/cosh ratios.
import std/[math, monotimes, times, strformat, os, strutils]

type
  Spec = enum spLength, spPeriod
  Cur = enum cuEuler, cuStokes
  Prob = object
    n: int
    deep: bool
    hOverD: float        # H/d (finite)
    specVal: float       # H/L or H/(g tau^2)
    spec: Spec
    cur: Cur
    curVal: float        # cE/sqrt(gH) or cS/sqrt(gH)
  Sol = object
    z: seq[float]
    iters, steps: int
    ok: bool
    resid: float

proc ratios(j: int; kd, keta: float; deep: bool): (float, float) {.inline.} =
  ## returns sinh(j(kd+keta))/cosh(j kd), cosh(j(kd+keta))/cosh(j kd)
  let fj = float(j)
  if deep:
    let e = exp(fj*keta)
    return (e, e)
  let a = fj*(kd+keta)
  let b = fj*kd
  let e = exp(a-b)
  let ea = exp(-2.0*a)
  let eb = exp(-2.0*b)
  result = (e*(1.0-ea)/(1.0+eb), e*(1.0+ea)/(1.0+eb))

proc residual(p: Prob; frac: float; z: seq[float]; f: var seq[float]) =
  let n = p.n
  let kd = z[0]; let kH = z[1]
  f[0] = (if p.deep: kd + 1.0 else: kH - frac*p.hOverD*kd)
  f[1] = (if p.spec == spLength: kH - 2.0*PI*frac*p.specVal else: kH - frac*p.specVal*z[2]*z[2])
  f[2] = z[3]*z[2] - 2.0*PI
  f[3] = z[4] + z[6] - z[3]
  f[4] = z[5] + z[6] - z[3] - (if p.deep: 0.0 else: z[7]/kd)
  let cv = p.curVal*sqrt(max(kH, 0.0))
  f[5] = (if p.cur == cuEuler: z[4] - cv else: z[5] - cv)
  var s = z[9] + z[9+n]
  for m in 1..n-1: s += 2.0*z[9+m]
  f[6] = s
  f[7] = z[9] - z[9+n] - kH
  let ub = z[6]; let q = z[7]; let r = z[8]
  for m in 0..n:
    let keta = z[9+m]
    var psi = -q - keta*ub
    var u = -ub
    var v = 0.0
    for j in 1..n:
      let (sr, cr) = ratios(j, kd, keta, p.deep)
      let bj = z[n+9+j]
      let ang = float(j*m)*PI/float(n)
      psi += bj*sr*cos(ang)
      u += float(j)*bj*cr*cos(ang)
      v += float(j)*bj*sr*sin(ang)
    f[8+m] = psi
    f[n+9+m] = 0.5*(u*u+v*v) + keta - r

proc luSolve(a: var seq[seq[float]]; b: var seq[float]): bool =
  let n = b.len
  for c in 0..<n:
    var piv = c
    for r in c+1..<n:
      if abs(a[r][c]) > abs(a[piv][c]): piv = r
    if abs(a[piv][c]) < 1e-300: return false
    if piv != c: swap(a[piv], a[c]); swap(b[piv], b[c])
    for r in c+1..<n:
      let fct = a[r][c]/a[c][c]
      if fct != 0.0:
        for k in c..<n: a[r][k] -= fct*a[c][k]
        b[r] -= fct*b[c]
  for c in countdown(n-1, 0):
    var s = b[c]
    for k in c+1..<n: s -= a[c][k]*b[k]
    b[c] = s/a[c][c]
  true

proc eckartKd(alpha: float): float =
  let be = alpha*sqrt(1.0/tanh(alpha))
  let sh = 1.0/cosh(be)
  (alpha + be*be*sh*sh)/(tanh(be) + be*sh*sh)

proc linearGuess(p: Prob; frac: float): seq[float] =
  let n = p.n
  result = newSeq[float](2*n+10)
  var kd, kH, th: float
  if p.deep:
    kd = -1.0; th = 1.0
    kH = (if p.spec == spLength: 2.0*PI*frac*p.specVal else: frac*p.specVal*4.0*PI*PI)
  else:
    if p.spec == spLength:
      kd = 2.0*PI*p.specVal/p.hOverD  # (H/L)/(H/d) = d/L -> kd = 2pi d/L
    else:
      # alpha = 4 pi^2 d/(g tau^2) = 4 pi^2 (H/(g tau^2))/(H/d)
      kd = eckartKd(4.0*PI*PI*p.specVal/p.hOverD)
    th = tanh(kd)
    kH = frac*p.hOverD*kd
  result[0] = kd; result[1] = kH
  result[2] = 2.0*PI/sqrt(th); result[3] = sqrt(th)
  let cv = p.curVal*sqrt(max(kH, 0.0))
  if p.cur == cuEuler:
    result[4] = cv; result[6] = result[3] - cv; result[5] = cv
  else:
    result[5] = cv; result[6] = result[3] - cv; result[4] = cv
  result[7] = 0.0
  result[8] = 0.5*th
  for m in 0..n: result[9+m] = 0.5*kH*cos(float(m)*PI/float(n))
  result[n+10] = 0.5*kH/sqrt(th)

proc newton(p: Prob; frac: float; z: var seq[float]; tol: float; maxIt: int; fentonDelta: bool; iters: var int): bool =
  let nv = z.len
  var f0 = newSeq[float](nv)
  var f1 = newSeq[float](nv)
  var a = newSeq[seq[float]](nv)
  for i in 0..<nv: a[i] = newSeq[float](nv)
  for it in 1..maxIt:
    residual(p, frac, z, f0)
    for j in 0..<nv:
      let zj = z[j]
      let d = (if fentonDelta: (if zj > 1e-4: zj/100.0 else: 1e-5)
               else: 1e-7*max(abs(zj), 1e-3))
      z[j] = zj + d
      residual(p, frac, z, f1)
      z[j] = zj
      for i in 0..<nv: a[i][j] = (f1[i]-f0[i])/d
    var b = newSeq[float](nv)
    for i in 0..<nv: b[i] = -f0[i]
    if not luSolve(a, b): return false
    var s = 0.0
    for j in 0..<nv:
      if p.deep and j == 0: continue
      z[j] += b[j]; s += abs(b[j])
    inc iters
    if s != s: return false
    if s < tol: return true
  false

proc solve(p: Prob; m: int; fentonDelta = false; tol = 1e-12): Sol =
  var prev2 = linearGuess(p, 0.0)
  var prev1: seq[float]
  result.ok = true
  for i in 1..m:
    let frac = float(i)/float(m)
    var z: seq[float]
    if i == 1: z = linearGuess(p, frac)
    else:
      z = newSeq[float](prev1.len)
      for k in 0..<z.len: z[k] = 2.0*prev1[k] - prev2[k]
    let t = (if i == m: tol else: 1e-3)
    if not newton(p, frac, z, t, 60, fentonDelta, result.iters):
      result.ok = false; result.z = z; result.steps = i; return
    if i >= 2: prev2 = prev1
    prev1 = z
  result.z = prev1; result.steps = m
  var f = newSeq[float](prev1.len)
  residual(p, 1.0, prev1, f)
  for x in f: result.resid = max(result.resid, abs(x))

proc earthVel(p: Prob; z: seq[float]; kX, kY: float): (float, float) =
  ## U sqrt(k/g), V sqrt(k/g) at t=0 (Fenton 1988 "point")
  let n = p.n
  var u = z[3] - z[6]
  var v = 0.0
  for j in 1..n:
    let (sr, cr) = ratios(j, z[0], kY, p.deep)
    u += float(j)*z[n+9+j]*cr*cos(float(j)*kX)
    v += float(j)*z[n+9+j]*sr*sin(float(j)*kX)
  (u, v)

when isMainModule:
  let mode = if paramCount() >= 1: paramStr(1) else: "all"
  # ---- S62-1: Fenton 1988 Table 3 (Cokelet 1977 A0 #6), deep, H/L = 0.09762055, N = 10, M = 1
  block:
    let p = Prob(n: 10, deep: true, specVal: 0.09762055, spec: spLength, cur: cuEuler, curVal: 0.0)
    for fd in [true, false]:
      let t0 = getMonoTime()
      let s = solve(p, 1, fentonDelta = fd)
      let dt = (getMonoTime()-t0).inMicroseconds
      let z = s.z
      echo &"TABLE3 fentonDelta={fd} ok={s.ok} iters={s.iters} resid={s.resid:.2e} us={dt}"
      echo &"  kH={z[1]:.6f} tau={z[2]:.6f} c={z[3]:.6f} cE={z[4]:.6f} cS={z[5]:.6f} ubar={z[6]:.6f} q={z[7]:.6f} R={z[8]:.6f}"
      var es = ""
      for m in 0..10: es.add &"{z[9+m]:.4f} "
      echo "  eta: ", es
      var bs = ""
      for j in 1..10: bs.add &"{z[19+j]:.6f} "
      echo "  B: ", bs
  # ---- Le Mehaute et al. (1968) Fig 9 via Fenton 1988 Table 2(b): finite H/d=0.548, H/(g tau^2)=7.369e-4, Stokes cS=0
  for (n, m) in [(10, 4), (24, 4), (24, 8), (32, 8)]:
    let p = Prob(n: n, deep: false, hOverD: 0.548, specVal: 7.369e-4, spec: spPeriod, cur: cuStokes, curVal: 0.0)
    let t0 = getMonoTime()
    let s = solve(p, m)
    let dt = (getMonoTime()-t0).inMicroseconds
    let z = s.z
    echo &"LEMEHAUTE N={n} M={m} ok={s.ok} steps={s.steps} iters={s.iters} resid={s.resid:.2e} us={dt} L/d={2*PI/z[0]:.4f} c/sqrt(gd)={z[3]/sqrt(z[0]):.6f} BN={z[n+9+n]:.2e}"
  # ---- raschii comparison (cE = 0, length given), print in dimensional d=1, g=9.81
  let g = 9.81
  for (hd, ld, n, m) in [(0.2, 2.0, 12, 1), (0.3, 6.0, 24, 1), (0.4, 10.0, 24, 2), (0.548, 10.0, 24, 2), (0.548, 20.0, 24, 4), (0.548, 31.0, 24, 4), (0.548, 31.0, 32, 6), (0.3, 50.0, 32, 4)]:
    let p = Prob(n: n, deep: false, hOverD: hd, specVal: hd/ld, spec: spLength, cur: cuEuler, curVal: 0.0)
    let t0 = getMonoTime()
    let s = solve(p, m)
    let dt = (getMonoTime()-t0).inMicroseconds
    let z = s.z
    let k = z[0]  # d = 1
    let c = z[3]*sqrt(g/k)
    let crest = z[9]/k; let trough = z[9+n]/k
    let (u1, v1) = earthVel(p, z, 0.0, k*(-0.5))
    let (u2, v2) = earthVel(p, z, 0.25*2*PI, k*(-0.25))
    let sc = sqrt(g/k)
    echo &"RASCHII_CMP hd={hd} ld={ld} N={n} M={m} ok={s.ok} iters={s.iters} resid={s.resid:.2e} us={dt} c={c:.12f} crest={crest:.12f} trough={trough:.12f} u_mid={u1*sc:.12f} u_q={u2*sc:.12f} w_q={v2*sc:.12f}"
  # ---- timing vs N (moderate wave, kd ~ 1.05, H/d = 0.3)
  for n in [12, 24, 48]:
    let p = Prob(n: n, deep: false, hOverD: 0.3, specVal: 0.3/6.0, spec: spLength, cur: cuEuler, curVal: 0.0)
    var best = int64.high
    var s: Sol
    for rep in 0..2:
      let t0 = getMonoTime()
      s = solve(p, 1)
      best = min(best, (getMonoTime()-t0).inMicroseconds)
    echo &"TIMING N={n} ok={s.ok} iters={s.iters} best_us={best} resid={s.resid:.2e}"
