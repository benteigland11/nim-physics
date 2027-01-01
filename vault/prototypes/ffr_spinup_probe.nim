## Cycle 349 prototype: planar FFR beam with/without centrifugal geometric stiffness
## vs an independent geometrically nonlinear discrete-chain reference.
## Benchmark (Cuadrado & Lugris 2007, after Kane et al. 1987): L=10, A=4e-4, I=2e-7,
## rho=3000, E=7e10, Ts=15 s, ws=6 rad/s, no gravity.
import std/[math, strformat, os, strutils, osproc]

const L = 10.0
const A = 4e-4
const I = 2e-7
const rho = 3000.0
const E = 7e10
const Ts = 15.0
const ws = 6.0

proc theta(t: float): (float, float, float) =
  if t < Ts:
    let c = Ts / (2*PI)
    (ws/Ts*(t*t/2 + c*c*(cos(2*PI*t/Ts) - 1)), ws/Ts*(t - c*sin(2*PI*t/Ts)), ws/Ts*(1 - cos(2*PI*t/Ts)))
  else:
    (ws*(t - Ts/2), ws, 0.0)

# ---------- dense helpers ----------
type Mat = seq[seq[float]]
proc zeros(n, m: int): Mat =
  result = newSeq[seq[float]](n)
  for i in 0..<n: result[i] = newSeq[float](m)

proc cholesky(Mx: Mat): Mat =
  let n = Mx.len
  result = zeros(n, n)
  for i in 0..<n:
    for j in 0..i:
      var s = Mx[i][j]
      for k in 0..<j: s -= result[i][k]*result[j][k]
      if i == j: result[i][i] = sqrt(s) else: result[i][j] = s / result[j][j]

proc jacobiEig(a0: Mat): (seq[float], Mat) =
  var a = a0
  let n = a.len
  var v = zeros(n, n)
  for i in 0..<n: v[i][i] = 1
  for sweep in 0..<100:
    var off = 0.0
    for p in 0..<n:
      for q in p+1..<n: off += a[p][q]*a[p][q]
    if off < 1e-30: break
    for p in 0..<n:
      for q in p+1..<n:
        if abs(a[p][q]) < 1e-300: continue
        let th = (a[q][q] - a[p][p]) / (2*a[p][q])
        let t = (if th >= 0: 1.0 else: -1.0) / (abs(th) + sqrt(th*th + 1))
        let c = 1/sqrt(t*t+1)
        let s = t*c
        for k in 0..<n:
          let akp = a[k][p]; let akq = a[k][q]
          a[k][p] = c*akp - s*akq; a[k][q] = s*akp + c*akq
        for k in 0..<n:
          let apk = a[p][k]; let aqk = a[q][k]
          a[p][k] = c*apk - s*aqk; a[q][k] = s*apk + c*aqk
        for k in 0..<n:
          let vkp = v[k][p]; let vkq = v[k][q]
          v[k][p] = c*vkp - s*vkq; v[k][q] = s*vkp + c*vkq
  var w = newSeq[float](n)
  for i in 0..<n: w[i] = a[i][i]
  (w, v)

# ---------- beam FE (clamped at x=0), dofs (v,th) per node 1..ne ----------
proc buildFE(ne: int): (Mat, Mat, Mat, seq[float]) =
  let n = 2*ne
  var K = zeros(n, n)
  var M = zeros(n, n)
  var G = zeros(n, n)   # geometric stiffness per unit thetadot^2
  var f = newSeq[float](n)  # load per unit thetaddot: q(x) = -rho A x
  let l = L / ne.float
  for e in 0..<ne:
    let ke = [[12.0, 6*l, -12.0, 6*l], [6*l, 4*l*l, -6*l, 2*l*l], [-12.0, -6*l, 12.0, -6*l], [6*l, 2*l*l, -6*l, 4*l*l]]
    let me = [[156.0, 22*l, 54.0, -13*l], [22*l, 4*l*l, 13*l, -3*l*l], [54.0, 13*l, 156.0, -22*l], [-13*l, -3*l*l, -22*l, 4*l*l]]
    let ge = [[36.0, 3*l, -36.0, 3*l], [3*l, 4*l*l, -3*l, -l*l], [-36.0, -3*l, 36.0, -3*l], [3*l, -l*l, -3*l, 4*l*l]]
    let x0 = e.float*l
    # element axial force per unit w^2: N(x) = rho A (L^2 - x^2)/2; integrate exactly with 3-pt Gauss on Hermite slopes
    var gx = zeros(4, 4)
    var fe = newSeq[float](4)
    let gp = [-sqrt(3.0/5.0), 0.0, sqrt(3.0/5.0)]
    let gw = [5.0/9.0, 8.0/9.0, 5.0/9.0]
    for k in 0..2:
      let xi = (gp[k] + 1)/2
      let x = x0 + xi*l
      let N = rho*A*(L*L - x*x)/2
      # Hermite derivatives d/dx
      let dN = [(-6*xi + 6*xi*xi)/l, 1 - 4*xi + 3*xi*xi, (6*xi - 6*xi*xi)/l, -2*xi + 3*xi*xi]
      let Nn = [1 - 3*xi*xi + 2*xi*xi*xi, l*(xi - 2*xi*xi + xi*xi*xi), 3*xi*xi - 2*xi*xi*xi, l*(-xi*xi + xi*xi*xi)]
      for a in 0..3:
        fe[a] += gw[k]*(l/2)*(-rho*A*x)*Nn[a]
        for b in 0..3: gx[a][b] += gw[k]*(l/2)*N*dN[a]*dN[b]
    discard ge
    let idx = [2*e-2, 2*e-1, 2*e, 2*e+1]
    for a in 0..3:
      if idx[a] < 0: continue
      f[idx[a]] += fe[a]
      for b in 0..3:
        if idx[b] < 0: continue
        K[idx[a]][idx[b]] += E*I/(l*l*l)*ke[a][b]
        M[idx[a]][idx[b]] += rho*A*l/420*me[a][b]
        G[idx[a]][idx[b]] += gx[a][b]
  (K, M, G, f)

proc ffr(ne, nm: int; stiffen: bool; dt: float; tEnd: float; outEvery: float): seq[(float, float)] =
  let (K, M, G, f) = buildFE(ne)
  let n = K.len
  let Lc = cholesky(M)
  # Linv
  var Li = zeros(n, n)
  for c in 0..<n:
    for i in 0..<n:
      var s = (if i == c: 1.0 else: 0.0)
      for k in 0..<i: s -= Lc[i][k]*Li[k][c]
      Li[i][c] = s / Lc[i][i]
  var S = zeros(n, n)
  for i in 0..<n:
    for j in 0..<n:
      var s = 0.0
      for a in 0..<n:
        for b in 0..<n: s += Li[i][a]*K[a][b]*Li[j][b]
      S[i][j] = s
  let (w, V) = jacobiEig(S)
  var order = newSeq[int](n)
  for i in 0..<n: order[i] = i
  for i in 0..<n:
    for j in i+1..<n:
      if w[order[j]] < w[order[i]]: swap(order[i], order[j])
  # modes phi = L^-T y (mass-normalised)
  var Phi = zeros(n, nm)
  for m in 0..<nm:
    for i in 0..<n:
      var s = 0.0
      for k in 0..<n: s += Li[k][i]*V[k][order[m]]
      Phi[i][m] = s
  if ne == 10 and nm == 3 and not stiffen:
    for m in 0..<nm: echo &"  mode {m}: omega = {sqrt(w[order[m]]):.6f} rad/s"
  # modal matrices
  var km, gm, mm = zeros(nm, nm)
  var fm = newSeq[float](nm)
  for a in 0..<nm:
    for i in 0..<n: fm[a] += Phi[i][a]*f[i]
    for b in 0..<nm:
      var sk, sg, sm = 0.0
      for i in 0..<n:
        for j in 0..<n:
          sk += Phi[i][a]*K[i][j]*Phi[j][b]; sg += Phi[i][a]*G[i][j]*Phi[j][b]; sm += Phi[i][a]*M[i][j]*Phi[j][b]
      km[a][b] = sk; gm[a][b] = sg; mm[a][b] = sm
  # Newmark average acceleration on  mm q'' + (km + w^2 (gm - mm)) q = thdd * fm
  var q, qd, qdd = newSeq[float](nm)
  var t = 0.0
  var next = 0.0
  proc solve(Am: Mat; b: seq[float]): seq[float] =
    var a = Am
    var x = b
    let k = x.len
    for i in 0..<k:
      var p = i
      for r in i+1..<k:
        if abs(a[r][i]) > abs(a[p][i]): p = r
      swap(a[i], a[p]); swap(x[i], x[p])
      for r in i+1..<k:
        let fct = a[r][i]/a[i][i]
        for c in i..<k: a[r][c] -= fct*a[i][c]
        x[r] -= fct*x[i]
    for i in countdown(k-1, 0):
      for c in i+1..<k: x[i] -= a[i][c]*x[c]
      x[i] /= a[i][i]
    x
  proc stiff(t: float): Mat =
    let (_, td, _) = theta(t)
    result = zeros(nm, nm)
    for a in 0..<nm:
      for b in 0..<nm:
        result[a][b] = km[a][b] + td*td*((if stiffen: gm[a][b] else: 0.0) - mm[a][b])
  block:
    let (_, _, tdd) = theta(0)
    var rhs = newSeq[float](nm)
    for a in 0..<nm: rhs[a] = tdd*fm[a]
    qdd = solve(mm, rhs)
  while t <= tEnd + 1e-12:
    if t >= next - 1e-12:
      var tip = 0.0
      for m in 0..<nm: tip += Phi[n-2][m]*q[m]
      result.add((t, tip))
      next += outEvery
    let t1 = t + dt
    let Kt = stiff(t1)
    let (_, _, tdd1) = theta(t1)
    var Aeff = zeros(nm, nm)
    var rhs = newSeq[float](nm)
    for a in 0..<nm:
      for b in 0..<nm:
        Aeff[a][b] = Kt[a][b] + 4/(dt*dt)*mm[a][b]
      rhs[a] = tdd1*fm[a]
      for b in 0..<nm:
        rhs[a] += mm[a][b]*(4/(dt*dt)*q[b] + 4/dt*qd[b] + qdd[b])
    let q1 = solve(Aeff, rhs)
    var qdd1, qd1 = newSeq[float](nm)
    for a in 0..<nm:
      qdd1[a] = 4/(dt*dt)*(q1[a] - q[a]) - 4/dt*qd[a] - qdd[a]
      qd1[a] = qd[a] + dt/2*(qdd[a] + qdd1[a])
    q = q1; qd = qd1; qdd = qdd1; t = t1

# ---------- independent reference: planar discrete elastica chain, inertial frame ----------
var fixtureSampling = false

proc chain(ns: int; dt: float; tEnd: float; outEvery: float): seq[(float, float)] =
  let le = L / ns.float
  let m = rho*A*le
  let ka = E*A/le
  let kb = E*I/le
  var x, y, vx, vy, fx, fy = newSeq[float](ns+1)
  for i in 0..ns: x[i] = i.float*le
  var t = 0.0
  var next = 0.0
  var step = 0
  var nextSample = 0
  while t <= tEnd + 1e-12 and (not fixtureSampling or step <= int(round(20.0/dt))):
    let (th, thd, _) = theta(t)
    # clamp: nodes 0 and 1 prescribed
    x[0] = 0; y[0] = 0; x[1] = le*cos(th); y[1] = le*sin(th)
    vx[1] = -le*sin(th)*thd; vy[1] = le*cos(th)*thd
    let sampleNow = if fixtureSampling: step == nextSample * int(round(outEvery/dt)) else: t >= next - 1e-12
    if sampleNow:
      let tip = -sin(th)*x[ns] + cos(th)*y[ns]
      result.add((t, tip))
      next += outEvery
      inc nextSample
    for i in 0..ns: fx[i] = 0; fy[i] = 0
    for i in 0..<ns:
      let dx = x[i+1]-x[i]; let dy = y[i+1]-y[i]
      let ll = sqrt(dx*dx+dy*dy)
      let fs = ka*(ll - le)/ll
      fx[i] += fs*dx; fy[i] += fs*dy; fx[i+1] -= fs*dx; fy[i+1] -= fs*dy
    for i in 1..<ns:
      let ax = x[i]-x[i-1]; let ay = y[i]-y[i-1]
      let bx = x[i+1]-x[i]; let by = y[i+1]-y[i]
      let phi = arctan2(ax*by - ay*bx, ax*bx + ay*by)
      let a2 = ax*ax+ay*ay; let b2 = bx*bx+by*by
      # dphi/d(b) = (-by, bx)/b2 ; dphi/d(a) = -(-ay, ax)/a2
      let gbx = -by/b2; let gby = bx/b2
      let gax = ay/a2; let gay = -ax/a2
      let c = -kb*phi
      # b = x[i+1]-x[i], a = x[i]-x[i-1]
      fx[i+1] += c*gbx; fy[i+1] += c*gby
      fx[i] -= c*gbx; fy[i] -= c*gby
      fx[i] += c*gax; fy[i] += c*gay
      fx[i-1] -= c*gax; fy[i-1] -= c*gay
    for i in 2..ns:
      vx[i] += dt*fx[i]/m; vy[i] += dt*fy[i]/m
      x[i] += dt*vx[i]; y[i] += dt*vy[i]
    t += dt
    inc step

let mode = if paramCount() > 0: paramStr(1) else: "all"
if mode == "fixture-part":
  fixtureSampling = true
  let fine = paramStr(2) == "200"
  # A tiny extension captures the final sample despite accumulated time roundoff.
  let c = if fine: chain(200, 2e-6, 20.000001, 0.5) else: chain(100, 4e-6, 20.000002, 0.5)
  var lines: seq[string]
  for item in c: lines.add $item[1]
  writeFile(paramStr(3), lines.join($chr(10)))
  quit(0)
if mode == "fixture":
  # Independent reference fixture: chain(100, 4e-6) and chain(200, 2e-6), 0..20 s.
  let path = if paramCount() > 1: paramStr(2) else: "tests/fixtures/kane_spinup_chain_ref.csv"
  let tmp1 = path & ".part100"
  let tmp2 = path & ".part200"
  let self = getAppFilename()
  var p1 = startProcess(self, args = ["fixture-part", "100", tmp1], options = {poParentStreams})
  var p2 = startProcess(self, args = ["fixture-part", "200", tmp2], options = {poParentStreams})
  let e1 = p1.waitForExit()
  let e2 = p2.waitForExit()
  p1.close(); p2.close()
  doAssert e1 == 0 and e2 == 0
  var c1, c2: seq[(float, float)]
  for line in readFile(tmp1).splitLines():
    if line.len > 0: c1.add((c1.len.float*0.5, parseFloat(line)))
  for line in readFile(tmp2).splitLines():
    if line.len > 0: c2.add((c2.len.float*0.5, parseFloat(line)))
  removeFile(tmp1); removeFile(tmp2)
  doAssert c1.len == 41 and c2.len == 41
  var csv = "# Generator: nim c -d:release -o:/tmp/ffr_spinup_probe vault/prototypes/ffr_spinup_probe.nim && /tmp/ffr_spinup_probe fixture tests/fixtures/kane_spinup_chain_ref.csv" & chr(10)
  csv.add "# Independent planar elastica chain; dt=4e-6 s (100 segments), dt=2e-6 s (200 segments); extrapolated = 2*chain200 - chain100; metres." & chr(10)
  csv.add "t,chain100,chain200,extrapolated" & chr(10)
  for k in 0 ..< c1.len:
    let a = c1[k][1]
    let b = c2[k][1]
    csv.add $(k.float * 0.5) & "," & $a & "," & $b & "," & $(2.0*b - a) & chr(10)
  writeFile(path, csv)
  quit(0)
let tEnd = 20.0
let outE = 0.5
echo "FE cantilever check (ne=10):"
discard ffr(10, 3, false, 1e-3, 0.0, 1.0)
let wa = sqrt(E*I/(rho*A*L*L*L*L))
echo &"  analytic EB omega1..3 = {1.875104069^2*wa:.6f} {4.694091133^2*wa:.6f} {7.854757438^2*wa:.6f} (betaL roots, to re-derive)"
let lin = ffr(10, 3, false, 1e-3, tEnd, outE)
let stf = ffr(10, 3, true, 1e-3, tEnd, outE)
let stf6 = ffr(20, 6, true, 1e-3, tEnd, outE)
let refc = if mode == "noref": newSeq[(float,float)]() else: chain(100, 4e-6, tEnd, outE)
echo "t  linearFFR  stiffFFR(10el,3m)  stiffFFR(20el,6m)  chainRef(100)"
for k in 0..<stf.len:
  let r = if k < refc.len: refc[k][1] else: NaN
  echo &"{stf[k][0]:5.1f} {lin[k][1]:12.5f} {stf[k][1]:10.5f} {stf6[k][1]:10.5f} {r:10.5f}"
