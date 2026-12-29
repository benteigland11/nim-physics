## Cycle 261 probe: quasi-2D lid-driven cavity (MAC grid, MacCormack + RK2 backtrace, explicit viscosity, CG projection)
## vs Ghia, Ghia & Shin 1982 (JCP 48:387-411) Table I/II, Re = 100. 2D slice of the planned 3D layer (w = 0, periodic z).
import std/[math, strformat, monotimes, times]
const ghiaUy = [0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5000, 0.4531, 0.2813, 0.1719, 0.1016, 0.0703, 0.0625, 0.0547]
const ghiaU  = [0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641, -0.20581, -0.21090, -0.15662, -0.10150, -0.06434, -0.04775, -0.04192, -0.03717]
const ghiaVx = [0.9688, 0.9609, 0.9531, 0.9453, 0.9063, 0.8594, 0.8047, 0.5000, 0.2344, 0.2266, 0.1563, 0.0938, 0.0781, 0.0703, 0.0625]
const ghiaV  = [-0.05906, -0.07391, -0.08864, -0.10313, -0.16914, -0.22445, -0.24533, 0.05454, 0.17527, 0.17507, 0.16077, 0.12317, 0.10890, 0.10091, 0.09233]
proc run(n: int, mac: bool, cfl: float) =
  let h = 1.0/float(n); let U = 1.0; let nu = 0.01   # Re = U L / nu = 100
  # u: (n+1) x (n+2) with ghost rows jj=0 and jj=n+1 ; v: (n+2) x (n+1) with ghost cols ii=0, ii=n+1
  let uw = n+1; let vw = n+2
  var u = newSeq[float](uw*(n+2)); var v = newSeq[float](vw*(n+1))
  template UU(i, jj: int): untyped = u[jj*uw + i]
  template VV(ii, j: int): untyped = v[j*vw + ii]
  proc ghosts(u: var seq[float], v: var seq[float]) =
    for i in 0..n:
      u[0*uw + i] = -u[1*uw + i]                       # bottom no-slip
      u[(n+1)*uw + i] = 2.0*U - u[n*uw + i]            # moving lid
    for j in 0..n:
      v[j*vw + 0] = -v[j*vw + 1]
      v[j*vw + n+1] = -v[j*vw + n]
  proc samp(f: seq[float], w, rows: int, fx, fy: float): float =
    let x = clamp(fx, 0.0, float(w-1)); let y = clamp(fy, 0.0, float(rows-1))
    let i0 = min(int(floor(x)), w-2); let j0 = min(int(floor(y)), rows-2)
    let tx = x - float(i0); let ty = y - float(j0)
    (1-tx)*(1-ty)*f[j0*w+i0] + tx*(1-ty)*f[j0*w+i0+1] + (1-tx)*ty*f[(j0+1)*w+i0] + tx*ty*f[(j0+1)*w+i0+1]
  # physical (x,y) -> index space: u: (x/h, y/h + 0.5) ; v: (x/h + 0.5, y/h)
  proc velAt(u, v: seq[float], x, y: float): (float, float) =
    (samp(u, uw, n+2, x/h, y/h + 0.5), samp(v, vw, n+1, x/h + 0.5, y/h))
  proc advectU(src, u, v: seq[float], dt: float, isU: bool, dst: var seq[float]) =
    let (w, rows) = (if isU: (uw, n+2) else: (vw, n+1))
    for jj in 0..<rows:
      for ii in 0..<w:
        let x = (if isU: float(ii)*h else: (float(ii)-0.5)*h)
        let y = (if isU: (float(jj)-0.5)*h else: float(jj)*h)
        let (a, b) = velAt(u, v, x, y)
        let (a2, b2) = velAt(u, v, x - 0.5*dt*a, y - 0.5*dt*b)
        let px = clamp(x - dt*a2, 0.0, 1.0); let py = clamp(y - dt*b2, 0.0, 1.0)
        dst[jj*w+ii] = (if isU: samp(src, uw, n+2, px/h, py/h + 0.5) else: samp(src, vw, n+1, px/h + 0.5, py/h))
  var p = newSeq[float](n*n); var d = newSeq[float](n*n)
  let dt = min(cfl*h/U, 0.2*h*h/nu)
  var t = 0.0; var steps = 0; var change = 1.0; var maxIt = 0; var maxDiv = 0.0
  let t0 = getMonoTime()
  while t < 40.0 and change > 1e-7:
    ghosts(u, v)
    let u0 = u; let v0 = v
    var un = u; var vn = v
    advectU(u0, u0, v0, dt, true, un); advectU(v0, u0, v0, dt, false, vn)
    if mac:
      var ub = u; var vb = v
      advectU(un, u0, v0, -dt, true, ub); advectU(vn, u0, v0, -dt, false, vb)
      for q in 0..<u.len: un[q] = un[q] + 0.5*(u0[q] - ub[q])
      for q in 0..<v.len: vn[q] = vn[q] + 0.5*(v0[q] - vb[q])
    u = un; v = vn
    ghosts(u, v)
    let ua = u; let va = v
    let s = nu*dt/(h*h)
    for jj in 1..n:
      for i in 1..n-1:
        UU(i, jj) = ua[jj*uw+i] + s*(ua[jj*uw+i+1] + ua[jj*uw+i-1] + ua[(jj+1)*uw+i] + ua[(jj-1)*uw+i] - 4*ua[jj*uw+i])
    for j in 1..n-1:
      for ii in 1..n:
        VV(ii, j) = va[j*vw+ii] + s*(va[j*vw+ii+1] + va[j*vw+ii-1] + va[(j+1)*vw+ii] + va[(j-1)*vw+ii] - 4*va[j*vw+ii])
    for i in [0, n]:
      for jj in 0..n+1: UU(i, jj) = 0.0
    for j in [0, n]:
      for ii in 0..n+1: VV(ii, j) = 0.0
    # projection: Neumann Poisson on cells, -L p = -div/dt
    for j in 0..<n:
      for i in 0..<n:
        d[j*n+i] = (UU(i+1, j+1) - UU(i, j+1) + VV(i+1, j+1) - VV(i+1, j))/h
    var b = newSeq[float](n*n); var mean = 0.0
    for q in 0..<n*n: b[q] = -d[q]*h*h/dt; mean += b[q]
    mean /= float(n*n)
    for q in 0..<n*n: b[q] -= mean
    proc A(x: seq[float], y: var seq[float]) =
      for j in 0..<n:
        for i in 0..<n:
          let q = j*n+i; var c = 0.0; var s = 0.0
          if i > 0: c += 1; s += x[q-1]
          if i < n-1: c += 1; s += x[q+1]
          if j > 0: c += 1; s += x[q-n]
          if j < n-1: c += 1; s += x[q+n]
          y[q] = c*x[q] - s
    var x = p; var r = newSeq[float](n*n); var Ap = newSeq[float](n*n)
    A(x, Ap); for q in 0..<n*n: r[q] = b[q] - Ap[q]
    var pp = r; var rr = 0.0; for q in 0..<n*n: rr += r[q]*r[q]
    var bn = 0.0; for q in 0..<n*n: bn += b[q]*b[q]
    bn = sqrt(bn); var it = 0
    while it < 4000 and sqrt(rr) > 1e-10*max(bn, 1e-300):
      A(pp, Ap); var pAp = 0.0; for q in 0..<n*n: pAp += pp[q]*Ap[q]
      let a = rr/pAp
      for q in 0..<n*n: x[q] += a*pp[q]; r[q] -= a*Ap[q]
      var rr2 = 0.0; for q in 0..<n*n: rr2 += r[q]*r[q]
      for q in 0..<n*n: pp[q] = r[q] + (rr2/rr)*pp[q]
      rr = rr2; inc it
    p = x; maxIt = max(maxIt, it)
    let uOld = u
    for j in 0..<n:
      for i in 1..n-1: UU(i, j+1) = UU(i, j+1) - dt*(p[j*n+i] - p[j*n+i-1])/h
    for j in 1..n-1:
      for i in 0..<n: VV(i+1, j) = VV(i+1, j) - dt*(p[j*n+i] - p[(j-1)*n+i])/h
    var md = 0.0
    for j in 0..<n:
      for i in 0..<n: md = max(md, abs((UU(i+1, j+1) - UU(i, j+1) + VV(i+1, j+1) - VV(i+1, j))/h))
    maxDiv = max(maxDiv, md*h)
    change = 0.0
    for q in 0..<u.len: change = max(change, abs(u[q] - uOld[q]))
    change /= dt
    t += dt; inc steps
  ghosts(u, v)
  var eu = 0.0; var worstU = 0.0
  for k in 0..<ghiaUy.len:
    let val = samp(u, uw, n+2, 0.5/h, ghiaUy[k]/h + 0.5)
    eu += (val - ghiaU[k])^2; worstU = max(worstU, abs(val - ghiaU[k]))
  var ev = 0.0; var worstV = 0.0
  for k in 0..<ghiaVx.len:
    let val = samp(v, vw, n+1, ghiaVx[k]/h + 0.5, 0.5/h)
    ev += (val - ghiaV[k])^2; worstV = max(worstV, abs(val - ghiaV[k]))
  var umin = 1e9; var yAt = 0.0
  for jj in 1..n:
    let val = samp(u, uw, n+2, 0.5/h, float(jj))
    if val < umin: umin = val; yAt = (float(jj)-0.5)*h
  let el = (getMonoTime()-t0).inMilliseconds
  echo &"  n={n}^2 {(if mac: \"MacCormack\" else: \"semiLag   \")} CFL {cfl}: t={t:.2f} steps={steps} dU/dt={change:.1e}; u-line RMS {sqrt(eu/float(ghiaUy.len)):.4f} max {worstU:.4f}; v-line RMS {sqrt(ev/float(ghiaVx.len)):.4f} max {worstV:.4f}; u_min {umin:.4f} at y={yAt:.4f} (Ghia -0.21090 at 0.4531); max|div|h {maxDiv:.1e}; max CG it {maxIt}; {el} ms"
for n in [32, 64]:
  for mac in [false, true]:
    run(n, mac, 0.5)
