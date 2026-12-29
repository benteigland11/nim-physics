## Cycle 260 probe: MAC-grid projection + semi-Lagrangian / MacCormack on 3D periodic Taylor-Green
import std/[math, strformat, monotimes, times, strutils]
const cflStr {.strdefine.} = "0.5"
let cfl = parseFloat(cflStr)
type G[T] = object
  n, nz: int
  h: T
  u, v, w, p, d, tmp1, tmp2, tmp3: seq[T]
proc idx(g: G, i, j, k: int): int {.inline.} =
  let n = g.n; let nz = g.nz
  (((k mod nz) + nz) mod nz) * n * n + (((j mod n) + n) mod n) * n + (((i mod n) + n) mod n)
proc sampleField[T](g: G[T], f: seq[T], x, y, z, ox, oy, oz: T): T =
  let fx = x / g.h - ox; let fy = y / g.h - oy; let fz = z / g.h - oz
  let i0 = int(floor(fx)); let j0 = int(floor(fy)); let k0 = int(floor(fz))
  let tx = fx - T(i0); let ty = fy - T(j0); let tz = fz - T(k0)
  var r = T(0)
  for dk in 0..1:
    for dj in 0..1:
      for di in 0..1:
        let wgt = (if di == 1: tx else: 1-tx) * (if dj == 1: ty else: 1-ty) * (if dk == 1: tz else: 1-tz)
        r += wgt * f[g.idx(i0+di, j0+dj, k0+dk)]
  r
proc vel[T](g: G[T], u, v, w: seq[T], x, y, z: T): (T, T, T) =
  (g.sampleField(u, x, y, z, 0, 0.5, 0.5), g.sampleField(v, x, y, z, 0.5, 0, 0.5), g.sampleField(w, x, y, z, 0.5, 0.5, 0))
proc advectComp[T](g: G[T], src: seq[T], u, v, w: seq[T], ox, oy, oz, dt: T, dst: var seq[T]) =
  for k in 0..<g.nz:
    for j in 0..<g.n:
      for i in 0..<g.n:
        let x = (T(i)+ox)*g.h; let y = (T(j)+oy)*g.h; let z = (T(k)+oz)*g.h
        # RK2 backtrace
        let (a, b, c) = g.vel(u, v, w, x, y, z)
        let (a2, b2, c2) = g.vel(u, v, w, x - T(0.5)*dt*a, y - T(0.5)*dt*b, z - T(0.5)*dt*c)
        dst[g.idx(i,j,k)] = g.sampleField(src, x - dt*a2, y - dt*b2, z - dt*c2, ox, oy, oz)
proc advect[T](g: var G[T], dt: T, mac: bool) =
  let offs = [(T(0), T(0.5), T(0.5)), (T(0.5), T(0), T(0.5)), (T(0.5), T(0.5), T(0))]
  let u0 = g.u; let v0 = g.v; let w0 = g.w
  var outs = [newSeq[T](u0.len), newSeq[T](u0.len), newSeq[T](u0.len)]
  let srcs = [u0, v0, w0]
  for c in 0..2:
    let (ox, oy, oz) = offs[c]
    var fwd = newSeq[T](u0.len)
    g.advectComp(srcs[c], u0, v0, w0, ox, oy, oz, dt, fwd)
    if not mac:
      outs[c] = fwd
    else:
      var back = newSeq[T](u0.len)
      g.advectComp(fwd, u0, v0, w0, ox, oy, oz, -dt, back)
      when defined(bfecc):
        var corr = newSeq[T](fwd.len)
        for q in 0..<fwd.len: corr[q] = srcs[c][q] + T(0.5)*(srcs[c][q] - back[q])
        g.advectComp(corr, u0, v0, w0, ox, oy, oz, dt, outs[c])
      else:
        for q in 0..<fwd.len:
          outs[c][q] = fwd[q] + T(0.5)*(srcs[c][q] - back[q])
      # Selle 2008 clamp: revert to fwd if outside neighbour extrema (cheap proxy: local 6-neighbour range of src)
      for k in 0..<g.nz:
        for j in 0..<g.n:
          for i in 0..<g.n:
            let q = g.idx(i,j,k)
            var lo = srcs[c][q]; var hi = lo
            for (di,dj,dk) in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]:
              let s = srcs[c][g.idx(i+di,j+dj,k+dk)]
              lo = min(lo, s); hi = max(hi, s)
            if outs[c][q] < lo or outs[c][q] > hi: outs[c][q] = fwd[q]
  g.u = outs[0]; g.v = outs[1]; g.w = outs[2]
proc diffuse[T](g: var G[T], nu, dt: T) =
  let s = nu*dt/(g.h*g.h)
  for f in [addr g.u, addr g.v, addr g.w]:
    let o = f[]
    for k in 0..<g.nz:
      for j in 0..<g.n:
        for i in 0..<g.n:
          let q = g.idx(i,j,k)
          f[][q] = o[q] + s*(o[g.idx(i+1,j,k)]+o[g.idx(i-1,j,k)]+o[g.idx(i,j+1,k)]+o[g.idx(i,j-1,k)]+o[g.idx(i,j,k+1)]+o[g.idx(i,j,k-1)] - 6*o[q])
proc divergence[T](g: G[T], d: var seq[T]): T =
  var m = T(0)
  for k in 0..<g.nz:
    for j in 0..<g.n:
      for i in 0..<g.n:
        let q = g.idx(i,j,k)
        d[q] = (g.u[g.idx(i+1,j,k)] - g.u[q] + g.v[g.idx(i,j+1,k)] - g.v[q] + g.w[g.idx(i,j,k+1)] - g.w[q]) / g.h
        m = max(m, abs(d[q]))
  m
proc applyLap[T](g: G[T], x: seq[T], y: var seq[T]) =
  let ih2 = T(1)/(g.h*g.h)
  for k in 0..<g.nz:
    for j in 0..<g.n:
      for i in 0..<g.n:
        let q = g.idx(i,j,k)
        y[q] = -(x[g.idx(i+1,j,k)]+x[g.idx(i-1,j,k)]+x[g.idx(i,j+1,k)]+x[g.idx(i,j-1,k)]+x[g.idx(i,j,k+1)]+x[g.idx(i,j,k-1)] - 6*x[q])*ih2
proc project[T](g: var G[T], dt: T): (int, T) =
  ## solve -Lap p = -div/dt (SPD after mean removal), u -= dt grad p
  let N = g.u.len
  discard g.divergence(g.d)
  var b = newSeq[T](N); var mean = T(0)
  for q in 0..<N: b[q] = -g.d[q]/dt; mean += b[q]
  mean /= T(N)
  for q in 0..<N: b[q] -= mean
  var x = newSeq[T](N); var r = b; var pp = r; var Ap = newSeq[T](N)
  var rr = T(0); for q in 0..<N: rr += r[q]*r[q]
  let bn = sqrt(rr); var it = 0
  let tol = (when T is float32: T(1e-5) else: T(1e-10))
  while it < 2000 and sqrt(rr) > tol*bn:
    g.applyLap(pp, Ap)
    var pAp = T(0); for q in 0..<N: pAp += pp[q]*Ap[q]
    let a = rr/pAp
    for q in 0..<N: x[q] += a*pp[q]; r[q] -= a*Ap[q]
    var rr2 = T(0); for q in 0..<N: rr2 += r[q]*r[q]
    for q in 0..<N: pp[q] = r[q] + (rr2/rr)*pp[q]
    rr = rr2; inc it
  for k in 0..<g.nz:
    for j in 0..<g.n:
      for i in 0..<g.n:
        let q = g.idx(i,j,k)
        g.u[q] -= dt*(x[q] - x[g.idx(i-1,j,k)])/g.h
        g.v[q] -= dt*(x[q] - x[g.idx(i,j-1,k)])/g.h
        g.w[q] -= dt*(x[q] - x[g.idx(i,j,k-1)])/g.h
  (it, g.divergence(g.d))
proc ke[T](g: G[T]): T =
  for q in 0..<g.u.len: result += T(0.5)*(g.u[q]*g.u[q]+g.v[q]*g.v[q]+g.w[q]*g.w[q])
  result *= g.h*g.h*g.h
proc run[T](n: int, mac: bool, nu: T, tEnd: T) =
  var g = G[T](n: n, nz: 4, h: T(2*PI)/T(n))
  let N = n*n*4
  g.u = newSeq[T](N); g.v = newSeq[T](N); g.w = newSeq[T](N); g.d = newSeq[T](N)
  for k in 0..<4:
    for j in 0..<n:
      for i in 0..<n:
        let q = g.idx(i,j,k)
        g.u[q] = sin(T(i)*g.h)*cos((T(j)+0.5)*g.h)
        g.v[q] = -cos((T(i)+0.5)*g.h)*sin(T(j)*g.h)
  let dt = T(cfl)*g.h   # CFL at |u|max = 1
  let e0 = g.ke
  var t = T(0); var maxDiv = T(0); var maxIt = 0
  let t0 = getMonoTime()
  while t < tEnd - T(1e-9):
    let h = min(dt, tEnd - t)
    g.advect(h, mac); g.diffuse(nu, h)
    let (it, dv) = g.project(h)
    maxDiv = max(maxDiv, dv); maxIt = max(maxIt, it)
    t += h
  let el = (getMonoTime() - t0).inMilliseconds
  let rate = -ln(g.ke/e0)/tEnd
  let exact = T(4)*nu
  echo &"  {$T} n={n} {(if mac: \"MacCormack\" else: \"semiLag  \")} nu={nu}: KE rate {rate:.5f} vs exact {exact:.5f} (rel err {abs(rate-exact)/exact:.3e}); max|div|*h {maxDiv*g.h:.2e}; max CG it {maxIt}; {el} ms"
for n in [16, 32, 64]:
  run[float64](n, true, 0.05, 1.0)
