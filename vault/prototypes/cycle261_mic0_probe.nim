## Cycle 261 probe: CG vs MIC(0)-PCG on the closed-box (all-Neumann) 7-point pressure Poisson, n^3 cells
import std/[math, strformat, monotimes, times, random]
proc solve[T](n: int, useMic: bool, tol: T): (int, float, T) =
  let N = n*n*n
  template id(i, j, k: int): int = (k*n + j)*n + i
  var diag = newSeq[T](N)
  for k in 0..<n:
    for j in 0..<n:
      for i in 0..<n:
        var c = 0
        if i > 0: inc c
        if i < n-1: inc c
        if j > 0: inc c
        if j < n-1: inc c
        if k > 0: inc c
        if k < n-1: inc c
        diag[id(i,j,k)] = T(c)
  proc applyA(x: seq[T], y: var seq[T]) =
    for k in 0..<n:
      for j in 0..<n:
        for i in 0..<n:
          let q = id(i,j,k)
          var s = diag[q]*x[q]
          if i > 0: s -= x[q-1]
          if i < n-1: s -= x[q+1]
          if j > 0: s -= x[q-n]
          if j < n-1: s -= x[q+n]
          if k > 0: s -= x[q-n*n]
          if k < n-1: s -= x[q+n*n]
          y[q] = s
  # MIC(0) (Bridson, Fluid Simulation for Computer Graphics, ch. 5): tau = 0.97, sigma = 0.25
  var precon = newSeq[T](N)
  if useMic:
    let tau = T(0.97); let sigma = T(0.25)
    for k in 0..<n:
      for j in 0..<n:
        for i in 0..<n:
          let q = id(i,j,k)
          var e = diag[q]
          if i > 0:
            let a = T(-1)*precon[q-1]
            e -= a*a + tau*(T(-1)*(T(-1)+T(-1))*precon[q-1]*precon[q-1])
          if j > 0:
            let a = T(-1)*precon[q-n]
            e -= a*a + tau*(T(-1)*(T(-1)+T(-1))*precon[q-n]*precon[q-n])
          if k > 0:
            let a = T(-1)*precon[q-n*n]
            e -= a*a + tau*(T(-1)*(T(-1)+T(-1))*precon[q-n*n]*precon[q-n*n])
          if e < sigma*diag[q]: e = diag[q]
          precon[q] = T(1)/sqrt(e)
  proc applyM(r: seq[T], z: var seq[T]) =
    if not useMic:
      for q in 0..<N: z[q] = r[q]
      return
    var t = newSeq[T](N)
    for k in 0..<n:
      for j in 0..<n:
        for i in 0..<n:
          let q = id(i,j,k)
          var s = r[q]
          if i > 0: s += precon[q-1]*t[q-1]
          if j > 0: s += precon[q-n]*t[q-n]
          if k > 0: s += precon[q-n*n]*t[q-n*n]
          t[q] = s*precon[q]
    for k in countdown(n-1, 0):
      for j in countdown(n-1, 0):
        for i in countdown(n-1, 0):
          let q = id(i,j,k)
          var s = t[q]
          if i < n-1: s += precon[q]*z[q+1]
          if j < n-1: s += precon[q]*z[q+n]
          if k < n-1: s += precon[q]*z[q+n*n]
          z[q] = s*precon[q]
  var rng = initRand(260)
  var b = newSeq[T](N); var mean = T(0)
  for q in 0..<N: b[q] = T(rng.rand(2.0) - 1.0); mean += b[q]
  mean /= T(N); for q in 0..<N: b[q] -= mean
  var x = newSeq[T](N); var r = b; var z = newSeq[T](N); var Ap = newSeq[T](N)
  applyM(r, z)
  var zm = T(0); for q in 0..<N: zm += z[q]
  zm /= T(N); for q in 0..<N: z[q] -= zm
  var p = z
  var rz = T(0); for q in 0..<N: rz += r[q]*z[q]
  var bn = T(0); for q in 0..<N: bn += b[q]*b[q]
  bn = sqrt(bn)
  var it = 0; var rn = bn
  let t0 = getMonoTime()
  while it < 5000 and rn > tol*bn:
    applyA(p, Ap)
    var pAp = T(0); for q in 0..<N: pAp += p[q]*Ap[q]
    let a = rz/pAp
    for q in 0..<N: x[q] += a*p[q]; r[q] -= a*Ap[q]
    rn = T(0); for q in 0..<N: rn += r[q]*r[q]
    rn = sqrt(rn)
    applyM(r, z)
    zm = T(0); for q in 0..<N: zm += z[q]
    zm /= T(N); for q in 0..<N: z[q] -= zm
    var rz2 = T(0); for q in 0..<N: rz2 += r[q]*z[q]
    for q in 0..<N: p[q] = z[q] + (rz2/rz)*p[q]
    rz = rz2; inc it
  # true residual check
  applyA(x, Ap); var tr = T(0); for q in 0..<N: tr += (b[q]-Ap[q])^2
  (it, (getMonoTime()-t0).inMicroseconds.float/1000.0, sqrt(tr)/bn)
for n in [32, 64, 128]:
  for mic in [false, true]:
    let (it, ms, rel) = solve[float64](n, mic, 1e-8)
    echo &"  f64 n={n}^3 {(if mic: \"MIC(0)-PCG\" else: \"CG        \")}: iters {it}, {ms:.0f} ms, true rel residual {rel:.2e}"
for mic in [false, true]:
  let (it, ms, rel) = solve[float32](64, mic, 1e-5'f32)
  echo &"  f32 n=64^3 {(if mic: \"MIC(0)-PCG\" else: \"CG        \")}: iters {it}, {ms:.0f} ms, true rel residual {rel:.2e}"
