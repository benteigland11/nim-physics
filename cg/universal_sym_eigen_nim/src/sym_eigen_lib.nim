## Dense symmetric generalized eigenproblem K x = lambda M x.
## Diagonally equilibrated Cholesky, reduction to standard form, cyclic Jacobi.
## All computation is float64; requested results are cast once.
import std/[math, algorithm]

type
  CholeskyFactorizer* = proc (a: openArray[float64]; n: int; l: var seq[float64]): bool {.nimcall, noSideEffect, gcsafe.}

  EigenResult*[T: SomeFloat] = object
    n*: int
    count*: int
    values*: seq[T]       ## ascending eigenvalues
    vectors*: seq[T]      ## row-major n x count; vectors^T M vectors = I

func factorDenseCholesky*[T: SomeFloat](A: openArray[T]; n: int; L: var seq[T]): bool =
  ## Lower-triangular Cholesky A = L * L^T (zero-alloc, row-major n x n).
  for i in 0 ..< n * n: L[i] = T(0)
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = A[i * n + j]
      for k in 0 ..< j:
        s -= L[i * n + k] * L[j * n + k]
      if i == j:
        if s <= T(1e-24):
          return false
        L[i * n + j] = sqrt(s)
      else:
        L[i * n + j] = s / L[j * n + j]
  true

func solveDenseCholesky*[T: SomeFloat](
  L: openArray[T]; n: int; rhs: openArray[T]; yBuf, outX: var seq[T]
) =
  for i in 0 ..< n:
    var s = rhs[i]
    for k in 0 ..< i: s -= L[i * n + k] * yBuf[k]
    yBuf[i] = s / L[i * n + i]
  for i in countdown(n - 1, 0):
    var s = yBuf[i]
    for k in i + 1 ..< n: s -= L[k * n + i] * outX[k]
    outX[i] = s / L[i * n + i]

func finiteValue[T: SomeFloat](x: T): bool {.inline.} =
  classify(x) notin {fcNan, fcInf, fcNegInf}

func cyclicJacobi*(a0: openArray[float64]; n: int; tolerance = 1e-30; maxSweeps = 100): tuple[values, vectors: seq[float64]] =
  ## Cyclic Jacobi diagonalization. vectors is row-major; column m is eigenvector m.
  if n < 0 or a0.len != n*n: raise newException(ValueError, "cyclicJacobi: invalid matrix size")
  var a = @a0
  var v = newSeq[float64](n*n)
  for i in 0 ..< n: v[i*n+i] = 1.0
  var converged = false
  for sweep in 0 .. maxSweeps:
    var off, total = 0.0
    for p in 0 ..< n:
      total += a[p*n+p]*a[p*n+p]
      for q in p+1 ..< n: off += 2.0*a[p*n+q]*a[p*n+q]
    if off <= tolerance*(total+off) or off == 0.0:
      converged = true
      break
    if sweep == maxSweeps: break
    for p in 0 ..< n:
      for q in p+1 ..< n:
        let apq = a[p*n+q]
        if apq == 0.0: continue
        let th = (a[q*n+q] - a[p*n+p]) / (2.0*apq)
        let t = (if th >= 0.0: 1.0 else: -1.0) / (abs(th) + sqrt(th*th + 1.0))
        if abs(t) < 1e-18:
          # Negligible rotation: keep the diagonal update below the rounding level.
          let scale = abs(a[p*n+p]) + abs(a[q*n+q])
          if abs(apq) <= 1e-18*scale:
            a[p*n+q] = 0.0
            a[q*n+p] = 0.0
            continue
        let c = 1.0/sqrt(t*t+1.0)
        let s = t*c
        a[p*n+p] -= t*apq
        a[q*n+q] += t*apq
        a[p*n+q] = 0.0
        a[q*n+p] = 0.0
        for k in 0 ..< n:
          if k != p and k != q:
            let akp = a[k*n+p]
            let akq = a[k*n+q]
            let np = c*akp - s*akq
            let nq = s*akp + c*akq
            a[k*n+p] = np
            a[p*n+k] = np
            a[k*n+q] = nq
            a[q*n+k] = nq
          let vkp = v[k*n+p]
          let vkq = v[k*n+q]
          v[k*n+p] = c*vkp - s*vkq
          v[k*n+q] = s*vkp + c*vkq
  if not converged: raise newException(ValueError, "cyclicJacobi: did not converge")
  result.values = newSeq[float64](n)
  for i in 0 ..< n: result.values[i] = a[i*n+i]
  result.vectors = move(v)

func denseGeneralized(k, m: seq[float64]; n: int; factor: CholeskyFactorizer;
                      tolerance: float64; maxSweeps: int): tuple[values, vectors: seq[float64]] =
  var d = newSeq[float64](n)
  for i in 0 ..< n:
    if not (m[i*n+i] > 0.0): raise newException(ValueError, "generalized eigen: mass matrix is not positive definite")
    d[i] = 1.0 / sqrt(m[i*n+i])
  var ms = newSeq[float64](n*n)
  var ks = newSeq[float64](n*n)
  for i in 0 ..< n:
    for j in 0 ..< n:
      ms[i*n+j] = d[i]*m[i*n+j]*d[j]
      ks[i*n+j] = d[i]*k[i*n+j]*d[j]
  var l = newSeq[float64](n*n)
  if not factor(ms, n, l):
    raise newException(ValueError, "generalized eigen: mass matrix is not positive definite")
  # X = L^-1 K
  var x = newSeq[float64](n*n)
  for i in 0 ..< n:
    for c in 0 ..< i:
      let lic = l[i*n+c]
      if lic != 0.0:
        for j in 0 ..< n: x[i*n+j] -= lic*x[c*n+j]
    for j in 0 ..< n: x[i*n+j] += ks[i*n+j]
    let inv = 1.0/l[i*n+i]
    for j in 0 ..< n: x[i*n+j] *= inv
  # A = X L^-T  <=>  L A^T = X^T; A is symmetric.
  var a = newSeq[float64](n*n)
  for i in 0 ..< n:
    for c in 0 ..< i:
      let lic = l[i*n+c]
      if lic != 0.0:
        for j in 0 ..< n: a[i*n+j] -= lic*a[c*n+j]
    for j in 0 ..< n: a[i*n+j] += x[j*n+i]
    let inv = 1.0/l[i*n+i]
    for j in 0 ..< n: a[i*n+j] *= inv
  for i in 0 ..< n:
    for j in i+1 ..< n:
      let avg = 0.5*(a[i*n+j] + a[j*n+i])
      a[i*n+j] = avg
      a[j*n+i] = avg
  var (w, v) = cyclicJacobi(a, n, tolerance, maxSweeps)
  # L^T y = v; phi = D y
  for i in countdown(n-1, 0):
    for c in i+1 ..< n:
      let lci = l[c*n+i]
      if lci != 0.0:
        for j in 0 ..< n: v[i*n+j] -= lci*v[c*n+j]
    let inv = 1.0/l[i*n+i]
    for j in 0 ..< n: v[i*n+j] *= inv
  for i in 0 ..< n:
    for j in 0 ..< n: v[i*n+j] *= d[i]
  (w, v)

func solveGeneralizedEigen*[T: SomeFloat](
  k, m: openArray[T]; n: int; count = 0;
  factor: CholeskyFactorizer = factorDenseCholesky[float64];
  splitComponents = true; tolerance = 1e-30; maxSweeps = 100
): EigenResult[T] =
  ## Solves K x = lambda M x for symmetric K and symmetric positive-definite M.
  ## count = 0 returns every eigenpair; otherwise the lowest `count`.
  ## Exactly uncoupled components are solved separately and merged.
  if n <= 0 or k.len != n*n or m.len != n*n:
    raise newException(ValueError, "generalized eigen: invalid matrix size")
  if count < 0 or count > n:
    raise newException(ValueError, "generalized eigen: invalid mode count")
  var kd = newSeq[float64](n*n)
  var md = newSeq[float64](n*n)
  for i in 0 ..< n*n:
    kd[i] = float64(k[i])
    md[i] = float64(m[i])
    if not finiteValue(kd[i]) or not finiteValue(md[i]):
      raise newException(ValueError, "generalized eigen: non-finite matrix entry")
  for i in 0 ..< n:
    for j in i+1 ..< n:
      let a = kd[i*n+j]
      let b = kd[j*n+i]
      let c = md[i*n+j]
      let e = md[j*n+i]
      if abs(a-b) > 1e-10*max(abs(a), abs(b)) or abs(c-e) > 1e-10*max(abs(c), abs(e)):
        raise newException(ValueError, "generalized eigen: matrices must be symmetric")
      kd[i*n+j] = 0.5*(a+b)
      kd[j*n+i] = kd[i*n+j]
      md[i*n+j] = 0.5*(c+e)
      md[j*n+i] = md[i*n+j]

  var parent = newSeq[int](n)
  for i in 0 ..< n: parent[i] = i
  func root(p: var seq[int]; x: int): int =
    var r = x
    while p[r] != r: r = p[r]
    var y = x
    while p[y] != r:
      let nx = p[y]
      p[y] = r
      y = nx
    r
  for i in 0 ..< n:
    for j in i+1 ..< n:
      if not splitComponents or kd[i*n+j] != 0.0 or md[i*n+j] != 0.0:
        let a = root(parent, i)
        let b = root(parent, j)
        if a < b: parent[b] = a
        elif b < a: parent[a] = b
  var comps: seq[seq[int]] = @[]
  var compOf = newSeq[int](n)
  for i in 0 ..< n: compOf[i] = -1
  for i in 0 ..< n:
    let r = root(parent, i)
    if compOf[r] < 0:
      compOf[r] = comps.len
      comps.add(newSeq[int]())
    comps[compOf[r]].add(i)

  var vals = newSeq[float64](n)
  var vecs = newSeq[float64](n*n)
  var offset = 0
  for comp in comps:
    let nc = comp.len
    var kc = newSeq[float64](nc*nc)
    var mc = newSeq[float64](nc*nc)
    for i in 0 ..< nc:
      for j in 0 ..< nc:
        kc[i*nc+j] = kd[comp[i]*n+comp[j]]
        mc[i*nc+j] = md[comp[i]*n+comp[j]]
    let f = if factor == nil: CholeskyFactorizer(factorDenseCholesky[float64]) else: factor
    let (w, v) = denseGeneralized(kc, mc, nc, f, tolerance, maxSweeps)
    for j in 0 ..< nc:
      vals[offset+j] = w[j]
      for i in 0 ..< nc: vecs[comp[i]*n + offset+j] = v[i*nc+j]
    offset += nc

  var order = newSeq[int](n)
  for i in 0 ..< n: order[i] = i
  order.sort(proc (a, b: int): int =
    result = cmp(vals[a], vals[b])
    if result == 0: result = cmp(a, b))
  let take = if count == 0: n else: count
  result = EigenResult[T](n: n, count: take, values: newSeq[T](take), vectors: newSeq[T](n*take))
  for j in 0 ..< take:
    let src = order[j]
    # Normalize with the original mass and choose a deterministic sign.
    var norm2 = 0.0
    for i in 0 ..< n:
      var mv = 0.0
      for c in 0 ..< n: mv += md[i*n+c]*vecs[c*n+src]
      norm2 += vecs[i*n+src]*mv
    if not (norm2 > 0.0) or not finiteValue(norm2):
      raise newException(ValueError, "generalized eigen: invalid eigenvector")
    var peak = 0
    for i in 1 ..< n:
      if abs(vecs[i*n+src]) > abs(vecs[peak*n+src]): peak = i
    var scale = 1.0 / sqrt(norm2)
    if vecs[peak*n+src] < 0.0: scale = -scale
    result.values[j] = T(vals[src])
    for i in 0 ..< n:
      result.vectors[i*take+j] = T(vecs[i*n+src]*scale)
