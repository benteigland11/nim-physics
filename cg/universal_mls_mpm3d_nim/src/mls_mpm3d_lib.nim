## Generic 3D Moving Least Squares Material Point Method (MLS-MPM) continuum solver
## and zero-allocation exact signed 3x3 SVD, parameterized over `T: SomeFloat`.
##
## Features:
## - Self-contained `MpmVec3[T]`, `MpmMat3[T]`, `MpmQuat[T]` math primitives
## - Exact signed 3x3 SVD (`det(U) == det(V) == +1`, `S.x >= S.y >= |S.z|`) with zero heap allocations
## - Four elastoplastic constitutive models:
##   - `mmkElastic`: fixed-corotated elasticity
##   - `mmkSnow`: Stomakhin singular-value clamping + exponential hardening
##   - `mmkSand`: Klár Drucker-Prager granular plasticity (Hencky logarithmic strain)
##   - `mmkVonMises`: associative J2 Von Mises metal plasticity
## - 1-SVD-per-step architecture: post-G2P yield projection caches `particleTau` for next P2G
## - Timestamped dense background grid with pre-allocated `activeNodes` (zero steady-state allocations)
## - Split-phase API (`p2gAndGridGravity`, `applyDomainBoundaries`, `g2pAndUpdateStress`) for external two-way coupling
## - v1.1.0: `resetGridStamps` for snapshot/rollback restore, opt-in `snapCount` for `addParticleBox`

import std/math
import std/fenv

type
  MpmVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  MpmMat3*[T: SomeFloat] = object
    ## Column-major 3x3 matrix (`c0`, `c1`, `c2` are columns 0, 1, 2).
    c0*, c1*, c2*: MpmVec3[T]

  MpmQuat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  MpmMaterialKind* = enum
    mmkElastic
    mmkSnow
    mmkSand
    mmkVonMises

  MpmMaterial*[T: SomeFloat] = object
    kind*: MpmMaterialKind
    mu0*, lam0*: T
    thetaC*, thetaS*, xi*: T
    alphaDP*: T
    sigmaY*: T

  MpmParticle*[T: SomeFloat] = object
    pos*, vel*: MpmVec3[T]
    C*, F*: MpmMat3[T]
    mass*, vol0*, Jp*: T
    matIdx*: int32

  MpmConfig*[T: SomeFloat] = object
    nx*, ny*, nz*: int32
    origin*: MpmVec3[T]
    h*: T
    gravity*: MpmVec3[T]
    cflFactor*: T
    minSubstepDt*: T
    maxSubsteps*: int32
    wallFriction*: T
    wallRestitution*: T
    boundaryPad*: int32
    couplingSweeps*: int32
    collisionMask*: uint32

  MpmCore*[T: SomeFloat] = object
    cfg*: MpmConfig[T]
    invH*: T
    materials*: seq[MpmMaterial[T]]
    particles*: seq[MpmParticle[T]]
    particleTau*: seq[MpmMat3[T]]
    tauDirty*: bool
    gridM*: seq[T]
    gridP*: seq[MpmVec3[T]]
    gridV*: seq[MpmVec3[T]]
    nodeStamp*: seq[uint32]
    activeNodes*: seq[int32]
    stepStamp*: uint32

# --- Self-contained 3D math primitives ---

func mpmVec3*[T: SomeFloat](x, y, z: T): MpmVec3[T] {.inline.} =
  MpmVec3[T](x: x, y: y, z: z)

func zeroMpmVec3*[T: SomeFloat](): MpmVec3[T] {.inline.} =
  MpmVec3[T](x: T(0), y: T(0), z: T(0))

func mpmQuat*[T: SomeFloat](x, y, z, w: T): MpmQuat[T] {.inline.} =
  MpmQuat[T](x: x, y: y, z: z, w: w)

func identityMpmQuat*[T: SomeFloat](): MpmQuat[T] {.inline.} =
  MpmQuat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func mpmMat3Cols*[T: SomeFloat](c0, c1, c2: MpmVec3[T]): MpmMat3[T] {.inline.} =
  MpmMat3[T](c0: c0, c1: c1, c2: c2)

func zeroMpmMat3*[T: SomeFloat](): MpmMat3[T] {.inline.} =
  MpmMat3[T](c0: zeroMpmVec3[T](), c1: zeroMpmVec3[T](), c2: zeroMpmVec3[T]())

func identityMpmMat3*[T: SomeFloat](): MpmMat3[T] {.inline.} =
  MpmMat3[T](
    c0: mpmVec3(T(1), T(0), T(0)),
    c1: mpmVec3(T(0), T(1), T(0)),
    c2: mpmVec3(T(0), T(0), T(1)),
  )

func mpmMat3Diag*[T: SomeFloat](d: MpmVec3[T]): MpmMat3[T] {.inline.} =
  MpmMat3[T](
    c0: mpmVec3(d.x, T(0), T(0)),
    c1: mpmVec3(T(0), d.y, T(0)),
    c2: mpmVec3(T(0), T(0), d.z),
  )

func `+`*[T: SomeFloat](a, b: MpmVec3[T]): MpmVec3[T] {.inline.} =
  mpmVec3(a.x + b.x, a.y + b.y, a.z + b.z)

func `-`*[T: SomeFloat](a, b: MpmVec3[T]): MpmVec3[T] {.inline.} =
  mpmVec3(a.x - b.x, a.y - b.y, a.z - b.z)

func `-`*[T: SomeFloat](a: MpmVec3[T]): MpmVec3[T] {.inline.} =
  mpmVec3(-a.x, -a.y, -a.z)

func `*`*[T: SomeFloat](a: MpmVec3[T]; s: T): MpmVec3[T] {.inline.} =
  mpmVec3(a.x * s, a.y * s, a.z * s)

func `*`*[T: SomeFloat](s: T; a: MpmVec3[T]): MpmVec3[T] {.inline.} =
  mpmVec3(a.x * s, a.y * s, a.z * s)

func dot*[T: SomeFloat](a, b: MpmVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: MpmVec3[T]): MpmVec3[T] {.inline.} =
  mpmVec3(
    a.y * b.z - a.z * b.y,
    a.z * b.x - a.x * b.z,
    a.x * b.y - a.y * b.x,
  )

func lengthSq*[T: SomeFloat](a: MpmVec3[T]): T {.inline.} =
  a.x * a.x + a.y * a.y + a.z * a.z

func length*[T: SomeFloat](a: MpmVec3[T]): T {.inline.} =
  sqrt(a.x * a.x + a.y * a.y + a.z * a.z)

func `+`*[T: SomeFloat](a, b: MpmMat3[T]): MpmMat3[T] {.inline.} =
  mpmMat3Cols(a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2)

func `-`*[T: SomeFloat](a, b: MpmMat3[T]): MpmMat3[T] {.inline.} =
  mpmMat3Cols(a.c0 - b.c0, a.c1 - b.c1, a.c2 - b.c2)

func `*`*[T: SomeFloat](a: MpmMat3[T]; s: T): MpmMat3[T] {.inline.} =
  mpmMat3Cols(a.c0 * s, a.c1 * s, a.c2 * s)

func `*`*[T: SomeFloat](m: MpmMat3[T]; v: MpmVec3[T]): MpmVec3[T] {.inline.} =
  mpmVec3(
    m.c0.x * v.x + m.c1.x * v.y + m.c2.x * v.z,
    m.c0.y * v.x + m.c1.y * v.y + m.c2.y * v.z,
    m.c0.z * v.x + m.c1.z * v.y + m.c2.z * v.z,
  )

func `*`*[T: SomeFloat](a, b: MpmMat3[T]): MpmMat3[T] {.inline.} =
  mpmMat3Cols(a * b.c0, a * b.c1, a * b.c2)

func transpose*[T: SomeFloat](m: MpmMat3[T]): MpmMat3[T] {.inline.} =
  mpmMat3Cols(
    mpmVec3(m.c0.x, m.c1.x, m.c2.x),
    mpmVec3(m.c0.y, m.c1.y, m.c2.y),
    mpmVec3(m.c0.z, m.c1.z, m.c2.z),
  )

func determinant*[T: SomeFloat](m: MpmMat3[T]): T {.inline.} =
  dot(m.c0, cross(m.c1, m.c2))

# --- Zero-allocation exact signed 3x3 SVD ---

func givensCS[T: SomeFloat](a, b: T): (T, T) {.inline.} =
  if b == T(0): return (T(1), T(0))
  if a == T(0): return (T(0), (if b >= T(0): T(1) else: T(-1)))
  let h = hypot(a, b)
  (a / h, b / h)

func signedSvd3*[T: SomeFloat](F: MpmMat3[T]): tuple[U: MpmMat3[T], S: MpmVec3[T], V: MpmMat3[T]] =
  ## Exact signed 3x3 SVD: `F = U * diag(S) * V^T` with `det(U) = det(V) = +1`
  ## and `S.x >= S.y >= |S.z|`. Uses stack arrays and template helpers for zero heap allocations.
  var fc: array[3, array[3, T]]
  fc[0] = [F.c0.x, F.c0.y, F.c0.z]
  fc[1] = [F.c1.x, F.c1.y, F.c1.z]
  fc[2] = [F.c2.x, F.c2.y, F.c2.z]

  var maxAbs = T(0)
  for j in 0..2:
    for i in 0..2:
      let a = abs(fc[j][i])
      if a > maxAbs: maxAbs = a
  if maxAbs == T(0):
    return (identityMpmMat3[T](), zeroMpmVec3[T](), identityMpmMat3[T]())
  let invS = T(1) / maxAbs
  var fs: array[3, array[3, T]]
  for j in 0..2:
    for i in 0..2:
      fs[j][i] = fc[j][i] * invS

  # Symmetric Jacobi eigendecomposition of A = fs^T * fs
  var A: array[3, array[3, T]]
  for j in 0..2:
    for i in 0..2:
      A[j][i] = fs[i][0] * fs[j][0] + fs[i][1] * fs[j][1] + fs[i][2] * fs[j][2]
  var V: array[3, array[3, T]]
  V[0][0] = T(1); V[1][1] = T(1); V[2][2] = T(1)

  let eps = when T is float32: T(1e-7) else: T(1e-15)
  const pairs = [(0, 1), (0, 2), (1, 2)]
  for sweep in 0..<12:
    var maxOff = T(0)
    for (p, q) in pairs:
      let apq = A[q][p]
      if abs(apq) > maxOff: maxOff = abs(apq)
      if abs(apq) <= eps: continue
      let app = A[p][p]
      let aqq = A[q][q]
      let tau = (aqq - app) / (T(2) * apq)
      let t =
        if tau >= T(0): T(1) / (tau + sqrt(T(1) + tau * tau))
        else: -T(1) / (-tau + sqrt(T(1) + tau * tau))
      let c = T(1) / sqrt(T(1) + t * t)
      let s = t * c
      A[p][p] = c * c * app - T(2) * s * c * apq + s * s * aqq
      A[q][q] = s * s * app + T(2) * s * c * apq + c * c * aqq
      A[q][p] = T(0); A[p][q] = T(0)
      let r = 3 - p - q
      let apr = A[r][p]; let aqr = A[r][q]
      let aprNew = c * apr - s * aqr
      let aqrNew = s * apr + c * aqr
      A[r][p] = aprNew; A[p][r] = aprNew
      A[r][q] = aqrNew; A[q][r] = aqrNew
      for i in 0..2:
        let vip = V[p][i]; let viq = V[q][i]
        V[p][i] = c * vip - s * viq
        V[q][i] = s * vip + c * viq
    if maxOff <= eps: break

  # B = fs * V
  var B: array[3, array[3, T]]
  for j in 0..2:
    for i in 0..2:
      B[j][i] = fs[0][i] * V[j][0] + fs[1][i] * V[j][1] + fs[2][i] * V[j][2]

  # Sort columns of B and V by descending norm while keeping det(V) == +1
  var colNorm2: array[3, T]
  for j in 0..2:
    colNorm2[j] = B[j][0] * B[j][0] + B[j][1] * B[j][1] + B[j][2] * B[j][2]

  template swapCols(j1, j2: int) =
    if colNorm2[j1] < colNorm2[j2]:
      swap(colNorm2[j1], colNorm2[j2])
      for i in 0..2:
        let tb = B[j1][i]; B[j1][i] = B[j2][i]; B[j2][i] = -tb
        let tv = V[j1][i]; V[j1][i] = V[j2][i]; V[j2][i] = -tv
  swapCols(0, 1); swapCols(0, 2); swapCols(1, 2)

  # QR of B via left Givens rotations
  var U: array[3, array[3, T]]
  U[0][0] = T(1); U[1][1] = T(1); U[2][2] = T(1)
  template applyLeftGivens(r1, r2, pivotCol: int) =
    let (c, s) = givensCS(B[pivotCol][r1], B[pivotCol][r2])
    for j in 0..2:
      let b1 = B[j][r1]; let b2 = B[j][r2]
      B[j][r1] = c * b1 + s * b2
      B[j][r2] = -s * b1 + c * b2
    for i in 0..2:
      let u1 = U[r1][i]; let u2 = U[r2][i]
      U[r1][i] = c * u1 + s * u2
      U[r2][i] = -s * u1 + c * u2

  applyLeftGivens(0, 1, 0)
  applyLeftGivens(0, 2, 0)
  applyLeftGivens(1, 2, 1)

  var s0 = B[0][0]; var s1 = B[1][1]; var s2 = B[2][2]
  if s0 < T(0):
    s0 = -s0; s2 = -s2
    for i in 0..2: U[0][i] = -U[0][i]; U[2][i] = -U[2][i]
  if s1 < T(0):
    s1 = -s1; s2 = -s2
    for i in 0..2: U[1][i] = -U[1][i]; U[2][i] = -U[2][i]

  # Enforce strict descending magnitude ordering S.x >= S.y >= |S.z|
  template swapSingular(a, b: int; sa, sb: var T) =
    if abs(sa) < abs(sb):
      let tmpS = sa
      sa = sb
      sb = tmpS
      for i in 0..2:
        let tu = U[a][i]; U[a][i] = U[b][i]; U[b][i] = -tu
        let tv = V[a][i]; V[a][i] = V[b][i]; V[b][i] = -tv
  swapSingular(0, 1, s0, s1)
  swapSingular(0, 2, s0, s2)
  swapSingular(1, 2, s1, s2)
  if s0 < T(0):
    s0 = -s0; s2 = -s2
    for i in 0..2: U[0][i] = -U[0][i]; U[2][i] = -U[2][i]
  if s1 < T(0):
    s1 = -s1; s2 = -s2
    for i in 0..2: U[1][i] = -U[1][i]; U[2][i] = -U[2][i]

  var uMat = mpmMat3Cols(
    mpmVec3(U[0][0], U[0][1], U[0][2]),
    mpmVec3(U[1][0], U[1][1], U[1][2]),
    mpmVec3(U[2][0], U[2][1], U[2][2]),
  )
  if determinant(uMat) < T(0):
    s2 = -s2
    uMat = mpmMat3Cols(
      mpmVec3(U[0][0], U[0][1], U[0][2]),
      mpmVec3(U[1][0], U[1][1], U[1][2]),
      mpmVec3(-U[2][0], -U[2][1], -U[2][2]),
    )
  var vMat = mpmMat3Cols(
    mpmVec3(V[0][0], V[0][1], V[0][2]),
    mpmVec3(V[1][0], V[1][1], V[1][2]),
    mpmVec3(V[2][0], V[2][1], V[2][2]),
  )
  if determinant(vMat) < T(0):
    s2 = -s2
    vMat = mpmMat3Cols(
      mpmVec3(V[0][0], V[0][1], V[0][2]),
      mpmVec3(V[1][0], V[1][1], V[1][2]),
      mpmVec3(-V[2][0], -V[2][1], -V[2][2]),
    )
  (uMat, mpmVec3(s0 * maxAbs, s1 * maxAbs, s2 * maxAbs), vMat)

# --- Constitutive material constructors & return-mapping ---

func mpmElastic*[T: SomeFloat](youngModulus, poissonRatio: T): MpmMaterial[T] =
  let mu = youngModulus / (T(2) * (T(1) + poissonRatio))
  let lam = youngModulus * poissonRatio / ((T(1) + poissonRatio) * (T(1) - T(2) * poissonRatio))
  MpmMaterial[T](kind: mmkElastic, mu0: mu, lam0: lam)

func mpmSnow*[T: SomeFloat](
  youngModulus, poissonRatio: T;
  thetaC = T(2.5e-2);
  thetaS = T(7.5e-3);
  xi = T(10)
): MpmMaterial[T] =
  let mu = youngModulus / (T(2) * (T(1) + poissonRatio))
  let lam = youngModulus * poissonRatio / ((T(1) + poissonRatio) * (T(1) - T(2) * poissonRatio))
  MpmMaterial[T](kind: mmkSnow, mu0: mu, lam0: lam, thetaC: thetaC, thetaS: thetaS, xi: xi)

func mpmSand*[T: SomeFloat](youngModulus, poissonRatio, frictionAngleDeg: T): MpmMaterial[T] =
  let mu = youngModulus / (T(2) * (T(1) + poissonRatio))
  let lam = youngModulus * poissonRatio / ((T(1) + poissonRatio) * (T(1) - T(2) * poissonRatio))
  let sinPhi = sin(frictionAngleDeg * T(PI) / T(180))
  let alpha = sqrt(T(2) / T(3)) * (T(2) * sinPhi) / (T(3) - sinPhi)
  MpmMaterial[T](kind: mmkSand, mu0: mu, lam0: lam, alphaDP: alpha)

func mpmVonMises*[T: SomeFloat](youngModulus, poissonRatio, yieldStress: T): MpmMaterial[T] =
  let mu = youngModulus / (T(2) * (T(1) + poissonRatio))
  let lam = youngModulus * poissonRatio / ((T(1) + poissonRatio) * (T(1) - T(2) * poissonRatio))
  MpmMaterial[T](kind: mmkVonMises, mu0: mu, lam0: lam, sigmaY: yieldStress)

func projectAndComputeTau*[T: SomeFloat](p: var MpmParticle[T]; mat: MpmMaterial[T]): MpmMat3[T] =
  ## Projects `p.F` onto the material yield surface (updating `p.F` and `p.Jp`)
  ## and returns the Kirchhoff stress tensor `tau = P * F^T`.
  ##
  ## Note (v1.1.0): this projection is **not idempotent** in floating point for
  ## the plastic models (`mmkSnow`, `mmkSand`, `mmkVonMises`): calling it again on
  ## an already projected particle can change `p.F`, `p.Jp` and the returned tau
  ## by rounding. A snapshot/rollback must therefore restore the cached
  ## `particleTau` and `tauDirty` instead of recomputing them.
  let (U, S, V) = signedSvd3(p.F)
  let Vt = transpose(V)
  case mat.kind
  of mmkElastic:
    let R = U * Vt
    let J = S.x * S.y * S.z
    let term1 = (p.F - R) * transpose(p.F) * (T(2) * mat.mu0)
    let pI = mat.lam0 * (J - T(1)) * J
    result = term1 + mpmMat3Diag(mpmVec3(pI, pI, pI))
  of mmkSnow:
    let lo = T(1) - mat.thetaC
    let hi = T(1) + mat.thetaS
    let s0 = clamp(S.x, lo, hi)
    let s1 = clamp(S.y, lo, hi)
    let s2 = clamp(S.z, lo, hi)
    let detOrig = S.x * S.y * S.z
    let detClamped = s0 * s1 * s2
    if detClamped > T(1e-12):
      p.Jp = clamp(p.Jp * (detOrig / detClamped), T(0.1), T(20))
    p.F = U * mpmMat3Diag(mpmVec3(s0, s1, s2)) * Vt
    let hard = exp(clamp(mat.xi * (T(1) - p.Jp), T(-5), T(5)))
    let mu = mat.mu0 * hard
    let lam = mat.lam0 * hard
    let R = U * Vt
    let J = detClamped
    let term1 = (p.F - R) * transpose(p.F) * (T(2) * mu)
    let pI = lam * (J - T(1)) * J
    result = term1 + mpmMat3Diag(mpmVec3(pI, pI, pI))
  of mmkSand:
    let epsMin = T(1e-5)
    let e0 = ln(max(S.x, epsMin))
    let e1 = ln(max(S.y, epsMin))
    let e2 = ln(max(S.z, epsMin))
    let trE = e0 + e1 + e2
    var ep: MpmVec3[T]
    if trE > T(0):
      ep = zeroMpmVec3[T]()
      p.F = U * Vt
    else:
      let meanE = trE / T(3)
      let d0 = e0 - meanE; let d1 = e1 - meanE; let d2 = e2 - meanE
      let dNorm = sqrt(d0 * d0 + d1 * d1 + d2 * d2)
      let dg = dNorm + ((T(3) * mat.lam0 + T(2) * mat.mu0) / (T(2) * mat.mu0)) * trE * mat.alphaDP
      if dg <= T(0):
        ep = mpmVec3(e0, e1, e2)
        p.F = U * mpmMat3Diag(mpmVec3(max(S.x, epsMin), max(S.y, epsMin), max(S.z, epsMin))) * Vt
      elif dNorm > T(1e-12):
        let scale = T(1) - dg / dNorm
        if scale <= T(0):
          ep = zeroMpmVec3[T]()
          p.F = U * Vt
        else:
          ep = mpmVec3(meanE + d0 * scale, meanE + d1 * scale, meanE + d2 * scale)
          p.F = U * mpmMat3Diag(mpmVec3(exp(ep.x), exp(ep.y), exp(ep.z))) * Vt
      else:
        ep = mpmVec3(e0, e1, e2)
    let trEp = ep.x + ep.y + ep.z
    let tDiag = mpmVec3(
      T(2) * mat.mu0 * ep.x + mat.lam0 * trEp,
      T(2) * mat.mu0 * ep.y + mat.lam0 * trEp,
      T(2) * mat.mu0 * ep.z + mat.lam0 * trEp,
    )
    result = U * mpmMat3Diag(tDiag) * transpose(U)
  of mmkVonMises:
    let epsMin = T(1e-5)
    let e0 = ln(max(S.x, epsMin))
    let e1 = ln(max(S.y, epsMin))
    let e2 = ln(max(S.z, epsMin))
    let trE = e0 + e1 + e2
    let meanE = trE / T(3)
    let d0 = e0 - meanE; let d1 = e1 - meanE; let d2 = e2 - meanE
    let dNorm = sqrt(d0 * d0 + d1 * d1 + d2 * d2)
    let yieldBound = mat.sigmaY / (sqrt(T(6)) * mat.mu0)
    var ep: MpmVec3[T]
    if dNorm > yieldBound and dNorm > T(1e-12):
      let scale = yieldBound / dNorm
      ep = mpmVec3(meanE + d0 * scale, meanE + d1 * scale, meanE + d2 * scale)
      p.F = U * mpmMat3Diag(mpmVec3(exp(ep.x), exp(ep.y), exp(ep.z))) * Vt
    else:
      ep = mpmVec3(e0, e1, e2)
      p.F = U * mpmMat3Diag(mpmVec3(max(S.x, epsMin), max(S.y, epsMin), max(S.z, epsMin))) * Vt
    let trEp = ep.x + ep.y + ep.z
    let tDiag = mpmVec3(
      T(2) * mat.mu0 * ep.x + mat.lam0 * trEp,
      T(2) * mat.mu0 * ep.y + mat.lam0 * trEp,
      T(2) * mat.mu0 * ep.z + mat.lam0 * trEp,
    )
    result = U * mpmMat3Diag(tDiag) * transpose(U)

# --- Core initialization & particle builders ---

func defaultMpmGravity[T: SomeFloat](): MpmVec3[T] {.inline.} =
  mpmVec3(T(0), T(-9.81), T(0))

func defaultMpmConfig*[T: SomeFloat](
  nx = 24'i32; ny = 24'i32; nz = 24'i32;
  h = T(0.05);
  origin = zeroMpmVec3[T]();
  gravity = defaultMpmGravity[T]()
): MpmConfig[T] =
  MpmConfig[T](
    nx: nx, ny: ny, nz: nz,
    origin: origin,
    h: h,
    gravity: gravity,
    cflFactor: T(0.4),
    minSubstepDt: T(1e-5),
    maxSubsteps: 32'i32,
    wallFriction: T(0.5),
    wallRestitution: T(0),
    boundaryPad: 2'i32,
    couplingSweeps: 2'i32,
    collisionMask: high(uint32),
  )

func initMpmCore*[T: SomeFloat](cfg: MpmConfig[T]): MpmCore[T] =
  let total = max(1, int(cfg.nx) * int(cfg.ny) * int(cfg.nz))
  MpmCore[T](
    cfg: cfg,
    invH: T(1) / cfg.h,
    materials: @[],
    particles: @[],
    particleTau: @[],
    tauDirty: true,
    gridM: newSeq[T](total),
    gridP: newSeq[MpmVec3[T]](total),
    gridV: newSeq[MpmVec3[T]](total),
    nodeStamp: newSeq[uint32](total),
    activeNodes: newSeqOfCap[int32](min(total, 8192)),
    stepStamp: 0'u32,
  )

func addMaterial*[T: SomeFloat](core: var MpmCore[T]; mat: MpmMaterial[T]): int32 =
  result = int32(core.materials.len)
  core.materials.add(mat)

func addParticle*[T: SomeFloat](
  core: var MpmCore[T];
  pos, vel: MpmVec3[T];
  mass, vol0: T;
  matIdx: int32
) =
  core.particles.add(MpmParticle[T](
    pos: pos, vel: vel,
    C: zeroMpmMat3[T](), F: identityMpmMat3[T](),
    mass: mass, vol0: vol0, Jp: T(1),
    matIdx: matIdx,
  ))
  core.particleTau.add(zeroMpmMat3[T]())
  core.tauDirty = true

func boxAxisCount[T: SomeFloat](extent, spacing: T; snapCount: bool): int {.inline.} =
  let r = extent / spacing
  if snapCount:
    let rr = round(r)
    if abs(r - rr) <= T(64) * epsilon(T) * max(T(1), r):
      return max(1, int(rr))
  max(1, int(floor(r)))

func addParticleBox*[T: SomeFloat](
  core: var MpmCore[T];
  minCorner, maxCorner, vel: MpmVec3[T];
  density, spacing: T;
  matIdx: int32;
  snapCount = false
): int =
  ## Fills the box with particles on a `spacing` lattice. Per axis the particle
  ## count is `floor((max - min) / spacing)` (at least 1).
  ##
  ## v1.1.0: with `snapCount = true`, a ratio within `64 * epsilon(T) * max(1, r)`
  ## of an integer is rounded to that integer first, so a side that is an exact
  ## integer multiple of `spacing` yields the same count regardless of precision
  ## and box origin (plain `floor` drops one layer when the ratio lands at
  ## e.g. 11.999999). The default `false` keeps the v1.0.0 counts exactly.
  let vol0 = spacing * spacing * spacing
  let mass = density * vol0
  let nx = boxAxisCount(maxCorner.x - minCorner.x, spacing, snapCount)
  let ny = boxAxisCount(maxCorner.y - minCorner.y, spacing, snapCount)
  let nz = boxAxisCount(maxCorner.z - minCorner.z, spacing, snapCount)
  let halfS = spacing * T(0.5)
  var added = 0
  for iz in 0 ..< nz:
    let z = minCorner.z + (T(iz) * spacing + halfS)
    for iy in 0 ..< ny:
      let y = minCorner.y + (T(iy) * spacing + halfS)
      for ix in 0 ..< nx:
        let x = minCorner.x + (T(ix) * spacing + halfS)
        core.addParticle(mpmVec3(x, y, z), vel, mass, vol0, matIdx)
        inc added
  added

func addParticleSphere*[T: SomeFloat](
  core: var MpmCore[T];
  center: MpmVec3[T];
  radius: T;
  vel: MpmVec3[T];
  density, spacing: T;
  matIdx: int32
): int =
  let vol0 = spacing * spacing * spacing
  let mass = density * vol0
  let nSide = max(1, int(ceil((T(2) * radius) / spacing)))
  let start = center - mpmVec3(radius, radius, radius)
  let halfS = spacing * T(0.5)
  let r2 = radius * radius
  var added = 0
  for iz in 0 ..< nSide:
    let z = start.z + T(iz) * spacing + halfS
    let dz = z - center.z
    for iy in 0 ..< nSide:
      let y = start.y + T(iy) * spacing + halfS
      let dy = y - center.y
      for ix in 0 ..< nSide:
        let x = start.x + T(ix) * spacing + halfS
        let dx = x - center.x
        if dx * dx + dy * dy + dz * dz <= r2:
          core.addParticle(mpmVec3(x, y, z), vel, mass, vol0, matIdx)
          inc added
  added

func addParticleCylinder*[T: SomeFloat](
  core: var MpmCore[T];
  baseCenter: MpmVec3[T];
  radius, height: T;
  vel: MpmVec3[T];
  density, spacing: T;
  matIdx: int32
): int =
  let vol0 = spacing * spacing * spacing
  let mass = density * vol0
  let nXZ = max(1, int(ceil((T(2) * radius) / spacing)))
  let nY = max(1, int(floor(height / spacing)))
  let halfS = spacing * T(0.5)
  let r2 = radius * radius
  var added = 0
  for iz in 0 ..< nXZ:
    let z = baseCenter.z - radius + T(iz) * spacing + halfS
    let dz = z - baseCenter.z
    for iy in 0 ..< nY:
      let y = baseCenter.y + T(iy) * spacing + halfS
      for ix in 0 ..< nXZ:
        let x = baseCenter.x - radius + T(ix) * spacing + halfS
        let dx = x - baseCenter.x
        if dx * dx + dz * dz <= r2:
          core.addParticle(mpmVec3(x, y, z), vel, mass, vol0, matIdx)
          inc added
  added

# --- CFL substep calculation & split-phase MLS-MPM stepping ---

func computeCflSubsteps*[T: SomeFloat](core: MpmCore[T]; dt: T): int =
  let cfg = core.cfg
  if core.particles.len == 0 or dt <= T(0) or cfg.cflFactor <= T(0) or cfg.maxSubsteps <= 1'i32:
    return 1
  let eps = when T is float32: T(1e-7) else: T(1e-12)
  var vMax = T(0)
  var cMax = T(0)
  for i in 0 ..< core.particles.len:
    let p = core.particles[i]
    let v = length(p.vel)
    if v > vMax: vMax = v
    let mat = core.materials[int(p.matIdx)]
    let rho = p.mass / max(p.vol0, eps)
    var modScale = T(1)
    if mat.kind == mmkSnow:
      modScale = exp(clamp(mat.xi * (T(1) - p.Jp), T(-5), T(5)))
    let waveSpeed = sqrt(max(T(0), (mat.lam0 + T(2) * mat.mu0) * modScale) / max(rho, eps))
    if waveSpeed > cMax: cMax = waveSpeed
  let speedMax = vMax + cMax
  if speedMax <= eps:
    return 1
  let dtCfl = max(cfg.minSubstepDt, cfg.cflFactor * cfg.h / speedMax)
  if dt <= dtCfl:
    return 1
  clamp(int(ceil(dt / dtCfl)), 1, int(cfg.maxSubsteps))

func p2gAndGridGravity*[T: SomeFloat](core: var MpmCore[T]; dt: T) =
  ## Phase 1: reset active grid via timestamp, fused P2G transfer using cached `particleTau`
  ## (0 SVDs in P2G), and apply grid velocity conversion + gravity.
  let nP = core.particles.len
  if nP == 0: return
  let cfg = core.cfg
  let h = cfg.h
  let invH = core.invH
  let nx = int(cfg.nx); let ny = int(cfg.ny); let nz = int(cfg.nz)

  if core.tauDirty:
    if core.particleTau.len != nP:
      core.particleTau.setLen(nP)
    for i in 0 ..< nP:
      let mIdx = int(core.particles[i].matIdx)
      core.particleTau[i] = projectAndComputeTau(core.particles[i], core.materials[mIdx])
    core.tauDirty = false

  inc core.stepStamp
  if core.stepStamp == 0'u32:
    for i in 0 ..< core.nodeStamp.len: core.nodeStamp[i] = 0'u32
    core.stepStamp = 1'u32
  core.activeNodes.setLen(0)

  let stressScale = -dt * T(4) * invH * invH
  for pIdx in 0 ..< nP:
    let p = core.particles[pIdx]
    let qMat = core.particleTau[pIdx] * (stressScale * p.vol0) + p.C * p.mass
    let gx = (p.pos.x - cfg.origin.x) * invH
    let gy = (p.pos.y - cfg.origin.y) * invH
    let gz = (p.pos.z - cfg.origin.z) * invH
    let bx = clamp(int(floor(gx - T(0.5))), 0, nx - 3)
    let by = clamp(int(floor(gy - T(0.5))), 0, ny - 3)
    let bz = clamp(int(floor(gz - T(0.5))), 0, nz - 3)
    let fx = gx - T(bx); let fy = gy - T(by); let fz = gz - T(bz)
    let wx = [
      T(0.5) * (T(1.5) - fx) * (T(1.5) - fx),
      T(0.75) - (fx - T(1)) * (fx - T(1)),
      T(0.5) * (fx - T(0.5)) * (fx - T(0.5)),
    ]
    let wy = [
      T(0.5) * (T(1.5) - fy) * (T(1.5) - fy),
      T(0.75) - (fy - T(1)) * (fy - T(1)),
      T(0.5) * (fy - T(0.5)) * (fy - T(0.5)),
    ]
    let wz = [
      T(0.5) * (T(1.5) - fz) * (T(1.5) - fz),
      T(0.75) - (fz - T(1)) * (fz - T(1)),
      T(0.5) * (fz - T(0.5)) * (fz - T(0.5)),
    ]
    let pMom = p.vel * p.mass
    for dz in 0..2:
      let iz = bz + dz
      let dposZ = (T(dz) - fz) * h
      for dy in 0..2:
        let iy = by + dy
        let dposY = (T(dy) - fy) * h
        let wzy = wz[dz] * wy[dy]
        let rowOff = (iz * ny + iy) * nx + bx
        for dx in 0..2:
          let w = wzy * wx[dx]
          let idx = rowOff + dx
          let dpos = mpmVec3((T(dx) - fx) * h, dposY, dposZ)
          if core.nodeStamp[idx] != core.stepStamp:
            core.nodeStamp[idx] = core.stepStamp
            core.gridM[idx] = T(0)
            core.gridP[idx] = zeroMpmVec3[T]()
            core.activeNodes.add(int32(idx))
          core.gridM[idx] += w * p.mass
          core.gridP[idx] = core.gridP[idx] + (pMom + qMat * dpos) * w

  for ai in 0 ..< core.activeNodes.len:
    let idx = int(core.activeNodes[ai])
    let m = core.gridM[idx]
    if m > T(0):
      core.gridV[idx] = core.gridP[idx] * (T(1) / m) + cfg.gravity * dt
    else:
      core.gridV[idx] = zeroMpmVec3[T]()

func applyDomainBoundaries*[T: SomeFloat](core: var MpmCore[T]) =
  ## Phase 3: enforce box domain wall restitution and Coulomb friction on active grid nodes.
  let cfg = core.cfg
  let pad = int(cfg.boundaryPad)
  if pad <= 0: return
  let nx = int(cfg.nx); let ny = int(cfg.ny); let nz = int(cfg.nz)
  let epsN = when T is float32: T(1e-7) else: T(1e-14)
  for ai in 0 ..< core.activeNodes.len:
    let idx = int(core.activeNodes[ai])
    let ix = idx mod nx
    let tmp = idx div nx
    let iy = tmp mod ny
    let iz = tmp div ny
    var v = core.gridV[idx]
    template clampWall(cond: bool, nDir: MpmVec3[T]) =
      if cond:
        let vn = dot(v, nDir)
        if vn < T(0):
          let vt = v - nDir * vn
          let vtLen = length(vt)
          var vNew = nDir * (-cfg.wallRestitution * vn)
          if vtLen > epsN:
            let s = max(T(0), T(1) - cfg.wallFriction * (-vn) / vtLen)
            vNew = vNew + vt * s
          v = vNew
    clampWall(ix < pad, mpmVec3(T(1), T(0), T(0)))
    clampWall(ix >= nx - pad, mpmVec3(T(-1), T(0), T(0)))
    clampWall(iy < pad, mpmVec3(T(0), T(1), T(0)))
    clampWall(iy >= ny - pad, mpmVec3(T(0), T(-1), T(0)))
    clampWall(iz < pad, mpmVec3(T(0), T(0), T(1)))
    clampWall(iz >= nz - pad, mpmVec3(T(0), T(0), T(-1)))
    core.gridV[idx] = v

func g2pAndUpdateStress*[T: SomeFloat](core: var MpmCore[T]; dt: T) =
  ## Phase 4: APIC G2P transfer, advection, deformation gradient update, and
  ## 1-SVD/step post-G2P yield-surface projection + `particleTau` cache update.
  let nP = core.particles.len
  if nP == 0: return
  let cfg = core.cfg
  let h = cfg.h
  let invH = core.invH
  let nx = int(cfg.nx); let ny = int(cfg.ny); let nz = int(cfg.nz)
  let pad = max(1, int(cfg.boundaryPad))
  let cScale = T(4) * invH * invH
  let padMinX = cfg.origin.x + T(pad) * h
  let padMaxX = cfg.origin.x + T(nx - 1 - pad) * h
  let padMinY = cfg.origin.y + T(pad) * h
  let padMaxY = cfg.origin.y + T(ny - 1 - pad) * h
  let padMinZ = cfg.origin.z + T(pad) * h
  let padMaxZ = cfg.origin.z + T(nz - 1 - pad) * h

  for pIdx in 0 ..< nP:
    var p = core.particles[pIdx]
    let gx = (p.pos.x - cfg.origin.x) * invH
    let gy = (p.pos.y - cfg.origin.y) * invH
    let gz = (p.pos.z - cfg.origin.z) * invH
    let bx = clamp(int(floor(gx - T(0.5))), 0, nx - 3)
    let by = clamp(int(floor(gy - T(0.5))), 0, ny - 3)
    let bz = clamp(int(floor(gz - T(0.5))), 0, nz - 3)
    let fx = gx - T(bx); let fy = gy - T(by); let fz = gz - T(bz)
    let wx = [
      T(0.5) * (T(1.5) - fx) * (T(1.5) - fx),
      T(0.75) - (fx - T(1)) * (fx - T(1)),
      T(0.5) * (fx - T(0.5)) * (fx - T(0.5)),
    ]
    let wy = [
      T(0.5) * (T(1.5) - fy) * (T(1.5) - fy),
      T(0.75) - (fy - T(1)) * (fy - T(1)),
      T(0.5) * (fy - T(0.5)) * (fy - T(0.5)),
    ]
    let wz = [
      T(0.5) * (T(1.5) - fz) * (T(1.5) - fz),
      T(0.75) - (fz - T(1)) * (fz - T(1)),
      T(0.5) * (fz - T(0.5)) * (fz - T(0.5)),
    ]

    var newV = zeroMpmVec3[T]()
    var c0 = zeroMpmVec3[T]()
    var c1 = zeroMpmVec3[T]()
    var c2 = zeroMpmVec3[T]()
    for dz in 0..2:
      let iz = bz + dz
      let dposZ = (T(dz) - fz) * h
      for dy in 0..2:
        let iy = by + dy
        let dposY = (T(dy) - fy) * h
        let wzy = wz[dz] * wy[dy]
        let rowOff = (iz * ny + iy) * nx + bx
        for dx in 0..2:
          let w = wzy * wx[dx]
          let gv = core.gridV[rowOff + dx]
          newV = newV + gv * w
          let dposX = (T(dx) - fx) * h
          let wv = gv * w
          c0 = c0 + wv * dposX
          c1 = c1 + wv * dposY
          c2 = c2 + wv * dposZ

    p.vel = newV
    p.C = mpmMat3Cols(c0 * cScale, c1 * cScale, c2 * cScale)
    p.pos = mpmVec3(
      clamp(p.pos.x + dt * p.vel.x, padMinX, padMaxX),
      clamp(p.pos.y + dt * p.vel.y, padMinY, padMaxY),
      clamp(p.pos.z + dt * p.vel.z, padMinZ, padMaxZ),
    )
    p.F = (identityMpmMat3[T]() + p.C * dt) * p.F
    core.particleTau[pIdx] = projectAndComputeTau(p, core.materials[int(p.matIdx)])
    core.particles[pIdx] = p

proc resetGridStamps*[T: SomeFloat](core: var MpmCore[T]) =
  ## Zero-fills `nodeStamp` and clears `activeNodes` (v1.1.0).
  ##
  ## Required after any external restore of `stepStamp` (snapshot load or
  ## in-place rollback): the timestamped grid treats a node whose `nodeStamp`
  ## equals the current `stepStamp` as already cleared in this substep, so stale
  ## stamps from a later step can alias the restored stamp and leak leftover
  ## mass and momentum into that node. Zeroed stamps make any restored
  ## `stepStamp` safe. Grid mass/momentum buffers are rebuilt by P2G and are not
  ## touched here.
  for i in 0 ..< core.nodeStamp.len:
    core.nodeStamp[i] = 0'u32
  core.activeNodes.setLen(0)

func stepMpmCore*[T: SomeFloat](core: var MpmCore[T]; dt: T) =
  ## Standalone full MLS-MPM step with automatic CFL substepping.
  let nSub = computeCflSubsteps(core, dt)
  let dtSub = dt / T(nSub)
  for _ in 0 ..< nSub:
    p2gAndGridGravity(core, dtSub)
    applyDomainBoundaries(core)
    g2pAndUpdateStress(core, dtSub)

# --- Diagnostics: momentum & kinetic energy ---

func totalMpmMomentum*[T: SomeFloat](core: MpmCore[T]): tuple[linMom, angMom: MpmVec3[T]] =
  let h = core.cfg.h
  let dCoeff = h * h * T(0.25)
  var linMom = zeroMpmVec3[T]()
  var angMom = zeroMpmVec3[T]()
  for i in 0 ..< core.particles.len:
    let p = core.particles[i]
    let mv = p.vel * p.mass
    linMom = linMom + mv
    let spin = mpmVec3(
      p.C.c1.z - p.C.c2.y,
      p.C.c2.x - p.C.c0.z,
      p.C.c0.y - p.C.c1.x,
    ) * (p.mass * dCoeff)
    angMom = angMom + cross(p.pos, mv) + spin
  (linMom, angMom)

func totalMpmKineticEnergy*[T: SomeFloat](core: MpmCore[T]): T =
  var ke = T(0)
  for i in 0 ..< core.particles.len:
    let p = core.particles[i]
    ke += T(0.5) * p.mass * lengthSq(p.vel)
  ke
