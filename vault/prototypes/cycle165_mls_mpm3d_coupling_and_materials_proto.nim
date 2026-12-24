## Cycle 165 (Slot 1) Prototype:
## 1. Two-Way Rigid-Body <-> 3D MLS-MPM Coupling (Sphere, Rotated Box, Rotated Capsule)
##    - Exact combined linear & angular momentum conservation in zero-g
##    - Adversarial mass-ratio sweep m_rigid / m_mpm in {0.1, 0.5, 1.0, 10.0, 100.0}
##    - Gravity drop & support on continuum bed
## 2. Constitutive Validation:
##    - Snow (Stomakhin 2013) impact vs Fixed-Corotated elastic ball
##    - Von Mises (J2) ductile plasticity yield bound & permanent flattening
##    - 3D Drucker-Prager granular column collapse across phi_f in {20, 30, 40} deg
##      vs Lajeunesse et al. (2005) / Klar et al. (2016)
## 3. Zero-allocation steady-state verification (-d:nimAllocStats under --mm:arc and --mm:orc)

import std/[math, strformat, algorithm]

type
  V3[T: SomeFloat] = object
    x, y, z: T

  M3[T: SomeFloat] = object
    c: array[3, array[3, T]] # c[col][row]

  Q4[T: SomeFloat] = object
    x, y, z, w: T

  MatKind = enum
    mkElastic
    mkSnow
    mkSand
    mkVonMises

  MatParams[T: SomeFloat] = object
    kind: MatKind
    mu0, lam0: T
    thetaC, thetaS, xi: T # Snow
    alphaDP: T            # Drucker-Prager alpha
    sigmaY: T             # Von Mises yield stress

  Particle[T: SomeFloat] = object
    x, v: V3[T]
    C, F: M3[T]
    m, vol0, Jp: T
    matIdx: int32

  RigidKind = enum
    rkSphere
    rkBox
    rkCapsule

  RigidBody[T: SomeFloat] = object
    kind: RigidKind
    pos, vel, angVel: V3[T]
    rot: Q4[T]
    invMass: T
    invInertiaLocal: V3[T] # diagonal in body frame
    radius: T
    halfExtents: V3[T]
    halfHeight: T
    friction: T
    restitution: T

  MpmGrid[T: SomeFloat] = object
    nx, ny, nz: int
    origin: V3[T]
    h, invH: T
    gridM: seq[T]
    gridP: seq[V3[T]]
    gridV: seq[V3[T]]
    nodeStamp: seq[uint32]
    activeNodes: seq[int32]
    stepStamp: uint32

# --- Math helpers ---
func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x+b.x, a.y+b.y, a.z+b.z)
func `-`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x-b.x, a.y-b.y, a.z-b.z)
func `-`[T: SomeFloat](a: V3[T]): V3[T] {.inline.} = v3(-a.x, -a.y, -a.z)
func `*`[T: SomeFloat](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x*s, a.y*s, a.z*s)
func dot[T: SomeFloat](a, b: V3[T]): T {.inline.} = a.x*b.x + a.y*b.y + a.z*b.z
func cross[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} =
  v3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x)
func normSq[T: SomeFloat](a: V3[T]): T {.inline.} = dot(a, a)
func norm[T: SomeFloat](a: V3[T]): T {.inline.} = sqrt(dot(a, a))

func zero3[T: SomeFloat](): M3[T] {.inline.} = M3[T]()
func eye3[T: SomeFloat](): M3[T] {.inline.} =
  result.c[0][0] = T(1); result.c[1][1] = T(1); result.c[2][2] = T(1)
func diag3[T: SomeFloat](d: V3[T]): M3[T] {.inline.} =
  result.c[0][0] = d.x; result.c[1][1] = d.y; result.c[2][2] = d.z
func `+`[T: SomeFloat](a, b: M3[T]): M3[T] {.inline.} =
  for j in 0..2:
    for i in 0..2: result.c[j][i] = a.c[j][i] + b.c[j][i]
func `-`[T: SomeFloat](a, b: M3[T]): M3[T] {.inline.} =
  for j in 0..2:
    for i in 0..2: result.c[j][i] = a.c[j][i] - b.c[j][i]
func `*`[T: SomeFloat](a: M3[T]; s: T): M3[T] {.inline.} =
  for j in 0..2:
    for i in 0..2: result.c[j][i] = a.c[j][i] * s
func `*`[T: SomeFloat](a: M3[T]; v: V3[T]): V3[T] {.inline.} =
  v3(a.c[0][0]*v.x + a.c[1][0]*v.y + a.c[2][0]*v.z,
     a.c[0][1]*v.x + a.c[1][1]*v.y + a.c[2][1]*v.z,
     a.c[0][2]*v.x + a.c[1][2]*v.y + a.c[2][2]*v.z)
func `*`[T: SomeFloat](a, b: M3[T]): M3[T] {.inline.} =
  for j in 0..2:
    for i in 0..2:
      result.c[j][i] = a.c[0][i]*b.c[j][0] + a.c[1][i]*b.c[j][1] + a.c[2][i]*b.c[j][2]
func trans[T: SomeFloat](a: M3[T]): M3[T] {.inline.} =
  for j in 0..2:
    for i in 0..2: result.c[j][i] = a.c[i][j]
func det3[T: SomeFloat](a: M3[T]): T {.inline.} =
  a.c[0][0]*(a.c[1][1]*a.c[2][2] - a.c[2][1]*a.c[1][2]) -
  a.c[1][0]*(a.c[0][1]*a.c[2][2] - a.c[2][1]*a.c[0][2]) +
  a.c[2][0]*(a.c[0][1]*a.c[1][2] - a.c[1][1]*a.c[0][2])
func outer[T: SomeFloat](a, b: V3[T]): M3[T] {.inline.} =
  result.c[0][0] = a.x*b.x; result.c[1][0] = a.x*b.y; result.c[2][0] = a.x*b.z
  result.c[0][1] = a.y*b.x; result.c[1][1] = a.y*b.y; result.c[2][1] = a.y*b.z
  result.c[0][2] = a.z*b.x; result.c[1][2] = a.z*b.y; result.c[2][2] = a.z*b.z

func qId[T: SomeFloat](): Q4[T] {.inline.} = Q4[T](x: T(0), y: T(0), z: T(0), w: T(1))
func qNorm[T: SomeFloat](q: Q4[T]): Q4[T] {.inline.} =
  let l = sqrt(q.x*q.x + q.y*q.y + q.z*q.z + q.w*q.w)
  if l > T(0): Q4[T](x: q.x/l, y: q.y/l, z: q.z/l, w: q.w/l) else: qId[T]()
func qAxisAngle[T: SomeFloat](axis: V3[T]; ang: T): Q4[T] =
  let l = norm(axis)
  if l <= T(0): return qId[T]()
  let a = axis * (T(1)/l)
  let s = sin(ang * T(0.5))
  Q4[T](x: a.x*s, y: a.y*s, z: a.z*s, w: cos(ang * T(0.5)))
func qConj[T: SomeFloat](q: Q4[T]): Q4[T] {.inline.} = Q4[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)
func qMul[T: SomeFloat](a, b: Q4[T]): Q4[T] {.inline.} =
  Q4[T](
    x: a.w*b.x + a.x*b.w + a.y*b.z - a.z*b.y,
    y: a.w*b.y - a.x*b.z + a.y*b.w + a.z*b.x,
    z: a.w*b.z + a.x*b.y - a.y*b.x + a.z*b.w,
    w: a.w*b.w - a.x*b.x - a.y*b.y - a.z*b.z,
  )
func qRot[T: SomeFloat](q: Q4[T]; v: V3[T]): V3[T] {.inline.} =
  let u = v3(q.x, q.y, q.z)
  let t = cross(u, v) * T(2)
  v + t * q.w + cross(u, t)
func qToMat3[T: SomeFloat](q: Q4[T]): M3[T] {.inline.} =
  let x = q.x; let y = q.y; let z = q.z; let w = q.w
  let xx = x*x; let yy = y*y; let zz = z*z
  let xy = x*y; let xz = x*z; let yz = y*z
  let wx = w*x; let wy = w*y; let wz = w*z
  result.c[0] = [T(1)-T(2)*(yy+zz), T(2)*(xy+wz), T(2)*(xz-wy)]
  result.c[1] = [T(2)*(xy-wz), T(1)-T(2)*(xx+zz), T(2)*(yz+wx)]
  result.c[2] = [T(2)*(xz+wy), T(2)*(yz-wx), T(1)-T(2)*(xx+yy)]

func bodyInvInertiaWorld[T: SomeFloat](b: RigidBody[T]): M3[T] {.inline.} =
  if b.invMass <= T(0): return zero3[T]()
  let R = qToMat3(b.rot)
  var RD: M3[T]
  for i in 0..2:
    RD.c[0][i] = R.c[0][i] * b.invInertiaLocal.x
    RD.c[1][i] = R.c[1][i] * b.invInertiaLocal.y
    RD.c[2][i] = R.c[2][i] * b.invInertiaLocal.z
  RD * trans(R)

func bodyInertiaWorld[T: SomeFloat](b: RigidBody[T]): M3[T] {.inline.} =
  if b.invMass <= T(0): return zero3[T]()
  let R = qToMat3(b.rot)
  var RD: M3[T]
  let ix = if b.invInertiaLocal.x > T(0): T(1)/b.invInertiaLocal.x else: T(0)
  let iy = if b.invInertiaLocal.y > T(0): T(1)/b.invInertiaLocal.y else: T(0)
  let iz = if b.invInertiaLocal.z > T(0): T(1)/b.invInertiaLocal.z else: T(0)
  for i in 0..2:
    RD.c[0][i] = R.c[0][i] * ix
    RD.c[1][i] = R.c[1][i] * iy
    RD.c[2][i] = R.c[2][i] * iz
  RD * trans(R)

# --- Exact Signed 3x3 SVD ---
func givensCS[T: SomeFloat](a, b: T): (T, T) {.inline.} =
  if b == T(0): return (T(1), T(0))
  if a == T(0): return (T(0), (if b >= T(0): T(1) else: T(-1)))
  let h = hypot(a, b)
  (a / h, b / h)

proc signedSvd3[T: SomeFloat](F: M3[T]): tuple[U: M3[T], S: V3[T], V: M3[T]] =
  var maxAbs = T(0)
  for j in 0..2:
    for i in 0..2:
      let a = abs(F.c[j][i])
      if a > maxAbs: maxAbs = a
  if maxAbs == T(0):
    return (eye3[T](), v3(T(0), T(0), T(0)), eye3[T]())
  let invS = T(1) / maxAbs
  let Fs = F * invS
  var A = trans(Fs) * Fs
  var V = eye3[T]()
  let eps = when T is float32: T(1e-7) else: T(1e-15)
  const pairs = [(0, 1), (0, 2), (1, 2)]
  for sweep in 0..<12:
    var maxOff = T(0)
    for (p, q) in pairs:
      let apq = A.c[q][p]
      if abs(apq) > maxOff: maxOff = abs(apq)
      if abs(apq) <= eps: continue
      let app = A.c[p][p]; let aqq = A.c[q][q]
      let tau = (aqq - app) / (T(2) * apq)
      let t = if tau >= T(0): T(1) / (tau + sqrt(T(1) + tau*tau))
              else: -T(1) / (-tau + sqrt(T(1) + tau*tau))
      let c = T(1) / sqrt(T(1) + t*t)
      let s = t * c
      let appNew = c*c*app - T(2)*s*c*apq + s*s*aqq
      let aqqNew = s*s*app + T(2)*s*c*apq + c*c*aqq
      A.c[p][p] = appNew; A.c[q][q] = aqqNew
      A.c[q][p] = T(0); A.c[p][q] = T(0)
      let r = 3 - p - q
      let apr = A.c[r][p]; let aqr = A.c[r][q]
      let aprNew = c*apr - s*aqr
      let aqrNew = s*apr + c*aqr
      A.c[r][p] = aprNew; A.c[p][r] = aprNew
      A.c[r][q] = aqrNew; A.c[q][r] = aqrNew
      for i in 0..2:
        let vip = V.c[p][i]; let viq = V.c[q][i]
        V.c[p][i] = c*vip - s*viq
        V.c[q][i] = s*vip + c*viq
    if maxOff <= eps: break

  var B = Fs * V
  var colNorm2: array[3, T]
  for j in 0..2:
    colNorm2[j] = B.c[j][0]*B.c[j][0] + B.c[j][1]*B.c[j][1] + B.c[j][2]*B.c[j][2]
  template swapCols(j1, j2: int) =
    if colNorm2[j1] < colNorm2[j2]:
      swap(colNorm2[j1], colNorm2[j2])
      for i in 0..2:
        let tb = B.c[j1][i]; B.c[j1][i] = B.c[j2][i]; B.c[j2][i] = -tb
        let tv = V.c[j1][i]; V.c[j1][i] = V.c[j2][i]; V.c[j2][i] = -tv
  swapCols(0, 1); swapCols(0, 2); swapCols(1, 2)

  var U = eye3[T]()
  template applyLeftGivens(r1, r2, pivotCol: int) =
    let (c, s) = givensCS(B.c[pivotCol][r1], B.c[pivotCol][r2])
    for j in 0..2:
      let b1 = B.c[j][r1]; let b2 = B.c[j][r2]
      B.c[j][r1] = c*b1 + s*b2
      B.c[j][r2] = -s*b1 + c*b2
    for i in 0..2:
      let u1 = U.c[r1][i]; let u2 = U.c[r2][i]
      U.c[r1][i] = c*u1 + s*u2
      U.c[r2][i] = -s*u1 + c*u2

  applyLeftGivens(0, 1, 0)
  applyLeftGivens(0, 2, 0)
  applyLeftGivens(1, 2, 1)

  var s0 = B.c[0][0]; var s1 = B.c[1][1]; var s2 = B.c[2][2]
  if s0 < T(0):
    s0 = -s0; s2 = -s2
    for i in 0..2: U.c[0][i] = -U.c[0][i]; U.c[2][i] = -U.c[2][i]
  if s1 < T(0):
    s1 = -s1; s2 = -s2
    for i in 0..2: U.c[1][i] = -U.c[1][i]; U.c[2][i] = -U.c[2][i]
  if det3(U) < T(0):
    s2 = -s2
    for i in 0..2: U.c[2][i] = -U.c[2][i]
  (U, v3(s0 * maxAbs, s1 * maxAbs, s2 * maxAbs), V)

# --- Constitutive Models ---
proc makeElastic[T: SomeFloat](E, nu: T): MatParams[T] =
  let mu = E / (T(2) * (T(1) + nu))
  let lam = E * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  MatParams[T](kind: mkElastic, mu0: mu, lam0: lam)

proc makeSnow[T: SomeFloat](E, nu: T; thetaC = T(2.5e-2); thetaS = T(7.5e-3); xi = T(10)): MatParams[T] =
  let mu = E / (T(2) * (T(1) + nu))
  let lam = E * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  MatParams[T](kind: mkSnow, mu0: mu, lam0: lam, thetaC: thetaC, thetaS: thetaS, xi: xi)

proc makeSand[T: SomeFloat](E, nu, phiDeg: T): MatParams[T] =
  let mu = E / (T(2) * (T(1) + nu))
  let lam = E * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  let sinPhi = sin(phiDeg * T(PI) / T(180))
  let alpha = sqrt(T(2) / T(3)) * (T(2) * sinPhi) / (T(3) - sinPhi)
  MatParams[T](kind: mkSand, mu0: mu, lam0: lam, alphaDP: alpha)

proc makeVonMises[T: SomeFloat](E, nu, sigmaY: T): MatParams[T] =
  let mu = E / (T(2) * (T(1) + nu))
  let lam = E * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  MatParams[T](kind: mkVonMises, mu0: mu, lam0: lam, sigmaY: sigmaY)

proc computeTauAndProject[T: SomeFloat](p: var Particle[T]; mat: MatParams[T]): M3[T] =
  let (U, S, V) = signedSvd3(p.F)
  case mat.kind
  of mkElastic:
    let R = U * trans(V)
    let J = S.x * S.y * S.z
    let term1 = (p.F - R) * trans(p.F) * (T(2) * mat.mu0)
    let pI = mat.lam0 * (J - T(1)) * J
    result = term1 + diag3(v3(pI, pI, pI))
  of mkSnow:
    let lo = T(1) - mat.thetaC
    let hi = T(1) + mat.thetaS
    let s0 = clamp(S.x, lo, hi)
    let s1 = clamp(S.y, lo, hi)
    let s2 = clamp(S.z, lo, hi)
    let detOrig = S.x * S.y * S.z
    let detClamped = s0 * s1 * s2
    if detClamped > T(1e-12):
      p.Jp = clamp(p.Jp * (detOrig / detClamped), T(0.1), T(20))
    let Sc = v3(s0, s1, s2)
    p.F = U * diag3(Sc) * trans(V)
    let hard = exp(clamp(mat.xi * (T(1) - p.Jp), T(-5), T(5)))
    let mu = mat.mu0 * hard
    let lam = mat.lam0 * hard
    let R = U * trans(V)
    let J = detClamped
    let term1 = (p.F - R) * trans(p.F) * (T(2) * mu)
    let pI = lam * (J - T(1)) * J
    result = term1 + diag3(v3(pI, pI, pI))
  of mkSand:
    let epsMin = T(1e-5)
    let e0 = ln(max(S.x, epsMin))
    let e1 = ln(max(S.y, epsMin))
    let e2 = ln(max(S.z, epsMin))
    let trE = e0 + e1 + e2
    var ep: V3[T]
    if trE > T(0):
      ep = v3(T(0), T(0), T(0))
      p.F = U * trans(V)
    else:
      let meanE = trE / T(3)
      let d0 = e0 - meanE; let d1 = e1 - meanE; let d2 = e2 - meanE
      let dNorm = sqrt(d0*d0 + d1*d1 + d2*d2)
      let dg = dNorm + ((T(3)*mat.lam0 + T(2)*mat.mu0) / (T(2)*mat.mu0)) * trE * mat.alphaDP
      if dg <= T(0):
        ep = v3(e0, e1, e2)
        p.F = U * diag3(v3(max(S.x, epsMin), max(S.y, epsMin), max(S.z, epsMin))) * trans(V)
      elif dNorm > T(1e-12):
        let scale = T(1) - dg / dNorm
        if scale <= T(0):
          ep = v3(T(0), T(0), T(0))
          p.F = U * trans(V)
        else:
          ep = v3(meanE + d0*scale, meanE + d1*scale, meanE + d2*scale)
          p.F = U * diag3(v3(exp(ep.x), exp(ep.y), exp(ep.z))) * trans(V)
      else:
        ep = v3(e0, e1, e2)
    let trEp = ep.x + ep.y + ep.z
    let tDiag = v3(T(2)*mat.mu0*ep.x + mat.lam0*trEp,
                   T(2)*mat.mu0*ep.y + mat.lam0*trEp,
                   T(2)*mat.mu0*ep.z + mat.lam0*trEp)
    result = U * diag3(tDiag) * trans(U)
  of mkVonMises:
    let epsMin = T(1e-5)
    let e0 = ln(max(S.x, epsMin))
    let e1 = ln(max(S.y, epsMin))
    let e2 = ln(max(S.z, epsMin))
    let trE = e0 + e1 + e2
    let meanE = trE / T(3)
    let d0 = e0 - meanE; let d1 = e1 - meanE; let d2 = e2 - meanE
    let dNorm = sqrt(d0*d0 + d1*d1 + d2*d2)
    let yieldBound = mat.sigmaY / (sqrt(T(6)) * mat.mu0)
    var ep: V3[T]
    if dNorm > yieldBound and dNorm > T(1e-12):
      let scale = yieldBound / dNorm
      ep = v3(meanE + d0*scale, meanE + d1*scale, meanE + d2*scale)
      p.F = U * diag3(v3(exp(ep.x), exp(ep.y), exp(ep.z))) * trans(V)
    else:
      ep = v3(e0, e1, e2)
      p.F = U * diag3(v3(max(S.x, epsMin), max(S.y, epsMin), max(S.z, epsMin))) * trans(V)
    let trEp = ep.x + ep.y + ep.z
    let tDiag = v3(T(2)*mat.mu0*ep.x + mat.lam0*trEp,
                   T(2)*mat.mu0*ep.y + mat.lam0*trEp,
                   T(2)*mat.mu0*ep.z + mat.lam0*trEp)
    result = U * diag3(tDiag) * trans(U)

# --- Exact SDF + Outward Unit Normal for Sphere, Rotated Box, Rotated Capsule ---
func evalRigidSdf[T: SomeFloat](b: RigidBody[T]; xw: V3[T]): tuple[phi: T, normal: V3[T]] {.inline.} =
  let p = qRot(qConj(b.rot), xw - b.pos)
  case b.kind
  of rkSphere:
    let d = norm(p)
    let nLoc = if d > T(1e-12): p * (T(1)/d) else: v3(T(0), T(1), T(0))
    return (d - b.radius, qRot(b.rot, nLoc))
  of rkBox:
    let he = b.halfExtents
    let cx = clamp(p.x, -he.x, he.x)
    let cy = clamp(p.y, -he.y, he.y)
    let cz = clamp(p.z, -he.z, he.z)
    let diff = v3(p.x - cx, p.y - cy, p.z - cz)
    let d2 = normSq(diff)
    if d2 > T(1e-24):
      let d = sqrt(d2)
      return (d, qRot(b.rot, diff * (T(1)/d)))
    else:
      let dx = he.x - abs(p.x)
      let dy = he.y - abs(p.y)
      let dz = he.z - abs(p.z)
      if dx <= dy and dx <= dz:
        let s = if p.x >= T(0): T(1) else: T(-1)
        return (-dx, qRot(b.rot, v3(s, T(0), T(0))))
      elif dy <= dz:
        let s = if p.y >= T(0): T(1) else: T(-1)
        return (-dy, qRot(b.rot, v3(T(0), s, T(0))))
      else:
        let s = if p.z >= T(0): T(1) else: T(-1)
        return (-dz, qRot(b.rot, v3(T(0), T(0), s)))
  of rkCapsule:
    let cy = clamp(p.y, -b.halfHeight, b.halfHeight)
    let diff = v3(p.x, p.y - cy, p.z)
    let d = norm(diff)
    let nLoc = if d > T(1e-12): diff * (T(1)/d) else: v3(T(1), T(0), T(0))
    return (d - b.radius, qRot(b.rot, nLoc))

# --- Active-Node Timestamp Grid MLS-MPM Step ---
proc initGrid[T: SomeFloat](nx, ny, nz: int; origin: V3[T]; h: T): MpmGrid[T] =
  let tot = nx * ny * nz
  MpmGrid[T](
    nx: nx, ny: ny, nz: nz,
    origin: origin, h: h, invH: T(1) / h,
    gridM: newSeq[T](tot),
    gridP: newSeq[V3[T]](tot),
    gridV: newSeq[V3[T]](tot),
    nodeStamp: newSeq[uint32](tot),
    activeNodes: newSeqOfCap[int32](min(tot, 8192)),
    stepStamp: 0'u32,
  )

proc stepMpmWithBodies[T: SomeFloat](
  g: var MpmGrid[T];
  pts: var seq[Particle[T]];
  mats: openArray[MatParams[T]];
  bodies: var seq[RigidBody[T]];
  gravity: V3[T];
  dt: T;
  useBoxBounds: bool;
  floorFriction: T = T(0.6);
  gsIters: int = 2;
) =
  inc g.stepStamp
  if g.stepStamp == 0'u32:
    for i in 0 ..< g.nodeStamp.len: g.nodeStamp[i] = 0'u32
    g.stepStamp = 1'u32
  g.activeNodes.setLen(0)
  let stamp = g.stepStamp
  let invH = g.invH
  let h = g.h
  let ny = g.ny
  let nz = g.nz
  let stressScale = -dt * T(4) * invH * invH

  # 1. Fused P2G with active-node timestamp discovery
  for idx in 0 ..< pts.len:
    let p = pts[idx]
    let tau = computeTauAndProject(pts[idx], mats[p.matIdx])
    let Q = tau * (stressScale * p.vol0) + p.C * p.m
    let gx = (p.x.x - g.origin.x) * invH
    let gy = (p.x.y - g.origin.y) * invH
    let gz = (p.x.z - g.origin.z) * invH
    let bx = clamp(int(floor(gx - T(0.5))), 0, g.nx - 3)
    let by = clamp(int(floor(gy - T(0.5))), 0, g.ny - 3)
    let bz = clamp(int(floor(gz - T(0.5))), 0, g.nz - 3)
    let fx = gx - T(bx); let fy = gy - T(by); let fz = gz - T(bz)
    let wx = [T(0.5)*(T(1.5)-fx)*(T(1.5)-fx), T(0.75)-(fx-T(1))*(fx-T(1)), T(0.5)*(fx-T(0.5))*(fx-T(0.5))]
    let wy = [T(0.5)*(T(1.5)-fy)*(T(1.5)-fy), T(0.75)-(fy-T(1))*(fy-T(1)), T(0.5)*(fy-T(0.5))*(fy-T(0.5))]
    let wz = [T(0.5)*(T(1.5)-fz)*(T(1.5)-fz), T(0.75)-(fz-T(1))*(fz-T(1)), T(0.5)*(fz-T(0.5))*(fz-T(0.5))]
    let mv = p.v * p.m
    for a in 0..2:
      let ix = bx + a
      let dx = (T(a) - fx) * h
      for b in 0..2:
        let iy = by + b
        let dy = (T(b) - fy) * h
        let wxy = wx[a] * wy[b]
        let rowBase = (ix * ny + iy) * nz
        for c in 0..2:
          let iz = bz + c
          let gi = rowBase + iz
          let w = wxy * wz[c]
          let d = v3(dx, dy, (T(c) - fz) * h)
          if g.nodeStamp[gi] != stamp:
            g.nodeStamp[gi] = stamp
            g.gridM[gi] = w * p.m
            g.gridP[gi] = (mv + Q * d) * w
            g.activeNodes.add(int32(gi))
          else:
            g.gridM[gi] += w * p.m
            g.gridP[gi] = g.gridP[gi] + (mv + Q * d) * w

  # 2. Grid velocity update + gravity
  for bi in 0 ..< bodies.len:
    if bodies[bi].invMass > T(0):
      bodies[bi].vel = bodies[bi].vel + gravity * dt

  for ai in 0 ..< g.activeNodes.len:
    let gi = int(g.activeNodes[ai])
    let m = g.gridM[gi]
    if m > T(0):
      g.gridV[gi] = g.gridP[gi] * (T(1) / m) + gravity * dt
    else:
      g.gridV[gi] = v3(T(0), T(0), T(0))

  # 3. Two-Way Rigid-Body <-> Grid-Node Impulse Exchange (Gauss-Seidel, exact P & L conservation)
  if bodies.len > 0:
    for iter in 0 ..< gsIters:
      for bi in 0 ..< bodies.len:
        let invIW = bodyInvInertiaWorld(bodies[bi])
        let invMb = bodies[bi].invMass
        let muF = bodies[bi].friction
        let restit = if iter == 0: bodies[bi].restitution else: T(0)
        for ai in 0 ..< g.activeNodes.len:
          let gi = int(g.activeNodes[ai])
          let mi = g.gridM[gi]
          if mi <= T(0): continue
          let ix = gi div (ny * nz)
          let rem = gi - ix * (ny * nz)
          let iy = rem div nz
          let iz = rem - iy * nz
          let xw = v3(g.origin.x + T(ix)*h, g.origin.y + T(iy)*h, g.origin.z + T(iz)*h)
          let (phi, n) = evalRigidSdf(bodies[bi], xw)
          if phi > T(0): continue
          let r = xw - bodies[bi].pos
          let vb = bodies[bi].vel + cross(bodies[bi].angVel, r)
          let vRel = g.gridV[gi] - vb
          let vn = dot(vRel, n)
          if vn >= T(0): continue
          let invMi = T(1) / mi
          let rXn = cross(r, n)
          let wn = invMi + invMb + dot(n, cross(invIW * rXn, r))
          if wn <= T(0): continue
          let jn = -(T(1) + restit) * vn / wn
          var J = n * jn
          if muF > T(0):
            let vt = vRel - n * vn
            let vtLen = norm(vt)
            if vtLen > T(1e-12):
              let tDir = vt * (T(1) / vtLen)
              let rXt = cross(r, tDir)
              let wt = invMi + invMb + dot(tDir, cross(invIW * rXt, r))
              if wt > T(0):
                let jt = min(vtLen / wt, muF * jn)
                J = J - tDir * jt
          g.gridV[gi] = g.gridV[gi] + J * invMi
          if invMb > T(0):
            bodies[bi].vel = bodies[bi].vel - J * invMb
            bodies[bi].angVel = bodies[bi].angVel - invIW * cross(r, J)

  # 4. Domain Box Boundaries (if enabled)
  if useBoxBounds:
    let pad = 2
    for ai in 0 ..< g.activeNodes.len:
      let gi = int(g.activeNodes[ai])
      let ix = gi div (ny * nz)
      let rem = gi - ix * (ny * nz)
      let iy = rem div nz
      let iz = rem - iy * nz
      var v = g.gridV[gi]
      # Floor with Coulomb friction (iy <= pad)
      if iy <= pad and v.y < T(0):
        let vn = -v.y
        v.y = T(0)
        let vt = sqrt(v.x*v.x + v.z*v.z)
        if vt > T(1e-12):
          let scale = max(T(0), T(1) - floorFriction * vn / vt)
          v.x *= scale
          v.z *= scale
      if iy >= ny - 1 - pad and v.y > T(0): v.y = T(0)
      if ix <= pad and v.x < T(0): v.x = T(0)
      if ix >= g.nx - 1 - pad and v.x > T(0): v.x = T(0)
      if iz <= pad and v.z < T(0): v.z = T(0)
      if iz >= nz - 1 - pad and v.z > T(0): v.z = T(0)
      g.gridV[gi] = v

  # 5. Advance dynamic rigid body poses (exact angular-momentum-conserving gyroscopic update)
  for bi in 0 ..< bodies.len:
    if bodies[bi].invMass > T(0):
      bodies[bi].pos = bodies[bi].pos + bodies[bi].vel * dt
      let lBody = bodyInertiaWorld(bodies[bi]) * bodies[bi].angVel
      let w = bodies[bi].angVel
      let wLen = norm(w)
      if wLen > T(1e-12):
        let dq = qAxisAngle(w * (T(1)/wLen), wLen * dt)
        bodies[bi].rot = qNorm(qMul(dq, bodies[bi].rot))
        bodies[bi].angVel = bodyInvInertiaWorld(bodies[bi]) * lBody

  # 6. G2P + Particle Advection + F_trial
  let cScale = T(4) * invH * invH
  for idx in 0 ..< pts.len:
    let p = pts[idx]
    let gx = (p.x.x - g.origin.x) * invH
    let gy = (p.x.y - g.origin.y) * invH
    let gz = (p.x.z - g.origin.z) * invH
    let bx = clamp(int(floor(gx - T(0.5))), 0, g.nx - 3)
    let by = clamp(int(floor(gy - T(0.5))), 0, g.ny - 3)
    let bz = clamp(int(floor(gz - T(0.5))), 0, g.nz - 3)
    let fx = gx - T(bx); let fy = gy - T(by); let fz = gz - T(bz)
    let wx = [T(0.5)*(T(1.5)-fx)*(T(1.5)-fx), T(0.75)-(fx-T(1))*(fx-T(1)), T(0.5)*(fx-T(0.5))*(fx-T(0.5))]
    let wy = [T(0.5)*(T(1.5)-fy)*(T(1.5)-fy), T(0.75)-(fy-T(1))*(fy-T(1)), T(0.5)*(fy-T(0.5))*(fy-T(0.5))]
    let wz = [T(0.5)*(T(1.5)-fz)*(T(1.5)-fz), T(0.75)-(fz-T(1))*(fz-T(1)), T(0.5)*(fz-T(0.5))*(fz-T(0.5))]
    var nv = v3(T(0), T(0), T(0))
    var nC = zero3[T]()
    for a in 0..2:
      let ix = bx + a
      let dx = (T(a) - fx) * h
      for b in 0..2:
        let iy = by + b
        let dy = (T(b) - fy) * h
        let wxy = wx[a] * wy[b]
        let rowBase = (ix * ny + iy) * nz
        for c in 0..2:
          let iz = bz + c
          let w = wxy * wz[c]
          let gv = g.gridV[rowBase + iz]
          let d = v3(dx, dy, (T(c) - fz) * h)
          nv = nv + gv * w
          nC = nC + outer(gv, d) * (w * cScale)
    pts[idx].v = nv
    pts[idx].C = nC
    pts[idx].x = p.x + nv * dt
    pts[idx].F = (eye3[T]() + nC * dt) * p.F

# --- Total Combined Momentum Helper ---
proc computeCombinedMomenta[T: SomeFloat](
  pts: openArray[Particle[T]];
  bodies: openArray[RigidBody[T]];
  h: T;
): tuple[P: V3[T], L: V3[T], KE: T] =
  var P = v3(T(0), T(0), T(0))
  var L = v3(T(0), T(0), T(0))
  var KE = T(0)
  let D = T(0.25) * h * h
  for p in pts:
    P = P + p.v * p.m
    let lAff = v3(p.C.c[1][2] - p.C.c[2][1],
                  p.C.c[2][0] - p.C.c[0][2],
                  p.C.c[0][1] - p.C.c[1][0]) * (p.m * D)
    L = L + cross(p.x, p.v) * p.m + lAff
    KE += T(0.5) * p.m * normSq(p.v)
  for b in bodies:
    if b.invMass > T(0):
      let mb = T(1) / b.invMass
      let IW = bodyInertiaWorld(b)
      P = P + b.vel * mb
      L = L + cross(b.pos, b.vel) * mb + IW * b.angVel
      KE += T(0.5) * mb * normSq(b.vel) + T(0.5) * dot(b.angVel, IW * b.angVel)
  (P, L, KE)

# --- TEST 1: Zero-G Two-Way Coupling (Sphere, Rotated Box, Rotated Capsule + Mass Ratio Sweep) ---
proc testTwoWayCoupling[T: SomeFloat](label: string) =
  let h = T(0.08)
  let dt = T(1e-3)
  let mats = [makeElastic(T(4e4), T(0.25))]
  let vol0 = (h * T(0.5)) * (h * T(0.5)) * (h * T(0.5))
  let rho = T(1000)
  let pm = rho * vol0

  proc makeMpmCube(): seq[Particle[T]] =
    for ix in 0..<4:
      for iy in 0..<4:
        for iz in 0..<4:
          result.add Particle[T](
            x: v3(T(0.65) + T(ix)*h*T(0.5), T(1.06) + T(iy)*h*T(0.5), T(1.0) + T(iz)*h*T(0.5)),
            v: v3(T(2.5), T(0), T(0)),
            C: zero3[T](), F: eye3[T](), m: pm, vol0: vol0, Jp: T(1), matIdx: 0
          )

  let mMpm = T(64) * pm
  echo fmt"--- [{label}] Test 1A: Zero-G Two-Way Coupling (Sphere, Rotated Box, Rotated Capsule) ---"
  for rk in [rkSphere, rkBox, rkCapsule]:
    var g = initGrid(28, 28, 28, v3(T(0), T(0), T(0)), h)
    var pts = makeMpmCube()
    let mb = mMpm * T(1.2)
    var b = RigidBody[T](
      kind: rk, pos: v3(T(1.12), T(1.0), T(1.02)), vel: v3(T(-1.2), T(0.1), T(0)),
      angVel: v3(T(0), T(0), T(0)), invMass: T(1)/mb, friction: T(0.4), restitution: T(0)
    )
    case rk
    of rkSphere:
      b.radius = T(0.18)
      b.rot = qId[T]()
      let iSphph = T(0.4) * mb * b.radius * b.radius
      b.invInertiaLocal = v3(T(1)/iSphph, T(1)/iSphph, T(1)/iSphph)
    of rkBox:
      b.halfExtents = v3(T(0.16), T(0.20), T(0.14))
      b.rot = qAxisAngle(v3(T(1), T(1), T(0.5)), T(0.6))
      let ix = mb * ((T(2)*b.halfExtents.y)*(T(2)*b.halfExtents.y) + (T(2)*b.halfExtents.z)*(T(2)*b.halfExtents.z)) / T(12)
      let iy = mb * ((T(2)*b.halfExtents.x)*(T(2)*b.halfExtents.x) + (T(2)*b.halfExtents.z)*(T(2)*b.halfExtents.z)) / T(12)
      let iz = mb * ((T(2)*b.halfExtents.x)*(T(2)*b.halfExtents.x) + (T(2)*b.halfExtents.y)*(T(2)*b.halfExtents.y)) / T(12)
      b.invInertiaLocal = v3(T(1)/ix, T(1)/iy, T(1)/iz)
    of rkCapsule:
      b.halfHeight = T(0.16); b.radius = T(0.12)
      b.rot = qAxisAngle(v3(T(0.3), T(0.2), T(1)), T(0.7))
      let iCyl = T(0.5) * mb * b.radius * b.radius
      let iSphide = mb * (T(0.25)*b.radius*b.radius + (T(2)*b.halfHeight)*(T(2)*b.halfHeight)/T(12))
      b.invInertiaLocal = v3(T(1)/iSphide, T(1)/iCyl, T(1)/iSphide)
    var bodies = @[b]
    let (P0, L0, KE0) = computeCombinedMomenta(pts, bodies, h)
    for s in 0..<150:
      stepMpmWithBodies(g, pts, mats, bodies, v3(T(0), T(0), T(0)), dt, false)
    let (P1, L1, KE1) = computeCombinedMomenta(pts, bodies, h)
    let dP = norm(P1 - P0)
    let dL = norm(L1 - L0)
    let spinInduced = norm(bodies[0].angVel)
    let dvBody = norm(bodies[0].vel - b.vel)
    echo fmt"  {rk}: |dP|={dP:.3e}, |dL|={dL:.3e}, |dv_body|={dvBody:.3f}, |w_body|={spinInduced:.3f}, KE1/KE0={KE1/KE0:.3f}"

  echo fmt"--- [{label}] Test 1B: Mass-Ratio Sweep (m_rigid / m_mpm in 0.1..100) ---"
  for ratio in [0.1, 0.5, 1.0, 10.0, 100.0]:
    var g = initGrid(28, 28, 28, v3(T(0), T(0), T(0)), h)
    var pts = makeMpmCube()
    let mb = mMpm * T(ratio)
    let r = T(0.18)
    let iSphph = T(0.4) * mb * r * r
    var bodies = @[RigidBody[T](
      kind: rkSphere, pos: v3(T(1.12), T(1.0), T(1.02)), vel: v3(T(-1.0), T(0), T(0)),
      angVel: v3(T(0), T(0), T(0)), rot: qId[T](), invMass: T(1)/mb,
      invInertiaLocal: v3(T(1)/iSphph, T(1)/iSphph, T(1)/iSphph),
      radius: r, friction: T(0.3), restitution: T(0)
    )]
    let (P0, L0, KE0) = computeCombinedMomenta(pts, bodies, h)
    for s in 0..<150:
      stepMpmWithBodies(g, pts, mats, bodies, v3(T(0), T(0), T(0)), dt, false)
    let (P1, L1, KE1) = computeCombinedMomenta(pts, bodies, h)
    echo fmt"  ratio={ratio:5.1f}: |dP|={norm(P1-P0):.3e}, |dL|={norm(L1-L0):.3e}, KE1/KE0={KE1/KE0:.3f}, vx_b={bodies[0].vel.x:.3f}"

# --- TEST 2: Snow (Stomakhin 2013) vs Rubber Impact & Von Mises Plasticity ---
proc testSnowAndVonMises[T: SomeFloat](label: string) =
  echo fmt"--- [{label}] Test 2A: Snowball vs Elastic Ball Wall Impact ---"
  let h = T(0.05)
  let dt = T(4e-4)
  let vol0 = (h * T(0.5)) * (h * T(0.5)) * (h * T(0.5))
  let pm = T(400) * vol0
  let mats = [
    makeElastic(T(1.4e5), T(0.2)),
    makeSnow(T(1.4e5), T(0.2), T(2.5e-2), T(7.5e-3), T(10.0)),
  ]
  for mIdx in [0, 1]:
    var g = initGrid(24, 24, 24, v3(T(0), T(0), T(0)), h)
    var pts: seq[Particle[T]]
    let center = v3(T(0.45), T(0.60), T(0.60))
    let rad = T(0.14)
    for ix in -6..6:
      for iy in -6..6:
        for iz in -6..6:
          let off = v3(T(ix)*h*T(0.5), T(iy)*h*T(0.5), T(iz)*h*T(0.5))
          if norm(off) <= rad:
            pts.add Particle[T](
              x: center + off, v: v3(T(-6.0), T(0), T(0)),
              C: zero3[T](), F: eye3[T](), m: pm, vol0: vol0, Jp: T(1), matIdx: int32(mIdx)
            )
    var bodies: seq[RigidBody[T]] = @[]
    for s in 0..<250:
      stepMpmWithBodies(g, pts, mats, bodies, v3(T(0), T(0), T(0)), dt, true, T(0.5))
    var meanVx = T(0); var minJp = T(1e9); var meanJp = T(0)
    var minX = T(1e9); var maxX = T(-1e9); var minY = T(1e9); var maxY = T(-1e9)
    for p in pts:
      meanVx += p.v.x
      if p.Jp < minJp: minJp = p.Jp
      meanJp += p.Jp
      if p.x.x < minX: minX = p.x.x
      if p.x.x > maxX: maxX = p.x.x
      if p.x.y < minY: minY = p.x.y
      if p.x.y > maxY: maxY = p.x.y
    meanVx /= T(pts.len); meanJp /= T(pts.len)
    let aspectXY = (maxX - minX) / max(maxY - minY, T(1e-6))
    let tag = if mIdx == 0: "Elastic" else: "Snow   "
    echo fmt"  {tag} (N={pts.len}): meanVx={meanVx:+.3f} m/s, minJp={minJp:.4f}, meanJp={meanJp:.4f}, widthX/widthY={aspectXY:.3f}"

  echo fmt"--- [{label}] Test 2B: Von Mises J2 Ductile Yielding ---"
  let matVM = [makeVonMises(T(8e4), T(0.3), T(2.5e3))]
  let yieldBound = matVM[0].sigmaY / (sqrt(T(6)) * matVM[0].mu0)
  for vDrop in [0.4, 4.0]:
    var g = initGrid(20, 20, 20, v3(T(0), T(0), T(0)), h)
    var pts: seq[Particle[T]]
    for ix in 0..<5:
      for iy in 0..<5:
        for iz in 0..<5:
          pts.add Particle[T](
            x: v3(T(0.45)+T(ix)*h*T(0.5), T(0.22)+T(iy)*h*T(0.5), T(0.45)+T(iz)*h*T(0.5)),
            v: v3(T(0), T(-vDrop), T(0)),
            C: zero3[T](), F: eye3[T](), m: pm, vol0: vol0, Jp: T(1), matIdx: 0
          )
    var bodies: seq[RigidBody[T]] = @[]
    for s in 0..<250:
      stepMpmWithBodies(g, pts, matVM, bodies, v3(T(0), T(-9.81), T(0)), dt, true, T(0.5))
    var minY = T(1e9); var maxY = T(-1e9); var maxDevErr = T(0); var meanDet = T(0)
    for p in pts:
      if p.x.y < minY: minY = p.x.y
      if p.x.y > maxY: maxY = p.x.y
      let (_, S, _) = signedSvd3(p.F)
      let e0 = ln(max(S.x, T(1e-5))); let e1 = ln(max(S.y, T(1e-5))); let e2 = ln(max(S.z, T(1e-5)))
      let mE = (e0 + e1 + e2) / T(3)
      let dN = sqrt((e0-mE)*(e0-mE) + (e1-mE)*(e1-mE) + (e2-mE)*(e2-mE))
      let excess = max(T(0), dN - yieldBound)
      if excess > maxDevErr: maxDevErr = excess
      meanDet += S.x * S.y * S.z
    meanDet /= T(pts.len)
    echo fmt"  vDrop={vDrop:3.1f}: heightY={maxY-minY:.4f} m (init 0.1000), meanDetF={meanDet:.4f}, maxYieldExcess={maxDevErr:.3e}"

# --- TEST 3: 3D Drucker-Prager Granular Column Collapse (Lajeunesse 2005 / Klar 2016) ---
proc testGranularCollapse[T: SomeFloat](label: string) =
  echo fmt"--- [{label}] Test 3: 3D Drucker-Prager Granular Column Collapse (R0=0.20, H0=0.24, a=1.20) ---"
  let h = T(0.05)
  let dt = T(4e-4)
  let R0 = T(0.20)
  let H0 = T(0.24)
  let cx = T(0.80); let cz = T(0.80); let yFloor = T(2) * h
  let dp = h * T(0.5)
  let vol0 = dp * dp * dp
  let pm = T(1600) * vol0
  for phiDeg in [20.0, 30.0, 40.0]:
    var g = initGrid(32, 16, 32, v3(T(0), T(0), T(0)), h)
    let mats = [makeSand(T(2.5e5), T(0.25), T(phiDeg))]
    var pts: seq[Particle[T]]
    for ix in -8..8:
      for iz in -8..8:
        let rx = T(ix) * dp
        let rz = T(iz) * dp
        if rx*rx + rz*rz <= R0*R0:
          for iy in 0..<10:
            let py = yFloor + T(0.5)*dp + T(iy)*dp
            if py <= yFloor + H0:
              pts.add Particle[T](
                x: v3(cx + rx, py, cz + rz), v: v3(T(0), T(0), T(0)),
                C: zero3[T](), F: eye3[T](), m: pm, vol0: vol0, Jp: T(1), matIdx: 0
              )
    var bodies: seq[RigidBody[T]] = @[]
    # Simulate 0.45 s (1125 steps * 4e-4 s) -> well past free-fall time sqrt(2*H0/g) ~ 0.22 s
    for s in 0..<1125:
      stepMpmWithBodies(g, pts, mats, bodies, v3(T(0), T(-9.81), T(0)), dt, true, T(0.65))
    var radii = newSeq[T](pts.len)
    var heights = newSeq[T](pts.len)
    for i, p in pts:
      radii[i] = hypot(p.x.x - cx, p.x.z - cz)
      heights[i] = p.x.y - yFloor
    radii.sort()
    heights.sort()
    let r95 = radii[int(float(pts.len) * 0.95)]
    let h95 = heights[int(float(pts.len) * 0.95)]
    let runout = (r95 - R0) / R0
    let slopeDeg = arctan2(h95, r95) * T(180) / T(PI)
    echo fmt"  phi={phiDeg:4.1f} deg (N={pts.len}): R95={r95:.4f} m, (R95-R0)/R0={runout:.3f}, H95={h95:.4f} m, effSlope={slopeDeg:.2f} deg"

# --- TEST 4: Zero-Allocation Steady-State Verification ---
proc testZeroAlloc[T: SomeFloat](label: string) =
  let h = T(0.08)
  let dt = T(1e-3)
  let vol0 = (h*T(0.5))*(h*T(0.5))*(h*T(0.5))
  let pm = T(1000) * vol0
  let mats = [makeElastic(T(4e4), T(0.25)), makeSnow(T(4e4), T(0.2)), makeSand(T(4e4), T(0.25), T(30)), makeVonMises(T(4e4), T(0.3), T(2e3))]
  var g = initGrid(20, 20, 20, v3(T(0), T(0), T(0)), h)
  var pts: seq[Particle[T]]
  for ix in 0..<4:
    for iy in 0..<4:
      for iz in 0..<4:
        pts.add Particle[T](
          x: v3(T(0.55)+T(ix)*h*T(0.5), T(0.65)+T(iy)*h*T(0.5), T(0.60)+T(iz)*h*T(0.5)),
          v: v3(T(1.5), T(0), T(0)), C: zero3[T](), F: eye3[T](),
          m: pm, vol0: vol0, Jp: T(1), matIdx: int32((ix + iy + iz) mod 4)
        )
  let mb = T(64) * pm
  let r = T(0.16)
  let iSph = T(0.4) * mb * r * r
  var bodies = @[RigidBody[T](
    kind: rkSphere, pos: v3(T(0.95), T(0.65), T(0.60)), vel: v3(T(-0.5), T(0), T(0)),
    rot: qId[T](), invMass: T(1)/mb, invInertiaLocal: v3(T(1)/iSph, T(1)/iSph, T(1)/iSph),
    radius: r, friction: T(0.4)
  )]
  # Warmup 20 steps
  for s in 0..<20:
    stepMpmWithBodies(g, pts, mats, bodies, v3(T(0), T(-9.81), T(0)), dt, true)
  when defined(nimAllocStats):
    let st0 = getAllocStats()
    for s in 0..<100:
      stepMpmWithBodies(g, pts, mats, bodies, v3(T(0), T(-9.81), T(0)), dt, true)
    let st1 = getAllocStats()
    echo fmt"--- [{label}] Test 4: Steady-State Allocs (100 steps) --- {st1 - st0}"
  else:
    echo fmt"--- [{label}] Test 4: (compile with -d:nimAllocStats to measure) ---"

proc testGravityDropSupport[T: SomeFloat](label: string) =
  echo fmt"--- [{label}] Test 1C: Gravity Drop & Support on Elastic Bed ---"
  let h = T(0.05)
  let dt = T(4e-4)
  let dp = h * T(0.5)
  let vol0 = dp * dp * dp
  let pm = T(1000) * vol0
  let mats = [makeElastic(T(8e4), T(0.25))]
  var g = initGrid(20, 20, 20, v3(T(0), T(0), T(0)), h)
  var pts: seq[Particle[T]]
  let yFloor = T(2) * h
  # Elastic cushion bed from x,z in [0.25, 0.75], y in [0.10, 0.30]
  for ix in 0..<20:
    for iz in 0..<20:
      for iy in 0..<8:
        pts.add Particle[T](
          x: v3(T(0.25)+T(ix)*dp, yFloor + T(0.5)*dp + T(iy)*dp, T(0.25)+T(iz)*dp),
          v: v3(T(0), T(0), T(0)), C: zero3[T](), F: eye3[T](),
          m: pm, vol0: vol0, Jp: T(1), matIdx: 0
        )
  let r = T(0.10)
  let mb = T(2.0)
  let iSph = T(0.4) * mb * r * r
  var bodies = @[RigidBody[T](
    kind: rkSphere, pos: v3(T(0.50), T(0.46), T(0.50)), vel: v3(T(0), T(-1.0), T(0)),
    angVel: v3(T(0), T(0), T(0)), rot: qId[T](), invMass: T(1)/mb,
    invInertiaLocal: v3(T(1)/iSph, T(1)/iSph, T(1)/iSph),
    radius: r, friction: T(0.5), restitution: T(0)
  )]
  var minY = T(1e9)
  for s in 0..<750: # 0.30 s
    stepMpmWithBodies(g, pts, mats, bodies, v3(T(0), T(-9.81), T(0)), dt, true, T(0.6))
    if bodies[0].pos.y < minY: minY = bodies[0].pos.y
  echo fmt"  Sphere (m=2kg, r=0.10m) dropped on bed (top y=0.30, floor y=0.10): minCenterY={minY:.4f} m, finalCenterY={bodies[0].pos.y:.4f} m, finalVy={bodies[0].vel.y:+.3f} m/s"

when isMainModule:
  testGravityDropSupport[float64]("f64")
  testGravityDropSupport[float32]("f32")
  testTwoWayCoupling[float64]("f64")
  testTwoWayCoupling[float32]("f32")
  testSnowAndVonMises[float64]("f64")
  testSnowAndVonMises[float32]("f32")
  testGranularCollapse[float64]("f64")
  testGranularCollapse[float32]("f32")
  testZeroAlloc[float64]("f64")
  testZeroAlloc[float32]("f32")
