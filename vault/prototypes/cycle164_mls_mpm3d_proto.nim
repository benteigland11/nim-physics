## Cycle 164 (Slot 0) Live Prototype: 3D MLS-MPM + Exact Signed 3x3 SVD + Constitutive Models
import std/[math, strformat]

type
  V3[T: SomeFloat] = object
    x, y, z: T
  M3[T: SomeFloat] = object
    ## Column-major 3x3 matrix: c[col][row]
    c: array[3, array[3, T]]

func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`[T: SomeFloat](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func `*`[T: SomeFloat](s: T; a: V3[T]): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T: SomeFloat](a, b: V3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func norm[T: SomeFloat](a: V3[T]): T {.inline.} = sqrt(dot(a, a))

func eye3[T: SomeFloat](): M3[T] {.inline.} =
  result.c[0][0] = T(1); result.c[1][1] = T(1); result.c[2][2] = T(1)

func zero3[T: SomeFloat](): M3[T] {.inline.} = discard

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

func outer[T: SomeFloat](a, b: V3[T]): M3[T] {.inline.} =
  result.c[0] = [a.x*b.x, a.y*b.x, a.z*b.x]
  result.c[1] = [a.x*b.y, a.y*b.y, a.z*b.y]
  result.c[2] = [a.x*b.z, a.y*b.z, a.z*b.z]

func det[T: SomeFloat](m: M3[T]): T {.inline.} =
  m.c[0][0]*(m.c[1][1]*m.c[2][2] - m.c[2][1]*m.c[1][2]) -
  m.c[1][0]*(m.c[0][1]*m.c[2][2] - m.c[2][1]*m.c[0][2]) +
  m.c[2][0]*(m.c[0][1]*m.c[1][2] - m.c[1][1]*m.c[0][2])

func frob[T: SomeFloat](m: M3[T]): T {.inline.} =
  var s = T(0)
  for j in 0..2:
    for i in 0..2: s += m.c[j][i] * m.c[j][i]
  sqrt(s)

func diag3[T: SomeFloat](s: V3[T]): M3[T] {.inline.} =
  result.c[0][0] = s.x; result.c[1][1] = s.y; result.c[2][2] = s.z

func givens[T: SomeFloat](a, b: T): (T, T) {.inline.} =
  ## Exact Givens rotation (c, s) such that [c s; -s c] * [a; b] = [r; 0]
  if b == T(0): return (T(1), T(0))
  if a == T(0): return (T(0), if b >= T(0): T(1) else: T(-1))
  let h = hypot(a, b)
  (a / h, b / h)

func signedSvd3*[T: SomeFloat](F: M3[T]): tuple[U: M3[T], S: V3[T], V: M3[T]] =
  ## Exact Signed 3x3 SVD: F = U * diag(S) * V^T
  ## Guarantees: det(U) = +1, det(V) = +1, S.x >= S.y >= |S.z|, sign(S.z) = sign(det(F)).
  ## Algorithm: Cyclic Jacobi on F^T*F -> V in SO(3), column sort, Givens QR on B = F*V -> U in SO(3).
  var scale = T(0)
  for j in 0..2:
    for i in 0..2:
      let a = abs(F.c[j][i])
      if a > scale: scale = a
  if scale == T(0):
    return (eye3[T](), v3(T(0), T(0), T(0)), eye3[T]())

  let invScale = T(1) / scale
  var Fn = F * invScale

  # Symmetric A = Fn^T * Fn
  var A = trans(Fn) * Fn
  var V = eye3[T]()

  # Cyclic Jacobi on 3x3 symmetric A (12 sweeps = quadratic convergence to machine eps)
  for sweep in 0..<12:
    var offMax = T(0)
    for pair in [(0, 1), (0, 2), (1, 2)]:
      let p = pair[0]
      let q = pair[1]
      let apq = A.c[q][p]
      if abs(apq) > offMax: offMax = abs(apq)
      if abs(apq) <= T(1e-30): continue
      let app = A.c[p][p]
      let aqq = A.c[q][q]
      let tau = (aqq - app) / (T(2) * apq)
      let t = if tau >= T(0): T(1) / (tau + sqrt(T(1) + tau*tau))
              else: T(-1) / (-tau + sqrt(T(1) + tau*tau))
      let c = T(1) / sqrt(T(1) + t*t)
      let s = t * c
      # Update A = G^T * A * G
      let r = 3 - p - q
      let arp = A.c[p][r]
      let arq = A.c[q][r]
      A.c[p][p] = app - t * apq
      A.c[q][q] = aqq + t * apq
      A.c[q][p] = T(0); A.c[p][q] = T(0)
      let nrp = c * arp - s * arq
      let nrq = s * arp + c * arq
      A.c[p][r] = nrp; A.c[r][p] = nrp
      A.c[q][r] = nrq; A.c[r][q] = nrq
      # Update V = V * G
      for i in 0..2:
        let vip = V.c[p][i]
        let viq = V.c[q][i]
        V.c[p][i] = c * vip - s * viq
        V.c[q][i] = s * vip + c * viq
    if offMax <= T(1e-15) and sizeof(T) == 8: break
    if offMax <= T(1e-7) and sizeof(T) == 4: break

  # B = Fn * V; sort columns by descending squared norm, preserving det(V) = +1
  var B = Fn * V
  var nrm2: array[3, T]
  for j in 0..2:
    nrm2[j] = B.c[j][0]*B.c[j][0] + B.c[j][1]*B.c[j][1] + B.c[j][2]*B.c[j][2]

  template swapCols(j1, j2: int) =
    swap(nrm2[j1], nrm2[j2])
    for i in 0..2:
      swap(B.c[j1][i], B.c[j2][i])
      swap(V.c[j1][i], V.c[j2][i])
      # Negate j2 to keep det(V) = +1
      B.c[j2][i] = -B.c[j2][i]
      V.c[j2][i] = -V.c[j2][i]

  if nrm2[0] < nrm2[1]: swapCols(0, 1)
  if nrm2[0] < nrm2[2]: swapCols(0, 2)
  if nrm2[1] < nrm2[2]: swapCols(1, 2)

  # Givens QR of B = U * R (since columns of B are orthogonal, R is diagonal!)
  var U = eye3[T]()
  var R = B
  template applyGivens(row1, row2, col: int) =
    let (c, s) = givens(R.c[col][row1], R.c[col][row2])
    # R = G * R (left multiply on rows row1, row2)
    for j in col..2:
      let r1 = R.c[j][row1]
      let r2 = R.c[j][row2]
      R.c[j][row1] = c * r1 + s * r2
      R.c[j][row2] = -s * r1 + c * r2
    # U = U * G^T (right multiply on cols row1, row2)
    for i in 0..2:
      let u1 = U.c[row1][i]
      let u2 = U.c[row2][i]
      U.c[row1][i] = c * u1 + s * u2
      U.c[row2][i] = -s * u1 + c * u2

  applyGivens(0, 1, 0)
  applyGivens(0, 2, 0)
  applyGivens(1, 2, 1)

  var s0 = R.c[0][0] * scale
  var s1 = R.c[1][1] * scale
  var s2 = R.c[2][2] * scale

  # Make s0 >= 0, s1 >= 0 while preserving det(U) = +1
  if s0 < T(0):
    s0 = -s0; s2 = -s2
    for i in 0..2: U.c[0][i] = -U.c[0][i]; U.c[2][i] = -U.c[2][i]
  if s1 < T(0):
    s1 = -s1; s2 = -s2
    for i in 0..2: U.c[1][i] = -U.c[1][i]; U.c[2][i] = -U.c[2][i]

  # Ensure det(U) == +1 (Givens starts from eye3 so det(U)=+1 already, guard against numerical sign)
  if det(U) < T(0):
    s2 = -s2
    for i in 0..2: U.c[2][i] = -U.c[2][i]

  (U, v3(s0, s1, s2), V)

proc testSvd[T: SomeFloat](label: string) =
  var seed: uint64 = 0x123456789abcdef'u64
  proc randU(): T =
    seed = seed * 6364136223846793005'u64 + 1442695040888963407'u64
    T(float64(seed shr 11) * (1.0 / 9007199254740992.0)) * T(2) - T(1)

  var maxRec = T(0)
  var maxOrthU = T(0)
  var maxOrthV = T(0)
  var maxDetErr = T(0)
  var cases = 0

  proc checkMat(F: M3[T]) =
    inc cases
    let (U, S, V) = signedSvd3(F)
    let rec = U * diag3(S) * trans(V)
    let fNorm = max(frob(F), T(1))
    let rErr = frob(F - rec) / fNorm
    let oU = frob(trans(U) * U - eye3[T]())
    let oV = frob(trans(V) * V - eye3[T]())
    let dErr = max(abs(det(U) - T(1)), abs(det(V) - T(1)))
    if rErr > maxRec: maxRec = rErr
    if oU > maxOrthU: maxOrthU = oU
    if oV > maxOrthV: maxOrthV = oV
    if dErr > maxDetErr: maxDetErr = dErr
    doAssert S.x >= S.y - T(1e-5) * max(S.x, T(1))
    doAssert S.y >= abs(S.z) - T(1e-5) * max(S.x, T(1))

  # Special adversarial matrices
  checkMat(zero3[T]())
  checkMat(eye3[T]())
  checkMat(eye3[T]() * T(-1)) # pure inversion
  checkMat(eye3[T]() * T(2.5)) # repeated singular values
  # Rank-1
  checkMat(outer(v3(T(1), T(2), T(-3)), v3(T(0.5), T(-1), T(2))))
  # Rank-2
  checkMat(outer(v3(T(1), T(0), T(0)), v3(T(0), T(1), T(0))) + outer(v3(T(0), T(2), T(1)), v3(T(1), T(0), T(-1))))
  # Ill-conditioned kappa = 1e6
  checkMat(diag3(v3(T(1e3), T(1), T(1e-3))))
  checkMat(diag3(v3(T(1e3), T(1), T(-1e-3))))

  # 5000 random matrices (including inverted and near-singular)
  for k in 0..<5000:
    var F: M3[T]
    for j in 0..2:
      for i in 0..2:
        F.c[j][i] = randU() * T(3)
    if k mod 10 == 0:
      # Make near-singular
      for i in 0..2: F.c[2][i] = F.c[0][i] * T(0.5) + F.c[1][i] * T(0.5) + randU() * T(1e-5)
    checkMat(F)

  echo fmt"[SVD {label}] cases={cases} maxRelRec={maxRec:.3e} maxOrthU={maxOrthU:.3e} maxOrthV={maxOrthV:.3e} maxDetErr={maxDetErr:.3e}"

# --- 3D MLS-MPM Prototype ---
type
  MatKind = enum
    mkElastic, mkSnow, mkSand, mkVonMises

  Particle[T: SomeFloat] = object
    x, v: V3[T]
    C, F: M3[T]
    m, vol0, Jp: T
    kind: MatKind

proc fixedCorotatedTau[T: SomeFloat](F: M3[T]; mu, lam: T): M3[T] =
  let (U, S, V) = signedSvd3(F)
  let R = U * trans(V)
  let J = S.x * S.y * S.z
  let t1 = (F - R) * trans(F) * (T(2) * mu)
  let p = lam * (J - T(1)) * J
  var res = t1
  res.c[0][0] += p; res.c[1][1] += p; res.c[2][2] += p
  res

proc druckerPragerStep[T: SomeFloat](F: var M3[T]; mu, lam, sinPhi: T): M3[T] =
  let (U, S, V) = signedSvd3(F)
  let sMin = T(1e-5)
  let e0 = ln(max(S.x, sMin))
  let e1 = ln(max(S.y, sMin))
  let e2 = ln(max(S.z, sMin))
  let trE = e0 + e1 + e2
  let meanE = trE / T(3)
  let d0 = e0 - meanE
  let d1 = e1 - meanE
  let d2 = e2 - meanE
  let devNorm = sqrt(d0*d0 + d1*d1 + d2*d2)
  let alpha = sqrt(T(2) / T(3)) * (T(2) * sinPhi) / (T(3) - sinPhi)

  var pe0, pe1, pe2: T
  if trE > T(0) or devNorm <= T(1e-12):
    if trE >= T(0):
      pe0 = T(0); pe1 = T(0); pe2 = T(0)
    else:
      pe0 = e0; pe1 = e1; pe2 = e2
  else:
    let dg = devNorm + ((T(3)*lam + T(2)*mu) / (T(2)*mu)) * alpha * trE
    if dg <= T(0):
      pe0 = e0; pe1 = e1; pe2 = e2
    else:
      let scale = dg / devNorm
      pe0 = e0 - scale * d0
      pe1 = e1 - scale * d1
      pe2 = e2 - scale * d2
  F = U * diag3(v3(exp(pe0), exp(pe1), exp(pe2))) * trans(V)
  let trPE = pe0 + pe1 + pe2
  let tDiag = v3(T(2)*mu*pe0 + lam*trPE, T(2)*mu*pe1 + lam*trPE, T(2)*mu*pe2 + lam*trPE)
  U * diag3(tDiag) * trans(U)

proc testMomentumConservation[T: SomeFloat](label: string) =
  ## Two elastic cubes colliding off-center in free space (no gravity, no boundaries)
  ## APIC MLS-MPM must conserve linear P and angular L = sum m*(x x v) + sum m*(D * omega)
  ## Note: for APIC, total angular momentum is sum_p m_p * (x_p x v_p + L_affine_p),
  ## where L_affine_p = (D_p * C_p^T)_skew = (h^2/4) * (C_21 - C_12, C_02 - C_20, C_10 - C_01).
  const N = 24
  let h = T(0.1)
  let invH = T(1) / h
  let dt = T(1e-3)
  let E = T(5e4)
  let nu = T(0.25)
  let mu = E / (T(2) * (T(1) + nu))
  let lam = E * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  let rho = T(1000)
  let vol0 = (h * T(0.5)) * (h * T(0.5)) * (h * T(0.5))
  let pm = rho * vol0

  var pts: seq[Particle[T]]
  # Cube 1 moving +x, offset +y
  for ix in 0..<4:
    for iy in 0..<4:
      for iz in 0..<4:
        pts.add Particle[T](
          x: v3(T(0.65) + T(ix)*h*T(0.5), T(1.15) + T(iy)*h*T(0.5), T(1.0) + T(iz)*h*T(0.5)),
          v: v3(T(1.5), T(0.0), T(0.0)),
          C: zero3[T](), F: eye3[T](), m: pm, vol0: vol0, Jp: T(1), kind: mkElastic
        )
  # Cube 2 moving -x, offset -y (off-center glancing impact -> induces spin!)
  for ix in 0..<4:
    for iy in 0..<4:
      for iz in 0..<4:
        pts.add Particle[T](
          x: v3(T(1.35) + T(ix)*h*T(0.5), T(1.05) + T(iy)*h*T(0.5), T(1.0) + T(iz)*h*T(0.5)),
          v: v3(T(-1.5), T(0.0), T(0.0)),
          C: zero3[T](), F: eye3[T](), m: pm, vol0: vol0, Jp: T(1), kind: mkElastic
        )

  proc computeMomenta(): (V3[T], V3[T]) =
    var P = v3(T(0), T(0), T(0))
    var L = v3(T(0), T(0), T(0))
    let D = T(0.25) * h * h
    for p in pts:
      P = P + p.v * p.m
      # L_affine = m * D * (C[1][2] - C[2][1], C[2][0] - C[0][2], C[0][1] - C[1][0])
      # Remember C.c[col][row] = C_{row, col}: (x_i - x_p) x (C (x_i - x_p)) summed with w_ip
      # = D * (C_{2,1} - C_{1,2}, C_{0,2} - C_{2,0}, C_{1,0} - C_{0,1})
      let lAff = v3(p.C.c[1][2] - p.C.c[2][1],
                    p.C.c[2][0] - p.C.c[0][2],
                    p.C.c[0][1] - p.C.c[1][0]) * (p.m * D)
      L = L + cross(p.x, p.v) * p.m + lAff
    (P, L)

  let (P0, L0) = computeMomenta()
  var gridM = newSeq[T](N*N*N)
  var gridP = newSeq[V3[T]](N*N*N)

  for step in 0..<200:
    for i in 0..<gridM.len:
      gridM[i] = T(0)
      gridP[i] = v3(T(0), T(0), T(0))

    # P2G
    for idx in 0..<pts.len:
      let p = pts[idx]
      let g = p.x * invH
      let bx = int(floor(g.x - T(0.5)))
      let by = int(floor(g.y - T(0.5)))
      let bz = int(floor(g.z - T(0.5)))
      let fx = g.x - T(bx); let fy = g.y - T(by); let fz = g.z - T(bz)
      let wx = [T(0.5)*(T(1.5)-fx)*(T(1.5)-fx), T(0.75)-(fx-T(1))*(fx-T(1)), T(0.5)*(fx-T(0.5))*(fx-T(0.5))]
      let wy = [T(0.5)*(T(1.5)-fy)*(T(1.5)-fy), T(0.75)-(fy-T(1))*(fy-T(1)), T(0.5)*(fy-T(0.5))*(fy-T(0.5))]
      let wz = [T(0.5)*(T(1.5)-fz)*(T(1.5)-fz), T(0.75)-(fz-T(1))*(fz-T(1)), T(0.5)*(fz-T(0.5))*(fz-T(0.5))]
      let tau = fixedCorotatedTau(p.F, mu, lam)
      let stress = tau * (-dt * T(4) * invH * invH * p.vol0)
      let Q = stress + p.C * p.m
      for a in 0..2:
        for b in 0..2:
          for c in 0..2:
            let w = wx[a] * wy[b] * wz[c]
            let d = v3((T(a) - fx)*h, (T(b) - fy)*h, (T(c) - fz)*h)
            let gi = ((bx + a)*N + (by + b))*N + (bz + c)
            gridM[gi] += w * p.m
            gridP[gi] = gridP[gi] + (p.v * p.m + Q * d) * w

    # Grid update (free space: v = p / m)
    for i in 0..<gridM.len:
      if gridM[i] > T(0):
        gridP[i] = gridP[i] * (T(1) / gridM[i])

    # G2P
    for idx in 0..<pts.len:
      let g = pts[idx].x * invH
      let bx = int(floor(g.x - T(0.5)))
      let by = int(floor(g.y - T(0.5)))
      let bz = int(floor(g.z - T(0.5)))
      let fx = g.x - T(bx); let fy = g.y - T(by); let fz = g.z - T(bz)
      let wx = [T(0.5)*(T(1.5)-fx)*(T(1.5)-fx), T(0.75)-(fx-T(1))*(fx-T(1)), T(0.5)*(fx-T(0.5))*(fx-T(0.5))]
      let wy = [T(0.5)*(T(1.5)-fy)*(T(1.5)-fy), T(0.75)-(fy-T(1))*(fy-T(1)), T(0.5)*(fy-T(0.5))*(fy-T(0.5))]
      let wz = [T(0.5)*(T(1.5)-fz)*(T(1.5)-fz), T(0.75)-(fz-T(1))*(fz-T(1)), T(0.5)*(fz-T(0.5))*(fz-T(0.5))]
      var nv = v3(T(0), T(0), T(0))
      var nC = zero3[T]()
      for a in 0..2:
        for b in 0..2:
          for c in 0..2:
            let w = wx[a] * wy[b] * wz[c]
            let d = v3((T(a) - fx)*h, (T(b) - fy)*h, (T(c) - fz)*h)
            let gi = ((bx + a)*N + (by + b))*N + (bz + c)
            let gv = gridP[gi]
            nv = nv + gv * w
            nC = nC + outer(gv, d) * (w * T(4) * invH * invH)
      pts[idx].v = nv
      pts[idx].C = nC
      pts[idx].x = pts[idx].x + nv * dt
      pts[idx].F = (eye3[T]() + nC * dt) * pts[idx].F

  let (P1, L1) = computeMomenta()
  echo fmt"[MLS-MPM Momentum {label}] |dP|={norm(P1 - P0):.3e} |dL|={norm(L1 - L0):.3e} |L0|={norm(L0):.3e}"

proc testDruckerPragerCone[T: SomeFloat](label: string) =
  let E = T(1e5); let nu = T(0.3)
  let mu = E / (T(2)*(T(1)+nu))
  let lam = E*nu / ((T(1)+nu)*(T(1)-T(2)*nu))
  let phi = T(30.0 * PI / 180.0)
  let sinPhi = sin(phi)
  let alpha = sqrt(T(2)/T(3)) * (T(2)*sinPhi) / (T(3) - sinPhi)

  # 1. Pure tension -> must return F = I and tau = 0
  var Ft = diag3(v3(T(1.1), T(1.1), T(1.1)))
  let tauT = druckerPragerStep(Ft, mu, lam, sinPhi)
  doAssert frob(tauT) < T(1e-10)
  doAssert frob(Ft - eye3[T]()) < T(1e-6)

  # 2. High shear under compression -> must project exactly onto yield cone
  var Fs = diag3(v3(T(1.2), T(0.9), T(0.7))) # tr(ln S) < 0, large deviatoric
  let tauS = druckerPragerStep(Fs, mu, lam, sinPhi)
  let (_, Ss, _) = signedSvd3(Fs)
  let e = v3(ln(Ss.x), ln(Ss.y), ln(Ss.z))
  let trE = e.x + e.y + e.z
  let d = v3(e.x - trE/T(3), e.y - trE/T(3), e.z - trE/T(3))
  let coneRes = norm(d) + ((T(3)*lam + T(2)*mu)/(T(2)*mu)) * alpha * trE
  echo fmt"[DP Cone {label}] tension|tau|={frob(tauT):.3e} shearConeResidual={coneRes:.3e} |tauS|={frob(tauS):.3e}"

testSvd[float64]("f64")
testSvd[float32]("f32")
testMomentumConservation[float64]("f64")
testMomentumConservation[float32]("f32")
testDruckerPragerCone[float64]("f64")
testDruckerPragerCone[float32]("f32")
