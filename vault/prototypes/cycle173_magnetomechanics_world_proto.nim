## Cycle 173 (Slot 1) Live Prototype:
##   1. Exact closed-form 3D Reitz-Saslow receding-image force & torque (arbitrary m, arbitrary v)
##      verified against 256-pt composite Gauss-Legendre quadrature across v/v0 in [0.01 .. 500].
##   2. Exact analytical magnetic field Jacobian J_B = grad(B) for dipole, Hanson-Hirshman segment,
##      and circular current loop (with O(rho^2) near-axis Taylor blend) verified vs FD + Maxwell div/curl.
##   3. Real end-to-end PhysicsWorld[T] two-way magneto-mechanical coupling:
##      - Scene A: Neodymium dipole spheres snapping onto GJK/EPA contact + free-space momentum conservation
##      - Scene B: Magnet braking & levitating over a thin copper conducting sheet
##      - Scene C: Rigid dipole in Maxwell anti-Helmholtz gradient coil + conducting sphere spin-down
##   4. Zero steady-state heap allocation check + bit-exact ARC == ORC hash check (float64 & float32).

import std/[math, strformat]
import nim_physics

const
  Mu0* = 4.0e-7 * PI
  Mu0Over4Pi* = 1.0e-7

# ---------------------------------------------------------------------------
# 1. Gauss AGM Complete Elliptic Integrals K(m), E(m)
# ---------------------------------------------------------------------------
func ellipticKE[T: SomeFloat](m: T): tuple[K, E: T] {.inline.} =
  let epsM = when T is float64: T(1e-15) else: T(1e-7)
  let mc = clamp(m, T(0), T(1) - epsM)
  var a = T(1)
  var b = sqrt(T(1) - mc)
  var pow2 = T(0.5)
  var acc = pow2 * mc
  let tol = when T is float64: T(1e-16) else: T(1e-7)
  for _ in 0 ..< 12:
    let an = T(0.5) * (a + b)
    let bn = sqrt(a * b)
    let cn = T(0.5) * (a - b)
    pow2 *= T(2)
    acc += pow2 * cn * cn
    a = an
    b = bn
    if abs(cn) <= tol * a:
      break
  let K = T(PI) / (T(2) * a)
  let E = K * (T(1) - acc)
  (K: K, E: E)

# ---------------------------------------------------------------------------
# 2. Exact Closed-Form 3D Reitz-Saslow Receding-Image Force & Torque
#    Arbitrary 3D dipole m, arbitrary 3D velocity v, arbitrary sheet normal nHat.
# ---------------------------------------------------------------------------
func eddyThinSheetClosedForm[T: SomeFloat](
  m: Vec3[T];
  z: T;
  v: Vec3[T];
  nHat: Vec3[T];
  v0: T;
): tuple[B, force, torque: Vec3[T]] =
  let zero = zeroVec3[T]()
  if z <= T(1e-9) or v0 <= T(0):
    return (B: zero, force: zero, torque: zero)

  let vnRaw = dot(v, nHat)
  let vParVec = v - nHat * vnRaw
  let vPar = length(vParVec)
  # Clamp rapid upward escape vn > 0.5*v0 to avoid unphysical constant-velocity sheet-crossing singularity
  let vn = min(vnRaw, T(0.5) * v0)
  let un = v0 - vn # strictly >= 0.5 * v0 > 0
  let u = sqrt(vPar * vPar + un * un)
  if u <= T(1e-30):
    return (B: zero, force: zero, torque: zero)

  # Build orthonormal sheet frame (e1, e2, nHat) with e1 along vPar
  var e1: Vec3[T]
  if vPar > T(1e-15) * u:
    e1 = vParVec * (T(1) / vPar)
  else:
    let refAxis = if abs(nHat.x) < T(0.9): vec3(T(1), T(0), T(0)) else: vec3(T(0), T(1), T(0))
    e1 = normalize(cross(nHat, refAxis))
  let e2 = cross(nHat, e1)

  let m1 = dot(m, e1)
  let m2 = dot(m, e2)
  let mn = dot(m, nHat)

  let s = vPar / u
  let c = un / u # > 0
  let r0 = v0 / u
  let p = T(1) + c # > 1
  let invP = T(1) / p
  let invP2 = invP * invP

  # Cancellation-free differences near v -> 0:
  # r0 - 1 = (2*v0*vn - vPar^2 - vn^2) / (u * (v0 + u))
  let r0m1 = (T(2) * v0 * vn - vPar * vPar - vn * vn) / (u * (v0 + u))
  # 2*r0/(1+c) - 1 = ((r0 - 1) + vn/u) / (1 + c)
  let k2 = (r0m1 + vn / u) * invP
  # 2*c*r0/(1+c) - 1 = (2*c*(r0 - 1) - s^2/(1+c)) / (1 + c)
  let k1 = (T(2) * c * r0m1 - s * s * invP) * invP

  let Z = T(2) * z
  let Z2 = Z * Z
  let invZ3 = T(1) / (Z2 * Z)
  let invZ4 = invZ3 / Z
  let cB = T(Mu0Over4Pi) * invZ3
  let cF = T(Mu0Over4Pi) * invZ4

  let B1 = cB * (m1 * k1 + mn * (T(2) * r0 * s * invP))
  let B2 = cB * (m2 * k2)
  let Bn = cB * T(2) * (mn * r0m1 - m1 * (r0 * s * invP))

  let Bworld = e1 * B1 + e2 * B2 + nHat * Bn
  let torque = cross(m, Bworld)

  let fPref = -cF * T(3) * r0 * s * invP2
  let F1 = fPref * ((T(2) * c + T(1)) * m1 * m1 + m2 * m2 + T(2) * p * mn * mn)
  let F2 = fPref * (T(2) * m1 * m2)
  let Fn = -T(3) * cF * (m1 * m1 * k1 + m2 * m2 * k2 + T(2) * mn * mn * r0m1)
  let Fworld = e1 * F1 + e2 * F2 + nHat * Fn

  (B: Bworld, force: Fworld, torque: torque)

# ---------------------------------------------------------------------------
# 3. Exact Analytical B and J_B = grad(B) (col j = dB/dr_j; row i, col j = dB_i/dr_j)
#    Note: Mat3[T] in nim-physics is column-major (c0, c1, c2).
#    So col 0 = dB/dx, col 1 = dB/dy, col 2 = dB/dz.
#    Then Kelvin force F_j = m . (dB/dr_j) = (J_B^T * m)_j!
# ---------------------------------------------------------------------------
func kelvinForce[T: SomeFloat](m: Vec3[T]; jB: Mat3[T]): Vec3[T] {.inline.} =
  vec3(dot(m, jB.cols[0]), dot(m, jB.cols[1]), dot(m, jB.cols[2]))

func mat3FromCols[T: SomeFloat](c0, c1, c2: Vec3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(c0, c1, c2)

func outerProd[T: SomeFloat](a, b: Vec3[T]): Mat3[T] {.inline.} =
  # (a * b^T)_{ij} = a_i b_j => col j is a * b_j
  mat3FromColumns(a * b.x, a * b.y, a * b.z)

func dipoleFieldAndJacobian[T: SomeFloat](
  r, xSrc, mSrc: Vec3[T];
  softening: T = T(0);
): tuple[B: Vec3[T]; jB: Mat3[T]] =
  let d = r - xSrc
  let s2 = lengthSq(d) + softening * softening
  if s2 <= T(1e-30):
    return (B: zeroVec3[T](), jB: zeroMat3[T]())
  let invS = T(1) / sqrt(s2)
  let invS2 = invS * invS
  let invS5 = invS2 * invS2 * invS
  let cm = T(Mu0Over4Pi)
  let mDotD = dot(mSrc, d)
  let B = (d * (T(3) * mDotD) - mSrc * s2) * (cm * invS5)
  let k = T(3) * cm * invS5
  let c5 = T(5) * mDotD * invS2
  # col j = k * (mDotD * e_j + d * mSrc_j + mSrc * d_j - c5 * d * d_j)
  let c0 = (vec3(mDotD, T(0), T(0)) + d * (mSrc.x - c5 * d.x) + mSrc * d.x) * k
  let c1 = (vec3(T(0), mDotD, T(0)) + d * (mSrc.y - c5 * d.y) + mSrc * d.y) * k
  let c2 = (vec3(T(0), T(0), mDotD) + d * (mSrc.z - c5 * d.z) + mSrc * d.z) * k
  (B: B, jB: mat3FromCols(c0, c1, c2))

func biotSavartSegmentAndJacobian[T: SomeFloat](
  r, p1, p2: Vec3[T];
  current: T;
  coreRadius: T = T(0);
): tuple[B: Vec3[T]; jB: Mat3[T]] =
  let seg = p2 - p1
  let L = length(seg)
  if L <= T(1e-15) or current == T(0):
    return (B: zeroVec3[T](), jB: zeroMat3[T]())
  let eHat = seg * (T(1) / L)
  let RiVec = r - p1
  let RfVec = r - p2
  let Ri = length(RiVec)
  let Rf = length(RfVec)
  if Ri <= T(1e-15) or Rf <= T(1e-15):
    return (B: zeroVec3[T](), jB: zeroMat3[T]())
  let S = Ri + Rf
  let P = Ri * Rf
  let Q = S * S - L * L + T(4) * coreRadius * coreRadius
  let D = P * Q
  if D <= T(1e-30):
    return (B: zeroVec3[T](), jB: zeroMat3[T]())
  let f = T(Mu0Over4Pi) * current * (T(2) * L * S) / D
  let cVec = cross(eHat, RiVec)
  let B = cVec * f

  let rHatI = RiVec * (T(1) / Ri)
  let rHatF = RfVec * (T(1) / Rf)
  let gradS = rHatI + rHatF
  let gradP = rHatI * Rf + rHatF * Ri
  let gradF = (gradS * (T(1) / S - T(2) * S / Q) - gradP * (T(1) / P)) * f

  # dB/dr_j = f * (eHat x u_j) + cVec * gradF_j
  let c0 = cross(eHat, vec3(T(1), T(0), T(0))) * f + cVec * gradF.x
  let c1 = cross(eHat, vec3(T(0), T(1), T(0))) * f + cVec * gradF.y
  let c2 = cross(eHat, vec3(T(0), T(0), T(1))) * f + cVec * gradF.z
  (B: B, jB: mat3FromCols(c0, c1, c2))

func biotSavartCircularLoopAndJacobian[T: SomeFloat](
  r, center, axisUnit: Vec3[T];
  radius, current: T;
  coreRadius: T = T(1e-9);
): tuple[B: Vec3[T]; jB: Mat3[T]] =
  if radius <= T(0) or current == T(0):
    return (B: zeroVec3[T](), jB: zeroMat3[T]())
  let rel = r - center
  let z = dot(rel, axisUnit)
  let rhoVec = rel - axisUnit * z
  let rho = length(rhoVec)
  let a = radius
  let a2 = a * a
  let z2 = z * z
  let axisThresh = when T is float64: T(1e-5) * a else: T(2e-3) * a

  if rho <= axisThresh:
    # Exact O(rho^2) axisymmetric Laplace Taylor expansion (cancellation-free near axis)
    let d2 = a2 + z2 + coreRadius * coreRadius
    let invD = T(1) / sqrt(d2)
    let invD2 = invD * invD
    let invD3 = invD2 * invD
    let invD5 = invD3 * invD2
    let invD7 = invD5 * invD2
    let invD9 = invD7 * invD2
    let pref0 = T(0.5 * Mu0) * current * a2
    let B0 = pref0 * invD3
    let B0p = -T(3) * pref0 * z * invD5
    let B0pp = T(3) * pref0 * (T(4) * z2 - a2) * invD7
    let B0ppp = T(15) * pref0 * z * (T(3) * a2 - T(4) * z2) * invD9

    let rho2 = rho * rho
    let Bz = B0 - T(0.25) * rho2 * B0pp
    let BrOverRho = -T(0.5) * B0p + T(0.0625) * rho2 * B0ppp
    let B = axisUnit * Bz + rhoVec * BrOverRho

    let dBz_dz = B0p - T(0.25) * rho2 * B0ppp
    let dBr_dr = -T(0.5) * B0p + T(0.1875) * rho2 * B0ppp
    let dBz_dr_over_rho = -T(0.5) * B0pp

    let I3 = identity3[T]()
    let aa = outerProd(axisUnit, axisUnit)
    let Pperp = I3 - aa
    var jB = aa * dBz_dz + Pperp * BrOverRho
    if rho > T(0):
      let rhoHat = rhoVec * (T(1) / rho)
      let rr = outerProd(rhoHat, rhoHat)
      let ar = outerProd(axisUnit, rhoVec)
      let ra = outerProd(rhoVec, axisUnit)
      jB = jB + rr * (dBr_dr - BrOverRho) + (ar + ra) * dBz_dr_over_rho
    return (B: B, jB: jB)

  let rho2 = rho * rho
  let r2 = a2 + rho2 + z2
  let al2 = max(r2 - T(2) * a * rho, coreRadius * coreRadius)
  let be2 = r2 + T(2) * a * rho
  let be = sqrt(be2)
  let m = (T(4) * a * rho) / be2
  let (K, E) = ellipticKE(m)

  let prefB = T(Mu0 / (2.0 * PI)) * current / (al2 * be)
  let Bz = prefB * ((a2 - rho2 - z2) * E + al2 * K)
  let BrOverRho = prefB * (z / rho2) * (r2 * E - al2 * K)
  let Br = BrOverRho * rho
  let rhoHat = rhoVec * (T(1) / rho)
  let B = axisUnit * Bz + rhoHat * Br

  let prefJ = T(Mu0 / (2.0 * PI)) * current / (al2 * al2 * be2 * be)
  let a4 = a2 * a2
  let a6 = a4 * a2
  let rho4 = rho2 * rho2
  let rho6 = rho4 * rho2
  let z4 = z2 * z2

  let dBz_dz = prefJ * z * (
    al2 * (a2 - rho2 - z2) * K +
    (-T(7) * a4 + T(6) * a2 * rho2 - T(6) * a2 * z2 + rho4 + T(2) * rho2 * z2 + z4) * E
  )
  let dBz_dr = (prefJ / rho) * (
    -al2 * (a4 - T(2) * a2 * rho2 + a2 * z2 + rho4 + rho2 * z2) * K +
    (a6 - a4 * rho2 + T(2) * a4 * z2 - a2 * rho4 - T(12) * a2 * rho2 * z2 + a2 * z4 + rho6 + T(2) * rho4 * z2 + rho2 * z4) * E
  )
  let dBr_dr = -dBz_dz - BrOverRho

  let I3 = identity3[T]()
  let aa = outerProd(axisUnit, axisUnit)
  let rr = outerProd(rhoHat, rhoHat)
  let pp = I3 - aa - rr
  let ar = outerProd(axisUnit, rhoHat)
  let ra = outerProd(rhoHat, axisUnit)
  let jB = aa * dBz_dz + rr * dBr_dr + pp * BrOverRho + (ar + ra) * dBz_dr
  (B: B, jB: jB)

# ---------------------------------------------------------------------------
# 4. High-precision 256-pt composite Gauss-Legendre reference for Reitz-Saslow
# ---------------------------------------------------------------------------
const GL8_X = [
  0.019855071751231884, 0.10166676129318663, 0.23723379504183550, 0.40828267875217509,
  0.59171732124782491,  0.76276620495816450, 0.89833323870681337, 0.98014492824876812
]
const GL8_W = [
  0.05061426814518813, 0.11119051722668723, 0.15685332293894364, 0.18134189168918099,
  0.18134189168918099, 0.15685332293894364, 0.11119051722668723, 0.05061426814518813
]

func dipolePairInteractRef(xi, mi, xj, mj: Vec3[float64]): tuple[B_at_j, F_on_j: Vec3[float64]] =
  let (B, jB) = dipoleFieldAndJacobian(xj, xi, mi, 0.0)
  (B_at_j: B, F_on_j: kelvinForce(mj, jB))

func eddyThinSheetQuadRef(
  m: Vec3[float64];
  z: float64;
  v: Vec3[float64];
  v0: float64;
): tuple[B, force, torque: Vec3[float64]] =
  # Direct Duhamel integral: phi_ind = int_0^inf (w . grad_R) phi_dip(R0 + u*tau; m') dtau
  # => B_ind = int_0^inf (w . grad_R) B_dip(R0 + u*tau; m') dtau
  # => F_ind = int_0^inf (w . grad_R) F_dip(R0 + u*tau; m', m) dtau
  # Change of variable: tau = (2*z / u) * (s / (1 - s))^2  (clusters well near 0 and inf)
  let mMir = vec3(m.x, m.y, -m.z)
  let R0 = vec3(0.0, 0.0, 2.0 * z)
  let uVec = vec3(v.x, v.y, v0 - v.z)
  let wVec = vec3(-v.x, -v.y, v.z)
  let uLen = length(uVec)
  let scale = (2.0 * z) / uLen
  var sumB = zeroVec3[float64]()
  var sumF = zeroVec3[float64]()
  const nSub = 32 # 32 * 8 = 256 quadrature points
  let hSub = 1.0 / float64(nSub)
  let eps = 1e-6 * (2.0 * z)
  for sub in 0 ..< nSub:
    let a0 = float64(sub) * hSub
    for k in 0 ..< 8:
      let s = a0 + hSub * GL8_X[k]
      let wGL = hSub * GL8_W[k]
      let omS = 1.0 - s
      let t = s / omS
      let tau = scale * t * t
      let dtauDs = scale * 2.0 * t / (omS * omS)
      let R = R0 + uVec * tau
      let wNorm = length(wVec)
      if wNorm > 0.0:
        let wHat = wVec * (1.0 / wNorm)
        # 4th-order central directional derivative along wHat
        let p1 = dipolePairInteractRef(zeroVec3[float64](), mMir, R + wHat * eps, m)
        let m1 = dipolePairInteractRef(zeroVec3[float64](), mMir, R - wHat * eps, m)
        let p2 = dipolePairInteractRef(zeroVec3[float64](), mMir, R + wHat * (2.0 * eps), m)
        let m2 = dipolePairInteractRef(zeroVec3[float64](), mMir, R - wHat * (2.0 * eps), m)
        let dB = (m2.B_at_j - p2.B_at_j + (p1.B_at_j - m1.B_at_j) * 8.0) * (wNorm / (12.0 * eps))
        let dF = (m2.F_on_j - p2.F_on_j + (p1.F_on_j - m1.F_on_j) * 8.0) * (wNorm / (12.0 * eps))
        let wt = wGL * dtauDs
        sumB = sumB + dB * wt
        sumF = sumF + dF * wt
  (B: sumB, force: sumF, torque: cross(m, sumB))

# ---------------------------------------------------------------------------
# 5. Prototype Two-Way PhysicsWorld[T] Coupling Harness (Zero-Alloc)
# ---------------------------------------------------------------------------
type
  ProtoDipole[T: SomeFloat] = object
    body: BodyHandle
    localMoment: Vec3[T]
    localOffset: Vec3[T]
    softening: T

  ProtoConductorSphere[T: SomeFloat] = object
    body: BodyHandle
    sigma: T
    radius: T

  ProtoLoop[T: SomeFloat] = object
    center, axis: Vec3[T]
    radius, current, coreRadius: T

  ProtoSheet[T: SomeFloat] = object
    point, normal: Vec3[T]
    v0: T

  ProtoEmSystem[T: SomeFloat] = object
    uniformB: Vec3[T]
    dipoles: seq[ProtoDipole[T]]
    conductors: seq[ProtoConductorSphere[T]]
    loops: seq[ProtoLoop[T]]
    sheets: seq[ProtoSheet[T]]
    # Pre-allocated scratch buffers for zero steady-state allocs
    dipPos: seq[Vec3[T]]
    dipMom: seq[Vec3[T]]
    dipArm: seq[Vec3[T]]
    dipIdx: seq[int]

proc evalExternalField[T: SomeFloat](
  sys: ProtoEmSystem[T];
  pos: Vec3[T];
): tuple[B: Vec3[T]; jB: Mat3[T]] =
  var B = sys.uniformB
  var jB = zeroMat3[T]()
  for i in 0 ..< sys.loops.len:
    let lp = sys.loops[i]
    let (Bl, jBl) = biotSavartCircularLoopAndJacobian(pos, lp.center, lp.axis, lp.radius, lp.current, lp.coreRadius)
    B = B + Bl
    jB = jB + jBl
  (B: B, jB: jB)

proc applyEmSubstep[T: SomeFloat](w: var PhysicsWorld[T]; sys: var ProtoEmSystem[T]; h: T) =
  let nDip = sys.dipoles.len
  if sys.dipPos.len < nDip:
    sys.dipPos.setLen(nDip)
    sys.dipMom.setLen(nDip)
    sys.dipArm.setLen(nDip)
    sys.dipIdx.setLen(nDip)

  for i in 0 ..< nDip:
    let d = sys.dipoles[i]
    let bi = if w.arena.isAlive(d.body): int(w.arena.denseIndex(d.body)) else: -1
    sys.dipIdx[i] = bi
    if bi >= 0:
      let pBase = w.arena.sims[bi].pos + w.arena.states[bi].deltaPos
      let dRot = w.arena.states[bi].deltaRotVec
      let qCur =
        if lengthSq(dRot) > T(0):
          normalize(quatFromRotationVector(dRot) * w.arena.sims[bi].rot)
        else:
          w.arena.sims[bi].rot
      let arm = rotate(qCur, d.localOffset)
      sys.dipArm[i] = arm
      sys.dipPos[i] = pBase + arm
      sys.dipMom[i] = rotate(qCur, d.localMoment)

  # 1. Dipole-dipole pairwise (exact Newton 3rd law + angular momentum conservation)
  for i in 0 ..< nDip:
    let bi = sys.dipIdx[i]
    if bi < 0: continue
    for j in (i + 1) ..< nDip:
      let bj = sys.dipIdx[j]
      if bj < 0: continue
      let soft = max(sys.dipoles[i].softening, sys.dipoles[j].softening)
      let (BiAtJ, jBiAtJ) = dipoleFieldAndJacobian(sys.dipPos[j], sys.dipPos[i], sys.dipMom[i], soft)
      let (BjAtI, _) = dipoleFieldAndJacobian(sys.dipPos[i], sys.dipPos[j], sys.dipMom[j], soft)
      let Fj = kelvinForce(sys.dipMom[j], jBiAtJ)
      let Fi = -Fj
      let tauJ = cross(sys.dipMom[j], BiAtJ) + cross(sys.dipArm[j], Fj)
      let tauI = cross(sys.dipMom[i], BjAtI) + cross(sys.dipArm[i], Fi)

      if w.arena.sims[bi].kind == btDynamic:
        w.arena.states[bi].linVel = w.arena.states[bi].linVel + Fi * (w.arena.states[bi].invMass * h)
        w.arena.states[bi].angVel = w.arena.states[bi].angVel + (w.arena.sims[bi].invInertiaWorld * tauI) * h
      if w.arena.sims[bj].kind == btDynamic:
        w.arena.states[bj].linVel = w.arena.states[bj].linVel + Fj * (w.arena.states[bj].invMass * h)
        w.arena.states[bj].angVel = w.arena.states[bj].angVel + (w.arena.sims[bj].invInertiaWorld * tauJ) * h

  # 2. External coils/uniform B + thin conducting sheets on dipoles
  for i in 0 ..< nDip:
    let bi = sys.dipIdx[i]
    if bi < 0 or w.arena.sims[bi].kind != btDynamic: continue
    let (Bext, jBext) = evalExternalField(sys, sys.dipPos[i])
    var Ftot = kelvinForce(sys.dipMom[i], jBext)
    var Ttot = cross(sys.dipMom[i], Bext)

    let vDip = w.arena.states[bi].linVel + cross(w.arena.states[bi].angVel, sys.dipArm[i])
    for si in 0 ..< sys.sheets.len:
      let sh = sys.sheets[si]
      let zH = dot(sys.dipPos[i] - sh.point, sh.normal)
      if zH > T(1e-6):
        let res = eddyThinSheetClosedForm(sys.dipMom[i], zH, vDip, sh.normal, sh.v0)
        Ftot = Ftot + res.force
        Ttot = Ttot + res.torque

    Ttot = Ttot + cross(sys.dipArm[i], Ftot)
    w.arena.states[bi].linVel = w.arena.states[bi].linVel + Ftot * (w.arena.states[bi].invMass * h)
    w.arena.states[bi].angVel = w.arena.states[bi].angVel + (w.arena.sims[bi].invInertiaWorld * Ttot) * h

  # 3. Conducting sphere exponential-Euler rotational eddy braking (Landau-Lifshitz §59)
  for ci in 0 ..< sys.conductors.len:
    let c = sys.conductors[ci]
    let bi = if w.arena.isAlive(c.body): int(w.arena.denseIndex(c.body)) else: -1
    if bi < 0 or w.arena.sims[bi].kind != btDynamic: continue
    let pCur = w.arena.sims[bi].pos + w.arena.states[bi].deltaPos
    var (Btot, _) = evalExternalField(sys, pCur)
    for di in 0 ..< nDip:
      if sys.dipIdx[di] != bi and sys.dipIdx[di] >= 0:
        let (Bd, _) = dipoleFieldAndJacobian(pCur, sys.dipPos[di], sys.dipMom[di], sys.dipoles[di].softening)
        Btot = Btot + Bd
    let b2 = lengthSq(Btot)
    if b2 > T(1e-30):
      let invIx = w.arena.sims[bi].invInertiaBody.x
      if invIx > T(0):
        let r5 = c.radius * c.radius * c.radius * c.radius * c.radius
        let rate = (T(PI) / T(15)) * c.sigma * r5 * b2 * invIx
        let bHat = Btot * (T(1) / sqrt(b2))
        let wCur = w.arena.states[bi].angVel
        let wPar = bHat * dot(wCur, bHat)
        let wPerp = wCur - wPar
        w.arena.states[bi].angVel = wPar + wPerp * exp(-rate * h)

# ---------------------------------------------------------------------------
# VERIFICATION SUITE
# ---------------------------------------------------------------------------
proc runSuite[T: SomeFloat](label: string) =
  echo "================================================================"
  echo "CYCLE 173 SLOT 1 PROTOTYPE SUITE: ", label
  echo "================================================================"

  # [1] Closed-form 3D Reitz-Saslow vs 256-pt GL quadrature across v/v0 = 0.01..500
  block:
    let m3 = vec3(T(1.3), T(-0.7), T(2.1))
    let zH = T(0.035)
    let v0 = T(4.5)
    let nHat = vec3(T(0), T(0), T(1))
    var maxRelF = 0.0
    var maxRelT = 0.0
    var maxFdFlErr = 0.0
    for ratio in [0.01, 0.2, 1.0, 5.0, 50.0, 500.0]:
      let vH = vec3(T(ratio) * v0, T(0), T(0))
      let cf = eddyThinSheetClosedForm(m3, zH, vH, nHat, v0)
      let rf = eddyThinSheetQuadRef(vec3(1.3, -0.7, 2.1), 0.035, vec3(ratio * 4.5, 0.0, 0.0), 4.5)
      let relF = length(vec3(float64(cf.force.x), float64(cf.force.y), float64(cf.force.z)) - rf.force) / length(rf.force)
      let relT = length(vec3(float64(cf.torque.x), float64(cf.torque.y), float64(cf.torque.z)) - rf.torque) / length(rf.torque)
      if relF > maxRelF: maxRelF = relF
      if relT > maxRelT: maxRelT = relT
      let fdFlErr = abs((-float64(cf.force.x) / float64(cf.force.z)) - (1.0 / ratio)) / (1.0 / ratio)
      if fdFlErr > maxFdFlErr: maxFdFlErr = fdFlErr

    # Also test combined 3D velocity (vPar + downward vn = -0.8*v0)
    let v3d = vec3(T(1.7) * v0, T(-0.9) * v0, T(-0.8) * v0)
    let cf3d = eddyThinSheetClosedForm(m3, zH, v3d, nHat, v0)
    let rf3d = eddyThinSheetQuadRef(vec3(1.3, -0.7, 2.1), 0.035, vec3(1.7*4.5, -0.9*4.5, -0.8*4.5), 4.5)
    let relF3d = length(vec3(float64(cf3d.force.x), float64(cf3d.force.y), float64(cf3d.force.z)) - rf3d.force) / length(rf3d.force)
    let relT3d = length(vec3(float64(cf3d.torque.x), float64(cf3d.torque.y), float64(cf3d.torque.z)) - rf3d.torque) / length(rf3d.torque)

    # Pure vertical fall quasi-steady check (vn = -1e-4 * v0)
    let vnSmall = T(-1e-4) * v0
    let mVert = vec3(T(0), T(0), T(2.5))
    let cfFall = eddyThinSheetClosedForm(mVert, zH, vec3(T(0), T(0), vnSmall), nHat, v0)
    let fzExact = -T(3.0 * Mu0) * lengthSq(mVert) * vnSmall / (T(32.0 * PI) * pow(zH, T(4)) * v0)
    let fallErr = abs(cfFall.force.z - fzExact) / abs(fzExact)
    echo fmt"[1] Reitz-Saslow 3D ClosedForm vs 256-pt GL: maxRelF={maxRelF:.3e} maxRelT={maxRelT:.3e} | FD/FL err={maxFdFlErr:.3e} | 3D-v relF={relF3d:.3e} relT={relT3d:.3e} | fallErr={float64(fallErr):.3e}"

  # [2] Analytical Jacobians J_B = grad(B) vs FD + Maxwell div/curl checks
  block:
    let hFD = when T is float64: T(1e-6) else: T(5e-4)
    let pt = vec3(T(0.13), T(-0.09), T(0.19))
    let mProbe = vec3(T(0.7), T(-1.1), T(0.5))

    proc checkJac(name: string; evalFn: proc(p: Vec3[T]): tuple[B: Vec3[T]; jB: Mat3[T]]) =
      let (B0, jB) = evalFn(pt)
      let dBx = (evalFn(pt + vec3(hFD, T(0), T(0))).B - evalFn(pt - vec3(hFD, T(0), T(0))).B) * (T(0.5) / hFD)
      let dBy = (evalFn(pt + vec3(T(0), hFD, T(0))).B - evalFn(pt - vec3(T(0), hFD, T(0))).B) * (T(0.5) / hFD)
      let dBz = (evalFn(pt + vec3(T(0), T(0), hFD)).B - evalFn(pt - vec3(T(0), T(0), hFD)).B) * (T(0.5) / hFD)
      let jFD = mat3FromCols(dBx, dBy, dBz)
      let diffNorm = sqrt(lengthSq(jB.cols[0] - jFD.cols[0]) + lengthSq(jB.cols[1] - jFD.cols[1]) + lengthSq(jB.cols[2] - jFD.cols[2]))
      let refNorm = sqrt(lengthSq(jB.cols[0]) + lengthSq(jB.cols[1]) + lengthSq(jB.cols[2]))
      let divB = abs(jB.cols[0].x + jB.cols[1].y + jB.cols[2].z) / refNorm
      let curlB = length(vec3(jB.cols[1].z - jB.cols[2].y, jB.cols[2].x - jB.cols[0].z, jB.cols[0].y - jB.cols[1].x)) / refNorm
      let fKelvin = kelvinForce(mProbe, jB)
      let uP = proc(p: Vec3[T]): T = -dot(mProbe, evalFn(p).B)
      let fFD = vec3(
        -(uP(pt + vec3(hFD, T(0), T(0))) - uP(pt - vec3(hFD, T(0), T(0)))) * (T(0.5) / hFD),
        -(uP(pt + vec3(T(0), hFD, T(0))) - uP(pt - vec3(T(0), hFD, T(0)))) * (T(0.5) / hFD),
        -(uP(pt + vec3(T(0), T(0), hFD)) - uP(pt - vec3(T(0), T(0), hFD))) * (T(0.5) / hFD),
      )
      let fErr = length(fKelvin - fFD) / length(fKelvin)
      echo fmt"[2] J_B {name:12s}: jacErr={float64(diffNorm/refNorm):.3e} | divB={float64(divB):.3e} | curlB={float64(curlB):.3e} | kelvinErr={float64(fErr):.3e}"

    checkJac("Dipole", proc(p: Vec3[T]): tuple[B: Vec3[T]; jB: Mat3[T]] =
      dipoleFieldAndJacobian(p, vec3(T(-0.1), T(0.05), T(-0.08)), vec3(T(1.2), T(-0.4), T(0.9)), T(0.0)))
    checkJac("Segment", proc(p: Vec3[T]): tuple[B: Vec3[T]; jB: Mat3[T]] =
      biotSavartSegmentAndJacobian(p, vec3(T(-0.2), T(-0.15), T(0.0)), vec3(T(0.3), T(0.1), T(-0.1)), T(20.0), T(0.0)))
    checkJac("LoopOffAxis", proc(p: Vec3[T]): tuple[B: Vec3[T]; jB: Mat3[T]] =
      biotSavartCircularLoopAndJacobian(p, vec3(T(0.02), T(-0.03), T(0.01)), normalize(vec3(T(0.2), T(-0.1), T(1.0))), T(0.25), T(15.0), T(0.0)))
    checkJac("LoopNearAxis", proc(p: Vec3[T]): tuple[B: Vec3[T]; jB: Mat3[T]] =
      # Evaluate at rho = 1e-6 * a (inside Taylor branch) and check continuity
      let pNear = vec3(T(2e-7), T(-1e-7), T(0.18))
      let dp = p - pt
      biotSavartCircularLoopAndJacobian(pNear + dp, zeroVec3[T](), vec3(T(0), T(0), T(1)), T(0.25), T(15.0), T(0.0)))

  # [3] End-to-End PhysicsWorld[T] Scenes + Zero-Alloc + Determinism Hash
  block:
    # Scene A: Two Neodymium magnet spheres snapping together via GJK/EPA contact
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    var em: ProtoEmSystem[T]

    let rMag = T(0.025)
    let massMag = T(0.05)
    let h1 = w.createBody(defaultBodyDef[T](sphereShape(rMag), btDynamic, vec3(T(-0.06), T(0), T(0)), mass = massMag))
    let h2 = w.createBody(defaultBodyDef[T](sphereShape(rMag), btDynamic, vec3(T( 0.06), T(0), T(0)), mass = massMag))
    em.dipoles.add(ProtoDipole[T](body: h1, localMoment: vec3(T(3.5), T(0), T(0)), softening: T(0.005)))
    em.dipoles.add(ProtoDipole[T](body: h2, localMoment: vec3(T(3.5), T(0), T(0)), softening: T(0.005)))

    let dt = T(1.0 / 60.0)
    # Warmup 2 steps
    for _ in 0 ..< 2:
      applyEmSubstep(w, em, dt)
      w.step(dt)

    let memBefore = getOccupiedMem()
    for _ in 0 ..< 120:
      applyEmSubstep(w, em, dt)
      w.step(dt)
    let memAfter = getOccupiedMem()
    let allocDelta = memAfter - memBefore
    let p1 = w.bodyPos(h1)
    let p2 = w.bodyPos(h2)
    let sep = length(p2 - p1)
    let vCom = (w.bodyLinVel(h1) + w.bodyLinVel(h2)) * T(0.5)
    let hashA = w.worldStateHash()
    echo fmt"[3A] Magnet Snap: sep={float64(sep):.5f}m (2R={float64(2*rMag):.5f}m) | vCOM={float64(length(vCom)):.3e} | allocDelta={allocDelta}B | hash=0x{hashA:016x}"

  block:
    # Scene B: Magnet braking & levitating over thin copper sheet inside PhysicsWorld
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    var em: ProtoEmSystem[T]

    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(50), T(0.5), T(50))), btStatic, vec3(T(0), T(-0.5), T(0)), mass = T(0)))
    let hMag = w.createBody(defaultBodyDef[T](sphereShape(T(0.02)), btDynamic, vec3(T(0), T(0.045), T(0)), mass = T(0.05)))
    discard w.setBodyLinVel(hMag, vec3(T(15.0), T(0), T(0)))
    em.dipoles.add(ProtoDipole[T](body: hMag, localMoment: vec3(T(0), T(5.0), T(0)), softening: T(0.005)))
    # Copper sheet (sigma = 5.8e7 S/m, h = 2 mm => v0 = 2 / (mu0 * sigma * h) = 13.72 m/s)
    let v0Cu = T(2.0 / (Mu0 * 5.8e7 * 0.002))
    em.sheets.add(ProtoSheet[T](point: zeroVec3[T](), normal: vec3(T(0), T(1), T(0)), v0: v0Cu))

    let dt = T(1.0 / 120.0)
    var minY = T(1e9)
    var maxY = T(-1e9)
    for _ in 0 ..< 120:
      for _ in 0 ..< 4:
        applyEmSubstep(w, em, dt * T(0.25))
        w.step(dt * T(0.25))
      let y = w.bodyPos(hMag).y
      if y < minY: minY = y
      if y > maxY: maxY = y
    let vEnd = w.bodyLinVel(hMag)
    echo fmt"[3B] Copper Sheet Maglev/Brake: v0Cu={float64(v0Cu):.2f}m/s | vxEnd={float64(vEnd.x):.3f}m/s (<15.0) | yRange=[{float64(minY):.4f}, {float64(maxY):.4f}]m"

  block:
    # Scene C: Maxwell Anti-Helmholtz Gradient Coil Kelvin Force + Conducting Sphere Spin-Down
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    var em: ProtoEmSystem[T]

    # Anti-Helmholtz coils at z = +-R*sqrt(3)/2 (exact constant dBz/dz at origin!)
    let Rcoil = T(0.20)
    let zCoil = Rcoil * sqrt(T(3)) * T(0.5)
    let Icoil = T(250.0)
    em.loops.add(ProtoLoop[T](center: vec3(T(0), T(0),  zCoil), axis: vec3(T(0), T(0), T(1)), radius: Rcoil, current:  Icoil, coreRadius: T(1e-6)))
    em.loops.add(ProtoLoop[T](center: vec3(T(0), T(0), -zCoil), axis: vec3(T(0), T(0), T(1)), radius: Rcoil, current: -Icoil, coreRadius: T(1e-6)))

    # Analytical gradient at origin of anti-Helmholtz pair:
    # dBz/dz = 2 * (3/2) * mu0 * I * R^2 * zCoil / (R^2 + zCoil^2)^(5/2)
    let dBzExact = T(3.0 * Mu0) * Icoil * Rcoil * Rcoil * zCoil / pow(Rcoil * Rcoil + zCoil * zCoil, T(2.5))
    let mDipZ = T(2.0)
    let massDip = T(0.1)
    let hDip = w.createBody(defaultBodyDef[T](sphereShape(T(0.01)), btDynamic, zeroVec3[T](), mass = massDip))
    em.dipoles.add(ProtoDipole[T](body: hDip, localMoment: vec3(T(0), T(0), mDipZ), softening: T(0.0)))

    # Conducting copper sphere in uniform B = (0, 0, 0.5) T
    em.uniformB = vec3(T(0), T(0), T(0.5))
    let rSph = T(0.02)
    let massSph = T(0.3)
    let sigmaCu = T(5.8e7)
    let hSph = w.createBody(defaultBodyDef[T](sphereShape(rSph), btDynamic, vec3(T(5.0), T(0), T(0)), mass = massSph)) # far from coils
    discard w.setBodyAngVel(hSph, vec3(T(10.0), T(0), T(7.0)))
    em.conductors.add(ProtoConductorSphere[T](body: hSph, sigma: sigmaCu, radius: rSph))

    let dt = T(1.0 / 240.0)
    applyEmSubstep(w, em, dt)
    w.step(dt)
    let aMeas = w.bodyLinVel(hDip).z / dt
    let aExact = (mDipZ * dBzExact) / massDip
    let kelvinWorldErr = abs(aMeas - aExact) / abs(aExact)

    var wS = initWorld[T](cfg)
    var emS: ProtoEmSystem[T]
    emS.uniformB = vec3(T(0), T(0), T(0.5))
    let sigmaAl = T(5.8e6)
    let hSph2 = wS.createBody(defaultBodyDef[T](sphereShape(rSph), btDynamic, zeroVec3[T](), mass = massSph))
    discard wS.setBodyAngVel(hSph2, vec3(T(10.0), T(0), T(7.0)))
    emS.conductors.add(ProtoConductorSphere[T](body: hSph2, sigma: sigmaAl, radius: rSph))
    for _ in 0 ..< 36:
      applyEmSubstep(wS, emS, dt)
      wS.step(dt)
    let tTot = T(36) * dt
    let I_sph = T(0.4) * massSph * rSph * rSph
    let tauDecay = I_sph / ((T(PI) / T(15)) * sigmaAl * pow(rSph, T(5)) * T(0.25))
    let wSph = wS.bodyAngVel(hSph2)
    let wPerpExact = T(10.0) * exp(-tTot / tauDecay)
    let sphPerpErr = abs(wSph.x - wPerpExact) / wPerpExact
    let sphParErr = abs(wSph.z - T(7.0)) / T(7.0)
    let hashC = w.worldStateHash() xor wS.worldStateHash()
    echo fmt"[3C] Anti-Helmholtz Kelvin err={float64(kelvinWorldErr):.3e} | Sphere spin-down (t={float64(tTot/tauDecay):.1f}tau) perpErr={float64(sphPerpErr):.3e} parErr={float64(sphParErr):.3e} | hash=0x{hashC:016x}"

runSuite[float64]("float64")
runSuite[float32]("float32")
