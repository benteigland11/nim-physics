## Layer 5: Pure XPBD Soft-Body Constraint Projectors parameterized over `T: SomeFloat`.
##
## Implements:
## - `solveDistance`: XPBD distance constraint (Macklin et al. 2016)
## - `solveSignedTetVolume`: signed tetrahedral volume constraint `C = 6V - 6V0` (un-inverts inverted tets)
## - `solveStableNeoHookeanCoupled`: Coupled 2x2 Block Stable Neo-Hookean XPBD (Macklin & Mueller 2021 §3.2)
##   with `gamma = 1 + mu / lambda_eff` and `lambda_eff = max(lambda, mu)` (`nu >= 0.25` stability guard)
## - `signedDihedralAngleAndGrad` & `solveDihedralBend`: singularity-free signed-atan2 dihedral bending
##   (Bridson et al. 2003 / Tamstorf & Grinspun 2013)
## - `solveIsometricBend`: rank-1 Bergou et al. (2006) isometric bending for flat-rest cloth
## - `solveLra`: unilateral Long-Range Attachment tether constraint

import std/math
import ../math/[scalar, vec3, mat3]
import ./mesh

type
  TetRest*[T: SomeFloat] = object
    v*: array[4, int32]
    dmInv*: Mat3[T]
    restVol*: T
    alphaD*: T ## 1 / (mu * V0)
    alphaH*: T ## 1 / (lambda_eff * V0)

func lameParams*[T: SomeFloat](youngsModulus, poissonRatio: T): tuple[mu, lambdaEff, gamma: T] =
  ## Converts Young's modulus E > 0 and Poisson ratio nu into Lame parameters.
  ## Enforces the SNH global stability bound `lambda_eff >= mu` (equivalent to `nu >= 0.25`,
  ## Note 018 §2.2) so F = I is strictly lower energy than F = 0.
  let nuClamped = clamp(poissonRatio, T(0.25), T(0.499))
  let mu = youngsModulus / (T(2) * (T(1) + nuClamped))
  let lamRaw = youngsModulus * nuClamped / ((T(1) + nuClamped) * (T(1) - T(2) * nuClamped))
  let lamEff = max(lamRaw, mu)
  let gamma = T(1) + mu / lamEff
  (mu, lamEff, gamma)

proc solveDistance*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  a, b: int32;
  restLen, compliance, dtSub: T;
) {.inline.} =
  let wa = invMass[a]
  let wb = invMass[b]
  let wSum = wa + wb
  if wSum <= T(0):
    return
  let delta = pos[b] - pos[a]
  let dist = length(delta)
  if dist <= T(1e-12):
    return
  let n = delta * (T(1) / dist)
  let c = dist - restLen
  let alphaTilde = compliance / (dtSub * dtSub)
  let denom = wSum + alphaTilde
  if denom <= T(0) or not isFinite(denom):
    return
  let dl = -c / denom
  pos[a] = pos[a] - n * (wa * dl)
  pos[b] = pos[b] + n * (wb * dl)

proc solveSignedTetVolume*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  v: array[4, int32];
  restVol, compliance, dtSub: T;
) {.inline.} =
  ## Projects signed tetrahedral volume `C = 6V - 6V0`.
  ## Unlike unsigned `|6V| - 6V0`, this actively un-inverts inverted tetrahedra.
  let x0 = pos[v[0]]
  let e1 = pos[v[1]] - x0
  let e2 = pos[v[2]] - x0
  let e3 = pos[v[3]] - x0
  let sixV = dot(e1, cross(e2, e3))
  let c = sixV - T(6) * restVol
  let g1 = cross(e2, e3)
  let g2 = cross(e3, e1)
  let g3 = cross(e1, e2)
  let g0 = -(g1 + g2 + g3)
  let w0 = invMass[v[0]]
  let w1 = invMass[v[1]]
  let w2 = invMass[v[2]]
  let w3 = invMass[v[3]]
  let wSum = w0 * lengthSq(g0) + w1 * lengthSq(g1) + w2 * lengthSq(g2) + w3 * lengthSq(g3)
  let alphaTilde = compliance / (dtSub * dtSub)
  let denom = wSum + alphaTilde
  if denom <= T(0) or not isFinite(denom):
    return
  let dl = -c / denom
  pos[v[0]] = pos[v[0]] + g0 * (w0 * dl)
  pos[v[1]] = pos[v[1]] + g1 * (w1 * dl)
  pos[v[2]] = pos[v[2]] + g2 * (w2 * dl)
  pos[v[3]] = pos[v[3]] + g3 * (w3 * dl)

proc solveStableNeoHookeanCoupled*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  tet: TetRest[T];
  gamma, dtSub: T;
  invStiffScale: T = T(1);
  invThermalStretch: T = T(1);
) {.inline.} =
  ## Coupled 2x2 Block XPBD for Stable Neo-Hookean elasticity (Macklin & Mueller 2021 §3.2).
  ## Simultaneously solves deviatoric `C_D = ||F_e||_F` and hydrostatic `C_H = det(F_e) - gamma`,
  ## where `F_e = F * invThermalStretch` for active isotropic thermal expansion F_th(T) = theta(T)*I.
  let h2 = dtSub * dtSub
  let x0 = pos[tet.v[0]]
  let ds = mat3FromColumns(pos[tet.v[1]] - x0, pos[tet.v[2]] - x0, pos[tet.v[3]] - x0)
  let fRaw = ds * tet.dmInv
  let f = if invThermalStretch == T(1): fRaw else: fRaw * invThermalStretch
  let rs = sqrt(lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2)))
  let qT = if invThermalStretch == T(1): transpose(tet.dmInv) else: transpose(tet.dmInv) * invThermalStretch

  var gd0, gd1, gd2, gd3: Vec3[T]
  var cD = T(0)
  if rs > T(1e-12):
    let invR = T(1) / rs
    let mD = f * qT
    gd1 = mD.col(0) * invR
    gd2 = mD.col(1) * invR
    gd3 = mD.col(2) * invR
    gd0 = -(gd1 + gd2 + gd3)
    cD = rs

  let cH = determinant(f) - gamma
  let cof = mat3FromColumns(
    cross(f.col(1), f.col(2)),
    cross(f.col(2), f.col(0)),
    cross(f.col(0), f.col(1)),
  )
  let mH = cof * qT
  let gh1 = mH.col(0)
  let gh2 = mH.col(1)
  let gh3 = mH.col(2)
  let gh0 = -(gh1 + gh2 + gh3)

  let w0 = invMass[tet.v[0]]
  let w1 = invMass[tet.v[1]]
  let w2 = invMass[tet.v[2]]
  let w3 = invMass[tet.v[3]]

  let aD = if invStiffScale == T(1): tet.alphaD else: tet.alphaD * invStiffScale
  let aH = if invStiffScale == T(1): tet.alphaH else: tet.alphaH * invStiffScale
  let a11 = w0 * lengthSq(gd0) + w1 * lengthSq(gd1) + w2 * lengthSq(gd2) + w3 * lengthSq(gd3) + aD / h2
  let a22 = w0 * lengthSq(gh0) + w1 * lengthSq(gh1) + w2 * lengthSq(gh2) + w3 * lengthSq(gh3) + aH / h2
  let a12 = w0 * dot(gd0, gh0) + w1 * dot(gd1, gh1) + w2 * dot(gd2, gh2) + w3 * dot(gd3, gh3)

  const ScaleThresh = when T is float32: T(1e15) else: T(1e140)
  let maxDiag = max(a11, a22)
  var dlD, dlH: T
  if maxDiag > ScaleThresh:
    let invS = T(1) / maxDiag
    let a11n = a11 * invS
    let a22n = a22 * invS
    let a12n = a12 * invS
    let detN = a11n * a22n - a12n * a12n
    if detN <= T(1e-30) or not isFinite(detN):
      return
    let invDetN = invS / detN
    dlD = (-a22n * cD + a12n * cH) * invDetN
    dlH = (a12n * cD - a11n * cH) * invDetN
  else:
    let det = a11 * a22 - a12 * a12
    if det <= T(1e-30) or not isFinite(det):
      return
    let invDet = T(1) / det
    dlD = (-a22 * cD + a12 * cH) * invDet
    dlH = (a12 * cD - a11 * cH) * invDet
  if not (isFinite(dlD) and isFinite(dlH)):
    return

  pos[tet.v[0]] = pos[tet.v[0]] + (gd0 * dlD + gh0 * dlH) * w0
  pos[tet.v[1]] = pos[tet.v[1]] + (gd1 * dlD + gh1 * dlH) * w1
  pos[tet.v[2]] = pos[tet.v[2]] + (gd2 * dlD + gh2 * dlH) * w2
  pos[tet.v[3]] = pos[tet.v[3]] + (gd3 * dlD + gh3 * dlH) * w3

func signedDihedralAngleAndGrad*[T: SomeFloat](
  p0, p1, p2, p3: Vec3[T]
): tuple[valid: bool, theta: T, g0, g1, g2, g3: Vec3[T]] =
  ## Singularity-free signed-atan2 dihedral angle and exact geometric gradients
  ## (Bridson et al. 2003 / Tamstorf & Grinspun 2013).
  ## Shared edge `e = p1 - p0`; opposite wing vertices `p2` and `p3`.
  ## Zero `1/sqrt(1 - d^2)` singularity at `theta = 0` (flat) or `theta = +-pi`.
  let e = p1 - p0
  let eLenSq = lengthSq(e)
  if eLenSq <= T(1e-24):
    return (false, T(0), zeroVec3[T](), zeroVec3[T](), zeroVec3[T](), zeroVec3[T]())
  let eLen = sqrt(eLenSq)
  let eHat = e * (T(1) / eLen)

  let a = p2 - p0
  let b = p3 - p0
  let n1 = cross(e, a)
  let n2 = cross(b, e)
  let n1Sq = lengthSq(n1)
  let n2Sq = lengthSq(n2)
  if n1Sq <= T(1e-24) or n2Sq <= T(1e-24):
    return (false, T(0), zeroVec3[T](), zeroVec3[T](), zeroVec3[T](), zeroVec3[T]())

  let n1Hat = n1 * (T(1) / sqrt(n1Sq))
  let n2Hat = n2 * (T(1) / sqrt(n2Sq))
  let sinT = dot(cross(n1Hat, n2Hat), eHat)
  let cosT = dot(n1Hat, n2Hat)
  let theta = arctan2(sinT, cosT)

  let g2 = n1 * (-eLen / n1Sq)
  let g3 = n2 * (-eLen / n2Sq)
  let u2 = dot(a, e) / eLenSq
  let u3 = dot(b, e) / eLenSq
  let g1 = g2 * (-u2) + g3 * (-u3)
  let g0 = g2 * (u2 - T(1)) + g3 * (u3 - T(1))
  (true, theta, g0, g1, g2, g3)

proc solveDihedralBend*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  h: HingeConstraint[T];
  dtSub: T;
) {.inline.} =
  let dg = signedDihedralAngleAndGrad(pos[h.p0], pos[h.p1], pos[h.p2], pos[h.p3])
  if not dg.valid:
    return
  let c = dg.theta - h.restAngle
  let w0 = invMass[h.p0]
  let w1 = invMass[h.p1]
  let w2 = invMass[h.p2]
  let w3 = invMass[h.p3]
  let wSum = w0 * lengthSq(dg.g0) + w1 * lengthSq(dg.g1) + w2 * lengthSq(dg.g2) + w3 * lengthSq(dg.g3)
  let alphaTilde = h.compliance / (dtSub * dtSub)
  let denom = wSum + alphaTilde
  if denom <= T(0) or not isFinite(denom):
    return
  let dl = -c / denom
  pos[h.p0] = pos[h.p0] + dg.g0 * (w0 * dl)
  pos[h.p1] = pos[h.p1] + dg.g1 * (w1 * dl)
  pos[h.p2] = pos[h.p2] + dg.g2 * (w2 * dl)
  pos[h.p3] = pos[h.p3] + dg.g3 * (w3 * dl)

proc solveIsometricBend*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  h: HingeConstraint[T];
  dtSub: T;
) {.inline.} =
  ## Rank-1 Bergou et al. (2006) isometric bending constraint for flat-rest cloth.
  if not h.isoValid:
    return
  let idx = [h.p0, h.p1, h.p2, h.p3]
  var kv = zeroVec3[T]()
  for j in 0 .. 3:
    kv = kv + pos[idx[j]] * h.isoK[j]
  let nrm = length(kv)
  if nrm <= T(1e-20):
    return
  let u = kv * (T(1) / nrm)
  let c = h.isoScale * nrm
  let s2 = h.isoScale * h.isoScale
  var wSum = T(0)
  for j in 0 .. 3:
    wSum += invMass[idx[j]] * s2 * h.isoK[j] * h.isoK[j]
  let denom = wSum + h.compliance / (dtSub * dtSub)
  if denom <= T(0) or not isFinite(denom):
    return
  let dl = -c / denom
  for j in 0 .. 3:
    let vi = idx[j]
    pos[vi] = pos[vi] + u * (invMass[vi] * h.isoScale * h.isoK[j] * dl)

proc solveLra*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  lra: LraConstraint[T];
) {.inline.} =
  ## Unilateral Long-Range Attachment tether: pulls `vertex` inside sphere of radius `maxDist` around `anchor`.
  let wv = invMass[lra.vertex]
  if wv <= T(0):
    return
  let delta = pos[lra.vertex] - pos[lra.anchor]
  let distSq = lengthSq(delta)
  if distSq <= lra.maxDist * lra.maxDist:
    return
  let dist = sqrt(distSq)
  if dist <= T(1e-12):
    return
  pos[lra.vertex] = pos[lra.anchor] + delta * (lra.maxDist / dist)
