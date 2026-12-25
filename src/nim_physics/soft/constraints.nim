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
from cg/universal_snh_xpbd_nim/src/snh_xpbd_lib as cgSnh import nil
from cg/universal_cloth_bending_nim/src/cloth_bending_lib as cgBend import nil

func toCgV[T: SomeFloat](v: Vec3[T]): cgBend.Vec3[T] {.inline.} =
  cgBend.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCgV[T: SomeFloat](v: cgBend.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toCgHinge[T: SomeFloat](h: HingeConstraint[T]): cgBend.BendHinge[T] {.inline.} =
  cgBend.BendHinge[T](
    p0: h.p0, p1: h.p1, p2: h.p2, p3: h.p3,
    restAngle: h.restAngle,
    compliance: h.compliance,
    isoK: h.isoK,
    isoScale: h.isoScale,
    isoValid: h.isoValid,
  )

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
  cgSnh.lameParams(youngsModulus, poissonRatio)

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
  # Trap #6 micro-detail: hoist dmInv columns before constructing the widget element.
  let c0 = tet.dmInv.col(0)
  let c1 = tet.dmInv.col(1)
  let c2 = tet.dmInv.col(2)
  let cgTet = cgSnh.TetElement[T](
    v: tet.v,
    dmInv: cgSnh.Mat3[T](
      c0: cgSnh.Vec3[T](x: c0.x, y: c0.y, z: c0.z),
      c1: cgSnh.Vec3[T](x: c1.x, y: c1.y, z: c1.z),
      c2: cgSnh.Vec3[T](x: c2.x, y: c2.y, z: c2.z),
    ),
    restVol: tet.restVol,
    alphaD: tet.alphaD,
    alphaH: tet.alphaH,
  )
  cgSnh.solveSnhCoupled(pos, invMass, cgTet, gamma, dtSub, invStiffScale, invThermalStretch)

func signedDihedralAngleAndGrad*[T: SomeFloat](
  p0, p1, p2, p3: Vec3[T]
): tuple[valid: bool, theta: T, g0, g1, g2, g3: Vec3[T]] =
  ## Singularity-free signed-atan2 dihedral angle and exact geometric gradients
  ## (Bridson et al. 2003 / Tamstorf & Grinspun 2013).
  ## Shared edge `e = p1 - p0`; opposite wing vertices `p2` and `p3`.
  ## Zero `1/sqrt(1 - d^2)` singularity at `theta = 0` (flat) or `theta = +-pi`.
  let r = cgBend.signedDihedralAngleAndGrad(toCgV(p0), toCgV(p1), toCgV(p2), toCgV(p3))
  (r.valid, r.theta, fromCgV(r.g0), fromCgV(r.g1), fromCgV(r.g2), fromCgV(r.g3))

proc solveDihedralBend*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  h: HingeConstraint[T];
  dtSub: T;
) {.inline.} =
  cgBend.solveDihedralBend(pos, invMass, toCgHinge(h), dtSub)

proc solveIsometricBend*[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  h: HingeConstraint[T];
  dtSub: T;
) {.inline.} =
  ## Rank-1 Bergou et al. (2006) isometric bending constraint for flat-rest cloth.
  cgBend.solveIsometricBend(pos, invMass, toCgHinge(h), dtSub)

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
