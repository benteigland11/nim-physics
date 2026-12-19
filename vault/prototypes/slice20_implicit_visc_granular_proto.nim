## Empirical Prototype for Cycle 76 (Slot 0):
## 1. Monolithic SPD Implicit Fluid-Dynamic-Solid Viscous Coupling (Weiler 2018 + Takahashi & Batty 2020)
##    comparing Semi-Implicit (frozen v_b) vs Monolithic Coupled PCG across Rigid & Articulation.
## 2. Dynamic-Boundary Macklin (2014) Granular Coulomb Friction (moving rigid tray, free-space P/L conservation).

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, mat3, quat, transform, inertia]
import ../../src/nim_physics/fluid/[kernels, rheology, boundary]
import ../../src/nim_physics/dynamics/[spatial, articulation]

# ============================================================================
# 6x6 Symmetric Positive Definite Cholesky Solver (for rigid body preconditioner)
# ============================================================================

func mulSymMat3[T: SomeFloat](a: SymMat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  let r = mulSymMat3Vec3(a, v.x, v.y, v.z)
  vec3(r.x, r.y, r.z)

func diag3[T: SomeFloat](v: Vec3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(vec3(v.x, T(0), T(0)), vec3(T(0), v.y, T(0)), vec3(T(0), T(0), v.z))

type Mat6Sym[T: SomeFloat] = array[21, T]

func idx6(r, c: int): int {.inline.} =
  (r * (r + 1)) div 2 + c

func addRank1Mat6[T: SomeFloat](m: var Mat6Sym[T]; c: T; g: array[6, T]) {.inline.} =
  for r in 0 ..< 6:
    let cr = c * g[r]
    let base = (r * (r + 1)) div 2
    for col in 0 .. r:
      m[base + col] += cr * g[col]

func solveSpd6[T: SomeFloat](a: Mat6Sym[T]; b: array[6, T]): array[6, T] =
  var L: Mat6Sym[T]
  for r in 0 ..< 6:
    for c in 0 .. r:
      var s = a[idx6(r, c)]
      for k in 0 ..< c:
        s -= L[idx6(r, k)] * L[idx6(c, k)]
      if r == c:
        if s <= T(1e-24):
          for i in 0 ..< 6:
            let d = a[idx6(i, i)]
            result[i] = if d > T(1e-24): b[i] / d else: T(0)
          return
        L[idx6(r, r)] = sqrt(s)
      else:
        L[idx6(r, c)] = s / L[idx6(c, c)]
  var y: array[6, T]
  for r in 0 ..< 6:
    var s = b[r]
    for k in 0 ..< r:
      s -= L[idx6(r, k)] * y[k]
    y[r] = s / L[idx6(r, r)]
  for r in countdown(5, 0):
    var s = y[r]
    for k in r + 1 ..< 6:
      s -= L[idx6(k, r)] * result[k]
    result[r] = s / L[idx6(r, r)]

# ============================================================================
# Articulation Exact Linear Kinematics: J*u, J^T*f, M*u in O(L)
# Generalized velocity vector u has length (6 if floatingBase else 0) + art.nV
# ============================================================================

proc artTotalDofs[T: SomeFloat](art: Articulation[T]): int {.inline.} =
  (if art.floatingBase: 6 else: 0) + art.nV

proc artForwardVel[T: SomeFloat](
  art: Articulation[T]; u: openArray[T]; linkVel: var seq[SpatialVec[T]]
) =
  let nL = art.links.len
  let bOff = if art.floatingBase: 6 else: 0
  linkVel.setLen(nL)
  for l in 0 ..< nL:
    let p = int(art.links[l].parent)
    var v =
      if p >= 0: applyMotion(art.xParent[l], linkVel[p])
      elif art.floatingBase: spatialVec(vec3(u[0], u[1], u[2]), vec3(u[3], u[4], u[5]))
      else: zeroSpatialVec[T]()
    if l > 0 or not art.floatingBase:
      let vOff = bOff + int(art.vOffset[l])
      case art.links[l].jointKind
      of ajFixed: discard
      of ajRevolute:
        v.ang = v.ang + art.links[l].axis * u[vOff]
      of ajPrismatic:
        v.lin = v.lin + art.links[l].axis * u[vOff]
      of ajSpherical:
        v.ang = v.ang + vec3(u[vOff], u[vOff + 1], u[vOff + 2])
    linkVel[l] = v

proc artBackwardWrench[T: SomeFloat](
  art: Articulation[T]; linkWrench: var seq[SpatialVec[T]]; tau: var seq[T]
) =
  let nL = art.links.len
  let bOff = if art.floatingBase: 6 else: 0
  tau.setLen(artTotalDofs(art))
  for i in 0 ..< tau.len: tau[i] = T(0)
  for l in countdown(nL - 1, 0):
    let f = linkWrench[l]
    if l > 0 or not art.floatingBase:
      let vOff = bOff + int(art.vOffset[l])
      case art.links[l].jointKind
      of ajFixed: discard
      of ajRevolute:
        tau[vOff] = dot(art.links[l].axis, f.ang)
      of ajPrismatic:
        tau[vOff] = dot(art.links[l].axis, f.lin)
      of ajSpherical:
        tau[vOff] = f.ang.x; tau[vOff + 1] = f.ang.y; tau[vOff + 2] = f.ang.z
    let p = int(art.links[l].parent)
    if p >= 0:
      linkWrench[p] = linkWrench[p] + applyForceInv(art.xParent[l], f)
    elif art.floatingBase:
      tau[0] = f.ang.x; tau[1] = f.ang.y; tau[2] = f.ang.z
      tau[3] = f.lin.x; tau[4] = f.lin.y; tau[5] = f.lin.z

proc artMassVec[T: SomeFloat](
  art: Articulation[T]; u: openArray[T];
  linkVel: var seq[SpatialVec[T]]; linkWrench: var seq[SpatialVec[T]];
  outTau: var seq[T]
) =
  artForwardVel(art, u, linkVel)
  linkWrench.setLen(art.links.len)
  for l in 0 ..< art.links.len:
    linkWrench[l] = art.linkInertia[l] * linkVel[l]
  artBackwardWrench(art, linkWrench, outTau)

# ============================================================================
# Experiment 1: Monolithic SPD Coupled Fluid-Rigid Implicit Viscosity
# ============================================================================

type
  RigidMini[T: SomeFloat] = object
    pos: Vec3[T]
    vel, omega: Vec3[T]
    mass, invMass: T
    Iworld, invIworld: Mat3[T]
    bPos: seq[Vec3[T]]
    bPsi: seq[T]

proc buildFluidCube[T: SomeFloat](nx, ny, nz: int; sp: T; origin: Vec3[T]): seq[Vec3[T]] =
  for ix in 0 ..< nx:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        result.add origin + vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)

proc runViscousCouplingExperiment[T: SomeFloat](muEff: T; rigidMass: T; label: string) =
  let sp = T(0.05)
  let h = T(2.0) * sp
  let h2 = h * h
  let eps2 = T(0.01) * h2
  let dt = T(1.0 / 240.0)
  let rho0 = T(1000.0)
  let vol0 = sp * sp * sp
  let mFluid = rho0 * vol0
  let kern = initFluidKernel[T](h, fkWendlandC2)

  let fPos0 = buildFluidCube[T](6, 6, 6, sp, vec3(T(-0.125), T(-0.125), T(-0.125)))
  let nf = fPos0.len
  let rRad = T(0.08)
  var rb = RigidMini[T](
    pos: vec3(T(0.02), T(0.01), T(-0.01)),
    vel: vec3(T(2.0), T(-0.5), T(0.3)),
    omega: vec3(T(0.5), T(-3.0), T(1.2)),
    mass: rigidMass,
    invMass: T(1) / rigidMass,
  )
  let iSphere = T(0.4) * rigidMass * rRad * rRad
  rb.Iworld = mat3FromColumns(vec3(iSphere, T(0), T(0)), vec3(T(0), iSphere, T(0)), vec3(T(0), T(0), iSphere))
  rb.invIworld = mat3FromColumns(vec3(T(1)/iSphere, T(0), T(0)), vec3(T(0), T(1)/iSphere, T(0)), vec3(T(0), T(0), T(1)/iSphere))

  let localSamples = sampleSphereBoundary[T](rRad - T(0.5) * sp, sp)
  rb.bPos.setLen(localSamples.len)
  rb.bPsi.setLen(localSamples.len)
  for b in 0 ..< localSamples.len:
    rb.bPos[b] = rb.pos + localSamples[b]
  for b in 0 ..< rb.bPos.len:
    var sumW = kern.wZero
    for b2 in 0 ..< rb.bPos.len:
      if b2 == b: continue
      let r2 = lengthSq(rb.bPos[b] - rb.bPos[b2])
      if r2 < h2:
        sumW += evalW(kern, sqrt(r2))
    rb.bPsi[b] = rho0 / max(sumW, T(1e-12))

  var fVelInit = newSeq[Vec3[T]](nf)
  for i in 0 ..< nf:
    fVelInit[i] = vec3(T(-0.5), T(0.2), T(-0.1))

  proc totalMomentum(fv: seq[Vec3[T]]; r: RigidMini[T]): (Vec3[T], Vec3[T], T) =
    var P = r.vel * r.mass
    var L = cross(r.pos, r.vel * r.mass) + r.Iworld * r.omega
    var KE = T(0.5) * r.mass * lengthSq(r.vel) + T(0.5) * dot(r.omega, r.Iworld * r.omega)
    for i in 0 ..< nf:
      P = P + fv[i] * mFluid
      L = L + cross(fPos0[i], fv[i] * mFluid)
      KE += T(0.5) * mFluid * lengthSq(fv[i])
    (P, L, KE)

  let (P0, L0, KE0) = totalMomentum(fVelInit, rb)

  proc evalC(r2, vi, vj, muPair: T): T =
    let r = sqrt(r2)
    let q = r * kern.invH
    let omq = T(1) - q
    let negWpr = -kern.cGradW * omq * omq * omq
    T(10) * dt * vi * vj * muPair * negWpr / (r2 + eps2)

  # Method A: Semi-Implicit (frozen v_b^n on RHS -> explicit solid reaction)
  block:
    var fv = fVelInit
    var rA = rb
    var rhs = newSeq[Vec3[T]](nf)
    var diagInv = newSeq[SymMat3[T]](nf)
    for i in 0 ..< nf:
      rhs[i] = fv[i] * mFluid
      var a00 = mFluid; var a01 = T(0); var a02 = T(0)
      var a11 = mFluid; var a12 = T(0); var a22 = mFluid
      for j in 0 ..< nf:
        if j == i: continue
        let d = fPos0[i] - fPos0[j]
        let r2 = lengthSq(d)
        if r2 < h2 and r2 > T(1e-24):
          let c = evalC(r2, vol0, vol0, muEff)
          a00 += c * d.x * d.x; a01 += c * d.x * d.y; a02 += c * d.x * d.z
          a11 += c * d.y * d.y; a12 += c * d.y * d.z; a22 += c * d.z * d.z
      for b in 0 ..< rA.bPos.len:
        let d = fPos0[i] - rA.bPos[b]
        let r2 = lengthSq(d)
        if r2 < h2 and r2 > T(1e-24):
          let vb = rA.vel + cross(rA.omega, rA.bPos[b] - rA.pos)
          let c = evalC(r2, vol0, rA.bPsi[b] / rho0, muEff)
          a00 += c * d.x * d.x; a01 += c * d.x * d.y; a02 += c * d.x * d.z
          a11 += c * d.y * d.y; a12 += c * d.y * d.z; a22 += c * d.z * d.z
          rhs[i] = rhs[i] + d * (c * dot(vb, d))
      diagInv[i] = invertSymMat3(SymMat3[T](xx: a00, xy: a01, xz: a02, yy: a11, yz: a12, zz: a22))

    proc spmvA(u: seq[Vec3[T]]): seq[Vec3[T]] =
      result = newSeq[Vec3[T]](nf)
      for i in 0 ..< nf:
        var a = u[i] * mFluid
        for j in 0 ..< nf:
          if j == i: continue
          let d = fPos0[i] - fPos0[j]
          let r2 = lengthSq(d)
          if r2 < h2 and r2 > T(1e-24):
            let c = evalC(r2, vol0, vol0, muEff)
            a = a + d * (c * dot(u[i] - u[j], d))
        for b in 0 ..< rA.bPos.len:
          let d = fPos0[i] - rA.bPos[b]
          let r2 = lengthSq(d)
          if r2 < h2 and r2 > T(1e-24):
            let c = evalC(r2, vol0, rA.bPsi[b] / rho0, muEff)
            a = a + d * (c * dot(u[i], d))
        result[i] = a

    var x = fv
    var Ax = spmvA(x)
    var r = newSeq[Vec3[T]](nf); var z = newSeq[Vec3[T]](nf); var p = newSeq[Vec3[T]](nf)
    var rz = T(0)
    for i in 0 ..< nf:
      r[i] = rhs[i] - Ax[i]
      z[i] = mulSymMat3(diagInv[i], r[i])
      p[i] = z[i]
      rz += dot(r[i], z[i])
    for it in 0 ..< 80:
      if rz < T(1e-24): break
      let Ap = spmvA(p)
      var pAp = T(0)
      for i in 0 ..< nf: pAp += dot(p[i], Ap[i])
      if pAp <= T(1e-24): break
      let alpha = rz / pAp
      var rzNew = T(0)
      for i in 0 ..< nf:
        x[i] = x[i] + p[i] * alpha
        r[i] = r[i] - Ap[i] * alpha
        z[i] = mulSymMat3(diagInv[i], r[i])
        rzNew += dot(r[i], z[i])
      let beta = rzNew / rz
      for i in 0 ..< nf: p[i] = z[i] + p[i] * beta
      rz = rzNew
    fv = x
    var jLin = zeroVec3[T](); var jAng = zeroVec3[T]()
    for i in 0 ..< nf:
      for b in 0 ..< rA.bPos.len:
        let d = fPos0[i] - rA.bPos[b]
        let r2 = lengthSq(d)
        if r2 < h2 and r2 > T(1e-24):
          let vb = rA.vel + cross(rA.omega, rA.bPos[b] - rA.pos)
          let c = evalC(r2, vol0, rA.bPsi[b] / rho0, muEff)
          let impSolid = d * (c * dot(fv[i] - vb, d))
          jLin = jLin + impSolid
          jAng = jAng + cross(rA.bPos[b] - rA.pos, impSolid)
    rA.vel = rA.vel + jLin * rA.invMass
    rA.omega = rA.omega + rA.invIworld * jAng
    let (PA, LA, KEA) = totalMomentum(fv, rA)
    echo fmt"[{label}] Semi-Implicit:      KE0={KE0:.4e} -> KE={KEA:.4e} (ratio={KEA/KE0:.3e}) |dP|={length(PA-P0):.2e} |dL|={length(LA-L0):.2e} |vR|={length(rA.vel):.3e}"

  # Method B: Monolithic SPD Coupled PCG (Fluid + Rigid 6-DOF simultaneous)
  block:
    var fv = fVelInit
    var rB = rb
    var diagF = newSeq[SymMat3[T]](nf)
    var diagR: Mat6Sym[T]
    diagR[idx6(0, 0)] = rB.mass; diagR[idx6(1, 1)] = rB.mass; diagR[idx6(2, 2)] = rB.mass
    diagR[idx6(3, 3)] = rB.Iworld.cols[0].x; diagR[idx6(4, 4)] = rB.Iworld.cols[1].y; diagR[idx6(5, 5)] = rB.Iworld.cols[2].z

    for i in 0 ..< nf:
      var a00 = mFluid; var a01 = T(0); var a02 = T(0)
      var a11 = mFluid; var a12 = T(0); var a22 = mFluid
      for j in 0 ..< nf:
        if j == i: continue
        let d = fPos0[i] - fPos0[j]
        let r2 = lengthSq(d)
        if r2 < h2 and r2 > T(1e-24):
          let c = evalC(r2, vol0, vol0, muEff)
          a00 += c * d.x * d.x; a01 += c * d.x * d.y; a02 += c * d.x * d.z
          a11 += c * d.y * d.y; a12 += c * d.y * d.z; a22 += c * d.z * d.z
      for b in 0 ..< rB.bPos.len:
        let d = fPos0[i] - rB.bPos[b]
        let r2 = lengthSq(d)
        if r2 < h2 and r2 > T(1e-24):
          let c = evalC(r2, vol0, rB.bPsi[b] / rho0, muEff)
          a00 += c * d.x * d.x; a01 += c * d.x * d.y; a02 += c * d.x * d.z
          a11 += c * d.y * d.y; a12 += c * d.y * d.z; a22 += c * d.z * d.z
          let rArm = rB.bPos[b] - rB.pos
          let rxD = cross(rArm, d)
          let g6 = [d.x, d.y, d.z, rxD.x, rxD.y, rxD.z]
          addRank1Mat6(diagR, c, g6)
      diagF[i] = invertSymMat3(SymMat3[T](xx: a00, xy: a01, xz: a02, yy: a11, yz: a12, zz: a22))

    var rhsF = newSeq[Vec3[T]](nf)
    for i in 0 ..< nf: rhsF[i] = fv[i] * mFluid
    let Iw0 = rB.Iworld * rB.omega
    let rhsR = [rB.mass * rB.vel.x, rB.mass * rB.vel.y, rB.mass * rB.vel.z, Iw0.x, Iw0.y, Iw0.z]

    proc spmvB(uf: seq[Vec3[T]]; ur: array[6, T]): (seq[Vec3[T]], array[6, T]) =
      var outF = newSeq[Vec3[T]](nf)
      let vr = vec3(ur[0], ur[1], ur[2])
      let wr = vec3(ur[3], ur[4], ur[5])
      let Iwr = rB.Iworld * wr
      var outR = [rB.mass * vr.x, rB.mass * vr.y, rB.mass * vr.z, Iwr.x, Iwr.y, Iwr.z]
      for i in 0 ..< nf:
        var a = uf[i] * mFluid
        for j in 0 ..< nf:
          if j == i: continue
          let d = fPos0[i] - fPos0[j]
          let r2 = lengthSq(d)
          if r2 < h2 and r2 > T(1e-24):
            let c = evalC(r2, vol0, vol0, muEff)
            a = a + d * (c * dot(uf[i] - uf[j], d))
        for b in 0 ..< rB.bPos.len:
          let d = fPos0[i] - rB.bPos[b]
          let r2 = lengthSq(d)
          if r2 < h2 and r2 > T(1e-24):
            let rArm = rB.bPos[b] - rB.pos
            let vb = vr + cross(wr, rArm)
            let c = evalC(r2, vol0, rB.bPsi[b] / rho0, muEff)
            let s = c * dot(uf[i] - vb, d)
            let fPair = d * s
            a = a + fPair
            outR[0] -= fPair.x; outR[1] -= fPair.y; outR[2] -= fPair.z
            let tq = cross(rArm, fPair)
            outR[3] -= tq.x; outR[4] -= tq.y; outR[5] -= tq.z
        outF[i] = a
      (outF, outR)

    var xF = fv
    var xR = [rB.vel.x, rB.vel.y, rB.vel.z, rB.omega.x, rB.omega.y, rB.omega.z]
    let (AxF, AxR) = spmvB(xF, xR)
    var rF = newSeq[Vec3[T]](nf); var zF = newSeq[Vec3[T]](nf); var pF = newSeq[Vec3[T]](nf)
    var rR: array[6, T]
    for k in 0 ..< 6: rR[k] = rhsR[k] - AxR[k]
    var zR = solveSpd6(diagR, rR)
    var pR = zR
    var rz = T(0)
    for k in 0 ..< 6: rz += rR[k] * zR[k]
    for i in 0 ..< nf:
      rF[i] = rhsF[i] - AxF[i]
      zF[i] = mulSymMat3(diagF[i], rF[i])
      pF[i] = zF[i]
      rz += dot(rF[i], zF[i])
    let r0Norm = sqrt(max(T(0), rz))
    var iters = 0
    for it in 0 ..< 100:
      if rz <= T(1e-24) or sqrt(max(T(0), rz)) <= T(1e-10) * r0Norm:
        break
      inc iters
      let (ApF, ApR) = spmvB(pF, pR)
      var pAp = T(0)
      for i in 0 ..< nf: pAp += dot(pF[i], ApF[i])
      for k in 0 ..< 6: pAp += pR[k] * ApR[k]
      if pAp <= T(1e-24): break
      let alpha = rz / pAp
      var rzNew = T(0)
      for i in 0 ..< nf:
        xF[i] = xF[i] + pF[i] * alpha
        rF[i] = rF[i] - ApF[i] * alpha
        zF[i] = mulSymMat3(diagF[i], rF[i])
        rzNew += dot(rF[i], zF[i])
      for k in 0 ..< 6:
        xR[k] += pR[k] * alpha
        rR[k] -= ApR[k] * alpha
      zR = solveSpd6(diagR, rR)
      for k in 0 ..< 6: rzNew += rR[k] * zR[k]
      let beta = rzNew / rz
      for i in 0 ..< nf: pF[i] = zF[i] + pF[i] * beta
      for k in 0 ..< 6: pR[k] = zR[k] + pR[k] * beta
      rz = rzNew
    rB.vel = vec3(xR[0], xR[1], xR[2])
    rB.omega = vec3(xR[3], xR[4], xR[5])
    let (PB, LB, KEB) = totalMomentum(xF, rB)
    echo fmt"[{label}] Monolithic ({iters:2d} it): KE0={KE0:.4e} -> KE={KEB:.4e} (ratio={KEB/KE0:.3e}) |dP|={length(PB-P0):.2e} |dL|={length(LB-L0):.2e} |vR|={length(rB.vel):.3e}"

  # Rigid-body rotation invariance test on Monolithic PCG
  block:
    let omegaRot = vec3(T(0.0), T(2.5), T(-1.0))
    var fvRot = newSeq[Vec3[T]](nf)
    for i in 0 ..< nf: fvRot[i] = cross(omegaRot, fPos0[i])
    let vR0 = cross(omegaRot, rb.pos)
    let wR0 = omegaRot
    # Compute residual A*x - M*x: must be identically 0!
    var maxResF = T(0)
    var maxResR = T(0)
    var resR: array[6, T]
    for i in 0 ..< nf:
      var rf = zeroVec3[T]()
      for j in 0 ..< nf:
        if j == i: continue
        let d = fPos0[i] - fPos0[j]
        let r2 = lengthSq(d)
        if r2 < h2 and r2 > T(1e-24):
          let c = evalC(r2, vol0, vol0, muEff)
          rf = rf + d * (c * dot(fvRot[i] - fvRot[j], d))
      for b in 0 ..< rb.bPos.len:
        let d = fPos0[i] - rb.bPos[b]
        let r2 = lengthSq(d)
        if r2 < h2 and r2 > T(1e-24):
          let rArm = rb.bPos[b] - rb.pos
          let vb = vR0 + cross(wR0, rArm)
          let c = evalC(r2, vol0, rb.bPsi[b] / rho0, muEff)
          let fPair = d * (c * dot(fvRot[i] - vb, d))
          rf = rf + fPair
          resR[0] -= fPair.x; resR[1] -= fPair.y; resR[2] -= fPair.z
          let tq = cross(rArm, fPair)
          resR[3] -= tq.x; resR[4] -= tq.y; resR[5] -= tq.z
      maxResF = max(maxResF, length(rf))
    for k in 0 ..< 6: maxResR = max(maxResR, abs(resR[k]))
    if rigidMass == T(0.05) and muEff == T(10000.0):
      echo fmt"[Rigid-Body Rotation Nullspace @ mu=1e4] max|resF|={maxResF:.2e}, max|resR|={maxResR:.2e}"

# ============================================================================
# Experiment 2: Articulation O(L) M*u Symmetry
# ============================================================================

proc runArticulationSymmetryTest() =
  var art = initArticulation[float64](true)
  let l0 = art.addLink(ArtLinkDef[float64](
    parent: -1, jointKind: ajFixed, mass: 0.5,
    inertiaCom: diag3(boxInertia(0.5, vec3(0.1, 0.05, 0.05))),
    xTree: identitySpatialTransform[float64](),
  ))
  let l1 = art.addLink(ArtLinkDef[float64](
    parent: l0, jointKind: ajRevolute, axis: vec3(0.0, 0.0, 1.0), mass: 0.05,
    com: vec3(0.15, 0.0, 0.0),
    inertiaCom: diag3(boxInertia(0.05, vec3(0.15, 0.03, 0.03))),
    xTree: SpatialTransform[float64](E: identity3[float64](), r: vec3(0.1, 0.0, 0.0)),
  ))
  discard art.addLink(ArtLinkDef[float64](
    parent: l1, jointKind: ajRevolute, axis: vec3(0.0, 1.0, 0.0), mass: 0.02,
    com: vec3(0.1, 0.0, 0.0),
    inertiaCom: diag3(boxInertia(0.02, vec3(0.1, 0.02, 0.02))),
    xTree: SpatialTransform[float64](E: identity3[float64](), r: vec3(0.3, 0.0, 0.0)),
  ))
  art.finalizeArticulation()
  art.q[art.qOffset[l1]] = 0.6
  art.q[art.qOffset[2]] = -0.4
  art.forwardKinematics()

  let nv = artTotalDofs(art)
  var u = newSeq[float64](nv); var w = newSeq[float64](nv)
  for k in 0 ..< nv:
    u[k] = sin(float64(k + 1) * 1.3)
    w[k] = cos(float64(k + 1) * 0.9)
  var lv, lw: seq[SpatialVec[float64]]
  var Mu, Mw: seq[float64]
  artMassVec(art, u, lv, lw, Mu)
  artMassVec(art, w, lv, lw, Mw)
  var uMw = 0.0; var wMu = 0.0; var uMu = 0.0
  for k in 0 ..< nv:
    uMw += u[k] * Mw[k]
    wMu += w[k] * Mu[k]
    uMu += u[k] * Mu[k]
  echo fmt"[Articulation O(L) M*u] nv={nv} u^T M w = {uMw:.15e}, w^T M u = {wMu:.15e}, |symErr|={abs(uMw - wMu):.2e}, u^T M u = {uMu:.6e} > 0"

# ============================================================================
# Experiment 3: Dynamic-Boundary Granular Friction (Momentum & Moving Tray)
# ============================================================================

proc runGranularDynamicBoundaryTest() =
  let sp = 0.05
  let dGrain = sp
  let mGrain = 0.05
  let invMG = 1.0 / mGrain
  let mPlate = 0.5
  let invMP = 1.0 / mPlate
  let Ip = diag3(boxInertia(mPlate, vec3(0.2, 0.02, 0.2)))
  let invIp = inverse(Ip)
  let dt = 1.0 / 240.0
  let invDt = 1.0 / dt

  var gPos = newSeq[Vec3[float64]]()
  var gVel = newSeq[Vec3[float64]]()
  for ix in 0 ..< 3:
    for iy in 0 ..< 3:
      for iz in 0 ..< 3:
        gPos.add vec3(float64(ix - 1) * sp, 0.03 + float64(iy) * sp, float64(iz - 1) * sp)
        gVel.add vec3(2.0, -0.5, 0.3)

  var pPos = vec3(0.0, -0.01, 0.0)
  var pVel = vec3(-0.5, 0.2, -0.1)
  var pOmega = vec3(0.1, 0.4, -0.2)
  var bLocal = newSeq[Vec3[float64]]()
  for ix in -2 .. 2:
    for iz in -2 .. 2:
      bLocal.add vec3(float64(ix) * sp, 0.01, float64(iz) * sp)

  for useGrainPoint in [false, true]:
    var gp = gPos; var gv = gVel
    var pp = pPos; var pv = pVel; var pw = pOmega
    proc totPL(): (Vec3[float64], Vec3[float64], float64) =
      var P = pv * mPlate
      var L = cross(pp, pv * mPlate) + Ip * pw
      var KE = 0.5 * mPlate * lengthSq(pv) + 0.5 * dot(pw, Ip * pw)
      for i in 0 ..< gp.len:
        P = P + gv[i] * mGrain
        L = L + cross(gp[i], gv[i] * mGrain)
        KE += 0.5 * mGrain * lengthSq(gv[i])
      (P, L, KE)
    let (P0, L0, KE0) = totPL()
    var pred = newSeq[Vec3[float64]](gp.len)
    for i in 0 ..< gp.len: pred[i] = gp[i] + gv[i] * dt
    var bPos = newSeq[Vec3[float64]](bLocal.len)
    var bVel = newSeq[Vec3[float64]](bLocal.len)
    for b in 0 ..< bLocal.len:
      bPos[b] = pp + bLocal[b] + (pv + cross(pw, bLocal[b])) * dt
      bVel[b] = pv + cross(pw, bLocal[b])
    var jLin = zeroVec3[float64](); var jAng = zeroVec3[float64]()
    let muS = 0.7; let muK = 0.55; let omega = 0.5
    for i in 0 ..< gp.len:
      var dp = zeroVec3[float64]()
      for b in 0 ..< bPos.len:
        let d = pred[i] - bPos[b]
        let r2 = lengthSq(d)
        if r2 < dGrain * dGrain and r2 > 1e-24:
          let r = sqrt(r2)
          let n = d * (1.0 / r)
          let pen = dGrain - r
          let appPt = if useGrainPoint: pred[i] else: bPos[b]
          let rArm = appPt - pp
          let rn = cross(rArm, n)
          let wSn = invMP + dot(rn, invIp * rn)
          let lamN = pen / (invMG + wSn)
          let relDisp = (pred[i] - gp[i]) - bVel[b] * dt
          let tang = relDisp - n * dot(relDisp, n)
          let dtLen = length(tang)
          var jPos = n * (omega * lamN)
          if dtLen > 1e-12:
            let tHat = tang * (1.0 / dtLen)
            let rt = cross(rArm, tHat)
            let wSt = invMP + dot(rt, invIp * rt)
            let lamStick = dtLen / (invMG + wSt)
            let lamT = if lamStick <= muS * lamN: lamStick else: min(lamStick, muK * lamN)
            jPos = jPos - tHat * (omega * lamT)
          dp = dp + jPos * invMG
          let impSolid = jPos * (-invDt)
          jLin = jLin + impSolid
          jAng = jAng + cross(rArm, impSolid)
      pred[i] = pred[i] + dp
    for i in 0 ..< gp.len:
      gv[i] = (pred[i] - gp[i]) * invDt
      gp[i] = pred[i]
    pp = pp + pv * dt
    pv = pv + jLin * invMP
    pw = pw + invIp * jAng
    let (P1, L1, KE1) = totPL()
    let mode = if useGrainPoint: "applyAtGrain(p_i)" else: "applyAtBound(p_b)"
    echo fmt"[Granular DynBound {mode}] |dP|={length(P1-P0):.2e} |dL|={length(L1-L0):.2e} KE0={KE0:.4e} -> KE1={KE1:.4e}"

  for accel in [3.0, 5.5, 9.0]:
    var xG = vec3(0.0, 0.049, 0.0)
    var vG = zeroVec3[float64]()
    var xT = zeroVec3[float64]()
    var vT = zeroVec3[float64]()
    let gAcc = vec3(0.0, -9.81, 0.0)
    let muS = 0.7; let muK = 0.55
    for step in 0 ..< 240:
      vT.x += accel * dt
      let xTNext = xT + vT * dt
      vG = vG + gAcc * dt
      var pG = xG + vG * dt
      for _ in 0 ..< 4:
        let bPos = vec3(pG.x, 0.0, pG.z)
        let d = pG - bPos
        let r = length(d)
        if r < dGrain and r > 1e-12:
          let n = d * (1.0 / r)
          let pen = dGrain - r
          let lamN = pen / invMG
          let relDisp = (pG - xG) - vT * dt
          let tang = relDisp - n * dot(relDisp, n)
          let dtLen = length(tang)
          var jPos = n * lamN
          if dtLen > 1e-12:
            let tHat = tang * (1.0 / dtLen)
            let lamStick = dtLen / invMG
            let lamT = if lamStick <= muS * lamN: lamStick else: min(lamStick, muK * lamN)
            jPos = jPos - tHat * lamT
          pG = pG + jPos * invMG
      vG = (pG - xG) * invDt
      xG = pG
      xT = xTNext
    echo fmt"[Granular Tray a={accel:.1f} vs mu_s*g=6.87] vTray={vT.x:.3f} m/s, vGrain={vG.x:.3f} m/s, slip={vT.x - vG.x:.4f} m/s"

when isMainModule:
  echo "=== EXPERIMENT 1: Implicit Fluid-Dynamic-Solid Viscous Coupling ==="
  runViscousCouplingExperiment[float64](10.0, 0.05, "mu=10, mR=0.05")
  runViscousCouplingExperiment[float64](100.0, 0.05, "mu=100, mR=0.05")
  runViscousCouplingExperiment[float64](1000.0, 0.05, "mu=1e3, mR=0.05")
  runViscousCouplingExperiment[float64](10000.0, 0.05, "mu=1e4, mR=0.05")
  runViscousCouplingExperiment[float64](10000.0, 0.005, "mu=1e4, mR=0.005 (100:1 light)")
  echo "\n=== EXPERIMENT 2: Articulation O(L) M*u Symmetry ==="
  runArticulationSymmetryTest()
  echo "\n=== EXPERIMENT 3: Dynamic-Boundary Granular Friction ==="
  runGranularDynamicBoundaryTest()
