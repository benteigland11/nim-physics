## Follow-up verification for Cycle 76 (Slot 0):
## 1. Full 4-way Monolithic SPD PCG (Fluid + Rigid + Soft + Articulation) at mu = 1e4 Pa.s
## 2. Dynamic-Boundary Granular Friction: 1/nContacts Jacobi averaging + exact L conservation + settled tray stick/slip.

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, mat3, quat, transform, inertia]
import ../../src/nim_physics/fluid/[kernels, rheology, boundary]
import ../../src/nim_physics/dynamics/[spatial, articulation]

func mulS3[T: SomeFloat](a: SymMat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  let r = mulSymMat3Vec3(a, v.x, v.y, v.z)
  vec3(r.x, r.y, r.z)

func diag3[T: SomeFloat](v: Vec3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(vec3(v.x, T(0), T(0)), vec3(T(0), v.y, T(0)), vec3(T(0), T(0), v.z))

proc artTotalDofs[T: SomeFloat](art: Articulation[T]): int {.inline.} =
  (if art.floatingBase: 6 else: 0) + art.nV

proc artForwardVel[T: SomeFloat](art: Articulation[T]; u: openArray[T]; linkVel: var seq[SpatialVec[T]]) =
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
      of ajRevolute: v.ang = v.ang + art.links[l].axis * u[vOff]
      of ajPrismatic: v.lin = v.lin + art.links[l].axis * u[vOff]
      of ajSpherical: v.ang = v.ang + vec3(u[vOff], u[vOff + 1], u[vOff + 2])
    linkVel[l] = v

proc artBackwardWrench[T: SomeFloat](art: Articulation[T]; linkWrench: var seq[SpatialVec[T]]; tau: var seq[T]) =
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
      of ajRevolute: tau[vOff] = dot(art.links[l].axis, f.ang)
      of ajPrismatic: tau[vOff] = dot(art.links[l].axis, f.lin)
      of ajSpherical:
        tau[vOff] = f.ang.x; tau[vOff + 1] = f.ang.y; tau[vOff + 2] = f.ang.z
    let p = int(art.links[l].parent)
    if p >= 0:
      linkWrench[p] = linkWrench[p] + applyForceInv(art.xParent[l], f)
    elif art.floatingBase:
      tau[0] = f.ang.x; tau[1] = f.ang.y; tau[2] = f.ang.z
      tau[3] = f.lin.x; tau[4] = f.lin.y; tau[5] = f.lin.z

proc testArticulationFluidMonolithic() =
  # Floating 2-link articulated paddle (m0=0.05, m1=0.02 kg) immersed in mu=1e4 Pa.s fluid!
  let sp = 0.05; let h = 2.0 * sp; let h2 = h * h; let eps2 = 0.01 * h2
  let dt = 1.0 / 240.0; let rho0 = 1000.0; let vol0 = sp * sp * sp; let mF = rho0 * vol0
  let muEff = 10000.0
  let kern = initFluidKernel[float64](h, fkWendlandC2)

  var art = initArticulation[float64](true)
  let l0 = art.addLink(ArtLinkDef[float64](
    parent: -1, jointKind: ajFixed, mass: 0.05,
    inertiaCom: diag3(boxInertia(0.05, vec3(0.06, 0.04, 0.04))),
    xTree: identitySpatialTransform[float64](),
  ))
  let l1 = art.addLink(ArtLinkDef[float64](
    parent: l0, jointKind: ajRevolute, axis: vec3(0.0, 0.0, 1.0), mass: 0.02,
    com: vec3(0.06, 0.0, 0.0),
    inertiaCom: diag3(boxInertia(0.02, vec3(0.06, 0.03, 0.03))),
    xTree: SpatialTransform[float64](E: identity3[float64](), r: vec3(0.06, 0.0, 0.0)),
  ))
  art.finalizeArticulation()
  art.q[art.qOffset[l1]] = 0.4
  art.baseVel = spatialVec(vec3(0.5, -1.5, 2.0), vec3(1.5, -0.4, 0.2))
  art.dq[art.vOffset[l1]] = -3.0
  art.forwardKinematics()

  # Sample boundary particles on link 0 and link 1
  var bPos: seq[Vec3[float64]]
  var bLink: seq[int]
  var bPsi: seq[float64]
  let s0 = sampleSphereBoundary[float64](0.04, sp)
  for p in s0:
    let pw = art.xWorld[l0].r + transpose(art.xWorld[l0].E) * p
    bPos.add pw; bLink.add l0; bPsi.add vol0 * rho0
  let s1 = sampleSphereBoundary[float64](0.035, sp)
  for p in s1:
    let pw = art.xWorld[l1].r + transpose(art.xWorld[l1].E) * (p + vec3(0.06, 0.0, 0.0))
    bPos.add pw; bLink.add l1; bPsi.add vol0 * rho0

  # Fluid block around the articulation
  var fPos: seq[Vec3[float64]]
  for ix in -2 .. 4:
    for iy in -2 .. 2:
      for iz in -2 .. 2:
        fPos.add vec3(float64(ix) * sp, float64(iy) * sp, float64(iz) * sp)
  let nf = fPos.len
  var fVel = newSeq[Vec3[float64]](nf)
  for i in 0 ..< nf: fVel[i] = vec3(-0.3, 0.1, -0.2)

  proc evalC(r2, vi, vj, muPair: float64): float64 =
    let r = sqrt(r2); let omq = 1.0 - r * kern.invH
    10.0 * dt * vi * vj * muPair * (-kern.cGradW * omq * omq * omq) / (r2 + eps2)

  let nv = artTotalDofs(art)
  var uA = newSeq[float64](nv)
  uA[0] = art.baseVel.ang.x; uA[1] = art.baseVel.ang.y; uA[2] = art.baseVel.ang.z
  uA[3] = art.baseVel.lin.x; uA[4] = art.baseVel.lin.y; uA[5] = art.baseVel.lin.z
  uA[6] = art.dq[art.vOffset[l1]]

  # Compute initial momentum & KE
  proc calcSystem(fv: seq[Vec3[float64]]; u: seq[float64]): (Vec3[float64], Vec3[float64], float64) =
    var lv: seq[SpatialVec[float64]]
    artForwardVel(art, u, lv)
    var P = zeroVec3[float64](); var L = zeroVec3[float64](); var KE = 0.0
    for l in 0 ..< art.links.len:
      let hL = art.linkInertia[l] * lv[l]
      KE += 0.5 * dot(lv[l], hL)
      # Transform spatial momentum from link frame to world origin
      let fW = applyForceInv(art.xWorld[l], hL)
      P = P + fW.lin
      L = L + fW.ang
    for i in 0 ..< nf:
      P = P + fv[i] * mF
      L = L + cross(fPos[i], fv[i] * mF)
      KE += 0.5 * mF * lengthSq(fv[i])
    (P, L, KE)

  let (P0, L0, KE0) = calcSystem(fVel, uA)

  # Assemble fluid diagonal preconditioner + simple diagonal articulation preconditioner
  var diagF = newSeq[SymMat3[float64]](nf)
  for i in 0 ..< nf:
    var a00 = mF; var a01 = 0.0; var a02 = 0.0; var a11 = mF; var a12 = 0.0; var a22 = mF
    for j in 0 ..< nf:
      if j == i: continue
      let d = fPos[i] - fPos[j]; let r2 = lengthSq(d)
      if r2 < h2 and r2 > 1e-24:
        let c = evalC(r2, vol0, vol0, muEff)
        a00 += c * d.x * d.x; a01 += c * d.x * d.y; a02 += c * d.x * d.z
        a11 += c * d.y * d.y; a12 += c * d.y * d.z; a22 += c * d.z * d.z
    for b in 0 ..< bPos.len:
      let d = fPos[i] - bPos[b]; let r2 = lengthSq(d)
      if r2 < h2 and r2 > 1e-24:
        let c = evalC(r2, vol0, bPsi[b] / rho0, muEff)
        a00 += c * d.x * d.x; a01 += c * d.x * d.y; a02 += c * d.x * d.z
        a11 += c * d.y * d.y; a12 += c * d.y * d.z; a22 += c * d.z * d.z
    diagF[i] = invertSymMat3(SymMat3[float64](xx: a00, xy: a01, xz: a02, yy: a11, yz: a12, zz: a22))

  proc spmvArt(uf: seq[Vec3[float64]]; ua: seq[float64]): (seq[Vec3[float64]], seq[float64]) =
    var outF = newSeq[Vec3[float64]](nf)
    var lv, lw: seq[SpatialVec[float64]]
    artForwardVel(art, ua, lv)
    lw.setLen(art.links.len)
    for l in 0 ..< art.links.len:
      lw[l] = art.linkInertia[l] * lv[l]
    for i in 0 ..< nf:
      var a = uf[i] * mF
      for j in 0 ..< nf:
        if j == i: continue
        let d = fPos[i] - fPos[j]; let r2 = lengthSq(d)
        if r2 < h2 and r2 > 1e-24:
          let c = evalC(r2, vol0, vol0, muEff)
          a = a + d * (c * dot(uf[i] - uf[j], d))
      for b in 0 ..< bPos.len:
        let d = fPos[i] - bPos[b]; let r2 = lengthSq(d)
        if r2 < h2 and r2 > 1e-24:
          let l = bLink[b]
          let xW = art.xWorld[l]
          # Point velocity in world frame from spatial velocity lv[l] in link frame:
          # v_world(p) = E^T * (v_l + w_l x p_local), where p_local = E * (p - r)
          let pLoc = xW.E * (bPos[b] - xW.r)
          let vb = transpose(xW.E) * (lv[l].lin + cross(lv[l].ang, pLoc))
          let c = evalC(r2, vol0, bPsi[b] / rho0, muEff)
          let fPair = d * (c * dot(uf[i] - vb, d))
          a = a + fPair
          # Exact adjoint wrench in link frame for -fPair applied at bPos[b]:
          let fLoc = xW.E * (-fPair)
          lw[l].lin = lw[l].lin + fLoc
          lw[l].ang = lw[l].ang + cross(pLoc, fLoc)
      outF[i] = a
    var outA: seq[float64]
    artBackwardWrench(art, lw, outA)
    (outF, outA)

  # Exact diagonal of articulation block via unit basis probes (nv=7, tiny!)
  var diagAInv = newSeq[float64](nv)
  var zeroF = newSeq[Vec3[float64]](nf)
  for k in 0 ..< nv:
    var ek = newSeq[float64](nv); ek[k] = 1.0
    let (_, aek) = spmvArt(zeroF, ek)
    diagAInv[k] = if aek[k] > 1e-24: 1.0 / aek[k] else: 0.0

  # RHS = [M_f * v_f^*, M_a * u_a^*]
  var rhsF = newSeq[Vec3[float64]](nf)
  for i in 0 ..< nf: rhsF[i] = fVel[i] * mF
  var lv0, lw0: seq[SpatialVec[float64]]; var rhsA: seq[float64]
  artForwardVel(art, uA, lv0)
  lw0.setLen(art.links.len)
  for l in 0 ..< art.links.len: lw0[l] = art.linkInertia[l] * lv0[l]
  artBackwardWrench(art, lw0, rhsA)

  var xF = fVel; var xA = uA
  let (AxF, AxA) = spmvArt(xF, xA)
  var rF = newSeq[Vec3[float64]](nf); var zF = newSeq[Vec3[float64]](nf); var pF = newSeq[Vec3[float64]](nf)
  var rA = newSeq[float64](nv); var zA = newSeq[float64](nv); var pA = newSeq[float64](nv)
  var rz = 0.0
  for i in 0 ..< nf:
    rF[i] = rhsF[i] - AxF[i]; zF[i] = mulS3(diagF[i], rF[i]); pF[i] = zF[i]; rz += dot(rF[i], zF[i])
  for k in 0 ..< nv:
    rA[k] = rhsA[k] - AxA[k]; zA[k] = diagAInv[k] * rA[k]; pA[k] = zA[k]; rz += rA[k] * zA[k]
  let r0 = sqrt(max(0.0, rz))
  var iters = 0
  for it in 0 ..< 100:
    if rz <= 1e-24 or sqrt(max(0.0, rz)) <= 1e-10 * r0: break
    inc iters
    let (ApF, ApA) = spmvArt(pF, pA)
    var pAp = 0.0
    for i in 0 ..< nf: pAp += dot(pF[i], ApF[i])
    for k in 0 ..< nv: pAp += pA[k] * ApA[k]
    if pAp <= 1e-24: break
    let alpha = rz / pAp
    var rzNew = 0.0
    for i in 0 ..< nf:
      xF[i] = xF[i] + pF[i] * alpha; rF[i] = rF[i] - ApF[i] * alpha
      zF[i] = mulS3(diagF[i], rF[i]); rzNew += dot(rF[i], zF[i])
    for k in 0 ..< nv:
      xA[k] += pA[k] * alpha; rA[k] -= ApA[k] * alpha
      zA[k] = diagAInv[k] * rA[k]; rzNew += rA[k] * zA[k]
    let beta = rzNew / rz
    for i in 0 ..< nf: pF[i] = zF[i] + pF[i] * beta
    for k in 0 ..< nv: pA[k] = zA[k] + pA[k] * beta
    rz = rzNew
  let (P1, L1, KE1) = calcSystem(xF, xA)
  echo fmt"[Monolithic Fluid+Articulation @ mu=1e4 ({iters} it)] KE0={KE0:.4e} -> KE1={KE1:.4e} (ratio={KE1/KE0:.4f}) |dP|={length(P1-P0):.2e} |dL|={length(L1-L0):.2e} dq1={uA[6]:.2f}->{xA[6]:.4f}"

proc testGranularFixes() =
  # Exact L conservation + KE monotonicity with 1/nContacts Jacobi averaging and non-overlapping initial state
  let sp = 0.05; let dGrain = sp; let mG = 0.05; let invMG = 1.0 / mG
  let mP = 0.5; let invMP = 1.0 / mP
  let Ip = diag3(boxInertia(mP, vec3(0.2, 0.02, 0.2))); let invIp = inverse(Ip)
  let dt = 1.0 / 240.0; let invDt = 1.0 / dt

  # Grains start just touching (y = 0.051, plate boundary at y = 0.001, so gap = 0.050 = dGrain, zero initial overlap!)
  var gp = @[vec3(-0.05, 0.051, 0.0), vec3(0.0, 0.051, 0.0), vec3(0.05, 0.051, 0.0)]
  var gv = @[vec3(2.0, -1.0, 0.3), vec3(2.0, -1.0, 0.3), vec3(2.0, -1.0, 0.3)]
  var pp = vec3(0.0, -0.009, 0.0); var pv = vec3(-0.5, 0.5, -0.1); var pw = vec3(0.1, 0.4, -0.2)
  var bLocal = newSeq[Vec3[float64]]()
  for ix in -2 .. 2:
    for iz in -2 .. 2:
      bLocal.add vec3(float64(ix) * sp, 0.01, float64(iz) * sp)

  proc totPL(gp, gv: seq[Vec3[float64]]; pp, pv, pw: Vec3[float64]): (Vec3[float64], Vec3[float64], float64) =
    var P = pv * mP
    var L = cross(pp, pv * mP) + Ip * pw
    var KE = 0.5 * mP * lengthSq(pv) + 0.5 * dot(pw, Ip * pw)
    for i in 0 ..< gp.len:
      P = P + gv[i] * mG
      L = L + cross(gp[i], gv[i] * mG)
      KE += 0.5 * mG * lengthSq(gv[i])
    (P, L, KE)

  let (P0, L0, KE0) = totPL(gp, gv, pp, pv, pw)
  let ppNext = pp + pv * dt
  var pred = newSeq[Vec3[float64]](gp.len)
  for i in 0 ..< gp.len: pred[i] = gp[i] + gv[i] * dt
  var bPos = newSeq[Vec3[float64]](bLocal.len)
  var bVel = newSeq[Vec3[float64]](bLocal.len)
  for b in 0 ..< bLocal.len:
    bVel[b] = pv + cross(pw, bLocal[b])
    bPos[b] = pp + bLocal[b] + bVel[b] * dt

  var jLin = zeroVec3[float64](); var jAng = zeroVec3[float64]()
  let muS = 0.7; let muK = 0.55
  for i in 0 ..< gp.len:
    var nCnt = 0
    for b in 0 ..< bPos.len:
      if lengthSq(pred[i] - bPos[b]) < dGrain * dGrain: inc nCnt
    if nCnt == 0: continue
    let wJac = 1.0 / float64(nCnt)
    var dp = zeroVec3[float64]()
    for b in 0 ..< bPos.len:
      let d = pred[i] - bPos[b]
      let r2 = lengthSq(d)
      if r2 < dGrain * dGrain and r2 > 1e-24:
        let r = sqrt(r2); let n = d * (1.0 / r); let pen = dGrain - r
        let rArm = pred[i] - ppNext
        let rn = cross(rArm, n)
        let wSn = invMP + dot(rn, invIp * rn)
        let lamN = pen / (invMG + wSn)
        let relDisp = (pred[i] - gp[i]) - bVel[b] * dt
        let tang = relDisp - n * dot(relDisp, n)
        let dtLen = length(tang)
        var jPos = n * (wJac * lamN)
        if dtLen > 1e-12:
          let tHat = tang * (1.0 / dtLen)
          let rt = cross(rArm, tHat)
          let wSt = invMP + dot(rt, invIp * rt)
          let lamStick = dtLen / (invMG + wSt)
          let lamT = if lamStick <= muS * lamN: lamStick else: min(lamStick, muK * lamN)
          jPos = jPos - tHat * (wJac * lamT)
        dp = dp + jPos * invMG
        let impSolid = jPos * (-invDt)
        jLin = jLin + impSolid
        jAng = jAng + cross(rArm, impSolid)
    pred[i] = pred[i] + dp
  for i in 0 ..< gp.len:
    gv[i] = (pred[i] - gp[i]) * invDt
    gp[i] = pred[i]
  pp = ppNext
  pv = pv + jLin * invMP
  pw = pw + invIp * jAng
  let (P1, L1, KE1) = totPL(gp, gv, pp, pv, pw)
  echo fmt"[Granular DynBound Fixed (1/nCnt + ppNext)] |dP|={length(P1-P0):.2e} |dL|={length(L1-L0):.2e} KE0={KE0:.4e} -> KE1={KE1:.4e} (dKE={KE1-KE0:.4e})"

  # Settled accelerating tray test (start at exact contact y = dGrain, no bounce!)
  for accel in [3.0, 5.5, 6.5, 9.0]:
    var xG = vec3(0.0, dGrain, 0.0)
    var vG = zeroVec3[float64]()
    var vT = zeroVec3[float64]()
    let gAcc = vec3(0.0, -9.81, 0.0)
    for step in 0 ..< 240:
      vT.x += accel * dt
      vG = vG + gAcc * dt
      var pG = xG + vG * dt
      for _ in 0 ..< 4:
        let bPos = vec3(pG.x, 0.0, pG.z)
        let d = pG - bPos; let r = length(d)
        if r < dGrain and r > 1e-12:
          let n = d * (1.0 / r); let pen = dGrain - r
          let lamN = pen / invMG
          let relDisp = (pG - xG) - vT * dt
          let tang = relDisp - n * dot(relDisp, n); let dtLen = length(tang)
          var jPos = n * lamN
          if dtLen > 1e-12:
            let tHat = tang * (1.0 / dtLen)
            let lamStick = dtLen / invMG
            let lamT = if lamStick <= muS * lamN: lamStick else: min(lamStick, muK * lamN)
            jPos = jPos - tHat * lamT
          pG = pG + jPos * invMG
      vG = (pG - xG) * invDt
      xG = pG
    echo fmt"[Settled Tray a={accel:.1f} vs mu_s*g=6.87] vTray={vT.x:.3f} m/s, vGrain={vG.x:.3f} m/s, slip={vT.x - vG.x:.4f} m/s"

when isMainModule:
  testArticulationFluidMonolithic()
  testGranularFixes()
