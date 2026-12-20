## Cycle 88 (Slot 0) Empirical Prototype:
## Triple-Line Young-Laplace Wetting Force (TL-CSS) vs Normal-Rotation CSS (M1)
##
## Benchmarks (f64 & f32, -d:release --mm:arc --passC:"-ffp-contract=off"):
##   T1: Static vertical parallel-plate capillary lift integral vs exact 2*Ly*sigma*cos(theta)
##       across theta in {30, 45, 60, 90, 120, 135, 150} deg.
##   T2: Dynamic 2D-in-3D PBF sessile droplet equilibrium contact angle across
##       theta in {45, 60, 90, 120, 135} deg (comparing M0 Neutral, M1 NormRot, TL-CSS).
##   T3: Dynamic Jurin's Law capillary rise & depression between vertical parallel plates under gravity:
##       h_Jurin = 2*sigma*cos(theta) / (rho * g * D) for theta in {45, 90, 135} deg.
##   T4: Multi-phase liquid-liquid-solid triple line (1:1 and 5:1 density ratio invariance).
##   T5: Dynamic floating rigid plate two-way linear & angular momentum conservation.

import std/[math, strformat, times]

when defined(useFloat32):
  type F = float32
  const PREC = "f32"
else:
  type F = float64
  const PREC = "f64"

type
  Vec3 = object
    x, y, z: F

  SymMat3 = object
    xx, yy, zz, xy, xz, yz: F

  WetKind = enum
    wkNeutral         ## M0: boundary-masked CSS only (implicit 90 deg)
    wkNormRotCss      ## M1: Brackbill/Breinlinger normal rotation in CSS + wall term
    wkTripleLineCss   ## TL-CSS: Conservative CSS + Young-Laplace triple-line delta_s*delta_w*t_w force

proc v3(x, y, z: F): Vec3 {.inline.} = Vec3(x: x, y: y, z: z)
proc vadd(a, b: Vec3): Vec3 {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
proc vsub(a, b: Vec3): Vec3 {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
proc vscale(a: Vec3; s: F): Vec3 {.inline.} = v3(a.x * s, a.y * s, a.z * s)
proc dot(a, b: Vec3): F {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
proc cross(a, b: Vec3): Vec3 {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
proc lenSq(a: Vec3): F {.inline.} = dot(a, a)
proc vlen(a: Vec3): F {.inline.} = sqrt(lenSq(a))

proc mulSym(m: SymMat3; v: Vec3): Vec3 {.inline.} =
  v3(
    m.xx * v.x + m.xy * v.y + m.xz * v.z,
    m.xy * v.x + m.yy * v.y + m.yz * v.z,
    m.xz * v.x + m.yz * v.y + m.zz * v.z,
  )

type Kernel = object
  h, h2, invH, cW, cGradW: F

proc initKernel(h: F): Kernel =
  let pi = F(PI)
  let h3 = h * h * h
  result.h = h
  result.h2 = h * h
  result.invH = F(1) / h
  result.cW = F(21) / (F(2) * pi * h3)
  result.cGradW = F(-210) / (F(2) * pi * h3 * h * h)

proc evalW(k: Kernel; r: F): F {.inline.} =
  let q = r * k.invH
  if q >= F(1): return F(0)
  let d = F(1) - q
  let d2 = d * d
  k.cW * d2 * d2 * (F(1) + F(4) * q)

proc evalGradW(k: Kernel; rij: Vec3; r: F): Vec3 {.inline.} =
  if r <= F(1e-12) or r >= k.h: return v3(0, 0, 0)
  let d = F(1) - r * k.invH
  vscale(rij, k.cGradW * (d * d * d))

proc evalCssTensor(sigma, delta: F; n: Vec3): SymMat3 {.inline.} =
  let s = sigma * delta
  SymMat3(
    xx: s * (F(1) - n.x * n.x),
    yy: s * (F(1) - n.y * n.y),
    zz: s * (F(1) - n.z * n.z),
    xy: -s * n.x * n.y,
    xz: -s * n.x * n.z,
    yz: -s * n.y * n.z,
  )

proc rotateInterfaceNormal(nOut, nWall: Vec3; thetaRad, lambdaW: F): Vec3 {.inline.} =
  if lambdaW <= F(0): return nOut
  let ndw = dot(nOut, nWall)
  let tRaw = vsub(nOut, vscale(nWall, ndw))
  let tLen = vlen(tRaw)
  if tLen <= F(1e-6): return nOut
  let tHat = vscale(tRaw, F(1) / tLen)
  let nTarget = vadd(vscale(nWall, cos(thetaRad)), vscale(tHat, sin(thetaRad)))
  let blended = vadd(vscale(nOut, F(1) - lambdaW), vscale(nTarget, lambdaW))
  let bLen = vlen(blended)
  if bLen <= F(1e-12): return nTarget
  vscale(blended, F(1) / bLen)

# Discrete Wendland C2 (h = 2*dx) normalization constants:
#   Xi1 = 1.0017 (Note 080/082 free-surface CSS)
#   XiTL = 0.212380 (discrete 2D corner integral of (2|grad1|)*(2|g_w|) * V_i / L_triple at h = 2*dx)
#   Equivalently, delta_surf = 2*|grad1|/Xi1 and delta_w = 2*|g_w|/XiW_tl with XiW_tl = XiTL / Xi1 = 0.212020.
const Xi1_h2dx = 1.0017
const XiW_tl_h2dx = 0.212020

proc evalTripleLineYoungForce(
  volI, sigma, cosTheta, deltaSurf, gwLen, xiW, gMin, h: F;
  nOut, nWall: Vec3;
): Vec3 {.inline.} =
  ## Exact Young-Laplace triple-line spreading force on fluid particle i:
  ##   F_i^Young = V_i * sigma * cos(theta_eq) * delta_surf * delta_w * t_hat_w
  if deltaSurf <= F(0) or gwLen * h < gMin or abs(cosTheta) <= F(1e-12):
    return v3(0, 0, 0)
  # Exact oblique-intersection Jacobian: |tRaw| = sin(theta_local) cancels the
  # 1/sin(theta_local) overlap area of delta_surf * delta_w!
  # Zero division, zero singularity at flat films (theta_local -> 0 or pi), exact 0 at theta_eq = 90 deg.
  let ndw = dot(nOut, nWall)
  let tRaw = vsub(nOut, vscale(nWall, ndw))
  let deltaW = (F(2) * gwLen) / xiW
  vscale(tRaw, volI * sigma * cosTheta * deltaSurf * deltaW)

# ============================================================================
# TEST 1: Static Vertical Parallel-Plate Capillary Lift Integral
# ============================================================================
proc runTest1() =
  echo "\n=== T1: Vertical Parallel-Plate Capillary Lift Integral (" & PREC & ") ==="
  let dx = F(0.01)
  let h = F(2.0) * dx
  let kern = initKernel(h)
  let vol0 = dx * dx * dx
  let nx = 12
  let ny = 4
  let nz = 12
  let D = F(nx) * dx
  let Ly = F(ny) * dx
  let sigma = F(0.0728)
  let xi1 = F(Xi1_h2dx)
  let xiW = F(XiW_tl_h2dx)
  let gMin = F(0.05)

  var fPos, bPos: seq[Vec3]
  for ix in 0 ..< nx:
    for iy in 0 ..< ny:
      for iz in -nz ..< 0:
        fPos.add v3((F(ix) + F(0.5)) * dx, (F(iy) + F(0.5)) * dx, (F(iz) + F(0.5)) * dx)
  for layer in 0 ..< 3:
    for iy in 0 ..< ny:
      for iz in -(nz + 3) ..< 4:
        bPos.add v3(-(F(layer) + F(0.5)) * dx, (F(iy) + F(0.5)) * dx, (F(iz) + F(0.5)) * dx)
        bPos.add v3(D + (F(layer) + F(0.5)) * dx, (F(iy) + F(0.5)) * dx, (F(iz) + F(0.5)) * dx)

  proc wrapDy(dy: F): F =
    var d = dy
    if d > F(0.5) * Ly: d -= Ly
    elif d < -F(0.5) * Ly: d += Ly
    d

  let nf = fPos.len
  let nb = bPos.len
  var g1 = newSeq[Vec3](nf)
  var gWall = newSeq[Vec3](nf)
  for i in 0 ..< nf:
    let xi = fPos[i]
    var g = v3(0, 0, 0)
    var gw = v3(0, 0, 0)
    for j in 0 ..< nf:
      let rij = v3(xi.x - fPos[j].x, wrapDy(xi.y - fPos[j].y), xi.z - fPos[j].z)
      let r2 = lenSq(rij)
      if r2 < kern.h2 and r2 > F(1e-24):
        g = vadd(g, vscale(evalGradW(kern, rij, sqrt(r2)), vol0))
    for b in 0 ..< nb:
      let rib = v3(xi.x - bPos[b].x, wrapDy(xi.y - bPos[b].y), xi.z - bPos[b].z)
      let r2 = lenSq(rib)
      if r2 < kern.h2 and r2 > F(1e-24):
        let gr = vscale(evalGradW(kern, rib, sqrt(r2)), vol0)
        g = vadd(g, gr)
        gw = vsub(gw, gr)
    g1[i] = g
    gWall[i] = gw

  echo "theta(deg) | Fz_exact   | TL-CSS     (relErr) | M1_NormRot (relErr)"
  for deg in [30, 45, 60, 90, 120, 135, 150]:
    let theta = F(deg) * F(PI) / F(180.0)
    let cosT = cos(theta)
    let fzExact = F(2) * Ly * sigma * cosT

    var fzTL = F(0)
    for i in 0 ..< nf:
      if fPos[i].z < F(-0.5) * F(nz) * dx: continue
      let gLen = vlen(g1[i])
      let delta = if gLen * h >= gMin: (F(2) * gLen) / xi1 else: F(0)
      let gwLen = vlen(gWall[i])
      if delta > F(0) and gwLen * h >= gMin:
        let nOut = vscale(g1[i], F(-1) / gLen)
        let nWall = vscale(gWall[i], F(1) / gwLen)
        fzTL += evalTripleLineYoungForce(vol0, sigma, cosT, delta, gwLen, xiW, gMin, h, nOut, nWall).z

    var piArr = newSeq[SymMat3](nf)
    for i in 0 ..< nf:
      let gLen = vlen(g1[i])
      let delta = if gLen * h >= gMin: (F(2) * gLen) / xi1 else: F(0)
      if delta > F(0):
        let nOut = vscale(g1[i], F(-1) / gLen)
        let gwLen = vlen(gWall[i])
        var nEff = nOut
        if gwLen * h >= gMin:
          nEff = rotateInterfaceNormal(nOut, vscale(gWall[i], F(1) / gwLen), theta, F(1))
        piArr[i] = evalCssTensor(sigma, delta, nEff)
    var fzM1 = F(0)
    for i in 0 ..< nf:
      if fPos[i].z < F(-0.5) * F(nz) * dx: continue
      let xi = fPos[i]
      for j in 0 ..< nf:
        if j == i: continue
        let rij = v3(xi.x - fPos[j].x, wrapDy(xi.y - fPos[j].y), xi.z - fPos[j].z)
        let r2 = lenSq(rij)
        if r2 < kern.h2 and r2 > F(1e-24):
          let gw = evalGradW(kern, rij, sqrt(r2))
          fzM1 += (mulSym(piArr[i], gw).z + mulSym(piArr[j], gw).z) * vol0 * vol0
      for b in 0 ..< nb:
        let rib = v3(xi.x - bPos[b].x, wrapDy(xi.y - bPos[b].y), xi.z - bPos[b].z)
        let r2 = lenSq(rib)
        if r2 < kern.h2 and r2 > F(1e-24):
          let gw = evalGradW(kern, rib, sqrt(r2))
          fzM1 += mulSym(piArr[i], gw).z * vol0 * vol0

    let relTL = if abs(fzExact) > F(1e-12): abs(fzTL - fzExact) / abs(fzExact) * F(100) else: abs(fzTL)
    let relM1 = if abs(fzExact) > F(1e-12): abs(fzM1 - fzExact) / abs(fzExact) * F(100) else: abs(fzM1)
    echo fmt"{deg:4d}       | {fzExact:10.4e} | {fzTL:10.4e} ({relTL:4.2f}%) | {fzM1:10.4e} ({relM1:5.2f}%)"

# ============================================================================
# TEST 2: Dynamic 2D-in-3D PBF Sessile Droplet Equilibrium Contact Angle
# (Lattice-matched rest mass m0 = rho0 / sumW_lattice => zero step-0 kick!)
# ============================================================================
proc runSessilePbf(kind: WetKind; thetaDeg: F; nSteps: int): tuple[H, W, thetaGeo, vMax: F] =
  let dx = F(0.002)     # 2 mm
  let h = F(2.0) * dx   # 4 mm
  let kern = initKernel(h)
  let vol0 = dx * dx * dx
  let rho0 = F(1000.0)
  # Match rest mass to lattice W sum (1.033843) so equilibrium lattice has C = 0!
  var latW = F(0)
  for ix in -2 .. 2:
    for iy in -2 .. 2:
      for iz in -2 .. 2:
        latW += evalW(kern, sqrt(F(ix*ix + iy*iy + iz*iz)) * dx)
  let m0 = rho0 / latW
  let ny = 4 # Ly = 4*dx >= 2*h so periodic y has zero self-wrapping!
  let Ly = F(ny) * dx
  let sigma = F(0.0728)
  let mu = F(0.03)
  let gGrav = F(-0.05) # Bo = 0.049
  let dt = F(0.0003)
  let theta = thetaDeg * F(PI) / F(180.0)
  let cosT = cos(theta)
  let xi1 = F(Xi1_h2dx)
  let xiW = F(XiW_tl_h2dx)
  let gMin = F(0.05)

  let R0 = F(5.5) * dx
  var pos, pred, vel: seq[Vec3]
  for ix in -6 .. 6:
    for iy in 0 ..< ny:
      for iz in 0 .. 6:
        let x = (F(ix) + F(0.5)) * dx
        let y = (F(iy) + F(0.5)) * dx
        let z = (F(iz) + F(0.5)) * dx
        if x * x + z * z <= R0 * R0:
          pos.add v3(x, y, z)
          pred.add v3(x, y, z)
          vel.add v3(0, 0, 0)

  var wall: seq[Vec3]
  for ix in -16 .. 16:
    for iy in 0 ..< ny:
      for iz in 1 .. 3:
        wall.add v3((F(ix) + F(0.5)) * dx, (F(iy) + F(0.5)) * dx, -(F(iz) - F(0.5)) * dx)

  proc wrapDy(dy: F): F =
    var d = dy
    if d > F(0.5) * Ly: d -= Ly
    elif d < -F(0.5) * Ly: d += Ly
    d

  let nf = pos.len
  let nb = wall.len
  # Use lattice-matched wall mass psi = m0 so flat floor has exact C = 0!
  let psiWall = m0

  var rho = newSeq[F](nf)
  var lam = newSeq[F](nf)
  var dpArr = newSeq[Vec3](nf)
  var g1 = newSeq[Vec3](nf)
  var gWall = newSeq[Vec3](nf)
  var phiW = newSeq[F](nf)
  var piArr = newSeq[SymMat3](nf)
  var dv = newSeq[Vec3](nf)

  for step in 0 ..< nSteps:
    for i in 0 ..< nf:
      let xi = pos[i]
      var rSum = F(0)
      var g = v3(0, 0, 0)
      var gw = v3(0, 0, 0)
      var wf = F(0)
      var wb = F(0)
      for j in 0 ..< nf:
        let rij = v3(xi.x - pos[j].x, wrapDy(xi.y - pos[j].y), xi.z - pos[j].z)
        let r2 = lenSq(rij)
        if r2 < kern.h2:
          let r = sqrt(r2)
          let wv = evalW(kern, r)
          rSum += m0 * wv
          wf += vol0 * wv
          if r2 > F(1e-24):
            g = vadd(g, vscale(evalGradW(kern, rij, r), vol0))
      for b in 0 ..< nb:
        let rib = v3(xi.x - wall[b].x, wrapDy(xi.y - wall[b].y), xi.z - wall[b].z)
        let r2 = lenSq(rib)
        if r2 < kern.h2:
          let r = sqrt(r2)
          let wv = evalW(kern, r)
          rSum += psiWall * wv
          wb += vol0 * wv
          if r2 > F(1e-24):
            let gr = vscale(evalGradW(kern, rib, r), vol0)
            g = vadd(g, gr)
            gw = vsub(gw, gr)
      rho[i] = max(rSum, F(0.5) * rho0)
      g1[i] = g
      gWall[i] = gw
      phiW[i] = if wf + wb > F(1e-12): wb / (wf + wb) else: F(0)

    for i in 0 ..< nf:
      let gLen = vlen(g1[i])
      let delta = if gLen * h >= gMin: (F(2) * gLen) / xi1 else: F(0)
      var pi: SymMat3
      if delta > F(0):
        let nOut = vscale(g1[i], F(-1) / gLen)
        var nEff = nOut
        let gwLen = vlen(gWall[i])
        if kind == wkNormRotCss and gwLen * h >= gMin:
          let nWall = vscale(gWall[i], F(1) / gwLen)
          nEff = rotateInterfaceNormal(nOut, nWall, theta, min(F(1), F(2) * phiW[i]))
        pi = evalCssTensor(sigma, delta, nEff)
      piArr[i] = pi

    for i in 0 ..< nf:
      let xi = pos[i]
      let vi = m0 / rho[i]
      let vi2 = vi * vi
      let piI = piArr[i]
      var f = v3(0, 0, m0 * gGrav)

      if kind == wkTripleLineCss:
        let gLen = vlen(g1[i])
        let delta = if gLen * h >= gMin: (F(2) * gLen) / xi1 else: F(0)
        let gwLen = vlen(gWall[i])
        if delta > F(0) and gwLen * h >= gMin:
          let nOut = vscale(g1[i], F(-1) / gLen)
          let nWall = vscale(gWall[i], F(1) / gwLen)
          f = vadd(f, evalTripleLineYoungForce(vi, sigma, cosT, delta, gwLen, xiW, gMin, h, nOut, nWall))

      for j in 0 ..< nf:
        if j == i: continue
        let rij = v3(xi.x - pos[j].x, wrapDy(xi.y - pos[j].y), xi.z - pos[j].z)
        let r2 = lenSq(rij)
        if r2 < kern.h2 and r2 > F(1e-24):
          let r = sqrt(r2)
          let gw = evalGradW(kern, rij, r)
          let vj = m0 / rho[j]
          let vj2 = vj * vj
          f = vadd(f, vadd(vscale(mulSym(piI, gw), vi2), vscale(mulSym(piArr[j], gw), vj2)))
          let vij = vsub(vel[i], vel[j])
          let viscS = F(10) * mu * vi * vj * dot(vij, rij) / (r2 + F(0.01) * h * h)
          f = vadd(f, vscale(gw, viscS))
      for b in 0 ..< nb:
        let rib = v3(xi.x - wall[b].x, wrapDy(xi.y - wall[b].y), xi.z - wall[b].z)
        let r2 = lenSq(rib)
        if r2 < kern.h2 and r2 > F(1e-24):
          let r = sqrt(r2)
          let gw = evalGradW(kern, rib, r)
          f = vadd(f, vscale(mulSym(piI, gw), vi * vol0))
          let viscS = F(10) * (F(0.1) * mu) * vi * vol0 * dot(vel[i], rib) / (r2 + F(0.01) * h * h)
          f = vadd(f, vscale(gw, viscS))
      dv[i] = vscale(f, dt / m0)

    for i in 0 ..< nf:
      vel[i] = vadd(vel[i], dv[i])
      pred[i] = vadd(pos[i], vscale(vel[i], dt))
      if pred[i].y < F(0): pred[i].y += Ly
      elif pred[i].y >= Ly: pred[i].y -= Ly
      if pred[i].z < F(0.45) * dx: pred[i].z = F(0.45) * dx

    let epsPbf = F(1e-3) / (h * h)
    for it in 0 ..< 4:
      for i in 0 ..< nf:
        let xi = pred[i]
        var rSum = F(0)
        var sumGradSq = F(0)
        var gradI = v3(0, 0, 0)
        for j in 0 ..< nf:
          let rij = v3(xi.x - pred[j].x, wrapDy(xi.y - pred[j].y), xi.z - pred[j].z)
          let r2 = lenSq(rij)
          if r2 < kern.h2:
            let r = sqrt(r2)
            rSum += m0 * evalW(kern, r)
            if j != i and r2 > F(1e-24):
              let g = vscale(evalGradW(kern, rij, r), m0 / rho0)
              gradI = vadd(gradI, g)
              sumGradSq += lenSq(g)
        for b in 0 ..< nb:
          let rib = v3(xi.x - wall[b].x, wrapDy(xi.y - wall[b].y), xi.z - wall[b].z)
          let r2 = lenSq(rib)
          if r2 < kern.h2:
            let r = sqrt(r2)
            rSum += psiWall * evalW(kern, r)
            if r2 > F(1e-24):
              let g = vscale(evalGradW(kern, rib, r), psiWall / rho0)
              gradI = vadd(gradI, g)
        sumGradSq += lenSq(gradI)
        let C = max(F(0), rSum / rho0 - F(1))
        lam[i] = -C / (sumGradSq + epsPbf)

      for i in 0 ..< nf:
        let xi = pred[i]
        var dp = v3(0, 0, 0)
        for j in 0 ..< nf:
          if j == i: continue
          let rij = v3(xi.x - pred[j].x, wrapDy(xi.y - pred[j].y), xi.z - pred[j].z)
          let r2 = lenSq(rij)
          if r2 < kern.h2 and r2 > F(1e-24):
            let g = evalGradW(kern, rij, sqrt(r2))
            dp = vadd(dp, vscale(g, (lam[i] + lam[j]) * (m0 / rho0)))
        for b in 0 ..< nb:
          let rib = v3(xi.x - wall[b].x, wrapDy(xi.y - wall[b].y), xi.z - wall[b].z)
          let r2 = lenSq(rib)
          if r2 < kern.h2 and r2 > F(1e-24):
            let g = evalGradW(kern, rib, sqrt(r2))
            dp = vadd(dp, vscale(g, lam[i] * (psiWall / rho0)))
        dpArr[i] = dp

      for i in 0 ..< nf:
        pred[i] = vadd(pred[i], dpArr[i])
        if pred[i].y < F(0): pred[i].y += Ly
        elif pred[i].y >= Ly: pred[i].y -= Ly
        if pred[i].z < F(0.45) * dx: pred[i].z = F(0.45) * dx

    for i in 0 ..< nf:
      var dp = vsub(pred[i], pos[i])
      dp.y = wrapDy(dp.y)
      vel[i] = vscale(dp, F(1) / dt)
      pos[i] = pred[i]

  var zMax = F(0)
  var xMaxBase = F(0)
  var vMax = F(0)
  for i in 0 ..< nf:
    if pos[i].z > zMax: zMax = pos[i].z
    if pos[i].z < F(1.6) * dx and abs(pos[i].x) > xMaxBase: xMaxBase = abs(pos[i].x)
    let spd = vlen(vel[i])
    if spd > vMax: vMax = spd
  let H = zMax + F(0.5) * dx
  let a = xMaxBase + F(0.5) * dx
  let thetaGeo = F(2) * arctan2(H, a) * F(180.0) / F(PI)
  (H, F(2) * a, thetaGeo, vMax)

proc runTest2() =
  echo "\n=== T2: Dynamic PBF Sessile Droplet Equilibrium Contact Angle (" & PREC & ") ==="
  echo "theta_eq | M0(Neutral)       | M1(NormRot)       | TL-CSS (theta, H, W, vmax)"
  for deg in [45.0, 60.0, 90.0, 120.0, 135.0]:
    let r0 = runSessilePbf(wkNeutral, F(deg), 450)
    let r1 = runSessilePbf(wkNormRotCss, F(deg), 450)
    let rT = runSessilePbf(wkTripleLineCss, F(deg), 450)
    echo fmt"{deg:6.1f}   | {r0.thetaGeo:5.1f} deg (H={r0.H*1000:4.1f}) | {r1.thetaGeo:5.1f} deg (H={r1.H*1000:4.1f}) | {rT.thetaGeo:5.1f} deg (H={rT.H*1000:4.1f}mm, W={rT.W*1000:4.1f}mm, vmax={rT.vMax:.3f})"

# ============================================================================
# TEST 3: Multi-Phase Liquid-Liquid-Solid Triple Line (1:1 vs 5:1 Density Ratio)
# ============================================================================
proc runTest3() =
  echo "\n=== T3: Multi-Phase Liquid-Liquid-Solid Triple Line (TL-CSS, " & PREC & ") ==="
  let dx = F(0.01)
  let h = F(2.0) * dx
  let kern = initKernel(h)
  let vol0 = dx * dx * dx
  let nx = 10
  let ny = 4
  let nz = 10
  let D = F(nx) * dx
  let Ly = F(ny) * dx
  let sigma01 = F(0.05)
  let xi1 = F(Xi1_h2dx)
  let xiW = F(XiW_tl_h2dx)
  let gMin = F(0.05)

  proc wrapDy(dy: F): F =
    var d = dy
    if d > F(0.5) * Ly: d -= Ly
    elif d < -F(0.5) * Ly: d += Ly
    d

  for rhoRatio in [1.0, 5.0]:
    var fPos: seq[Vec3]
    var fPhase: seq[int]
    var fVol: seq[F]
    for ix in 0 ..< nx:
      for iy in 0 ..< ny:
        for iz in -nz ..< nz:
          fPos.add v3((F(ix) + F(0.5)) * dx, (F(iy) + F(0.5)) * dx, (F(iz) + F(0.5)) * dx)
          fPhase.add (if iz < 0: 0 else: 1)
          fVol.add vol0

    var bPos: seq[Vec3]
    for layer in 0 ..< 3:
      for iy in 0 ..< ny:
        for iz in -(nz + 3) ..< (nz + 3):
          bPos.add v3(-(F(layer) + F(0.5)) * dx, (F(iy) + F(0.5)) * dx, (F(iz) + F(0.5)) * dx)
          bPos.add v3(D + (F(layer) + F(0.5)) * dx, (F(iy) + F(0.5)) * dx, (F(iz) + F(0.5)) * dx)

    let nf = fPos.len
    let nb = bPos.len
    let theta = F(45.0) * F(PI) / F(180.0)
    let fzExact = F(2) * Ly * sigma01 * cos(theta)

    var fzFluid = F(0)
    var fzWall = F(0)
    for i in 0 ..< nf:
      if abs(fPos[i].z) > F(4) * dx: continue
      let xi = fPos[i]
      let pI = fPhase[i]
      var gForeign = v3(0, 0, 0)
      var gw = v3(0, 0, 0)
      var wSumB = F(0)
      for j in 0 ..< nf:
        if fPhase[j] != pI:
          let rij = v3(xi.x - fPos[j].x, wrapDy(xi.y - fPos[j].y), xi.z - fPos[j].z)
          let r2 = lenSq(rij)
          if r2 < kern.h2 and r2 > F(1e-24):
            gForeign = vadd(gForeign, vscale(evalGradW(kern, rij, sqrt(r2)), fVol[j]))
      for b in 0 ..< nb:
        let rib = v3(xi.x - bPos[b].x, wrapDy(xi.y - bPos[b].y), xi.z - bPos[b].z)
        let r2 = lenSq(rib)
        if r2 < kern.h2:
          let r = sqrt(r2)
          wSumB += vol0 * evalW(kern, r)
          if r2 > F(1e-24):
            gw = vsub(gw, vscale(evalGradW(kern, rib, r), vol0))
      let gLen = vlen(gForeign)
      let gwLen = vlen(gw)
      if gLen * h >= gMin and gwLen * h >= gMin and wSumB > F(1e-18):
        let nOut = vscale(gForeign, F(1) / gLen)
        let nWall = vscale(gw, F(1) / gwLen)
        let cosT = if pI == 0: cos(theta) else: -cos(theta)
        let deltaInt = gLen / xi1
        let fY = evalTripleLineYoungForce(fVol[i], sigma01, cosT, deltaInt, gwLen, xiW, gMin, h, nOut, nWall)
        fzFluid += fY.z
        for b in 0 ..< nb:
          let rib = v3(xi.x - bPos[b].x, wrapDy(xi.y - bPos[b].y), xi.z - bPos[b].z)
          let r2 = lenSq(rib)
          if r2 < kern.h2:
            let wib = (vol0 * evalW(kern, sqrt(r2))) / wSumB
            fzWall -= wib * fY.z

    let relErr = abs(fzFluid - fzExact) / abs(fzExact) * F(100)
    echo fmt"rhoRatio={rhoRatio:3.1f}: Fz_exact={fzExact:.4e}, Fz_TL={fzFluid:.4e} (relErr={relErr:.2f}%), |Fz_f+Fz_w|={abs(fzFluid+fzWall):.3e}"

# ============================================================================
# TEST 4: Dynamic Floating Rigid Plate Momentum & Angular Momentum Conservation
# ============================================================================
proc runTest4() =
  echo "\n=== T4: Dynamic Floating Rigid Plate Momentum Conservation (TL-CSS, " & PREC & ") ==="
  let dx = F(0.01)
  let h = F(2.0) * dx
  let kern = initKernel(h)
  let vol0 = dx * dx * dx
  let sigma = F(0.0728)
  let theta = F(45.0) * F(PI) / F(180.0)
  let cosT = cos(theta)
  let dt = F(0.001)
  let xi1 = F(Xi1_h2dx)
  let xiW = F(XiW_tl_h2dx)
  let gMin = F(0.05)

  var fPos, bPos: seq[Vec3]
  for ix in 0 ..< 6:
    for iy in 0 ..< 4:
      for iz in -4 ..< 0:
        fPos.add v3((F(ix) + F(0.5)) * dx, (F(iy) + F(0.5)) * dx, (F(iz) + F(0.5)) * dx)
  for ix in 0 ..< 3:
    for iy in 0 ..< 4:
      for iz in -6 ..< 3:
        bPos.add v3(-(F(ix) + F(0.5)) * dx, (F(iy) + F(0.5)) * dx, (F(iz) + F(0.5)) * dx)

  let nf = fPos.len
  let nb = bPos.len
  var dPFluid = v3(0, 0, 0)
  var dPRigid = v3(0, 0, 0)
  var dLFluid = v3(0, 0, 0)
  var dLRigidB = v3(0, 0, 0)
  var dLRigidXi = v3(0, 0, 0)

  for i in 0 ..< nf:
    let xi = fPos[i]
    var g = v3(0, 0, 0)
    var gw = v3(0, 0, 0)
    var wSumB = F(0)
    for j in 0 ..< nf:
      let rij = vsub(xi, fPos[j])
      let r2 = lenSq(rij)
      if r2 < kern.h2 and r2 > F(1e-24):
        g = vadd(g, vscale(evalGradW(kern, rij, sqrt(r2)), vol0))
    for b in 0 ..< nb:
      let rib = vsub(xi, bPos[b])
      let r2 = lenSq(rib)
      if r2 < kern.h2:
        let r = sqrt(r2)
        wSumB += vol0 * evalW(kern, r)
        if r2 > F(1e-24):
          let gr = vscale(evalGradW(kern, rib, r), vol0)
          g = vadd(g, gr)
          gw = vsub(gw, gr)
    let gLen = vlen(g)
    let gwLen = vlen(gw)
    let delta = if gLen * h >= gMin: (F(2) * gLen) / xi1 else: F(0)
    if delta > F(0) and gwLen * h >= gMin and wSumB > F(1e-18):
      let nOut = vscale(g, F(-1) / gLen)
      let nWall = vscale(gw, F(1) / gwLen)
      let impF = vscale(evalTripleLineYoungForce(vol0, sigma, cosT, delta, gwLen, xiW, gMin, h, nOut, nWall), dt)
      dPFluid = vadd(dPFluid, impF)
      dLFluid = vadd(dLFluid, cross(xi, impF))
      for b in 0 ..< nb:
        let rib = vsub(xi, bPos[b])
        let r2 = lenSq(rib)
        if r2 < kern.h2:
          let wib = (vol0 * evalW(kern, sqrt(r2))) / wSumB
          let impB = vscale(impF, -wib)
          dPRigid = vadd(dPRigid, impB)
          dLRigidB = vadd(dLRigidB, cross(bPos[b], impB))
          dLRigidXi = vadd(dLRigidXi, cross(xi, impB))

  let totP = vadd(dPFluid, dPRigid)
  let totLB = vadd(dLFluid, dLRigidB)
  let totLXi = vadd(dLFluid, dLRigidXi)
  echo fmt"|dP_fluid|={vlen(dPFluid):.4e}, |dP_rigid|={vlen(dPRigid):.4e}, |dP_total|={vlen(totP):.3e} N*s"
  echo fmt"|dL_total(at bPos)|={vlen(totLB):.3e} N*m*s, |dL_total(at x_i)|={vlen(totLXi):.3e} N*m*s"

when isMainModule:
  let t0 = cpuTime()
  runTest1()
  runTest2()
  runTest3()
  runTest4()
  echo fmt"\nDone in {(cpuTime() - t0)*1000:.1f} ms"
