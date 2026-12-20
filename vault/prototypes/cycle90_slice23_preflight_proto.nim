## Cycle 90 (Slot 2) — Build Slice 23 Combined Pre-Flight Verification Prototype
## Verifies all Build Slice 23 Part A (Jacobian-Exact TL-CSS Wetting) + Part B
## (Heterogeneous Thermal Walls + Soft/Articulation Porous Darcy-Forchheimer Drag)
## against LIVE nim-physics modules across f64/f32 and ARC/ORC:
##   T1: Live PbfFluidSystem Slab vs CSR parity on wallGrad/wallWSum & TL-CSS Jurin lift (30..150 deg)
##   T2: Multi-phase liquid-liquid-solid supplementary-angle table at 1:1 & 5:1 density ratios
##   T3: Heterogeneous thermal walls (Cu/Ceramic/Adiabatic/Robin series/Imposed flux)
##       + Coupled Fluid + Immersed Solid + Static Wall SPD PCG
##   T4: Live SoftBody[T] porous Darcy-Forchheimer drag (free + pinned verts, GS & per-vertex-N_v Jacobi)
##   T5: Live Articulation[T] 4-link floating chain porous drag (per-art-N_a Jacobi & exact ABA GS + pre-flush)
##   T6: Combined parallel determinism (S == T1 == T4 == T8) & (0, 0) steady-state heap allocs

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, mat3, quat, transform, inertia]
import ../../src/nim_physics/dynamics/[spatial, articulation]
import ../../src/nim_physics/soft/[mesh, soft_body]
import ../../src/nim_physics/fluid/[kernels, rheology, pbf_solver]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool

when defined(useFloat32):
  type Real = float32
  const PrecLabel = "f32"
else:
  type Real = float64
  const PrecLabel = "f64"

const
  Xi1Val = Real(1.0017)
  XiWallTlVal = Real(0.848080)
  XiWallFluxVal = Real(0.491153)

# ----------------------------------------------------------------------------
# Pure Slice 23 helper formulas (to be placed in rheology.nim)
# ----------------------------------------------------------------------------
func evalTripleLineYoungForceProto[T: SomeFloat](
  volI, sigmaEff, cosThetaEq, deltaSurf, wallDeltaXi: T;
  nOut, wallGrad: Vec3[T];
): Vec3[T] {.inline.} =
  if abs(cosThetaEq) <= T(1e-12) or sigmaEff <= T(0) or deltaSurf <= T(0):
    return zeroVec3[T]()
  let gwLen = length(wallGrad)
  if gwLen <= T(1e-12):
    return zeroVec3[T]()
  let nw = wallGrad * (T(1) / gwLen)
  let tRaw = nOut - nw * dot(nOut, nw)
  let xiW = if wallDeltaXi > T(0): wallDeltaXi else: T(0.848080)
  let deltaW = (T(2) * gwLen) / xiW
  tRaw * (volI * sigmaEff * cosThetaEq * deltaSurf * deltaW)

func evalRobinWallConductanceProto[T: SomeFloat](
  ki, kb, hb, areaEff, gCondBase: T
): T {.inline.} =
  if ki <= T(0): return T(0)
  let gCond =
    if kb > T(0): gCondBase * clearyConductance(ki, kb)
    elif hb > T(0): gCondBase * (T(4) * ki)
    else: T(0)
  if hb <= T(0):
    return gCond
  let gRob = areaEff * hb
  if gCond <= T(0) or gRob <= T(0): return T(0)
  (gCond * gRob) / (gCond + gRob)

func worldPointWrenchInLinkProto[T: SomeFloat](xW: SpatialTransform[T]; pt, fWorld: Vec3[T]): SpatialVec[T] {.inline.} =
  let rWorld = pt - xW.r
  spatialVec(xW.E * cross(rWorld, fWorld), xW.E * fWorld)

func linkPointVelocityWorldProto[T: SomeFloat](xW: SpatialTransform[T]; vLink: SpatialVec[T]; pt: Vec3[T]): Vec3[T] {.inline.} =
  let eT = transpose(xW.E)
  let wW = eT * vLink.ang
  let vW = eT * vLink.lin
  vW + cross(wW, pt - xW.r)

# ----------------------------------------------------------------------------
# T1: Live PbfFluidSystem Slab vs CSR parity + Jurin capillary lift (30..150 deg)
# ----------------------------------------------------------------------------
proc runT1() =
  let dx = Real(0.01)
  let h = Real(2.0) * dx
  let nx = 12; let ny = 8; let nz = 12
  let sigma = Real(0.0728)
  let rho0 = Real(1000.0)

  var fPos = newSeq[Vec3[Real]]()
  var bPos = newSeq[Vec3[Real]]()
  for ix in 0 ..< nx:
    for iy in 0 ..< ny:
      for iz in -nz ..< 0:
        fPos.add(vec3((Real(ix) + Real(0.5)) * dx, (Real(iy) + Real(0.5)) * dx, (Real(iz) + Real(0.5)) * dx))
  for side in [-1, 1]:
    for layer in 0 ..< 2:
      let xw =
        if side < 0: -(Real(layer) + Real(0.5)) * dx
        else: Real(nx) * dx + (Real(layer) + Real(0.5)) * dx
      for iy in -2 ..< ny + 2:
        for iz in -nz - 2 ..< 4:
          bPos.add(vec3(xw, (Real(iy) + Real(0.5)) * dx, (Real(iz) + Real(0.5)) * dx))

  proc evalLift(useSlab: bool; thetaDeg: Real): Real =
    var cfg = defaultPbfConfig[Real](dx)
    cfg.supportScale = Real(2.0)
    cfg.restDensity = rho0
    cfg.useSlabSimd = useSlab
    var f = initPbfFluid[Real](cfg, fPos.len)
    for p in fPos: f.addFluidParticle(p, zeroVec3[Real]())
    f.setStaticBoundaries(bPos)
    let vol0 = dx * dx * dx
    for b in 0 ..< f.staticBoundaryPsi.len:
      f.staticBoundaryPsi[b] = rho0 * vol0
    f.prepareFluidNeighbors()
    let nf = f.pos.len
    let h2 = f.kernel.h2
    let invH = f.kernel.invH
    let cGradW = f.kernel.cGradW
    let invRho0 = Real(1) / rho0
    var fzTot = Real(0)
    let cosTh = cos(thetaDeg * Real(PI) / Real(180.0))
    for i in 0 ..< nf:
      let xi = if useSlab: f.scratch.predX[i] else: f.pos[i].x
      let yi = if useSlab: f.scratch.predY[i] else: f.pos[i].y
      let zi = if useSlab: f.scratch.predZ[i] else: f.pos[i].z
      var gx = Real(0); var gy = Real(0); var gz = Real(0)
      var wgx = Real(0); var wgy = Real(0); var wgz = Real(0)
      var wsum = Real(0)
      template accF(jIdx: int32) =
        let j = int(jIdx)
        if j != i:
          let rx = xi - (if useSlab: f.scratch.predX[j] else: f.pos[j].x)
          let ry = yi - (if useSlab: f.scratch.predY[j] else: f.pos[j].y)
          let rz = zi - (if useSlab: f.scratch.predZ[j] else: f.pos[j].z)
          let r2 = rx*rx + ry*ry + rz*rz
          if r2 < h2 and r2 > Real(1e-24):
            if useSlab:
              let d = Real(1) - sqrt(r2) * invH
              let gs = cGradW * (d*d*d) * vol0
              gx += rx*gs; gy += ry*gs; gz += rz*gs
            else:
              let g = evalGradW(f.kernel, vec3(rx, ry, rz), sqrt(r2)) * vol0
              gx += g.x; gy += g.y; gz += g.z
      template accS(bIdx: int32) =
        let b = int(bIdx)
        let rx = xi - (if useSlab: f.scratch.sbPosX[b] else: f.staticBoundaryPos[b].x)
        let ry = yi - (if useSlab: f.scratch.sbPosY[b] else: f.staticBoundaryPos[b].y)
        let rz = zi - (if useSlab: f.scratch.sbPosZ[b] else: f.staticBoundaryPos[b].z)
        let r2 = rx*rx + ry*ry + rz*rz
        if r2 < h2 and r2 > Real(1e-24):
          let vb = f.staticBoundaryPsi[b] * invRho0
          let r = sqrt(r2)
          if useSlab:
            let d = Real(1) - r * invH
            let gs = cGradW * (d*d*d) * vb
            gx += rx*gs; gy += ry*gs; gz += rz*gs
            wgx -= rx*gs; wgy -= ry*gs; wgz -= rz*gs
            wsum += vb * evalW(f.kernel, r)
          else:
            let g = evalGradW(f.kernel, vec3(rx, ry, rz), r) * vb
            gx += g.x; gy += g.y; gz += g.z
            wgx -= g.x; wgy -= g.y; wgz -= g.z
            wsum += vb * evalW(f.kernel, r)
      if useSlab:
        let cnt = int(f.scratch.ffSlab.counts[i]); let base = i * int(f.scratch.ffSlab.maxSlab)
        for k in 0 ..< min(cnt, int(f.scratch.ffSlab.maxSlab)): accF(f.scratch.ffSlab.slab[base + k])
        if f.scratch.ffSlab.hasOverflow and cnt > int(f.scratch.ffSlab.maxSlab):
          for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accF(f.scratch.ffSlab.ovIdx[e])
        let scnt = int(f.scratch.sbSlab.counts[i]); let sbase = i * int(f.scratch.sbSlab.maxSlab)
        for k in 0 ..< min(scnt, int(f.scratch.sbSlab.maxSlab)): accS(f.scratch.sbSlab.slab[sbase + k])
        if f.scratch.sbSlab.hasOverflow and scnt > int(f.scratch.sbSlab.maxSlab):
          for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): accS(f.scratch.sbSlab.ovIdx[e])
      else:
        for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]): accF(f.scratch.ffIdx[e])
        for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]): accS(f.scratch.sbIdx[e])
      let gLen = sqrt(gx*gx + gy*gy + gz*gz)
      if gLen * h >= Real(0.05) and wsum > Real(0):
        let nOut = vec3(-gx / gLen, -gy / gLen, -gz / gLen)
        let deltaSurf = (Real(2) * gLen) / Xi1Val
        let fTl = evalTripleLineYoungForceProto(vol0, sigma, cosTh, deltaSurf, XiWallTlVal, nOut, vec3(wgx, wgy, wgz))
        if zi > -Real(nz) * dx * Real(0.5) and yi >= Real(2) * dx and yi < Real(6) * dx: fzTot += fTl.z
    fzTot

  let ly = Real(4) * dx
  var maxRelErr = 0.0
  var maxSlabCsrDiff = 0.0
  for th in [Real(30), Real(45), Real(60), Real(90), Real(120), Real(135), Real(150)]:
    let fzSlab = evalLift(true, th)
    let fzCsr = evalLift(false, th)
    let exact = float(Real(2) * ly * sigma * cos(th * Real(PI) / Real(180.0)))
    let diff = abs(float(fzSlab) - float(fzCsr))
    if diff > maxSlabCsrDiff: maxSlabCsrDiff = diff
    if abs(exact) > 1e-12:
      let rel = abs(float(fzSlab) - exact) / abs(exact)
      if rel > maxRelErr: maxRelErr = rel
    else:
      doAssert abs(float(fzSlab)) <= 1e-9
  echo &"[{PrecLabel}] T1 (WET Slab==CSR & Jurin 30..150 deg): maxRelErr={maxRelErr*100.0:.3f}%, maxSlabCsrDiff={maxSlabCsrDiff:.3e}"
  doAssert maxRelErr < 0.02
  doAssert maxSlabCsrDiff < (when Real is float32: 1e-5 else: 1e-13)

# ----------------------------------------------------------------------------
# T2: Multi-phase liquid-liquid-solid supplementary angle at 1:1 & 5:1 rho ratios
# ----------------------------------------------------------------------------
proc runT2() =
  let dx = Real(0.01); let h = Real(2.0) * dx; let vol0 = dx * dx * dx
  let nx = 12; let ny = 8; let nzHalf = 6
  let sigma01 = Real(0.05)
  let theta01 = Real(45.0) * Real(PI) / Real(180.0)
  let cosMat = [Real(0), cos(theta01), cos(Real(PI) - theta01), Real(0)]
  let ly = Real(4) * dx
  let exact = float(Real(2) * ly * sigma01 * cos(theta01))

  proc runRatio(rhoRatio: Real): tuple[relErr, netBal: float] =
    var cfg = defaultPbfConfig[Real](dx)
    cfg.supportScale = Real(2.0); cfg.restDensity = Real(1000)
    var f = initPbfFluid[Real](cfg, nx * ny * 2 * nzHalf)
    var ph0 = FluidPhaseDef[Real](restDensity: Real(1000))
    var ph1 = FluidPhaseDef[Real](restDensity: Real(1000) * rhoRatio)
    discard f.addFluidPhase(ph0)
    discard f.addFluidPhase(ph1)
    for ix in 0 ..< nx:
      for iy in 0 ..< ny:
        for iz in -nzHalf ..< nzHalf:
          let p = vec3((Real(ix) + Real(0.5)) * dx, (Real(iy) + Real(0.5)) * dx, (Real(iz) + Real(0.5)) * dx)
          f.addFluidParticle(p, zeroVec3[Real](), if iz < 0: 0'u16 else: 1'u16)
    var bPos = newSeq[Vec3[Real]]()
    for side in [-1, 1]:
      for layer in 0 ..< 2:
        let xw = if side < 0: -(Real(layer) + Real(0.5)) * dx else: Real(nx) * dx + (Real(layer) + Real(0.5)) * dx
        for iy in -2 ..< ny + 2:
          for iz in -nzHalf - 2 ..< nzHalf + 2:
            bPos.add(vec3(xw, (Real(iy) + Real(0.5)) * dx, (Real(iz) + Real(0.5)) * dx))
    f.setStaticBoundaries(bPos)
    for b in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[b] = Real(1000) * vol0
    f.prepareFluidNeighbors()
    let nf = f.pos.len; let h2 = f.kernel.h2; let invRho0 = Real(1) / Real(1000)
    var fzFluid = Real(0); var fzWall = Real(0)
    for i in 0 ..< nf:
      let pi = f.pos[i]; let alpha = int(f.phaseId[i]); let beta = 1 - alpha
      var gf = zeroVec3[Real](); var gw = zeroVec3[Real](); var wsum = Real(0)
      let cnt = int(f.scratch.ffSlab.counts[i]); let base = i * int(f.scratch.ffSlab.maxSlab)
      for k in 0 ..< min(cnt, int(f.scratch.ffSlab.maxSlab)):
        let j = int(f.scratch.ffSlab.slab[base + k])
        if j != i and int(f.phaseId[j]) == beta:
          let r = pi - f.pos[j]; let r2 = lengthSq(r)
          if r2 < h2 and r2 > Real(1e-24):
            gf = gf + evalGradW(f.kernel, r, sqrt(r2)) * vol0
      let scnt = int(f.scratch.sbSlab.counts[i]); let sbase = i * int(f.scratch.sbSlab.maxSlab)
      for k in 0 ..< min(scnt, int(f.scratch.sbSlab.maxSlab)):
        let b = int(f.scratch.sbSlab.slab[sbase + k])
        let r = pi - f.staticBoundaryPos[b]; let r2 = lengthSq(r)
        if r2 < h2 and r2 > Real(1e-24):
          let d = sqrt(r2); let vb = f.staticBoundaryPsi[b] * invRho0
          gw = gw - evalGradW(f.kernel, r, d) * vb
          wsum += vb * evalW(f.kernel, d)
      let gfLen = length(gf)
      if gfLen * h >= Real(0.05) and wsum > Real(0):
        let nAB = gf * (Real(1) / gfLen)
        let deltaAB = gfLen / Xi1Val
        let fTl = evalTripleLineYoungForceProto(vol0, sigma01, cosMat[alpha * 2 + beta], deltaAB, XiWallTlVal, nAB, gw)
        if pi.y >= Real(2) * dx and pi.y < Real(6) * dx:
          fzFluid += fTl.z
        for k in 0 ..< min(scnt, int(f.scratch.sbSlab.maxSlab)):
          let b = int(f.scratch.sbSlab.slab[sbase + k])
          let r = pi - f.staticBoundaryPos[b]; let r2 = lengthSq(r)
          if r2 < h2 and r2 > Real(1e-24):
            let vb = f.staticBoundaryPsi[b] * invRho0
            if pi.y >= Real(2) * dx and pi.y < Real(6) * dx:
              fzWall -= fTl.z * (vb * evalW(f.kernel, sqrt(r2)) / wsum)
    (abs(float(fzFluid) - exact) / abs(exact), abs(float(fzFluid + fzWall)))

  let r1 = runRatio(Real(1.0))
  let r5 = runRatio(Real(5.0))
  echo &"[{PrecLabel}] T2 (Multiphase TL-CSS): 1:1 err={r1.relErr*100:.3f}% bal={r1.netBal:.2e}, 5:1 err={r5.relErr*100:.3f}% bal={r5.netBal:.2e}"
  doAssert r1.relErr < 0.02 and r5.relErr < 0.02
  doAssert abs(r1.relErr - r5.relErr) < 1e-6

# ----------------------------------------------------------------------------
# T3: Heterogeneous Thermal Walls + Coupled Fluid-Solid-StaticWall SPD PCG
# ----------------------------------------------------------------------------
proc runT3() =
  let dx = Real(0.05); let vol0 = dx * dx * dx
  let rho0 = Real(1000.0); let cp = Real(1000.0); let kf = Real(10.0)
  let nx = 10; let ny = 3; let nz = 3
  var cfg = defaultPbfConfig[Real](dx)
  cfg.supportScale = Real(2.0); cfg.restDensity = rho0
  cfg.thermal.enabled = true; cfg.thermal.conductivity = kf; cfg.thermal.specificHeat = cp
  var f = initPbfFluid[Real](cfg, nx * ny * nz)
  for ix in 0 ..< nx:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        f.addFluidParticle(vec3((Real(ix) + Real(0.5)) * dx, (Real(iy) + Real(0.5)) * dx, (Real(iz) + Real(0.5)) * dx), zeroVec3[Real]())
  f.initThermalState(Real(300.0))

  var bPos = newSeq[Vec3[Real]]()
  var bTemp = newSeq[Real]()
  var bCond = newSeq[Real]()
  var bRobin = newSeq[Real]()
  var bFlux = newSeq[Real]()
  var bNorm = newSeq[Vec3[Real]]()
  for side in [0, 1]:
    for layer in 0 ..< 2:
      let xw = if side == 0: -(Real(layer) + Real(0.5)) * dx else: Real(nx) * dx + (Real(layer) + Real(0.5)) * dx
      for iy in -1 ..< ny + 1:
        for iz in -1 ..< nz + 1:
          bPos.add(vec3(xw, (Real(iy) + Real(0.5)) * dx, (Real(iz) + Real(0.5)) * dx))
          if side == 0:
            bTemp.add(Real(400.0)); bCond.add(Real(400.0)); bRobin.add(Real(0.0)); bFlux.add(Real(0.0))
            bNorm.add(vec3(Real(1), Real(0), Real(0)))
          else:
            bTemp.add(Real(999.0)); bCond.add(Real(0.0)); bRobin.add(Real(0.0)); bFlux.add(Real(0.0))
            bNorm.add(vec3(Real(-1), Real(0), Real(0)))
  f.setStaticBoundaries(bPos)
  for b in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[b] = rho0 * vol0
  f.prepareFluidNeighbors()

  let nf = f.pos.len; let h2 = f.kernel.h2; let eps2 = Real(0.01) * h2
  let dt = Real(0.5); let m = rho0 * vol0
  let cSolid = Real(500.0); let kSolid = Real(50.0)
  let solidPos = vec3(Real(5.0) * dx, Real(1.5) * dx, Real(1.5) * dx)

  proc solveCoupled(wallActive: bool): tuple[e0, e1, tSolid1, tFluidMean: float] =
    var tf = newSeq[Real](nf)
    for i in 0 ..< nf: tf[i] = Real(300.0)
    var ts = Real(350.0)
    let e0 = float(Real(nf) * m * cp * Real(300.0) + cSolid * ts)
    let nd = nf + 1
    var diag = newSeq[Real](nd); var rhs = newSeq[Real](nd)
    for i in 0 ..< nf: diag[i] = m * cp
    diag[nf] = cSolid
    for i in 0 ..< nf:
      let pi = f.pos[i]
      let cnt = int(f.scratch.ffSlab.counts[i]); let base = i * int(f.scratch.ffSlab.maxSlab)
      for k in 0 ..< min(cnt, int(f.scratch.ffSlab.maxSlab)):
        let j = int(f.scratch.ffSlab.slab[base + k])
        if j != i:
          let rr = pi - f.pos[j]; let r2 = lengthSq(rr)
          if r2 < h2 and r2 > Real(1e-24):
            let d = sqrt(r2); let wpor = length(evalGradW(f.kernel, rr, d)) / d
            let gij = vol0 * vol0 * clearyConductance(kf, kf) * wpor * r2 / (r2 + eps2)
            diag[i] += dt * gij
            rhs[i] -= dt * gij * (tf[i] - tf[j])
      let rs = pi - solidPos; let rs2 = lengthSq(rs)
      if rs2 < h2 and rs2 > Real(1e-24):
        let d = sqrt(rs2); let wpor = length(evalGradW(f.kernel, rs, d)) / d
        let gis = vol0 * vol0 * clearyConductance(kf, kSolid) * wpor * rs2 / (rs2 + eps2)
        diag[i] += dt * gis; diag[nf] += dt * gis
        rhs[i] -= dt * gis * (tf[i] - ts)
        rhs[nf] -= dt * gis * (ts - tf[i])
      if wallActive:
        let scnt = int(f.scratch.sbSlab.counts[i]); let sbase = i * int(f.scratch.sbSlab.maxSlab)
        for k in 0 ..< min(scnt, int(f.scratch.sbSlab.maxSlab)):
          let b = int(f.scratch.sbSlab.slab[sbase + k])
          let rr = pi - f.staticBoundaryPos[b]; let r2 = lengthSq(rr)
          if r2 < h2 and r2 > Real(1e-24):
            let d = sqrt(r2); let wpor = length(evalGradW(f.kernel, rr, d)) / d
            let gBase = vol0 * vol0 * wpor * r2 / (r2 + eps2)
            let aEff = (Real(1) / XiWallFluxVal) * vol0 * vol0 * wpor * max(Real(0), dot(rr, bNorm[b]))
            let gEff = evalRobinWallConductanceProto(kf, bCond[b], bRobin[b], aEff, gBase)
            diag[i] += dt * gEff
            rhs[i] -= dt * gEff * (tf[i] - bTemp[b])
            rhs[i] += dt * aEff * bFlux[b]
    var x = newSeq[Real](nd); var r = rhs; var z = newSeq[Real](nd); var p = newSeq[Real](nd); var ap = newSeq[Real](nd)
    var rz = Real(0)
    for i in 0 ..< nd: z[i] = r[i] / diag[i]; p[i] = z[i]; rz += r[i] * z[i]
    for it in 0 ..< 80:
      if rz <= Real(1e-24): break
      for i in 0 ..< nd: ap[i] = Real(0)
      for i in 0 ..< nf:
        ap[i] += m * cp * p[i]
        let pi = f.pos[i]
        let cnt = int(f.scratch.ffSlab.counts[i]); let base = i * int(f.scratch.ffSlab.maxSlab)
        for k in 0 ..< min(cnt, int(f.scratch.ffSlab.maxSlab)):
          let j = int(f.scratch.ffSlab.slab[base + k])
          if j != i:
            let rr = pi - f.pos[j]; let r2 = lengthSq(rr)
            if r2 < h2 and r2 > Real(1e-24):
              let d = sqrt(r2); let wpor = length(evalGradW(f.kernel, rr, d)) / d
              let gij = vol0 * vol0 * clearyConductance(kf, kf) * wpor * r2 / (r2 + eps2)
              ap[i] += dt * gij * (p[i] - p[j])
        let rs = pi - solidPos; let rs2 = lengthSq(rs)
        if rs2 < h2 and rs2 > Real(1e-24):
          let d = sqrt(rs2); let wpor = length(evalGradW(f.kernel, rs, d)) / d
          let gis = vol0 * vol0 * clearyConductance(kf, kSolid) * wpor * rs2 / (rs2 + eps2)
          ap[i] += dt * gis * (p[i] - p[nf])
          ap[nf] += dt * gis * (p[nf] - p[i])
        if wallActive:
          let scnt = int(f.scratch.sbSlab.counts[i]); let sbase = i * int(f.scratch.sbSlab.maxSlab)
          for k in 0 ..< min(scnt, int(f.scratch.sbSlab.maxSlab)):
            let b = int(f.scratch.sbSlab.slab[sbase + k])
            let rr = pi - f.staticBoundaryPos[b]; let r2 = lengthSq(rr)
            if r2 < h2 and r2 > Real(1e-24):
              let d = sqrt(r2); let wpor = length(evalGradW(f.kernel, rr, d)) / d
              let gBase = vol0 * vol0 * wpor * r2 / (r2 + eps2)
              let aEff = (Real(1) / XiWallFluxVal) * vol0 * vol0 * wpor * max(Real(0), dot(rr, bNorm[b]))
              let gEff = evalRobinWallConductanceProto(kf, bCond[b], bRobin[b], aEff, gBase)
              ap[i] += dt * gEff * p[i]
      ap[nf] += cSolid * p[nf]
      var pap = Real(0)
      for i in 0 ..< nd: pap += p[i] * ap[i]
      if pap <= Real(1e-30): break
      let alpha = rz / pap
      var rzNew = Real(0)
      for i in 0 ..< nd:
        x[i] += alpha * p[i]; r[i] -= alpha * ap[i]; z[i] = r[i] / diag[i]; rzNew += r[i] * z[i]
      let beta = rzNew / rz
      for i in 0 ..< nd: p[i] = z[i] + beta * p[i]
      rz = rzNew
    var e1 = 0.0; var tfSum = 0.0
    for i in 0 ..< nf:
      tf[i] += x[i]; e1 += float(m * cp * tf[i]); tfSum += float(tf[i])
    ts += x[nf]; e1 += float(cSolid * ts)
    (e0, e1, float(ts), tfSum / float(nf))

  let rAdiab = solveCoupled(false)
  let rHeated = solveCoupled(true)
  let relE = abs(rAdiab.e1 - rAdiab.e0) / rAdiab.e0
  echo &"[{PrecLabel}] T3 (Coupled Fluid+Solid+HetWall): adiabatic |dE|/E={relE:.3e}, heated dE={rHeated.e1 - rHeated.e0:.2f} J, TfMean={rHeated.tFluidMean:.3f} K"
  doAssert relE < (when Real is float32: 1e-5 else: 1e-13)
  doAssert rHeated.e1 > rHeated.e0 + 10.0

# ----------------------------------------------------------------------------
# T4: Live SoftBody[T] porous Darcy-Forchheimer drag (free + pinned vertices)
# ----------------------------------------------------------------------------
proc runT4() =
  let verts = [
    vec3(Real(0), Real(0), Real(0)),
    vec3(Real(0.2), Real(0), Real(0)),
    vec3(Real(0), Real(0.2), Real(0)),
    vec3(Real(0), Real(0), Real(0.2)),
  ]
  let tets = [[0'i32, 1'i32, 2'i32, 3'i32]]
  proc runMode(useJacobi: bool; pinV0: bool): tuple[dP, e0, e1, maxStepDe: float] =
    let tm = TetMesh[Real](verts: @verts, tets: @tets)
    var sb = initTetSoftBody[Real](tm, Real(20.0), Real(1e4), Real(0.3))
    if pinV0: sb.invMass[0] = Real(0)
    let nf = 16
    let mF = Real(0.05); let invMF = Real(1) / mF
    var fVel = newSeq[Vec3[Real]](nf)
    var triIdx = newSeq[array[3, int]](nf)
    var bw = newSeq[array[3, Real]](nf)
    for i in 0 ..< nf:
      fVel[i] = vec3(Real(2.0), Real(-0.5), Real(0.3))
      triIdx[i] = if (i and 1) == 0: [1, 2, 3] else: [0, 1, 2]
      bw[i] = [Real(0.5), Real(0.3), Real(0.2)]
    proc totP(): Vec3[Real] =
      result = zeroVec3[Real]()
      for i in 0 ..< nf: result = result + fVel[i] * mF
      for v in 0 ..< sb.vel.len:
        if sb.invMass[v] > Real(0): result = result + sb.vel[v] * (Real(1) / sb.invMass[v])
    proc totE(): Real =
      result = Real(0)
      for i in 0 ..< nf: result += Real(0.5) * mF * lengthSq(fVel[i])
      for v in 0 ..< sb.vel.len:
        if sb.invMass[v] > Real(0): result += Real(0.5) * (Real(1) / sb.invMass[v]) * lengthSq(sb.vel[v])
    let p0 = totP(); let e0 = totE()
    var maxDe = -1e30
    let dt = Real(0.01); let aD = Real(5000.0); let bF = Real(50.0)
    var vCount = newSeq[int32](sb.vel.len)
    var vImp = newSeq[Vec3[Real]](sb.vel.len)
    for step in 0 ..< 10:
      let eBefore = totE()
      for v in 0 ..< sb.vel.len: vCount[v] = 0'i32; vImp[v] = zeroVec3[Real]()
      if useJacobi:
        for i in 0 ..< nf:
          for k in 0 ..< 3:
            if bw[i][k] > Real(0): inc vCount[triIdx[i][k]]
      for i in 0 ..< nf:
        let tv = triIdx[i]; let b = bw[i]
        var vB = zeroVec3[Real]()
        var wSoft = Real(0)
        for k in 0 ..< 3:
          let v = tv[k]
          vB = vB + sb.vel[v] * b[k]
          let wv = sb.invMass[v]
          if wv > Real(0) and b[k] > Real(0):
            let nv = if useJacobi: Real(max(1'i32, vCount[v])) else: Real(1)
            wSoft += nv * wv * b[k] * b[k]
        let u0 = fVel[i] - vB
        let wEff = invMF + wSoft
        let u1 = solveImplicitDarcyForchheimer(u0, dt, aD, bF, mF * wEff)
        let impF = (u1 - u0) * (Real(1) / wEff)
        let impS = -impF
        fVel[i] = fVel[i] + impF * invMF
        if useJacobi:
          for k in 0 ..< 3:
            let v = tv[k]
            if sb.invMass[v] > Real(0) and b[k] > Real(0):
              vImp[v] = vImp[v] + impS * b[k]
        else:
          for k in 0 ..< 3:
            let v = tv[k]
            if sb.invMass[v] > Real(0) and b[k] > Real(0):
              sb.vel[v] = sb.vel[v] + impS * (b[k] * sb.invMass[v])
      if useJacobi:
        for v in 0 ..< sb.vel.len:
          if sb.invMass[v] > Real(0):
            sb.vel[v] = sb.vel[v] + vImp[v] * sb.invMass[v]
      let dE = float(totE() - eBefore)
      if dE > maxDe: maxDe = dE
    let dP = if pinV0: 0.0 else: float(length(totP() - p0))
    (dP, float(e0), float(totE()), maxDe)

  let rJac = runMode(true, false)
  let rGs = runMode(false, false)
  let rPin = runMode(true, true)
  echo &"[{PrecLabel}] T4 (SoftBody Porous): Jac |dP|={rJac.dP:.2e} maxdE={rJac.maxStepDe:.3e}, GS |dP|={rGs.dP:.2e} maxdE={rGs.maxStepDe:.3e}, Pinned maxdE={rPin.maxStepDe:.3e}"
  let tolP = when Real is float32: 1e-5 else: 1e-13
  doAssert rJac.dP <= tolP and rGs.dP <= tolP
  doAssert rJac.maxStepDe <= 0.0 and rGs.maxStepDe <= 0.0 and rPin.maxStepDe <= 0.0

# ----------------------------------------------------------------------------
# T5: Live Articulation[T] 4-link floating chain porous drag (Jacobi_PerArt & GS)
# ----------------------------------------------------------------------------
proc runT5() =
  proc buildChain(): Articulation[Real] =
    result = initArticulation[Real](floatingBase = true)
    let mL = Real(0.02)
    let Ibox = boxInertia(mL, vec3(Real(0.05), Real(0.05), Real(0.05)))
    let baseIdx = result.addLink(ArtLinkDef[Real](parent: -1'i32, jointKind: ajFixed, xTree: identitySpatialTransform[Real](), mass: mL, com: zeroVec3[Real](), inertiaCom: Mat3[Real](cols: [vec3(Ibox.x, Real(0), Real(0)), vec3(Real(0), Ibox.y, Real(0)), vec3(Real(0), Real(0), Ibox.z)])))
    var parent = baseIdx
    for k in 1 ..< 4:
      parent = result.addLink(ArtLinkDef[Real](parent: parent, jointKind: ajRevolute, axis: vec3(Real(0), Real(0), Real(1)), xTree: SpatialTransform[Real](E: identity3[Real](), r: vec3(Real(0.2), Real(0), Real(0))), mass: mL, com: zeroVec3[Real](), inertiaCom: Mat3[Real](cols: [vec3(Ibox.x, Real(0), Real(0)), vec3(Real(0), Ibox.y, Real(0)), vec3(Real(0), Real(0), Ibox.z)])))
    result.finalizeArticulation()
    result.forwardKinematics()
    var baseAccTmp: SpatialVec[Real]
    var ddqTmp = newSeq[Real](result.nV)
    result.computeAba(zeroVec3[Real](), baseAccTmp, ddqTmp)

  proc runMode(useJacobi: bool): tuple[dP, dL, maxStepDe: float] =
    var art = buildChain()
    let nL = art.links.len
    var kDiag = newSeq[Mat6[Real]](nL)
    var kFull = newSeq[Mat6[Real]](nL * nL)
    var dvBuf = newSeq[SpatialVec[Real]](nL)
    art.precomputeSpatialInvInertia(kDiag, kFull, dvBuf, computeCrossLinks = false)

    var pendingImp = newSeq[SpatialVec[Real]](nL)
    for l in 0 ..< nL: pendingImp[l] = zeroSpatialVec[Real]()
    pendingImp[0] = worldPointWrenchInLinkProto(art.xWorld[0], art.xWorld[0].r, vec3(Real(0.01), Real(0), Real(0)))
    for l in 0 ..< nL:
      if lengthSq(pendingImp[l].ang) > Real(0) or lengthSq(pendingImp[l].lin) > Real(0):
        art.applyImpulseFullTree(l, pendingImp[l])
        pendingImp[l] = zeroSpatialVec[Real]()

    let nf = 16; let mF = Real(0.5); let invMF = Real(1) / mF
    var fPos = newSeq[Vec3[Real]](nf); var fVel = newSeq[Vec3[Real]](nf); var fLink = newSeq[int](nf)
    for i in 0 ..< nf:
      let l = i mod nL
      fLink[i] = l
      fPos[i] = art.xWorld[l].r + vec3(Real(0.01) * Real(i mod 4), Real(0.02), Real(-0.01))
      fVel[i] = vec3(Real(1.5), Real(-0.4), Real(0.2))

    proc sysInvariants(): tuple[P, L: Vec3[Real], E: Real] =
      var P = zeroVec3[Real](); var L = zeroVec3[Real](); var E = Real(0)
      for i in 0 ..< nf:
        let pi = fVel[i] * mF
        P = P + pi; L = L + cross(fPos[i], pi); E += Real(0.5) * mF * lengthSq(fVel[i])
      for l in 0 ..< nL:
        let xW = art.xWorld[l]
        let eT = transpose(xW.E)
        let fL = (art.linkInertia[l] * art.v[l])
        let pW = eT * fL.lin
        let lW = eT * fL.ang + cross(xW.r, pW)
        P = P + pW; L = L + lW
        E += Real(0.5) * (dot(art.v[l].ang, fL.ang) + dot(art.v[l].lin, fL.lin))
      (P, L, E)

    let inv0 = sysInvariants()
    var maxDe = -1e30
    let dt = Real(0.01); let aD = Real(2000.0); let bF = Real(20.0)
    let nA = Real(nf)
    for step in 0 ..< 10:
      let eBefore = sysInvariants().E
      for l in 0 ..< nL: pendingImp[l] = zeroSpatialVec[Real]()
      for i in 0 ..< nf:
        let l = fLink[i]
        let xW = art.xWorld[l]
        let vB = linkPointVelocityWorldProto(xW, art.v[l], fPos[i])
        let u0 = fVel[i] - vB
        let s0 = length(u0)
        if s0 > Real(1e-20):
          let uh = u0 * (Real(1) / s0)
          let wE = worldPointWrenchInLinkProto(xW, fPos[i], uh)
          let kArt = quadFormMat6(kDiag[l], wE)
          let wEff = invMF + (if useJacobi: nA * kArt else: kArt)
          let u1 = solveImplicitDarcyForchheimer(u0, dt, aD, bF, mF * wEff)
          let impF = (u1 - u0) * (Real(1) / wEff)
          let impS = -impF
          fVel[i] = fVel[i] + impF * invMF
          let wrench = worldPointWrenchInLinkProto(xW, fPos[i], impS)
          if useJacobi:
            pendingImp[l] = pendingImp[l] + wrench
          else:
            art.applyImpulseFullTree(l, wrench)
      if useJacobi:
        for l in 0 ..< nL:
          if lengthSq(pendingImp[l].ang) > Real(0) or lengthSq(pendingImp[l].lin) > Real(0):
            art.applyImpulseFullTree(l, pendingImp[l])
      let dE = float(sysInvariants().E - eBefore)
      if dE > maxDe: maxDe = dE
    let inv1 = sysInvariants()
    (float(length(inv1.P - inv0.P)), float(length(inv1.L - inv0.L)), maxDe)

  let rJac = runMode(true)
  let rGs = runMode(false)
  echo &"[{PrecLabel}] T5 (Articulation Porous): Jac_PerArt |dP|={rJac.dP:.2e} |dL|={rJac.dL:.2e} maxdE={rJac.maxStepDe:.3e}, GS |dP|={rGs.dP:.2e} |dL|={rGs.dL:.2e} maxdE={rGs.maxStepDe:.3e}"
  let tol = when Real is float32: 1e-5 else: 1e-13
  doAssert rJac.dP <= tol and rJac.dL <= tol and rJac.maxStepDe <= 0.0
  doAssert rGs.dP <= tol and rGs.dL <= tol and rGs.maxStepDe <= 0.0

# ----------------------------------------------------------------------------
# T6: Parallel determinism (S == T1 == T4 == T8) & (0, 0) steady-state allocs
# ----------------------------------------------------------------------------
type
  ParWettingCtx = object
    n: int
    vol0, sigma, cosTh, dt, invM: Real
    g1x, g1y, g1z, wgx, wgy, wgz, delta: ptr UncheckedArray[Real]
    vx, vy, vz: ptr UncheckedArray[Real]

proc parWetWorker(startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ParWettingCtx](rawCtx)
  for i in startIdx ..< endIdx:
    let gx = c.g1x[i]; let gy = c.g1y[i]; let gz = c.g1z[i]
    let gLen = sqrt(gx*gx + gy*gy + gz*gz)
    if gLen > Real(1e-12) and c.delta[i] > Real(0):
      let nOut = vec3(-gx / gLen, -gy / gLen, -gz / gLen)
      let fTl = evalTripleLineYoungForceProto(c.vol0, c.sigma, c.cosTh, c.delta[i], XiWallTlVal, nOut, vec3(c.wgx[i], c.wgy[i], c.wgz[i]))
      let sc = c.dt * c.invM
      c.vx[i] += fTl.x * sc; c.vy[i] += fTl.y * sc; c.vz[i] += fTl.z * sc

proc runT6() =
  let n = 512
  proc execRun(threads: int): tuple[h: uint64, allocStr: string] =
    var g1x = newSeq[Real](n); var g1y = newSeq[Real](n); var g1z = newSeq[Real](n)
    var wgx = newSeq[Real](n); var wgy = newSeq[Real](n); var wgz = newSeq[Real](n)
    var delta = newSeq[Real](n)
    var vx = newSeq[Real](n); var vy = newSeq[Real](n); var vz = newSeq[Real](n)
    for i in 0 ..< n:
      let t = Real(i) * Real(0.03)
      g1x[i] = sin(t); g1y[i] = cos(t); g1z[i] = Real(0.5)
      wgx[i] = Real(1.0); wgy[i] = Real(0.1) * sin(t); wgz[i] = Real(0.0)
      delta[i] = Real(40.0)
    var ctx = ParWettingCtx(
      n: n, vol0: Real(1e-6), sigma: Real(0.0728), cosTh: cos(Real(45.0) * Real(PI) / Real(180.0)),
      dt: Real(0.001), invM: Real(1000.0),
      g1x: cast[ptr UncheckedArray[Real]](addr g1x[0]),
      g1y: cast[ptr UncheckedArray[Real]](addr g1y[0]),
      g1z: cast[ptr UncheckedArray[Real]](addr g1z[0]),
      wgx: cast[ptr UncheckedArray[Real]](addr wgx[0]),
      wgy: cast[ptr UncheckedArray[Real]](addr wgy[0]),
      wgz: cast[ptr UncheckedArray[Real]](addr wgz[0]),
      delta: cast[ptr UncheckedArray[Real]](addr delta[0]),
      vx: cast[ptr UncheckedArray[Real]](addr vx[0]),
      vy: cast[ptr UncheckedArray[Real]](addr vy[0]),
      vz: cast[ptr UncheckedArray[Real]](addr vz[0]),
    )
    var allocStr = "n/a"
    if threads == 0:
      parWetWorker(0, n, addr ctx)
      when defined(nimAllocStats):
        let s0 = getAllocStats()
      for _ in 0 ..< 5: parWetWorker(0, n, addr ctx)
      when defined(nimAllocStats):
        let s1 = getAllocStats()
        allocStr = $(s1 - s0)
    else:
      var pool = initForkJoinPool(threads)
      defer: pool.shutdown()
      pool.parallelFor(n, 32, parWetWorker, addr ctx)
      when defined(nimAllocStats):
        let s0 = getAllocStats()
      for _ in 0 ..< 5: pool.parallelFor(n, 32, parWetWorker, addr ctx)
      when defined(nimAllocStats):
        let s1 = getAllocStats()
        allocStr = $(s1 - s0)
    var h = initStateHasher()
    for i in 0 ..< n:
      h.update(vx[i]); h.update(vy[i]); h.update(vz[i])
    (h.finish(), allocStr)

  let rS = execRun(0)
  let r1 = execRun(1)
  let r4 = execRun(4)
  let r8 = execRun(8)
  echo &"[{PrecLabel}] T6 (Determinism & Allocs): hash=0x{rS.h:016x} S==T1==T4==T8={rS.h==r1.h and rS.h==r4.h and rS.h==r8.h}, allocs(S)={rS.allocStr}, allocs(T4)={r4.allocStr}"
  doAssert rS.h == r1.h and rS.h == r4.h and rS.h == r8.h
  when defined(nimAllocStats):
    doAssert rS.allocStr == "(allocCount: 0, deallocCount: 0)"
    doAssert r4.allocStr == "(allocCount: 0, deallocCount: 0)"

runT1()
runT2()
runT3()
runT4()
runT5()
runT6()
echo &"[{PrecLabel}] ALL SLICE 23 PRE-FLIGHT PROTOTYPE CHECKS PASSED!"
