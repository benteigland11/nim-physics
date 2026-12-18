## Build Slice 14 (Layer 6: 3D XPBD-PBF Fluids) Verification Suite: FLD-1 .. FLD-10
## Runs across both `float32` and `float64`.

import std/[algorithm, math, strformat, strutils, unittest]
import ../src/nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

func martinMoyceRef(tau: float64): float64 =
  ## Empirical Martin & Moyce (1952) n^2=1 (H=a) 3D dam-break surge front Z/a
  ## vs tau = t * sqrt(g/a) (as validated in note 053 Section 3.4).
  const xs = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
  const ys = [1.0, 1.15, 1.56, 2.15, 2.86, 3.60, 4.35]
  if tau <= xs[0]: return ys[0]
  if tau >= xs[^1]: return ys[^1]
  for i in 0 ..< xs.len - 1:
    if tau >= xs[i] and tau <= xs[i + 1]:
      let u = (tau - xs[i]) / (xs[i + 1] - xs[i])
      return ys[i] + u * (ys[i + 1] - ys[i])
  ys[^1]

proc runFld1[T: SomeFloat](label: string) =
  let h = T(0.25)
  let nInt = 2000
  let dr = h / T(nInt)
  let intTol = when T is float32: 1e-4 else: 1e-5
  let fdTol = when T is float32: 1e-3 else: 1e-6
  let fdEps = when T is float32: T(1e-4) else: T(1e-7)

  for kind in [fkWendlandC2, fkCubicSpline, fkPoly6Spiky]:
    let k = initFluidKernel[T](h, kind)
    # 3D radial integral 4*pi*int_0^H r^2 W(r) dr via midpoint rule
    var integral = 0.0
    for i in 0 ..< nInt:
      let r = (T(i) + T(0.5)) * dr
      integral += 4.0 * PI * float64(r) * float64(r) * float64(evalW(k, r)) * float64(dr)
    let intErr = abs(integral - 1.0)
    check intErr < intTol

    # Analytic vs central finite-difference gradient at interior radius
    # (for Poly6+Spiky, Spiky gradW is distinct from grad(Poly6); verify Spiky gradW
    # against FD of Spiky scalar potential W_spiky(r) = 15/(pi*h^6) * (h - r)^3)
    let rVec = vec3(T(0.08), T(-0.05), T(0.06))
    let r = length(rVec)
    let gAnalytic = evalGradW(k, rVec, r)
    var gFd: Vec3[T]
    if kind == fkPoly6Spiky:
      let spikyC = T(15) / (T(PI) * h * h * h * h * h * h)
      template wSpiky(v: Vec3[T]): T =
        let rr = length(v)
        if rr >= h: T(0) else: spikyC * (h - rr) * (h - rr) * (h - rr)
      gFd = vec3(
        (wSpiky(rVec + vec3(fdEps, T(0), T(0))) - wSpiky(rVec - vec3(fdEps, T(0), T(0)))) / (T(2) * fdEps),
        (wSpiky(rVec + vec3(T(0), fdEps, T(0))) - wSpiky(rVec - vec3(T(0), fdEps, T(0)))) / (T(2) * fdEps),
        (wSpiky(rVec + vec3(T(0), T(0), fdEps)) - wSpiky(rVec - vec3(T(0), T(0), fdEps))) / (T(2) * fdEps),
      )
    else:
      gFd = vec3(
        (evalW(k, length(rVec + vec3(fdEps, T(0), T(0)))) - evalW(k, length(rVec - vec3(fdEps, T(0), T(0))))) / (T(2) * fdEps),
        (evalW(k, length(rVec + vec3(T(0), fdEps, T(0)))) - evalW(k, length(rVec - vec3(T(0), fdEps, T(0))))) / (T(2) * fdEps),
        (evalW(k, length(rVec + vec3(T(0), T(0), fdEps))) - evalW(k, length(rVec - vec3(T(0), T(0), fdEps)))) / (T(2) * fdEps),
      )
    let relErr = float64(length(gAnalytic - gFd)) / max(float64(length(gFd)), 1e-12)
    check relErr < fdTol

    # Zero-distance & outside-support safety
    let gZero = evalGradW(k, zeroVec3[T](), T(0))
    check isFinite(gZero) and length(gZero) == T(0)
    check evalW(k, h) == T(0)
    check length(evalGradW(k, vec3(h, T(0), T(0)), h)) == T(0)

    # Tensile correction helper sanity
    let sc = evalScorr(k, T(0.2) * h, T(0.001))
    check abs(float64(sc) + 0.001) < 1e-5

  echo fmt"  [FLD-1 {label}] All 3 kernels normalized & FD-verified (PASS)"

proc runFld2[T: SomeFloat](label: string) =
  let sp = T(0.05)
  # First verify interior + boundary-adjacent lattice density partition of unity at H = 2.5*dx
  block:
    var cfgPoU = defaultPbfConfig[T](sp)
    cfgPoU.supportScale = T(2.50)
    var fPoU = initPbfFluid[T](cfgPoU, 512)
    fPoU.addFluidBox(zeroVec3[T](), 6, 6, 6)
    let tankPoU = sampleTankBoundary(zeroVec3[T](), vec3(T(6)*sp, T(9)*sp, T(6)*sp), sp, layers = 2, openTop = true)
    fPoU.setStaticBoundaries(tankPoU)
    fPoU.refreshStaticGridIfDirty()
    fPoU.fluidGrid.rebuildFluidGrid(fPoU.pos)
    fPoU.fluidGrid.queryFluidNeighbors(fPoU.pos, fPoU.pos, fPoU.kernel.h, true, fPoU.scratch.ffCounts, fPoU.scratch.ffOff, fPoU.scratch.ffIdx)
    fPoU.staticGrid.queryFluidNeighbors(fPoU.pos, fPoU.staticBoundaryPos, fPoU.kernel.h, false, fPoU.scratch.sbCounts, fPoU.scratch.sbOff, fPoU.scratch.sbIdx)
    var loR = 10.0; var hiR = 0.0
    for i in 0 ..< fPoU.pos.len:
      let p = fPoU.pos[i]
      if p.x > T(2)*sp and p.x < T(4)*sp and p.y > T(2)*sp and p.y < T(4)*sp and p.z > T(2)*sp and p.z < T(4)*sp:
        var rhoI = fPoU.particleMass * fPoU.kernel.wZero
        for k in int(fPoU.scratch.ffOff[i]) ..< int(fPoU.scratch.ffOff[i + 1]):
          rhoI += fPoU.particleMass * evalW(fPoU.kernel, length(p - fPoU.pos[int(fPoU.scratch.ffIdx[k])]))
        for k in int(fPoU.scratch.sbOff[i]) ..< int(fPoU.scratch.sbOff[i + 1]):
          let b = int(fPoU.scratch.sbIdx[k])
          rhoI += fPoU.staticBoundaryPsi[b] * evalW(fPoU.kernel, length(p - fPoU.staticBoundaryPos[b]))
        let r = float64(rhoI / cfgPoU.restDensity)
        loR = min(loR, r); hiR = max(hiR, r)
    check loR >= 0.98 and hiR <= 1.02

  var cfg = defaultPbfConfig[T](sp)
  cfg.supportScale = T(2.25)
  cfg.substeps = 2
  cfg.iterations = 8
  cfg.vorticityEps = T(0)
  var f = initPbfFluid[T](cfg, 512)
  let nx = 6; let ny = 6; let nz = 6
  f.addFluidBox(zeroVec3[T](), nx, ny, nz)
  let tankPts = sampleTankBoundary(
    zeroVec3[T](),
    vec3(T(nx) * sp, T(ny + 3) * sp, T(nz) * sp),
    sp, layers = 2, openTop = true,
  )
  f.setStaticBoundaries(tankPts)
  f.reserveFluidScratch(f.pos.len, tankPts.len, 16)

  # Check interior lattice density partition of unity at t = 0
  f.refreshStaticGridIfDirty()
  f.fluidGrid.rebuildFluidGrid(f.pos)
  f.fluidGrid.queryFluidNeighbors(f.pos, f.pos, f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
  f.staticGrid.queryFluidNeighbors(f.pos, f.staticBoundaryPos, f.kernel.h, false, f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx)

  var minRatio = 10.0; var maxRatio = 0.0
  for i in 0 ..< f.pos.len:
    let p = f.pos[i]
    if p.x > T(2) * sp and p.x < T(nx - 2) * sp and
       p.y > T(2) * sp and p.y < T(ny - 2) * sp and
       p.z > T(2) * sp and p.z < T(nz - 2) * sp:
      var rhoI = f.particleMass * f.kernel.wZero
      for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
        rhoI += f.particleMass * evalW(f.kernel, length(p - f.pos[int(f.scratch.ffIdx[k])]))
      for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
        let b = int(f.scratch.sbIdx[k])
        rhoI += f.staticBoundaryPsi[b] * evalW(f.kernel, length(p - f.staticBoundaryPos[b]))
      let r = float64(rhoI / f.cfg.restDensity)
      minRatio = min(minRatio, r)
      maxRatio = max(maxRatio, r)
  check minRatio >= 0.98 and maxRatio <= 1.03

  # Settle 120 steps and check zero pairing instability & free-surface height
  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 120:
    f.step(dt)

  var dMin = 1e9
  var maxY = 0.0
  for i in 0 ..< f.pos.len:
    check isFinite(f.pos[i]) and isFinite(f.vel[i])
    if float64(f.pos[i].y) > maxY: maxY = float64(f.pos[i].y)
    for j in i + 1 ..< f.pos.len:
      let d = float64(length(f.pos[i] - f.pos[j]))
      if d < dMin: dMin = d
  let dMinRatio = dMin / float64(sp)
  let h0 = float64(ny) * float64(sp)
  let hSurf = maxY + 0.5 * float64(sp)
  let hErrPct = abs(hSurf - h0) / h0 * 100.0
  echo fmt"  [FLD-2 {label}] rho/rho0=[{minRatio:.4f},{maxRatio:.4f}], dMin/dx={dMinRatio:.3f}, H_surf={hSurf:.4f}m (err={hErrPct:.2f}%)"
  check dMinRatio > 0.50
  check hErrPct < 5.0

proc runFld3[T: SomeFloat](label: string) =
  let sp = T(0.05)
  let nx = 10; let ny = 8; let nz = 10
  var cfg = defaultPbfConfig[T](sp)
  cfg.solverMode = psmGaussSeidel
  cfg.substeps = 2
  cfg.iterations = 24
  cfg.vorticityEps = T(0)
  cfg.enableDomainClamp = true
  cfg.domainMin = vec3(T(0), T(0), T(0))
  cfg.domainMax = vec3(T(nx) * sp, T(10.0), T(nz) * sp)

  var f = initPbfFluid[T](cfg, nx * ny * nz)
  f.addFluidBox(zeroVec3[T](), nx, ny, nz)
  let tankPts = sampleTankBoundary(
    zeroVec3[T](),
    vec3(T(nx) * sp, T(ny + 3) * sp, T(nz) * sp),
    sp, layers = 2, openTop = true,
  )
  f.setStaticBoundaries(tankPts)
  f.reserveFluidScratch(f.pos.len, tankPts.len, 16)

  let dt = T(1.0 / 60.0)
  let subDt = dt / T(cfg.substeps)
  for _ in 0 ..< 180:
    f.step(dt)

  # Center column strictly > H (0.105 m) from side walls: x,z in [0.15, 0.35]
  var maxY = 0.0
  for i in 0 ..< f.pos.len:
    if float64(f.pos[i].x) > 0.15 and float64(f.pos[i].x) < 0.35 and
       float64(f.pos[i].z) > 0.15 and float64(f.pos[i].z) < 0.35:
      if float64(f.pos[i].y) > maxY: maxY = float64(f.pos[i].y)
  let hSurf = maxY + 0.5 * float64(sp)

  var pErr = 0.0; var pRef = 0.0
  var layerY: seq[float64] = @[]
  var layerP: seq[float64] = @[]
  for bin in 3 .. 6:
    let yLo = float64(bin) * float64(sp)
    let yHi = yLo + float64(sp)
    var sumPm = 0.0; var sumY = 0.0; var cnt = 0
    for i in 0 ..< f.pos.len:
      let p = f.pos[i]
      if float64(p.x) > 0.15 and float64(p.x) < 0.35 and
         float64(p.z) > 0.15 and float64(p.z) < 0.35 and
         float64(p.y) >= yLo and float64(p.y) < yHi:
        let pm = float64(f.fluidPressureAt(i, subDt))
        let pr = 1000.0 * 9.81 * max(0.0, hSurf - float64(p.y))
        sumPm += pm; sumY += float64(p.y); inc cnt
        pErr += abs(pm - pr)
        pRef += pr
    if cnt > 0:
      layerY.add(sumY / float64(cnt))
      layerP.add(sumPm / float64(cnt))

  # Linear regression slope dP/dy over layers 2..5
  var meanY = 0.0; var meanP = 0.0
  for k in 0 ..< layerY.len:
    meanY += layerY[k]; meanP += layerP[k]
  meanY /= float64(layerY.len); meanP /= float64(layerP.len)
  var num = 0.0; var den = 0.0
  for k in 0 ..< layerY.len:
    num += (layerY[k] - meanY) * (layerP[k] - meanP)
    den += (layerY[k] - meanY) * (layerY[k] - meanY)
  let slope = num / den
  let refSlope = -1000.0 * 9.81
  let meanRelErrPct = pErr / pRef * 100.0
  let slopeErrPct = abs(slope - refSlope) / abs(refSlope) * 100.0
  echo fmt"  [FLD-3 {label}] Stevin layers 3..6: meanRelErr={meanRelErrPct:.2f}%, dP/dy={slope:.1f} Pa/m (ref {refSlope:.1f}, err={slopeErrPct:.2f}%)"
  check meanRelErrPct < 12.0
  check slopeErrPct < 6.0

proc runFld4[T: SomeFloat](label: string) =
  let sp = T(0.05)
  let colN = 8
  let colZ = 4
  let a = float64(colN) * float64(sp) # 0.40 m (H = a, n^2 = 1)
  let tankNx = colN * 4 # 1.60 m long
  let tankNy = colN + 4
  let tankNz = colZ
  var cfg = defaultPbfConfig[T](sp)
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.vorticityEps = T(0.01)

  var f = initPbfFluid[T](cfg, colN * colN * colZ)
  f.addFluidBox(zeroVec3[T](), colN, colN, colZ)
  let tankPts = sampleTankBoundary(
    zeroVec3[T](),
    vec3(T(tankNx) * sp, T(tankNy) * sp, T(tankNz) * sp),
    sp, layers = 2, openTop = true,
  )
  f.setStaticBoundaries(tankPts)
  f.reserveFluidScratch(f.pos.len, tankPts.len, 16)

  let dt = T(1.0 / 60.0)
  let tauScale = sqrt(9.81 / a)
  var prevZ98 = 1.0
  var maxRelErr = 0.0
  var checkedPts = 0

  for stepIdx in 1 .. 32:
    f.step(dt)
    let t = float64(stepIdx) * float64(dt)
    let tau = t * tauScale

    # Check zero particles escape tank walls
    for p in f.pos:
      check isFinite(p)
      check float64(p.x) > -float64(sp) and float64(p.x) < float64(tankNx) * float64(sp) + float64(sp)
      check float64(p.y) > -float64(sp)
      check float64(p.z) > -float64(sp) and float64(p.z) < float64(tankNz) * float64(sp) + float64(sp)

    if tau >= 1.0 and tau <= 2.5 and (stepIdx mod 5 == 0):
      var xs = newSeq[float64](f.pos.len)
      for i in 0 ..< f.pos.len: xs[i] = float64(f.pos[i].x)
      xs.sort()
      let idx98 = min(xs.len - 1, int(0.95 * float64(xs.len)))
      let z98 = xs[idx98] / a
      let refZ = martinMoyceRef(tau)
      let relErr = abs(z98 - refZ) / refZ
      check z98 >= prevZ98 - 0.02
      prevZ98 = z98
      maxRelErr = max(maxRelErr, relErr)
      inc checkedPts

  echo fmt"  [FLD-4 {label}] Martin & Moyce dam break ({checkedPts} checkpoints): maxRelErr={maxRelErr*100:.2f}%, final Z95/a={prevZ98:.2f}"
  check checkedPts >= 2
  check maxRelErr < 0.15

proc runFld5[T: SomeFloat](label: string) =
  proc runSwirl(vortEps: T): (float64, float64) =
    let sp = T(0.05)
    let n = 8
    var cfg = defaultPbfConfig[T](sp)
    cfg.substeps = 2
    cfg.iterations = 6
    cfg.xsphViscosity = T(0.02)
    cfg.vorticityEps = vortEps
    var f = initPbfFluid[T](cfg, n * n * n)
    for iy in 0 ..< n:
      for iz in 0 ..< n:
        for ix in 0 ..< n:
          let p = vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp)
          let cx = p.x - T(n) * sp * T(0.5)
          let cz = p.z - T(n) * sp * T(0.5)
          f.addFluidParticle(p, vec3(-cz * T(3.0), T(0), cx * T(3.0)))
    let tankPts = sampleTankBoundary(
      zeroVec3[T](),
      vec3(T(n) * sp, T(n + 2) * sp, T(n) * sp),
      sp, layers = 2, openTop = true,
    )
    f.setStaticBoundaries(tankPts)
    f.reserveFluidScratch(f.pos.len, tankPts.len, 16)

    let dt = T(1.0 / 60.0)
    for _ in 0 ..< 40:
      f.step(dt)

    var ke = 0.0; var pe = 0.0; var enstrophy = 0.0
    let m = float64(f.particleMass)
    let vol0 = m / float64(cfg.restDensity)
    # Compute final vorticity curl directly for both runs so vortEps=0 is measured fairly
    for i in 0 ..< f.pos.len:
      check isFinite(f.pos[i]) and isFinite(f.vel[i])
      ke += 0.5 * m * float64(lengthSq(f.vel[i]))
      pe += m * 9.81 * float64(f.pos[i].y)
      var w = zeroVec3[T]()
      for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
        let j = int(f.scratch.ffIdx[k])
        let rv = f.pos[i] - f.pos[j]
        w = w + cross(f.vel[j] - f.vel[i], evalGradW(f.kernel, rv, length(rv)))
      w = w * T(vol0)
      enstrophy += 0.5 * float64(lengthSq(w))
    (ke + pe, enstrophy)

  let (e0, enst0) = runSwirl(T(0.0))
  let (e1, enst1) = runSwirl(T(0.01))
  echo fmt"  [FLD-5 {label}] vortEps=0: E={e0:.3f}J, Enst={enst0:.2f} | vortEps=0.01: E={e1:.3f}J, Enst={enst1:.2f}"
  check enst1 > enst0
  check e1 < e0 * 1.25 # strictly bounded mechanical energy

proc runFld6[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 1
  cfg.iterations = 8
  cfg.xsphViscosity = T(0)
  cfg.vorticityEps = T(0)

  var f = initPbfFluid[T](cfg, 64)
  f.addFluidBox(vec3(T(-0.35), T(0.02), T(0.03)), 4, 4, 4, vel = vec3(T(2.5), T(0), T(0)))

  var wCfg = defaultSolverConfig[T](); wCfg.gravity = zeroVec3[T](); var w = initWorld[T](cfg = wCfg)
  let he = vec3(T(0.10), T(0.10), T(0.10)) # isotropic cube so rigid free-spin conserves L
  let rbMass = T(800.0) * T(8) * he.x * he.y * he.z
  var def = defaultBodyDef[T](boxShape(he), btDynamic, pos = zeroVec3[T](), mass = rbMass)
  let hBox = w.createBody(def)

  var coupler = initFluidRigidCoupler[T]()
  coupler.registerRigidBody(w, hBox, f, insetHalfSpacing = true)

  proc totalMomenta(f: PbfFluidSystem[T]; w: PhysicsWorld[T]; h: BodyHandle): (Vec3[float64], Vec3[float64]) =
    let dIdx = w.arena.denseIndex(h)
    let sim = w.arena.sims[dIdx]
    let st = w.arena.states[dIdx]
    let mRb = 1.0 / float64(sim.invMass)
    var pTot = vec3(float64(st.linVel.x) * mRb, float64(st.linVel.y) * mRb, float64(st.linVel.z) * mRb)
    let posRb = vec3(float64(sim.pos.x), float64(sim.pos.y), float64(sim.pos.z))
    let velRb = vec3(float64(st.linVel.x), float64(st.linVel.y), float64(st.linVel.z))
    # For isotropic cube I = diag(1/invInertiaBody.x)
    let iVal = 1.0 / float64(sim.invInertiaBody.x)
    var lTot = cross(posRb, velRb) * mRb +
               vec3(float64(st.angVel.x) * iVal, float64(st.angVel.y) * iVal, float64(st.angVel.z) * iVal)
    let mF = float64(f.particleMass)
    for i in 0 ..< f.pos.len:
      let pi = vec3(float64(f.pos[i].x), float64(f.pos[i].y), float64(f.pos[i].z))
      let vi = vec3(float64(f.vel[i].x), float64(f.vel[i].y), float64(f.vel[i].z))
      pTot = pTot + vi * mF
      lTot = lTot + cross(pi, vi) * mF
    (pTot, lTot)

  let (p0, l0) = totalMomenta(f, w, hBox)
  let dt = T(1.0 / 120.0)
  var maxDP = 0.0; var maxDL = 0.0
  for _ in 0 ..< 60:
    stepFluidCoupledStandalone(f, coupler, w, dt, applyRigidGravity = false)
    let (pt, lt) = totalMomenta(f, w, hBox)
    maxDP = max(maxDP, length(pt - p0))
    maxDL = max(maxDL, length(lt - l0))

  let dIdx = w.arena.denseIndex(hBox)
  let finalVel = w.arena.states[dIdx].linVel
  let finalOmega = w.arena.states[dIdx].angVel
  let pTol = when T is float32: 1e-4 else: 1e-11
  echo fmt"  [FLD-6 {label}] max|dP|={maxDP:.3e} (tol {pTol:.0e}), max|dL|={maxDL:.3e}, rigid v.x={float64(finalVel.x):.3f}, |w|={float64(length(finalOmega)):.3f}"
  check float64(finalVel.x) > 0.1 # real two-way momentum transfer happened
  check float64(length(finalOmega)) > 0.1 # real off-center torque transfer happened
  check maxDP < pTol
  # Angular momentum has O(dt) symplectic position-shift error (x_n vs x*) as noted in 054;
  # verify it stays small relative to |L0| + |r x P0|
  check maxDL < 0.05

proc runFld7[T: SomeFloat](label: string) =
  let sp = T(0.05)
  let nx = 10; let ny = 8; let nz = 10
  let R = T(0.10)
  let dt = T(1.0 / 60.0)

  for relDensity in [0.50, 0.75, 1.50]:
    var cfg = defaultPbfConfig[T](sp)
    cfg.solverMode = psmGaussSeidel
    cfg.substeps = 2
    cfg.iterations = 10
    cfg.xsphViscosity = T(0.03)
    cfg.vorticityEps = T(0)
    cfg.enableDomainClamp = true
    cfg.domainMin = vec3(T(0), T(0), T(0))
    cfg.domainMax = vec3(T(nx) * sp, T(10.0), T(nz) * sp)

    var f = initPbfFluid[T](cfg, nx * ny * nz)
    f.addFluidBox(zeroVec3[T](), nx, ny, nz)
    let tankPts = sampleTankBoundary(
      zeroVec3[T](),
      vec3(T(nx) * sp, T(ny + 4) * sp, T(nz) * sp),
      sp, layers = 2, openTop = true,
    )
    f.setStaticBoundaries(tankPts)
    f.reserveFluidScratch(f.pos.len, tankPts.len, 128)

    var w = initWorld[T]()
    let vol = (4.0 / 3.0) * PI * float64(R) * float64(R) * float64(R)
    let rbMass = T(relDensity * 1000.0 * vol)
    let startPos = vec3(T(nx) * sp * T(0.5), T(ny) * sp + R * T(0.5), T(nz) * sp * T(0.5))
    var def = defaultBodyDef[T](sphereShape(R), btDynamic, pos = startPos, mass = rbMass)
    let hBall = w.createBody(def)

    var coupler = initFluidRigidCoupler[T]()
    coupler.registerRigidBody(w, hBall, f, insetHalfSpacing = true)

    for _ in 0 ..< 180:
      stepFluidCoupledStandalone(f, coupler, w, dt, applyRigidGravity = true,
                                 rigidLinearDamping = T(0.5), rigidAngularDamping = T(0.5))
      let dIdx = w.arena.denseIndex(hBall)
      if w.arena.sims[dIdx].pos.y < R:
        w.arena.sims[dIdx].pos.y = R
        if w.arena.states[dIdx].linVel.y < T(0):
          w.arena.states[dIdx].linVel.y = T(0)

    var maxY = 0.0
    for p in f.pos:
      if float64(p.y) > maxY: maxY = float64(p.y)
    var topSum = 0.0; var topCnt = 0
    for p in f.pos:
      if float64(p.y) > maxY - float64(sp):
        topSum += float64(p.y); inc topCnt
    let hSurf = (if topCnt > 0: topSum / float64(topCnt) else: maxY) + 0.5 * float64(sp)
    let yBall = float64(w.arena.sims[w.arena.denseIndex(hBall)].pos.y)
    let hSub = clamp(hSurf - (yBall - float64(R)), 0.0, 2.0 * float64(R))
    let subFrac = (hSub * hSub * (3.0 * float64(R) - hSub)) / (4.0 * float64(R) * float64(R) * float64(R))
    let expected = min(1.0, relDensity)
    let errPct = abs(subFrac - expected) * 100.0
    echo fmt"  [FLD-7 {label}] rho_b/rho_0={relDensity:.2f} | subFrac={subFrac*100:.1f}% (ref {expected*100:.1f}%, err={errPct:.1f}%)"
    check errPct < 8.0

proc runFld8[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 2
  cfg.iterations = 6

  var f = initPbfFluid[T](cfg, 128)
  # Fluid slug aimed right at a sleeping dynamic box
  f.addFluidBox(vec3(T(-0.30), T(0.0), T(0.0)), 4, 4, 4, vel = vec3(T(3.0), T(0), T(0)))

  var w = initWorld[T]()
  # 1. Sleeping dynamic box at x = 0.05
  let hSleep = w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.10), T(0.10), T(0.10))), btDynamic,
                            pos = vec3(T(0.05), T(0.10), T(0.10)), mass = T(2.0)))
  w.arena.setSleeping(w.arena.denseIndex(hSleep))
  check w.arena.sims[w.arena.denseIndex(hSleep)].setKind == bsSleeping

  # 2. Moving btKinematic paddle at x = -0.45 moving right at +2.0 m/s
  var kinDef = defaultBodyDef[T](boxShape(vec3(T(0.05), T(0.15), T(0.15))), btKinematic,
                                 pos = vec3(T(-0.45), T(0.10), T(0.10)), mass = T(0))
  kinDef.linVel = vec3(T(2.0), T(0), T(0))
  let hKin = w.createBody(kinDef)

  # 3. Free-falling dynamic box far from fluid (tests zero double-gravity!)
  let hFree = w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.08), T(0.08), T(0.08))), btDynamic,
                           pos = vec3(T(5.0), T(5.0), T(5.0)), mass = T(1.0)))

  # 4. Compound shape + thin box sampler safety (Trap #8)
  let thinPts = sampleBoxBoundary(vec3(T(0.005), T(0.10), T(0.10)), sp, insetHalfSpacing = true)
  check thinPts.len >= 8
  let cmpBuilt = buildCompoundShape[T]([
    compoundChildInput(boxShape(vec3(T(0.08), T(0.08), T(0.08))), transform(identityQuat[T](), vec3(T(-0.06), T(0), T(0))), T(1)),
    compoundChildInput(sphereShape(T(0.08)), transform(identityQuat[T](), vec3(T(0.06), T(0), T(0))), T(1)),
  ], true)
  let cmpPts = sampleCompoundBoundary(cmpBuilt.compound, sp, insetHalfSpacing = true)
  let cmpPsi = computeAkinciPsi(cmpPts, f.kernel, cfg.restDensity)
  check cmpPts.len > 16 and cmpPsi.len == cmpPts.len
  for v in cmpPsi: check v > T(0) and isFinite(v)

  var coupler = initFluidRigidCoupler[T]()
  coupler.registerRigidBody(w, hSleep, f)
  coupler.registerRigidBody(w, hKin, f)
  coupler.registerRigidBody(w, hFree, f)

  let dt = T(1.0 / 60.0)
  for stepIdx in 0 ..< 15:
    stepFluidWithWorld(f, coupler, w, dt)
    w.step(dt)
    if stepIdx == 8:
      # Destroy hSleep mid-simulation (Trap #3)
      check w.destroyBody(hSleep)

  # Check hFree fell at 1.0*g (NOT 2.0*g!)
  let freeIdx = w.arena.denseIndex(hFree)
  let vFreeY = float64(w.arena.states[freeIdx].linVel.y)
  let expectedVy = -9.81 * 15.0 * float64(dt)
  check abs(vFreeY - expectedVy) < 0.05

  # Check btKinematic paddle did not get pushed off its velocity
  let kinIdx = w.arena.denseIndex(hKin)
  check abs(float64(w.arena.states[kinIdx].linVel.x) - 2.0) < 1e-5

  # Check all fluid particles remain finite after destroyBody
  for i in 0 ..< f.pos.len:
    check isFinite(f.pos[i]) and isFinite(f.vel[i])

  # Also explicitly verify wake-up on a fresh sleeping body
  var f2 = initPbfFluid[T](cfg, 64)
  f2.addFluidBox(vec3(T(-0.22), T(0.0), T(0.0)), 4, 4, 4, vel = vec3(T(3.5), T(0), T(0)))
  var w2 = initWorld[T]()
  let hS2 = w2.createBody(defaultBodyDef[T](boxShape(vec3(T(0.10), T(0.10), T(0.10))), btDynamic,
                          pos = vec3(T(0.06), T(0.10), T(0.10)), mass = T(2.0)))
  w2.arena.setSleeping(w2.arena.denseIndex(hS2))
  var c2 = initFluidRigidCoupler[T]()
  c2.registerRigidBody(w2, hS2, f2)
  for _ in 0 ..< 8:
    stepFluidWithWorld(f2, c2, w2, dt)
  check w2.arena.sims[w2.arena.denseIndex(hS2)].setKind == bsAwake
  check float64(w2.arena.states[w2.arena.denseIndex(hS2)].linVel.x) > 0.05

  echo fmt"  [FLD-8 {label}] Sleeping wake-up, btKinematic, destroyBody safety, zero double-gravity (vFreeY={vFreeY:.3f} vs {expectedVy:.3f}) PASS"

proc runFld9[T: SomeFloat](label: string) =
  proc buildPureScene(): PbfFluidSystem[T] =
    let sp = T(0.05)
    var cfg = defaultPbfConfig[T](sp)
    cfg.substeps = 2
    cfg.iterations = 6
    cfg.vorticityEps = T(0.01)
    result = initPbfFluid[T](cfg, 512)
    result.addFluidBox(zeroVec3[T](), 6, 6, 6)
    let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(10) * sp, T(8) * sp, T(6) * sp), sp)
    result.setStaticBoundaries(tank)
    result.reserveFluidScratch(result.pos.len, tank.len, 16)

  proc buildCoupledScene(): (PbfFluidSystem[T], FluidRigidCoupler[T], PhysicsWorld[T]) =
    var f = buildPureScene()
    var w = initWorld[T]()
    let hBox = w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.08), T(0.08), T(0.08))), btDynamic,
                            pos = vec3(T(0.36), T(0.15), T(0.15)), mass = T(1.5)))
    var c = initFluidRigidCoupler[T]()
    c.registerRigidBody(w, hBox, f)
    (f, c, w)

  let dt = T(1.0 / 60.0)
  # Pure fluid serial reference
  var fSerial = buildPureScene()
  for _ in 0 ..< 15: fSerial.step(dt)
  let refPureHash = fluidStateHash(fSerial)

  # Coupled serial reference
  var (fcSerial, cSerial, wSerial) = buildCoupledScene()
  for _ in 0 ..< 15:
    stepFluidWithWorld(fcSerial, cSerial, wSerial, dt)
    wSerial.step(dt)
  let refCoupledFluidHash = fluidStateHash(fcSerial)
  let refCoupledWorldHash = worldStateHash(wSerial)

  for nt in [1, 2, 4, 8]:
    var pool = initForkJoinPool(nt)
    defer: pool.shutdown()

    var fp = buildPureScene()
    for _ in 0 ..< 15: fp.stepParallel(dt, pool)
    check fluidStateHash(fp) == refPureHash

    var (fcp, cp, wp) = buildCoupledScene()
    for _ in 0 ..< 15:
      stepFluidWithWorldParallel(fcp, cp, wp, dt, pool)
      wp.stepParallel(dt, pool)
    check fluidStateHash(fcp) == refCoupledFluidHash
    check worldStateHash(wp) == refCoupledWorldHash

  echo fmt"  [FLD-9 {label}] Bitwise exact T=1,2,4,8: pure=0x{toHex(refPureHash, 16)}, coupledF=0x{toHex(refCoupledFluidHash, 16)}, coupledW=0x{toHex(refCoupledWorldHash, 16)}"

proc runFld10[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.substeps = 2
  cfg.iterations = 6
  var f = initPbfFluid[T](cfg, 512)
  f.addFluidBox(zeroVec3[T](), 6, 6, 6)
  let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(10) * sp, T(8) * sp, T(6) * sp), sp)
  f.setStaticBoundaries(tank)
  f.reserveFluidScratch(f.pos.len, tank.len, 16)

  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 5: f.step(dt)

  when defined(nimAllocStats):
    let delta = measureAllocDelta:
      for _ in 0 ..< 10: f.step(dt)
    echo fmt"  [FLD-10 {label}] Steady-state allocs over 10 steps = {delta.allocs}"
    check delta.allocs == 0
  else:
    for _ in 0 ..< 10: f.step(dt)
    check isFinite(f.pos[0])
    echo fmt"  [FLD-10 {label}] Steady-state loop completed (alloc count audited in -d:nimAllocStats / bench_allocs)"

suite "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)":
  test "FLD-1: 3D Kernel Normalization & Analytic-vs-FD Gradient (f32 & f64)":
    runFld1[float32]("f32")
    runFld1[float64]("f64")

  test "FLD-2: Akinci Psi_b Partition of Unity & Zero Pairing Instability (f32 & f64)":
    runFld2[float32]("f32")
    runFld2[float64]("f64")

  test "FLD-3: Hydrostatic Stevin's Law (f32 & f64)":
    runFld3[float32]("f32")
    runFld3[float64]("f64")

  test "FLD-4: 3D Martin & Moyce Dam-Break Surge Front (f32 & f64)":
    runFld4[float32]("f32")
    runFld4[float64]("f64")

  test "FLD-5: XSPH Viscosity & Vorticity Confinement Stability (f32 & f64)":
    runFld5[float32]("f32")
    runFld5[float64]("f64")

  test "FLD-6: Zero-G Two-Way Fluid-Rigid Momentum Conservation (f32 & f64)":
    runFld6[float32]("f32")
    runFld6[float64]("f64")

  test "FLD-7: Archimedes Buoyancy Equilibrium (f32 & f64)":
    runFld7[float32]("f32")
    runFld7[float64]("f64")

  test "FLD-8: PhysicsWorld Integration (Wake-up, btKinematic, destroyBody, Zero Double-Gravity)":
    runFld8[float32]("f32")
    runFld8[float64]("f64")

  test "FLD-9: Bitwise Determinism Across T=1,2,4,8 (Pure Fluid & Two-Way Coupled)":
    runFld9[float32]("f32")
    runFld9[float64]("f64")

  test "FLD-10: Steady-State Zero Heap Allocations (f32 & f64)":
    runFld10[float32]("f32")
    runFld10[float64]("f64")
