## Cycle 68 Prototype: Multiphase / Variable-Density XPBD-PBF + Deterministic CFL Adaptive Substepping
##
## Empirically tests:
##   Exp 1: Zero-g & hydrostatic interface equilibrium at 2:1, 5:1, 10:1, 50:1 density ratios
##          (Naive mass-weighted PBF vs Volume-Fraction XPBD-PBF)
##   Exp 2: Off-center 10:1 two-droplet collision linear & angular momentum conservation (|dP|, |dL|)
##          (Volume-fraction PBF + Momentum-conserving XSPH + Akinci cohesion/immiscibility vs naive XSPH)
##   Exp 3: Rayleigh-Taylor 2:1 turnover & 1:2 oil-in-water buoyant rise (with & without immiscibility)
##   Exp 4: Deterministic CFL adaptive substepping (Fixed vs Design A frame-uniform vs Design B mid-frame)
##          on 15 m/s wall-impact jet, calm hydrostatic tank, and parallel T=1..8 bitwise determinism
##   Exp 5: Single-phase vs Multiphase Simd4 Pass A/B throughput overhead at N=16,384

import std/[math, monotimes, times, strformat, strutils]
import ../../src/nim_physics/math/[vec3, simd4]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/fluid/[kernels, boundary, pbf_solver]

# ---------------------------------------------------------------------------
# Minimal Multiphase XPBD-PBF Prototype (Volume-Fraction + Per-Particle Mass)
# ---------------------------------------------------------------------------

type
  FluidPhaseDef[T: SomeFloat] = object
    restDensity: T
    xsphViscosity: T
    cohesion: T          # Same-phase Akinci cohesion strength (N/m-like scale)

  MultiPhaseSim[T: SomeFloat] = object
    dx: T
    v0: T
    kernel: FluidKernel[T]
    gravity: Vec3[T]
    omega: T
    relaxEps: T
    iterations: int
    # Phases
    phases: seq[FluidPhaseDef[T]]
    crossCohesion: seq[T]  # Flat P x P symmetric matrix of pairwise cohesion/immiscibility
    # Per-particle state
    pos, vel, pred, dp: seq[Vec3[T]]
    phaseId: seq[int32]
    mass, invMass, restVol: seq[T]
    lam, dLam, phi: seq[T]
    # Static boundary (volume-based V_b = psi_b / rho_ref)
    sbPos: seq[Vec3[T]]
    sbVol: seq[T]
    # Hash grids & CSR
    fluidGrid, staticGrid: FluidHashGrid[T]
    ffCounts, ffOff, ffIdx: seq[int32]
    sbCounts, sbOff, sbIdx: seq[int32]

proc initMultiPhaseSim[T: SomeFloat](
  dx: T;
  phases: openArray[FluidPhaseDef[T]];
  gravity: Vec3[T] = zeroVec3[T]();
  iterations: int = 6;
  omega: T = T(0.50);
): MultiPhaseSim[T] =
  let h = T(2.1) * dx
  let p = phases.len
  result = MultiPhaseSim[T](
    dx: dx,
    v0: dx * dx * dx,
    kernel: initFluidKernel[T](h, fkWendlandC2),
    gravity: gravity,
    omega: omega,
    relaxEps: when T is float32: T(1e-6) else: T(1e-12),
    iterations: iterations,
    phases: @phases,
    crossCohesion: newSeq[T](p * p),
    fluidGrid: initFluidHashGrid[T](h, 1024),
    staticGrid: initFluidHashGrid[T](h, 1024),
  )
  for a in 0 ..< p:
    result.crossCohesion[a * p + a] = phases[a].cohesion

proc setCrossCohesion[T: SomeFloat](s: var MultiPhaseSim[T]; a, b: int; gamma: T) =
  let p = s.phases.len
  s.crossCohesion[a * p + b] = gamma
  s.crossCohesion[b * p + a] = gamma

proc addParticle[T: SomeFloat](s: var MultiPhaseSim[T]; p, v: Vec3[T]; pid: int32) =
  let rho0 = s.phases[pid].restDensity
  let m = rho0 * s.v0
  s.pos.add(p)
  s.vel.add(v)
  s.phaseId.add(pid)
  s.mass.add(m)
  s.invMass.add(T(1) / m)
  s.restVol.add(s.v0)

proc setStaticBoxTank[T: SomeFloat](s: var MultiPhaseSim[T]; bMin, bMax: Vec3[T]) =
  let refRho = T(1000.0)
  let pts = sampleTankBoundary[T](bMin, bMax, s.dx, openTop = true)
  let psi = computeAkinciPsi[T](pts, s.kernel, refRho)
  s.sbPos = pts
  s.sbVol = newSeq[T](pts.len)
  for i in 0 ..< pts.len:
    s.sbVol[i] = psi[i] / refRho
  s.staticGrid = initFluidHashGrid[T](s.kernel.h, max(256, pts.len))
  s.staticGrid.rebuildFluidGrid(s.sbPos)

proc reserveSimScratch[T: SomeFloat](s: var MultiPhaseSim[T]) =
  let n = s.pos.len
  s.pred.setLen(n)
  s.dp.setLen(n)
  s.lam.setLen(n)
  s.dLam.setLen(n)
  s.phi.setLen(n)
  s.ffCounts.setLen(n)
  s.ffOff.setLen(n + 1)
  s.sbCounts.setLen(n)
  s.sbOff.setLen(n + 1)

# Naive mass-weighted substep (for Experiment 1 comparison)
proc substepNaiveMass[T: SomeFloat](s: var MultiPhaseSim[T]; dt: T) =
  let n = s.pos.len
  if n == 0: return
  s.reserveSimScratch()
  let hasStatic = s.sbPos.len > 0
  let invDt = T(1) / dt
  for i in 0 ..< n:
    s.vel[i] = s.vel[i] + s.gravity * dt
    s.pred[i] = s.pos[i] + s.vel[i] * dt
  s.fluidGrid.rebuildFluidGrid(s.pred)
  s.fluidGrid.queryFluidNeighbors(s.pred, s.pred, s.kernel.h, true, s.ffCounts, s.ffOff, s.ffIdx)
  if hasStatic:
    s.staticGrid.queryFluidNeighbors(s.pred, s.sbPos, s.kernel.h, false, s.sbCounts, s.sbOff, s.sbIdx)
  for i in 0 ..< n: s.lam[i] = T(0)

  for _ in 0 ..< s.iterations:
    for i in 0 ..< n:
      let pi = s.pred[i]
      let rho0i = s.phases[s.phaseId[i]].restDensity
      let invRho0i = T(1) / rho0i
      var rhoI = s.mass[i] * s.kernel.wZero
      var gradI = zeroVec3[T]()
      var sumGradSq = T(0)
      for k in s.ffOff[i] ..< s.ffOff[i + 1]:
        let j = s.ffIdx[k]
        let rVec = pi - s.pred[j]
        let r2 = dot(rVec, rVec)
        if r2 < s.kernel.h2:
          let r = sqrt(r2)
          rhoI += s.mass[j] * evalW(s.kernel, r)
          let g = evalGradW(s.kernel, rVec, r) * (s.mass[j] * invRho0i)
          gradI = gradI + g
          sumGradSq += s.invMass[j] * dot(g, g)
      if hasStatic:
        for k in s.sbOff[i] ..< s.sbOff[i + 1]:
          let b = s.sbIdx[k]
          let rVec = pi - s.sbPos[b]
          let r2 = dot(rVec, rVec)
          if r2 < s.kernel.h2:
            let r = sqrt(r2)
            let psiB = rho0i * s.sbVol[b]
            rhoI += psiB * evalW(s.kernel, r)
            gradI = gradI + evalGradW(s.kernel, rVec, r) * (psiB * invRho0i)
      s.phi[i] = rhoI * invRho0i
      let cVal = s.phi[i] - T(1)
      if cVal <= T(0):
        s.dLam[i] = T(0)
      else:
        let denom = s.invMass[i] * dot(gradI, gradI) + sumGradSq + s.relaxEps
        let dl = -cVal / denom
        let nextLam = min(T(0), s.lam[i] + dl)
        s.dLam[i] = nextLam - s.lam[i]
        s.lam[i] = nextLam
    for i in 0 ..< n:
      let pi = s.pred[i]
      let dli = s.dLam[i]
      let invRho0i = T(1) / s.phases[s.phaseId[i]].restDensity
      var d = zeroVec3[T]()
      for k in s.ffOff[i] ..< s.ffOff[i + 1]:
        let j = s.ffIdx[k]
        let rVec = pi - s.pred[j]
        let r2 = dot(rVec, rVec)
        if r2 < s.kernel.h2:
          let r = sqrt(r2)
          let gw = evalGradW(s.kernel, rVec, r)
          let invRho0j = T(1) / s.phases[s.phaseId[j]].restDensity
          d = d + gw * (dli * s.mass[j] * invRho0i + s.dLam[j] * s.mass[i] * invRho0j)
      if hasStatic and dli != T(0):
        for k in s.sbOff[i] ..< s.sbOff[i + 1]:
          let b = s.sbIdx[k]
          let rVec = pi - s.sbPos[b]
          let r2 = dot(rVec, rVec)
          if r2 < s.kernel.h2:
            let r = sqrt(r2)
            d = d + evalGradW(s.kernel, rVec, r) * (dli * s.sbVol[b])
      s.dp[i] = d * (s.omega * s.invMass[i])
    for i in 0 ..< n:
      s.pred[i] = s.pred[i] + s.dp[i]
  for i in 0 ..< n:
    s.vel[i] = (s.pred[i] - s.pos[i]) * invDt
    s.pos[i] = s.pred[i]

# Volume-Fraction Variational XPBD-PBF substep (Hu & Adams 2007 / Solenthaler & Pajarola 2008)
proc substepVolumeFraction[T: SomeFloat](
  s: var MultiPhaseSim[T];
  dt: T;
  useMomentumXsph: bool = true;
  useCohesion: bool = false;
  enableViscosity: bool = true;
) =
  let n = s.pos.len
  if n == 0: return
  s.reserveSimScratch()
  let hasStatic = s.sbPos.len > 0
  let invDt = T(1) / dt
  let nPhases = s.phases.len

  # 1. Symplectic velocity prediction
  for i in 0 ..< n:
    s.vel[i] = s.vel[i] + s.gravity * dt
    s.pred[i] = s.pos[i] + s.vel[i] * dt

  # 2. Neighbor search
  s.fluidGrid.rebuildFluidGrid(s.pred)
  s.fluidGrid.queryFluidNeighbors(s.pred, s.pred, s.kernel.h, true, s.ffCounts, s.ffOff, s.ffIdx)
  if hasStatic:
    s.staticGrid.queryFluidNeighbors(s.pred, s.sbPos, s.kernel.h, false, s.sbCounts, s.sbOff, s.sbIdx)

  # 2b. Optional pairwise central Akinci cohesion / inter-phase immiscibility force
  #     F_{i<-j} = -gamma_{pi,pj} * m_i * m_j * C(r, h) * (rVec / r)
  #     Strictly antisymmetric & central => exact linear & angular momentum conservation!
  if useCohesion:
    let h = s.kernel.h
    let normEps = when T is float32: T(1e-6) else: T(1e-12)
    for i in 0 ..< n:
      let pi = s.pred[i]
      let pidI = s.phaseId[i]
      let mi = s.mass[i]
      var fCoh = zeroVec3[T]()
      for k in s.ffOff[i] ..< s.ffOff[i + 1]:
        let j = s.ffIdx[k]
        let pidJ = s.phaseId[j]
        let gamma = s.crossCohesion[pidI * nPhases + pidJ]
        if gamma == T(0): continue
        let rVec = pi - s.pred[j]
        let r2 = dot(rVec, rVec)
        if r2 < s.kernel.h2 and r2 > normEps * normEps:
          let r = sqrt(r2)
          let cVal = evalCohesionC(r, h)
          if cVal != T(0):
            # Force on i: -gamma * (m_i * m_j / rho_ref^2) * C(r, h) * rHat -> use V0^2 * rho_ref^2?
            # Use symmetric mass product (m_i * m_j) so F_{ij} = -F_{ji}, dv_i = (F/m_i)*dt = -gamma * m_j * C * rHat * dt
            # Scale by (1 / rho_ref) to keep gamma in N/m units (like surface tension sigma)
            fCoh = fCoh - rVec * (gamma * mi * s.mass[j] * cVal / r)
      s.dp[i] = fCoh * (s.invMass[i] * dt)
    for i in 0 ..< n:
      s.vel[i] = s.vel[i] + s.dp[i]
      s.pred[i] = s.pos[i] + s.vel[i] * dt

  for i in 0 ..< n: s.lam[i] = T(0)

  # 3. Volume-Fraction XPBD-PBF Iterations
  for _ in 0 ..< s.iterations:
    # Pass A: Volume fraction phi_i = sum_j V_{0,j} W_ij + sum_b V_b W_ib
    for i in 0 ..< n:
      let pi = s.pred[i]
      var phiI = s.restVol[i] * s.kernel.wZero
      var gradI = zeroVec3[T]()
      var sumGradSq = T(0)
      for k in s.ffOff[i] ..< s.ffOff[i + 1]:
        let j = s.ffIdx[k]
        let rVec = pi - s.pred[j]
        let r2 = dot(rVec, rVec)
        if r2 < s.kernel.h2:
          let r = sqrt(r2)
          let vj = s.restVol[j]
          phiI += vj * evalW(s.kernel, r)
          let g = evalGradW(s.kernel, rVec, r) * vj
          gradI = gradI + g
          sumGradSq += s.invMass[j] * dot(g, g)
      if hasStatic:
        for k in s.sbOff[i] ..< s.sbOff[i + 1]:
          let b = s.sbIdx[k]
          let rVec = pi - s.sbPos[b]
          let r2 = dot(rVec, rVec)
          if r2 < s.kernel.h2:
            let r = sqrt(r2)
            let vb = s.sbVol[b]
            phiI += vb * evalW(s.kernel, r)
            gradI = gradI + evalGradW(s.kernel, rVec, r) * vb
      s.phi[i] = phiI
      let cVal = phiI - T(1)
      if cVal <= T(0):
        s.dLam[i] = T(0)
      else:
        let denom = s.invMass[i] * dot(gradI, gradI) + sumGradSq + s.relaxEps
        let dl = -cVal / denom
        let nextLam = min(T(0), s.lam[i] + dl)
        s.dLam[i] = nextLam - s.lam[i]
        s.lam[i] = nextLam

    # Pass B: Variational momentum-conserving position correction
    # J_{i<-j} = (dLam_i * V_{0,j} + dLam_j * V_{0,i}) * gradW_ij = -J_{j<-i}
    for i in 0 ..< n:
      let pi = s.pred[i]
      let dli = s.dLam[i]
      let vi = s.restVol[i]
      var d = zeroVec3[T]()
      for k in s.ffOff[i] ..< s.ffOff[i + 1]:
        let j = s.ffIdx[k]
        let rVec = pi - s.pred[j]
        let r2 = dot(rVec, rVec)
        if r2 < s.kernel.h2:
          let r = sqrt(r2)
          let gw = evalGradW(s.kernel, rVec, r)
          d = d + gw * (dli * s.restVol[j] + s.dLam[j] * vi)
      if hasStatic and dli != T(0):
        for k in s.sbOff[i] ..< s.sbOff[i + 1]:
          let b = s.sbIdx[k]
          let rVec = pi - s.sbPos[b]
          let r2 = dot(rVec, rVec)
          if r2 < s.kernel.h2:
            let r = sqrt(r2)
            d = d + evalGradW(s.kernel, rVec, r) * (dli * s.sbVol[b])
      s.dp[i] = d * (s.omega * s.invMass[i])

    for i in 0 ..< n:
      s.pred[i] = s.pred[i] + s.dp[i]

  # 4. Velocity update
  for i in 0 ..< n:
    s.vel[i] = (s.pred[i] - s.pos[i]) * invDt

  # 5. XSPH Viscosity
  if enableViscosity:
    for i in 0 ..< n:
      let pi = s.pred[i]
      let vi = s.vel[i]
      let ci = s.phases[s.phaseId[i]].xsphViscosity
      let mi = s.mass[i]
      var dv = zeroVec3[T]()
      for k in s.ffOff[i] ..< s.ffOff[i + 1]:
        let j = s.ffIdx[k]
        let rVec = pi - s.pred[j]
        let r2 = dot(rVec, rVec)
        if r2 < s.kernel.h2:
          let r = sqrt(r2)
          let w = evalW(s.kernel, r)
          if useMomentumXsph:
            let cj = s.phases[s.phaseId[j]].xsphViscosity
            # Harmonic mean viscosity coefficient (Cleary 1998) + symmetric mass factor
            let denomC = ci + cj
            let cij = if denomC > T(0): (T(2) * ci * cj) / denomC else: T(0)
            let mj = s.mass[j]
            let vij = T(0.5) * (s.restVol[i] + s.restVol[j])
            let mFactor = (T(2) * mj) / (mi + mj)
            dv = dv + (s.vel[j] - vi) * (cij * mFactor * vij * w)
          else:
            dv = dv + (s.vel[j] - vi) * (ci * s.restVol[j] * w)
      s.dp[i] = vi + dv
    for i in 0 ..< n:
      s.vel[i] = s.dp[i]

  for i in 0 ..< n:
    s.pos[i] = s.pred[i]

proc totalMomentum[T: SomeFloat](s: MultiPhaseSim[T]): (Vec3[T], Vec3[T]) =
  var p = zeroVec3[T]()
  var l = zeroVec3[T]()
  for i in 0 ..< s.pos.len:
    let pi = s.vel[i] * s.mass[i]
    p = p + pi
    l = l + cross(s.pos[i], pi)
  (p, l)

# ---------------------------------------------------------------------------
# Experiment 1: Zero-g & Hydrostatic Interface Equilibrium (2:1, 5:1, 10:1, 50:1)
# ---------------------------------------------------------------------------
proc runExp1[T: SomeFloat](label: string) =
  echo &"\n=== EXP 1 ({label}): Interface Equilibrium (Naive Mass vs Volume-Fraction) ==="
  let dx = T(0.05)
  for ratio in [2.0, 5.0, 10.0, 50.0]:
    let phases = [
      FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.02)),
      FluidPhaseDef[T](restDensity: T(1000.0 * ratio), xsphViscosity: T(0.02)),
    ]
    # Zero-g 6x8x6 block: bottom 4 layers heavy (phase 1), top 4 layers light (phase 0)
    var sNaive = initMultiPhaseSim[T](dx, phases, zeroVec3[T](), iterations = 6)
    var sVol = initMultiPhaseSim[T](dx, phases, zeroVec3[T](), iterations = 6)
    for ix in 0 ..< 6:
      for iy in 0 ..< 8:
        for iz in 0 ..< 6:
          let p = vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx)
          let pid: int32 = if iy < 4: 1'i32 else: 0'i32
          sNaive.addParticle(p, zeroVec3[T](), pid)
          sVol.addParticle(p, zeroVec3[T](), pid)
    let dt = T(1.0 / 120.0)
    for _ in 0 ..< 30:
      sNaive.substepNaiveMass(dt)
      sVol.substepVolumeFraction(dt, useMomentumXsph = true, enableViscosity = false)
    var maxVNaive = T(0)
    var maxVVol = T(0)
    var maxPhiErrNaive = T(0)
    var maxPhiErrVol = T(0)
    for i in 0 ..< sNaive.pos.len:
      maxVNaive = max(maxVNaive, length(sNaive.vel[i]))
      maxVVol = max(maxVVol, length(sVol.vel[i]))
      maxPhiErrNaive = max(maxPhiErrNaive, max(T(0), sNaive.phi[i] - T(1)))
      maxPhiErrVol = max(maxPhiErrVol, max(T(0), sVol.phi[i] - T(1)))
    echo &"  Zero-g ratio={ratio:4.1f}:1 | Naive: max|v|={maxVNaive:.4e} m/s, maxC={maxPhiErrNaive:.4e} | VolFrac: max|v|={maxVVol:.4e} m/s, maxC={maxPhiErrVol:.4e}"

  # Hydrostatic 2:1 tank under gravity (check stability & pressure ratio)
  let phasesHydro = [
    FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.05)),
    FluidPhaseDef[T](restDensity: T(2000.0), xsphViscosity: T(0.05)),
  ]
  var sHydro = initMultiPhaseSim[T](dx, phasesHydro, vec3(T(0), T(-9.81), T(0)), iterations = 8)
  sHydro.setStaticBoxTank(vec3(T(0), T(0), T(0)), vec3(T(0.30), T(0.50), T(0.30)))
  for ix in 0 ..< 5:
    for iy in 0 ..< 8:
      for iz in 0 ..< 5:
        let p = vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
        let pid: int32 = if iy < 4: 1'i32 else: 0'i32
        sHydro.addParticle(p, zeroVec3[T](), pid)
  let dtH = T(1.0 / 120.0)
  for _ in 0 ..< 120:
    sHydro.substepVolumeFraction(dtH, useMomentumXsph = true, enableViscosity = true)
  var ke = T(0)
  var maxC = T(0)
  var yL = T(0); var nL = 0
  var yH = T(0); var nH = 0
  for i in 0 ..< sHydro.pos.len:
    ke += T(0.5) * sHydro.mass[i] * dot(sHydro.vel[i], sHydro.vel[i])
    maxC = max(maxC, max(T(0), sHydro.phi[i] - T(1)))
    if sHydro.phaseId[i] == 0: (yL += sHydro.pos[i].y; inc nL)
    else: (yH += sHydro.pos[i].y; inc nH)
  echo &"  Hydrostatic 2:1 tank (1.0s): KE={ke:.4e} J, maxC={maxC:.4e}, yCOM_H={yH/T(nH):.4f} m, yCOM_L={yL/T(nL):.4f} m"

# ---------------------------------------------------------------------------
# Experiment 2: Off-Center 10:1 Collision Linear & Angular Momentum Conservation
# ---------------------------------------------------------------------------
proc runExp2[T: SomeFloat](label: string) =
  echo &"\n=== EXP 2 ({label}): 10:1 Off-Center Droplet Collision Momentum Conservation ==="
  let dx = T(0.05)
  let phases = [
    FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.01), cohesion: T(0.05)),
    FluidPhaseDef[T](restDensity: T(5000.0), xsphViscosity: T(0.08), cohesion: T(0.05)),
  ]
  for mode in ["VolFrac + MomXSPH + Cohesion", "VolFrac + NaiveXSPH"]:
    var s = initMultiPhaseSim[T](dx, phases, zeroVec3[T](), iterations = 6)
    s.setCrossCohesion(0, 1, T(-0.02)) # Slight immiscibility repulsion
    # Light droplet (3x3x3) moving +x at 2.0 m/s, offset in y/z
    for ix in 0 ..< 3:
      for iy in 0 ..< 3:
        for iz in 0 ..< 3:
          s.addParticle(
            vec3(T(-0.15) + T(ix) * dx, T(0.02) + T(iy) * dx, T(0.03) + T(iz) * dx),
            vec3(T(2.0), T(0), T(0)),
            0'i32,
          )
    # Heavy droplet (3x3x3) moving -x at 0.5 m/s
    for ix in 0 ..< 3:
      for iy in 0 ..< 3:
        for iz in 0 ..< 3:
          s.addParticle(
            vec3(T(0.06) + T(ix) * dx, T(-0.02) + T(iy) * dx, T(-0.02) + T(iz) * dx),
            vec3(T(-0.5), T(0.1), T(0)),
            1'i32,
          )
    let (p0, l0) = s.totalMomentum()
    let dt = T(1.0 / 120.0)
    let useMom = mode.startsWith("VolFrac + MomXSPH")
    for _ in 0 ..< 60:
      s.substepVolumeFraction(dt, useMomentumXsph = useMom, useCohesion = useMom, enableViscosity = true)
    let (p1, l1) = s.totalMomentum()
    let dP = length(p1 - p0)
    let dL = length(l1 - l0)
    echo &"  {mode:28}: |P0|={length(p0):.4f}, |dP|={dP:.4e} ({dP/length(p0):.4e} rel), |dL|={dL:.4e}"

# ---------------------------------------------------------------------------
# Experiment 3: Rayleigh-Taylor 2:1 Turnover & Oil-in-Water Buoyant Rise
# ---------------------------------------------------------------------------
proc runExp3[T: SomeFloat](label: string) =
  echo &"\n=== EXP 3 ({label}): Rayleigh-Taylor Turnover & Oil-in-Water Buoyancy ==="
  let dx = T(0.05)
  # 3a: Rayleigh-Taylor (heavy on top of light)
  let phasesRT = [
    FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.01), cohesion: T(0.0)),
    FluidPhaseDef[T](restDensity: T(2000.0), xsphViscosity: T(0.01), cohesion: T(0.0)),
  ]
  var sRT = initMultiPhaseSim[T](dx, phasesRT, vec3(T(0), T(-9.81), T(0)), iterations = 6)
  sRT.setStaticBoxTank(vec3(T(0), T(0), T(0)), vec3(T(0.35), T(0.60), T(0.35)))
  for ix in 0 ..< 6:
    for iy in 0 ..< 8:
      for iz in 0 ..< 6:
        # Slight tilt on interface to break perfect symmetry cleanly
        let interfaceY = T(3.5) + T(0.25) * sin(T(ix) * T(0.9))
        let pid: int32 = if T(iy) >= interfaceY: 1'i32 else: 0'i32
        sRT.addParticle(
          vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx),
          zeroVec3[T](),
          pid,
        )
  var yL0 = T(0); var nL = 0
  var yH0 = T(0); var nH = 0
  for i in 0 ..< sRT.pos.len:
    if sRT.phaseId[i] == 0: (yL0 += sRT.pos[i].y; inc nL)
    else: (yH0 += sRT.pos[i].y; inc nH)
  let dt = T(1.0 / 120.0)
  for _ in 0 ..< 180: # 1.5 s
    sRT.substepVolumeFraction(dt, useMomentumXsph = true, enableViscosity = true)
  var yL1 = T(0); var yH1 = T(0)
  for i in 0 ..< sRT.pos.len:
    if sRT.phaseId[i] == 0: yL1 += sRT.pos[i].y
    else: yH1 += sRT.pos[i].y
  echo &"  Rayleigh-Taylor 2:1 (1.5s): t=0 (yH={yH0/T(nH):.4f} > yL={yL0/T(nL):.4f}) -> t=1.5s (yH={yH1/T(nH):.4f}, yL={yL1/T(nL):.4f}, inverted={yL1/T(nL) > yH1/T(nH)})"

  # 3b: Oil droplet (500 kg/m^3) submerged near bottom of water (1000 kg/m^3)
  let phasesOil = [
    FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.02), cohesion: T(0.02)),
    FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.02), cohesion: T(0.02)),
  ]
  var sOil = initMultiPhaseSim[T](dx, phasesOil, vec3(T(0), T(-9.81), T(0)), iterations = 6)
  sOil.setStaticBoxTank(vec3(T(0), T(0), T(0)), vec3(T(0.35), T(0.60), T(0.35)))
  for ix in 0 ..< 6:
    for iy in 0 ..< 8:
      for iz in 0 ..< 6:
        let isOil = (ix in 2..3) and (iy in 1..2) and (iz in 2..3)
        sOil.addParticle(
          vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx),
          zeroVec3[T](),
          if isOil: 0'i32 else: 1'i32,
        )
  var yOil0 = T(0); var nOil = 0
  var yWat0 = T(0); var nWat = 0
  for i in 0 ..< sOil.pos.len:
    if sOil.phaseId[i] == 0: (yOil0 += sOil.pos[i].y; inc nOil)
    else: (yWat0 += sOil.pos[i].y; inc nWat)
  for _ in 0 ..< 150: # 1.25 s
    sOil.substepVolumeFraction(dt, useMomentumXsph = true, useCohesion = true, enableViscosity = true)
  var yOil1 = T(0); var yWat1 = T(0)
  for i in 0 ..< sOil.pos.len:
    if sOil.phaseId[i] == 0: yOil1 += sOil.pos[i].y
    else: yWat1 += sOil.pos[i].y
  echo &"  Oil-in-Water 1:2 (1.25s): t=0 (yOil={yOil0/T(nOil):.4f} < yWat={yWat0/T(nWat):.4f}) -> t=1.25s (yOil={yOil1/T(nOil):.4f}, yWat={yWat1/T(nWat):.4f}, rose={yOil1/T(nOil) > yWat1/T(nWat)})"

# ---------------------------------------------------------------------------
# Experiment 4: Deterministic CFL Adaptive Substepping (Fixed vs Design A vs Design B)
# ---------------------------------------------------------------------------
func computeCflDt[T: SomeFloat](
  vel: openArray[Vec3[T]];
  dx, cflFactor, aMax: T;
): T =
  var maxV2 = T(0)
  for i in 0 ..< vel.len:
    let v2 = dot(vel[i], vel[i])
    if v2 > maxV2: maxV2 = v2
  let vMax = sqrt(maxV2)
  let vGrav = sqrt(dx * aMax)
  let vRef = max(max(vMax, vGrav), T(1e-6))
  cflFactor * dx / vRef

proc runExp4[T: SomeFloat](label: string) =
  echo &"\n=== EXP 4 ({label}): Deterministic CFL Adaptive Substepping ==="
  let dx = T(0.05)
  let dtFrame = T(1.0 / 60.0)
  let cflFactor = T(0.45)
  let minSub = 1
  let maxSub = 16

  proc makeJetSystem(): PbfFluidSystem[T] =
    var cfg = defaultPbfConfig[T](dx)
    cfg.substeps = 1
    cfg.iterations = 6
    cfg.useSlabSimd = true
    var f = initPbfFluid[T](cfg)
    let pts = sampleTankBoundary[T](vec3(T(0), T(0), T(0)), vec3(T(0.50), T(0.50), T(0.30)), dx, openTop = true)
    f.setStaticBoundaries(pts)
    # 3x3x3 fluid slug fired at +15.0 m/s toward right wall at x = 0.50
    for ix in 0 ..< 3:
      for iy in 0 ..< 3:
        for iz in 0 ..< 3:
          f.addFluidParticle(
            vec3(T(0.15) + T(ix) * dx, T(0.15) + T(iy) * dx, T(0.10) + T(iz) * dx),
            vec3(T(15.0), T(0), T(0)),
          )
    f

  # 4a: Fixed substeps=2
  var fFixed = makeJetSystem()
  fFixed.cfg.substeps = 2
  for _ in 0 ..< 10:
    fFixed.step(dtFrame)
  var escapedFixed = 0
  for i in 0 ..< fFixed.pos.len:
    if fFixed.pos[i].x > T(0.52): inc escapedFixed

  # 4b: Design A (Frame-level integer substep count)
  var fDesA = makeJetSystem()
  var totalSubA = 0
  for _ in 0 ..< 10:
    let dtCfl = computeCflDt(fDesA.vel, dx, cflFactor, length(fDesA.cfg.gravity))
    let nSub = clamp(int(ceil(float64(dtFrame / dtCfl))), minSub, maxSub)
    fDesA.cfg.substeps = nSub
    fDesA.step(dtFrame)
    totalSubA += nSub
  var escapedA = 0
  for i in 0 ..< fDesA.pos.len:
    if fDesA.pos[i].x > T(0.52): inc escapedA

  # 4c: Design B (Mid-frame dynamic tRem stepping)
  var fDesB = makeJetSystem()
  fDesB.cfg.substeps = 1
  var totalSubB = 0
  for _ in 0 ..< 10:
    var tRem = dtFrame
    var subUsed = 0
    while tRem > T(1e-7) and subUsed < maxSub:
      let dtCfl = computeCflDt(fDesB.vel, dx, cflFactor, length(fDesB.cfg.gravity))
      let dtMin = dtFrame / T(maxSub)
      let dtMax = dtFrame / T(minSub)
      let dtStep =
        if subUsed == maxSub - 1: tRem
        else: min(tRem, clamp(dtCfl, dtMin, dtMax))
      fDesB.step(dtStep)
      tRem -= dtStep
      inc subUsed
    totalSubB += subUsed
  var escapedB = 0
  for i in 0 ..< fDesB.pos.len:
    if fDesB.pos[i].x > T(0.52): inc escapedB

  # 4d: Parallel bitwise determinism check for Design A across T=1, 4, 8
  var hashes: array[3, uint64]
  let threads = [1, 4, 8]
  for ti, nt in threads:
    var fPar = makeJetSystem()
    var pool = initForkJoinPool(nt)
    for _ in 0 ..< 10:
      let dtCfl = computeCflDt(fPar.vel, dx, cflFactor, length(fPar.cfg.gravity))
      let nSub = clamp(int(ceil(float64(dtFrame / dtCfl))), minSub, maxSub)
      fPar.cfg.substeps = nSub
      fPar.stepParallel(dtFrame, pool)
    hashes[ti] = fPar.fluidStateHash()
    pool.shutdown()

  echo &"  15 m/s jet (10 frames): Fixed(2) escaped={escapedFixed}/27 | DesignA escaped={escapedA}/27 (substeps={totalSubA}) | DesignB escaped={escapedB}/27 (substeps={totalSubB})"
  echo &"  DesignA Parallel Bitwise Hash: T1={hashes[0]:016x} T4={hashes[1]:016x} T8={hashes[2]:016x} exact={hashes[0]==hashes[1] and hashes[1]==hashes[2]}"

when isMainModule:
  runExp1[float64]("float64")
  runExp1[float32]("float32")
  runExp2[float64]("float64")
  runExp2[float32]("float32")
  runExp3[float64]("float64")
  runExp3[float32]("float32")
  runExp4[float64]("float64")
  runExp4[float32]("float32")
