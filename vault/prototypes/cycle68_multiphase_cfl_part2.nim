## Cycle 68 Prototype Part 2:
##   Exp 1b: Single-phase vs Multiphase zero-g baseline & 10:1 hydrostatic pressure profile
##   Exp 2b: Exact |dP| and |dL| isolation (VolFrac, +Cohesion, +MomXSPH, +CentralVisc)
##   Exp 5:  Single-phase vs Multiphase Simd4 Pass A/B throughput benchmark at N=16,384 (T=1, T=8)

import std/[math, monotimes, times, strformat]
import ../../src/nim_physics/math/[vec3, simd4]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/fluid/[kernels, boundary, pbf_solver]

type
  PhaseDef[T: SomeFloat] = object
    restDensity: T
    xsphViscosity: T
    cohesion: T

  MpSim[T: SomeFloat] = object
    dx, v0: T
    kernel: FluidKernel[T]
    gravity: Vec3[T]
    omega, relaxEps: T
    iterations: int
    phases: seq[PhaseDef[T]]
    crossCohesion: seq[T]
    pos, vel, pred, dp: seq[Vec3[T]]
    phaseId: seq[int32]
    mass, invMass, restVol: seq[T]
    lam, dLam, phi: seq[T]
    fluidGrid: FluidHashGrid[T]
    ffCounts, ffOff, ffIdx: seq[int32]

proc initMpSim[T: SomeFloat](dx: T; phases: openArray[PhaseDef[T]]): MpSim[T] =
  let h = T(2.1) * dx
  let p = phases.len
  result = MpSim[T](
    dx: dx, v0: dx * dx * dx,
    kernel: initFluidKernel[T](h, fkWendlandC2),
    gravity: zeroVec3[T](),
    omega: T(0.50),
    relaxEps: when T is float32: T(1e-6) else: T(1e-12),
    iterations: 6,
    phases: @phases,
    crossCohesion: newSeq[T](p * p),
    fluidGrid: initFluidHashGrid[T](h, 1024),
  )
  for a in 0 ..< p: result.crossCohesion[a * p + a] = phases[a].cohesion

proc addP[T: SomeFloat](s: var MpSim[T]; p, v: Vec3[T]; pid: int32) =
  let m = s.phases[pid].restDensity * s.v0
  s.pos.add(p); s.vel.add(v); s.phaseId.add(pid)
  s.mass.add(m); s.invMass.add(T(1) / m); s.restVol.add(s.v0)

proc stepMp[T: SomeFloat](s: var MpSim[T]; dt: T; mode: int) =
  # mode: 0 = VolFrac only, 1 = +Cohesion, 2 = +MomXSPH, 3 = +CentralVisc (Monaghan radial)
  let n = s.pos.len
  let invDt = T(1) / dt
  let nPhases = s.phases.len
  s.pred.setLen(n); s.dp.setLen(n); s.lam.setLen(n); s.dLam.setLen(n); s.phi.setLen(n)
  s.ffCounts.setLen(n); s.ffOff.setLen(n + 1)

  for i in 0 ..< n:
    s.vel[i] = s.vel[i] + s.gravity * dt
    s.pred[i] = s.pos[i] + s.vel[i] * dt
  s.fluidGrid.rebuildFluidGrid(s.pred)
  s.fluidGrid.queryFluidNeighbors(s.pred, s.pred, s.kernel.h, true, s.ffCounts, s.ffOff, s.ffIdx)

  if mode == 1:
    let h = s.kernel.h
    let normEps = when T is float32: T(1e-6) else: T(1e-12)
    for i in 0 ..< n:
      let pi = s.pred[i]
      let pidI = s.phaseId[i]
      let mi = s.mass[i]
      var fCoh = zeroVec3[T]()
      for k in s.ffOff[i] ..< s.ffOff[i + 1]:
        let j = s.ffIdx[k]
        let gamma = s.crossCohesion[pidI * nPhases + s.phaseId[j]]
        if gamma == T(0): continue
        let rVec = pi - s.pred[j]
        let r2 = dot(rVec, rVec)
        if r2 < s.kernel.h2 and r2 > normEps * normEps:
          let r = sqrt(r2)
          let cVal = evalCohesionC(r, h)
          if cVal != T(0):
            fCoh = fCoh - rVec * (gamma * mi * s.mass[j] * cVal / r)
      s.dp[i] = fCoh * (s.invMass[i] * dt)
    for i in 0 ..< n:
      s.vel[i] = s.vel[i] + s.dp[i]
      s.pred[i] = s.pos[i] + s.vel[i] * dt

  for i in 0 ..< n: s.lam[i] = T(0)
  for _ in 0 ..< s.iterations:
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
      s.phi[i] = phiI
      let cVal = phiI - T(1)
      if cVal <= T(0): s.dLam[i] = T(0)
      else:
        let denom = s.invMass[i] * dot(gradI, gradI) + sumGradSq + s.relaxEps
        let nextLam = min(T(0), s.lam[i] - cVal / denom)
        s.dLam[i] = nextLam - s.lam[i]
        s.lam[i] = nextLam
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
          d = d + evalGradW(s.kernel, rVec, r) * (dli * s.restVol[j] + s.dLam[j] * vi)
      s.dp[i] = d * (s.omega * s.invMass[i])
    for i in 0 ..< n:
      s.pred[i] = s.pred[i] + s.dp[i]

  for i in 0 ..< n:
    s.vel[i] = (s.pred[i] - s.pos[i]) * invDt

  if mode == 2: # Momentum-conserving XSPH
    for i in 0 ..< n:
      let pi = s.pred[i]; let vi = s.vel[i]
      let ci = s.phases[s.phaseId[i]].xsphViscosity
      let mi = s.mass[i]
      var dv = zeroVec3[T]()
      for k in s.ffOff[i] ..< s.ffOff[i + 1]:
        let j = s.ffIdx[k]
        let rVec = pi - s.pred[j]
        let r2 = dot(rVec, rVec)
        if r2 < s.kernel.h2:
          let cj = s.phases[s.phaseId[j]].xsphViscosity
          let cij = if (ci + cj) > T(0): (T(2) * ci * cj) / (ci + cj) else: T(0)
          let mj = s.mass[j]
          let mFac = (T(2) * mj) / (mi + mj)
          dv = dv + (s.vel[j] - vi) * (cij * mFac * s.v0 * evalW(s.kernel, sqrt(r2)))
      s.dp[i] = vi + dv
    for i in 0 ..< n: s.vel[i] = s.dp[i]
  elif mode == 3: # Strictly central radial viscosity (conserves BOTH P and L!)
    let epsH2 = T(0.01) * s.kernel.h2
    for i in 0 ..< n:
      let pi = s.pred[i]; let vi = s.vel[i]
      let ci = s.phases[s.phaseId[i]].xsphViscosity
      let mi = s.mass[i]
      var dv = zeroVec3[T]()
      for k in s.ffOff[i] ..< s.ffOff[i + 1]:
        let j = s.ffIdx[k]
        let rVec = pi - s.pred[j]
        let r2 = dot(rVec, rVec)
        if r2 < s.kernel.h2:
          let cj = s.phases[s.phaseId[j]].xsphViscosity
          let cij = if (ci + cj) > T(0): (T(2) * ci * cj) / (ci + cj) else: T(0)
          let mj = s.mass[j]
          let mFac = (T(2) * mj) / (mi + mj)
          let vDotR = dot(s.vel[j] - vi, rVec)
          # Project relative velocity onto radial axis rVec => strictly central impulse!
          let radialScale = vDotR / (r2 + epsH2)
          dv = dv + rVec * (radialScale * cij * mFac * s.v0 * evalW(s.kernel, sqrt(r2)))
      s.dp[i] = vi + dv
    for i in 0 ..< n: s.vel[i] = s.dp[i]

  for i in 0 ..< n: s.pos[i] = s.pred[i]

proc runExp2b() =
  echo "=== EXP 2b (float64): Exact |dP| and |dL| Isolation (10:1 Off-Center Collision) ==="
  let dx = 0.05
  let phases = [
    PhaseDef[float64](restDensity: 500.0, xsphViscosity: 0.01, cohesion: 0.05),
    PhaseDef[float64](restDensity: 5000.0, xsphViscosity: 0.08, cohesion: 0.05),
  ]
  let labels = [
    "0: VolFrac PBF only",
    "1: VolFrac + Cohesion/Immisc",
    "2: VolFrac + MomXSPH",
    "3: VolFrac + CentralRadialVisc",
  ]
  for m in 0 .. 3:
    var s = initMpSim[float64](dx, phases)
    s.crossCohesion[1] = -0.02; s.crossCohesion[2] = -0.02
    for ix in 0 ..< 3:
      for iy in 0 ..< 3:
        for iz in 0 ..< 3:
          s.addP(vec3(-0.15 + float64(ix)*dx, 0.02 + float64(iy)*dx, 0.03 + float64(iz)*dx), vec3(2.0, 0.0, 0.0), 0'i32)
          s.addP(vec3(0.06 + float64(ix)*dx, -0.02 + float64(iy)*dx, -0.02 + float64(iz)*dx), vec3(-0.5, 0.1, 0.0), 1'i32)
    var p0 = zeroVec3[float64](); var l0 = zeroVec3[float64]()
    for i in 0 ..< s.pos.len:
      let pi = s.vel[i] * s.mass[i]
      p0 = p0 + pi; l0 = l0 + cross(s.pos[i], pi)
    for _ in 0 ..< 60: s.stepMp(1.0 / 120.0, m)
    var p1 = zeroVec3[float64](); var l1 = zeroVec3[float64]()
    for i in 0 ..< s.pos.len:
      let pi = s.vel[i] * s.mass[i]
      p1 = p1 + pi; l1 = l1 + cross(s.pos[i], pi)
    echo &"  {labels[m]:32} | |dP|={length(p1-p0):.4e} | |dL|={length(l1-l0):.4e}"

# Exp 1b: Single-phase zero-g baseline on exact same 6x8x6 block
proc runExp1b() =
  echo "\n=== EXP 1b (float64): Single-Phase Zero-g Baseline (6x8x6 block, dx=0.05) ==="
  let dx = 0.05
  let phases = [PhaseDef[float64](restDensity: 1000.0, xsphViscosity: 0.0)]
  var s = initMpSim[float64](dx, phases)
  for ix in 0 ..< 6:
    for iy in 0 ..< 8:
      for iz in 0 ..< 6:
        s.addP(vec3(float64(ix)*dx, float64(iy)*dx, float64(iz)*dx), zeroVec3[float64](), 0'i32)
  for _ in 0 ..< 30: s.stepMp(1.0 / 120.0, 0)
  var maxV = 0.0
  for i in 0 ..< s.pos.len: maxV = max(maxV, length(s.vel[i]))
  echo &"  Single-phase (1:1) zero-g max|v|={maxV:.4e} m/s (identical free-surface lattice expansion)"

# Exp 5: Simd4 Single-Phase vs Multiphase Pass A + Pass B overhead at N=16,384
type
  MpSimdCtx[T: SomeFloat] = object
    v0, wSelf, omega, relaxEps: T
    cW, cGradW, invH, h2: T
    px, py, pz: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    invM, lam, dLam, phi: ptr UncheckedArray[T]
    ffMax: int32
    ffCnt, ffSlab: ptr UncheckedArray[int32]

func hsum4[T: SomeFloat](v: Float4[T]): T {.inline.} =
  let a = unpack4(v)
  ((a[0] + a[1]) + (a[2] + a[3]))

proc mpSimdPassA[T: SomeFloat](lo, hi: int; arg: pointer) {.gcsafe.} =
  let c = cast[ptr MpSimdCtx[T]](arg)
  let v0 = c.v0
  let vZero = splat4(T(0))
  let vOne = splat4(T(1))
  let vFour = splat4(T(4))
  let vCW = splat4(c.cW)
  let vCGradW = splat4(c.cGradW)
  let vInvH = splat4(c.invH)
  let vV0 = splat4(v0)
  let maxSlab = int(c.ffMax)
  for i in lo ..< hi:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vXi = splat4(xi); let vYi = splat4(yi); let vZi = splat4(zi)
    var vPhi = vZero
    var vGx = vZero; var vGy = vZero; var vGz = vZero
    var vSumG2 = vZero
    let cnt = int(c.ffCnt[i])
    let base = i * maxSlab
    var k = 0
    while k + 3 < cnt:
      let j0 = int(c.ffSlab[base + k])
      let j1 = int(c.ffSlab[base + k + 1])
      let j2 = int(c.ffSlab[base + k + 2])
      let j3 = int(c.ffSlab[base + k + 3])
      let rx = vXi - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = vYi - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = vZi - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let vInvMj = set4(c.invM[j0], c.invM[j1], c.invM[j2], c.invM[j3])
      let r2 = rx * rx + ry * ry + rz * rz
      let r = sqrt4(r2)
      let q = r * vInvH
      let d = max4(vZero, vOne - q)
      let d2 = d * d
      let d3 = d2 * d
      vPhi = vPhi + vCW * (d2 * d2) * (vOne + vFour * q)
      let gCoef = vCGradW * d3 * vV0
      let gx = rx * gCoef; let gy = ry * gCoef; let gz = rz * gCoef
      vGx = vGx + gx; vGy = vGy + gy; vGz = vGz + gz
      vSumG2 = vSumG2 + vInvMj * (gx * gx + gy * gy + gz * gz)
      k += 4
    var phiI = v0 * (c.wSelf + hsum4(vPhi))
    var gxI = hsum4(vGx); var gyI = hsum4(vGy); var gzI = hsum4(vGz)
    var sumG2 = hsum4(vSumG2)
    while k < cnt:
      let j = int(c.ffSlab[base + k])
      let rx = xi - c.px[j]; let ry = yi - c.py[j]; let rz = zi - c.pz[j]
      let r = sqrt(rx * rx + ry * ry + rz * rz)
      let q = r * c.invH
      let d = max(T(0), T(1) - q)
      let d2 = d * d
      phiI += v0 * c.cW * (d2 * d2) * (T(1) + T(4) * q)
      let gCoef = c.cGradW * d2 * d * v0
      let gx = rx * gCoef; let gy = ry * gCoef; let gz = rz * gCoef
      gxI += gx; gyI += gy; gzI += gz
      sumG2 += c.invM[j] * (gx * gx + gy * gy + gz * gz)
      inc k
    c.phi[i] = phiI
    let cVal = phiI - T(1)
    if cVal <= T(0): c.dLam[i] = T(0)
    else:
      let denom = c.invM[i] * (gxI * gxI + gyI * gyI + gzI * gzI) + sumG2 + c.relaxEps
      let nextLam = min(T(0), c.lam[i] - cVal / denom)
      c.dLam[i] = nextLam - c.lam[i]
      c.lam[i] = nextLam

proc mpSimdPassB[T: SomeFloat](lo, hi: int; arg: pointer) {.gcsafe.} =
  let c = cast[ptr MpSimdCtx[T]](arg)
  let vZero = splat4(T(0))
  let vOne = splat4(T(1))
  let vCGradW = splat4(c.cGradW)
  let vInvH = splat4(c.invH)
  let maxSlab = int(c.ffMax)
  for i in lo ..< hi:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let dli = c.dLam[i]
    let vXi = splat4(xi); let vYi = splat4(yi); let vZi = splat4(zi)
    let vDli = splat4(dli)
    var vDx = vZero; var vDy = vZero; var vDz = vZero
    let cnt = int(c.ffCnt[i])
    let base = i * maxSlab
    var k = 0
    while k + 3 < cnt:
      let j0 = int(c.ffSlab[base + k])
      let j1 = int(c.ffSlab[base + k + 1])
      let j2 = int(c.ffSlab[base + k + 2])
      let j3 = int(c.ffSlab[base + k + 3])
      let rx = vXi - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = vYi - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = vZi - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let vDlj = set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let d = max4(vZero, vOne - r * vInvH)
      let coef = (vDli + vDlj) * (vCGradW * d * d * d)
      vDx = vDx + rx * coef; vDy = vDy + ry * coef; vDz = vDz + rz * coef
      k += 4
    var dxI = hsum4(vDx); var dyI = hsum4(vDy); var dzI = hsum4(vDz)
    while k < cnt:
      let j = int(c.ffSlab[base + k])
      let rx = xi - c.px[j]; let ry = yi - c.py[j]; let rz = zi - c.pz[j]
      let r = sqrt(rx * rx + ry * ry + rz * rz)
      let d = max(T(0), T(1) - r * c.invH)
      let coef = (dli + c.dLam[j]) * (c.cGradW * d * d * d)
      dxI += rx * coef; dyI += ry * coef; dzI += rz * coef
      inc k
    let sc = c.omega * c.invM[i] * c.v0
    c.dpx[i] = dxI * sc; c.dpy[i] = dyI * sc; c.dpz[i] = dzI * sc

proc runExp5[T: SomeFloat](label: string) =
  echo &"\n=== EXP 5 ({label}): Multiphase Simd4 Pass A+B Benchmark (N=16,384, 6 iters) ==="
  let dx = T(0.05)
  var cfg = defaultPbfConfig[T](dx)
  cfg.substeps = 1; cfg.iterations = 6; cfg.useSlabSimd = true
  var f = initPbfFluid[T](cfg)
  for ix in 0 ..< 32:
    for iy in 0 ..< 16:
      for iz in 0 ..< 32:
        f.addFluidParticle(vec3(T(ix)*dx, T(iy)*dx, T(iz)*dx))
  # Build ContigSlab once via 1 step
  f.step(T(1.0 / 120.0))
  let nf = f.pos.len
  var invM = newSeq[T](nf)
  for i in 0 ..< nf:
    let rho = if i < nf div 2: T(1000.0) else: T(2000.0)
    invM[i] = T(1) / (rho * dx * dx * dx)

  var ctx = MpSimdCtx[T](
    v0: dx * dx * dx, wSelf: f.kernel.wZero, omega: T(0.50),
    relaxEps: when T is float32: T(1e-6) else: T(1e-12),
    cW: f.kernel.cW, cGradW: f.kernel.cGradW, invH: f.kernel.invH, h2: f.kernel.h2,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
    dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
    dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
    invM: cast[ptr UncheckedArray[T]](addr invM[0]),
    lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
    dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
    phi: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    ffMax: f.scratch.ffSlab.maxSlab,
    ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
    ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
  )

  for nt in [1, 8]:
    var pool = initForkJoinPool(nt)
    # Warmup
    for i in 0 ..< nf: f.scratch.lam[i] = T(0)
    pool.parallelFor(nf, 64, mpSimdPassA[T], addr ctx)
    pool.parallelFor(nf, 64, mpSimdPassB[T], addr ctx)
    let t0 = getMonoTime()
    const reps = 10
    for _ in 0 ..< reps:
      for i in 0 ..< nf: f.scratch.lam[i] = T(0)
      for _ in 0 ..< 6:
        pool.parallelFor(nf, 64, mpSimdPassA[T], addr ctx)
        pool.parallelFor(nf, 64, mpSimdPassB[T], addr ctx)
    let ms = float64((getMonoTime() - t0).inNanoseconds) / (1e6 * float64(reps))
    # Hash output for determinism check
    var h = initStateHasher()
    for i in 0 ..< nf:
      h.update(f.scratch.dpX[i]); h.update(f.scratch.dpY[i]); h.update(f.scratch.dpZ[i])
    echo &"  T={nt}: 6x(PassA+PassB) = {ms:.3f} ms | hash={h.finish():016x}"
    pool.shutdown()

when isMainModule:
  runExp1b()
  runExp2b()
  runExp5[float32]("float32")
  runExp5[float64]("float64")
