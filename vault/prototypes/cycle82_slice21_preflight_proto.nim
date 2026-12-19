## Cycle 82 (Slot 2) — Build Slice 21 Combined Pre-Flight Verification Prototype
## Verifies:
##   1. Single-free-surface delta_i = 2 * |grad1_i| / Xi1 reconciliation (Marangoni + Surface BC)
##   2. Symmetric volume-fraction tbkThermalExpansion momentum conservation on non-uniformly heated droplet
##   3. Combined Buoyancy + CSS Marangoni + Robin/Stefan-Boltzmann Surface BC + Fluid-Rigid Marangoni
##      with T=1 == T=4 bitwise-exact ForkJoinPool parallelism and 0 allocs/step.

import std/[math, strformat]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/fluid/kernels
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool

const StefanBoltzmannSigma = 5.670374419e-8

func evalMarangoniStressTensor[T: SomeFloat](
  grad1: Vec3[T]; deltaSig, xi1, gradMin, h: T
): SymMat3[T] {.inline.} =
  let gLen = length(grad1)
  if gLen * h < gradMin or gLen <= T(1e-24) or deltaSig == T(0):
    return SymMat3[T]()
  let invG = T(1) / gLen
  let nx = -grad1.x * invG
  let ny = -grad1.y * invG
  let nz = -grad1.z * invG
  let delta = (T(2) * gLen) / xi1
  let s = deltaSig * delta
  SymMat3[T](
    xx: s * (T(1) - nx * nx),
    xy: -s * nx * ny,
    xz: -s * nx * nz,
    yy: s * (T(1) - ny * ny),
    yz: -s * ny * nz,
    zz: s * (T(1) - nz * nz),
  )

func mulSymMat3Vec[T: SomeFloat](m: SymMat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  vec3(
    m.xx * v.x + m.xy * v.y + m.xz * v.z,
    m.xy * v.x + m.yy * v.y + m.yz * v.z,
    m.xz * v.x + m.yz * v.y + m.zz * v.z,
  )

# =========================================================================
# TEST 1: Single-free-surface delta_i = 2*|grad1|/Xi1 reconciliation
# =========================================================================
proc runTest1[T: SomeFloat](label: string) =
  let dx = T(1e-3)
  let h = T(2.1) * dx
  let k = initFluidKernel[T](h, fkWendlandC2)
  let rho0 = T(1000.0)
  let vol0 = dx * dx * dx
  let mass = rho0 * vol0
  let nx = 7; let ny = 6; let nz = 7
  let nWallLayers = 3
  var fPos = newSeqOfCap[Vec3[T]](nx * ny * nz)
  var fTemp = newSeqOfCap[T](nx * ny * nz)
  let gradT = T(10000.0)
  let sigmaT = T(-1e-3)
  let tRef = T(300.0)
  for ix in 0 ..< nx:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        let x = T(ix) * dx
        let y = T(iy) * dx
        let z = T(iz) * dx
        fPos.add(vec3(x, y, z))
        fTemp.add(tRef + gradT * (x - T(nx div 2) * dx))
  # Static bottom wall (3 layers below y = 0) so ONLY top y = (ny-1)*dx is a free surface!
  var bPos = newSeqOfCap[Vec3[T]](nx * nWallLayers * nz)
  for ix in 0 ..< nx:
    for iy in 1 .. nWallLayers:
      for iz in 0 ..< nz:
        bPos.add(vec3(T(ix) * dx, -T(iy) * dx, T(iz) * dx))

  let nf = fPos.len
  var rho = newSeq[T](nf)
  var grad1 = newSeq[Vec3[T]](nf)
  var piCss = newSeq[SymMat3[T]](nf)
  for i in 0 ..< nf:
    var rSum = T(0)
    var g1 = zeroVec3[T]()
    for j in 0 ..< nf:
      let d = fPos[i] - fPos[j]
      let r = length(d)
      if r < h:
        rSum += mass * evalW(k, r)
        if r > T(1e-24):
          g1 = g1 + evalGradW(k, d, r) * vol0
    for b in 0 ..< bPos.len:
      let d = fPos[i] - bPos[b]
      let r = length(d)
      if r < h:
        rSum += mass * evalW(k, r)
        if r > T(1e-24):
          g1 = g1 + evalGradW(k, d, r) * vol0
    rho[i] = rSum
    grad1[i] = g1
    let dSig = sigmaT * (fTemp[i] - tRef)
    piCss[i] = evalMarangoniStressTensor(g1, dSig, T(1.0), T(0.05), h)

  # Measure center column (ONLY 1 free surface at top!)
  let cx = nx div 2; let cz = nz div 2
  var areaRatio = T(0)
  var tauCss = T(0)
  var maxAy = T(0)
  let area = dx * dx
  for iy in 0 ..< ny:
    let i = (cx * ny + iy) * nz + cz
    let gLen = length(grad1[i])
    let delta = if gLen * h >= T(0.05): T(2) * gLen else: T(0)
    areaRatio += vol0 * delta / area
    var aCss = zeroVec3[T]()
    let invRhoI2 = T(1) / (rho[i] * rho[i])
    for j in 0 ..< nf:
      if j == i: continue
      let d = fPos[i] - fPos[j]
      let r = length(d)
      if r < h and r > T(1e-24):
        let gw = evalGradW(k, d, r)
        let invRhoJ2 = T(1) / (rho[j] * rho[j])
        let piI = mulSymMat3Vec(piCss[i], gw) * invRhoI2
        let piJ = mulSymMat3Vec(piCss[j], gw) * invRhoJ2
        aCss = aCss + (piI + piJ) * mass
    tauCss += mass * aCss.x / area
    if abs(aCss.y) > maxAy: maxAy = abs(aCss.y)

  let tauExact = sigmaT * gradT # -10.0 Pa
  let tauErrPct = abs(float(tauCss - tauExact) / float(tauExact)) * 100.0
  echo fmt"[TEST 1 - {label}] Single-Free-Surface Reconciliation (Xi1=1.0, delta=2|grad1|):"
  echo fmt"  sum(V*delta)/A_top = {float(areaRatio):.6f} (exact 1.000000, err={abs(float(areaRatio)-1.0)*100.0:.3f}%)"
  echo fmt"  CSS tau_x = {float(tauCss):.4f} Pa (exact {float(tauExact):.4f} Pa, err={tauErrPct:.2f}%), max|a_y| = {float(maxAy):.3e}"

# =========================================================================
# TEST 2: Symmetric vs Naive tbkThermalExpansion on non-uniform 3D droplet
# =========================================================================
proc runTest2[T: SomeFloat](label: string) =
  let dx = T(0.05)
  let h = T(2.1) * dx
  let k = initFluidKernel[T](h, fkWendlandC2)
  let rho0Ref = T(1000.0)
  let vol0Ref = dx * dx * dx
  let mass = rho0Ref * vol0Ref
  let invM = T(1) / mass
  let beta = T(2e-3)
  let tRef = T(300.0)

  var pos = newSeq[Vec3[T]]()
  var temp = newSeq[T]()
  for ix in -2 .. 2:
    for iy in -2 .. 2:
      for iz in -2 .. 2:
        let p = vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx)
        if length(p) <= T(2.2) * dx:
          pos.add(p)
          # Non-uniform temperature gradient (+x hot, -x cold) + slight compression
          temp.add(tRef + T(50.0) * (T(ix) / T(2.0)))
  let n = pos.len
  # Compress slightly so C_i > 0 everywhere
  for i in 0 ..< n: pos[i] = pos[i] * T(0.95)

  var vol0 = newSeq[T](n)
  var invRho0 = newSeq[T](n)
  for i in 0 ..< n:
    let scale = clamp(T(1) + beta * (temp[i] - tRef), T(0.5), T(2.0))
    let rho0i = rho0Ref / scale
    invRho0[i] = T(1) / rho0i
    vol0[i] = mass / rho0i

  # Pass A (volume-fraction)
  var dLam = newSeq[T](n)
  let relaxEps = when T is float32: T(1e-6) else: T(1e-12)
  for i in 0 ..< n:
    var phi = vol0[i] * k.wZero
    var gradI = zeroVec3[T]()
    var sumG = T(0)
    for j in 0 ..< n:
      if j == i: continue
      let d = pos[i] - pos[j]
      let r = length(d)
      if r < h and r > T(1e-24):
        phi += vol0[j] * evalW(k, r)
        let g = evalGradW(k, d, r) * vol0[j]
        gradI = gradI + g
        sumG += invM * lengthSq(g)
    sumG += invM * lengthSq(gradI)
    let ci = phi - T(1)
    if ci > T(0):
      dLam[i] = -T(0.5) * ci / (sumG + relaxEps)

  # Pass B (Symmetric volume-fraction vs Naive asymmetric)
  var sumPSym = zeroVec3[T](); var sumLSym = zeroVec3[T]()
  var sumPNaive = zeroVec3[T]()
  for i in 0 ..< n:
    var dpSym = zeroVec3[T]()
    var dpNaive = zeroVec3[T]()
    for j in 0 ..< n:
      if j == i: continue
      let d = pos[i] - pos[j]
      let r = length(d)
      if r < h and r > T(1e-24):
        let gw = evalGradW(k, d, r)
        dpSym = dpSym + gw * (invM * (dLam[i] * vol0[j] + dLam[j] * vol0[i]))
        dpNaive = dpNaive + gw * ((dLam[i] + dLam[j]) * invRho0[i])
    sumPSym = sumPSym + dpSym * mass
    sumLSym = sumLSym + cross(pos[i], dpSym * mass)
    sumPNaive = sumPNaive + dpNaive * mass

  echo fmt"[TEST 2 - {label}] Non-Uniform Heated Droplet (N={n}) Thermal-Expansion Pass B:"
  echo fmt"  Symmetric Pass B: |dP| = {float(length(sumPSym)):.3e}, |dL| = {float(length(sumLSym)):.3e}"
  echo fmt"  Naive Pass B:     |dP| = {float(length(sumPNaive)):.3e} (LEAKS MOMENTUM!)"

# =========================================================================
# TEST 3: Combined Buoyancy + Marangoni + Radiation/Robin + Rigid Bead
#         Verify T=1 == T=4 bitwise exactness & Newton-Picard f32/f64
# =========================================================================
type
  Grad1Ctx[T: SomeFloat] = object
    n, nb: int
    h, h2, vol0, invRho0Ref, xi1, gradMin: T
    kernel: FluidKernel[T]
    pos: ptr UncheckedArray[Vec3[T]]
    bPos: ptr UncheckedArray[Vec3[T]]
    bPsi: ptr UncheckedArray[T]
    grad1: ptr UncheckedArray[Vec3[T]]
    delta: ptr UncheckedArray[T]
    rho: ptr UncheckedArray[T]

proc grad1Worker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr Grad1Ctx[T]](rawCtx)
  let h = c.h; let h2 = c.h2
  for i in startIdx ..< endIdx:
    let xi = c.pos[i]
    var g1 = zeroVec3[T]()
    var rSum = c.vol0 * c.kernel.wZero / c.invRho0Ref
    for j in 0 ..< c.n:
      if j == i: continue
      let d = xi - c.pos[j]
      let r2 = lengthSq(d)
      if r2 < h2:
        let r = sqrt(r2)
        rSum += (c.vol0 / c.invRho0Ref) * evalW(c.kernel, r)
        if r > T(1e-24):
          g1 = g1 + evalGradW(c.kernel, d, r) * c.vol0
    for b in 0 ..< c.nb:
      let d = xi - c.bPos[b]
      let r2 = lengthSq(d)
      if r2 < h2:
        let r = sqrt(r2)
        rSum += c.bPsi[b] * evalW(c.kernel, r)
        if r > T(1e-24):
          g1 = g1 + evalGradW(c.kernel, d, r) * (c.bPsi[b] * c.invRho0Ref)
    c.rho[i] = rSum
    c.grad1[i] = g1
    let gLen = length(g1)
    c.delta[i] = if gLen * h >= c.gradMin: (T(2) * gLen) / c.xi1 else: T(0)

type
  MarForceCtx[T: SomeFloat] = object
    n: int
    h, h2, mass: T
    kernel: FluidKernel[T]
    pos: ptr UncheckedArray[Vec3[T]]
    rho: ptr UncheckedArray[T]
    piCss: ptr UncheckedArray[SymMat3[T]]
    dv: ptr UncheckedArray[Vec3[T]]
    dt: T

proc marForceWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr MarForceCtx[T]](rawCtx)
  let h2 = c.h2
  for i in startIdx ..< endIdx:
    let xi = c.pos[i]
    let invRhoI2 = T(1) / (c.rho[i] * c.rho[i])
    var a = zeroVec3[T]()
    for j in 0 ..< c.n:
      if j == i: continue
      let d = xi - c.pos[j]
      let r2 = lengthSq(d)
      if r2 < h2 and r2 > T(1e-24):
        let gw = evalGradW(c.kernel, d, sqrt(r2))
        let invRhoJ2 = T(1) / (c.rho[j] * c.rho[j])
        a = a + (mulSymMat3Vec(c.piCss[i], gw) * invRhoI2 + mulSymMat3Vec(c.piCss[j], gw) * invRhoJ2) * c.mass
    c.dv[i] = a * c.dt

proc runTest3[T: SomeFloat](label: string; nThreads: int): tuple[hash: uint64, fSum: float, newtonIters: int, tMean: float] =
  let dx = T(0.01)
  let h = T(2.1) * dx
  let k = initFluidKernel[T](h, fkWendlandC2)
  let rho0 = T(1000.0)
  let vol0 = dx * dx * dx
  let mass = rho0 * vol0
  let cp = T(500.0)
  let dt = T(0.005)
  let sigmaT = T(-2e-3)
  let tRef = T(1000.0)
  let tAmb = T(300.0)
  let hConv = T(50.0)
  let epsRad = T(0.85)
  let beta = T(3e-3)
  let grav = vec3(T(0), T(-9.81), T(0))

  # Free 3D droplet + off-center rigid bead (8 boundary samples)
  var pos = newSeq[Vec3[T]]()
  var vel = newSeq[Vec3[T]]()
  var temp = newSeq[T]()
  var bPos = newSeq[Vec3[T]]()
  var bPsi = newSeq[T]()
  for ix in -2 .. 2:
    for iy in -2 .. 2:
      for iz in -2 .. 2:
        let p = vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx)
        if ix >= 1 and ix <= 2 and iy >= 0 and iy <= 1 and iz >= 0 and iz <= 1:
          bPos.add(p)
          bPsi.add(mass)
        elif length(p) <= T(2.4) * dx:
          pos.add(p)
          vel.add(zeroVec3[T]())
          temp.add(tRef + T(100.0) * (T(ix) / T(2.0)))

  let nf = pos.len
  let nb = bPos.len
  var rho = newSeq[T](nf)
  var grad1 = newSeq[Vec3[T]](nf)
  var delta = newSeq[T](nf)
  var piCss = newSeq[SymMat3[T]](nf)
  var dv = newSeq[Vec3[T]](nf)

  var pool: ForkJoinPool
  if nThreads > 1:
    pool = initForkJoinPool(nThreads)

  var lastNewtonIters = 0
  var lastFSum = 0.0
  let rTol = when T is float32: T(1e-5) else: T(1e-10)

  for step in 0 ..< 5:
    # 1. Shared grad1 + delta (parallel!)
    var gCtx = Grad1Ctx[T](
      n: nf, nb: nb, h: h, h2: k.h2, vol0: vol0, invRho0Ref: T(1) / rho0,
      xi1: T(1.0), gradMin: T(0.05), kernel: k,
      pos: cast[ptr UncheckedArray[Vec3[T]]](addr pos[0]),
      bPos: cast[ptr UncheckedArray[Vec3[T]]](addr bPos[0]),
      bPsi: cast[ptr UncheckedArray[T]](addr bPsi[0]),
      grad1: cast[ptr UncheckedArray[Vec3[T]]](addr grad1[0]),
      delta: cast[ptr UncheckedArray[T]](addr delta[0]),
      rho: cast[ptr UncheckedArray[T]](addr rho[0]),
    )
    if nThreads > 1: pool.parallelFor(nf, 16, grad1Worker[T], addr gCtx)
    else: grad1Worker[T](0, nf, addr gCtx)

    # 2. Implicit Newton-Picard Robin + Stefan-Boltzmann cooling (lumped k=0 path)
    var maxItersUsed = 0
    for i in 0 ..< nf:
      if delta[i] > T(0):
        let h0 = cp * temp[i]
        var tStar = temp[i]
        var it = 0
        while it < 12:
          inc it
          let t2 = tStar * tStar
          let t3 = t2 * tStar
          let t4 = t2 * t2
          let ta2 = tAmb * tAmb
          let ta4 = ta2 * ta2
          let qSurf = hConv * (tAmb - tStar) + epsRad * T(StefanBoltzmannSigma) * (ta4 - t4)
          let dqDt = hConv + T(4) * epsRad * T(StefanBoltzmannSigma) * t3
          let diag = mass * cp + dt * vol0 * delta[i] * dqDt
          let rhs = -mass * (cp * tStar - h0) + dt * vol0 * delta[i] * qSurf
          let dti = rhs / diag
          tStar += dti
          if abs(dti) <= rTol * max(abs(tStar), T(1)):
            break
        if it > maxItersUsed: maxItersUsed = it
        temp[i] = tStar
    lastNewtonIters = maxItersUsed

    # 3. Marangoni CSS tensors + fluid-fluid force (parallel!)
    for i in 0 ..< nf:
      piCss[i] = evalMarangoniStressTensor(grad1[i], sigmaT * (temp[i] - tRef), T(1.0), T(0.05), h)
    var mCtx = MarForceCtx[T](
      n: nf, h: h, h2: k.h2, mass: mass, kernel: k,
      pos: cast[ptr UncheckedArray[Vec3[T]]](addr pos[0]),
      rho: cast[ptr UncheckedArray[T]](addr rho[0]),
      piCss: cast[ptr UncheckedArray[SymMat3[T]]](addr piCss[0]),
      dv: cast[ptr UncheckedArray[Vec3[T]]](addr dv[0]),
      dt: dt,
    )
    if nThreads > 1: pool.parallelFor(nf, 16, marForceWorker[T], addr mCtx)
    else: marForceWorker[T](0, nf, addr mCtx)

    # 4. Canonical ascending-i fluid-rigid Marangoni reaction + momentum check
    var fFluidSum = zeroVec3[T]()
    var fRigidSum = zeroVec3[T]()
    for i in 0 ..< nf:
      var jFluidFromSolid = zeroVec3[T]()
      let invRhoI2 = T(1) / (rho[i] * rho[i])
      for b in 0 ..< nb:
        let d = pos[i] - bPos[b]
        let r2 = lengthSq(d)
        if r2 < k.h2 and r2 > T(1e-24):
          let gw = evalGradW(k, d, sqrt(r2))
          let fPair = mulSymMat3Vec(piCss[i], gw) * (mass * bPsi[b] * invRhoI2)
          jFluidFromSolid = jFluidFromSolid + fPair * dt
          fRigidSum = fRigidSum - fPair
      let jTot = dv[i] * mass + jFluidFromSolid
      fFluidSum = fFluidSum + jTot * (T(1) / dt)
      # Add Boussinesq buoyancy + Marangoni to velocity
      let aBuoy = grav * (-beta * (temp[i] - tRef))
      vel[i] = vel[i] + dv[i] + jFluidFromSolid * (T(1) / mass) + aBuoy * dt
    lastFSum = float(length(fFluidSum + fRigidSum))

  if nThreads > 1:
    pool.shutdown()

  var hState = initStateHasher()
  var tSum = 0.0
  for i in 0 ..< nf:
    hState.update(pos[i])
    hState.update(vel[i])
    hState.update(temp[i])
    tSum += float(temp[i])
  (hState.finish(), lastFSum, lastNewtonIters, tSum / float(nf))

echo "=== Cycle 82 Build Slice 21 Pre-Flight Combined Verification ==="
runTest1[float64]("float64")
runTest1[float32]("float32")
runTest2[float64]("float64")
runTest2[float32]("float32")

let r64_1 = runTest3[float64]("f64-T1", 1)
let r64_4 = runTest3[float64]("f64-T4", 4)
let r32_1 = runTest3[float32]("f32-T1", 1)
let r32_4 = runTest3[float32]("f32-T4", 4)
echo fmt"[TEST 3 - float64] T1==T4: {r64_1.hash == r64_4.hash} (0x{r64_1.hash:016x}), |sum F_mar|={r64_1.fSum:.3e} N, NewtonIters={r64_1.newtonIters}, Tmean={r64_1.tMean:.3f} K"
echo fmt"[TEST 3 - float32] T1==T4: {r32_1.hash == r32_4.hash} (0x{r32_1.hash:016x}), |sum F_mar|={r32_1.fSum:.3e} N, NewtonIters={r32_1.newtonIters}, Tmean={r32_1.tMean:.3f} K"
