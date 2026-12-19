## Cycle 80 (Slot 0) Research Prototype:
## Empirical verification of Thermal Buoyancy (Boussinesq & Variable-Density Thermal Expansion)
## and Marangoni Thermocapillary Surface Flow (CSF vs Conservative CSS vs Akinci-Temp)
## in 3D XPBD-PBF Fluids.

import std/[math, strformat, times]
import ../../src/nim_physics/math/[vec3, mat3]
func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)
import ../../src/nim_physics/fluid/[kernels, pbf_solver, rheology]

# ---------------------------------------------------------------------------
# Helpers: 3x3 Tikhonov-regularized inverse for SPH renormalization tensor L_i
# ---------------------------------------------------------------------------
func invMat3Regularized[T: SomeFloat](m: Mat3[T]; regEps: T): Mat3[T] =
  ## Computes (M + regEps * I)^{-1} using exact adjugate/det; falls back to I
  ## if severely rank-deficient (e.g. isolated particle).
  let a00 = m.cols[0].x + regEps; let a01 = m.cols[1].x;          let a02 = m.cols[2].x
  let a10 = m.cols[0].y;          let a11 = m.cols[1].y + regEps; let a12 = m.cols[2].y
  let a20 = m.cols[0].z;          let a21 = m.cols[1].z;          let a22 = m.cols[2].z + regEps

  let c00 = a11 * a22 - a12 * a21
  let c01 = -(a10 * a22 - a12 * a20)
  let c02 = a10 * a21 - a11 * a20
  let det = a00 * c00 + a01 * c01 + a02 * c02
  if abs(det) <= regEps * regEps * regEps:
    return Mat3[T](cols: [v3[T](T(1), T(0), T(0)), v3[T](T(0), T(1), T(0)), v3[T](T(0), T(0), T(1))])
  let invDet = T(1) / det
  let c10 = -(a01 * a22 - a02 * a21)
  let c11 = a00 * a22 - a02 * a20
  let c12 = -(a00 * a21 - a01 * a20)
  let c20 = a01 * a12 - a02 * a11
  let c21 = -(a00 * a12 - a02 * a10)
  let c22 = a00 * a11 - a01 * a10
  # Inverse is transpose(cofactor) / det -> column j of inv is row j of cofactor / det
  Mat3[T](cols: [
    v3[T](c00 * invDet, c01 * invDet, c02 * invDet),
    v3[T](c10 * invDet, c11 * invDet, c12 * invDet),
    v3[T](c20 * invDet, c21 * invDet, c22 * invDet),
  ])

func outerVec3[T: SomeFloat](a, b: Vec3[T]): Mat3[T] {.inline.} =
  # M_{pq} = a_p * b_q => col q is a * b_q
  Mat3[T](cols: [a * b.x, a * b.y, a * b.z])

func addMat3[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [a.cols[0] + b.cols[0], a.cols[1] + b.cols[1], a.cols[2] + b.cols[2]])

func scaleMat3[T: SomeFloat](m: Mat3[T]; s: T): Mat3[T] {.inline.} =
  Mat3[T](cols: [m.cols[0] * s, m.cols[1] * s, m.cols[2] * s])

func projectorMat3[T: SomeFloat](n: Vec3[T]): Mat3[T] {.inline.} =
  ## Tangent projector P = I - n * n^T
  Mat3[T](cols: [
    v3[T](T(1) - n.x * n.x, -n.y * n.x,          -n.z * n.x),
    v3[T](-n.x * n.y,        T(1) - n.y * n.y,   -n.z * n.y),
    v3[T](-n.x * n.z,       -n.y * n.z,           T(1) - n.z * n.z),
  ])

# ---------------------------------------------------------------------------
# Experiment 1: Half-space delta_i normalization & Flat-Surface Marangoni
# ---------------------------------------------------------------------------
proc runExp1[T: SomeFloat](label: string) =
  echo "=== EXP 1: Surface Delta Normalization & Flat-Surface Marangoni (" & label & ") ==="
  let dx = T(0.001) # 1 mm spacing
  let rho0 = T(1000.0)
  let mass = rho0 * dx * dx * dx
  let nx = 11
  let ny = 8   # y in [-7*dx, 0]
  let nz = 11

  # Measure discrete half-space integral sum_{y<=0} |grad 1(y)| * dx
  for kind in [fkWendlandC2, fkCubicSpline, fkPoly6Spiky]:
    var line = fmt"  {kind}: "
    for ratio in [1.8, 2.0, 2.1, 2.4, 2.8]:
      let h = T(ratio) * dx
      let k = initFluidKernel[T](h, kind)
      # Center column (ix = nx div 2, iz = nz div 2), all iy in 0..<ny
      let cx = nx div 2
      let cz = nz div 2
      var integral = T(0)
      for iy in 0..<ny:
        let pi = v3[T](T(cx) * dx, T(iy - (ny - 1)) * dx, T(cz) * dx)
        var grad1 = zeroVec3[T]()
        var rhoI = T(0)
        for jx in 0..<nx:
          for jy in 0..<ny:
            for jz in 0..<nz:
              let pj = v3[T](T(jx) * dx, T(jy - (ny - 1)) * dx, T(jz) * dx)
              let rVec = pi - pj
              let r = length(rVec)
              if r < h:
                rhoI += mass * evalW(k, r)
                grad1 = grad1 + evalGradW(k, rVec, r) * (mass / rho0)
        integral += length(grad1) * dx
      let xi1 = T(1) / integral
      line &= fmt"h/dx={ratio:.1f}->Xi1={float(xi1):.4f}  "
    echo line

  # Now test Flat-Surface Marangoni traction with fkWendlandC2, h = 2.1 * dx
  let h = T(2.1) * dx
  let k = initFluidKernel[T](h, fkWendlandC2)
  # Bierwisch 2021 §3.7: G = 100 K / 0.01 m = 10000 K/m, sigma_T = -1e-3 N/(m*K)
  # Exact tangential traction: tau_x = sigma_T * G = -10.0 Pa (pulls hot +x toward cold -x)
  let gradTExact = T(10000.0)
  let sigmaT = T(-1.0e-3)
  let tRef = T(300.0)
  let tauExact = sigmaT * gradTExact # -10.0 Pa

  let n = nx * ny * nz
  var pos = newSeq[Vec3[T]](n)
  var temp = newSeq[T](n)
  var rho = newSeq[T](n)
  var grad1 = newSeq[Vec3[T]](n)
  var normal = newSeq[Vec3[T]](n)
  var delta = newSeq[T](n)
  var lInv = newSeq[Mat3[T]](n)
  var idx = 0
  for ix in 0..<nx:
    for iy in 0..<ny:
      for iz in 0..<nz:
        let x = T(ix) * dx
        let y = T(iy - (ny - 1)) * dx
        let z = T(iz) * dx
        pos[idx] = v3[T](x, y, z)
        temp[idx] = tRef + gradTExact * x
        inc idx

  # Pass 1: density, grad1, L^{-1}
  for i in 0..<n:
    var rSum = T(0)
    var g1 = zeroVec3[T]()
    var accL = zeroMat3[T]()
    for j in 0..<n:
      let rVec = pos[i] - pos[j]
      let r = length(rVec)
      if r < h:
        let w = evalW(k, r)
        rSum += mass * w
        let gw = evalGradW(k, rVec, r)
        let vj = mass / rho0
        g1 = g1 + gw * vj
        # L_i^{-1} = sum_j (m_j/rho_j) gradW_ij outer (x_j - x_i) = sum_j vj * gw outer (-rVec)
        accL = addMat3(accL, outerVec3(gw * vj, -rVec))
    rho[i] = rSum
    grad1[i] = g1
    lInv[i] = accL

  # Measure center column Xi1
  let cx = nx div 2
  let cz = nz div 2
  var colInt = T(0)
  for iy in 0..<ny:
    let i = (cx * ny + iy) * nz + cz
    colInt += length(grad1[i]) * dx
  let xi1Exact = T(1) / colInt

  for i in 0..<n:
    let gLen = length(grad1[i])
    delta[i] = xi1Exact * gLen
    if gLen > T(1e-6) / h:
      # grad1 points into the fluid (-y) since grad_i W_{ij} = W'(r) (x_i - x_j)/r and W'<0,
      # so grad1 = sum W'(r) (x_i - x_j)/r points from i toward neighbors (-y).
      # Outward normal = -grad1 / |grad1| (+y).
      normal[i] = -grad1[i] * (T(1) / gLen)
    else:
      normal[i] = zeroVec3[T]()

  # Pass 2: Evaluate M1 (CSF with corrected gradT), M1-uncorr (CSF with raw gradT), M2 (CSS)
  var tauM1 = T(0); var maxNormM1 = T(0)
  var tauM1Raw = T(0); var maxNormM1Raw = T(0)
  var tauM2 = T(0); var maxNormM2 = T(0)
  var tauM2Rho0 = T(0); var maxNormM2Rho0 = T(0)

  # Precompute Pi_i for M2 (CSS)
  var piCss = newSeq[Mat3[T]](n)
  for i in 0..<n:
    let dSig = sigmaT * (temp[i] - tRef)
    let pMat = projectorMat3(normal[i])
    piCss[i] = scaleMat3(pMat, dSig * delta[i])

  for iy in 0..<ny:
    let i = (cx * ny + iy) * nz + cz
    let lMat = invMat3Regularized(lInv[i], T(1e-3))
    var gTCorr = zeroVec3[T]()
    var gTRaw = zeroVec3[T]()
    var aCss = zeroVec3[T]()
    var aCssRho0 = zeroVec3[T]()
    for j in 0..<n:
      let rVec = pos[i] - pos[j]
      let r = length(rVec)
      if r < h:
        let gw = evalGradW(k, rVec, r)
        let vj = mass / rho0
        let dT = temp[j] - temp[i]
        gTRaw = gTRaw + gw * (vj * dT)
        gTCorr = gTCorr + (lMat * gw) * (vj * dT)
        # CSS: a_i = + sum_j m_j (Pi_i / rho_i^2 + Pi_j / rho_j^2) gradW_ij
        let termI = piCss[i] * gw
        let termJ = piCss[j] * gw
        aCss = aCss + (termI * (mass / (rho[i] * rho[i])) + termJ * (mass / (rho[j] * rho[j])))
        aCssRho0 = aCssRho0 + (termI + termJ) * (mass / (rho0 * rho0))

    let nVec = normal[i]
    let gTTangCorr = gTCorr - nVec * dot(gTCorr, nVec)
    let gTTangRaw = gTRaw - nVec * dot(gTRaw, nVec)
    # Using rho0 as volume weight for traction integral: int (rho * a) dy = sum_y (rho_i * a_i * (m/rho_i)/dx^2) = sum (rho0 * a_i * dx)
    let aM1 = gTTangCorr * (delta[i] * sigmaT / rho0)
    let aM1Raw = gTTangRaw * (delta[i] * sigmaT / rho0)

    tauM1 += rho0 * aM1.x * dx
    maxNormM1 = max(maxNormM1, abs(aM1.y))
    tauM1Raw += rho0 * aM1Raw.x * dx
    maxNormM1Raw = max(maxNormM1Raw, abs(aM1Raw.y))
    tauM2 += rho[i] * aCss.x * dx
    maxNormM2 = max(maxNormM2, abs(aCss.y))
    tauM2Rho0 += rho0 * aCssRho0.x * dx
    maxNormM2Rho0 = max(maxNormM2Rho0, abs(aCssRho0.y))

  echo fmt"  Exact tau_x = {float(tauExact):.4f} Pa (Xi1_discrete = {float(xi1Exact):.4f}, continuum = 2.0000)"
  echo fmt"  M1 (CSF + L-corr gradT):  tau_x = {float(tauM1):.4f} Pa (err {abs(float(tauM1-tauExact))/abs(float(tauExact))*100:.2f}%), max|a_y| = {float(maxNormM1):.3e}"
  echo fmt"  M1 (CSF + raw gradT):     tau_x = {float(tauM1Raw):.4f} Pa (err {abs(float(tauM1Raw-tauExact))/abs(float(tauExact))*100:.2f}%), max|a_y| = {float(maxNormM1Raw):.3e}"
  echo fmt"  M2 (CSS rho_i):           tau_x = {float(tauM2):.4f} Pa (err {abs(float(tauM2-tauExact))/abs(float(tauExact))*100:.2f}%), max|a_y| = {float(maxNormM2):.3e}"
  echo fmt"  M2 (CSS rho0):            tau_x = {float(tauM2Rho0):.4f} Pa (err {abs(float(tauM2Rho0-tauExact))/abs(float(tauExact))*100:.2f}%), max|a_y| = {float(maxNormM2Rho0):.3e}"

# ---------------------------------------------------------------------------
# Experiment 2: Free-Floating 3D Droplet Momentum Conservation (CSF vs CSS)
# ---------------------------------------------------------------------------
proc runExp2[T: SomeFloat](label: string) =
  echo "=== EXP 2: 3D Free-Floating Droplet Momentum Conservation (" & label & ") ==="
  let dx = T(0.002)
  let h = T(2.1) * dx
  let k = initFluidKernel[T](h, fkWendlandC2)
  let rho0 = T(1000.0)
  let mass = rho0 * dx * dx * dx
  let radius = T(0.010) # 5 particles radius
  let sigmaT = T(-1.0e-3)
  let gradT = T(5000.0)
  let tRef = T(300.0)
  let xi1 = T(2.0)

  var pos: seq[Vec3[T]] = @[]
  for ix in -5..5:
    for iy in -5..5:
      for iz in -5..5:
        let p = v3[T](T(ix) * dx, T(iy) * dx, T(iz) * dx)
        if length(p) <= radius + T(1e-6):
          pos.add(p)
  let n = pos.len
  var temp = newSeq[T](n)
  var rho = newSeq[T](n)
  var grad1 = newSeq[Vec3[T]](n)
  var normal = newSeq[Vec3[T]](n)
  var delta = newSeq[T](n)
  var lInv = newSeq[Mat3[T]](n)
  for i in 0..<n:
    temp[i] = tRef + gradT * pos[i].x

  for i in 0..<n:
    var rSum = T(0)
    var g1 = zeroVec3[T]()
    var accL = zeroMat3[T]()
    for j in 0..<n:
      let rVec = pos[i] - pos[j]
      let r = length(rVec)
      if r < h:
        rSum += mass * evalW(k, r)
        let gw = evalGradW(k, rVec, r)
        let vj = mass / rho0
        g1 = g1 + gw * vj
        accL = addMat3(accL, outerVec3(gw * vj, -rVec))
    rho[i] = rSum
    grad1[i] = g1
    lInv[i] = accL
    let gLen = length(g1)
    delta[i] = xi1 * gLen
    if gLen > T(1e-6) / h:
      normal[i] = -g1 * (T(1) / gLen)

  var piCss = newSeq[Mat3[T]](n)
  for i in 0..<n:
    let dSig = sigmaT * (temp[i] - tRef)
    piCss[i] = scaleMat3(projectorMat3(normal[i]), dSig * delta[i])

  var sumFCsf = zeroVec3[T]()
  var sumTCsf = zeroVec3[T]()
  var sumFCss = zeroVec3[T]()
  var sumTCss = zeroVec3[T]()
  var maxSurfAxCsf = T(0)
  var maxSurfAxCss = T(0)

  for i in 0..<n:
    let lMat = invMat3Regularized(lInv[i], T(1e-2))
    var gTCorr = zeroVec3[T]()
    var aCss = zeroVec3[T]()
    for j in 0..<n:
      let rVec = pos[i] - pos[j]
      let r = length(rVec)
      if r < h:
        let gw = evalGradW(k, rVec, r)
        let vj = mass / rho0
        gTCorr = gTCorr + (lMat * gw) * (vj * (temp[j] - temp[i]))
        let term = (piCss[i] * gw) * (mass / (rho[i] * rho[i])) +
                   (piCss[j] * gw) * (mass / (rho[j] * rho[j]))
        aCss = aCss + term
    let nVec = normal[i]
    let gTTang = gTCorr - nVec * dot(gTCorr, nVec)
    let aCsf = gTTang * (delta[i] * sigmaT / rho0)

    sumFCsf = sumFCsf + aCsf * mass
    sumTCsf = sumTCsf + cross(pos[i], aCsf * mass)
    sumFCss = sumFCss + aCss * mass
    sumTCss = sumTCss + cross(pos[i], aCss * mass)
    # Check equator surface particle (|x| < 1.5*dx, y > 0.7*R)
    if abs(pos[i].x) < T(1.5) * dx and pos[i].y > T(0.7) * radius:
      if abs(aCsf.x) > abs(maxSurfAxCsf): maxSurfAxCsf = aCsf.x
      if abs(aCss.x) > abs(maxSurfAxCss): maxSurfAxCss = aCss.x

  echo fmt"  Droplet N = {n} particles (R = {float(radius)*1000:.1f} mm):"
  echo fmt"  M1 (CSF): |sum F| = {float(length(sumFCsf)):.3e} N, |sum T| = {float(length(sumTCsf)):.3e} N*m, equator a_x = {float(maxSurfAxCsf):.4f} m/s^2"
  echo fmt"  M2 (CSS): |sum F| = {float(length(sumFCss)):.3e} N, |sum T| = {float(length(sumTCss)):.3e} N*m, equator a_x = {float(maxSurfAxCss):.4f} m/s^2"

# ---------------------------------------------------------------------------
# Experiment 3 & 4: Boussinesq Natural Convection & Stable Stratification
# Using live PbfFluid[T] + Cleary-Monaghan thermal PCG!
# ---------------------------------------------------------------------------
proc runExp3And4[T: SomeFloat](label: string) =
  echo "=== EXP 3 & 4: Thermal Stratification & Differentially-Heated Cavity (" & label & ") ==="
  let dx = T(0.02) # 2 cm
  let nx = 8
  let ny = 8
  let nz = 3
  let lx = T(nx) * dx
  let ly = T(ny) * dx
  let lz = T(nz) * dx
  let rho0 = T(1000.0)
  let gMag = T(9.81)
  let beta = T(5.0e-3) # thermal expansion 1/K
  let tRef = T(300.0)
  let dT = T(20.0)

  # --- EXP 3: Stable stratification (hot top, cold bottom) ---
  block stableStrat:
    var cfg = defaultPbfConfig[T]()
    cfg.particleSpacing = dx
    cfg.supportScale = T(2.1)
    cfg.restDensity = rho0
    cfg.gravity = v3[T](T(0), -gMag, T(0))
    cfg.iterations = 6
    cfg.xsphViscosity = T(0.05)
    cfg.domainMin = v3[T](T(0), T(0), T(0))
    cfg.domainMax = v3[T](lx, ly, lz)
    cfg.enableDomainClamp = true
    cfg.thermal = defaultThermalPhase[T]()
    cfg.thermal.enabled = true
    cfg.thermal.conductivity = T(10.0)
    cfg.thermal.specificHeat = T(1000.0)
    cfg.thermal.tRef = tRef

    var f = initPbfFluid[T](cfg)
    for ix in 0..<nx:
      for iy in 0..<ny:
        for iz in 0..<nz:
          let p = v3[T]((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
          f.addFluidParticle(p, zeroVec3[T]())
          let id = f.pos.len - 1
          let yFrac = p.y / ly
          f.setParticleTemperature(id, tRef + dT * (yFrac - T(0.5)))

    let dt = T(0.005)
    var maxV = T(0)
    for step in 0..<40:
      # Inject Boussinesq buoyancy: a_b = -beta * (T - T_ref) * g
      for i in 0..<f.pos.len:
        let ab = cfg.gravity * (-beta * (f.temp[i] - tRef))
        f.vel[i] = f.vel[i] + ab * dt
      f.step(dt)
      if step >= 20:
        for i in 0..<f.pos.len:
          maxV = max(maxV, length(f.vel[i]))
    echo fmt"  EXP 3 (Stable hot-top/cold-bottom, 40 steps): max|v| = {float(maxV):.4e} m/s"

  # --- EXP 4: Differentially-heated cavity (hot left x=0, cold right x=lx) ---
  block diffCavity:
    var cfg = defaultPbfConfig[T]()
    cfg.particleSpacing = dx
    cfg.supportScale = T(2.1)
    cfg.restDensity = rho0
    cfg.gravity = v3[T](T(0), -gMag, T(0))
    cfg.iterations = 6
    cfg.xsphViscosity = T(0.05)
    cfg.domainMin = v3[T](T(0), T(0), T(0))
    cfg.domainMax = v3[T](lx, ly, lz)
    cfg.enableDomainClamp = true
    cfg.thermal = defaultThermalPhase[T]()
    cfg.thermal.enabled = true
    cfg.thermal.conductivity = T(10.0)
    cfg.thermal.specificHeat = T(1000.0)
    cfg.thermal.tRef = tRef

    var f = initPbfFluid[T](cfg)
    for ix in 0..<nx:
      for iy in 0..<ny:
        for iz in 0..<nz:
          let p = v3[T]((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
          f.addFluidParticle(p, zeroVec3[T]())
          let id = f.pos.len - 1
          let xFrac = p.x / lx
          # Hot left (+dT/2), cold right (-dT/2)
          f.setParticleTemperature(id, tRef + dT * (T(0.5) - xFrac))

    let dt = T(0.005)
    for step in 0..<80:
      # Maintain isothermal left/right wall layers + Boussinesq buoyancy
      for i in 0..<f.pos.len:
        if f.pos[i].x < dx:
          f.setParticleTemperature(i, tRef + dT * T(0.5))
        elif f.pos[i].x > lx - dx:
          f.setParticleTemperature(i, tRef - dT * T(0.5))
        let ab = cfg.gravity * (-beta * (f.temp[i] - tRef))
        f.vel[i] = f.vel[i] + ab * dt
      f.step(dt)

    # Measure clockwise circulation:
    # Left half (hot): avg vy > 0; Right half (cold): avg vy < 0
    # Top half: avg vx > 0; Bottom half: avg vx < 0
    var sumVyLeft = T(0); var nLeft = 0
    var sumVyRight = T(0); var nRight = 0
    var sumVxTop = T(0); var nTop = 0
    var sumVxBot = T(0); var nBot = 0
    var avgOmegaZ = T(0)
    let cx = lx * T(0.5); let cy = ly * T(0.5)
    for i in 0..<f.pos.len:
      let p = f.pos[i]; let v = f.vel[i]
      if p.x < cx: sumVyLeft += v.y; inc nLeft
      else: sumVyRight += v.y; inc nRight
      if p.y > cy: sumVxTop += v.x; inc nTop
      else: sumVxBot += v.x; inc nBot
      # Clockwise angular momentum Lz = (x - cx)*vy - (y - cy)*vx < 0
      avgOmegaZ += (p.x - cx) * v.y - (p.y - cy) * v.x
    echo fmt"  EXP 4 (Diff-heated cavity, 80 steps): vy_hot={float(sumVyLeft)/float(nLeft):+.4f}, vy_cold={float(sumVyRight)/float(nRight):+.4f}, vx_top={float(sumVxTop)/float(nTop):+.4f}, vx_bot={float(sumVxBot)/float(nBot):+.4f}, Lz_mean={float(avgOmegaZ)/float(f.pos.len):+.4e}"

when isMainModule:
  runExp1[float64]("float64")
  runExp1[float32]("float32")
  runExp2[float64]("float64")
  runExp2[float32]("float32")
  runExp3And4[float64]("float64")
  runExp3And4[float32]("float32")
