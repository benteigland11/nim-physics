## Cycle 80 (Slot 0) Dynamic Verification Prototype:
## EXP 3: Stable thermal stratification with static boundary walls
## EXP 4: Differentially-heated 3D cavity natural convection (Boussinesq + implicit viscosity + thermal PCG)
## EXP 5: Non-Boussinesq volumetric thermal expansion (free-surface column rise dH/H ~= beta * deltaT)
## EXP 6: Free-surface Marangoni thermocapillary basin flow (Conservative CSS)

import std/[math, strformat, strutils]
import ../../src/nim_physics/math/[vec3, mat3]
import ../../src/nim_physics/fluid/[kernels, pbf_solver, rheology]

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func projectorMat3[T: SomeFloat](n: Vec3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    v3[T](T(1) - n.x * n.x, -n.y * n.x,          -n.z * n.x),
    v3[T](-n.x * n.y,        T(1) - n.y * n.y,   -n.z * n.y),
    v3[T](-n.x * n.z,       -n.y * n.z,           T(1) - n.z * n.z),
  ])

func scaleMat3[T: SomeFloat](m: Mat3[T]; s: T): Mat3[T] {.inline.} =
  Mat3[T](cols: [m.cols[0] * s, m.cols[1] * s, m.cols[2] * s])

proc addWallShell[T: SomeFloat](
  f: var PbfFluidSystem[T];
  nx, ny, nz: int;
  dx: T;
  openTop: bool = false;
  layers: int = 2
) =
  var pts: seq[Vec3[T]] = @[]
  let yMax = if openTop: ny - 1 else: ny + layers - 1
  for ix in -layers ..< nx + layers:
    for iy in -layers .. yMax:
      for iz in -layers ..< nz + layers:
        let inside = (ix >= 0 and ix < nx) and (iy >= 0 and iy < ny) and (iz >= 0 and iz < nz)
        if not inside:
          pts.add(v3[T]((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
  f.setStaticBoundaries(pts)

proc runConvectionTests[T: SomeFloat](label: string) =
  echo "=== EXP 3 & 4: Closed Cavity Stratification & Natural Convection (" & label & ") ==="
  let dx = T(0.01) # 1 cm
  let nx = 8; let ny = 8; let nz = 3
  let lx = T(nx) * dx; let ly = T(ny) * dx; let lz = T(nz) * dx
  let rho0 = T(1000.0)
  let gMag = T(9.81)
  let beta = T(5.0e-3) # 1/K
  let tRef = T(300.0)
  let deltaT = T(40.0)     # deltaT = 40 K => beta * deltaT = 0.20, g*beta*deltaT = 1.962 m/s^2
  # Ra = g * beta * deltaT * L^3 / (nu * alpha)
  # L = 0.08 m, L^3 = 5.12e-4 m^3, nu = mu/rho0 = 0.01/1000 = 1e-5, alpha = k/(rho0*cp) = 10/(1000*1000) = 1e-5
  # => Pr = 1.0, Ra = 1.962 * 5.12e-4 / 1e-10 = 1.005e7 (strongly convective!)
  # Use mu = 0.2 Pa*s (nu = 2e-4), k = 200 W/(m*K) (alpha = 2e-4) => Pr = 1.0, Ra = 2.5e4!
  let mu = T(0.2)
  let kCond = T(200.0)
  let cp = T(1000.0)

  for mode in ["EXP 3 (Stable hot-top/cold-bot)", "EXP 4 (Diff-heated hot-left/cold-right)"]:
    var cfg = defaultPbfConfig[T]()
    cfg.particleSpacing = dx
    cfg.supportScale = T(2.1)
    cfg.restDensity = rho0
    cfg.gravity = v3[T](T(0), -gMag, T(0))
    cfg.substeps = 2
    cfg.iterations = 8
    cfg.xsphViscosity = T(0.01)
    cfg.vorticityEps = T(0.0)
    cfg.enableDomainClamp = true
    cfg.domainMin = v3[T](T(0), T(0), T(0))
    cfg.domainMax = v3[T](lx, ly, lz)
    cfg.rheology = defaultRheology[T]()
    cfg.rheology.kind = rkNewtonian
    cfg.rheology.viscosity = mu
    cfg.thermal = defaultThermalPhase[T]()
    cfg.thermal.enabled = true
    cfg.thermal.conductivity = kCond
    cfg.thermal.specificHeat = cp
    cfg.thermal.tRef = tRef

    var f = initPbfFluid[T](cfg)
    f.addWallShell(nx, ny, nz, dx, openTop = false, layers = 2)
    for ix in 0..<nx:
      for iy in 0..<ny:
        for iz in 0..<nz:
          let p = v3[T]((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
          f.addFluidParticle(p, zeroVec3[T]())
          let id = f.pos.len - 1
          if mode.startsWith("EXP 3"):
            let yFrac = p.y / ly
            f.setParticleTemperature(id, tRef + deltaT * (yFrac - T(0.5)))
          else:
            let xFrac = p.x / lx
            f.setParticleTemperature(id, tRef + deltaT * (T(0.5) - xFrac))

    let dt = T(0.005)
    for step in 0..<80:
      for i in 0..<f.pos.len:
        if mode.startsWith("EXP 3"):
          if f.pos[i].y > ly - dx: f.setParticleTemperature(i, tRef + deltaT * T(0.5))
          elif f.pos[i].y < dx:    f.setParticleTemperature(i, tRef - deltaT * T(0.5))
        else:
          if f.pos[i].x < dx:      f.setParticleTemperature(i, tRef + deltaT * T(0.5))
          elif f.pos[i].x > lx - dx: f.setParticleTemperature(i, tRef - deltaT * T(0.5))
        let ab = cfg.gravity * (-beta * (f.temp[i] - tRef))
        f.vel[i] = f.vel[i] + ab * dt
      f.step(dt)

    var maxV = T(0); var rmsV = T(0)
    var sumVyL = T(0); var nL = 0
    var sumVyR = T(0); var nR = 0
    var sumVxT = T(0); var nT = 0
    var sumVxB = T(0); var nB = 0
    var sumLz = T(0)
    let cx = lx * T(0.5); let cy = ly * T(0.5)
    for i in 0..<f.pos.len:
      let p = f.pos[i]; let v = f.vel[i]
      let vm = length(v)
      if vm > maxV: maxV = vm
      rmsV += vm * vm
      if p.x < cx: sumVyL += v.y; inc nL
      else: sumVyR += v.y; inc nR
      if p.y > cy: sumVxT += v.x; inc nT
      else: sumVxB += v.x; inc nB
      sumLz += (p.x - cx) * v.y - (p.y - cy) * v.x
    rmsV = sqrt(rmsV / T(f.pos.len))
    echo fmt"  {mode}:"
    echo fmt"    rms|v|={float(rmsV):.4e} m/s, max|v|={float(maxV):.4e} m/s"
    echo fmt"    vy_left={float(sumVyL)/float(nL):+.4e}, vy_right={float(sumVyR)/float(nR):+.4e}, vx_top={float(sumVxT)/float(nT):+.4e}, vx_bot={float(sumVxB)/float(nB):+.4e}, Lz={float(sumLz)/float(f.pos.len):+.4e}"

proc runMarangoniBasin[T: SomeFloat](label: string) =
  echo "=== EXP 6: Free-Surface Marangoni Basin Flow (Conservative CSS, " & label & ") ==="
  let dx = T(0.002) # 2 mm
  let nx = 10; let ny = 5; let nz = 3
  let lx = T(nx) * dx; let ly = T(ny) * dx; let lz = T(nz) * dx
  let rho0 = T(1000.0)
  let h = T(2.1) * dx
  let kern = initFluidKernel[T](h, fkWendlandC2)
  let sigmaT = T(-2.0e-3) # N/(m*K)
  let tRef = T(300.0)
  let deltaT = T(100.0) # Left=300 K (cold), Right=400 K (hot) => surface flows -x (right to left!)

  var cfg = defaultPbfConfig[T]()
  cfg.particleSpacing = dx
  cfg.supportScale = T(2.1)
  cfg.restDensity = rho0
  cfg.gravity = v3[T](T(0), T(-9.81), T(0))
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.xsphViscosity = T(0.01)
  cfg.vorticityEps = T(0.0)
  cfg.enableDomainClamp = true
  cfg.domainMin = v3[T](T(0), T(0), T(0))
  cfg.domainMax = v3[T](lx, ly * T(2.0), lz)
  cfg.rheology = defaultRheology[T]()
  cfg.rheology.kind = rkNewtonian
  cfg.rheology.viscosity = T(0.02)
  cfg.thermal = defaultThermalPhase[T]()
  cfg.thermal.enabled = true
  cfg.thermal.conductivity = T(10.0)
  cfg.thermal.specificHeat = T(1000.0)
  cfg.thermal.tRef = tRef

  var f = initPbfFluid[T](cfg)
  f.addWallShell(nx, ny, nz, dx, openTop = true, layers = 2)
  for ix in 0..<nx:
    for iy in 0..<ny:
      for iz in 0..<nz:
        let p = v3[T]((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
        f.addFluidParticle(p, zeroVec3[T]())
        let id = f.pos.len - 1
        f.setParticleTemperature(id, tRef + deltaT * (p.x / lx))

  let n = f.pos.len
  let mass = rho0 * dx * dx * dx
  var grad1 = newSeq[Vec3[T]](n)
  var rho = newSeq[T](n)
  var piCss = newSeq[Mat3[T]](n)
  let dt = T(0.002)

  for step in 0..<40:
    # Keep linear temperature gradient on left/right walls
    for i in 0..<n:
      if f.pos[i].x < dx: f.setParticleTemperature(i, tRef)
      elif f.pos[i].x > lx - dx: f.setParticleTemperature(i, tRef + deltaT)
    # Compute surface delta & normal (fluid + static boundary so walls don't look like free surfaces!)
    for i in 0..<n:
      var g1 = zeroVec3[T]()
      var rSum = T(0)
      for j in 0..<n:
        let rVec = f.pos[i] - f.pos[j]
        let r = length(rVec)
        if r < h:
          rSum += mass * evalW(kern, r)
          g1 = g1 + evalGradW(kern, rVec, r) * (mass / rho0)
      for b in 0..<f.staticBoundaryPos.len:
        let rVec = f.pos[i] - f.staticBoundaryPos[b]
        let r = length(rVec)
        if r < h:
          let psi = f.staticBoundaryPsi[b]
          rSum += psi * evalW(kern, r)
          g1 = g1 + evalGradW(kern, rVec, r) * (psi / rho0)
      rho[i] = max(rSum, rho0 * T(0.25))
      grad1[i] = g1
      let gLen = length(g1)
      if gLen > T(0.05) / h:
        let nVec = -g1 * (T(1) / gLen)
        let dSig = sigmaT * (f.temp[i] - (tRef + deltaT * T(0.5)))
        piCss[i] = scaleMat3(projectorMat3(nVec), dSig * gLen)
      else:
        piCss[i] = zeroMat3[T]()

    # Apply conservative CSS acceleration
    for i in 0..<n:
      var aCss = zeroVec3[T]()
      let invR2i = T(1) / (rho[i] * rho[i])
      for j in 0..<n:
        let rVec = f.pos[i] - f.pos[j]
        let r = length(rVec)
        if r < h:
          let gw = evalGradW(kern, rVec, r)
          let invR2j = T(1) / (rho[j] * rho[j])
          aCss = aCss + ((piCss[i] * gw) * invR2i + (piCss[j] * gw) * invR2j) * mass
      f.vel[i] = f.vel[i] + aCss * dt
    f.step(dt)

  var sumVxTop = T(0); var nTop = 0
  var sumVxBot = T(0); var nBot = 0
  for i in 0..<n:
    if f.pos[i].y > ly - T(1.5) * dx:
      sumVxTop += f.vel[i].x; inc nTop
    elif f.pos[i].y < T(2.0) * dx:
      sumVxBot += f.vel[i].x; inc nBot
  echo fmt"  40 steps: vx_surface={float(sumVxTop)/float(nTop):+.4e} m/s (expect < 0, hot->cold), vx_bottom={float(sumVxBot)/float(nBot):+.4e} m/s (expect > 0, return eddy)"

when isMainModule:
  runConvectionTests[float64]("float64")
  runConvectionTests[float32]("float32")
  runMarangoniBasin[float64]("float64")
  runMarangoniBasin[float32]("float32")
