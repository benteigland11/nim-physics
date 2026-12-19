import std/[math, strformat]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/fluid/[pbf_solver, rheology]

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)

proc addOpenCavity[T: SomeFloat](f: var PbfFluidSystem[T]; nx, ny, nz: int; dx: T; layers: int = 2) =
  var pts: seq[Vec3[T]] = @[]
  for ix in -layers ..< nx + layers:
    for iy in -layers ..< ny + layers:
      for iz in -layers ..< nz + layers:
        let inside = (ix >= 0 and ix < nx) and (iy >= 0) and (iz >= 0 and iz < nz)
        if not inside:
          pts.add(v3[T]((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
  f.setStaticBoundaries(pts)

proc runDiag[T: SomeFloat](label: string) =
  echo "=== Diagnostic: Open-Top Settled Cavity (" & label & ") ==="
  let dx = T(0.01)
  let nx = 8; let ny = 8; let nz = 3
  let lx = T(nx) * dx; let ly = T(ny) * dx; let lz = T(nz) * dx
  let rho0 = T(1000.0)
  let gBuoy = v3[T](T(0), T(-9.81), T(0))
  let tRef = T(300.0)
  let deltaT = T(40.0)

  for mode in [0, 1, 2]: # 0 = zero-buoyancy control, 1 = stable hot-top, 2 = diff-heated hot-left
    var cfg = defaultPbfConfig[T]()
    cfg.particleSpacing = dx
    cfg.supportScale = T(2.1)
    cfg.restDensity = rho0
    cfg.gravity = v3[T](T(0), T(-9.81), T(0))
    cfg.substeps = 2
    cfg.iterations = 8
    cfg.xsphViscosity = T(0.02)
    cfg.vorticityEps = T(0.0)
    cfg.rheology = defaultRheology[T]()
    cfg.rheology.kind = rkNewtonian
    cfg.rheology.viscosity = T(0.05)
    cfg.thermal = defaultThermalPhase[T]()
    cfg.thermal.enabled = true
    cfg.thermal.conductivity = T(50.0)
    cfg.thermal.specificHeat = T(1000.0)
    cfg.thermal.tRef = tRef

    var f = initPbfFluid[T](cfg)
    f.addOpenCavity(nx, ny, nz, dx, layers = 2)
    for ix in 0..<nx:
      for iy in 0..<ny:
        for iz in 0..<nz:
          let p = v3[T]((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
          f.addFluidParticle(p, zeroVec3[T]())
    f.initThermalState(tRef)

    let dt = T(0.005)
    # 1) Settle hydrostatically for 40 steps with uniform T = tRef
    for _ in 0..<40:
      f.step(dt)
    # Zero residual velocity and set temperature profile
    for i in 0..<f.pos.len:
      f.vel[i] = zeroVec3[T]()
      if mode == 1:
        f.setParticleTemperature(i, tRef + deltaT * (f.pos[i].y / ly - T(0.5)))
      elif mode == 2:
        f.setParticleTemperature(i, tRef + deltaT * (T(0.5) - f.pos[i].x / lx))

    let beta = if mode == 0: T(0) else: T(5.0e-3)
    for _ in 0..<60:
      for i in 0..<f.pos.len:
        if mode == 1:
          if f.pos[i].y > ly - dx: f.setParticleTemperature(i, tRef + deltaT * T(0.5))
          elif f.pos[i].y < dx:    f.setParticleTemperature(i, tRef - deltaT * T(0.5))
        elif mode == 2:
          if f.pos[i].x < dx:      f.setParticleTemperature(i, tRef + deltaT * T(0.5))
          elif f.pos[i].x > lx - dx: f.setParticleTemperature(i, tRef - deltaT * T(0.5))
        let ab = gBuoy * (-beta * (f.temp[i] - tRef))
        f.vel[i] = f.vel[i] + ab * dt
      f.step(dt)

    var rmsV = T(0)
    var sumVyL = T(0); var nL = 0
    var sumVyR = T(0); var nR = 0
    var sumVxT = T(0); var nT = 0
    var sumVxB = T(0); var nB = 0
    var sumLz = T(0)
    let cx = lx * T(0.5); let cy = ly * T(0.5)
    for i in 0..<f.pos.len:
      let p = f.pos[i]; let v = f.vel[i]
      rmsV += dot(v, v)
      if p.x < cx: sumVyL += v.y; inc nL
      else: sumVyR += v.y; inc nR
      if p.y > cy: sumVxT += v.x; inc nT
      else: sumVxB += v.x; inc nB
      sumLz += (p.x - cx) * v.y - (p.y - cy) * v.x
    rmsV = sqrt(rmsV / T(f.pos.len))
    let name = case mode
      of 0: "Control (beta=0)"
      of 1: "Stable (hot-top)"
      else: "Diff-heated (hot-left)"
    echo fmt"  {name:24s}: rms|v|={float(rmsV):.4e}, vy_L={float(sumVyL)/float(nL):+.4e}, vy_R={float(sumVyR)/float(nR):+.4e}, vx_T={float(sumVxT)/float(nT):+.4e}, vx_B={float(sumVxB)/float(nB):+.4e}, Lz={float(sumLz)/float(f.pos.len):+.4e}"

when isMainModule:
  runDiag[float64]("float64")
  runDiag[float32]("float32")
