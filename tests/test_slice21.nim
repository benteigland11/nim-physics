## Build Slice 21 Verification Suite:
##   1. Thermal Buoyancy: Boussinesq Convection & Symmetric Non-Boussinesq Thermal Expansion (TB-1..3)
##   2. Conservative CSS Marangoni Thermocapillary Stress & Fluid-Solid Coupling (MG-1..4)
##   3. Free-Surface Thermal BCs: Robin Convection, Imposed Flux, Stiff Stefan-Boltzmann Radiation
##      & Combined Multiphysics Determinism + Zero-Alloc (TBC-1..4)
##
## Runs every gate in both float64 and float32.

import std/[unittest, math, strformat]
import ../src/nim_physics

proc makeBoxInertia[T: SomeFloat](m: T; he: Vec3[T]): Mat3[T] =
  let b = boxInertia(m, he)
  mat3FromColumns(vec3(b.x, T(0), T(0)), vec3(T(0), b.y, T(0)), vec3(T(0), T(0), b.z))

proc totalFluidMom[T: SomeFloat](f: PbfFluidSystem[T]): tuple[P, L: Vec3[T]] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let v = f.vel[i]
    P = P + v * m
    L = L + cross(f.pos[i], v * m)
  (P, L)

proc totalRigidMom[T: SomeFloat](w: PhysicsWorld[T]): tuple[P, L: Vec3[T]] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  for i in 0 ..< w.arena.sims.len:
    let sim = w.arena.sims[i]
    if sim.invMass <= T(0): continue
    let st = w.arena.states[i]
    let m = T(1) / sim.invMass
    P = P + st.linVel * m
    L = L + cross(sim.pos, st.linVel * m)
  (P, L)

proc addWallBox[T: SomeFloat](
  f: var PbfFluidSystem[T];
  ix0, ix1, iy0, iy1, iz0, iz1: int;
  sp: T;
  excludeInner: bool = false;
  inX0: int = 0; inX1: int = 0; inY0: int = 0; inY1: int = 0; inZ0: int = 0; inZ1: int = 0;
) =
  var pts: seq[Vec3[T]] = @[]
  for ix in ix0 .. ix1:
    for iy in iy0 .. iy1:
      for iz in iz0 .. iz1:
        if excludeInner and ix >= inX0 and ix <= inX1 and iy >= inY0 and iy <= inY1 and iz >= inZ0 and iz <= inZ1:
          continue
        pts.add(vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp))
  f.setStaticBoundaries(pts)

proc carslawJaegerRobin[T: SomeFloat](y, L, t, alpha, k, hConv, t0, tAmb: T): T =
  ## Analytical 1D slab [0, L] insulated at y = 0, Robin h*(T_amb - T) at y = L.
  ## Solves eigen-equation z * tan(z) = Bi for first 40 roots via bisection.
  let bi = float(hConv * L / k)
  let yf = float(y); let Lf = float(L); let tf = float(t); let af = float(alpha)
  let dT0 = float(t0 - tAmb)
  var sum = 0.0
  for n in 0 ..< 40:
    let lo0 = float(n) * PI + 1e-12
    let hi0 = (float(n) + 0.5) * PI - 1e-12
    var lo = lo0; var hi = hi0
    for _ in 0 ..< 80:
      let mid = 0.5 * (lo + hi)
      let fMid = mid * tan(mid) - bi
      if fMid < 0.0: lo = mid else: hi = mid
    let z = 0.5 * (lo + hi)
    let cn = (2.0 * sin(z)) / (z + sin(z) * cos(z))
    let term = cn * cos(z * yf / Lf) * exp(-(z * z) * af * tf / (Lf * Lf))
    sum += term
  tAmb + T(dT0 * sum)

proc carslawJaegerConstFlux[T: SomeFloat](y, L, t, alpha, k, qFlux, t0: T): T =
  ## Analytical 1D slab [0, L] insulated at y = 0, constant heat flux qFlux at y = L.
  let yf = float(y); let Lf = float(L); let tf = float(t); let af = float(alpha)
  let kf = float(k); let qf = float(qFlux)
  let fo = af * tf / (Lf * Lf)
  var ser = 0.0
  for n in 1 .. 60:
    let nf = float(n)
    let sgn = if (n and 1) == 1: -1.0 else: 1.0
    ser += (sgn / (nf * nf)) * exp(-(nf * nf) * PI * PI * fo) * cos(nf * PI * yf / Lf)
  let theta = fo + (3.0 * yf * yf - Lf * Lf) / (6.0 * Lf * Lf) - (2.0 / (PI * PI)) * ser
  t0 + T((qf * Lf / kf) * theta)

# Track f32/f64 parity for TB-2 and MG-3
var tb2ExpF64 = 0.0
var tb2ExpF32 = 0.0
var mg3VTopF64 = 0.0
var mg3VTopF32 = 0.0

proc runSlice21Suite[T: SomeFloat](label: string) =
  suite "Slice 21 (" & label & ") — Thermal Buoyancy, CSS Marangoni & Free-Surface Thermal BCs":

    # =========================================================================
    # TB-1: Natural Convection vs Stable Stratification
    # =========================================================================
    test "TB-1 (" & label & "): Natural Convection Circulation vs Stable Stratification":
      proc runCavity(betaVal: T; stratified: bool): tuple[lz: float, vHotY: float, vColdY: float, vMax: float] =
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000.0)
        cfg.substeps = 2
        cfg.iterations = 6
        cfg.xsphViscosity = T(0.05)
        cfg.vorticityEps = T(0.0)
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.rheology = defaultRheology[T]()
        cfg.rheology.kind = rkNewtonian
        cfg.rheology.viscosity = T(0.2)
        cfg.buoyancy = defaultThermalBuoyancy[T]()
        cfg.buoyancy.kind = if betaVal != T(0): tbkBoussinesq else: tbkNone
        cfg.buoyancy.beta = betaVal
        cfg.buoyancy.tRef = T(300.0)

        var f = initPbfFluid[T](cfg, 512)
        let nx = 6; let ny = 5; let nz = 3
        # Open-top cavity walls (2 layers thick)
        addWallBox(f, -2, nx + 1, -2, ny + 1, -2, nz + 1, sp,
          excludeInner = true, inX0 = 0, inX1 = nx - 1, inY0 = 0, inY1 = ny + 1, inZ0 = 0, inZ1 = nz - 1)
        f.addFluidBox(vec3(T(0), T(0), T(0)), nx, ny, nz)
        f.initThermalState(T(300.0))

        # Settle briefly with beta = 0
        let savedKind = f.cfg.buoyancy.kind
        f.cfg.buoyancy.kind = tbkNone
        for _ in 0 ..< 20:
          f.step(T(0.01))
        for i in 0 ..< f.pos.len:
          f.vel[i] = zeroVec3[T]()
        f.cfg.buoyancy.kind = savedKind

        # Impose temperature field
        let xMid = T(nx - 1) * sp * T(0.5)
        let yMid = T(ny - 1) * sp * T(0.5)
        for i in 0 ..< f.pos.len:
          let tVal =
            if stratified:
              # Top at tRef (300K), bottom cold (260K) -> stably stratified & quiescent
              T(260.0) + T(40.0) * (f.pos[i].y / max(T(ny) * sp, sp))
            else:
              # Hot on left (x < xMid), cold on right (x > xMid) -> clockwise convection (L_z < 0)
              T(300.0) - T(40.0) * (f.pos[i].x - xMid) / max(xMid, sp)
          f.setParticleTemperature(i, tVal)

        for _ in 0 ..< 40:
          f.step(T(0.01))

        # Compute angular momentum L_z about cavity center + mean vertical velocity on hot vs cold sides
        var com = zeroVec3[T]()
        for i in 0 ..< f.pos.len: com = com + f.pos[i]
        com = com * (T(1) / T(f.pos.len))
        var lz = T(0)
        var vHotSum = T(0); var nHot = 0
        var vColdSum = T(0); var nCold = 0
        var vMax = T(0)
        for i in 0 ..< f.pos.len:
          let r = f.pos[i] - com
          let v = f.vel[i]
          lz += f.particleMass * (r.x * v.y - r.y * v.x)
          let spd = length(v)
          if spd > vMax: vMax = spd
          if f.pos[i].x < com.x - sp * T(0.5):
            vHotSum += v.y; inc nHot
          elif f.pos[i].x > com.x + sp * T(0.5):
            vColdSum += v.y; inc nCold
        (float(lz), float(vHotSum) / float(max(1, nHot)), float(vColdSum) / float(max(1, nCold)), float(vMax))

      let conv = runCavity(T(3e-3), false)
      let ctrl = runCavity(T(0), false)
      let strat = runCavity(T(3e-3), true)
      let ratio = abs(conv.lz) / max(abs(ctrl.lz), 1e-20)
      echo fmt"  [TB-1 {label}] conv Lz={conv.lz:.4e} (ctrl={ctrl.lz:.3e}, ratio={ratio:.2e}x) vHotY={conv.vHotY:+.4f} vColdY={conv.vColdY:+.4f} | strat Lz={strat.lz:.3e} vMax={strat.vMax:.4f}"
      check ratio > 1e4
      check conv.vHotY > 0.01
      check conv.vColdY < -0.01
      check abs(strat.lz) < 1e-3 * abs(conv.lz)
      check abs(strat.vHotY - strat.vColdY) < 1e-3

    # =========================================================================
    # TB-2: Non-Boussinesq Thermal Expansion Column (+10% +- 2.5%)
    # =========================================================================
    test "TB-2 (" & label & "): Non-Boussinesq Thermal Expansion Column (+10% +- 2.5%)":
      let sp = T(0.05)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(1000.0)
      cfg.substeps = 2
      cfg.iterations = 8
      cfg.xsphViscosity = T(0.05)
      cfg.vorticityEps = T(0.0)
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      cfg.rheology = defaultRheology[T]()
      cfg.rheology.kind = rkNewtonian
      cfg.rheology.viscosity = T(0.8)
      cfg.buoyancy = defaultThermalBuoyancy[T]()
      cfg.buoyancy.kind = tbkThermalExpansion
      cfg.buoyancy.beta = T(1e-3)
      cfg.buoyancy.tRef = T(300.0)

      var f = initPbfFluid[T](cfg, 512)
      let nx = 4; let ny = 5; let nz = 4
      addWallBox(f, -2, nx + 1, -2, ny + 3, -2, nz + 1, sp,
        excludeInner = true, inX0 = 0, inX1 = nx - 1, inY0 = 0, inY1 = ny + 3, inZ0 = 0, inZ1 = nz - 1)
      f.addFluidBox(vec3(T(0), T(0), T(0)), nx, ny, nz)
      f.initThermalState(T(300.0))

      # Settle at T = tRef (0% expansion)
      for _ in 0 ..< 80:
        f.step(T(0.008))
      var hCold = T(0)
      for i in 0 ..< f.pos.len: hCold += f.pos[i].y
      hCold /= T(f.pos.len)

      # Ramp temperature smoothly from 300 K -> 400 K (beta * dT = +10%) then settle
      for s in 1 .. 50:
        let tCur = T(300.0) + T(100.0) * (T(s) / T(50.0))
        for i in 0 ..< f.pos.len:
          f.setParticleTemperature(i, tCur)
        f.step(T(0.008))
      for _ in 0 ..< 60:
        f.step(T(0.008))
      var hHot = T(0)
      for i in 0 ..< f.pos.len: hHot += f.pos[i].y
      hHot /= T(f.pos.len)

      # Column center-of-mass height expansion relative to floor y = 0
      let expPct = (float(hHot - hCold) / float(hCold)) * 100.0
      when T is float64: tb2ExpF64 = expPct
      else: tb2ExpF32 = expPct
      echo fmt"  [TB-2 {label}] yMean: {float(hCold):.5f}m -> {float(hHot):.5f}m, expansion={expPct:+.2f}% (target +10.0% +- 2.5%)"
      check abs(expPct - 10.0) <= 2.5

    # =========================================================================
    # TB-3: Non-Uniform Thermal-Expansion Momentum Conservation (Slab & CSR)
    # =========================================================================
    test "TB-3 (" & label & "): Non-Uniform Thermal-Expansion Momentum Conservation (Slab & CSR)":
      let pTol = when T is float32: 1e-5 else: 1e-13
      for useSlab in [true, false]:
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000.0)
        cfg.substeps = 2
        cfg.iterations = 6
        cfg.useSlabSimd = useSlab
        cfg.xsphViscosity = T(0.0)
        cfg.vorticityEps = T(0.0)
        cfg.gravity = zeroVec3[T]()
        cfg.buoyancy = defaultThermalBuoyancy[T]()
        cfg.buoyancy.kind = tbkThermalExpansion
        cfg.buoyancy.beta = T(2e-3)
        cfg.buoyancy.tRef = T(300.0)

        var f = initPbfFluid[T](cfg, 256)
        for ix in -2 .. 2:
          for iy in -2 .. 2:
            for iz in -2 .. 2:
              let p = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
              if length(p) <= T(2.2) * sp:
                f.addFluidParticle(p * T(0.94))
        f.initThermalState(T(300.0))
        for i in 0 ..< f.pos.len:
          f.setParticleTemperature(i, T(300.0) + T(80.0) * (f.pos[i].x / (T(2.2) * sp)))

        let m0 = totalFluidMom(f)
        for _ in 0 ..< 5:
          f.step(T(0.005))
        let m1 = totalFluidMom(f)
        let dP = float(length(m1.P - m0.P))
        let dL = float(length(m1.L - m0.L))
        let modeStr = if useSlab: "Slab" else: "CSR"
        echo fmt"  [TB-3 {label} {modeStr}] |dP|={dP:.3e} |dL|={dL:.3e}"
        check dP <= pTol
        check dL <= pTol

    # =========================================================================
    # MG-1: Single-Free-Surface Marangoni Traction (Bierwisch §3.7 -10 Pa)
    # =========================================================================
    test "MG-1 (" & label & "): Single-Free-Surface CSS Marangoni Traction (-10 Pa, zero normal leak)":
      let sp = T(1e-3)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(1000.0)
      cfg.xsphViscosity = T(0.0)
      cfg.vorticityEps = T(0.0)
      cfg.gravity = zeroVec3[T]()
      cfg.marangoni = defaultMarangoni[T]()
      cfg.marangoni.kind = mkConservativeCss
      cfg.marangoni.sigmaT = T(-1e-3)
      cfg.marangoni.tRef = T(300.0)
      cfg.marangoni.deltaXi = T(1.0)
      cfg.marangoni.surfaceGradMin = T(0.05)

      var f = initPbfFluid[T](cfg, 512)
      let nx = 7; let ny = 6; let nz = 7
      let gradT = T(10000.0)
      # 3-layer static bottom wall so ONLY top y=(ny-1)*sp is a free surface
      var wallPts: seq[Vec3[T]] = @[]
      var wallPsi: seq[T] = @[]
      for ix in 0 ..< nx:
        for iy in 1 .. 3:
          for iz in 0 ..< nz:
            wallPts.add(vec3(T(ix) * sp, -T(iy) * sp, T(iz) * sp))
            wallPsi.add(f.particleMass)
      f.setStaticBoundaries(wallPts)
      for i in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[i] = wallPsi[i]

      for ix in 0 ..< nx:
        for iy in 0 ..< ny:
          for iz in 0 ..< nz:
            f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp))
      f.initThermalState(T(300.0))
      for i in 0 ..< f.pos.len:
        f.setParticleTemperature(i, T(300.0) + gradT * (f.pos[i].x - T(nx div 2) * sp))

      f.prepareFluidNeighbors()
      # Compute summation density at resting lattice (same as Pass A)
      for i in 0 ..< f.pos.len:
        var rSum = f.particleMass * f.kernel.wZero
        for j in 0 ..< f.pos.len:
          if j == i: continue
          let r = length(f.pos[i] - f.pos[j])
          if r < f.kernel.h: rSum += f.particleMass * evalW(f.kernel, r)
        for b in 0 ..< f.staticBoundaryPos.len:
          let r = length(f.pos[i] - f.staticBoundaryPos[b])
          if r < f.kernel.h: rSum += f.staticBoundaryPsi[b] * evalW(f.kernel, r)
        f.scratch.rho[i] = rSum

      let dt = T(1e-4)
      computeSurfaceUnityGrad(f, true, nil)
      applyMarangoniCss(f, dt, true, nil)

      let cx = nx div 2; let cz = nz div 2
      let area = sp * sp
      var tauX = T(0)
      var maxAy = T(0)
      for iy in 0 ..< ny:
        let idx = (cx * ny + iy) * nz + cz
        let ax = f.vel[idx].x / dt
        let ay = f.vel[idx].y / dt
        tauX += f.particleMass * ax / area
        if abs(ay) > maxAy: maxAy = abs(ay)

      let tauExact = -10.0
      let errPct = abs((float(tauX) - tauExact) / tauExact) * 100.0
      let ayTol = when T is float32: 1e-5 else: 1e-13
      echo fmt"  [MG-1 {label}] tau_x={float(tauX):.4f} Pa (exact -10.0 Pa, err={errPct:.2f}%), max|a_y|={float(maxAy):.3e}"
      check errPct < 12.0
      check float(maxAy) <= ayTol

    # =========================================================================
    # MG-2: Free-Droplet Marangoni Momentum Conservation
    # =========================================================================
    test "MG-2 (" & label & "): Free-Droplet CSS Marangoni Linear & Angular Momentum Conservation":
      let sp = T(0.01)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(1000.0)
      cfg.xsphViscosity = T(0.0)
      cfg.vorticityEps = T(0.0)
      cfg.gravity = zeroVec3[T]()
      cfg.marangoni = defaultMarangoni[T]()
      cfg.marangoni.kind = mkConservativeCss
      cfg.marangoni.sigmaT = T(-2e-3)
      cfg.marangoni.tRef = T(300.0)

      var f = initPbfFluid[T](cfg, 256)
      for ix in -2 .. 2:
        for iy in -2 .. 2:
          for iz in -2 .. 2:
            let p = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
            if length(p) <= T(2.4) * sp:
              f.addFluidParticle(p)
      f.initThermalState(T(300.0))
      for i in 0 ..< f.pos.len:
        f.setParticleTemperature(i, T(300.0) + T(100.0) * (f.pos[i].x / (T(2.4) * sp)) + T(40.0) * (f.pos[i].y / (T(2.4) * sp)))

      f.prepareFluidNeighbors()
      for i in 0 ..< f.pos.len:
        var rSum = f.particleMass * f.kernel.wZero
        for j in 0 ..< f.pos.len:
          if j == i: continue
          let r = length(f.pos[i] - f.pos[j])
          if r < f.kernel.h: rSum += f.particleMass * evalW(f.kernel, r)
        f.scratch.rho[i] = rSum

      let dt = T(1e-3)
      computeSurfaceUnityGrad(f, true, nil)
      applyMarangoniCss(f, dt, true, nil)

      var fSum = zeroVec3[T]()
      var tSum = zeroVec3[T]()
      var maxF = T(0)
      for i in 0 ..< f.pos.len:
        let fi = f.vel[i] * (f.particleMass / dt)
        fSum = fSum + fi
        tSum = tSum + cross(f.pos[i], fi)
        let fn = length(fi)
        if fn > maxF: maxF = fn

      let fTol = when T is float32: 1e-7 else: 1e-15
      let tTol = when T is float32: 1e-8 else: 1e-15
      echo fmt"  [MG-2 {label}] |sum F|={float(length(fSum)):.3e} N, |sum T|={float(length(tSum)):.3e} N*m (max|Fi|={float(maxF):.3e} N)"
      check float(maxF) > 1e-6
      check float(length(fSum)) <= fTol
      check float(length(tSum)) <= tTol

    # =========================================================================
    # MG-3: Dynamic Marangoni Basin Eddy (Surface Current + Subsurface Return)
    # =========================================================================
    test "MG-3 (" & label & "): Dynamic Marangoni Basin Eddy & f32/f64 Parity":
      let sp = T(0.01)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(1000.0)
      cfg.substeps = 2
      cfg.iterations = 6
      cfg.xsphViscosity = T(0.02)
      cfg.vorticityEps = T(0.0)
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      cfg.rheology = defaultRheology[T]()
      cfg.rheology.kind = rkNewtonian
      cfg.rheology.viscosity = T(0.05)
      cfg.marangoni = defaultMarangoni[T]()
      cfg.marangoni.kind = mkConservativeCss
      cfg.marangoni.sigmaT = T(-1e-2)
      cfg.marangoni.tRef = T(300.0)

      var f = initPbfFluid[T](cfg, 512)
      let nx = 10; let ny = 6; let nz = 3
      addWallBox(f, -2, nx + 1, -2, ny + 1, -2, nz + 1, sp,
        excludeInner = true, inX0 = 0, inX1 = nx - 1, inY0 = 0, inY1 = ny + 1, inZ0 = 0, inZ1 = nz - 1)
      f.addFluidBox(vec3(T(0), T(0), T(0)), nx, ny, nz)
      f.initThermalState(T(300.0))

      # Hot on left (x=0), cold on right (x=(nx-1)*sp) -> dT/dx < 0, sigmaT < 0 => d(sigma)/dx > 0 => surface flows +x!
      let xSpan = T(nx - 1) * sp
      for i in 0 ..< f.pos.len:
        f.setParticleTemperature(i, T(350.0) - T(100.0) * (f.pos[i].x / xSpan))

      for _ in 0 ..< 80:
        f.step(T(0.002))

      var vTop = T(0); var nTop = 0
      var vBot = T(0); var nBot = 0
      let yTopThresh = T(ny - 1) * sp
      let yBotThresh = T(2) * sp
      for i in 0 ..< f.pos.len:
        if f.pos[i].x > sp and f.pos[i].x < xSpan - sp:
          if f.pos[i].y >= yTopThresh:
            vTop += f.vel[i].x; inc nTop
          elif f.pos[i].y <= yBotThresh:
            vBot += f.vel[i].x; inc nBot
      let meanTop = float(vTop) / float(max(1, nTop))
      let meanBot = float(vBot) / float(max(1, nBot))
      when T is float64: mg3VTopF64 = meanTop
      else: mg3VTopF32 = meanTop
      echo fmt"  [MG-3 {label}] vTopX={meanTop:+.5f} m/s (hot->cold), vBotX={meanBot:+.5f} m/s (return eddy)"
      check meanTop > 0.005
      check meanBot < -0.001

    # =========================================================================
    # MG-4: Coupled Fluid-Rigid CSS Marangoni Momentum Conservation & Masking
    # =========================================================================
    test "MG-4 (" & label & "): Coupled Fluid-Rigid CSS Marangoni Conservation & Solid Masking":
      let sp = T(0.01)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(1000.0)
      cfg.substeps = 1
      cfg.iterations = 4
      cfg.xsphViscosity = T(0.0)
      cfg.vorticityEps = T(0.0)
      cfg.gravity = zeroVec3[T]()
      cfg.marangoni = defaultMarangoni[T]()
      cfg.marangoni.kind = mkConservativeCss
      cfg.marangoni.sigmaT = T(-2e-3)
      cfg.marangoni.tRef = T(300.0)

      var f = initPbfFluid[T](cfg, 256)
      let beadCenter = vec3(T(0.015), T(0.005), T(0.005))
      let beadHe = vec3(T(0.006), T(0.006), T(0.006))
      for ix in -2 .. 2:
        for iy in -2 .. 2:
          for iz in -2 .. 2:
            let p = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
            if abs(p.x - beadCenter.x) <= beadHe.x + sp * T(0.4) and
               abs(p.y - beadCenter.y) <= beadHe.y + sp * T(0.4) and
               abs(p.z - beadCenter.z) <= beadHe.z + sp * T(0.4):
              continue
            if length(p) <= T(2.4) * sp:
              f.addFluidParticle(p)
      f.initThermalState(T(300.0))
      for i in 0 ..< f.pos.len:
        f.setParticleTemperature(i, T(300.0) + T(100.0) * (f.pos[i].x / (T(2.4) * sp)))

      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T]()
      var w = initWorld[T](wCfg)
      let beadMass = T(0.01)
      let hBead = w.createBody(defaultBodyDef(boxShape(beadHe), btDynamic, pos = beadCenter, mass = beadMass))

      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.enableFluidXsphCohesion = false
      var c = initMultiPhysicsCoupler[T](mpCfg)
      c.registerRigid(w, f, hBead)

      var softs: seq[SoftBody[T]] = @[]
      var arts: seq[Articulation[T]] = @[]
      let p0 = totalFluidMom(f).P + totalRigidMom(w).P
      let dt = T(0.002)
      for _ in 0 ..< 3:
        stepMultiPhysics(c, f, w, softs, arts, zeroVec3[T](), dt)
      let p1 = totalFluidMom(f).P + totalRigidMom(w).P
      let fSumErr = float(length(p1 - p0)) / float(T(3) * dt)
      let fTol = when T is float32: 1e-6 else: 1e-14
      let beadSpd = float(length(w.arena.states[0].linVel))
      echo fmt"  [MG-4 {label}] |sum F_coupled|={fSumErr:.3e} N, beadSpd={beadSpd:.4e} m/s"
      check fSumErr <= fTol
      check beadSpd > 1e-6

    # =========================================================================
    # TBC-1: Bierwisch §3.8 Robin Convective Plate & Static Wall Masking
    # =========================================================================
    test "TBC-1 (" & label & "): Bierwisch §3.8 Robin Plate (<4% L2) & Wall Masking":
      let sp = T(0.01)
      let ny = 10; let nx = 5; let nz = 5
      let L = T(ny) * sp
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(1000.0)
      cfg.thermal = defaultThermalPhase[T]()
      cfg.thermal.enabled = true
      cfg.thermal.conductivity = T(10.0)
      cfg.thermal.specificHeat = T(1000.0)
      cfg.thermal.tRef = T(400.0)
      cfg.thermalSurfaceBc = defaultThermalSurfaceBc[T]()
      cfg.thermalSurfaceBc.enabled = true
      cfg.thermalSurfaceBc.hConv = T(200.0)
      cfg.thermalSurfaceBc.tAmbient = T(300.0)

      var f = initPbfFluid[T](cfg, 512)
      # Bottom 3-layer wall (insulated, k_wall=0) + 3-layer side walls so ONLY top face y=(ny-1)*sp is free!
      var wPts: seq[Vec3[T]] = @[]
      var wPsi: seq[T] = @[]
      for ix in -3 .. nx + 2:
        for iy in -3 .. ny - 1:
          for iz in -3 .. nz + 2:
            if ix >= 0 and ix < nx and iy >= 0 and iz >= 0 and iz < nz:
              continue
            wPts.add(vec3(T(ix) * sp, (T(iy) + T(0.5)) * sp, T(iz) * sp))
            wPsi.add(f.particleMass)
      f.setStaticBoundaries(wPts)
      for i in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[i] = wPsi[i]

      for ix in 0 ..< nx:
        for iy in 0 ..< ny:
          for iz in 0 ..< nz:
            f.addFluidParticle(vec3(T(ix) * sp, (T(iy) + T(0.5)) * sp, T(iz) * sp))
      f.initThermalState(T(400.0))
      f.prepareFluidNeighbors()
      for i in 0 ..< f.pos.len: f.scratch.rho[i] = cfg.restDensity

      computeSurfaceUnityGrad(f, true, nil)

      # Check bottom-wall masking at center column (iy = 0)
      let cx = nx div 2; let cz = nz div 2
      let botIdx = (cx * ny + 0) * nz + cz
      let botDelta = float(f.scratch.surfDelta[botIdx])
      let maskTol = when T is float32: 1e-5 else: 1e-12

      let dt = T(0.5)
      let nSteps = 60
      let tEnd = dt * T(nSteps)
      for _ in 0 ..< nSteps:
        discard applyThermalImplicitPcg(f, dt, true, nil)

      let alpha = cfg.thermal.conductivity / (cfg.restDensity * cfg.thermal.specificHeat)
      var sqErr = 0.0; var sqRef = 0.0
      for iy in 0 ..< ny:
        let idx = (cx * ny + iy) * nz + cz
        let y = (T(iy) + T(0.5)) * sp
        let tAna = carslawJaegerRobin(y, L, tEnd, alpha, cfg.thermal.conductivity, cfg.thermalSurfaceBc.hConv, T(400.0), T(300.0))
        let diff = float(f.temp[idx] - tAna)
        sqErr += diff * diff
        let refDt = float(tAna - T(300.0))
        sqRef += refDt * refDt
      let l2RelPct = sqrt(sqErr / max(sqRef, 1e-12)) * 100.0
      echo fmt"  [TBC-1 {label}] Robin L2 err={l2RelPct:.2f}% (<4%), botDelta={botDelta:.3e}"
      check botDelta <= maskTol
      check l2RelPct < 4.0

    # =========================================================================
    # TBC-2: Bierwisch §3.9 Constant Heat Flux & Enthalpy Balance (<1%)
    # =========================================================================
    test "TBC-2 (" & label & "): Bierwisch §3.9 Constant Heat Flux & Enthalpy Balance (<1%)":
      let sp = T(0.01)
      let ny = 10; let nx = 5; let nz = 5
      let L = T(ny) * sp
      let qFlux = T(20000.0)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(1000.0)
      cfg.thermal = defaultThermalPhase[T]()
      cfg.thermal.enabled = true
      cfg.thermal.conductivity = T(10.0)
      cfg.thermal.specificHeat = T(1000.0)
      cfg.thermal.tRef = T(300.0)
      cfg.thermalSurfaceBc = defaultThermalSurfaceBc[T]()
      cfg.thermalSurfaceBc.enabled = true
      cfg.thermalSurfaceBc.surfaceHeatFlux = qFlux

      var f = initPbfFluid[T](cfg, 512)
      var wPts: seq[Vec3[T]] = @[]
      var wPsi: seq[T] = @[]
      for ix in -3 .. nx + 2:
        for iy in -3 .. ny - 1:
          for iz in -3 .. nz + 2:
            if ix >= 0 and ix < nx and iy >= 0 and iz >= 0 and iz < nz:
              continue
            wPts.add(vec3(T(ix) * sp, (T(iy) + T(0.5)) * sp, T(iz) * sp))
            wPsi.add(f.particleMass)
      f.setStaticBoundaries(wPts)
      for i in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[i] = wPsi[i]

      for ix in 0 ..< nx:
        for iy in 0 ..< ny:
          for iz in 0 ..< nz:
            f.addFluidParticle(vec3(T(ix) * sp, (T(iy) + T(0.5)) * sp, T(iz) * sp))
      f.initThermalState(T(300.0))
      f.prepareFluidNeighbors()
      for i in 0 ..< f.pos.len: f.scratch.rho[i] = cfg.restDensity
      computeSurfaceUnityGrad(f, true, nil)

      var hInit = T(0)
      for i in 0 ..< f.pos.len: hInit += f.particleMass * f.enthalpy[i]

      let dt = T(0.5)
      let nSteps = 40
      let tEnd = dt * T(nSteps)
      for _ in 0 ..< nSteps:
        discard applyThermalImplicitPcg(f, dt, true, nil)

      var hFinal = T(0)
      for i in 0 ..< f.pos.len: hFinal += f.particleMass * f.enthalpy[i]

      let areaTop = T(nx * nz) * sp * sp
      let expectedDH = qFlux * areaTop * tEnd
      let actualDH = hFinal - hInit
      let hErrPct = abs(float(actualDH - expectedDH) / float(expectedDH)) * 100.0

      let cx = nx div 2; let cz = nz div 2
      let alpha = cfg.thermal.conductivity / (cfg.restDensity * cfg.thermal.specificHeat)
      var sqErr = 0.0; var sqRef = 0.0
      for iy in 0 ..< ny:
        let idx = (cx * ny + iy) * nz + cz
        let y = (T(iy) + T(0.5)) * sp
        let tAna = carslawJaegerConstFlux(y, L, tEnd, alpha, cfg.thermal.conductivity, qFlux, T(300.0))
        let diff = float(f.temp[idx] - tAna)
        sqErr += diff * diff
        let refDt = float(tAna - T(300.0))
        sqRef += refDt * refDt
      let l2RelPct = sqrt(sqErr / max(sqRef, 1e-12)) * 100.0
      echo fmt"  [TBC-2 {label}] ConstFlux L2={l2RelPct:.2f}%, globalH err={hErrPct:.3f}%"
      check hErrPct < 1.0
      check l2RelPct < 3.0

    # =========================================================================
    # TBC-3: Stiff Stefan-Boltzmann Radiation & Phase-Change Solidification
    # =========================================================================
    test "TBC-3 (" & label & "): Stiff Stefan-Boltzmann Radiation & Phase-Change Solidification":
      # Part A: Lumped radiative cooling accuracy vs analytical T(t) (k=0 tests Trap 4!)
      let sp = T(0.01)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(1000.0)
      cfg.thermal = defaultThermalPhase[T]()
      cfg.thermal.enabled = false  # Trap 4: lumped radiation with conduction disabled!
      cfg.thermal.specificHeat = T(500.0)
      cfg.thermal.tRef = T(1500.0)
      cfg.thermalSurfaceBc = defaultThermalSurfaceBc[T]()
      cfg.thermalSurfaceBc.enabled = true
      cfg.thermalSurfaceBc.emissivity = T(0.9)
      cfg.thermalSurfaceBc.tAmbient = T(300.0)

      var f = initPbfFluid[T](cfg, 32)
      f.addFluidParticle(zeroVec3[T]())
      f.initThermalState(T(1500.0))
      f.prepareFluidNeighbors()
      f.scratch.rho[0] = cfg.restDensity
      f.ensureSurfaceScratch(1)
      # Single lumped surface particle with known delta = 1 / sp (A/V = 1/sp)
      let deltaVal = T(1) / sp
      f.scratch.surfDelta[0] = deltaVal

      let dtSmall = T(0.02)
      let nSteps = 200
      for _ in 0 ..< nSteps:
        discard applyThermalImplicitPcg(f, dtSmall, true, nil)

      # Reference high-precision RK4 for dT/dt = (eps * sigma * delta / (rho0 * cp)) * (Ta^4 - T^4)
      var tRefRk = 1500.0
      let coeff = float(cfg.thermalSurfaceBc.emissivity) * StefanBoltzmannSigma * float(deltaVal) /
                  float(cfg.restDensity * cfg.thermal.specificHeat)
      let ta4 = 300.0 * 300.0 * 300.0 * 300.0
      let hRk = float(dtSmall) / 10.0
      for _ in 0 ..< nSteps * 10:
        proc rhs(tv: float): float = coeff * (ta4 - tv * tv * tv * tv)
        let k1 = rhs(tRefRk)
        let k2 = rhs(tRefRk + 0.5 * hRk * k1)
        let k3 = rhs(tRefRk + 0.5 * hRk * k2)
        let k4 = rhs(tRefRk + hRk * k3)
        tRefRk += (hRk / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

      let radErrPct = abs(float(f.temp[0]) - tRefRk) / tRefRk * 100.0

      # Part B: Extreme stiffness dt = 50 s (explicit Euler would explode to < -100,000 K!)
      f.setParticleTemperature(0, T(2000.0))
      discard applyThermalImplicitPcg(f, T(50.0), true, nil)
      let tStiff = float(f.temp[0])

      # Part C: Radiative + convective Voller-Prakash solidification enthalpy conservation & <= 6 Newton iters
      var cfgS = defaultPbfConfig[T](sp)
      cfgS.restDensity = T(1000.0)
      cfgS.thermal = defaultThermalPhase[T]()
      cfgS.thermal.enabled = true
      cfgS.thermal.conductivity = T(5.0)
      cfgS.thermal.specificHeat = T(500.0)
      cfgS.thermal.latentHeat = T(200000.0)
      cfgS.thermal.tSolidus = T(900.0)
      cfgS.thermal.tLiquidus = T(920.0)
      cfgS.thermal.tRef = T(950.0)
      cfgS.thermalSurfaceBc = defaultThermalSurfaceBc[T]()
      cfgS.thermalSurfaceBc.enabled = true
      cfgS.thermalSurfaceBc.hConv = T(100.0)
      cfgS.thermalSurfaceBc.emissivity = T(0.8)
      cfgS.thermalSurfaceBc.tAmbient = T(300.0)

      var fS = initPbfFluid[T](cfgS, 64)
      for ix in 0 ..< 3:
        for iy in 0 ..< 3:
          for iz in 0 ..< 3:
            fS.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp))
      fS.initThermalState(T(950.0))
      fS.prepareFluidNeighbors()
      for i in 0 ..< fS.pos.len: fS.scratch.rho[i] = cfgS.restDensity
      computeSurfaceUnityGrad(fS, true, nil)

      var maxNewt = 0
      var maxRelH = 0.0
      let dtSol = T(0.1)
      let v0 = sp * sp * sp
      for _ in 0 ..< 50:
        var hBefore = T(0)
        for i in 0 ..< fS.pos.len: hBefore += fS.particleMass * fS.enthalpy[i]
        discard applyThermalImplicitPcg(fS, dtSol, true, nil)
        if fS.lastThermalPicardIters > maxNewt: maxNewt = fS.lastThermalPicardIters
        var hAfter = T(0)
        var qSurfSum = T(0)
        for i in 0 ..< fS.pos.len:
          hAfter += fS.particleMass * fS.enthalpy[i]
          let di = fS.scratch.surfDelta[i]
          if di > T(0):
            qSurfSum += dtSol * v0 * di * evalSurfaceHeatFlux(cfgS.thermalSurfaceBc, fS.temp[i])
        let relH = abs(float((hAfter - hBefore) - qSurfSum)) / max(abs(float(hBefore)), 1.0)
        if relH > maxRelH: maxRelH = relH

      var minFl = T(1)
      for i in 0 ..< fS.pos.len:
        if fS.liquidFrac[i] < minFl: minFl = fS.liquidFrac[i]

      let hTol = when T is float32: 1e-5 else: 1e-12
      echo fmt"  [TBC-3 {label}] RadErr={radErrPct:.3f}% (<0.5%), Stiff(50s) T={tStiff:.2f} K (>300K) | Solidif maxNewt={maxNewt} (<=6), relH={maxRelH:.3e}, minFl={float(minFl):.3f}"
      check radErrPct < 0.5
      check tStiff > 300.0
      check maxNewt <= 6
      check maxRelH <= hTol
      check float(minFl) < 0.9

    # =========================================================================
    # TBC-4: Combined Multiphysics Determinism (serial==T1==T4) & Zero-Alloc
    # =========================================================================
    test "TBC-4 (" & label & "): Combined Buoyancy+Marangoni+Rad/Robin+Rigid Determinism & Zero-Alloc":
      proc runCombined(nThreads: int; checkAlloc: bool): tuple[hash: uint64, allocStr: string] =
        let sp = T(0.02)
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000.0)
        cfg.substeps = 2
        cfg.iterations = 4
        cfg.xsphViscosity = T(0.02)
        cfg.vorticityEps = T(0.0)
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.rheology = defaultRheology[T]()
        cfg.rheology.kind = rkNewtonian
        cfg.rheology.viscosity = T(0.1)
        cfg.thermal = defaultThermalPhase[T]()
        cfg.thermal.enabled = true
        cfg.thermal.conductivity = T(5.0)
        cfg.thermal.specificHeat = T(500.0)
        cfg.thermal.tRef = T(800.0)
        cfg.buoyancy = defaultThermalBuoyancy[T]()
        cfg.buoyancy.kind = tbkBoussinesq
        cfg.buoyancy.beta = T(2e-3)
        cfg.buoyancy.tRef = T(800.0)
        cfg.marangoni = defaultMarangoni[T]()
        cfg.marangoni.kind = mkConservativeCss
        cfg.marangoni.sigmaT = T(-1e-3)
        cfg.marangoni.tRef = T(800.0)
        cfg.thermalSurfaceBc = defaultThermalSurfaceBc[T]()
        cfg.thermalSurfaceBc.enabled = true
        cfg.thermalSurfaceBc.hConv = T(40.0)
        cfg.thermalSurfaceBc.emissivity = T(0.8)
        cfg.thermalSurfaceBc.tAmbient = T(300.0)

        var f = initPbfFluid[T](cfg, 256)
        addWallBox(f, -2, 5, -2, 5, -2, 4, sp,
          excludeInner = true, inX0 = 0, inX1 = 3, inY0 = 0, inY1 = 5, inZ0 = 0, inZ1 = 2)
        f.addFluidBox(vec3(T(0), T(0), T(0)), 4, 3, 3)
        f.initThermalState(T(800.0))
        for i in 0 ..< f.pos.len:
          f.setParticleTemperature(i, T(800.0) + T(100.0) * (f.pos[i].x / (T(3) * sp)))

        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        var w = initWorld[T](wCfg)
        let he = vec3(T(0.015), T(0.015), T(0.015))
        let hBox = w.createBody(defaultBodyDef(boxShape(he), btDynamic, pos = vec3(T(0.03), T(0.055), T(0.02)), mass = T(0.05)))

        var mpCfg = defaultMultiPhysicsConfig[T]()
        var c = initMultiPhysicsCoupler[T](mpCfg)
        c.registerRigid(w, f, hBox)
        f.reserveFluidScratch(f.pos.len, f.staticBoundaryPos.len, 64)

        var softs: seq[SoftBody[T]] = @[]
        var arts: seq[Articulation[T]] = @[]
        var pool: ForkJoinPool
        if nThreads > 0:
          pool = initForkJoinPool(nThreads)

        let dt = T(0.005)
        # Warmup
        for _ in 0 ..< 3:
          if nThreads > 0: stepMultiPhysicsParallel(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt, pool)
          else: stepMultiPhysics(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt)

        var allocStr = "(n/a)"
        when defined(nimAllocStats):
          let before = getAllocStats()
        for _ in 0 ..< 5:
          if nThreads > 0: stepMultiPhysicsParallel(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt, pool)
          else: stepMultiPhysics(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt)
        when defined(nimAllocStats):
          if checkAlloc:
            let after = getAllocStats()
            allocStr = $(after - before)

        if nThreads > 0:
          pool.shutdown()

        (multiPhysicsStateHash(f, w, softs, arts), allocStr)

      let rSer = runCombined(0, true)
      let rT1 = runCombined(1, false)
      let rT4 = runCombined(4, true)
      echo fmt"  [TBC-4 {label}] hash=0x{rSer.hash:016x} ser==T1:{rSer.hash == rT1.hash} ser==T4:{rSer.hash == rT4.hash} allocs(ser/T4)={rSer.allocStr}/{rT4.allocStr}"
      check rSer.hash == rT1.hash
      check rSer.hash == rT4.hash
      when defined(nimAllocStats):
        check rSer.allocStr == "(allocCount: 0, deallocCount: 0)"
        check rT4.allocStr == "(allocCount: 0, deallocCount: 0)"

runSlice21Suite[float64]("f64")
runSlice21Suite[float32]("f32")

suite "Slice 21 — Cross-Precision f32/f64 Parity":
  test "TB-2 & MG-3 f32/f64 Parity (<1%)":
    let tb2Diff = abs(tb2ExpF64 - tb2ExpF32)
    let mg3RelPct = abs(mg3VTopF64 - mg3VTopF32) / max(abs(mg3VTopF64), 1e-12) * 100.0
    echo fmt"  [Parity] TB-2 |f64-f32|={tb2Diff:.4f} pp | MG-3 relDiff={mg3RelPct:.4f}% (<1%)"
    check tb2Diff < 1.0
    check mg3RelPct < 1.0
