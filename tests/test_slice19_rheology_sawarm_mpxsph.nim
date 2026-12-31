## Build Slice 19 Verification Suite:
##   1. Unified Non-Newtonian Viscoplasticity & Granular Friction (RHEO-1..6)
##   2. Persistent Soft-Articulation Contact Warm-Starting (SA-WS-1..4)
##   3. Unified Multiphase Cleary XSPH, Vorticity & Akinci Cohesion (MP-XSPH-1..3)
##
## Runs every invariant in both float64 and float32, including:
##   - ContigSlab+Simd4 vs CSR fallback parity
##   - Bitwise-exact parallel determinism (Serial == T1 == T4 == T8)
##   - Zero steady-state heap allocations under -d:nimAllocStats (ARC & ORC)

import std/[unittest, math, strformat]
import ../src/nim_physics

proc makeBoxInertia[T: SomeFloat](m: T; he: Vec3[T]): Mat3[T] =
  let b = boxInertia(m, he)
  mat3FromColumns(vec3(b.x, T(0), T(0)), vec3(T(0), b.y, T(0)), vec3(T(0), T(0), b.z))

proc totalFluidMomKe[T: SomeFloat](f: PbfFluidSystem[T]): tuple[P, L: Vec3[T]; ke: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var ke = T(0)
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let v = f.vel[i]
    P = P + v * m
    L = L + cross(f.pos[i], v * m)
    ke += T(0.5) * m * dot(v, v)
  (P, L, ke)

proc totalArtMom[T: SomeFloat](art: var Articulation[T]): tuple[P, L: Vec3[T]] =
  art.forwardKinematics()
  var P = zeroVec3[T](); var L = zeroVec3[T]()
  for l in 0 ..< art.links.len:
    let m = art.links[l].mass
    if m <= T(0): continue
    let xW = art.xWorld[l]; let eT = transpose(xW.E)
    let wW = eT * art.v[l].ang; let v0W = eT * art.v[l].lin
    let comW = eT * art.links[l].com
    let pCom = xW.r + comW; let vCom = v0W + cross(wW, comW)
    P = P + vCom * m
    L = L + cross(pCom, vCom * m) + (eT * art.links[l].inertiaCom * xW.E) * wW
  (P, L)

proc totalSoftMom[T: SomeFloat](sb: SoftBody[T]): tuple[P, L: Vec3[T]] =
  var P = zeroVec3[T](); var L = zeroVec3[T]()
  for i in 0 ..< sb.localPos.len:
    if sb.invMass[i] > T(0):
      let m = T(1) / sb.invMass[i]
      P = P + sb.vel[i] * m
      L = L + cross(sb.origin + sb.localPos[i], sb.vel[i] * m)
  (P, L)

proc softCom[T: SomeFloat](sb: SoftBody[T]): Vec3[T] =
  var num = zeroVec3[T](); var den = T(0)
  for i in 0 ..< sb.localPos.len:
    if sb.invMass[i] > T(0):
      let m = T(1) / sb.invMass[i]
      num = num + (sb.origin + sb.localPos[i]) * m
      den += m
  if den > T(0): num * (T(1) / den) else: zeroVec3[T]()

proc buildReposeAngleDeg[T: SomeFloat](f: PbfFluidSystem[T]): T =
  ## Measures effective repose angle from radial spread and peak height of a collapsed pile.
  var cx = T(0); var cz = T(0); var yMin = T(1e9); var yMax = T(-1e9)
  let n = f.pos.len
  if n == 0: return T(0)
  for i in 0 ..< n:
    cx += f.pos[i].x; cz += f.pos[i].z
    if f.pos[i].y < yMin: yMin = f.pos[i].y
    if f.pos[i].y > yMax: yMax = f.pos[i].y
  cx /= T(n); cz /= T(n)
  var rSum = T(0); var rMax = T(0)
  for i in 0 ..< n:
    let r = sqrt((f.pos[i].x - cx) * (f.pos[i].x - cx) + (f.pos[i].z - cz) * (f.pos[i].z - cz))
    rSum += r
    if r > rMax: rMax = r
  let hPile = max(T(0), yMax - yMin)
  if rMax <= T(1e-9): return T(90)
  arctan(hPile / rMax) * T(180.0 / PI)

proc runSlice19Suite[T: SomeFloat](label: string) =
  let isF32 = T is float32

  suite "Slice 19 (" & label & ") — Viscoplastic/Granular Rheology, SaWarmCache & Unified Multiphase XSPH":

    # =========================================================================
    # RHEO-1: 10:1 Multiphase Bingham + Newtonian Momentum Conservation
    # =========================================================================
    test "RHEO-1 (" & label & "): 10:1 Multiphase Bingham + Newtonian Momentum Conservation":
      let sp = T(0.05)
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = zeroVec3[T]()
      cfg.xsphViscosity = T(0)
      cfg.vorticityEps = T(0)
      cfg.substeps = 1
      cfg.iterations = 4
      var f = initPbfFluid[T](cfg, particleCap = 256)

      var bRheo = defaultRheology[T]()
      bRheo.kind = rkBingham
      bRheo.viscosity = T(15.0)
      bRheo.yieldStress = T(120.0)
      bRheo.regM = T(200.0)
      bRheo.muMax = T(1e4)

      var nRheo = defaultRheology[T]()
      nRheo.kind = rkNewtonian
      nRheo.viscosity = T(4.0)

      let pHeavy = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(5000.0), rheology: bRheo))
      let pLight = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), rheology: nRheo))

      for ix in 0 ..< 4:
        for iy in 0 ..< 4:
          for iz in 0 ..< 4:
            let pH = vec3(T(ix) * sp - T(0.18), T(iy) * sp, T(iz) * sp)
            f.addFluidParticle(pH, vec3(T(1.5), T(0.15), T(-0.1)), pHeavy)
            let pL = vec3(T(ix) * sp + T(0.03), T(iy) * sp + T(0.025), T(iz) * sp + T(0.02))
            f.addFluidParticle(pL, vec3(T(-1.5), T(-0.15), T(0.1)), pLight)

      f.cfg.rheologyTol = if isF32: T(1e-6) else: T(1e-13)
      f.cfg.rheologyMaxIters = 80
      f.ensureFluidScratch()
      f.refreshStaticGridIfDirty()
      let nf = f.pos.len
      for i in 0 ..< nf:
        f.scratch.predX[i] = f.pos[i].x
        f.scratch.predY[i] = f.pos[i].y
        f.scratch.predZ[i] = f.pos[i].z
        f.scratch.rho[i] = f.phases[int(f.phaseId[i])].restDensity
        f.scratch.lam[i] = T(0)
      f.fluidGrid.rebuildFluidGridSoa(
        f.scratch.predX.toOpenArray(0, nf - 1),
        f.scratch.predY.toOpenArray(0, nf - 1),
        f.scratch.predZ.toOpenArray(0, nf - 1),
      )
      queryFluidNeighborsSlab(
        f.fluidGrid,
        f.scratch.predX.toOpenArray(0, nf - 1),
        f.scratch.predY.toOpenArray(0, nf - 1),
        f.scratch.predZ.toOpenArray(0, nf - 1),
        f.kernel.h, true, f.scratch.ffSlab,
      )
      let (P0, L0, ke0) = totalFluidMomKe(f)
      let dt = T(1.0 / 120.0)
      let iters = applyRheologyImplicitPcg(f, dt, true, nil)
      let (P1, L1, ke1) = totalFluidMomKe(f)
      let dP = length(P1 - P0)
      let dL = length(L1 - L0)
      # Also verify multi-step coupled PBF + PCG linear momentum conservation
      for _ in 0 ..< 8:
        f.step(dt)
      let (P2, _, ke2) = totalFluidMomKe(f)
      let dPStep = length(P2 - P0)
      echo &"  [RHEO-1 {label}] PCG |dP|={float64(dP):.3e} |dL|={float64(dL):.3e} KE:{float64(ke0):.3f}->{float64(ke1):.3f} (it={iters}) | 8-step |dP|={float64(dPStep):.3e} KE={float64(ke2):.3f}"
      let tol = if isF32: T(5e-4) else: T(1e-9)
      check dP < tol
      check dL < tol
      check dPStep < tol
      check ke1 < ke0

    # =========================================================================
    # RHEO-2: Rigid-Body Rotation Invariance
    # =========================================================================
    test "RHEO-2 (" & label & "): Rigid-Body Rotation Invariance (Spinning Bingham Droplet)":
      let sp = T(0.05)
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = zeroVec3[T]()
      cfg.xsphViscosity = T(0)
      cfg.vorticityEps = T(0)
      cfg.substeps = 1
      cfg.iterations = 1
      cfg.rheology = defaultRheology[T]()
      cfg.rheology.kind = rkBingham
      cfg.rheology.viscosity = T(20.0)
      cfg.rheology.yieldStress = T(250.0)
      cfg.rheology.regM = T(200.0)
      var f = initPbfFluid[T](cfg, particleCap = 128)
      let omega = vec3(T(0), T(3.0), T(0))
      for ix in -2 .. 2:
        for iy in -2 .. 2:
          for iz in -2 .. 2:
            let p = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
            f.addFluidParticle(p, cross(omega, p))
      # Build neighbor graph once via a zero-dt-like setup or direct grid + slab query
      f.ensureFluidScratch()
      f.refreshStaticGridIfDirty()
      let nf = f.pos.len
      for i in 0 ..< nf:
        f.scratch.predX[i] = f.pos[i].x
        f.scratch.predY[i] = f.pos[i].y
        f.scratch.predZ[i] = f.pos[i].z
        f.scratch.rho[i] = cfg.restDensity
        f.scratch.lam[i] = T(0)
      f.fluidGrid.rebuildFluidGridSoa(
        f.scratch.predX.toOpenArray(0, nf - 1),
        f.scratch.predY.toOpenArray(0, nf - 1),
        f.scratch.predZ.toOpenArray(0, nf - 1),
      )
      queryFluidNeighborsSlab(
        f.fluidGrid,
        f.scratch.predX.toOpenArray(0, nf - 1),
        f.scratch.predY.toOpenArray(0, nf - 1),
        f.scratch.predZ.toOpenArray(0, nf - 1),
        f.kernel.h, true, f.scratch.ffSlab,
      )
      let vBefore = f.vel
      let iters = applyRheologyImplicitPcg(f, T(1.0 / 60.0), true, nil)
      var maxDv = T(0)
      for i in 0 ..< nf:
        let dv = length(f.vel[i] - vBefore[i])
        if dv > maxDv: maxDv = dv
      echo &"  [RHEO-2 {label}] rigid rotation max|dv|={float64(maxDv):.3e} iters={iters}"
      let tol = if isF32: T(1e-6) else: T(1e-13)
      check maxDv < tol

    # =========================================================================
    # RHEO-3: Analytical 3D Channel (Poiseuille) & Bingham Yield Blocking + Power-Law
    # =========================================================================
    test "RHEO-3 (" & label & "): 3D Channel Poiseuille, Bingham Yield Blocking & Power-Law Ordering":
      proc runChannel(rheo: FluidRheologyDef[T]; nSteps: int): T =
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.gravity = vec3(T(1.5), T(0), T(0)) # Body force along +X
        cfg.xsphViscosity = T(0)
        cfg.vorticityEps = T(0)
        cfg.substeps = 1
        cfg.iterations = 3
        cfg.rheology = rheo
        cfg.rheologyMaxIters = 60
        var f = initPbfFluid[T](cfg, particleCap = 512)

        # Static floor (y = 0, -sp) and ceiling (y = 7*sp, 8*sp)
        var wallPos: seq[Vec3[T]] = @[]
        for ix in -2 .. 10:
          for iz in -2 .. 4:
            for wy in [-1, 0, 7, 8]:
              wallPos.add(vec3(T(ix) * sp, T(wy) * sp, T(iz) * sp))
        f.setStaticBoundaries(wallPos)

        for ix in 0 ..< 6:
          for iy in 1 .. 6:
            for iz in 0 ..< 3:
              f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp), zeroVec3[T]())

        let dt = T(1.0 / 120.0)
        for _ in 0 ..< nSteps:
          f.step(dt)
          # Periodic wrap in X to sustain channel flow
          for i in 0 ..< f.pos.len:
            if f.pos[i].x > T(6) * sp: f.pos[i].x -= T(6) * sp
            elif f.pos[i].x < T(0): f.pos[i].x += T(6) * sp

        var vMax = T(0)
        for i in 0 ..< f.vel.len:
          if f.vel[i].x > vMax: vMax = f.vel[i].x
        vMax

      var rNewt = defaultRheology[T]()
      rNewt.kind = rkNewtonian
      rNewt.viscosity = T(10.0)
      rNewt.boundarySlip = T(1.0)

      var rBing = defaultRheology[T]()
      rBing.kind = rkBingham
      rBing.viscosity = T(10.0)
      rBing.yieldStress = T(400.0) # >> wall shear stress tau_w ~ rho * g * H/2 ~ 225 Pa
      rBing.regM = T(500.0)
      rBing.muMax = T(5e5)
      rBing.boundarySlip = T(1.0)

      var rThin = defaultRheology[T]()
      rThin.kind = rkPowerLaw
      rThin.consistencyK = T(15.0)
      rThin.flowIndexN = T(0.5)
      rThin.boundarySlip = T(1.0)

      var rThick = defaultRheology[T]()
      rThick.kind = rkPowerLaw
      rThick.consistencyK = T(15.0)
      rThick.flowIndexN = T(1.5)
      rThick.boundarySlip = T(1.0)

      let vNewt = runChannel(rNewt, 45)
      let vBing = runChannel(rBing, 45)
      let vThin = runChannel(rThin, 45)
      let vThick = runChannel(rThick, 45)
      let blockFrac = T(1) - (vBing / max(vNewt, T(1e-9)))
      echo &"  [RHEO-3 {label}] vNewt={float64(vNewt):.4f} vBing={float64(vBing):.4f} (blocked={float64(blockFrac*T(100)):.1f}%) vThin={float64(vThin):.4f} vThick={float64(vThick):.4f}"
      check vNewt > T(0.1)
      check blockFrac >= T(0.95)
      check vThin > vThick

    # =========================================================================
    # RHEO-4: Granular Column Collapse (Water vs Drucker-Prager vs Macklin Dry Sand)
    # =========================================================================
    test "RHEO-4 (" & label & "): Granular Column Collapse (Water vs Cohesive DP vs Macklin Dry Sand)":
      proc runColumn(rheo: FluidRheologyDef[T]; gran: GranularFrictionDef[T]; nSteps: int): T =
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.xsphViscosity = T(0.01)
        cfg.vorticityEps = T(0)
        cfg.substeps = 2
        cfg.iterations = 4
        cfg.rheology = rheo
        cfg.rheologyMaxIters = 40
        cfg.granular = gran
        var f = initPbfFluid[T](cfg, particleCap = 256)

        # Static floor at y = 0 (active for rheology wall slip & Macklin granular friction;
        # smooth domain floor clamp keeps water from snagging on discrete floor gaps)
        cfg.enableDomainClamp = true
        cfg.domainMin = vec3(T(-10), sp * T(0.5), T(-10))
        cfg.domainMax = vec3(T(10), T(10), T(10))
        f.cfg.enableDomainClamp = true
        f.cfg.domainMin = cfg.domainMin
        f.cfg.domainMax = cfg.domainMax
        if rheo.kind != rkNone or gran.enabled:
          var floorPos: seq[Vec3[T]] = @[]
          for ix in -10 .. 10:
            for iz in -10 .. 10:
              floorPos.add(vec3(T(ix) * sp, T(0), T(iz) * sp))
          f.setStaticBoundaries(floorPos)

        # 4 x 6 x 4 column sitting above floor
        for ix in 0 ..< 4:
          for iy in 0 ..< 6:
            for iz in 0 ..< 4:
              let p = vec3((T(ix) - T(1.5)) * sp, T(iy + 1) * sp, (T(iz) - T(1.5)) * sp)
              f.addFluidParticle(p, zeroVec3[T]())

        let dt = T(1.0 / 60.0)
        for _ in 0 ..< nSteps:
          f.step(dt)
        buildReposeAngleDeg(f)

      # 1. Water (no rheology, no granular)
      let angWater = runColumn(defaultRheology[T](), defaultGranularFriction[T](), 55)

      # 2. Cohesive Drucker-Prager wet sand
      var rDp = defaultRheology[T]()
      rDp.kind = rkDruckerPrager
      rDp.viscosity = T(5.0)
      rDp.yieldStress = T(180.0)
      rDp.frictionMuS = T(0.65)
      rDp.frictionMu2 = T(0.85)
      rDp.regM = T(300.0)
      rDp.muMax = T(1e5)
      rDp.boundarySlip = T(1.0)
      let angDp = runColumn(rDp, defaultGranularFriction[T](), 55)

      # 3. Macklin (2014) dry sand at mu = 0.0, 0.36, 0.58
      var g0 = defaultGranularFriction[T]()
      g0.enabled = true; g0.muStatic = T(0.0); g0.muKinetic = T(0.0); g0.iterations = 4; g0.omega = T(0.5)
      var g1 = g0; g1.muStatic = T(0.36); g1.muKinetic = T(0.30)
      var g2 = g0; g2.muStatic = T(0.58); g2.muKinetic = T(0.50)

      let angM0 = runColumn(defaultRheology[T](), g0, 55)
      let angM1 = runColumn(defaultRheology[T](), g1, 55)
      let angM2 = runColumn(defaultRheology[T](), g2, 55)
      echo &"  [RHEO-4 {label}] water={float64(angWater):.1f}deg DP={float64(angDp):.1f}deg Macklin(0/0.36/0.58)={float64(angM0):.1f}/{float64(angM1):.1f}/{float64(angM2):.1f}deg"
      check angWater < T(5.0)
      check angDp > T(18.0)
      check angM1 > angM0 + T(10.0)
      check angM2 > angM1

    # =========================================================================
    # RHEO-5: Slab+Simd4 vs CSR Fallback Parity
    # =========================================================================
    test "RHEO-5 (" & label & "): Slab+Simd4 vs CSR Fallback Parity (3:1 Bingham + Newtonian + XSPH + Cohesion)":
      proc makeSystem(useSlab: bool): PbfFluidSystem[T] =
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.useSlabSimd = useSlab
        cfg.substeps = 1
        cfg.iterations = 4
        cfg.rheologyMaxIters = 40
        result = initPbfFluid[T](cfg, particleCap = 256)
        var rB = defaultRheology[T]()
        rB.kind = rkBingham; rB.viscosity = T(12.0); rB.yieldStress = T(80.0); rB.regM = T(150.0)
        var rN = defaultRheology[T]()
        rN.kind = rkNewtonian; rN.viscosity = T(2.0)
        let p0 = result.addFluidPhase(FluidPhaseDef[T](restDensity: T(1500.0), xsphViscosity: T(0.03), rheology: rB))
        let p1 = result.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.02), rheology: rN))
        result.setPhaseCohesion(p0, p0, T(0.05))
        result.setPhaseCohesion(p1, p1, T(0.05))
        result.setPhaseCohesion(p0, p1, T(0.005))
        for ix in 0 ..< 4:
          for iy in 0 ..< 8:
            for iz in 0 ..< 4:
              let ph = if iy < 4: p0 else: p1
              let p = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
              let v = vec3(T(ix - 2) * T(0.2), T(0), T(iz - 2) * T(0.15))
              result.addFluidParticle(p, v, ph)

      var fSlab = makeSystem(true)
      var fCsr = makeSystem(false)
      let dt = T(1.0 / 120.0)
      for _ in 0 ..< 5:
        fSlab.step(dt)
        fCsr.step(dt)
      var maxDv = T(0)
      for i in 0 ..< fSlab.vel.len:
        let dv = length(fSlab.vel[i] - fCsr.vel[i])
        if dv > maxDv: maxDv = dv
      echo &"  [RHEO-5 {label}] Slab vs CSR max|dv|={float64(maxDv):.3e} iters={fSlab.lastRheologyIters}/{fCsr.lastRheologyIters}"
      let tol = if isF32: T(1e-5) else: T(1e-13)
      check maxDv < tol

    # =========================================================================
    # RHEO-6: Parallel Determinism & Zero-Alloc
    # =========================================================================
    test "RHEO-6 (" & label & "): Parallel Determinism (Serial == T1 == T4 == T8) & Zero-Alloc":
      proc runDet(nThreads: int; checkAllocs: bool): tuple[hash: uint64; allocStr: string] =
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.substeps = 1
        cfg.iterations = 4
        cfg.granular.enabled = true
        cfg.granular.muStatic = T(0.4)
        cfg.granular.muKinetic = T(0.3)
        cfg.granular.iterations = 2
        var f = initPbfFluid[T](cfg, particleCap = 256)
        var rB = defaultRheology[T]()
        rB.kind = rkBingham; rB.viscosity = T(10.0); rB.yieldStress = T(60.0); rB.regM = T(150.0)
        var rN = defaultRheology[T]()
        rN.kind = rkNewtonian; rN.viscosity = T(2.0)
        let p0 = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1500.0), xsphViscosity: T(0.02), rheology: rB))
        let p1 = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.02), rheology: rN))
        for ix in 0 ..< 4:
          for iy in 0 ..< 8:
            for iz in 0 ..< 4:
              f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp), vec3(T(ix) * T(0.1), T(0), T(0)), if iy < 4: p0 else: p1)
        let dt = T(1.0 / 120.0)
        var pool: ForkJoinPool
        if nThreads > 0:
          pool = initForkJoinPool(nThreads)
        # Warmup 2 steps
        for _ in 0 ..< 2:
          if nThreads > 0: f.stepParallel(dt, pool)
          else: f.step(dt)
        var allocStr = "(n/a)"
        when defined(nimAllocStats):
          let before = getAllocStats()
        for _ in 0 ..< 4:
          if nThreads > 0: f.stepParallel(dt, pool)
          else: f.step(dt)
        when defined(nimAllocStats):
          if checkAllocs:
            let after = getAllocStats()
            allocStr = $(after - before)
        if nThreads > 0:
          pool.shutdown()
        (f.fluidStateHash(), allocStr)

      let rSer = runDet(0, true)
      let rT1 = runDet(1, false)
      let rT4 = runDet(4, true)
      let rT8 = runDet(8, false)
      echo &"  [RHEO-6 {label}] hash={rSer.hash:016X} ser==T1:{rSer.hash==rT1.hash} ser==T4:{rSer.hash==rT4.hash} ser==T8:{rSer.hash==rT8.hash} allocs(ser/T4)={rSer.allocStr}/{rT4.allocStr}"
      check rSer.hash == rT1.hash
      check rSer.hash == rT4.hash
      check rSer.hash == rT8.hash
      when defined(nimAllocStats):
        check rSer.allocStr == "(allocCount: 0, deallocCount: 0)"
        check rT4.allocStr == "(allocCount: 0, deallocCount: 0)"

    # =========================================================================
    # SA-WS-1: 2-Link Articulated Arm Convergence
    # =========================================================================
    test "SA-WS-1 (" & label & "): 2-Link Articulated Arm Warm-Start Convergence & Hit Rate":
      proc runArm(iters: int; warmOn: bool): tuple[q0: T; hitRate: T] =
        let g = vec3(T(0), T(-9.81), T(0))
        let dt = T(1.0 / 120.0)
        var art = initArticulation[T](floatingBase = false)
        let lHe = vec3(T(0.18), T(0.05), T(0.18))
        discard art.addLink(ArtLinkDef[T](
          parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
          xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.50), T(0))),
          mass: T(1.00), com: vec3(T(0.15), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(1.00), lHe),
          hasCollider: true, shape: boxShape(lHe),
          colliderOffset: transform(identityQuat[T](), vec3(T(0.15), T(0), T(0))),
          friction: T(0.7), restitution: T(0.0),
          stiffness: T(200.0), damping: T(18.0), targetPos: T(0),
        ))
        discard art.addLink(ArtLinkDef[T](
          parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
          xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.30), T(0), T(0))),
          mass: T(1.00), com: vec3(T(0.15), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(1.00), lHe),
          hasCollider: true, shape: boxShape(lHe),
          colliderOffset: transform(identityQuat[T](), vec3(T(0.15), T(0), T(0))),
          friction: T(0.7), restitution: T(0.0),
          stiffness: T(140.0), damping: T(14.0), targetPos: T(0),
        ))
        art.finalizeArticulation()
        let mesh = boxTetMesh[T](4, 2, 2, vec3(T(0.36), T(0.14), T(0.20)))
        var sb = initTetSoftBody[T](mesh, T(600.0), T(8.0e4), T(0.32))
        sb.origin = vec3(T(0.30), T(0.625), T(0))
        sb.vertexRadius = T(0.005)
        var softs = @[sb]; var arts = @[art]
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.softArtPgsIters = iters
        mpCfg.enableSoftArtWarmStart = warmOn
        mpCfg.softArtWarmStartScale = T(0.95)
        mpCfg.softArtPosPushFrac = T(0.25)
        mpCfg.softArtFriction = T(0.7)
        mpCfg.softArtRestitution = T(0.0)
        var c = initMultiPhysicsCoupler[T](mpCfg)

        var hits60 = 0; var cts60 = 0
        for step in 0 ..< 240:
          stepSoftBody(softs[0], dt, g)
          stepArticulationSE(arts[0], g, dt)
          resolveSoftArtContacts(c, softs, arts, dt)
          if step >= 180:
            hits60 += c.saWarmHits
            cts60 += c.saWarmPrev.len
        let rate = if cts60 > 0: T(hits60) / T(cts60) else: T(0)
        (arts[0].q[0], rate)

      let ref16 = runArm(16, false)
      let cold2 = runArm(2, false)
      let warm2 = runArm(2, true)
      let errCold = abs(cold2.q0 - ref16.q0)
      let errWarm = abs(warm2.q0 - ref16.q0)
      echo &"  [SA-WS-1 {label}] ref16={float64(ref16.q0):.5f} errCold2={float64(errCold):.5f} errWarm2={float64(errWarm):.5f} ratio={float64(errCold / max(errWarm, T(1e-9))):.1f}x hitRate={float64(warm2.hitRate*T(100)):.1f}%"
      check errWarm < T(5e-4)
      check errCold >= errWarm * T(5.0)
      check warm2.hitRate >= T(0.95)

    # =========================================================================
    # SA-WS-2: 20-deg Inclined Articulated Ramp Static Friction
    # =========================================================================
    test "SA-WS-2 (" & label & "): 20-deg Inclined Articulated Ramp Static Friction":
      let tiltRad = T(20.0 * PI / 180.0)
      proc runRamp(iters: int; warmOn: bool): T =
        let g = vec3(T(0), T(-9.81), T(0))
        let dt = T(1.0 / 120.0)
        var art = initArticulation[T](floatingBase = false)
        let rHe = vec3(T(0.45), T(0.05), T(0.25))
        discard art.addLink(ArtLinkDef[T](
          parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
          xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.50), T(0))),
          mass: T(1.50), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(1.50), rHe),
          hasCollider: true, shape: boxShape(rHe), colliderOffset: identityTransform[T](),
          friction: T(0.75), restitution: T(0.0),
          stiffness: T(150.0), damping: T(12.0), targetPos: -tiltRad,
        ))
        art.finalizeArticulation()
        art.q[0] = -tiltRad
        art.forwardKinematics()
        let mesh = boxTetMesh[T](3, 2, 2, vec3(T(0.20), T(0.14), T(0.18)))
        var sb = initTetSoftBody[T](mesh, T(1200.0), T(8.0e4), T(0.32))
        let nRamp = vec3(sin(tiltRad), cos(tiltRad), T(0))
        sb.origin = vec3(T(0), T(0.50), T(0)) + nRamp * T(0.125)
        sb.vertexRadius = T(0.005)
        let com0 = softCom(sb)
        var softs = @[sb]; var arts = @[art]
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.softArtPgsIters = iters
        mpCfg.enableSoftArtWarmStart = warmOn
        mpCfg.softArtWarmStartScale = T(0.95)
        mpCfg.softArtPosPushFrac = T(0.25)
        mpCfg.softArtFriction = T(0.75)
        mpCfg.softArtRestitution = T(0.0)
        var c = initMultiPhysicsCoupler[T](mpCfg)
        for _ in 0 ..< 240:
          stepSoftBody(softs[0], dt, g)
          stepArticulationSE(arts[0], g, dt)
          resolveSoftArtContacts(c, softs, arts, dt)
        let com1 = softCom(softs[0])
        let downSlopeDir = vec3(cos(tiltRad), -sin(tiltRad), T(0))
        dot(com1 - com0, downSlopeDir)

      let sRef = runRamp(16, false)
      let sCold = runRamp(1, false)
      let sWarm = runRamp(1, true)
      let errCold = abs(sCold - sRef)
      let errWarm = abs(sWarm - sRef)
      echo &"  [SA-WS-2 {label}] slide ref16={float64(sRef):.5f} cold1={float64(sCold):.5f} warm1={float64(sWarm):.5f} errRatio={float64(errCold / max(errWarm, T(1e-9))):.1f}x"
      check errCold >= errWarm * T(5.0)

    # =========================================================================
    # SA-WS-3: Zero-G Conservation & Poisoned Bounce Guard
    # =========================================================================
    test "SA-WS-3 (" & label & "): Zero-G Conservation & Poisoned Bounce Guard":
      let dt = T(1.0 / 120.0)
      let he = vec3(T(0.15), T(0.05), T(0.15))

      # Part A: Zero-G conservation with active warm-start
      var art = initArticulation[T](floatingBase = true)
      discard art.addLink(ArtLinkDef[T](
        parent: -1'i32, jointKind: ajFixed,
        xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
        mass: T(2.5), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(2.5), he),
        hasCollider: true, shape: boxShape(he), colliderOffset: identityTransform[T](),
        friction: T(0.5), restitution: T(0.0),
      ))
      art.finalizeArticulation()
      art.basePos = zeroVec3[T]()
      art.baseVel = spatialVec(vec3(T(0.3), T(0), T(0)), vec3(T(0), T(0.4), T(0)))
      var sb = initTetSoftBody[T](boxTetMesh[T](2, 2, 2, vec3(T(0.12), T(0.12), T(0.12))), T(1000.0), T(4.0e4), T(0.3))
      sb.origin = vec3(T(0.04), T(0.10), T(0.02)); sb.vertexRadius = T(0.005)
      for i in 0 ..< sb.vel.len: sb.vel[i] = vec3(T(-0.08), T(0.25), T(0.05))
      var softs = @[sb]; var arts = @[art]
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.softArtPgsIters = 6
      mpCfg.softArtPosPushFrac = T(0.0)
      mpCfg.softArtRestitution = T(0.0)
      var c = initMultiPhysicsCoupler[T](mpCfg)
      let (pA0, lA0) = totalArtMom(arts[0]); let (pS0, lS0) = totalSoftMom(softs[0])
      let P0 = pA0 + pS0; let L0 = lA0 + lS0
      resolveSoftArtContacts(c, softs, arts, dt)
      resolveSoftArtContacts(c, softs, arts, dt)
      let (pA1, lA1) = totalArtMom(arts[0]); let (pS1, lS1) = totalSoftMom(softs[0])
      let dP = length((pA1 + pS1) - P0)
      let dL = length((lA1 + lS1) - L0)
      check c.saWarmHits > 0

      # Part B: Poisoned cache bounce guard (jn=500, vn0=-2.0, rest=0.75 => exact vOut=1.500)
      var bArt = initArticulation[T](floatingBase = false)
      discard bArt.addLink(ArtLinkDef[T](
        parent: -1'i32, jointKind: ajFixed,
        xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
        mass: T(100.0), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(100.0), he),
        hasCollider: true, shape: boxShape(he), colliderOffset: identityTransform[T](),
        friction: T(0.0), restitution: T(0.75),
      ))
      bArt.finalizeArticulation()
      var bSb = initTetSoftBody[T](boxTetMesh[T](1, 1, 1, vec3(T(0.1), T(0.1), T(0.1))), T(1000.0), T(4.0e4), T(0.3))
      bSb.origin = vec3(T(0), T(0.095), T(0)); bSb.vertexRadius = T(0.005)
      for i in 0 ..< bSb.vel.len: bSb.vel[i] = vec3(T(0), T(-2.0), T(0))
      var bSofts = @[bSb]; var bArts = @[bArt]
      var bCfg = defaultMultiPhysicsConfig[T]()
      bCfg.softArtPgsIters = 4
      bCfg.softArtPosPushFrac = T(0.0)
      bCfg.softArtFriction = T(0.0)
      bCfg.softArtRestitution = T(0.75)
      var bc = initMultiPhysicsCoupler[T](bCfg)
      for v in 0 ..< bSb.localPos.len:
        bc.saWarmPrev.add(SaWarmEntry[T](key: packSaWarmKey(0, 0, 0, v), normal: vec3(T(0), T(1), T(0)), jn: T(500.0)))
      bc.saPrevSubDt = dt
      resolveSoftArtContacts(bc, bSofts, bArts, dt)
      var maxVy = T(-1e9)
      for i in 0 ..< bSofts[0].vel.len:
        if bSofts[0].vel[i].y > maxVy: maxVy = bSofts[0].vel[i].y
      echo &"  [SA-WS-3 {label}] |dP|={float64(dP):.3e} |dL|={float64(dL):.3e} hits={c.saWarmHits} | bounceGuard hits={bc.saWarmHits} vOut={float64(maxVy):.6f}"
      let tol = if isF32: T(1e-5) else: T(1e-12)
      check dP < tol
      check dL < tol
      check bc.saWarmHits == 0
      check abs(maxVy - T(1.5)) < T(1e-4)

    # =========================================================================
    # SA-WS-4: Variable-subDt CFL Jump Spike Elimination & Zero-Alloc
    # =========================================================================
    test "SA-WS-4 (" & label & "): Variable-subDt CFL Jump Spike Elimination & Zero-Alloc":
      proc runJump(maxBiasRate: T; useDtRatio: bool; checkAlloc: bool): tuple[maxVy: T; allocStr: string] =
        let g = vec3(T(0), T(-9.81), T(0))
        let dtSlow = T(1.0 / 120.0)
        let dtFast = T(1.0 / 480.0)
        var art = initArticulation[T](floatingBase = false)
        let platHe = vec3(T(0.30), T(0.06), T(0.30))
        discard art.addLink(ArtLinkDef[T](
          parent: -1'i32, jointKind: ajFixed,
          xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.50), T(0))),
          mass: T(50.0), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(50.0), platHe),
          hasCollider: true, shape: boxShape(platHe), colliderOffset: identityTransform[T](),
          friction: T(0.6), restitution: T(0.0),
        ))
        art.finalizeArticulation()
        var sb = initTetSoftBody[T](boxTetMesh[T](2, 2, 2, vec3(T(0.16), T(0.16), T(0.16))), T(1000.0), T(5.0e4), T(0.3))
        sb.origin = vec3(T(0), T(0.64), T(0)); sb.vertexRadius = T(0.005)
        var softs = @[sb]; var arts = @[art]
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.softArtPgsIters = 4
        mpCfg.softArtMaxBiasRate = maxBiasRate
        mpCfg.softArtUseDtRatio = useDtRatio
        mpCfg.softArtPosPushFrac = T(0.0)
        mpCfg.softArtRestitution = T(0.0)
        var c = initMultiPhysicsCoupler[T](mpCfg)

        for _ in 0 ..< 120:
          stepSoftBody(softs[0], dtSlow, g)
          stepArticulationSE(arts[0], g, dtSlow)
          resolveSoftArtContacts(c, softs, arts, dtSlow)

        var allocStr = "(n/a)"
        when defined(nimAllocStats):
          let before = getAllocStats()
        var peakVy = T(0)
        for _ in 0 ..< 8:
          stepSoftBody(softs[0], dtFast, g)
          stepArticulationSE(arts[0], g, dtFast)
          resolveSoftArtContacts(c, softs, arts, dtFast)
          for v in 0 ..< softs[0].vel.len:
            if softs[0].vel[v].y > peakVy: peakVy = softs[0].vel[v].y
        when defined(nimAllocStats):
          if checkAlloc:
            let after = getAllocStats()
            allocStr = $(after - before)
        (peakVy, allocStr)

      let raw = runJump(T(0.0), false, false)
      let capped = runJump(T(24.0), true, true)
      let reduction = raw.maxVy / max(capped.maxVy, T(1e-9))
      echo &"  [SA-WS-4 {label}] uncapped maxVy={float64(raw.maxVy):.4f} capped24+dtRatio maxVy={float64(capped.maxVy):.4f} reduction={float64(reduction):.2f}x allocs={capped.allocStr}"
      check reduction >= T(2.5)
      when defined(nimAllocStats):
        check capped.allocStr == "(allocCount: 0, deallocCount: 0)"

    # =========================================================================
    # MP-XSPH-1: 10:1 Multiphase Zero-G Conservation (Slab & CSR)
    # =========================================================================
    test "MP-XSPH-1 (" & label & "): 10:1 Multiphase Coupled Cleary XSPH + Cohesion Conservation (Slab & CSR)":
      proc runZeroG(useSlab: bool): T =
        let sp = T(0.05)
        var fCfg = defaultPbfConfig[T](sp)
        fCfg.gravity = zeroVec3[T]()
        fCfg.useSlabSimd = useSlab
        fCfg.substeps = 1
        fCfg.iterations = 4
        var f = initPbfFluid[T](fCfg, particleCap = 256)
        let pH = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(5000.0), xsphViscosity: T(0.08)))
        let pL = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.05)))
        f.setPhaseCohesion(pH, pH, T(0.06))
        f.setPhaseCohesion(pL, pL, T(0.04))
        f.setPhaseCohesion(pH, pL, T(0.01))
        for ix in 0 ..< 4:
          for iy in 0 ..< 4:
            for iz in 0 ..< 4:
              f.addFluidParticle(vec3(T(ix) * sp - T(0.18), T(iy) * sp, T(iz) * sp), vec3(T(1.2), T(0.1), T(0)), pH)
              f.addFluidParticle(vec3(T(ix) * sp + T(0.03), T(iy) * sp, T(iz) * sp), vec3(T(-1.2), T(-0.1), T(0)), pL)

        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = zeroVec3[T]()
        var w = initWorld[T](wCfg)
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.useSlabSimd = useSlab
        mpCfg.enableFluidXsphCohesion = true
        var c = initMultiPhysicsCoupler[T](mpCfg)
        var softs: seq[SoftBody[T]] = @[]
        var arts: seq[Articulation[T]] = @[]

        let (P0, _, _) = totalFluidMomKe(f)
        let dt = T(1.0 / 120.0)
        for _ in 0 ..< 8:
          stepMultiPhysics(c, f, w, softs, arts, zeroVec3[T](), dt)
        let (P1, _, _) = totalFluidMomKe(f)
        length(P1 - P0)

      let dPSlab = runZeroG(true)
      let dPCsr = runZeroG(false)
      echo &"  [MP-XSPH-1 {label}] |dP| Slab={float64(dPSlab):.3e} CSR={float64(dPCsr):.3e}"
      let tol = if isF32: T(1e-4) else: T(1e-11)
      check dPSlab < tol
      check dPCsr < tol

    # =========================================================================
    # MP-XSPH-2: Oil-Water + Submerged Rigid + Soft KE Damping & Buoyant Separation
    # =========================================================================
    test "MP-XSPH-2 (" & label & "): Oil-Water + Rigid + Soft KE Damping & Buoyant Separation":
      proc runOilWater(enableXsphCoh: bool): tuple[ke, yOil, yWater: T] =
        let sp = T(0.05)
        var fCfg = defaultPbfConfig[T](sp)
        fCfg.gravity = vec3(T(0), T(-9.81), T(0))
        fCfg.substeps = 2
        fCfg.iterations = 4
        var f = initPbfFluid[T](fCfg, particleCap = 512)
        let pWater = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.08)))
        let pOil = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.06)))
        f.setPhaseCohesion(pWater, pWater, T(0.05))
        f.setPhaseCohesion(pOil, pOil, T(0.05))
        f.setPhaseCohesion(pWater, pOil, T(0.002))

        # Tank walls
        var walls: seq[Vec3[T]] = @[]
        for ix in -1 .. 6:
          for iz in -1 .. 6:
            walls.add(vec3(T(ix) * sp, T(0), T(iz) * sp))
        for iy in 1 .. 8:
          for ix in -1 .. 6:
            walls.add(vec3(T(ix) * sp, T(iy) * sp, T(-1) * sp))
            walls.add(vec3(T(ix) * sp, T(iy) * sp, T(6) * sp))
          for iz in 0 .. 5:
            walls.add(vec3(T(-1) * sp, T(iy) * sp, T(iz) * sp))
            walls.add(vec3(T(6) * sp, T(iy) * sp, T(iz) * sp))
        f.setStaticBoundaries(walls)

        # Water on bottom (iy = 1..3), Oil on top (iy = 4..5) with slosh velocity perturbation
        for ix in 0 ..< 6:
          for iy in 1 .. 5:
            for iz in 0 ..< 6:
              let ph = if iy <= 3: pWater else: pOil
              let jitter = vec3(T((ix * 7 + iz * 13) mod 5 - 2) * T(0.15), T(0), T((ix * 11 + iy * 3) mod 5 - 2) * T(0.15))
              f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp), jitter, ph)

        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        var w = initWorld[T](wCfg)
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.enableFluidXsphCohesion = enableXsphCoh
        var c = initMultiPhysicsCoupler[T](mpCfg)

        # Submerged rigid cube
        let rHe = vec3(T(0.04), T(0.04), T(0.04))
        let rb = w.createBody(defaultBodyDef(boxShape(rHe), btDynamic, pos = vec3(T(0.125), T(0.18), T(0.125)), mass = T(0.5)))
        c.registerRigid(w, f, rb)

        # Small soft block above
        var sb = initTetSoftBody[T](boxTetMesh[T](1, 1, 1, vec3(T(0.06), T(0.06), T(0.06))), T(600.0), T(3.0e4), T(0.3))
        sb.origin = vec3(T(0.20), T(0.28), T(0.125))
        var softs = @[sb]
        c.registerSoft(softs[0], f)
        var arts: seq[Articulation[T]] = @[]

        let dt = T(1.0 / 60.0)
        for _ in 0 ..< 45:
          stepMultiPhysics(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt)

        let (_, _, ke) = totalFluidMomKe(f)
        var yO = T(0); var nO = 0; var yW = T(0); var nW = 0
        for i in 0 ..< f.pos.len:
          if f.phaseId[i] == pOil: yO += f.pos[i].y; inc nO
          else: yW += f.pos[i].y; inc nW
        (ke, yO / T(max(1, nO)), yW / T(max(1, nW)))

      let base = runOilWater(false)
      let unif = runOilWater(true)
      let dampRatio = base.ke / max(unif.ke, T(1e-9))
      echo &"  [MP-XSPH-2 {label}] KE base={float64(base.ke):.4f} unif={float64(unif.ke):.4f} (damp={float64(dampRatio):.2f}x) yOil={float64(unif.yOil):.4f} yWater={float64(unif.yWater):.4f}"
      check dampRatio >= T(1.8)
      check unif.yOil > unif.yWater

    # =========================================================================
    # MP-XSPH-3: All-3-Pillars Combined 4-Paradigm Determinism & Zero-Alloc
    # =========================================================================
    test "MP-XSPH-3 (" & label & "): Combined 4-Paradigm Determinism (Serial==T1==T4==T8) & Zero-Alloc":
      proc runCombined(nThreads: int; checkAlloc: bool; strictCheck = false; plantSpin = false): tuple[hash: uint64; allocStr: string] =
        let sp = T(0.05)
        var fCfg = defaultPbfConfig[T](sp)
        fCfg.gravity = vec3(T(0), T(-9.81), T(0))
        fCfg.enableCfl = true
        fCfg.cflMinSubsteps = 1
        fCfg.cflMaxSubsteps = 8
        fCfg.iterations = 4
        var f = initPbfFluid[T](fCfg, particleCap = 256)

        var rB = defaultRheology[T]()
        rB.kind = rkBingham; rB.viscosity = T(8.0); rB.yieldStress = T(50.0); rB.regM = T(150.0)
        var rN = defaultRheology[T]()
        rN.kind = rkNewtonian; rN.viscosity = T(1.5)
        let pMud = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1500.0), xsphViscosity: T(0.04), rheology: rB))
        let pOil = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.03), rheology: rN))
        f.setPhaseCohesion(pMud, pMud, T(0.04))
        f.setPhaseCohesion(pOil, pOil, T(0.03))
        f.setPhaseCohesion(pMud, pOil, T(0.005))

        var floorPos: seq[Vec3[T]] = @[]
        for ix in -2 .. 6:
          for iz in -2 .. 6:
            floorPos.add(vec3(T(ix) * sp, T(0), T(iz) * sp))
        f.setStaticBoundaries(floorPos)

        for ix in 0 ..< 4:
          for iy in 1 .. 4:
            for iz in 0 ..< 4:
              f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp), zeroVec3[T](), if iy <= 2: pMud else: pOil)

        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        var w = initWorld[T](wCfg)
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.enableFluidXsphCohesion = true
        mpCfg.enableSoftArtWarmStart = true
        mpCfg.softArtMaxBiasRate = T(24.0)
        mpCfg.softArtUseDtRatio = true
        var c = initMultiPhysicsCoupler[T](mpCfg)

        # Rigid body
        let rHe = vec3(T(0.04), T(0.04), T(0.04))
        let rHandle = w.createBody(defaultBodyDef(boxShape(rHe), btDynamic, pos = vec3(T(0.08), T(0.28), T(0.08)), mass = T(0.6)))
        c.registerRigid(w, f, rHandle)
        # This f64 scene already diverged to NaN before Slice 67. Keep the original
        # determinism and allocation checks in legacy mode; strictCheck verifies
        # that the default policy reports the divergence.
        if T is float64 and not strictCheck:
          w.setNumericalPolicy(npLegacyOff)

        # 2-Link articulation
        var art = initArticulation[T](floatingBase = false)
        let lHe = vec3(T(0.12), T(0.03), T(0.12))
        discard art.addLink(ArtLinkDef[T](
          parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
          xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.40), T(0.25), T(0.08))),
          mass: T(1.0), com: vec3(T(0.10), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(1.0), lHe),
          hasCollider: true, shape: boxShape(lHe),
          colliderOffset: transform(identityQuat[T](), vec3(T(0.10), T(0), T(0))),
          friction: T(0.6), restitution: T(0.0), stiffness: T(120.0), damping: T(12.0), targetPos: T(0),
        ))
        discard art.addLink(ArtLinkDef[T](
          parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
          xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.20), T(0), T(0))),
          mass: T(1.0), com: vec3(T(0.10), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(1.0), lHe),
          hasCollider: true, shape: boxShape(lHe),
          colliderOffset: transform(identityQuat[T](), vec3(T(0.10), T(0), T(0))),
          friction: T(0.6), restitution: T(0.0), stiffness: T(90.0), damping: T(10.0), targetPos: T(0),
        ))
        art.finalizeArticulation()
        var arts = @[art]
        c.registerArt(arts[0], f)

        # Soft body resting on the 2-link arm
        var sb = initTetSoftBody[T](boxTetMesh[T](2, 2, 2, vec3(T(0.16), T(0.10), T(0.12))), T(700.0), T(5.0e4), T(0.3))
        sb.origin = vec3(T(0.55), T(0.34), T(0.08))
        sb.vertexRadius = T(0.005)
        var softs = @[sb]
        c.registerSoft(softs[0], f)

        var pool: ForkJoinPool
        if nThreads > 0:
          pool = initForkJoinPool(nThreads)
        defer:
          if nThreads > 0:
            pool.shutdown()
        let dt = T(1.0 / 60.0)
        # Warmup 3 frames
        for _ in 0 ..< 3:
          if nThreads > 0: stepMultiPhysicsParallel(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt, pool)
          else: stepMultiPhysics(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt)

        if plantSpin:
          # Slice 79: planted, machine-independent divergence (an overflowing spin on rigid body 0).
          discard w.setBodyAngVel(rHandle, vec3(T(1e200), T(1e200), T(1e200)))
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
        (multiPhysicsStateHash(f, w, softs, arts), allocStr)

      if T is float64:
        for nThreads in [0, 4]:
          var caught = false
          try:
            discard runCombined(nThreads, false, strictCheck = true, plantSpin = true)
          except NumericalError as e:
            caught = true
            check e.diagnostic.phase == npPostStep
            check e.diagnostic.fault == nfNonFinite
            check e.diagnostic.subsystem == nsBody
            check e.diagnostic.index == 0
            check $e.diagnostic.field == "angVel"
            check $e.diagnostic.component == "x"
          check caught
        when detLibmEnabled:
          # Slice 79 (Note 317): with the deterministic float64 libm the unplanted scene no longer diverges
          # in these 8 frames on any machine, so strict mode must stay clean for it.
          for nThreads in [0, 4]:
            var raised = false
            try:
              discard runCombined(nThreads, false, strictCheck = true)
            except NumericalError:
              raised = true
            check not raised

      let rSer = runCombined(0, true)
      let rT1 = runCombined(1, false)
      let rT4 = runCombined(4, true)
      let rT8 = runCombined(8, false)
      echo &"  [MP-XSPH-3 {label}] hash={rSer.hash:016X} ser==T1:{rSer.hash==rT1.hash} ser==T4:{rSer.hash==rT4.hash} ser==T8:{rSer.hash==rT8.hash} allocs(ser/T4)={rSer.allocStr}/{rT4.allocStr}"
      check rSer.hash == rT1.hash
      check rSer.hash == rT4.hash
      check rSer.hash == rT8.hash
      when defined(nimAllocStats):
        check rSer.allocStr == "(allocCount: 0, deallocCount: 0)"
        check rT4.allocStr == "(allocCount: 0, deallocCount: 0)"

runSlice19Suite[float64]("f64")
runSlice19Suite[float32]("f32")
