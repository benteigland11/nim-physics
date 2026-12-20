## Build Slice 22 Verification Suite:
##   1. Multi-Phase Thermal Conduction & Mixed Latent Heat (MPT-1, MPT-2)
##   2. Interfacial Hu-Adams CSS Marangoni & Coexistence / Triple Junction (IM-1, IM-2, IM-3)
##   3. Mushy-Zone Darcy-Brinkman & Two-Way Porous Rigid Drag (DB-1, DB-2, DB-3)
##   4. Multi-Physics CFL (Design A, B, A+) & Combined Real-PBF Determinism + Zero-Alloc (CFL-1, DET-1)
##
## Runs every gate in both float64 and float32.

import std/[unittest, math, strformat]
import ../src/nim_physics

proc totalFluidMom[T: SomeFloat](f: PbfFluidSystem[T]): tuple[P, L: Vec3[T]] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let v = f.vel[i]
    P = P + v * m
    L = L + cross(f.pos[i], v * m)
  (P, L)

proc totalRigidMomFull[T: SomeFloat](w: PhysicsWorld[T]): tuple[P, L: Vec3[T], KE: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var KE = T(0)
  for i in 0 ..< w.arena.sims.len:
    let sim = w.arena.sims[i]
    if sim.invMass <= T(0): continue
    let st = w.arena.states[i]
    let m = T(1) / sim.invMass
    let R = toMat3(sim.rot)
    let Rt = transpose(R)
    let wBody = Rt * st.angVel
    let ibx = if sim.invInertiaBody.x > T(0): T(1) / sim.invInertiaBody.x else: T(0)
    let iby = if sim.invInertiaBody.y > T(0): T(1) / sim.invInertiaBody.y else: T(0)
    let ibz = if sim.invInertiaBody.z > T(0): T(1) / sim.invInertiaBody.z else: T(0)
    let Lspin = R * vec3(ibx * wBody.x, iby * wBody.y, ibz * wBody.z)
    P = P + st.linVel * m
    L = L + cross(sim.pos, st.linVel * m) + Lspin
    KE += T(0.5) * m * lengthSq(st.linVel) + T(0.5) * dot(st.angVel, Lspin)
  (P, L, KE)

proc totalFluidKE[T: SomeFloat](f: PbfFluidSystem[T]): T =
  var ke = T(0)
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    ke += T(0.5) * m * lengthSq(f.vel[i])
  ke

proc thomasSolve[T: SomeFloat](a, b, cc, d: seq[T]): seq[T] =
  let n = b.len
  var cp = newSeq[T](n); var dp = newSeq[T](n)
  cp[0] = cc[0] / b[0]; dp[0] = d[0] / b[0]
  for i in 1 ..< n:
    let m = b[i] - a[i] * cp[i - 1]
    cp[i] = cc[i] / m
    dp[i] = (d[i] - a[i] * dp[i - 1]) / m
  result = newSeq[T](n)
  result[n - 1] = dp[n - 1]
  for i in countdown(n - 2, 0): result[i] = dp[i] - cp[i] * result[i + 1]

proc runSlice22Gates[T: SomeFloat](label: string) =
  suite "Slice 22 — Multi-Phase Thermal, Interfacial CSS, Darcy-Brinkman & Multi-Physics CFL (" & label & ")":

    test "MPT-1: Multi-phase composite slab (10:1 k, 5:1 rho, 8:1 cp) steady state":
      let dx = T(0.05)
      let nx = 20
      let ny = 4
      let nz = 4
      let L = T(nx) * dx
      let k0 = T(1.0); let k1 = T(10.0)
      let tL = T(300.0); let tR = T(400.0)
      let tIfExact = (k0 * tL + k1 * tR) / (k0 + k1) # 390.90909...
      var cfg = defaultPbfConfig[T](dx)
      cfg.restDensity = T(1000)
      cfg.thermalTol = when T is float32: T(1e-6) else: T(1e-12)
      cfg.thermalMaxIters = 200
      var f = initPbfFluid[T](cfg, 4096)
      var p0 = FluidPhaseDef[T](restDensity: T(1000))
      var p1 = FluidPhaseDef[T](restDensity: T(5000))
      p0.thermal = defaultThermalPhase[T]()
      p1.thermal = defaultThermalPhase[T]()
      p0.thermal.enabled = true; p0.thermal.conductivity = k0; p0.thermal.specificHeat = T(4000)
      p1.thermal.enabled = true; p1.thermal.conductivity = k1; p1.thermal.specificHeat = T(500)
      discard f.addFluidPhase(p0)
      discard f.addFluidPhase(p1)
      for ix in 0 ..< nx:
        for iy in 0 ..< ny:
          for iz in 0 ..< nz:
            let p = vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
            f.addFluidParticle(p, zeroVec3[T](), if ix < nx div 2: 0'u16 else: 1'u16)
      var sbPts: seq[Vec3[T]] = @[]
      var sbTmp: seq[T] = @[]
      for ix in -3 .. -1:
        for iy in 0 ..< ny:
          for iz in 0 ..< nz:
            sbPts.add(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
            sbTmp.add(tL)
      for ix in nx ..< nx + 3:
        for iy in 0 ..< ny:
          for iz in 0 ..< nz:
            sbPts.add(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
            sbTmp.add(tR)
      f.setStaticBoundaries(sbPts)
      for b in 0 ..< sbPts.len: f.staticBoundaryPsi[b] = T(1000) * dx * dx * dx
      f.staticBoundaryTemp = sbTmp; f.staticBoundaryConductivity = T(1e6)
      let nf = f.pos.len
      f.reserveFluidScratch(nf, sbPts.len, 0)
      f.initThermalState(T(350))
      f.prepareFluidNeighbors()
      var totIters = 0
      for _ in 0 ..< 60:
        totIters += applyThermalImplicitPcg(f, T(1e6), true, nil)
      var err2 = 0.0; var ref2 = 0.0
      var t10Sum = 0.0; var c10 = 0
      var t11Sum = 0.0; var c11 = 0
      for i in 0 ..< nf:
        let x = f.pos[i].x
        let tEx =
          if x < T(0.5) * L:
            tL + (tIfExact - tL) * (x / (T(0.5) * L))
          else:
            tIfExact + (tR - tIfExact) * ((x - T(0.5) * L) / (T(0.5) * L))
        let d = float(f.temp[i] - tEx)
        err2 += d * d
        ref2 += float(tEx - tL) * float(tEx - tL)
        if abs(x - (T(nx div 2) + T(0.5)) * dx) < T(1e-4):
          t10Sum += float(f.temp[i]); inc c10
        elif abs(x - (T(nx div 2 + 1) + T(0.5)) * dx) < T(1e-4):
          t11Sum += float(f.temp[i]); inc c11
      let l2Rel = sqrt(err2 / ref2)
      let t10 = t10Sum / float(c10); let t11 = t11Sum / float(c11)
      let tIfMean = t10 - 0.5 * (t11 - t10) # linear extrapolation to interface x = 0.5*L
      echo &"  [{label}] MPT-1: L2_rel={l2Rel:.4e}, T_if={tIfMean:.4f} K (exact {float(tIfExact):.4f} K), iters={totIters}"
      let tol = when T is float32: 2e-3 else: 1e-3
      check l2Rel <= tol
      check abs(tIfMean - float(tIfExact)) <= 0.5

    test "MPT-2: Mixed latent-heat enthalpy conservation + T=1/4/8 determinism":
      proc runMixedLatent(threads: int): tuple[relDh: float, hash: uint64, maxPic: int] =
        let dx = T(0.05)
        var cfg = defaultPbfConfig[T](dx)
        cfg.thermalTol = when T is float32: T(1e-6) else: T(1e-12)
        var f = initPbfFluid[T](cfg, 1024)
        var p0 = FluidPhaseDef[T](restDensity: T(1000))
        var p1 = FluidPhaseDef[T](restDensity: T(1500))
        p0.thermal = defaultThermalPhase[T]()
        p1.thermal = defaultThermalPhase[T]()
        p0.thermal.enabled = true; p0.thermal.conductivity = T(2.0); p0.thermal.specificHeat = T(2000)
        p0.thermal.latentHeat = T(5e4); p0.thermal.tSolidus = T(272.0); p0.thermal.tLiquidus = T(274.0)
        p1.thermal.enabled = true; p1.thermal.conductivity = T(5.0); p1.thermal.specificHeat = T(1000)
        p1.thermal.latentHeat = T(0)
        discard f.addFluidPhase(p0)
        discard f.addFluidPhase(p1)
        for ix in 0 ..< 10:
          for iy in 0 ..< 4:
            for iz in 0 ..< 4:
              let p = vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
              f.addFluidParticle(p, zeroVec3[T](), if ix < 5: 0'u16 else: 1'u16)
        let nf = f.pos.len
        f.reserveFluidScratch(nf, 0, 0)
        f.initThermalState(T(273))
        for i in 0 ..< nf:
          f.setParticleTemperature(i, if f.phaseId[i] == 0: T(273) else: T(340))
        f.prepareFluidNeighbors()
        var h0 = 0.0
        for i in 0 ..< nf: h0 += float(f.pMass[i]) * float(f.enthalpy[i])
        var maxPic = 0
        if threads == 0:
          for _ in 0 ..< 30:
            discard applyThermalImplicitPcg(f, T(5.0), true, nil)
            maxPic = max(maxPic, f.lastThermalPicardIters)
        else:
          var pool = initForkJoinPool(threads)
          defer: pool.shutdown()
          for _ in 0 ..< 30:
            discard applyThermalImplicitPcg(f, T(5.0), true, addr pool)
            maxPic = max(maxPic, f.lastThermalPicardIters)
        var h1 = 0.0
        for i in 0 ..< nf: h1 += float(f.pMass[i]) * float(f.enthalpy[i])
        (abs(h1 - h0) / abs(h0), fluidStateHash(f), maxPic)

      let rSer = runMixedLatent(0)
      let rT1 = runMixedLatent(1)
      let rT4 = runMixedLatent(4)
      let rT8 = runMixedLatent(8)
      echo &"  [{label}] MPT-2: |dH|/H={rSer.relDh:.3e}, maxPicard={rSer.maxPic}, hash=0x{rSer.hash:016x}"
      let dhTol = when T is float32: 1e-6 else: 1e-12
      check rSer.relDh <= dhTol
      check rSer.hash == rT1.hash
      check rSer.hash == rT4.hash
      check rSer.hash == rT8.hash

    test "IM-1: Density-ratio-invariant interfacial CSS (immersed droplet rho=1 vs 10 + free two-phase droplet)":
      proc evalImmersedDroplet(rhoRatio: T): tuple[radSum, momErr: float] =
        let sp = T(0.05)
        let n = 14
        let L = T(n) * sp
        let R = T(0.18)
        let c = vec3(L * T(0.5), L * T(0.5), L * T(0.5))
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000)
        cfg.gravity = zeroVec3[T]()
        var f = initPbfFluid[T](cfg, 4096)
        var ph0 = FluidPhaseDef[T](restDensity: T(1000))
        var ph1 = FluidPhaseDef[T](restDensity: T(1000) * rhoRatio)
        ph0.marangoni = defaultMarangoni[T]()
        ph1.marangoni = defaultMarangoni[T]()
        discard f.addFluidPhase(ph0)
        discard f.addFluidPhase(ph1)
        var pair = defaultInterfacialTensionPair[T]()
        pair.sigma0 = T(0.05)
        pair.sigmaT = T(0)
        f.setPhaseInterfacialTension(0'u16, 1'u16, pair)
        for ix in 0 ..< n:
          for iy in 0 ..< n:
            for iz in 0 ..< n:
              let p = vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp)
              f.addFluidParticle(p, zeroVec3[T](), if length(p - c) < R: 1'u16 else: 0'u16)
        let nf = f.pos.len
        f.reserveFluidScratch(nf, 0, 0)
        f.initThermalState(T(300))
        f.prepareFluidNeighbors()
        # Set exact SPH volume-based density rho_i = m_i * sum_j W_ij (uniform interior)
        let vol0 = sp * sp * sp
        for i in 0 ..< nf:
          f.scratch.rho[i] = f.pMass[i] / vol0
        computeSurfaceUnityGrad(f, true, nil)
        applyMarangoniCss(f, T(1.0), true, nil)
        var sumF = zeroVec3[T]()
        var rad = 0.0
        for i in 0 ..< nf:
          let fi = f.vel[i] * f.pMass[i]
          sumF = sumF + fi
          let d = f.pos[i] - c
          let dl = length(d)
          if dl > T(1e-12) and dl < R + T(2.5) * sp:
            rad += float(dot(fi, d / dl))
        (rad, float(length(sumF)))

      let d1 = evalImmersedDroplet(T(1.0))
      let d10 = evalImmersedDroplet(T(10.0))
      let exactLaplace = -8.0 * PI * 0.18 * 0.05 # -2*sigma/R * (4*pi*R^2) = -8*pi*R*sigma = -0.226195 N
      let relErr1 = abs(d1.radSum - exactLaplace) / abs(exactLaplace)
      let relDiffRatio = abs(d10.radSum - d1.radSum) / abs(d1.radSum)

      # Free two-phase droplet in vacuum (lower hemisphere phase 0, upper hemisphere phase 1)
      proc evalFreeTwoPhase(rhoRatio: T): float =
        let sp = T(0.05)
        let R = T(0.18)
        let c = vec3(T(0.35), T(0.35), T(0.35))
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000)
        var f = initPbfFluid[T](cfg, 1024)
        var ph0 = FluidPhaseDef[T](restDensity: T(1000))
        var ph1 = FluidPhaseDef[T](restDensity: T(1000) * rhoRatio)
        ph0.marangoni = defaultMarangoni[T](); ph0.marangoni.kind = mkConservativeCss; ph0.marangoni.sigmaT = T(-0.001); ph0.marangoni.tRef = T(300)
        ph1.marangoni = defaultMarangoni[T](); ph1.marangoni.kind = mkConservativeCss; ph1.marangoni.sigmaT = T(-0.001); ph1.marangoni.tRef = T(300)
        discard f.addFluidPhase(ph0)
        discard f.addFluidPhase(ph1)
        for ix in 0 ..< 14:
          for iy in 0 ..< 14:
            for iz in 0 ..< 14:
              let p = vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp)
              if length(p - c) < R:
                f.addFluidParticle(p, zeroVec3[T](), if p.y < c.y: 0'u16 else: 1'u16)
        let nf = f.pos.len
        f.reserveFluidScratch(nf, 0, 0)
        f.initThermalState(T(350)) # uniform |dSigma| = 0.05
        f.prepareFluidNeighbors()
        # Geometric SPH volume V_i = 1 / sum W_ij
        for i in 0 ..< nf:
          var sW = evalW(f.kernel, T(0))
          for j in 0 ..< nf:
            if j != i:
              let r = length(f.pos[i] - f.pos[j])
              if r < f.kernel.h: sW += evalW(f.kernel, r)
          f.scratch.rho[i] = f.pMass[i] * sW
        computeSurfaceUnityGrad(f, true, nil)
        applyMarangoniCss(f, T(1.0), true, nil)
        var rad = 0.0
        for i in 0 ..< nf:
          let fi = f.vel[i] * f.pMass[i]
          let d = f.pos[i] - c
          let dl = length(d)
          if dl > T(1e-12):
            rad += float(dot(fi, d / dl))
        rad

      let free1 = evalFreeTwoPhase(T(1.0))
      let free10 = evalFreeTwoPhase(T(10.0))
      let freeRelDiff = abs(free10 - free1) / abs(free1)
      echo &"  [{label}] IM-1: immersed rad1={d1.radSum:.5e} rad10={d10.radSum:.5e} (err={relErr1*100:.2f}%, |sumF|={d10.momErr:.2e}), free rad1={free1:.5e} rad10={free10:.5e} (relDiff={freeRelDiff:.2e})"
      let momTol = when T is float32: 1e-7 else: 1e-14
      check relErr1 <= 0.13
      check relDiffRatio <= 1e-5
      check d1.momErr <= momTol
      check d10.momErr <= momTol
      check freeRelDiff <= 1e-5

    test "IM-2: Interfacial Marangoni traction magnitude & YGB direction (cold-pole traction, hot-pole migration)":
      let sp = T(0.05)
      let n = 14
      let L = T(n) * sp
      let R = T(0.18)
      let c = vec3(L * T(0.5), L * T(0.5), L * T(0.5))
      let G = T(100.0) # K/m linear gradient in +x
      let sigmaT = T(-0.001)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(1000)
      var f = initPbfFluid[T](cfg, 4096)
      var ph0 = FluidPhaseDef[T](restDensity: T(1000))
      var ph1 = FluidPhaseDef[T](restDensity: T(1000))
      ph0.marangoni = defaultMarangoni[T]()
      ph1.marangoni = defaultMarangoni[T]()
      discard f.addFluidPhase(ph0)
      discard f.addFluidPhase(ph1)
      var pair = defaultInterfacialTensionPair[T]()
      pair.sigma0 = T(0.05)
      pair.sigmaT = sigmaT
      pair.tRef = T(300)
      f.setPhaseInterfacialTension(0'u16, 1'u16, pair)
      for ix in 0 ..< n:
        for iy in 0 ..< n:
          for iz in 0 ..< n:
            let p = vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp)
            f.addFluidParticle(p, zeroVec3[T](), if length(p - c) < R: 1'u16 else: 0'u16)
      let nf = f.pos.len
      f.reserveFluidScratch(nf, 0, 0)
      f.initThermalState(T(300))
      for i in 0 ..< nf:
        f.setParticleTemperature(i, T(300) + G * (f.pos[i].x - c.x))
      f.prepareFluidNeighbors()
      let vol0 = sp * sp * sp
      for i in 0 ..< nf:
        f.scratch.rho[i] = f.pMass[i] / vol0
      computeSurfaceUnityGrad(f, true, nil)
      applyMarangoniCss(f, T(1.0), true, nil)
      # Tangential traction integral over the interfacial band around the droplet
      var fxDrop = 0.0
      var fxIfaceTang = 0.0
      var fxShell = 0.0
      for i in 0 ..< nf:
        let fi = f.vel[i] * f.pMass[i]
        let d = f.pos[i] - c
        let dl = length(d)
        if dl > T(1e-12) and abs(dl - R) < T(2.5) * sp:
          let nr = d / dl
          let ft = fi - nr * dot(fi, nr)
          fxIfaceTang += float(ft.x)
          if f.phaseId[i] == 1:
            fxDrop += float(fi.x)
          else:
            fxShell += float(fi.x)
      let exactTang = (8.0 / 3.0) * PI * float(R * R) * float(sigmaT) * float(G) # negative (-x, toward cold pole)
      let relErr = abs(fxIfaceTang - exactTang) / abs(exactTang)
      echo &"  [{label}] IM-2: tang_x={fxIfaceTang:.5e} (exact {exactTang:.5e}, err={relErr*100:.2f}%), drop_x={fxDrop:.5e}, shell_x={fxShell:.5e}"
      check relErr <= 0.20
      check fxIfaceTang < 0.0 # cold-pole tangential traction (-x)
      # Note: droplet interior feels recoil (+x, hot-pole migration) while outer shell gets pulled toward cold pole (-x)
      check fxShell < 0.0

    test "IM-3: Coexistence (free-surface + liquid-liquid areas), immersed droplet free-surface-only == 0, 3-phase triple junction conservation":
      # Part A: Immersed droplet with free-surface Marangoni ONLY => droplet force == 0 (Trap 1)
      let sp = T(0.05)
      let n = 14
      let L = T(n) * sp
      let R = T(0.18)
      let c = vec3(L * T(0.5), L * T(0.5), L * T(0.5))
      block:
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000)
        var f = initPbfFluid[T](cfg, 4096)
        var ph0 = FluidPhaseDef[T](restDensity: T(1000))
        var ph1 = FluidPhaseDef[T](restDensity: T(1000))
        ph0.marangoni = defaultMarangoni[T](); ph0.marangoni.kind = mkConservativeCss; ph0.marangoni.sigmaT = T(-0.001); ph0.marangoni.tRef = T(300)
        ph1.marangoni = defaultMarangoni[T](); ph1.marangoni.kind = mkConservativeCss; ph1.marangoni.sigmaT = T(-0.001); ph1.marangoni.tRef = T(300)
        discard f.addFluidPhase(ph0)
        discard f.addFluidPhase(ph1)
        for ix in 0 ..< n:
          for iy in 0 ..< n:
            for iz in 0 ..< n:
              let p = vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp)
              f.addFluidParticle(p, zeroVec3[T](), if length(p - c) < R: 1'u16 else: 0'u16)
        let nf = f.pos.len
        f.reserveFluidScratch(nf, 0, 0)
        f.initThermalState(T(350))
        f.prepareFluidNeighbors()
        computeSurfaceUnityGrad(f, true, nil)
        applyMarangoniCss(f, T(1.0), true, nil)
        var dropAbs = 0.0
        for i in 0 ..< nf:
          if f.phaseId[i] == 1:
            dropAbs += float(length(f.vel[i] * f.pMass[i]))
        check dropAbs == 0.0

      # Part B: Free-surface + liquid-liquid area integrals (factor 2 vs factor 1)
      block:
        let nx = 14; let ny = 10; let nz = 14
        let cTop = vec3(T(nx) * sp * T(0.5), T(ny) * sp, T(nz) * sp * T(0.5))
        let rDrop = T(0.18)
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000)
        var f = initPbfFluid[T](cfg, 4096)
        var ph0 = FluidPhaseDef[T](restDensity: T(1000))
        var ph1 = FluidPhaseDef[T](restDensity: T(2000))
        ph0.marangoni = defaultMarangoni[T]()
        ph1.marangoni = defaultMarangoni[T]()
        discard f.addFluidPhase(ph0)
        discard f.addFluidPhase(ph1)
        for ix in 0 ..< nx:
          for iy in 0 ..< ny:
            for iz in 0 ..< nz:
              let p = vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp)
              let inside = length(p - cTop) < rDrop
              f.addFluidParticle(p, zeroVec3[T](), if inside: 1'u16 else: 0'u16)
        # 3-layer static bottom & side walls with uniform psi_b = rho0 * vol0 so only top y = ny*sp is free surface
        var sbPts: seq[Vec3[T]] = @[]
        for ix in -3 ..< nx + 3:
          for iy in -3 ..< ny:
            for iz in -3 ..< nz + 3:
              if ix >= 0 and ix < nx and iy >= 0 and iz >= 0 and iz < nz: continue
              sbPts.add(vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp))
        f.setStaticBoundaries(sbPts)
        let vol0 = sp * sp * sp
        for b in 0 ..< sbPts.len: f.staticBoundaryPsi[b] = T(1000) * vol0
        let nf = f.pos.len
        f.reserveFluidScratch(nf, sbPts.len, 0)
        f.prepareFluidNeighbors()
        for i in 0 ..< nf: f.scratch.rho[i] = f.pMass[i] / vol0
        computeSurfaceUnityGrad(f, true, nil)
        var areaFs = 0.0
        var areaLl = 0.0
        let margin = T(2.0) * sp
        let xMax = T(nx) * sp; let zMax = T(nz) * sp
        for i in 0 ..< nf:
          let p = f.pos[i]
          if p.x >= margin and p.x <= xMax - margin and p.z >= margin and p.z <= zMax - margin:
            let g1 = vec3(f.scratch.surfGrad1X[i], f.scratch.surfGrad1Y[i], f.scratch.surfGrad1Z[i])
            areaFs += float(vol0 * T(2) * length(g1))
          # liquid-liquid foreign gradient (no factor 2); hemisphere fully inside interior
          var gf = zeroVec3[T]()
          let cnt = int(f.scratch.ffSlab.counts[i])
          let base = i * int(f.scratch.ffSlab.maxSlab)
          for k in 0 ..< min(cnt, int(f.scratch.ffSlab.maxSlab)):
            let j = int(f.scratch.ffSlab.slab[base + k])
            if j != i and f.phaseId[j] != f.phaseId[i]:
              let rv = f.pos[i] - f.pos[j]
              let r = length(rv)
              if r < f.kernel.h and r > T(1e-12):
                gf = gf + evalGradW(f.kernel, rv, r) * vol0
          areaLl += float(vol0 * length(gf))
        let exactFs = float((xMax - T(2) * margin) * (zMax - T(2) * margin)) # 0.5 * 0.5 = 0.25 m^2
        let exactLl = 2.0 * PI * float(rDrop * rDrop) # hemisphere 2*pi*R^2 = 0.14137 m^2
        let errFs = abs(areaFs - exactFs) / exactFs
        let errLl = abs(areaLl - exactLl) / exactLl
        echo &"  [{label}] IM-3a: areaFs={areaFs:.4f} (exact {exactFs:.4f}, err={errFs*100:.2f}%), areaLl={areaLl:.4f} (exact {exactLl:.4f}, err={errLl*100:.2f}%)"
        check errFs <= 0.03
        check errLl <= 0.06

      # Part C: 3-phase triple junction with asymmetric (sigma01, sigma12, sigma20) -> exact momentum conservation
      block:
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000)
        var f = initPbfFluid[T](cfg, 2048)
        for rho in [T(1000), T(2000), T(4000)]:
          var ph = FluidPhaseDef[T](restDensity: rho)
          ph.marangoni = defaultMarangoni[T]()
          ph.marangoni.kind = mkConservativeCss
          ph.marangoni.sigmaT = T(-0.0005)
          ph.marangoni.tRef = T(300)
          discard f.addFluidPhase(ph)
        var p01 = defaultInterfacialTensionPair[T](); p01.sigma0 = T(0.03); p01.sigmaT = T(-0.0002); p01.tRef = T(300)
        var p12 = defaultInterfacialTensionPair[T](); p12.sigma0 = T(0.07); p12.sigmaT = T(-0.0004); p12.tRef = T(300)
        var p20 = defaultInterfacialTensionPair[T](); p20.sigma0 = T(0.05); p20.sigmaT = T(-0.0003); p20.tRef = T(300)
        f.setPhaseInterfacialTension(0'u16, 1'u16, p01)
        f.setPhaseInterfacialTension(1'u16, 2'u16, p12)
        f.setPhaseInterfacialTension(2'u16, 0'u16, p20)
        for ix in 0 ..< 10:
          for iy in 0 ..< 10:
            for iz in 0 ..< 6:
              let p = vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp)
              let pid =
                if iy < 5: 0'u16
                elif ix < 5: 1'u16
                else: 2'u16
              f.addFluidParticle(p, zeroVec3[T](), pid)
        let nf = f.pos.len
        f.reserveFluidScratch(nf, 0, 0)
        f.initThermalState(T(300))
        for i in 0 ..< nf:
          f.setParticleTemperature(i, T(300) + T(40) * f.pos[i].x)
        f.prepareFluidNeighbors()
        computeSurfaceUnityGrad(f, true, nil)
        applyMarangoniCss(f, T(0.01), true, nil)
        let (P, _) = totalFluidMom(f)
        let pNorm = float(length(P))
        echo &"  [{label}] IM-3b 3-phase triple junction: |sum F*dt|={pNorm:.3e}"
        let tol = when T is float32: 1e-7 else: 1e-14
        check pNorm <= tol

    test "DB-1: Monolithic Darcy-Brinkman vs operator splitting (Da = 0.01 and 0.001) + live PCG diagonal check":
      let H = T(1); let nn = 40; let dy = H / T(nn + 1); let nu = T(1); let gF = T(1); let dt = T(0.05)
      for da in [T(0.01), T(0.001)]:
        let alpha = nu / (da * H * H)
        var exact = newSeq[T](nn)
        let kk = sqrt(alpha / nu)
        for i in 0 ..< nn:
          let y = T(i + 1) * dy
          exact[i] = gF / alpha * (T(1) - cosh(kk * (y - H * T(0.5))) / cosh(kk * H * T(0.5)))
        proc step1d(u: seq[T]; addAlpha: T): seq[T] =
          var a = newSeq[T](nn); var b = newSeq[T](nn); var c = newSeq[T](nn); var d = newSeq[T](nn)
          for i in 0 ..< nn:
            a[i] = -nu / (dy * dy); c[i] = -nu / (dy * dy)
            b[i] = T(1) / dt + T(2) * nu / (dy * dy) + addAlpha
            d[i] = u[i] / dt + gF
          thomasSolve(a, b, c, d)
        var uM = newSeq[T](nn); var uS = newSeq[T](nn)
        for _ in 0 ..< 8000:
          uM = step1d(uM, alpha)
          uS = step1d(uS, T(0))
          for i in 0 ..< nn: uS[i] = uS[i] / (T(1) + dt * alpha)
        var eM = 0.0; var eS = 0.0; var eR = 0.0
        for i in 0 ..< nn:
          eM += float((uM[i] - exact[i]) * (uM[i] - exact[i]))
          eS += float((uS[i] - exact[i]) * (uS[i] - exact[i]))
          eR += float(exact[i] * exact[i])
        let l2M = sqrt(eM / eR)
        let l2S = sqrt(eS / eR)
        echo &"  [{label}] DB-1 Da={float(da):.3f}: monolithic L2={l2M*100:.3f}%, split L2={l2S*100:.3f}%"
        check l2M <= 0.01
        check l2S >= 0.30

      # Verify live applyRheologyImplicitPcg with both Newtonian viscosity + Carman-Kozeny Darcy
      block:
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000)
        cfg.rheology = defaultRheology[T]()
        cfg.rheology.kind = rkNewtonian
        cfg.rheology.viscosity = T(1.0)
        cfg.thermal = defaultThermalPhase[T]()
        cfg.thermal.enabled = true; cfg.thermal.latentHeat = T(1e4)
        cfg.thermal.tSolidus = T(299); cfg.thermal.tLiquidus = T(301)
        cfg.darcy = defaultDarcyPorous[T]()
        cfg.darcy.kind = dpkMushyCarmanKozeny
        cfg.darcy.mushyCoeff = T(1.6e6)
        cfg.darcy.mushyEps = T(1e-3)
        var f = initPbfFluid[T](cfg, 128)
        for ix in 0 ..< 4:
          for iy in 0 ..< 4:
            for iz in 0 ..< 4:
              f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp), vec3(T(1.0), T(0), T(0)))
        f.initThermalState(T(300)) # fl = 0.5
        f.prepareFluidNeighbors()
        let iters = applyRheologyImplicitPcg(f, T(0.01), true, nil)
        let alphaD = evalCarmanKozenyAlpha(cfg.darcy, T(0.5), T(1000))
        let expectedUniform = T(1.0) / (T(1.0) + T(0.01) * alphaD)
        let relDiff = abs(float(f.vel[0].x - expectedUniform)) / float(expectedUniform)
        check iters >= 1
        check relDiff <= (when T is float32: 1e-4 else: 1e-8)

    test "DB-2: Carman-Kozeny arrest, Darcy-only gating (Trap 14), Citardauq exactness & rest-density alpha_D (Trap 15)":
      # 1. Citardauq exactness for nonlinear Darcy-Forchheimer
      let u0 = vec3(T(3.0), T(-4.0), T(0.0))
      let dtC = T(0.01); let aD = T(500.0); let bF = T(25.0); let sw = T(2.5)
      let u1 = solveImplicitDarcyForchheimer(u0, dtC, aD, bF, sw)
      let s0 = length(u0); let s1 = length(u1)
      let resid = abs(s1 + dtC * sw * (aD * s1 + bF * s1 * s1) - s0) / s0
      let resTol = when T is float32: 1e-5 else: 1e-12
      check resid <= resTol

      # 2. Extreme A_mush = 1e8, fl = 0 stays finite even in float32
      var dExt = defaultDarcyPorous[T]()
      dExt.kind = dpkMushyCarmanKozeny; dExt.mushyCoeff = T(1e8); dExt.mushyEps = T(1e-4)
      let aExt = evalCarmanKozenyAlpha(dExt, T(0), T(1000))
      let uExt = solveImplicitDarcyForchheimer(vec3(T(1), T(0), T(0)), T(0.01), aExt, T(0), T(1))
      check classify(uExt.x) notin {fcNan, fcInf, fcNegInf}
      check uExt.x > T(0) and uExt.x < T(1e-6)

      # 3. Darcy-only (NO rheology) fluid MUST be arrested (Trap 14) + phase rest density used (Trap 15)
      let sp = T(0.05)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(6093) # liquid gallium
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      cfg.rheology = defaultRheology[T]() # rkNone!
      cfg.thermal = defaultThermalPhase[T]()
      cfg.thermal.enabled = true; cfg.thermal.latentHeat = T(80160)
      cfg.thermal.tSolidus = T(302.5); cfg.thermal.tLiquidus = T(303.5)
      cfg.darcy = defaultDarcyPorous[T]()
      cfg.darcy.kind = dpkMushyCarmanKozeny; cfg.darcy.mushyCoeff = T(1.6e6); cfg.darcy.mushyEps = T(1e-3)
      var f = initPbfFluid[T](cfg, 64)
      f.addFluidParticle(vec3(T(0), T(0), T(0)), vec3(T(1.0), T(0), T(0)))
      f.initThermalState(T(300.0)) # fully solid fl = 0
      # Artificially set scratch.rho to 0.5*rho0 to prove updateDarcyAlpha uses restDensity, NOT scratch.rho
      f.scratch.rho[0] = T(0.5) * T(6093)
      check not f.hasActiveRheology()
      check f.hasActiveDarcy()
      check f.hasActiveImplicitVelocitySolve()
      discard applyRheologyImplicitPcg(f, T(0.01), true, nil)
      let expectedAlpha = evalCarmanKozenyAlpha(cfg.darcy, T(0), T(6093))
      check abs(float(f.scratch.darcyAlpha[0] - expectedAlpha)) / float(expectedAlpha) <= 1e-6
      let vArrest = float(length(f.vel[0]))
      echo &"  [{label}] DB-2: gallium fl=0 |v1|={vArrest:.4e} m/s, Citardauq resid={resid:.3e}, ext_finite=true"
      check vArrest < 1e-3

    test "DB-3: Two-way porous rigid drag conservation (GS & per-body Jacobi, m_f = 5 M_B, dt*alpha = 100)":
      for useJac in [false, true]:
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000)
        cfg.gravity = zeroVec3[T]()
        cfg.xsphViscosity = T(0); cfg.vorticityEps = T(0)
        cfg.rheology = defaultRheology[T]()
        cfg.rheology.viscosity = T(1.0) # used for alphaD = mu / (rho0 * K)
        var f = initPbfFluid[T](cfg, 128)
        let mf = f.particleMass
        let n0 = 24; let n1 = 8
        let totalFluidMass = mf * T(n0 + n1)
        let mB = totalFluidMass / T(5.0) / T(2.0) # m_f = 5 * (2 M_B)

        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = zeroVec3[T]()
        let he = vec3(T(0.06), T(0.06), T(0.06))
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.enableFluidXsphCohesion = false
        mpCfg.porousUseJacobi = useJac
        # dt = 0.01, alpha_D = 100 / dt = 1e4 => K = mu / (rho0 * alpha_D) = 1 / (1000 * 1e4) = 1e-7
        var pd = defaultDarcyPorous[T]()
        pd.kind = dpkConstantPorous; pd.permeability = T(1e-7); pd.forchheimer = T(0.01)
        var softs: seq[SoftBody[T]] = @[]
        var arts: seq[Articulation[T]] = @[]
        var f2 = initPbfFluid[T](cfg, 128)
        var w2 = initWorld[T](wCfg)
        var bd0 = defaultBodyDef(boxShape(he), btDynamic, pos = vec3(T(0), T(0), T(0)), mass = mB)
        bd0.linVel = vec3(T(0.3), T(-0.1), T(0.2)); bd0.angVel = vec3(T(0), T(1.0), T(0))
        var bd1 = defaultBodyDef(boxShape(he), btDynamic, pos = vec3(T(1.0), T(0), T(0)), mass = mB)
        bd1.linVel = vec3(T(-0.2), T(0.1), T(0)); bd1.angVel = vec3(T(0.5), T(0), T(0.3))
        let h0b = w2.createBody(bd0)
        let h1b = w2.createBody(bd1)
        var c2 = initMultiPhysicsCoupler[T](mpCfg)
        c2.registerRigid(w2, f2, h0b)
        c2.registerRigid(w2, f2, h1b)
        c2.setRigidPorousDarcy(0, pd)
        c2.setRigidPorousDarcy(1, pd)
        # Place fluid particles around porous bodies (sparse so PBF pressure = 0 => pure porous drag!)
        for k in 0 ..< n0:
          let p = vec3(T((k mod 3) - 1) * T(0.07), T(((k div 3) mod 3) - 1) * T(0.07), T((k div 9) - 1) * T(0.07))
          f2.addFluidParticle(p, vec3(T(1.0) + T(0.01) * T(k), T(-0.5), T(0.3)))
        for k in 0 ..< n1:
          let p = vec3(T(1.0) + T((k mod 2)) * T(0.07), T(((k div 2) mod 2)) * T(0.07), T((k div 4)) * T(0.07))
          f2.addFluidParticle(p, vec3(T(0.8), T(-0.4), T(0.2)))
        f2.cfg.substeps = 1; f2.cfg.iterations = 1
        # Warmup 1 tiny step to populate coupler views & dbSlab neighbor lists
        c2.stepMultiPhysics(f2, w2, softs, arts, zeroVec3[T](), T(1e-6))
        # Reset velocities cleanly after warmup and test 20 pure two-way porous drag passes
        w2.arena.states[0].linVel = vec3(T(0.3), T(-0.1), T(0.2)); w2.arena.states[0].angVel = vec3(T(0), T(1.0), T(0))
        w2.arena.states[1].linVel = vec3(T(-0.2), T(0.1), T(0)); w2.arena.states[1].angVel = vec3(T(0.5), T(0), T(0.3))
        for k in 0 ..< f2.pos.len:
          f2.vel[k] = vec3(T(1.0) + T(0.01) * T(k), T(-0.5), T(0.3))
        let dbCount = c2.dbPosX.len
        let (pF20, lF20) = totalFluidMom(f2)
        let (pR20, lR20, keR20) = totalRigidMomFull(w2)
        let P20 = pF20 + pR20; let L20 = lF20 + lR20
        let eInit = float(totalFluidKE(f2) + keR20)
        var maxDe2 = -1e30
        for _ in 0 ..< 20:
          let eB = float(totalFluidKE(f2) + totalRigidMomFull(w2).KE)
          applyPorousRigidDarcyDrag(c2, f2, w2, T(0.01), dbCount, true, useJac, flushRigid = true)
          let eA = float(totalFluidKE(f2) + totalRigidMomFull(w2).KE)
          maxDe2 = max(maxDe2, eA - eB)
        let (pF21, lF21) = totalFluidMom(f2)
        let (pR21, lR21, keR21) = totalRigidMomFull(w2)
        let dP = float(length((pF21 + pR21) - P20))
        let dL = float(length((lF21 + lR21) - L20))
        let eFinal = float(totalFluidKE(f2) + keR21)
        let modeName = if useJac: "Jacobi" else: "GS"
        echo &"  [{label}] DB-3 ({modeName}): |dP|={dP:.3e}, |dL|={dL:.3e}, max_dE={maxDe2:.3e}, E1/E0={eFinal/eInit:.4f}"
        let momTol = when T is float32: 1e-5 else: 1e-12
        let eTol = when T is float32: 1e-5 else: 1e-12
        check dP <= momTol
        check dL <= momTol
        check maxDe2 <= eTol
        check eFinal < eInit # drag actually dissipated energy

    test "CFL-1: Multi-physics CFL (capillary/Marangoni/buoyancy, f64==f32 nSub, Darcy inert, legacy bit-identical, Design A/B/A+)":
      let dt = T(1) / T(60)
      var mpAll = defaultMultiPhysicsCfl[T]()
      mpAll.enableCapillary = true; mpAll.enableMarangoni = true; mpAll.enableBuoyancy = true
      let cases = [
        (T(0.01), T(0.5), T(0), T(0), T(1000), T(0.0728), T(0)),
        (T(0.01), T(0.1), T(0), T(0), T(100), T(0.05), T(0)),
        (T(0.01), T(0.0), T(0), T(0), T(100), T(0.5), T(0)),
        (T(0.01), T(0.1), T(0), T(50), T(100), T(0), T(0.01)),
        (T(0.05), T(0.0), T(0.002), T(60), T(1000), T(0), T(0)),
      ]
      let expected = [3, 2, 4, 2, 1]
      var got: seq[int] = @[]
      for idx, cse in cases:
        let h = T(2.1) * cse[0]
        let n = computeMultiPhysicsCflSubsteps(
          dt, cse[0], h, cse[1], T(9.81), cse[2], cse[3], cse[4], cse[5], cse[6],
          T(0.45), T(0.25), 1, 64, mpAll
        )
        got.add(n)
        check n == expected[idx]

      # Stiff capillary raises nSub from 2 -> 4 in Design A, Design B, and Design A+
      let sp = T(0.01)
      var cfg = defaultPbfConfig[T](sp)
      cfg.restDensity = T(100)
      cfg.enableCfl = true
      cfg.cflMinSubsteps = 1; cfg.cflMaxSubsteps = 16
      var f = initPbfFluid[T](cfg, 32)
      var p0 = FluidPhaseDef[T](restDensity: T(100))
      var p1 = FluidPhaseDef[T](restDensity: T(100))
      p0.darcy = defaultDarcyPorous[T](); p0.darcy.kind = dpkMushyCarmanKozeny; p0.darcy.mushyCoeff = T(1.6e6)
      discard f.addFluidPhase(p0)
      discard f.addFluidPhase(p1)
      var pair = defaultInterfacialTensionPair[T](); pair.sigma0 = T(0.5)
      f.setPhaseInterfacialTension(0'u16, 1'u16, pair)
      f.addFluidParticle(vec3(T(0), T(0), T(0)), zeroVec3[T](), 0'u16)
      f.addFluidParticle(vec3(sp, T(0), T(0)), zeroVec3[T](), 1'u16)
      # Flags all off => legacy nSub (Darcy does not inflate nSub)
      let nLegacy = computeCflSubsteps(f, dt)
      check nLegacy == 2
      # Enable capillary CFL => raises 2 -> 4 in Design A
      f.cfg.multiPhysicsCfl.enableCapillary = true
      let nCapA = computeCflSubsteps(f, dt)
      check nCapA == 4
      # Design B (pcmMidFrame)
      f.cfg.cflMode = pcmMidFrame
      f.step(dt)
      let nCapB = f.lastSubsteps
      check nCapB >= 4
      # Design A+ (MultiPhysicsCoupler)
      f.cfg.cflMode = pcmFrameLevel
      var wCfg = defaultSolverConfig[T](); wCfg.gravity = cfg.gravity; var w = initWorld[T](wCfg)
      var coupler = initMultiPhysicsCoupler[T]()
      var softs: seq[SoftBody[T]] = @[]; var arts: seq[Articulation[T]] = @[]
      coupler.stepMultiPhysics(f, w, softs, arts, cfg.gravity, dt)
      let nCapAPlus = coupler.lastSubsteps
      echo &"  [{label}] CFL-1: nSub5={got}, legacy={nLegacy}, capA={nCapA}, capB={nCapB}, capA+={nCapAPlus}"
      check nCapAPlus == 4

    test "DET-1: Combined real-PBF multi-phase mushy + interfacial + buoyancy + CFL determinism & zero allocs":
      proc runCombined(threads: int): tuple[hash: uint64, nSubMax: int, maxV: float, relDh: float, allocStr: string] =
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.restDensity = T(1000)
        cfg.enableDomainClamp = true
        cfg.domainMin = vec3(T(0), T(0), T(0))
        cfg.domainMax = vec3(T(0.40), T(0.40), T(0.40))
        cfg.enableCfl = true
        cfg.cflMinSubsteps = 1; cfg.cflMaxSubsteps = 16
        cfg.multiPhysicsCfl.enableCapillary = true
        cfg.multiPhysicsCfl.enableMarangoni = true
        cfg.multiPhysicsCfl.enableBuoyancy = true
        cfg.iterations = 3
        cfg.thermalMaxIters = 30
        cfg.rheologyMaxIters = 20
        var f = initPbfFluid[T](cfg, 512)
        # Phase 0: solidifying mushy bath with Carman-Kozeny Darcy + Newtonian visc + thermal + buoyancy
        var p0 = FluidPhaseDef[T](restDensity: T(1000))
        p0.rheology = defaultRheology[T](); p0.rheology.kind = rkNewtonian; p0.rheology.viscosity = T(0.05)
        p0.thermal = defaultThermalPhase[T]()
        p0.thermal.enabled = true; p0.thermal.conductivity = T(1.0); p0.thermal.specificHeat = T(2000)
        p0.thermal.latentHeat = T(2e4); p0.thermal.tSolidus = T(295); p0.thermal.tLiquidus = T(305)
        p0.buoyancy = defaultThermalBuoyancy[T](); p0.buoyancy.kind = tbkBoussinesq; p0.buoyancy.beta = T(2e-4); p0.buoyancy.tRef = T(300)
        p0.marangoni = defaultMarangoni[T]()
        p0.darcy = defaultDarcyPorous[T](); p0.darcy.kind = dpkMushyCarmanKozeny; p0.darcy.mushyCoeff = T(1e5); p0.darcy.mushyEps = T(1e-3)
        # Phase 1: hot droplet (no latent heat)
        var p1 = FluidPhaseDef[T](restDensity: T(1200))
        p1.rheology = defaultRheology[T](); p1.rheology.kind = rkNewtonian; p1.rheology.viscosity = T(0.02)
        p1.thermal = defaultThermalPhase[T]()
        p1.thermal.enabled = true; p1.thermal.conductivity = T(2.0); p1.thermal.specificHeat = T(1500)
        p1.buoyancy = defaultThermalBuoyancy[T](); p1.buoyancy.kind = tbkBoussinesq; p1.buoyancy.beta = T(3e-4); p1.buoyancy.tRef = T(300)
        p1.marangoni = defaultMarangoni[T]()
        p1.darcy = defaultDarcyPorous[T]()
        discard f.addFluidPhase(p0)
        discard f.addFluidPhase(p1)
        var pair = defaultInterfacialTensionPair[T]()
        pair.sigma0 = T(0.05); pair.sigmaT = T(-0.0005); pair.tRef = T(300)
        f.setPhaseInterfacialTension(0'u16, 1'u16, pair)
        let ctr = vec3(T(0.20), T(0.20), T(0.20))
        for ix in 1 .. 6:
          for iy in 1 .. 6:
            for iz in 1 .. 6:
              let p = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
              let inside = length(p - ctr) < T(0.11)
              f.addFluidParticle(p, zeroVec3[T](), if inside: 1'u16 else: 0'u16)
        let nf = f.pos.len
        f.reserveFluidScratch(nf, 0, 0)
        f.initThermalState(T(300))
        for i in 0 ..< nf:
          f.setParticleTemperature(i, if f.phaseId[i] == 1: T(330) else: T(298))
        var h0 = 0.0
        for i in 0 ..< nf: h0 += float(f.pMass[i]) * float(f.enthalpy[i])
        let dt = T(1) / T(60)
        var nSubMax = 0
        var allocStr = ""
        if threads == 0:
          for _ in 0 ..< 3:
            f.step(dt)
          when defined(nimAllocStats):
            let s0 = getAllocStats()
          for _ in 0 ..< 8:
            f.step(dt)
            nSubMax = max(nSubMax, f.lastSubsteps)
          when defined(nimAllocStats):
            let s1 = getAllocStats()
            allocStr = $(s1 - s0)
        else:
          var pool = initForkJoinPool(threads)
          defer: pool.shutdown()
          for _ in 0 ..< 3:
            f.stepParallel(dt, pool)
          when defined(nimAllocStats):
            let s0 = getAllocStats()
          for _ in 0 ..< 8:
            f.stepParallel(dt, pool)
            nSubMax = max(nSubMax, f.lastSubsteps)
          when defined(nimAllocStats):
            let s1 = getAllocStats()
            allocStr = $(s1 - s0)
        var maxV = 0.0
        var h1 = 0.0
        for i in 0 ..< nf:
          let v = float(length(f.vel[i]))
          if v > maxV: maxV = v
          h1 += float(f.pMass[i]) * float(f.enthalpy[i])
        (fluidStateHash(f), nSubMax, maxV, abs(h1 - h0) / abs(h0), allocStr)

      let rSer = runCombined(0)
      let rT1 = runCombined(1)
      let rT4 = runCombined(4)
      let rT8 = runCombined(8)
      echo &"  [{label}] DET-1: hash=0x{rSer.hash:016x}, nSubMax={rSer.nSubMax}, maxV={rSer.maxV:.4e}, |dH|/H={rSer.relDh:.3e}, allocs={rSer.allocStr}"
      check rSer.hash == rT1.hash
      check rSer.hash == rT4.hash
      check rSer.hash == rT8.hash
      check rSer.maxV < 50.0 and classify(rSer.maxV) notin {fcNan, fcInf, fcNegInf}
      let dhTol = when T is float32: 1e-5 else: 1e-12
      check rSer.relDh <= dhTol
      when defined(nimAllocStats):
        check rSer.allocStr == "(allocCount: 0, deallocCount: 0)"
        check rT4.allocStr == "(allocCount: 0, deallocCount: 0)"

runSlice22Gates[float64]("float64")
runSlice22Gates[float32]("float32")
