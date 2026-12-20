## Build Slice 23 Verification Suite (Cycle 91):
##   WET-1: Jurin capillary lift accuracy (30..150 deg) & Slab == CSR parity
##   WET-2: Dynamic PBF sessile droplet spreading/beading monotonicity (r(30) > r(90) > r(150))
##   WET-3: Multi-phase liquid-liquid-solid TL-CSS density-ratio invariance (1:1 vs 5:1)
##   WET-4: Floating dynamic wall equal-and-opposite linear & angular momentum conservation + wetting CFL
##   HTW-1: Heterogeneous composite wall (Cu / Ceramic / Adiabatic k_b = 0) zero-leak & contrast
##   HTW-2: Pairwise series Robin-Cleary conductance across Bi in [0.1, 1e4] & calibrated imposed flux q''
##   HTW-3: Unified applyCoupledThermalImplicitPcg (fluid + dynamic solid + het static walls) & Morton invariance
##   DPD-1: Two-way porous SoftBody drag (Jacobi per-vertex-N_v & GS, pinned vertex, strict dE <= 0)
##   DPD-2: Two-way porous Articulation drag (Jacobi per-art-N_a & GS, pre-flushed artLinkImp, strict dE <= 0)
##   REG-1: Backward-compatibility & opt-in zero-overhead check
##   DET-1: Bitwise-exact S == T1 == T4 == T8 determinism & (0, 0) steady-state heap allocations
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

proc totalSoftMomKE[T: SomeFloat](sb: SoftBody[T]): tuple[P: Vec3[T], KE: T] =
  var P = zeroVec3[T]()
  var KE = T(0)
  for v in 0 ..< sb.vel.len:
    if sb.invMass[v] > T(0):
      let m = T(1) / sb.invMass[v]
      P = P + sb.vel[v] * m
      KE += T(0.5) * m * lengthSq(sb.vel[v])
  (P, KE)

proc totalArtMomKE[T: SomeFloat](art: Articulation[T]): tuple[P, L: Vec3[T], KE: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var KE = T(0)
  for l in 0 ..< art.links.len:
    let xW = art.xWorld[l]
    let eT = transpose(xW.E)
    let fL = art.linkInertia[l] * art.v[l]
    let pW = eT * fL.lin
    let lW = eT * fL.ang + cross(xW.r, pW)
    P = P + pW
    L = L + lW
    KE += T(0.5) * (dot(art.v[l].ang, fL.ang) + dot(art.v[l].lin, fL.lin))
  (P, L, KE)

proc runSlice23Gates[T: SomeFloat](label: string) =
  suite "Slice 23 — TL-CSS Wetting, Heterogeneous Thermal Walls & Deformable/Articulated Porous Drag (" & label & ")":

    test "WET-1: Jurin capillary lift accuracy (30..150 deg) & Slab == CSR parity":
      let dx = T(0.01)
      let nx = 12; let ny = 8; let nz = 12
      let sigma = T(0.0728)
      let rho0 = T(1000.0)
      let vol0 = dx * dx * dx
      var fPos = newSeq[Vec3[T]]()
      var bPos = newSeq[Vec3[T]]()
      for ix in 0 ..< nx:
        for iy in 0 ..< ny:
          for iz in -nz ..< 0:
            fPos.add(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
      for side in [-1, 1]:
        for layer in 0 ..< 2:
          let xw =
            if side < 0: -(T(layer) + T(0.5)) * dx
            else: T(nx) * dx + (T(layer) + T(0.5)) * dx
          for iy in -2 ..< ny + 2:
            for iz in -nz - 2 ..< 4:
              bPos.add(vec3(xw, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))

      proc evalLift(useSlab: bool; thetaDeg: T): T =
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.0)
        cfg.restDensity = rho0
        cfg.useSlabSimd = useSlab
        var f = initPbfFluid[T](cfg, fPos.len)
        for p in fPos: f.addFluidParticle(p, zeroVec3[T]())
        f.setStaticBoundaries(bPos)
        for b in 0 ..< f.staticBoundaryPsi.len:
          f.staticBoundaryPsi[b] = rho0 * vol0
        f.setWetting(initWettingModel[T](sigma, thetaDeg * T(PI) / T(180.0)))
        f.prepareFluidNeighbors()
        computeSurfaceUnityGrad(f, useSlab, nil, computeWallGrad = true)
        applyTripleLineWetting(f, T(0.001), nil, useSlabOverride = (if useSlab: 1 else: 0))
        var fzTot = T(0)
        for i in 0 ..< f.pos.len:
          let p = f.pos[i]
          if p.z > -T(nz) * dx * T(0.5) and p.y >= T(2) * dx and p.y < T(6) * dx:
            fzTot += f.scratch.tlForceZ[i]
        fzTot

      let ly = T(4) * dx
      var maxRelErr = 0.0
      var maxSlabCsrDiff = 0.0
      for th in [T(30), T(45), T(60), T(90), T(120), T(135), T(150)]:
        let fzSlab = evalLift(true, th)
        let fzCsr = evalLift(false, th)
        let exact = float(T(2) * ly * sigma * cos(th * T(PI) / T(180.0)))
        let diff = abs(float(fzSlab) - float(fzCsr))
        if diff > maxSlabCsrDiff: maxSlabCsrDiff = diff
        if abs(exact) > 1e-12:
          let rel = abs(float(fzSlab) - exact) / abs(exact)
          if rel > maxRelErr: maxRelErr = rel
        else:
          check abs(float(fzSlab)) <= 1e-9
      echo &"  [{label}] WET-1: maxRelErr={maxRelErr*100.0:.3f}%, maxSlabCsrDiff={maxSlabCsrDiff:.3e}"
      check maxRelErr <= 0.02
      let parityTol = when T is float32: 1e-5 else: 1e-14
      check maxSlabCsrDiff <= parityTol

    test "WET-2: Dynamic PBF sessile droplet spreading/beading monotonicity (r(30) > r(90) > r(150))":
      let dx = T(0.02)
      let rho0 = T(1000.0)
      proc runDroplet(thetaDeg: T): float =
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.0)
        cfg.restDensity = rho0
        cfg.substeps = 2
        cfg.iterations = 4
        cfg.xsphViscosity = T(0.08)
        cfg.vorticityEps = T(0.0)
        cfg.gravity = vec3(T(0), T(-2.0), T(0))
        var f = initPbfFluid[T](cfg, 512)
        let rDrop = T(3.2) * dx
        for ix in -4 .. 4:
          for iz in -4 .. 4:
            for iy in 0 .. 4:
              let p = vec3(T(ix) * dx, (T(iy) + T(0.5)) * dx, T(iz) * dx)
              let r2 = p.x * p.x + p.z * p.z + (p.y - T(0.5) * dx) * (p.y - T(0.5) * dx)
              if r2 <= rDrop * rDrop:
                f.addFluidParticle(p, zeroVec3[T]())
        var floorPts = newSeq[Vec3[T]]()
        for layer in 0 ..< 2:
          let yw = -(T(layer) + T(0.5)) * dx
          for ix in -10 .. 10:
            for iz in -10 .. 10:
              floorPts.add(vec3(T(ix) * dx, yw, T(iz) * dx))
        f.setStaticBoundaries(floorPts)
        f.setWetting(initWettingModel[T](T(1.5), thetaDeg * T(PI) / T(180.0)))
        for _ in 0 ..< 15:
          f.step(T(0.004))
        var rSum = 0.0
        var cnt = 0
        for i in 0 ..< f.pos.len:
          let p = f.pos[i]
          if p.y < T(2.5) * dx:
            rSum += sqrt(float(p.x * p.x + p.z * p.z))
            inc cnt
        rSum / float(max(1, cnt))

      let r30 = runDroplet(T(30))
      let r90 = runDroplet(T(90))
      let r150 = runDroplet(T(150))
      echo &"  [{label}] WET-2: r(30)={r30:.5f} > r(90)={r90:.5f} > r(150)={r150:.5f}"
      check r30 > r90
      check r90 > r150

    test "WET-3: Multi-phase liquid-liquid-solid TL-CSS density-ratio invariance (1:1 vs 5:1)":
      let dx = T(0.01); let vol0 = dx * dx * dx
      let nx = 12; let ny = 8; let nzHalf = 6
      let sigma01 = T(0.05)
      let theta01 = T(45.0) * T(PI) / T(180.0)
      let ly = T(4) * dx
      let exact = float(T(2) * ly * sigma01 * cos(theta01))

      proc runRatio(rhoRatio: T): tuple[relErr, netBal: float] =
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.0); cfg.restDensity = T(1000)
        var f = initPbfFluid[T](cfg, nx * ny * 2 * nzHalf)
        let p0 = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000)))
        let p1 = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000) * rhoRatio))
        f.setPhaseInterfacialTension(p0, p1, InterfacialTensionPairDef[T](sigma0: sigma01, sigmaT: T(0), tRef: T(300)))
        f.setInterfacialWetting(int(p0), int(p1), theta01)
        for ix in 0 ..< nx:
          for iy in 0 ..< ny:
            for iz in -nzHalf ..< nzHalf:
              let p = vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
              f.addFluidParticle(p, zeroVec3[T](), if iz < 0: p0 else: p1)
        var bPos = newSeq[Vec3[T]]()
        for side in [-1, 1]:
          for layer in 0 ..< 2:
            let xw = if side < 0: -(T(layer) + T(0.5)) * dx else: T(nx) * dx + (T(layer) + T(0.5)) * dx
            for iy in -2 ..< ny + 2:
              for iz in -nzHalf - 2 ..< nzHalf + 2:
                bPos.add(vec3(xw, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
        f.setStaticBoundaries(bPos)
        for b in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[b] = T(1000) * vol0
        f.prepareFluidNeighbors()
        computeSurfaceUnityGrad(f, true, nil, computeWallGrad = true)
        applyTripleLineWetting(f, T(0.001), nil, useSlabOverride = 1)
        let h2 = f.kernel.h2; let invRho0 = T(1) / T(1000)
        var fzFluid = T(0); var fzWall = T(0)
        for i in 0 ..< f.pos.len:
          let pi = f.pos[i]
          if pi.y >= T(2) * dx and pi.y < T(6) * dx:
            let fz = f.scratch.tlForceZ[i]
            let wsum = f.scratch.wallWSum[i]
            if fz != T(0) and wsum > T(0):
              fzFluid += fz
              let scnt = int(f.scratch.sbSlab.counts[i]); let sbase = i * int(f.scratch.sbSlab.maxSlab)
              for k in 0 ..< min(scnt, int(f.scratch.sbSlab.maxSlab)):
                let b = int(f.scratch.sbSlab.slab[sbase + k])
                let r2 = lengthSq(pi - f.staticBoundaryPos[b])
                if r2 < h2 and r2 > T(1e-24):
                  let vb = f.staticBoundaryPsi[b] * invRho0
                  fzWall -= fz * (vb * evalW(f.kernel, sqrt(r2)) / wsum)
        (abs(float(fzFluid) - exact) / abs(exact), abs(float(fzFluid + fzWall)))

      let r1 = runRatio(T(1.0))
      let r5 = runRatio(T(5.0))
      echo &"  [{label}] WET-3: 1:1 err={r1.relErr*100:.3f}% bal={r1.netBal:.2e}, 5:1 err={r5.relErr*100:.3f}% bal={r5.netBal:.2e}"
      check r1.relErr <= 0.02
      check r5.relErr <= 0.02
      check abs(r1.relErr - r5.relErr) < 1e-6
      let balTol = when T is float32: 1e-6 else: 1e-14
      check r1.netBal <= balTol
      check r5.netBal <= balTol

    test "WET-4: Floating dynamic wall linear & angular momentum conservation + capillary CFL":
      let dx = T(0.02); let rho0 = T(1000.0)
      var cfg = defaultPbfConfig[T](dx)
      cfg.supportScale = T(2.0); cfg.restDensity = rho0
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 1; cfg.iterations = 2
      cfg.xsphViscosity = T(0); cfg.vorticityEps = T(0)
      cfg.multiPhysicsCfl.enableCapillary = true
      var f = initPbfFluid[T](cfg, 256)
      for ix in 0 ..< 4:
        for iy in 0 ..< 4:
          for iz in 0 ..< 4:
            f.addFluidParticle(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
      f.setWetting(initWettingModel[T](T(0.5), T(30.0) * T(PI) / T(180.0)))

      # Verify capillary CFL sees wetting.sigma0 even with Marangoni disabled
      let cflBounds = collectMultiPhysicsCflBounds(f)
      check abs(float(cflBounds.sigmaMax) - 0.5) < 1e-6

      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T]()
      var w = initWorld[T](wCfg)
      let wallPos = vec3(-T(1.0) * dx, T(2.0) * dx, T(2.0) * dx)
      let wallHalf = vec3(T(0.5) * dx, T(3.0) * dx, T(3.0) * dx)
      let wallHandle = w.createBody(defaultBodyDef(boxShape(wallHalf), btDynamic, pos = wallPos, mass = T(2.0)))
      var coupler = initMultiPhysicsCoupler[T](defaultMultiPhysicsConfig[T]())
      coupler.registerRigid(w, f, wallHandle)
      var softs: seq[SoftBody[T]] = @[]
      var arts: seq[Articulation[T]] = @[]

      let p0 = totalFluidMom(f)
      let r0 = totalRigidMomFull(w)
      let dt = T(0.005)
      coupler.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), dt)
      let p1 = totalFluidMom(f)
      let r1 = totalRigidMomFull(w)
      let dP = float(length((p1.P + r1.P) - (p0.P + r0.P)))
      let dL = float(length((p1.L + r1.L) - (p0.L + r0.L)))
      let wallMoved = float(length(r1.P))
      echo &"  [{label}] WET-4: |dP|={dP:.3e}, |dL|={dL:.3e}, |P_wall|={wallMoved:.3e}"
      check wallMoved > 1e-8
      let tol = when T is float32: 1e-5 else: 1e-13
      check dP <= tol
      check dL <= tol

    test "HTW-1: Heterogeneous composite wall (Cu / Ceramic / Adiabatic k_b = 0) conservation & zero-leak":
      let dx = T(0.05); let vol0 = dx * dx * dx
      let rho0 = T(1000.0); let cp = T(1000.0); let kf = T(10.0)
      proc runWallTest(kLeft, tLeft, kRight, tRight: T): tuple[tMin, tMax, e0, e1: float] =
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.0); cfg.restDensity = rho0
        cfg.thermal.enabled = true; cfg.thermal.conductivity = kf; cfg.thermal.specificHeat = cp
        cfg.thermalMaxIters = 120
        var f = initPbfFluid[T](cfg, 256)
        let nx = 8; let ny = 3; let nz = 3
        for ix in 0 ..< nx:
          for iy in 0 ..< ny:
            for iz in 0 ..< nz:
              f.addFluidParticle(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
        f.initThermalState(T(300.0))
        var bPos = newSeq[Vec3[T]]()
        var sideTag = newSeq[int]()
        for side in [0, 1]:
          for layer in 0 ..< 2:
            let xw = if side == 0: -(T(layer) + T(0.5)) * dx else: T(nx) * dx + (T(layer) + T(0.5)) * dx
            for iy in -1 ..< ny + 1:
              for iz in -1 ..< nz + 1:
                bPos.add(vec3(xw, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
                sideTag.add(side)
        f.setStaticBoundaries(bPos)
        for b in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[b] = rho0 * vol0
        for b in 0 ..< bPos.len:
          if sideTag[b] == 0:
            f.setStaticBoundaryThermalProps(b, tLeft, kLeft, T(0), T(0), vec3(T(1), T(0), T(0)))
          else:
            f.setStaticBoundaryThermalProps(b, tRight, kRight, T(0), T(0), vec3(T(-1), T(0), T(0)))
        f.prepareFluidNeighbors()
        let m = rho0 * vol0
        var e0 = 0.0
        for i in 0 ..< f.pos.len: e0 += float(m * f.enthalpy[i])
        discard applyThermalImplicitPcg(f, T(1.0), true, nil)
        var e1 = 0.0; var tMin = 1e30; var tMax = -1e30
        for i in 0 ..< f.pos.len:
          e1 += float(m * f.enthalpy[i])
          let ti = float(f.temp[i])
          if ti < tMin: tMin = ti
          if ti > tMax: tMax = ti
        (tMin, tMax, e0, e1)

      let rAdiab = runWallTest(T(0), T(999), T(0), T(50))
      let adiabLeak = abs(rAdiab.e1 - rAdiab.e0) / max(1.0, abs(rAdiab.e0))
      let rCu = runWallTest(T(400), T(400), T(0), T(999))
      let rCer = runWallTest(T(1.5), T(400), T(0), T(999))
      echo &"  [{label}] HTW-1: adiabLeak={adiabLeak:.3e}, dE_Cu={rCu.e1 - rCu.e0:.2f} J > dE_Cer={rCer.e1 - rCer.e0:.2f} J"
      let tol = when T is float32: 1e-6 else: 1e-14
      check adiabLeak <= tol
      check (rCu.e1 - rCu.e0) > (rCer.e1 - rCer.e0) * 2.0

    test "HTW-2: Series Robin-Cleary across Bi in [0.1, 1e4] & calibrated imposed wall flux q''":
      let dx = T(0.05); let vol0 = dx * dx * dx
      let rho0 = T(1000.0); let cp = T(1000.0); let kf = T(10.0)
      let nx = 20; let ny = 5; let nz = 5
      let L = T(nx) * dx
      let tL = T(400.0); let tInf = T(300.0)

      var maxBiErr = 0.0
      for bi in [T(0.1), T(1.0), T(10.0), T(100.0), T(10000.0)]:
        let hRob = bi * kf / L
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.0); cfg.restDensity = rho0
        cfg.thermal.enabled = true; cfg.thermal.conductivity = kf; cfg.thermal.specificHeat = cp
        cfg.thermalMaxIters = 500
        cfg.thermalTol = when T is float32: T(1e-6) else: T(1e-12)
        var f = initPbfFluid[T](cfg, nx * ny * nz)
        for ix in 0 ..< nx:
          for iy in 0 ..< ny:
            for iz in 0 ..< nz:
              f.addFluidParticle(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
        f.initThermalState(T(350.0))
        var bPos = newSeq[Vec3[T]](); var sideTag = newSeq[int]()
        for side in [0, 1]:
          for layer in 0 ..< 2:
            let xw = if side == 0: -(T(layer) + T(0.5)) * dx else: L + (T(layer) + T(0.5)) * dx
            for iy in 0 ..< ny:
              for iz in 0 ..< nz:
                bPos.add(vec3(xw, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
                sideTag.add(side)
        f.setStaticBoundaries(bPos)
        for b in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[b] = rho0 * vol0
        for b in 0 ..< bPos.len:
          if sideTag[b] == 0:
            f.setStaticBoundaryThermalProps(b, tL, T(1e6), T(0), T(0), vec3(T(1), T(0), T(0)))
          else:
            f.setStaticBoundaryThermalProps(b, tInf, T(0), hRob, T(0), vec3(T(-1), T(0), T(0)))
        f.prepareFluidNeighbors()
        for _ in 0 ..< 10:
          discard applyThermalImplicitPcg(f, T(2e5), true, nil)
        let xEnd = L - T(0.5) * dx
        let tExact = float(tL - (tL - tInf) * (bi / (T(1) + bi)) * (xEnd / L))
        var tEndSum = 0.0; var cnt = 0
        for i in 0 ..< f.pos.len:
          if abs(f.pos[i].x - xEnd) < T(0.1) * dx and abs(f.pos[i].y - T(2.5) * dx) < T(0.1) * dx and abs(f.pos[i].z - T(2.5) * dx) < T(0.1) * dx:
            tEndSum += float(f.temp[i]); inc cnt
        let tEnd = tEndSum / float(max(1, cnt))
        let relErr = abs(tEnd - tExact) / abs(float(tL - tInf))
        if relErr > maxBiErr: maxBiErr = relErr

      proc checkImposedFlux(useNormal: bool): float =
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.0); cfg.restDensity = rho0
        cfg.thermal.enabled = true; cfg.thermal.conductivity = kf; cfg.thermal.specificHeat = cp
        var f = initPbfFluid[T](cfg, 512)
        let nxi = 6; let nyi = 8; let nzi = 8
        for ix in 0 ..< nxi:
          for iy in 0 ..< nyi:
            for iz in 0 ..< nzi:
              f.addFluidParticle(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
        f.initThermalState(T(300.0))
        var bPos = newSeq[Vec3[T]]()
        for layer in 0 ..< 2:
          let xw = -(T(layer) + T(0.5)) * dx
          for iy in -2 ..< nyi + 2:
            for iz in -2 ..< nzi + 2:
              bPos.add(vec3(xw, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
        f.setStaticBoundaries(bPos)
        for b in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[b] = rho0 * vol0
        let nVec = if useNormal: vec3(T(1), T(0), T(0)) else: zeroVec3[T]()
        for b in 0 ..< bPos.len:
          f.setStaticBoundaryThermalProps(b, T(300.0), T(0), T(0), T(1000.0), nVec)
        f.prepareFluidNeighbors()
        let m = rho0 * vol0
        let dt = T(1.0)
        discard applyThermalImplicitPcg(f, dt, true, nil)
        var dE = 0.0
        for i in 0 ..< f.pos.len:
          let p = f.pos[i]
          if p.y >= T(2) * dx and p.y < T(6) * dx and p.z >= T(2) * dx and p.z < T(6) * dx:
            dE += float(m * cp * (f.temp[i] - T(300.0)))
        let area = float(T(4) * dx * T(4) * dx)
        let qMeasured = dE / (float(dt) * area)
        abs(qMeasured - 1000.0) / 1000.0

      let errDir = checkImposedFlux(true)
      let errIso = checkImposedFlux(false)
      echo &"  [{label}] HTW-2: maxRobinErr(Bi=0.1..1e4)={maxBiErr*100:.3f}%, fluxErr(dir)={errDir*100:.3f}%, fluxErr(iso)={errIso*100:.3f}%"
      check maxBiErr <= 0.02
      check errDir <= 0.01
      check errIso <= 0.01

    test "HTW-3: Unified applyCoupledThermalImplicitPcg (fluid + solid + het walls) & Morton invariance":
      let dx = T(0.05); let vol0 = dx * dx * dx
      let rho0 = T(1000.0); let cp = T(1000.0); let kf = T(10.0)
      proc runCoupled(wallActive: bool; doMorton: bool): tuple[e0, e1, tSolid1: float] =
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.0); cfg.restDensity = rho0
        cfg.thermal.enabled = true; cfg.thermal.conductivity = kf; cfg.thermal.specificHeat = cp
        cfg.thermalMaxIters = 120
        cfg.gravity = zeroVec3[T]()
        cfg.substeps = 1; cfg.iterations = 1
        var f = initPbfFluid[T](cfg, 256)
        let nx = 8; let ny = 3; let nz = 3
        for ix in 0 ..< nx:
          for iy in 0 ..< ny:
            for iz in 0 ..< nz:
              f.addFluidParticle(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
        f.initThermalState(T(300.0))
        var bPos = newSeq[Vec3[T]](); var sideTag = newSeq[int]()
        for side in [0, 1]:
          for layer in 0 ..< 2:
            let xw = if side == 0: -(T(layer) + T(0.5)) * dx else: T(nx) * dx + (T(layer) + T(0.5)) * dx
            for iy in -1 ..< ny + 1:
              for iz in -1 ..< nz + 1:
                bPos.add(vec3(xw, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
                sideTag.add(side)
        f.setStaticBoundaries(bPos)
        for b in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[b] = rho0 * vol0
        for b in 0 ..< bPos.len:
          if sideTag[b] == 0 and wallActive:
            f.setStaticBoundaryThermalProps(b, T(400.0), T(400.0), T(0), T(0), vec3(T(1), T(0), T(0)))
          else:
            f.setStaticBoundaryThermalProps(b, T(999.0), T(0), T(0), T(0), vec3(T(-1), T(0), T(0)))
        if doMorton:
          f.sortStaticBoundariesMorton()

        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = zeroVec3[T]()
        var w = initWorld[T](wCfg)
        let solidPos = vec3(T(4.0) * dx, T(1.5) * dx, T(1.5) * dx)
        let solidHalf = vec3(T(0.5) * dx, T(0.5) * dx, T(0.5) * dx)
        let hSolid = w.createBody(defaultBodyDef(boxShape(solidHalf), btStatic, pos = solidPos))
        var mCfg = defaultMultiPhysicsConfig[T]()
        mCfg.enableSolidThermalCoupling = true
        var coupler = initMultiPhysicsCoupler[T](mCfg)
        coupler.registerRigid(w, f, hSolid)
        coupler.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(350.0), conductivity: T(50.0), heatCapacity: T(500.0)))
        var softs: seq[SoftBody[T]] = @[]
        var arts: seq[Articulation[T]] = @[]

        let m = rho0 * vol0
        var e0 = float(T(500.0) * T(350.0))
        for i in 0 ..< f.pos.len: e0 += float(m * f.enthalpy[i])
        coupler.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), T(0.2))
        var e1 = float(T(500.0) * coupler.rigidThermal[0].temp)
        for i in 0 ..< f.pos.len: e1 += float(m * f.enthalpy[i])
        (e0, e1, float(coupler.rigidThermal[0].temp))

      let rAdiab = runCoupled(false, false)
      let rHeat0 = runCoupled(true, false)
      let rHeatM = runCoupled(true, true)
      let relAdiab = abs(rAdiab.e1 - rAdiab.e0) / rAdiab.e0
      let mortonDiff = abs(rHeat0.e1 - rHeatM.e1) / max(1.0, abs(rHeat0.e1))
      echo &"  [{label}] HTW-3: adiab |dE|/E={relAdiab:.3e}, heated dE={rHeat0.e1 - rHeat0.e0:.2f} J, mortonDiff={mortonDiff:.3e}"
      let tol = when T is float32: 1e-6 else: 1e-13
      check relAdiab <= tol
      check (rHeat0.e1 - rHeat0.e0) > 10.0
      check mortonDiff <= tol

    test "DPD-1: Two-way porous SoftBody drag (Jacobi per-vertex-N_v, GS, pinned vertex, strict dE <= 0)":
      let dx = T(0.05)
      let verts = [
        vec3(T(0), T(0), T(0)),
        vec3(T(0.2), T(0), T(0)),
        vec3(T(0), T(0.2), T(0)),
        vec3(T(0), T(0), T(0.2)),
      ]
      let tets = [[0'i32, 1'i32, 2'i32, 3'i32]]
      proc runSoftMode(useJacobi: bool; pinV0: bool): tuple[dP, maxStepDe, v0Speed, e0, e1: float] =
        let tm = TetMesh[T](verts: @verts, tets: @tets)
        var sb = initTetSoftBody[T](tm, T(20.0), T(1e4), T(0.3))
        if pinV0: sb.invMass[0] = T(0)
        var softs = @[sb]
        var arts: seq[Articulation[T]] = @[]
        var wCfg = defaultSolverConfig[T](); wCfg.gravity = zeroVec3[T]()
        var w = initWorld[T](wCfg)
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.5); cfg.restDensity = T(1000)
        cfg.gravity = zeroVec3[T]()
        cfg.substeps = 1; cfg.iterations = 1
        cfg.rheology = FluidRheologyDef[T](kind: rkNewtonian, viscosity: T(0.1))
        var f = initPbfFluid[T](cfg, 64)
        for ix in 0 ..< 3:
          for iy in 0 ..< 3:
            for iz in 0 ..< 2:
              f.addFluidParticle(
                vec3(T(0.03) + T(ix) * T(0.05), T(0.03) + T(iy) * T(0.05), T(0.03) + T(iz) * T(0.05)),
                vec3(T(2.0), T(-0.5), T(0.3))
              )
        var mCfg = defaultMultiPhysicsConfig[T]()
        mCfg.porousUseJacobi = useJacobi
        var coupler = initMultiPhysicsCoupler[T](mCfg)
        coupler.registerSoft(softs[0], f)
        var pd = defaultDarcyPorous[T]()
        pd.kind = dpkConstantPorous; pd.permeability = T(1e-5); pd.forchheimer = T(0.5)
        coupler.setSoftPorousDarcy(0, pd)

        # Warmup 1 tiny step to build coupler views & dbSlab neighbor lists
        coupler.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), T(1e-6))
        # Reset velocities cleanly after warmup and test 8 pure two-way porous drag passes
        for v in 0 ..< softs[0].vel.len: softs[0].vel[v] = zeroVec3[T]()
        for i in 0 ..< f.pos.len: f.vel[i] = vec3(T(2.0), T(-0.5), T(0.3))
        let dbCount = coupler.dbPosX.len
        let p0 = totalFluidMom(f).P + totalSoftMomKE(softs[0]).P
        var eInit = 0.0
        for i in 0 ..< f.pos.len: eInit += float(T(0.5) * f.particleMass * lengthSq(f.vel[i]))
        eInit += float(totalSoftMomKE(softs[0]).KE)
        var maxDe = -1e30
        for _ in 0 ..< 8:
          var keBefore = T(0)
          for i in 0 ..< f.pos.len: keBefore += T(0.5) * f.particleMass * lengthSq(f.vel[i])
          keBefore += totalSoftMomKE(softs[0]).KE
          applyPorousSoftDarcyDrag(coupler, f, softs, T(0.01), dbCount, true, useJacobi)
          var keAfter = T(0)
          for i in 0 ..< f.pos.len: keAfter += T(0.5) * f.particleMass * lengthSq(f.vel[i])
          keAfter += totalSoftMomKE(softs[0]).KE
          let dE = float(keAfter - keBefore)
          if dE > maxDe: maxDe = dE
        let p1 = totalFluidMom(f).P + totalSoftMomKE(softs[0]).P
        var eFin = 0.0
        for i in 0 ..< f.pos.len: eFin += float(T(0.5) * f.particleMass * lengthSq(f.vel[i]))
        eFin += float(totalSoftMomKE(softs[0]).KE)
        let dP = if pinV0: 0.0 else: float(length(p1 - p0))
        (dP, maxDe, float(length(softs[0].vel[0])), eInit, eFin)

      let rJac = runSoftMode(true, false)
      let rGs = runSoftMode(false, false)
      let rPin = runSoftMode(true, true)
      echo &"  [{label}] DPD-1: Jac |dP|={rJac.dP:.2e} maxdE={rJac.maxStepDe:.3e}, GS |dP|={rGs.dP:.2e} maxdE={rGs.maxStepDe:.3e}, Pin v0={rPin.v0Speed:.2e} maxdE={rPin.maxStepDe:.3e}"
      let tol = when T is float32: 1e-5 else: 1e-13
      check rJac.dP <= tol
      check rGs.dP <= tol
      check rJac.maxStepDe <= 0.0
      check rGs.maxStepDe <= 0.0
      check rPin.maxStepDe <= 0.0
      check rPin.v0Speed == 0.0
      check rJac.e1 < rJac.e0

    test "DPD-2: Two-way porous Articulation drag (per-art-N_a Jacobi, GS, pre-flushed artLinkImp, strict dE <= 0)":
      let dx = T(0.05)
      proc buildChain(): Articulation[T] =
        result = initArticulation[T](floatingBase = true)
        let mL = T(0.05)
        let Ibox = boxInertia(mL, vec3(T(0.05), T(0.05), T(0.05)))
        let Imat = Mat3[T](cols: [vec3(Ibox.x, T(0), T(0)), vec3(T(0), Ibox.y, T(0)), vec3(T(0), T(0), Ibox.z)])
        let baseIdx = result.addLink(ArtLinkDef[T](parent: -1'i32, jointKind: ajFixed, xTree: identitySpatialTransform[T](), mass: mL, com: zeroVec3[T](), inertiaCom: Imat, shape: boxShape(vec3(T(0.06), T(0.06), T(0.06))), hasCollider: true))
        var parent = baseIdx
        for k in 1 ..< 4:
          parent = result.addLink(ArtLinkDef[T](parent: parent, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)), xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.15), T(0), T(0))), mass: mL, com: zeroVec3[T](), inertiaCom: Imat, shape: boxShape(vec3(T(0.06), T(0.06), T(0.06))), hasCollider: true))
        result.finalizeArticulation()
        result.forwardKinematics()
        var baseAccTmp: SpatialVec[T]
        var ddqTmp = newSeq[T](result.nV)
        result.computeAba(zeroVec3[T](), baseAccTmp, ddqTmp)

      proc runArtMode(useJacobi: bool): tuple[dP, dL, maxStepDe, e0, e1: float] =
        var arts = @[buildChain()]
        var softs: seq[SoftBody[T]] = @[]
        var wCfg = defaultSolverConfig[T](); wCfg.gravity = zeroVec3[T]()
        var w = initWorld[T](wCfg)
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.5); cfg.restDensity = T(1000)
        cfg.gravity = zeroVec3[T]()
        cfg.substeps = 1; cfg.iterations = 1
        cfg.rheology = FluidRheologyDef[T](kind: rkNewtonian, viscosity: T(0.1))
        var f = initPbfFluid[T](cfg, 32)
        for i in 0 ..< 16:
          let l = i mod 4
          let p = arts[0].xWorld[l].r + vec3(T(0.01) * T(i mod 4), T(0.02), T(-0.01))
          f.addFluidParticle(p, vec3(T(1.5), T(-0.4), T(0.2)))
        var mCfg = defaultMultiPhysicsConfig[T]()
        mCfg.porousUseJacobi = useJacobi
        var coupler = initMultiPhysicsCoupler[T](mCfg)
        coupler.registerArt(arts[0], f)
        var pd = defaultDarcyPorous[T]()
        pd.kind = dpkConstantPorous; pd.permeability = T(5e-5); pd.forchheimer = T(0.3)
        coupler.setArtPorousDarcy(0, pd)

        # Warmup 1 tiny step to build coupler views & dbSlab neighbor lists
        coupler.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), T(1e-6))
        # Reset velocities cleanly after warmup
        for l in 0 ..< arts[0].v.len: arts[0].v[l] = zeroSpatialVec[T]()
        arts[0].baseVel = zeroSpatialVec[T]()
        for j in 0 ..< arts[0].dq.len: arts[0].dq[j] = T(0)
        for i in 0 ..< f.pos.len: f.vel[i] = vec3(T(1.5), T(-0.4), T(0.2))
        let dbCount = coupler.dbPosX.len

        let m0F = totalFluidMom(f)
        let m0A = totalArtMomKE(arts[0])
        var eInit = float(m0A.KE)
        for i in 0 ..< f.pos.len: eInit += float(T(0.5) * f.particleMass * lengthSq(f.vel[i]))
        var maxDe = -1e30
        for _ in 0 ..< 8:
          var keBefore = totalArtMomKE(arts[0]).KE
          for i in 0 ..< f.pos.len: keBefore += T(0.5) * f.particleMass * lengthSq(f.vel[i])
          applyPorousArtDarcyDrag(coupler, f, arts, T(0.01), dbCount, true, useJacobi)
          var keAfter = totalArtMomKE(arts[0]).KE
          for i in 0 ..< f.pos.len: keAfter += T(0.5) * f.particleMass * lengthSq(f.vel[i])
          let dE = float(keAfter - keBefore)
          if dE > maxDe: maxDe = dE
        let m1F = totalFluidMom(f)
        let m1A = totalArtMomKE(arts[0])
        var eFin = float(m1A.KE)
        for i in 0 ..< f.pos.len: eFin += float(T(0.5) * f.particleMass * lengthSq(f.vel[i]))
        (float(length((m1F.P + m1A.P) - (m0F.P + m0A.P))), float(length((m1F.L + m1A.L) - (m0F.L + m0A.L))), maxDe, eInit, eFin)

      let rJac = runArtMode(true)
      let rGs = runArtMode(false)
      echo &"  [{label}] DPD-2: Jac |dP|={rJac.dP:.2e} |dL|={rJac.dL:.2e} maxdE={rJac.maxStepDe:.3e}, GS |dP|={rGs.dP:.2e} |dL|={rGs.dL:.2e} maxdE={rGs.maxStepDe:.3e}"
      let tol = when T is float32: 1e-5 else: 1e-13
      check rJac.dP <= tol
      check rJac.dL <= tol
      check rJac.maxStepDe <= 0.0
      check rGs.dP <= tol
      check rGs.dL <= tol
      check rGs.maxStepDe <= 0.0
      check rJac.e1 < rJac.e0

    test "REG-1: Backward compatibility & zero opt-in overhead when Slice 23 features are off":
      var cfg = defaultPbfConfig[T](T(0.05))
      var f = initPbfFluid[T](cfg, 32)
      check not f.hasActiveWetting()
      var coupler = initMultiPhysicsCoupler[T](defaultMultiPhysicsConfig[T]())
      check not coupler.hasActivePorousSoft()
      check not coupler.hasActivePorousArt()

    test "DET-1: Bitwise-exact S == T1 == T4 == T8 determinism & (0, 0) steady-state allocations":
      let dx = T(0.02); let rho0 = T(1000.0); let vol0 = dx * dx * dx
      proc execRun(threads: int): tuple[h: uint64, allocStr: string] =
        var cfg = defaultPbfConfig[T](dx)
        cfg.supportScale = T(2.0); cfg.restDensity = rho0
        cfg.substeps = 1; cfg.iterations = 3
        cfg.thermal.enabled = true; cfg.thermal.conductivity = T(10.0); cfg.thermal.specificHeat = T(1000.0)
        cfg.mortonSortInterval = 0
        var f = initPbfFluid[T](cfg, 256)
        for ix in 0 ..< 6:
          for iy in 0 ..< 4:
            for iz in 0 ..< 4:
              f.addFluidParticle(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
        f.initThermalState(T(300.0))
        var bPos = newSeq[Vec3[T]]()
        for layer in 0 ..< 2:
          let xw = -(T(layer) + T(0.5)) * dx
          for iy in -1 ..< 5:
            for iz in -1 ..< 5:
              bPos.add(vec3(xw, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
        f.setStaticBoundaries(bPos)
        for b in 0 ..< f.staticBoundaryPsi.len: f.staticBoundaryPsi[b] = rho0 * vol0
        for b in 0 ..< bPos.len:
          f.setStaticBoundaryThermalProps(b, T(350.0), T(100.0), T(50.0), T(500.0), vec3(T(1), T(0), T(0)))
        f.setWetting(initWettingModel[T](T(0.0728), T(45.0) * T(PI) / T(180.0)))
        f.sortStaticBoundariesMorton()

        var allocStr = "n/a"
        if threads == 0:
          f.step(T(0.004))
          when defined(nimAllocStats):
            let s0 = getAllocStats()
          for _ in 0 ..< 3:
            f.step(T(0.004))
          when defined(nimAllocStats):
            let s1 = getAllocStats()
            allocStr = $(s1 - s0)
        else:
          var pool = initForkJoinPool(threads)
          defer: pool.shutdown()
          f.stepParallel(T(0.004), pool)
          when defined(nimAllocStats):
            let s0 = getAllocStats()
          for _ in 0 ..< 3:
            f.stepParallel(T(0.004), pool)
          when defined(nimAllocStats):
            let s1 = getAllocStats()
            allocStr = $(s1 - s0)
        var h = initStateHasher()
        for i in 0 ..< f.pos.len:
          h.update(f.pos[i]); h.update(f.vel[i]); h.update(f.temp[i])
        (h.finish(), allocStr)

      let rS = execRun(0)
      let r1 = execRun(1)
      let r4 = execRun(4)
      let r8 = execRun(8)
      echo &"  [{label}] DET-1: hash=0x{rS.h:016x} S==T1==T4==T8={rS.h==r1.h and rS.h==r4.h and rS.h==r8.h}, allocs(S)={rS.allocStr}, allocs(T4)={r4.allocStr}"
      check rS.h == r1.h
      check rS.h == r4.h
      check rS.h == r8.h
      when defined(nimAllocStats):
        check rS.allocStr == "(allocCount: 0, deallocCount: 0)"
        check r4.allocStr == "(allocCount: 0, deallocCount: 0)"

runSlice23Gates[float64]("f64")
runSlice23Gates[float32]("f32")
