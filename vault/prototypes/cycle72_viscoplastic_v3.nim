## Cycle 72 (Slot 0) Experiment 3:
## 1) Diagnose & verify Weiler-Order (Pre-Advection) Inclined Plane Bingham Yield
## 2) Exact Analytical 3D Parallel-Plate Channel (Poiseuille) Flow: Newtonian & Bingham Plug Flow
## 3) Jittered 3D Granular Column Collapse: Macklin (2014) Jacobi Friction (phi = 0, 20, 30, 40 deg + wet cohesion)

import std/[math, strformat, strutils]
import ../../src/nim_physics/math/[vec3, simd4]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/fluid/[kernels, boundary, pbf_solver]
import ./cycle72_viscoplastic_granular_pbf
import ./cycle72_viscoplastic_v2

proc runExp2DebugAndVerify[T: SomeFloat](label: string) =
  echo &"\n=== [Exp 2-Fixed: {label}] Weiler-Order (Pre-Advection) Inclined-Plane Bingham Yield ==="
  let sp = T(0.05)
  let theta = T(PI / 6.0)
  let gx = T(9.81) * sin(theta)
  let gy = -T(9.81) * cos(theta)
  let tauWall = T(1000.0) * T(9.81) * T(0.25) * sin(theta)

  for (name, tauY, muP) in [
    ("Newtonian (tauY=0, mu=20)", T(0.0), T(20.0)),
    ("Bingham Yielded (tauY=400 < tauWall)", T(400.0), T(20.0)),
    ("Bingham Unyielded (tauY=2000 > tauWall)", T(2000.0), T(20.0)),
  ]:
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = vec3(gx, gy, T(0))
    cfg.xsphViscosity = T(0); cfg.vorticityEps = T(0)
    cfg.substeps = 2; cfg.iterations = 6
    var f = initPbfFluid[T](cfg)
    var bPos: seq[Vec3[T]]
    for ix in -6 .. 24:
      for iz in -3 .. 7:
        for iy in -1 .. 0:
          bPos.add(vec3(T(ix)*sp, T(iy)*sp, T(iz)*sp))
    f.setStaticBoundaries(bPos)
    for ix in 0 ..< 8:
      for iy in 1 .. 5:
        for iz in 0 ..< 5:
          f.addFluidParticle(vec3(T(ix)*sp, T(iy)*sp, T(iz)*sp), vec3(T(0), T(0), T(0)))

    var rheo = defaultRheology[T]()
    rheo.kind = if tauY > T(0): rkBingham else: rkNewtonian
    rheo.viscosity = muP; rheo.yieldStress = tauY; rheo.regM = T(200.0); rheo.muMax = T(2e5)
    let rArr = @[rheo]
    var rs: RheologyScratch[T]
    let tol = when T is float32: T(1e-5) else: T(1e-8)

    # IMPORTANT: Why did Exp 2 have avgPcg=0.2? Because on step 0 we ran f.step(1e-6)
    # where gravity=0, which set f.scratch.sbSlab.active=true, and then in stepWeilerOrder
    # we called applyRheologyImplicitPcg BEFORE f.step(subDt), where f.vel was ONLY gx*subDt
    # AND in stepWeilerOrder we ALSO overwrote f.cfg.gravity=0 for f.step(subDt) — wait:
    # why did avgPcg=0.2 happen? Let's print sbSlab.active and sbCnt[0] on step 0!
    f.cfg.gravity = vec3(T(0), T(0), T(0))
    f.step(T(1e-6))
    f.cfg.gravity = vec3(gx, gy, T(0))
    if name.startsWith("Newt"):
      echo &"  [diag] sbSlab.active={f.scratch.sbSlab.active} sbCnt[0]={f.scratch.sbSlab.counts[0]} ffCnt[0]={f.scratch.ffSlab.counts[0]}"

    var totIt = 0
    for _ in 0 ..< 60:
      totIt += stepWeilerOrder(f, rs, rArr, T(1.0 / 60.0), 120, tol)
    var meanVx = T(0); var meanDx = T(0)
    for i in 0 ..< f.pos.len:
      meanVx += f.vel[i].x; meanDx += f.pos[i].x
    meanVx /= T(f.pos.len); meanDx = meanDx / T(f.pos.len) - T(3.5) * sp
    echo &"  {name:<40} tauW={float(tauWall):.1f} | meanVx={float(meanVx):.4f} m/s meanDx={float(meanDx):.4f} m avgPcg={float(totIt)/120.0:.1f}"

proc runAnalyticalPoiseuille[T: SomeFloat](label: string) =
  echo &"\n=== [Exp 4: {label}] 3D Parallel-Plate Channel (Poiseuille) Flow: Newtonian vs Bingham ==="
  # Two parallel no-slip walls at y = -H and y = +H (H = 0.25 m, 10 fluid layers sp = 0.05 m)
  # Body force fx = 5.0 m/s^2, rho = 1000 kg/m^3 -> tau_wall = rho * fx * H = 1250 Pa
  # Analytical Newtonian (mu = 20 Pa*s): v_max = rho * fx * H^2 / (2 * mu) = 1000 * 5 * 0.0625 / 40 = 7.8125 m/s
  # Wait: keep v_max ~ 0.4 m/s so periodic/long channel stays clean: fx = 0.5 m/s^2 -> tau_wall = 125 Pa,
  # mu = 10 Pa*s -> v_max = 1000 * 0.5 * 0.0625 / 20 = 1.5625 m/s (or mu=25 -> v_max = 0.625 m/s).
  # Let's test pure implicit viscosity solver directly on a fixed periodic-like slab (no PBF drift)
  # to measure EXACT operator accuracy against analytical Poiseuille & Bingham plug flow!
  let sp = T(0.04)
  let nY = 12 # y in [0.5*sp .. 11.5*sp], wall at y=0 and y=12*sp -> 2H = 12*sp = 0.48 m, H = 0.24 m
  let H = T(0.5) * T(nY) * sp
  let fx = T(1.0) # m/s^2 -> tau_wall = 1000 * 1.0 * 0.24 = 240 Pa
  let rho0 = T(1000.0)

  for (name, kind, muP, tauY) in [
    ("Newtonian (mu=15, tauY=0)", rkNewtonian, T(15.0), T(0.0)),
    ("Bingham Plug (mu=15, tauY=100)", rkBingham, T(15.0), T(100.0)),
    ("Bingham Blocked (mu=15, tauY=350 > 240)", rkBingham, T(15.0), T(350.0)),
  ]:
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = vec3(T(0), T(0), T(0))
    cfg.xsphViscosity = T(0); cfg.vorticityEps = T(0)
    var f = initPbfFluid[T](cfg)

    var bPos: seq[Vec3[T]]
    for ix in -2 .. 10:
      for iz in -2 .. 6:
        for iy in [-2, -1, 0, nY, nY + 1, nY + 2]:
          bPos.add(vec3(T(ix)*sp, T(iy)*sp, T(iz)*sp))
    f.setStaticBoundaries(bPos)

    for ix in 0 ..< 9:
      for iy in 1 ..< nY:
        for iz in 0 ..< 5:
          f.addFluidParticle(vec3(T(ix)*sp, T(iy)*sp, T(iz)*sp), vec3(T(0), T(0), T(0)))

    # Populate ContigSlab once on static lattice (pure velocity diffusion benchmark)
    f.step(T(1e-6))

    var rheo = defaultRheology[T]()
    rheo.kind = kind; rheo.viscosity = muP; rheo.yieldStress = tauY
    rheo.regM = T(500.0); rheo.muMax = T(5e5); rheo.boundarySlip = T(1.0)
    let rArr = @[rheo]
    var rs: RheologyScratch[T]
    let dt = T(1.0 / 60.0)
    let tol = when T is float32: T(1e-6) else: T(1e-10)
    # Integrate to steady state (120 steps = 2.0 s, viscous diffusion time H^2 / nu = 0.0576 / 0.015 = 3.8s -> 240 steps)
    for _ in 0 ..< 240:
      for i in 0 ..< f.pos.len:
        f.vel[i].x += fx * dt
      discard applyRheologyImplicitPcg(f, rs, rArr, dt, 100, tol)

    # Sample centerline x=4, z=2 across iy = 1 ..< nY and compare to analytical solution
    let y0 = tauY / (rho0 * fx)
    var numVMax = T(0)
    var anaVMax = if y0 >= H: T(0) else: (rho0 * fx / (T(2) * muP)) * (H - y0) * (H - y0)
    var sumSqErr = 0.0; var sumSqAna = 0.0
    for i in 0 ..< f.pos.len:
      let ix = int(round(float(f.pos[i].x / sp)))
      let iz = int(round(float(f.pos[i].z / sp)))
      if ix == 4 and iz == 2:
        let yRel = abs(f.pos[i].y - H)
        let vAna =
          if y0 >= H: T(0)
          elif yRel <= y0: anaVMax
          else: (rho0 * fx / (T(2) * muP)) * ((H * H - yRel * yRel) - T(2) * y0 * (H - yRel))
        numVMax = max(numVMax, f.vel[i].x)
        let err = float(f.vel[i].x - vAna)
        sumSqErr += err * err
        sumSqAna += float(vAna) * float(vAna)
    let relL2 = if sumSqAna > 1e-12: sqrt(sumSqErr / sumSqAna) else: sqrt(sumSqErr)
    echo &"  {name:<42} vMax_num={float(numVMax):.4f} vs ana={float(anaVMax):.4f} m/s | err={relL2:.4f}"

proc runJitteredGranularMacklin[T: SomeFloat](label: string) =
  echo &"\n=== [Exp 3-Jittered: {label}] 3D Granular Column Collapse: Macklin (2014) Jacobi Friction ==="
  let sp = T(0.05)
  for (name, phiDeg, coh) in [
    ("Frictionless (phi=0 deg)", T(0.0), T(0.0)),
    ("Dry Sand (phi=20 deg, c=0)", T(20.0), T(0.0)),
    ("Dry Sand (phi=30 deg, c=0)", T(30.0), T(0.0)),
    ("Steep Sand (phi=42 deg, c=0)", T(42.0), T(0.0)),
    ("Wet Sand (phi=30 deg, coh=4.0)", T(30.0), T(4.0)),
  ]:
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 2; cfg.iterations = 6
    var f = initPbfFluid[T](cfg)
    var bPos: seq[Vec3[T]]
    for ix in -16 .. 16:
      for iz in -16 .. 16:
        bPos.add(vec3(T(ix)*sp, T(0), T(iz)*sp))
    f.setStaticBoundaries(bPos)
    var idx = 0'u32
    for ix in -3 .. 2:
      for iy in 1 .. 8:
        for iz in -3 .. 2:
          # Deterministic hash jitter (5% of sp) to break cubic lattice lock
          inc idx
          let h1 = (idx * 2654435761'u32) xor (idx shr 16)
          let h2 = (h1 * 2246822519'u32) xor (h1 shr 13)
          let jx = (T(float(h1 and 0xFFFF'u32) / 65535.0) - T(0.5)) * T(0.08) * sp
          let jz = (T(float(h2 and 0xFFFF'u32) / 65535.0) - T(0.5)) * T(0.08) * sp
          f.addFluidParticle(vec3((T(ix)+T(0.5))*sp + jx, T(iy)*sp, (T(iz)+T(0.5))*sp + jz), vec3(T(0), T(0), T(0)))

    let mu = tan(phiDeg * T(PI / 180.0))
    for _ in 0 ..< 120: # 2.0 s
      stepGranularMacklin(f, mu, mu * T(0.9), coh, T(1.0 / 60.0), 8, T(0.5))

    var maxY = T(0); var rList = newSeq[float](f.pos.len); var meanSpd = T(0)
    for i in 0 ..< f.pos.len:
      maxY = max(maxY, f.pos[i].y)
      rList[i] = float(sqrt(f.pos[i].x * f.pos[i].x + f.pos[i].z * f.pos[i].z))
      meanSpd += length(f.vel[i])
    meanSpd /= T(f.pos.len)
    for a in 0 ..< rList.len:
      for b in a + 1 ..< rList.len:
        if rList[b] < rList[a]: swap(rList[a], rList[b])
    let r95 = rList[int(0.95 * float(rList.len - 1))]
    let thetaEst = arctan2(float(maxY), max(r95, 1e-6)) * 180.0 / PI
    echo &"  {name:<34} maxY={float(maxY):.3f} m r95={r95:.3f} m theta={thetaEst:5.1f} deg mean|v|={float(meanSpd):.4f}"

when isMainModule:
  runExp2DebugAndVerify[float64]("f64")
  runAnalyticalPoiseuille[float64]("f64")
  runAnalyticalPoiseuille[float32]("f32")
  runJitteredGranularMacklin[float64]("f64")
  runJitteredGranularMacklin[float32]("f32")
