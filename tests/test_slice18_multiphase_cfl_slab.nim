## Build Slice 18 Verification Suite (float32 & float64):
##   MP-1:       Zero-g density-contrast interface stability (2:1, 10:1, 50:1)
##   MP-2:       10:1 off-center droplet collision momentum conservation (PBF + Cleary XSPH + Akinci cohesion)
##   MP-3:       Rayleigh-Taylor 2:1 turnover (heavy over light under gravity)
##   MP-4:       Submerged oil (500) in water (1000) buoyancy
##   MP-5:       Single-phase equivalence (1-phase multiphase vs single-phase PbfFluidSystem & fluidPressureAt)
##   MP-6:       Multiphase Morton sort accuracy + 0.00 allocs/step (-d:nimAllocStats)
##   MP-7:       2:1 oil-water Archimedes interface stratification in MultiPhysicsCoupler
##   MP-8:       10:1 multiphase fluid-rigid zero-g collision momentum conservation
##   CFL-1:      15 m/s fluid jet wall-impact containment (Design A & Design B vs fixed substeps=2)
##   CFL-2:      Calm-fluid CFL efficiency (lastSubsteps <= 2 on hydrostatic calm frames)
##   CFL-3:      Bitwise determinism of CFL substepping (serial == T=1 == T=4 == T=8)
##   CFL-4:      All-Paradigm CFL Design A+ on 12 m/s rigid plunge into quiescent fluid
##   MP-SLAB-1:  Unified 4-paradigm ContigSlab + Simd4 parity vs legacy CSR (all 4 paradigms)
##   MP-SLAB-2:  Forced-overflow dbSlab / ffSlab (maxSlab = 16) bitwise determinism (serial == T=1 == T=8)
##   MP-SLAB-3:  Unified MultiPhysicsCoupler 0.00 allocs/step steady-state (-d:nimAllocStats)

import std/[unittest, math, strformat, strutils]
import ../src/nim_physics

proc makeBoxInertiaMat[T: SomeFloat](m: T; halfExt: Vec3[T]): Mat3[T] =
  let b = boxInertia(m, halfExt)
  mat3FromColumns(
    vec3(b.x, T(0), T(0)),
    vec3(T(0), b.y, T(0)),
    vec3(T(0), T(0), b.z),
  )

proc getBodyPos[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Vec3[T] =
  let idx = w.arena.denseIndex(h)
  w.arena.sims[idx].pos

proc getBodyVel[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Vec3[T] =
  let idx = w.arena.denseIndex(h)
  w.arena.states[idx].linVel

proc totalFluidMomentum[T: SomeFloat](f: PbfFluidSystem[T]): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    result = result + f.vel[i] * m

proc phaseComY[T: SomeFloat](f: PbfFluidSystem[T]; phase: uint16): T =
  var sumY = T(0)
  var cnt = 0
  for i in 0 ..< f.pos.len:
    if f.phaseId[i] == phase:
      sumY += f.pos[i].y
      inc cnt
  if cnt > 0: sumY / T(cnt) else: T(0)

proc build4ParadigmScene[T: SomeFloat](
  useSlab: bool;
  maxSlab: int32;
  multiphase: bool;
): tuple[
  c: MultiPhysicsCoupler[T],
  f: PbfFluidSystem[T],
  w: PhysicsWorld[T],
  softs: seq[SoftBody[T]],
  arts: seq[Articulation[T]],
  rHandle: BodyHandle,
] =
  let sp = T(0.05)
  var fcfg = defaultPbfConfig[T](sp)
  fcfg.substeps = 2
  fcfg.iterations = 4
  fcfg.xsphViscosity = T(0)
  fcfg.vorticityEps = T(0)
  fcfg.useSlabSimd = useSlab
  fcfg.slabMaxPerParticle = maxSlab
  var f = initPbfFluid[T](fcfg, 512)
  if multiphase:
    let pWater = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0), vorticityEps: T(0)))
    let pOil = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0), vorticityEps: T(0)))
    f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 6, 3, 6, pWater)
    f.addFluidBox(vec3(T(0.05), T(0.20), T(0.05)), 6, 3, 6, pOil)
  else:
    f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 6, 6, 6)
  let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.45), T(0.55), T(0.45)), sp, layers = 1, openTop = true)
  f.setStaticBoundaries(tank)
  f.reserveFluidScratch(f.pos.len, tank.len, 256)

  var wcfg = defaultSolverConfig[T]()
  wcfg.gravity = vec3(T(0), T(-9.81), T(0))
  wcfg.substeps = 1
  var w = initWorld[T](wcfg)
  var rDef = defaultBodyDef(
    boxShape(vec3(T(0.05), T(0.05), T(0.05))),
    btDynamic,
    pos = vec3(T(0.18), T(0.24), T(0.18)),
    mass = T(0.6),
  )
  rDef.linVel = vec3(T(0.1), T(-0.2), T(0))
  let rHandle = w.createBody(rDef)

  let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.10), T(0.10), T(0.10)))
  var sb = initTetSoftBody[T](tetMesh, T(800.0), T(1.2e4), T(0.3))
  sb.origin = vec3(T(0.28), T(0.26), T(0.24))
  var softs = @[sb]

  let linkHalf = vec3(T(0.03), T(0.05), T(0.03))
  let linkM = T(0.35)
  var art = initArticulation[T](floatingBase = false)
  discard art.addLink(ArtLinkDef[T](
    parent: -1'i32,
    jointKind: ajRevolute,
    axis: vec3(T(0), T(0), T(1)),
    xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.22), T(0.40), T(0.22))),
    mass: linkM,
    com: vec3(T(0), T(-0.05), T(0)),
    inertiaCom: makeBoxInertiaMat(linkM, linkHalf),
    shape: boxShape(linkHalf),
    hasCollider: true,
    colliderOffset: transform(identityQuat[T](), vec3(T(0), T(-0.05), T(0))),
  ))
  art.finalizeArticulation()
  art.q[0] = T(0.25)
  art.forwardKinematics()
  var arts = @[art]

  var ccfg = defaultMultiPhysicsConfig[T]()
  ccfg.useSlabSimd = useSlab
  ccfg.slabMaxPerParticle = maxSlab
  ccfg.boundaryViscosity = T(0.05)
  ccfg.surfaceTensionGamma = T(0.02)
  ccfg.adhesionBeta = T(0.02)
  var c = initMultiPhysicsCoupler[T](ccfg)
  c.registerRigid(w, f, rHandle)
  c.registerSoft(softs[0], f)
  c.registerArt(arts[0], f)
  (c, f, w, softs, arts, rHandle)

proc runSlice18Suite[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  let sp = T(0.05)

  test "MP-1 (" & label & "): Zero-g density-contrast interface stability (2:1, 10:1, 50:1)":
    for ratio in [2.0, 10.0, 50.0]:
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 2
      cfg.iterations = 6
      cfg.xsphViscosity = T(0)
      cfg.vorticityEps = T(0)
      var f = initPbfFluid[T](cfg, 512)
      let pLight = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.02), vorticityEps: T(0)))
      let pHeavy = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0 * ratio), xsphViscosity: T(0.02), vorticityEps: T(0)))
      f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 4, 4, 4, pLight)
      f.addFluidBox(vec3(T(0.25), T(0.05), T(0.05)), 4, 4, 4, pHeavy)
      let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.50), T(0.30), T(0.30)), sp, layers = 1, openTop = false)
      f.setStaticBoundaries(tank)
      for _ in 0 ..< 30:
        f.step(dt)
      var maxSpeed = T(0)
      for i in 0 ..< f.pos.len:
        let s = length(f.vel[i])
        check classify(s) notin {fcNan, fcInf, fcNegInf}
        if s > maxSpeed: maxSpeed = s
      echo fmt"  [MP-1 {label}] ratio={ratio:4.1f}:1 max|v|={float(maxSpeed):.4f} m/s"
      check maxSpeed < T(2.0)

  test "MP-2 (" & label & "): 10:1 off-center droplet collision momentum conservation":
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 2
    cfg.iterations = 6
    var f = initPbfFluid[T](cfg, 256)
    let pLight = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.05), vorticityEps: T(0)))
    let pHeavy = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(5000.0), xsphViscosity: T(0.02), vorticityEps: T(0)))
    f.setPhaseCohesion(pLight, pLight, T(0.15))
    f.setPhaseCohesion(pHeavy, pHeavy, T(0.15))
    f.setPhaseCohesion(pLight, pHeavy, T(0.05))
    f.addFluidBox(vec3(T(0.0), T(0.0), T(0.0)), 3, 3, 3, pLight, vel = vec3(T(1.5), T(0), T(0)))
    f.addFluidBox(vec3(T(0.20), T(0.04), T(0.02)), 3, 3, 3, pHeavy, vel = vec3(T(-0.8), T(0), T(0)))
    let p0 = totalFluidMomentum(f)
    for _ in 0 ..< 25:
      f.step(dt)
    let p1 = totalFluidMomentum(f)
    let dP = length(p1 - p0)
    echo fmt"  [MP-2 {label}] 10:1 droplet |dP|={float(dP):.3e}"
    when T is float64:
      check dP < T(1e-11)
    else:
      check dP < T(1e-3)

  test "MP-3 (" & label & "): Rayleigh-Taylor 2:1 turnover (heavy over light under gravity)":
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 2
    cfg.iterations = 5
    var f = initPbfFluid[T](cfg, 512)
    let pLight = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.01), vorticityEps: T(0)))
    let pHeavy = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(2000.0), xsphViscosity: T(0.01), vorticityEps: T(0)))
    for iy in 0 ..< 4:
      for iz in 0 ..< 4:
        for ix in 0 ..< 6:
          let p = vec3((T(ix) + T(1.0)) * sp, (T(iy) + T(1.0)) * sp, (T(iz) + T(1.0)) * sp)
          let ph = if iy < 2: pLight else: pHeavy
          let v = if ix < 3 and iy >= 2: vec3(T(0), T(-0.2), T(0)) else: zeroVec3[T]()
          f.addFluidParticle(p, v, ph)
    let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(8) * sp, T(10) * sp, T(6) * sp), sp, layers = 1, openTop = true)
    f.setStaticBoundaries(tank)
    let yHeavy0 = phaseComY(f, pHeavy)
    let yLight0 = phaseComY(f, pLight)
    check yHeavy0 > yLight0
    for _ in 0 ..< 90:
      f.step(dt)
    let yHeavy1 = phaseComY(f, pHeavy)
    let yLight1 = phaseComY(f, pLight)
    echo fmt"  [MP-3 {label}] RT turnover: yHeavy {float(yHeavy0):.4f}->{float(yHeavy1):.4f}, yLight {float(yLight0):.4f}->{float(yLight1):.4f}"
    check yHeavy1 < yLight1

  test "MP-4 (" & label & "): Submerged oil (500) in water (1000) buoyancy":
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 2
    cfg.iterations = 5
    var f = initPbfFluid[T](cfg, 512)
    let pWater = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.01), vorticityEps: T(0)))
    let pOil = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.01), vorticityEps: T(0)))
    for iy in 0 ..< 5:
      for iz in 0 ..< 5:
        for ix in 0 ..< 5:
          let p = vec3((T(ix) + T(1.0)) * sp, (T(iy) + T(1.0)) * sp, (T(iz) + T(1.0)) * sp)
          let isOil = (iy <= 1 and ix in 1..3 and iz in 1..3)
          f.addFluidParticle(p, zeroVec3[T](), if isOil: pOil else: pWater)
    let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(7) * sp, T(10) * sp, T(7) * sp), sp, layers = 1, openTop = true)
    f.setStaticBoundaries(tank)
    let yOil0 = phaseComY(f, pOil)
    let yWater0 = phaseComY(f, pWater)
    check yOil0 < yWater0
    for _ in 0 ..< 75:
      f.step(dt)
    let yOil1 = phaseComY(f, pOil)
    let yWater1 = phaseComY(f, pWater)
    echo fmt"  [MP-4 {label}] Oil buoyancy: yOil {float(yOil0):.4f}->{float(yOil1):.4f}, yWater {float(yWater0):.4f}->{float(yWater1):.4f}"
    check yOil1 > yWater1

  test "MP-5 (" & label & "): Single-phase equivalence (1-phase multiphase vs single-phase)":
    var cfg = defaultPbfConfig[T](sp)
    cfg.substeps = 2
    cfg.iterations = 6
    cfg.xsphViscosity = T(0)
    cfg.vorticityEps = T(0)
    let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.45), T(0.45), T(0.45)), sp, layers = 1, openTop = true)
    var fSingle = initPbfFluid[T](cfg, 512)
    fSingle.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 5, 5, 5)
    fSingle.setStaticBoundaries(tank)

    var fMulti = initPbfFluid[T](cfg, 512)
    let p0 = fMulti.addFluidPhase(FluidPhaseDef[T](restDensity: cfg.restDensity, xsphViscosity: T(0), vorticityEps: T(0)))
    fMulti.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 5, 5, 5, p0)
    fMulti.setStaticBoundaries(tank)

    for _ in 0 ..< 5:
      fSingle.step(dt)
      fMulti.step(dt)
    var maxPosDiff = T(0)
    var maxPressDiff = T(0)
    let subDt = dt / T(cfg.substeps)
    for i in 0 ..< fSingle.pos.len:
      let d = length(fSingle.pos[i] - fMulti.pos[i])
      if d > maxPosDiff: maxPosDiff = d
      let pd = abs(fluidPressureAt(fSingle, i, subDt) - fluidPressureAt(fMulti, i, subDt))
      if pd > maxPressDiff: maxPressDiff = pd
    echo fmt"  [MP-5 {label}] maxPosDiff={float(maxPosDiff):.3e}, maxPressDiff={float(maxPressDiff):.3e}"
    when T is float64:
      check maxPosDiff < T(1e-13)
      check maxPressDiff < T(1e-10)
    else:
      check maxPosDiff < T(1e-5)
      check maxPressDiff < T(1e-2)

  test "MP-6 (" & label & "): Multiphase Morton sort accuracy + 0.00 allocs/step":
    var cfg = defaultPbfConfig[T](sp)
    cfg.substeps = 2
    cfg.iterations = 4
    cfg.mortonSortInterval = 1
    var f = initPbfFluid[T](cfg, 256)
    let p0 = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.02), vorticityEps: T(0)))
    let p1 = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(2500.0), xsphViscosity: T(0.01), vorticityEps: T(0)))
    f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 4, 3, 4, p0)
    f.addFluidBox(vec3(T(0.05), T(0.20), T(0.05)), 4, 3, 4, p1)
    let n = f.pos.len
    f.particleIds.setLen(n)
    var expectedPhase = newSeq[uint16](n)
    for i in 0 ..< n:
      f.particleIds[i] = int32(i)
      expectedPhase[i] = f.phaseId[i]
    let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.35), T(0.45), T(0.35)), sp, layers = 1, openTop = true)
    f.setStaticBoundaries(tank)
    f.reserveFluidScratch(n, tank.len, 0)

    for _ in 0 ..< 3:
      f.step(dt)
    let vol0 = sp * sp * sp
    for i in 0 ..< n:
      let origId = int(f.particleIds[i])
      check f.phaseId[i] == expectedPhase[origId]
      let expectedM = f.phases[int(f.phaseId[i])].restDensity * vol0
      check abs(f.pMass[i] - expectedM) < T(1e-6) * expectedM
      check abs(f.pInvMass[i] * f.pMass[i] - T(1)) < T(1e-5)

    when defined(nimAllocStats):
      let before = getAllocStats()
      for _ in 0 ..< 5:
        f.step(dt)
      let after = getAllocStats()
      let diffStr = $(after - before)
      echo fmt"  [MP-6 {label}] Morton steady-state allocs={diffStr}"
      check diffStr == "(allocCount: 0, deallocCount: 0)"

  test "MP-7 (" & label & "): 2:1 oil-water Archimedes interface stratification in MultiPhysicsCoupler":
    var fcfg = defaultPbfConfig[T](sp)
    fcfg.substeps = 2
    fcfg.iterations = 5
    fcfg.xsphViscosity = T(0)
    fcfg.vorticityEps = T(0)
    var f = initPbfFluid[T](fcfg, 1024)
    let pWater = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0), vorticityEps: T(0)))
    let pOil = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0), vorticityEps: T(0)))
    f.addFluidBox(vec3(T(0.05), T(0.02), T(0.05)), 8, 5, 6, pWater)
    f.addFluidBox(vec3(T(0.05), T(0.27), T(0.05)), 8, 5, 6, pOil)
    let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.50), T(0.65), T(0.40)), sp, layers = 1, openTop = true)
    f.setStaticBoundaries(tank)
    f.reserveFluidScratch(f.pos.len, tank.len, 256)

    var wcfg = defaultSolverConfig[T]()
    wcfg.gravity = vec3(T(0), T(-9.81), T(0))
    wcfg.substeps = 1
    var w = initWorld[T](wcfg)
    discard w.createBody(defaultBodyDef(
      boxShape(vec3(T(1.0), T(0.05), T(1.0))),
      btStatic,
      pos = vec3(T(0.25), T(-0.05), T(0.20)),
    ))
    let rRad = T(0.045)
    let volSphere = (T(4) / T(3)) * T(PI) * rRad * rRad * rRad
    let mHeavy = T(1500.0) * volSphere
    let mMed = T(750.0) * volSphere
    var dHeavy = defaultBodyDef(sphereShape(rRad), btDynamic, pos = vec3(T(0.16), T(0.24), T(0.20)), mass = mHeavy)
    dHeavy.linDamping = T(0.4); dHeavy.angDamping = T(0.4)
    let hHeavy = w.createBody(dHeavy)
    var dMed = defaultBodyDef(sphereShape(rRad), btDynamic, pos = vec3(T(0.32), T(0.24), T(0.20)), mass = mMed)
    dMed.linDamping = T(0.4); dMed.angDamping = T(0.4)
    let hMed = w.createBody(dMed)

    var ccfg = defaultMultiPhysicsConfig[T]()
    ccfg.boundaryViscosity = T(0.08)
    var c = initMultiPhysicsCoupler[T](ccfg)
    c.registerRigid(w, f, hHeavy)
    c.registerRigid(w, f, hMed)
    var softs: seq[SoftBody[T]] = @[]
    var arts: seq[Articulation[T]] = @[]
    for _ in 0 ..< 80:
      c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt)
    let yHeavy = getBodyPos(w, hHeavy).y
    let yMed = getBodyPos(w, hMed).y
    let yWater = phaseComY(f, pWater)
    let yOil = phaseComY(f, pOil)
    echo fmt"  [MP-7 {label}] yHeavy={float(yHeavy):.4f} < yWater={float(yWater):.4f} < yMed={float(yMed):.4f} < yOil={float(yOil):.4f}"
    check yHeavy < yWater
    check yWater < yMed
    check yMed < yOil

  test "MP-8 (" & label & "): 10:1 multiphase fluid-rigid zero-g collision momentum conservation":
    var fcfg = defaultPbfConfig[T](sp)
    fcfg.gravity = zeroVec3[T]()
    fcfg.substeps = 2
    fcfg.iterations = 6
    fcfg.xsphViscosity = T(0)
    fcfg.vorticityEps = T(0)
    var f = initPbfFluid[T](fcfg, 256)
    let pLight = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0), vorticityEps: T(0)))
    let pHeavy = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(5000.0), xsphViscosity: T(0), vorticityEps: T(0)))
    f.addFluidBox(vec3(T(0.0), T(0.0), T(0.0)), 2, 3, 3, pLight, vel = vec3(T(1.2), T(0), T(0)))
    f.addFluidBox(vec3(T(0.10), T(0.0), T(0.0)), 2, 3, 3, pHeavy, vel = vec3(T(1.2), T(0), T(0)))

    var wcfg = defaultSolverConfig[T]()
    wcfg.gravity = zeroVec3[T]()
    wcfg.substeps = 1
    var w = initWorld[T](wcfg)
    let bMass = T(1.5)
    var bDef = defaultBodyDef(
      boxShape(vec3(T(0.06), T(0.06), T(0.06))),
      btDynamic,
      pos = vec3(T(0.32), T(0.075), T(0.075)),
      mass = bMass,
    )
    bDef.linVel = vec3(T(-0.6), T(0), T(0))
    bDef.linDamping = T(0); bDef.angDamping = T(0)
    let hBody = w.createBody(bDef)

    var ccfg = defaultMultiPhysicsConfig[T]()
    ccfg.boundaryViscosity = T(0.05)
    var c = initMultiPhysicsCoupler[T](ccfg)
    c.registerRigid(w, f, hBody)
    var softs: seq[SoftBody[T]] = @[]
    var arts: seq[Articulation[T]] = @[]

    let p0 = totalFluidMomentum(f) + getBodyVel(w, hBody) * bMass
    for _ in 0 ..< 25:
      c.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), dt)
    let p1 = totalFluidMomentum(f) + getBodyVel(w, hBody) * bMass
    let dP = length(p1 - p0)
    echo fmt"  [MP-8 {label}] 10:1 fluid-rigid |dP|={float(dP):.3e}"
    when T is float64:
      check dP < T(1e-11)
    else:
      check dP < T(1e-3)

  test "CFL-1 (" & label & "): 15 m/s fluid jet wall-impact containment (Design A & B vs fixed)":
    proc runJet(enableCfl: bool; mode: PbfCflMode): tuple[escaped: int, maxSub: int] =
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 2
      cfg.iterations = 6
      cfg.enableCfl = enableCfl
      cfg.cflMode = mode
      cfg.cflFactor = T(0.45)
      cfg.cflMinSubsteps = 1
      cfg.cflMaxSubsteps = 24
      var f = initPbfFluid[T](cfg, 256)
      f.addFluidBox(vec3(T(0.10), T(0.10), T(0.10)), 3, 3, 3, vel = vec3(T(15.0), T(0), T(0)))
      let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.40), T(0.35), T(0.35)), sp, layers = 1, openTop = false)
      f.setStaticBoundaries(tank)
      var maxSub = 0
      for _ in 0 ..< 8:
        f.step(dt)
        if f.lastSubsteps > maxSub: maxSub = f.lastSubsteps
      var escaped = 0
      for p in f.pos:
        if p.x > T(0.42) or p.x < T(-0.02): inc escaped
      (escaped, maxSub)

    let resFixed = runJet(false, pcmFrameLevel)
    let resA = runJet(true, pcmFrameLevel)
    let resB = runJet(true, pcmMidFrame)
    echo fmt"  [CFL-1 {label}] fixed(sub=2) escaped={resFixed.escaped}, DesignA escaped={resA.escaped} (maxSub={resA.maxSub}), DesignB escaped={resB.escaped} (maxSub={resB.maxSub})"
    check resFixed.escaped > 0
    check resA.escaped == 0
    check resB.escaped == 0

  test "CFL-2 (" & label & "): Calm-fluid CFL efficiency (lastSubsteps <= 2)":
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.enableCfl = true
    cfg.cflMode = pcmFrameLevel
    cfg.cflMinSubsteps = 1
    cfg.cflMaxSubsteps = 16
    var f = initPbfFluid[T](cfg, 256)
    f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 4, 3, 4)
    let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.30), T(0.35), T(0.30)), sp, layers = 1, openTop = true)
    f.setStaticBoundaries(tank)
    for _ in 0 ..< 15:
      f.step(dt)
    echo fmt"  [CFL-2 {label}] calm hydrostatic lastSubsteps={f.lastSubsteps}"
    check f.lastSubsteps <= 2

  test "CFL-3 (" & label & "): Bitwise determinism of CFL substepping (serial == T=1 == T=4 == T=8)":
    proc runCflDet(nThreads: int; mode: PbfCflMode): tuple[h: uint64, sub: int] =
      var cfg = defaultPbfConfig[T](sp)
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      cfg.enableCfl = true
      cfg.cflMode = mode
      cfg.cflMaxSubsteps = 16
      var f = initPbfFluid[T](cfg, 256)
      f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 4, 4, 4, vel = vec3(T(4.5), T(-1.0), T(0.5)))
      let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.40), T(0.40), T(0.35)), sp, layers = 1, openTop = true)
      f.setStaticBoundaries(tank)
      if nThreads == 0:
        for _ in 0 ..< 6: f.step(dt)
      else:
        var pool = initForkJoinPool(nThreads)
        defer: pool.shutdown()
        for _ in 0 ..< 6: f.stepParallel(dt, pool)
      (fluidStateHash(f), f.lastSubsteps)
    for mode in [pcmFrameLevel, pcmMidFrame]:
      let rS = runCflDet(0, mode)
      let r1 = runCflDet(1, mode)
      let r4 = runCflDet(4, mode)
      let r8 = runCflDet(8, mode)
      echo fmt"  [CFL-3 {label} {mode}] hash={toHex(rS.h)} sub={rS.sub}"
      check rS == r1
      check rS == r4
      check rS == r8

  test "CFL-4 (" & label & "): All-Paradigm CFL Design A+ on 12 m/s rigid plunge into quiescent fluid":
    proc runPlunge(enableCfl: bool): tuple[frame0Sub: int, maxC: T] =
      var fcfg = defaultPbfConfig[T](sp)
      fcfg.gravity = vec3(T(0), T(-9.81), T(0))
      fcfg.substeps = 2
      fcfg.iterations = 4
      fcfg.enableCfl = enableCfl
      fcfg.cflFactor = T(0.45)
      fcfg.cflMinSubsteps = 1
      fcfg.cflMaxSubsteps = 16
      var f = initPbfFluid[T](fcfg, 512)
      f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 6, 4, 6)
      let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.40), T(0.55), T(0.40)), sp, layers = 1, openTop = true)
      f.setStaticBoundaries(tank)
      f.reserveFluidScratch(f.pos.len, tank.len, 256)

      var wcfg = defaultSolverConfig[T]()
      wcfg.gravity = vec3(T(0), T(-9.81), T(0))
      wcfg.substeps = 1
      var w = initWorld[T](wcfg)
      let rRad = T(0.06)
      var bDef = defaultBodyDef(sphereShape(rRad), btDynamic, pos = vec3(T(0.20), T(0.32), T(0.20)), mass = T(2.0))
      bDef.linVel = vec3(T(0), T(-12.0), T(0))
      let hBall = w.createBody(bDef)

      var c = initMultiPhysicsCoupler[T]()
      c.registerRigid(w, f, hBall)
      var softs: seq[SoftBody[T]] = @[]
      var arts: seq[Articulation[T]] = @[]
      c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), dt)
      let f0Sub = c.lastSubsteps
      var maxC = T(0)
      for i in 0 ..< f.pos.len:
        let ci = f.scratch.rho[i] / f.cfg.restDensity - T(1)
        if ci > maxC: maxC = ci
      (f0Sub, maxC)

    let rFixed = runPlunge(false)
    let rCfl = runPlunge(true)
    let ratio = if rCfl.maxC > T(1e-12): float(rFixed.maxC) / float(rCfl.maxC) else: 999.0
    echo fmt"  [CFL-4 {label}] fixed(sub={rFixed.frame0Sub}) maxC={float(rFixed.maxC):.4f}, CFL-A+(sub={rCfl.frame0Sub}) maxC={float(rCfl.maxC):.4f} (reduction={ratio:.2f}x)"
    check rCfl.frame0Sub >= 8
    check rCfl.maxC * T(5) <= rFixed.maxC

  test "MP-SLAB-1 (" & label & "): Unified 4-paradigm ContigSlab + Simd4 parity vs legacy CSR":
    var sSlab = build4ParadigmScene[T](useSlab = true, maxSlab = 96'i32, multiphase = true)
    var sCsr  = build4ParadigmScene[T](useSlab = false, maxSlab = 96'i32, multiphase = true)
    for _ in 0 ..< 5:
      sSlab.c.stepMultiPhysics(sSlab.f, sSlab.w, sSlab.softs, sSlab.arts, vec3(T(0), T(-9.81), T(0)), dt)
      sCsr.c.stepMultiPhysics(sCsr.f, sCsr.w, sCsr.softs, sCsr.arts, vec3(T(0), T(-9.81), T(0)), dt)
    var maxDiff = T(0)
    for i in 0 ..< sSlab.f.pos.len:
      let d = length(sSlab.f.pos[i] - sCsr.f.pos[i])
      if d > maxDiff: maxDiff = d
    let rDiff = length(getBodyPos(sSlab.w, sSlab.rHandle) - getBodyPos(sCsr.w, sCsr.rHandle))
    if rDiff > maxDiff: maxDiff = rDiff
    for i in 0 ..< sSlab.softs[0].localPos.len:
      let d = length(sSlab.softs[0].localPos[i] - sCsr.softs[0].localPos[i])
      if d > maxDiff: maxDiff = d
    let aDiff = abs(sSlab.arts[0].q[0] - sCsr.arts[0].q[0])
    if aDiff > maxDiff: maxDiff = aDiff
    echo fmt"  [MP-SLAB-1 {label}] 4-paradigm Slab+Simd4 vs CSR maxDiff={float(maxDiff):.3e}"
    when T is float64:
      check maxDiff < T(1e-12)
    else:
      check maxDiff < T(1e-5)

  test "MP-SLAB-2 (" & label & "): Forced-overflow dbSlab/ffSlab (maxSlab=16) bitwise determinism":
    proc runMpDet(nThreads: int): tuple[h: uint64, ffOv, dbOv: bool] =
      var s = build4ParadigmScene[T](useSlab = true, maxSlab = 16'i32, multiphase = true)
      if nThreads == 0:
        for _ in 0 ..< 4:
          s.c.stepMultiPhysics(s.f, s.w, s.softs, s.arts, vec3(T(0), T(-9.81), T(0)), dt)
      else:
        var pool = initForkJoinPool(nThreads)
        defer: pool.shutdown()
        for _ in 0 ..< 4:
          s.c.stepMultiPhysicsParallel(s.f, s.w, s.softs, s.arts, vec3(T(0), T(-9.81), T(0)), dt, pool)
      (multiPhysicsStateHash(s.f, s.w, s.softs, s.arts), s.f.scratch.ffSlab.hasOverflow, s.c.dbSlab.hasOverflow)

    let rS = runMpDet(0)
    let r1 = runMpDet(1)
    let r8 = runMpDet(8)
    echo fmt"  [MP-SLAB-2 {label}] forced-ov(16) hash={toHex(rS.h)} ffOv={rS.ffOv} dbOv={rS.dbOv}"
    check rS.ffOv
    check rS.h == r1.h
    check rS.h == r8.h

  test "MP-SLAB-3 (" & label & "): Unified MultiPhysicsCoupler 0.00 allocs/step steady-state":
    var s = build4ParadigmScene[T](useSlab = true, maxSlab = 96'i32, multiphase = true)
    s.f.cfg.enableCfl = true
    for _ in 0 ..< 4:
      s.c.stepMultiPhysics(s.f, s.w, s.softs, s.arts, vec3(T(0), T(-9.81), T(0)), dt)
    when defined(nimAllocStats):
      let before = getAllocStats()
      for _ in 0 ..< 6:
        s.c.stepMultiPhysics(s.f, s.w, s.softs, s.arts, vec3(T(0), T(-9.81), T(0)), dt)
      let after = getAllocStats()
      let diffStr = $(after - before)
      echo fmt"  [MP-SLAB-3 {label}] unified MultiPhysicsCoupler steady-state allocs={diffStr}"
      check diffStr == "(allocCount: 0, deallocCount: 0)"
    else:
      check s.c.lastSubsteps >= 1

suite "Slice 18: Multiphase XPBD-PBF, Deterministic CFL & Unified Slab+Simd4 (float64)":
  runSlice18Suite[float64]("f64")

suite "Slice 18: Multiphase XPBD-PBF, Deterministic CFL & Unified Slab+Simd4 (float32)":
  runSlice18Suite[float32]("f32")
