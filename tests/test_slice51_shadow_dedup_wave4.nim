## Build Slice 51: Cartograph Shadow-Widget Deduplication Wave 4 (Final Fluid Trio -> 44/44 = 100% Live)
## Verification Gates S51-1..S51-6 (f64 & f32, ARC & ORC):
##   S51-1 Static zero-duplication, import hygiene & layout guards
##   S51-2 rheology.nim adversarial sweep (f64 & f32)
##   S51-3 pbf_solver.nim grid/slab adversarial sweep (f64 & f32)
##   S51-4 multiphysics_world.nim acoustic/key adversarial sweep (f64 & f32)
##   S51-5 End-to-end PbfFluidSystem[T].step() & stepParallel(T=1,2,4,8) determinism (f64 & f32)
##   S51-6 End-to-end MultiPhysicsWorld[T] stepMultiPhysics() coupled determinism (f64 & f32)

import std/[unittest, os, strutils, math, sets]
import nim_physics
import nim_physics/fluid/[rheology, pbf_solver, multiphysics_world]
import nim_physics/soft/soft_body
import nim_physics/dynamics/articulation
import nim_physics/parallel/pool

const
  RepoRoot = parentDir(parentDir(currentSourcePath()))
  SrcRoot = RepoRoot / "src" / "nim_physics"

proc walkNimFiles(dir: string): seq[string] =
  for kind, path in walkDir(dir):
    case kind
    of pcDir:
      result.add(walkNimFiles(path))
    of pcFile:
      if path.endsWith(".nim"):
        result.add(path)
    else:
      discard

proc hasHygieneImport(text, widget, lib, alias: string): bool =
  let want = "from cg/" & widget & "/src/" & lib & " as " & alias & " import nil"
  for line in text.splitLines():
    if line.strip() == want:
      return true
  false

# =============================================================================
# S51-1: Static Zero-Duplication, Import Hygiene & Layout Guards
# =============================================================================
suite "Slice 51 — S51-1: Static Zero-Duplication, Import Hygiene & Layout Guards":
  test "all 3 Wave 4 fluid files use exact hygiene imports and zero ../cg/ imports exist in src/":
    const Migrated = [
      ("fluid/rheology.nim", "universal_rheology3d_nim", "rheology3d_lib", "cgRh"),
      ("fluid/pbf_solver.nim", "universal_pbf_fluid3d_nim", "pbf_fluid3d_lib", "cgPbf"),
      ("fluid/multiphysics_world.nim", "universal_fluid_coupling3d_nim", "fluid_coupling3d_lib", "cgFc"),
    ]
    for (rel, widget, lib, alias) in Migrated:
      let text = readFile(SrcRoot / rel)
      check hasHygieneImport(text, widget, lib, alias)
      check text.contains("static:")
      check text.contains("doAssert sizeof(")
      check text.contains("offsetOf(")

    var allSrc = walkNimFiles(SrcRoot)
    allSrc.add(RepoRoot / "src" / "nim_physics.nim")
    for f in allSrc:
      let text = readFile(f)
      check not text.contains("../cg/")

  test "anti-token-import & removed shadow body checks across Wave 4 fluid files":
    let rheoText = readFile(SrcRoot / "fluid" / "rheology.nim")
    let rheoLines = rheoText.splitLines().len
    check rheoLines <= 220
    check not rheoText.contains("func evalBinghamViscosity*(")
    check not rheoText.contains("proc buildGrayBodyExchangeMatrixZeroAlloc*(")
    check not rheoText.contains("func stepFlakePbe*(")
    check not rheoText.contains("let oneMinus = T(1) - fL") # evalCarmanKozenyAlpha shadow body removed

    let pbfText = readFile(SrcRoot / "fluid" / "pbf_solver.nim")
    check pbfText.contains("cgPbf.rebuildFluidGrid(")
    check pbfText.contains("cgPbf.rebuildFluidGridSoa(")
    check pbfText.contains("cgPbf.reserveSlab(")

    let mpwText = readFile(SrcRoot / "fluid" / "multiphysics_world.nim")
    check mpwText.contains("cgFc.packSaWarmKey(")
    check mpwText.contains("cgFc.rasterizeFcBubbleCloudToAcousticGrid(")
    check mpwText.contains("cgFc.computeMeanFcCloudBandAttenuationArrays(")
    # Trap W4-T4 explicit retention of f32-exact DDA in multiphysics_world.nim
    check mpwText.contains("func ddaAcousticPath*[T: SomeFloat](")

# =============================================================================
# S51-2: rheology.nim Adversarial Sweep (f64 & f32)
# =============================================================================
suite "Slice 51 — S51-2: rheology.nim Adversarial Sweep (f64 & f32)":
  proc runRheoSweep[T: SomeFloat]() =
    # 4-way hasParticipatingP1
    var pm = defaultParticipatingMedia[T]()
    check not hasParticipatingP1(pm)
    pm.kind = pmkGrayUniform
    pm.enableP1FluidDiffusion = true
    check not hasParticipatingP1(pm)
    pm.extinctionBeta = T(0.5)
    check hasParticipatingP1(pm)
    pm.extinctionBeta = T(0)
    pm.absorptionKappa = T(0.25)
    check hasParticipatingP1(pm)
    pm.absorptionKappa = T(0)
    pm.scatteringSigma = T(0.15)
    check hasParticipatingP1(pm)
    pm.scatteringSigma = T(0)
    pm.wsgg.nAbsBands = 3
    check hasParticipatingP1(pm)

    # DarcyPorousDef wrappers
    var dp = defaultDarcyPorous[T]()
    dp.kind = dpkMushyCarmanKozeny
    dp.mushyCoeff = T(1e4)
    dp.mushyEps = T(1e-3)
    let ckAlpha = evalCarmanKozenyAlpha(dp, T(0.4), T(1000.0))
    check ckAlpha > T(0) and classify(ckAlpha) == fcNormal

    dp.kind = dpkConstantPorous
    dp.permeability = T(1e-5)
    dp.forchheimer = T(0.25)
    let (aD, bF) = evalConstantPorousCoeffs(dp, T(1e-3), T(1000.0))
    check aD > T(0) and bF > T(0)

    # Non-unit and near-zero quaternions in symMat3FromPrincipal & solveAnisoDarcyForchheimerPrincipal
    let qZero = quat(T(0), T(0), T(0), T(0))
    let mZero = symMat3FromPrincipal(qZero, T(2.0), T(5.0), T(9.0))
    check abs(mZero.xx - T(2.0)) < T(1e-6)
    check abs(mZero.yy - T(5.0)) < T(1e-6)
    check abs(mZero.zz - T(9.0)) < T(1e-6)
    check abs(mZero.xy) < T(1e-6) and abs(mZero.xz) < T(1e-6) and abs(mZero.yz) < T(1e-6)

    let qBig = quat(T(3.0), T(-4.0), T(5.0), T(12.0))
    let qUnit = normalize(qBig)
    let mBig = symMat3FromPrincipal(qBig, T(12.0), T(4.0), T(25.0))
    let mUnit = symMat3FromPrincipal(qUnit, T(12.0), T(4.0), T(25.0))
    let tol = when T is float64: 1e-13 else: 1e-5'f32
    check abs(mBig.xx - mUnit.xx) <= tol
    check abs(mBig.xy - mUnit.xy) <= tol
    check abs(mBig.yy - mUnit.yy) <= tol
    check abs(mBig.zz - mUnit.zz) <= tol
    # Trace invariant: tr(R D R^T) == d1 + d2 + d3
    check abs((mBig.xx + mBig.yy + mBig.zz) - T(41.0)) <= tol * T(100)

    let wEff = SymMat3[T](xx: T(0.4), xy: T(0.05), xz: T(-0.02), yy: T(0.35), yz: T(0.03), zz: T(0.5))
    let u0 = vec3(T(0.6), T(-0.3), T(0.4))
    let solBig = solveAnisoDarcyForchheimerPrincipal(u0, wEff, T(0.002), qBig, T(1e-5), T(2e-5), T(5e-6), T(1e-3), T(0.5))
    let solUnit = solveAnisoDarcyForchheimerPrincipal(u0, wEff, T(0.002), qUnit, T(1e-5), T(2e-5), T(5e-6), T(1e-3), T(0.5))
    check abs(solBig.u1.x - solUnit.u1.x) <= tol * T(10)
    check abs(solBig.u1.y - solUnit.u1.y) <= tol * T(10)
    check abs(solBig.u1.z - solUnit.u1.z) <= tol * T(10)
    check lengthSq(solBig.u1) < lengthSq(u0)

    # Buoyancy, Marangoni & Triple-Line Young force wrappers
    var buoy = defaultThermalBuoyancy[T]()
    buoy.kind = tbkBoussinesq
    buoy.beta = T(2.1e-4)
    buoy.tRef = T(300.0)
    let aB = evalBoussinesqAccel(buoy, T(320.0), vec3(T(0), T(-9.81), T(0)))
    check aB.y > T(0)

    var mar = defaultMarangoni[T]()
    mar.sigma0 = T(0.072)
    mar.sigmaT = T(-1.5e-4)
    let piM = evalMarangoniStressTensor(mar, vec3(T(1.2), T(-0.4), T(0.3)), T(310.0), T(0.05))
    check classify(piM.xx) != fcNan and classify(piM.yy) != fcNan

    let fTl = evalTripleLineYoungForce(
      T(1e-4), T(0.072), T(0.5), T(10.0), T(1.0),
      vec3(T(0), T(1), T(0)), vec3(T(1), T(0), T(0))
    )
    check classify(fTl.x) != fcNan

    # Steady-state 0 B allocation check
    let mem0 = getOccupiedMem()
    var sink = T(0)
    for k in 0 ..< 500:
      let uk = vec3(T(0.1 + 1e-4 * float(k)), T(-0.2), T(0.3))
      let r = solveAnisoDarcyForchheimerPrincipal(uk, wEff, T(0.002), qBig, T(1e-5), T(2e-5), T(5e-6), T(1e-3), T(0.5))
      sink += r.u1.x + evalBoussinesqAccel(buoy, T(310.0), vec3(T(0), T(-9.81), T(0))).y
    check getOccupiedMem() - mem0 == 0
    check classify(sink) != fcNan

  test "float64 sweep & 0 B steady-state allocs":
    runRheoSweep[float64]()

  test "float32 sweep & 0 B steady-state allocs":
    runRheoSweep[float32]()

# =============================================================================
# S51-3: pbf_solver.nim Grid/Slab Adversarial Sweep (f64 & f32)
# =============================================================================
suite "Slice 51 — S51-3: pbf_solver.nim Grid/Slab Adversarial Sweep (f64 & f32)":
  proc runGridSlabSweep[T: SomeFloat]() =
    var g = initFluidHashGrid[T](T(0.1), 1024)
    var gSoa = initFluidHashGrid[T](T(0.1), 1024)
    var slab: FluidSlabNeighbors

    # Case 1: Empty (N = 0)
    var emptyPts: seq[Vec3[T]] = @[]
    var emptyX, emptyY, emptyZ: seq[T] = @[]
    g.rebuildFluidGrid(emptyPts)
    gSoa.rebuildFluidGridSoa(emptyX, emptyY, emptyZ)
    check g.cellStarts[^1] == 0 and gSoa.cellStarts[^1] == 0

    # Case 2: Collocated (N = 500 at identical point)
    var collPts = newSeq[Vec3[T]](500)
    var collX = newSeq[T](500)
    var collY = newSeq[T](500)
    var collZ = newSeq[T](500)
    for i in 0 ..< 500:
      collPts[i] = vec3(T(1.25), T(-0.75), T(2.5))
      collX[i] = collPts[i].x; collY[i] = collPts[i].y; collZ[i] = collPts[i].z
    g.rebuildFluidGrid(collPts)
    gSoa.rebuildFluidGridSoa(collX, collY, collZ)
    check g.cellStarts[^1] == 500 and gSoa.cellStarts[^1] == 500
    check g.cellStarts == gSoa.cellStarts
    check g.entries[0 ..< 500] == gSoa.entries[0 ..< 500]

    # Case 3: Random (N = 2,000) & Case 4: Far-origin (1e4 m)
    var rng = 0x5151_1234_ABCD_EF01'u64
    proc nextF(): float64 =
      rng = rng xor (rng shl 13)
      rng = rng xor (rng shr 7)
      rng = rng xor (rng shl 17)
      float64(rng and 0xFFFF_FFFF'u64) / float64(0x1_0000_0000'u64)

    for origin in [0.0, 10000.0]:
      var pts = newSeq[Vec3[T]](2000)
      var px = newSeq[T](2000)
      var py = newSeq[T](2000)
      var pz = newSeq[T](2000)
      for i in 0 ..< 2000:
        let x = T(origin + (nextF() - 0.5) * 20.0)
        let y = T(origin + (nextF() - 0.5) * 20.0)
        let z = T(origin + (nextF() - 0.5) * 20.0)
        pts[i] = vec3(x, y, z)
        px[i] = x; py[i] = y; pz[i] = z
      g.rebuildFluidGrid(pts)
      gSoa.rebuildFluidGridSoa(px, py, pz)
      check g.cellStarts[^1] == 2000 and gSoa.cellStarts[^1] == 2000
      check g.cellStarts == gSoa.cellStarts
      check g.entries[0 ..< 2000] == gSoa.entries[0 ..< 2000]

      # Verify permutation covers all 0..<2000 exactly once
      var seen = newSeq[bool](2000)
      for idx in g.entries[0 ..< 2000]:
        check idx >= 0 and idx < 2000
        check not seen[idx]
        seen[idx] = true

      # Steady-state 0 B allocs across 10 repeated rebuilds
      let mem0 = getOccupiedMem()
      for _ in 0 ..< 10:
        g.rebuildFluidGrid(pts)
        gSoa.rebuildFluidGridSoa(px, py, pz)
      check getOccupiedMem() - mem0 == 0

    # reserveSlab invariant & steady-state 0 B allocs
    slab.reserveSlab(2000, 64)
    check slab.counts.len >= 2000
    check slab.slab.len >= 2000 * 64
    let memS0 = getOccupiedMem()
    for _ in 0 ..< 10:
      slab.reserveSlab(2000, 64)
    check getOccupiedMem() - memS0 == 0

  test "float64 grid & slab sweep":
    runGridSlabSweep[float64]()

  test "float32 grid & slab sweep":
    runGridSlabSweep[float32]()

# =============================================================================
# S51-4: multiphysics_world.nim Acoustic/Key Adversarial Sweep (f64 & f32)
# =============================================================================
suite "Slice 51 — S51-4: multiphysics_world.nim Acoustic/Key Adversarial Sweep (f64 & f32)":
  test "packSaWarmKey collision-free packing across wide index ranges":
    var keys = initHashSet[uint64]()
    for a in [0, 1, 7, 1023]:
      for l in [0, 1, 15, 255]:
        for s in [0, 1, 31, 511]:
          for v in [0, 1, 63, 4095]:
            let k = packSaWarmKey(a, l, s, v)
            check k notin keys
            keys.incl(k)

  proc runAcousticSweep[T: SomeFloat]() =
    var grid = initAcousticVoxelGrid[T](4, 4, 4, vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)))
    var cfg = defaultPbfConfig[T]()
    var f = initPbfFluid[T](cfg)

    # Empty fluid -> all zeros
    rasterizeBubbleCloudToAcousticGrid(grid, f)
    for cid in 0 ..< grid.alphaV.len:
      check grid.alphaV[cid] == T(0)
      check grid.weightSum[cid] == T(0)

    # Add particles with mismatched vaporFrac -> early-zeroing guard
    f.addFluidParticle(vec3(T(0.25), T(0.25), T(0.25)))
    f.addFluidParticle(vec3(T(0.75), T(0.75), T(0.75)))
    grid.alphaV[0] = T(9.0)
    f.vaporFrac.setLen(0)
    rasterizeBubbleCloudToAcousticGrid(grid, f)
    check grid.alphaV[0] == T(0)

    # Active bubble cloud
    f.vaporFrac = @[T(0.05), T(0.15)]
    f.bubbleR0 = @[T(1e-4), T(2e-4)]
    rasterizeBubbleCloudToAcousticGrid(grid, f)
    var activeCells = 0
    for cid in 0 ..< grid.weightSum.len:
      if grid.weightSum[cid] > T(0):
        inc activeCells
        check grid.alphaV[cid] > T(0)
        check grid.r0Mean[cid] > T(0)
    check activeCells == 2

    let memR0 = getOccupiedMem()
    for _ in 0 ..< 20:
      rasterizeBubbleCloudToAcousticGrid(grid, f)
    check getOccupiedMem() - memR0 == 0

    # computeMeanCloudBandAttenuation: empty, active/inactive, negative clamping, multi-band
    var cache = AcousticBandVoxelCache[T](
      nx: 2, ny: 2, nz: 2, nBands: 3,
      cellActive: newSeq[uint8](8),
      alphaBand: newSeq[T](24),
    )
    var mOut: array[3, float64]
    computeMeanCloudBandAttenuation(cache, mOut)
    check mOut[0] == 0.0 and mOut[1] == 0.0 and mOut[2] == 0.0

    # Cell 0 active with positive + negative alphaBand; Cell 1 inactive (ignored); Cell 2 active
    cache.cellActive[0] = 1'u8
    cache.alphaBand[0] = T(0.4); cache.alphaBand[1] = T(-0.5); cache.alphaBand[2] = T(1.2)
    cache.cellActive[1] = 0'u8
    cache.alphaBand[3] = T(99.0); cache.alphaBand[4] = T(99.0); cache.alphaBand[5] = T(99.0)
    cache.cellActive[2] = 1'u8
    cache.alphaBand[6] = T(0.6); cache.alphaBand[7] = T(0.8); cache.alphaBand[8] = T(0.4)
    computeMeanCloudBandAttenuation(cache, mOut)
    # m_b = (2 / nCells) * sum_active max(alpha_b, 0) with nCells = 8 -> scale = 0.25
    check abs(mOut[0] - 0.25 * (0.4 + 0.6)) < 1e-6
    check abs(mOut[1] - 0.25 * (0.0 + 0.8)) < 1e-6
    check abs(mOut[2] - 0.25 * (1.2 + 0.4)) < 1e-6

    let memM0 = getOccupiedMem()
    for _ in 0 ..< 50:
      computeMeanCloudBandAttenuation(cache, mOut)
    check getOccupiedMem() - memM0 == 0

  test "float64 acoustic rasterization & attenuation sweep":
    runAcousticSweep[float64]()

  test "float32 acoustic rasterization & attenuation sweep":
    runAcousticSweep[float32]()

# =============================================================================
# S51-5: End-to-End PbfFluidSystem[T].step() & stepParallel(T=1,2,4,8)
# =============================================================================
suite "Slice 51 — S51-5: End-to-End PbfFluidSystem[T].step() & stepParallel(T=1,2,4,8)":
  proc runDamBreak[T: SomeFloat](expectedHash: uint64) =
    proc runOne(nThreads: int): tuple[h: uint64; memDelta: int] =
      var cfg = defaultPbfConfig[T]()
      var f = initPbfFluid[T](cfg)
      let dx = T(0.05)
      for ix in 0 ..< 8:
        for iy in 0 ..< 8:
          for iz in 0 ..< 8:
            f.addFluidParticle(vec3(T(0.1) + T(ix) * dx, T(0.1) + T(iy) * dx, T(0.1) + T(iz) * dx))
      var poolObj: ForkJoinPool
      if nThreads > 0:
        poolObj = initForkJoinPool(nThreads)
      for _ in 0 ..< 2:
        if nThreads == 0: f.step(T(1.0 / 120.0))
        else: f.stepParallel(T(1.0 / 120.0), poolObj)
      let m0 = getOccupiedMem()
      for _ in 0 ..< 8:
        if nThreads == 0: f.step(T(1.0 / 120.0))
        else: f.stepParallel(T(1.0 / 120.0), poolObj)
      let memDelta = getOccupiedMem() - m0
      let h = f.fluidStateHash()
      if nThreads > 0:
        poolObj.shutdown()
      (h, memDelta)

    let s0 = runOne(0)
    let t1 = runOne(1)
    let t2 = runOne(2)
    let t4 = runOne(4)
    let t8 = runOne(8)
    check s0.h == expectedHash
    check s0.h == t1.h
    check s0.h == t2.h
    check s0.h == t4.h
    check s0.h == t8.h
    check s0.memDelta == 0
    check t4.memDelta == 0

  test "float64 512-particle dam break S==T1==T2==T4==T8 & 0 B steady-state allocs":
    runDamBreak[float64](0x2C95F050892CEC7D'u64)

  test "float32 512-particle dam break S==T1==T2==T4==T8 & 0 B steady-state allocs":
    runDamBreak[float32](0xE5A1E3AE6DF2044D'u64)

# =============================================================================
# S51-6: End-to-End MultiPhysicsWorld Coupled Determinism (f64 & f32)
# =============================================================================
suite "Slice 51 — S51-6: End-to-End MultiPhysicsWorld Coupled Determinism (f64 & f32)":
  proc runCoupledSim[T: SomeFloat](): tuple[h: uint64; memDelta: int] =
    var cfg = defaultPbfConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    var f = initPbfFluid[T](cfg)
    let dx = T(0.06)
    for ix in 0 ..< 4:
      for iy in 0 ..< 4:
        for iz in 0 ..< 4:
          f.addFluidParticle(vec3(T(-0.09) + T(ix) * dx, T(0.15) + T(iy) * dx, T(-0.09) + T(iz) * dx))

    var w = initWorld[T]()
    let floorShape = boxShape(vec3(T(5.0), T(0.5), T(5.0)))
    discard w.createBody(defaultBodyDef[T](
      floorShape, btStatic,
      pos = vec3(T(0.0), T(-0.5), T(0.0)), rot = identityQuat[T](), mass = T(0.0)
    ))
    let cubeShape = boxShape(vec3(T(0.15), T(0.15), T(0.15)))
    let bh = w.createBody(defaultBodyDef[T](
      cubeShape, btDynamic,
      pos = vec3(T(0.0), T(0.55), T(0.0)), rot = identityQuat[T](), mass = T(1.5)
    ))

    var c = initMultiPhysicsCoupler[T]()
    c.registerRigid(w, f, bh)
    var softs: seq[SoftBody[T]] = @[]
    var arts: seq[Articulation[T]] = @[]
    let grav = vec3(T(0), T(-9.81), T(0))
    let dt = T(1.0 / 120.0)

    # Warmup 2 steps
    for _ in 0 ..< 2:
      stepMultiPhysics(c, f, w, softs, arts, grav, dt)
    let mem0 = getOccupiedMem()
    for _ in 0 ..< 6:
      stepMultiPhysics(c, f, w, softs, arts, grav, dt)
    let memDelta = getOccupiedMem() - mem0
    let h = multiPhysicsStateHash(f, w, softs, arts)
    (h, memDelta)

  test "float64 coupled fluid-rigid stepMultiPhysics() determinism & 0 B steady-state allocs":
    let a = runCoupledSim[float64]()
    let b = runCoupledSim[float64]()
    check a.h == b.h
    check a.h != 0'u64
    check a.memDelta == 0

  test "float32 coupled fluid-rigid stepMultiPhysics() determinism & 0 B steady-state allocs":
    let a = runCoupledSim[float32]()
    let b = runCoupledSim[float32]()
    check a.h == b.h
    check a.h != 0'u64
    check a.memDelta == 0
