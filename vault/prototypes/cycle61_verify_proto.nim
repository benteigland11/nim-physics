import std/[math, monotimes, strformat, times]
import ../../src/nim_physics
import ../../cg/universal_bench_stats_nim/src/bench_stats_lib

proc worldPointWrenchInLink[T: SomeFloat](xW: SpatialTransform[T]; worldPt, worldForce: Vec3[T]): SpatialVec[T] {.inline.} =
  let fLink = xW.E * worldForce
  let rLink = xW.E * (worldPt - xW.r)
  spatialVec(cross(rLink, fLink), fLink)

proc linkPointVelocityWorld[T: SomeFloat](xW: SpatialTransform[T]; vLink: SpatialVec[T]; worldPt: Vec3[T]): Vec3[T] {.inline.} =
  let eT = transpose(xW.E)
  (eT * vLink.lin) + cross(eT * vLink.ang, worldPt - xW.r)

# 1. Verify Rigid-Articulation restitution with friction = 0.0 vs friction = 0.3
echo "=== EXP 3b: Rigid-Articulation Restitution (mu=0.0 vs mu=0.3) ==="
for mu in [0.0'f64, 0.3'f64]:
  var wCfg = defaultSolverConfig[float64]()
  wCfg.gravity = zeroVec3[float64]()
  var w = initWorld[float64](wCfg)
  var rDef = defaultBodyDef(sphereShape(0.1'f64), btDynamic, pos = vec3(0.45'f64, 0.05'f64, 0.0'f64), mass = 2.0'f64)
  rDef.linVel = vec3(-3.0'f64, 0.5'f64, 0.0'f64)
  let rb = w.createBody(rDef)

  var art = initArticulation[float64](floatingBase = true)
  let linkSize = vec3(0.20'f64, 0.12'f64, 0.12'f64)
  let mass = 1000.0'f64 * linkSize.x * linkSize.y * linkSize.z
  let halfExt = linkSize * 0.5'f64
  let ib = boxInertia(mass, halfExt)
  let I3 = mat3FromColumns(vec3(ib.x, 0.0'f64, 0.0'f64), vec3(0.0'f64, ib.y, 0.0'f64), vec3(0.0'f64, 0.0'f64, ib.z))
  for k in 0 ..< 2:
    var def: ArtLinkDef[float64]
    def.parent = if k == 0: -1'i32 else: 0'i32
    def.jointKind = if k == 0: ajFixed else: ajRevolute
    def.mass = mass; def.inertiaCom = I3; def.com = zeroVec3[float64](); def.axis = vec3(0.0'f64, 0.0'f64, 1.0'f64)
    def.xTree = if k == 0: SpatialTransform[float64](E: identity3[float64](), r: zeroVec3[float64]())
                else: SpatialTransform[float64](E: identity3[float64](), r: vec3(0.21'f64, 0.0'f64, 0.0'f64))
    discard art.addLink(def)
  art.finalizeArticulation()
  var ddqDummy = newSeq[float64](art.nV)
  var baseAccDummy: SpatialVec[float64]
  art.computeAba(zeroVec3[float64](), baseAccDummy, ddqDummy, dtImplicit = 0.0'f64)
  var kDiag, kFull: seq[Mat6[float64]]
  var dvBuf: seq[SpatialVec[float64]]
  art.precomputeSpatialInvInertia(kDiag, kFull, dvBuf, computeCrossLinks = false)

  let contactPt = vec3(0.35'f64, 0.03'f64, 0.0'f64)
  let n = vec3(1.0'f64, 0.0'f64, 0.0'f64)
  let dIdx = w.arena.denseIndex(rb)
  let sim = w.arena.sims[dIdx]
  let rRigid = contactPt - sim.pos
  let vn0 = dot(w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid) - linkPointVelocityWorld(art.xWorld[1], art.v[1], contactPt), n)
  let rn = cross(rRigid, n)
  let kTot = sim.invMass + dot(rn, sim.invInertiaWorld * rn) + quadFormMat6(kDiag[1], worldPointWrenchInLink(art.xWorld[1], contactPt, n))
  let jN = -(1.0'f64 + 0.75'f64) * vn0 / kTot
  let impN = n * jN
  w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impN * sim.invMass
  w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, impN)
  art.applyImpulseFullTree(1, worldPointWrenchInLink(art.xWorld[1], contactPt, -impN))
  art.forwardKinematics()
  if mu > 0.0'f64:
    let vRel2 = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid) - linkPointVelocityWorld(art.xWorld[1], art.v[1], contactPt)
    let vT = vRel2 - n * dot(vRel2, n)
    let vTLen = length(vT)
    let tHat = vT * (1.0'f64 / vTLen)
    let rt = cross(rRigid, tHat)
    let kTotT = sim.invMass + dot(rt, sim.invInertiaWorld * rt) + quadFormMat6(kDiag[1], worldPointWrenchInLink(art.xWorld[1], contactPt, tHat))
    let jT = clamp(-vTLen / kTotT, -mu * jN, mu * jN)
    let impT = tHat * jT
    w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impT * sim.invMass
    w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, impT)
    art.applyImpulseFullTree(1, worldPointWrenchInLink(art.xWorld[1], contactPt, -impT))
    art.forwardKinematics()
  let vn1 = dot(w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid) - linkPointVelocityWorld(art.xWorld[1], art.v[1], contactPt), n)
  let eMeas = -vn1 / vn0
  echo &"  mu={mu:.1f}: target=0.750000 measured={eMeas:.12f} err={abs(eMeas - 0.75):.3e}"

# 2. Verify Morton Z-Order Cache Locality on Turbulent / Mixed Fluids (N = 8,000 / 16,128 / 32,768)
echo "\n=== EXP 5b: Morton Z-Order Locality on Mixed/Turbulent Fluids (float32, ARC) ==="
proc shuffleDeterministic[T: SomeFloat](f: var PbfFluidSystem[T]) =
  var state = 0x9E3779B97F4A7C15'u64
  let n = f.pos.len
  for i in countdown(n - 1, 1):
    state = state * 6364136223846793005'u64 + 1442695040888963407'u64
    let j = int((state shr 33) mod uint64(i + 1))
    swap(f.pos[i], f.pos[j])
    swap(f.vel[i], f.vel[j])
    if f.particleIds.len == n: swap(f.particleIds[i], f.particleIds[j])

for dims in [(20, 20, 20), (32, 24, 21), (32, 32, 32)]:
  let (nx, ny, nz) = dims
  let nPart = nx * ny * nz
  let sp = 0.05'f32
  let dt = 1.0'f32 / 60.0'f32
  let warmup = 4
  let frames = 12

  proc buildMixedFluid(mortonInterval: int): PbfFluidSystem[float32] =
    var cfg = defaultPbfConfig[float32](sp)
    cfg.supportScale = 2.1'f32
    cfg.kernelKind = fkWendlandC2
    cfg.solverMode = psmJacobi
    cfg.substeps = 1
    cfg.iterations = 4
    cfg.vorticityEps = 0.01'f32
    cfg.mortonSortInterval = mortonInterval
    result = initPbfFluid[float32](cfg, nPart)
    result.addFluidBox(zeroVec3[float32](), nx, ny, nz)
    shuffleDeterministic(result)
    let tank = sampleTankBoundary(
      zeroVec3[float32](),
      vec3(float32(nx + 12) * sp, float32(ny + 8) * sp, float32(nz) * sp),
      sp, layers = 1, openTop = true,
    )
    result.setStaticBoundaries(tank)
    result.reserveFluidScratch(result.pos.len, tank.len, 8)

  var serBase = 0.0'f64
  var parBase = 0.0'f64
  for mInt in [0, 16]:
    var fSer = buildMixedFluid(mInt)
    for _ in 0 ..< warmup: fSer.step(dt)
    var tSer = newSeq[float64](frames)
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      fSer.step(dt)
      let t1 = getMonoTime()
      tSer[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let sSer = computeBenchStats(tSer)

    var fPar = buildMixedFluid(mInt)
    var pool = initForkJoinPool(8)
    for _ in 0 ..< warmup: fPar.stepParallel(dt, pool)
    var tPar = newSeq[float64](frames)
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      fPar.stepParallel(dt, pool)
      let t1 = getMonoTime()
      tPar[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
    pool.shutdown()
    let sPar = computeBenchStats(tPar)
    if mInt == 0:
      serBase = sSer.medianMs
      parBase = sPar.medianMs
      echo &"  N={nPart:5d} morton= 0 (shuffled) | Ser={sSer.medianMs:6.2f} ms | T=8={sPar.medianMs:6.2f} ms ({sSer.medianMs/sPar.medianMs:.2f}x)"
    else:
      echo &"  N={nPart:5d} morton=16 (Z-order)  | Ser={sSer.medianMs:6.2f} ms ({serBase/sSer.medianMs:.2f}x vs unord) | T=8={sPar.medianMs:6.2f} ms ({parBase/sPar.medianMs:.2f}x vs unord, {sSer.medianMs/sPar.medianMs:.2f}x par)"
