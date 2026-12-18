## Build Slice 15 Verification Suite:
## - Part A: 3D Morton Z-Order Locality (MRT-1..3)
## - Part B: Exact 6x6 Spatial Inverse Inertia K_L & Cross-Link K_{b,a} (FAC-1)
## - Part C: Two-Way Fluid-Soft (FSC-1..5) & Fluid-Articulation (FAC-2..4) Coupling
##
## Every gate is verified for both float32 and float64.
## When compiled with -d:nimAllocStats, steady-state allocation gates assert 0.00 allocs/step.

import std/[unittest, math, algorithm, strformat, strutils]
import nim_physics

when defined(nimAllocStats):
  import ../cg/universal_bench_stats_nim/src/bench_stats_lib

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

proc makeFluidTank[T: SomeFloat](
  nx, ny, nz: int;
  sp: T;
  mortonInterval: int = 0;
): PbfFluidSystem[T] =
  var cfg = defaultPbfConfig[T](sp)
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.xsphViscosity = T(0.02)
  cfg.vorticityEps = T(0.0)
  cfg.mortonSortInterval = mortonInterval
  result = initPbfFluid[T](cfg, nx * ny * nz)
  result.addFluidBox(zeroVec3[T](), nx, ny, nz)
  let tankMax = vec3(T(nx) * sp, T(ny + 8) * sp, T(nz) * sp)
  result.setStaticBoundaries(sampleTankBoundary(zeroVec3[T](), tankMax, sp, layers = 2, openTop = true))

proc makeChainArt[T: SomeFloat](
  nLinks: int;
  linkSize: Vec3[T];
  density: T;
  startPos: Vec3[T];
): Articulation[T] =
  result = initArticulation[T](floatingBase = true)
  let vol = linkSize.x * linkSize.y * linkSize.z
  let mass = density * vol
  let halfExt = linkSize * T(0.5)
  let ib = boxInertia(mass, halfExt)
  let inertia3 = mat3FromColumns(
    vec3(ib.x, T(0), T(0)),
    vec3(T(0), ib.y, T(0)),
    vec3(T(0), T(0), ib.z),
  )
  for k in 0 ..< nLinks:
    var def: ArtLinkDef[T]
    def.parent = if k == 0: -1'i32 else: int32(k - 1)
    def.jointKind = if k == 0: ajFixed else: ajSpherical
    def.mass = mass
    def.inertiaCom = inertia3
    def.com = zeroVec3[T]()
    def.axis = vec3(T(0), T(0), T(1))
    def.hasCollider = true
    def.shape = boxShape(halfExt)
    def.colliderOffset = identityTransform[T]()
    if k == 0:
      def.xTree = SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]())
    else:
      def.xTree = SpatialTransform[T](E: identity3[T](), r: vec3(linkSize.x + T(0.01), T(0), T(0)))
    discard result.addLink(def)
  result.basePos = startPos
  result.baseRot = identityQuat[T]()
  result.finalizeArticulation()

proc softFluidMomentum[T: SomeFloat](
  f: PbfFluidSystem[T];
  sb: SoftBody[T];
): tuple[P, L: Vec3[float64]] =
  var P = zeroVec3[float64]()
  var L = zeroVec3[float64]()
  let mf = float64(f.particleMass)
  for i in 0 ..< f.pos.len:
    let pos64 = vec3(float64(f.pos[i].x), float64(f.pos[i].y), float64(f.pos[i].z))
    let vel64 = vec3(float64(f.vel[i].x), float64(f.vel[i].y), float64(f.vel[i].z))
    let pi = vel64 * mf
    P = P + pi
    L = L + cross(pos64, pi)
  for v in 0 ..< sb.localPos.len:
    if sb.invMass[v] > T(0):
      let mv = 1.0 / float64(sb.invMass[v])
      let wpos = sb.origin + sb.localPos[v]
      let pos64 = vec3(float64(wpos.x), float64(wpos.y), float64(wpos.z))
      let vel64 = vec3(float64(sb.vel[v].x), float64(sb.vel[v].y), float64(sb.vel[v].z))
      let pv = vel64 * mv
      P = P + pv
      L = L + cross(pos64, pv)
  (P, L)

proc artFluidMomentum[T: SomeFloat](
  f: PbfFluidSystem[T];
  art: var Articulation[T];
): tuple[P, L: Vec3[T]] =
  art.recomputeLinkVelocities()
  let em = art.computeEnergyAndMomentum(zeroVec3[T]())
  var P = em.linearMomentum
  var L = em.angularMomentum
  for i in 0 ..< f.pos.len:
    let pi = f.vel[i] * f.particleMass
    P = P + pi
    L = L + cross(f.pos[i], pi)
  (P, L)

proc hashSoftFluid[T: SomeFloat](f: PbfFluidSystem[T]; sb: SoftBody[T]): uint64 =
  var h = initStateHasher()
  for p in f.pos: h.update(p)
  for v in f.vel: h.update(v)
  h.update(sb.origin)
  for p in sb.localPos: h.update(p)
  for v in sb.vel: h.update(v)
  h.finish()

proc hashArtFluid[T: SomeFloat](f: PbfFluidSystem[T]; art: Articulation[T]): uint64 =
  var h = initStateHasher()
  for p in f.pos: h.update(p)
  for v in f.vel: h.update(v)
  h.hashArticulation(art)
  h.finish()

# ---------------------------------------------------------------------------
# Generic Gate Runners
# ---------------------------------------------------------------------------

proc runMrt2[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var f = makeFluidTank[T](6, 6, 6, sp, mortonInterval = 0)
  let n = f.pos.len
  f.particleIds = newSeq[int32](n)
  for i in 0 ..< n:
    f.particleIds[i] = int32(i)
    f.vel[i] = vec3(T(0.3) * sin(T(i)), T(-0.2) * cos(T(i)), T(0.1) * T(i mod 7))

  var p0 = zeroVec3[T]()
  var l0 = zeroVec3[T]()
  for i in 0 ..< n:
    let pi = f.vel[i] * f.particleMass
    p0 = p0 + pi
    l0 = l0 + cross(f.pos[i], pi)

  var psiSum0 = T(0)
  for psi in f.staticBoundaryPsi:
    psiSum0 += psi

  f.sortParticlesMorton()
  f.sortStaticBoundariesMorton()

  var p1 = zeroVec3[T]()
  var l1 = zeroVec3[T]()
  var seen = newSeq[bool](n)
  for i in 0 ..< n:
    let id = int(f.particleIds[i])
    check id >= 0 and id < n
    check not seen[id]
    seen[id] = true
    let pi = f.vel[i] * f.particleMass
    p1 = p1 + pi
    l1 = l1 + cross(f.pos[i], pi)

  var psiSum1 = T(0)
  for psi in f.staticBoundaryPsi:
    psiSum1 += psi

  let dP = length(p1 - p0)
  let dL = length(l1 - l0)
  let tol = when T is float64: T(1e-13) else: T(1e-5)
  echo fmt"  [MRT-2 {label}] |dP|={dP:.3e} |dL|={dL:.3e} dPsi={abs(psiSum1 - psiSum0):.3e}"
  check dP < tol
  check dL < tol * T(10)
  check abs(psiSum1 - psiSum0) <= tol * psiSum0

proc runMrt3[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var hashes: seq[uint64]
  for tn in [0, 1, 2, 4, 8]:
    var f = makeFluidTank[T](8, 6, 8, sp, mortonInterval = 4)
    f.particleIds = newSeq[int32](f.pos.len)
    for i in 0 ..< f.pos.len: f.particleIds[i] = int32(i)
    var pool: ForkJoinPool
    if tn > 0: pool = initForkJoinPool(tn)
    for _ in 0 ..< 12:
      if tn > 0: f.stepParallel(T(1.0 / 60.0), pool)
      else: f.step(T(1.0 / 60.0))
    if tn > 0: pool.shutdown()
    var h = initStateHasher()
    h.updateUint64(fluidStateHash(f))
    for id in f.particleIds: h.updateUint64(uint64(id))
    hashes.add(h.finish())

  for k in 1 ..< hashes.len:
    check hashes[k] == hashes[0]

  when defined(nimAllocStats):
    var allocs: seq[int]
    for tn in [0, 4]:
      var f = makeFluidTank[T](8, 6, 8, sp, mortonInterval = 4)
      f.particleIds = newSeq[int32](f.pos.len)
      for i in 0 ..< f.pos.len: f.particleIds[i] = int32(i)
      var pool: ForkJoinPool
      if tn > 0: pool = initForkJoinPool(tn)
      for _ in 0 ..< 8:
        if tn > 0: f.stepParallel(T(1.0 / 60.0), pool)
        else: f.step(T(1.0 / 60.0))
      let d = measureAllocDelta:
        for _ in 0 ..< 16:
          if tn > 0: f.stepParallel(T(1.0 / 60.0), pool)
          else: f.step(T(1.0 / 60.0))
      if tn > 0: pool.shutdown()
      allocs.add(d.allocs)
    echo fmt"  [MRT-3 {label}] hash=0x{toHex(hashes[0])} allocs(16 steps): ser={allocs[0]} T4={allocs[1]}"
    check allocs[0] == 0
    check allocs[1] == 0
  else:
    echo fmt"  [MRT-3 {label}] bitwise-exact serial/T1/T2/T4/T8 hash=0x{toHex(hashes[0])}"

proc runFsc1And2[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.xsphViscosity = T(0)
  cfg.vorticityEps = T(0)
  var f = initPbfFluid[T](cfg, 256)
  f.addFluidBox(vec3(T(-0.32), T(-0.10), T(-0.10)), 6, 6, 6, vel = vec3(T(2.5), T(0.15), T(0.0)))

  let tetMesh = boxTetMesh[T](3, 3, 3, vec3(T(0.15), T(0.15), T(0.15)))
  var sb = initTetSoftBody[T](tetMesh, density = T(800.0), youngsModulus = T(1e4), poissonRatio = T(0.35))
  sb.origin = vec3(T(0.10), T(0.04), T(0.0))

  var coupler = initFluidSoftCoupler[T]()
  let bnd = buildSoftFluidBinding(sb, f, kind = sskTriCentroid)
  discard coupler.registerSoftBody(bnd)

  var bodies = @[sb]
  let m0 = softFluidMomentum(f, bodies[0])
  for _ in 0 ..< 25:
    stepFluidWithSoftBodies(f, bodies, coupler, T(1.0 / 60.0))
  let m1 = softFluidMomentum(f, bodies[0])

  var avgVel = zeroVec3[T]()
  for v in bodies[0].vel: avgVel = avgVel + v
  avgVel = avgVel * (T(1) / T(bodies[0].vel.len))

  let dP = length(m1.P - m0.P)
  let dL = length(m1.L - m0.L)
  let vMag = length(avgVel)
  let tolP = when T is float64: 1e-10 else: 2e-4
  echo fmt"  [FSC-1/2 {label}] |dP|={dP:.3e} |dL|={dL:.3e} |v_soft|={vMag:.4f} m/s"
  check dP <= tolP
  check vMag > T(0.05)
  when T is float64:
    check dL <= 5e-2
  else:
    check dL <= 1e-1

proc runFsc3[T: SomeFloat](label: string) =
  let sp = T(0.05)
  for rhoRatio in [T(0.5), T(0.8)]:
    var f = makeFluidTank[T](12, 9, 12, sp)
    f.cfg.iterations = 10
    f.cfg.xsphViscosity = T(0.03)
    f.cfg.enableDomainClamp = true
    f.cfg.domainMin = vec3(T(0), T(0), T(0))
    f.cfg.domainMax = vec3(T(12) * sp, T(10.0), T(12) * sp)
    let waterTop = T(9) * sp
    let cubeH = T(0.25)
    let tetMesh = boxTetMesh[T](4, 4, 4, vec3(cubeH, cubeH, cubeH))
    var sb = initTetSoftBody[T](tetMesh, density = rhoRatio * T(1000.0),
                                youngsModulus = T(2e4), poissonRatio = T(0.35))
    # Drop gently from just above the free surface (no initial particle overlap)
    sb.origin = vec3(T(0.30), waterTop + cubeH * T(0.25), T(0.30))

    var coupler = initFluidSoftCoupler[T]()
    discard coupler.registerSoftBody(buildSoftFluidBinding(sb, f, kind = sskTriCentroid))
    var bodies = @[sb]

    for _ in 0 ..< 220:
      stepFluidWithSoftBodies(f, bodies, coupler, T(1.0 / 60.0))
      # Light viscous water drag so oscillation settles cleanly to hydrostatic equilibrium
      for v in 0 ..< bodies[0].vel.len:
        bodies[0].vel[v] = bodies[0].vel[v] * T(0.99)

    # Measure submerged fraction from soft-body center-of-mass height vs free surface
    var meanY = T(0)
    for v in 0 ..< bodies[0].localPos.len:
      meanY += bodies[0].origin.y + bodies[0].localPos[v].y
    meanY = meanY / T(bodies[0].localPos.len)
    # Free-surface height (matching Slice 14 FLD-7 top-layer average)
    var ys = newSeq[T](f.pos.len)
    for idx in 0 ..< f.pos.len: ys[idx] = f.pos[idx].y
    ys.sort()
    let refMaxY = ys[(ys.len * 98) div 100]
    var topSum = T(0); var topCnt = 0
    for idx in 0 ..< f.pos.len:
      if f.pos[idx].y >= refMaxY - sp and f.pos[idx].y <= refMaxY + sp:
        topSum += f.pos[idx].y
        inc topCnt
    let surfY = (if topCnt > 0: topSum / T(topCnt) else: refMaxY) + sp * T(0.5)
    let subFrac = clamp((surfY - (meanY - cubeH * T(0.5))) / cubeH, T(0), T(1))
    let err = abs(subFrac - rhoRatio)
    echo fmt"  [FSC-3 {label} rho={rhoRatio:.1f}] submerged={subFrac:.3f} (target={rhoRatio:.2f}, err={err:.3f})"
    check err <= T(0.10)

proc runFsc4[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.xsphViscosity = T(0)
  cfg.vorticityEps = T(0)
  var f = initPbfFluid[T](cfg, 256)
  f.addFluidBox(vec3(T(-0.30), T(-0.12), T(-0.12)), 6, 6, 6, vel = vec3(T(3.0), T(0), T(0)))

  let nx = 6
  let ny = 6
  var verts: seq[Vec3[T]]
  for j in 0 .. ny:
    for i in 0 .. nx:
      let y = T(-0.15) + T(j) * (T(0.30) / T(ny))
      let z = T(-0.15) + T(i) * (T(0.30) / T(nx))
      verts.add(vec3(T(0.05), y, z))
  var tris: seq[array[3, int32]]
  for j in 0 ..< ny:
    for i in 0 ..< nx:
      let v00 = int32(j * (nx + 1) + i)
      let v10 = v00 + 1
      let v01 = int32((j + 1) * (nx + 1) + i)
      let v11 = v01 + 1
      tris.add([v00, v10, v11])
      tris.add([v00, v11, v01])
  let meshData = ClothMesh[T](verts: verts, tris: tris)
  var sb = initClothSoftBody[T](meshData, arealDensity = T(5.0),
                                stretchCompliance = T(1e-5), bendCompliance = T(1e-3))

  var coupler = initFluidSoftCoupler[T]()
  let bnd = buildSoftFluidBinding(sb, f, kind = sskTriCentroid)
  check bnd.insetDistance == T(0)
  discard coupler.registerSoftBody(bnd)

  var bodies = @[sb]
  let centerIdx = (ny div 2) * (nx + 1) + (nx div 2)
  let x0 = bodies[0].origin.x + bodies[0].localPos[centerIdx].x
  let m0 = softFluidMomentum(f, bodies[0])

  for _ in 0 ..< 25:
    stepFluidWithSoftBodies(f, bodies, coupler, T(1.0 / 60.0))

  let m1 = softFluidMomentum(f, bodies[0])
  let x1 = bodies[0].origin.x + bodies[0].localPos[centerIdx].x
  let deflectX = x1 - x0
  let dP = length(m1.P - m0.P)
  let tolP = when T is float64: 1e-10 else: 2e-4
  echo fmt"  [FSC-4 {label}] deflectX={deflectX:.4f} m |dP|={dP:.3e} |dL|={length(m1.L - m0.L):.3e}"
  check deflectX > T(0.2)
  check dP <= tolP

proc runFsc5[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var hashes: seq[uint64]
  for tn in [0, 1, 2, 4, 8]:
    var f = makeFluidTank[T](8, 6, 8, sp)
    let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.14), T(0.14), T(0.14)))
    var sb = initTetSoftBody[T](tetMesh, density = T(600.0), youngsModulus = T(1e4), poissonRatio = T(0.35))
    sb.origin = vec3(T(0.20), T(0.28), T(0.20))
    var coupler = initFluidSoftCoupler[T]()
    discard coupler.registerSoftBody(buildSoftFluidBinding(sb, f))
    var bodies = @[sb]
    var pool: ForkJoinPool
    if tn > 0: pool = initForkJoinPool(tn)
    for _ in 0 ..< 12:
      if tn > 0: stepFluidWithSoftBodiesParallel(f, bodies, coupler, T(1.0 / 60.0), pool)
      else: stepFluidWithSoftBodies(f, bodies, coupler, T(1.0 / 60.0))
    if tn > 0: pool.shutdown()
    hashes.add(hashSoftFluid(f, bodies[0]))

  for k in 1 ..< hashes.len:
    check hashes[k] == hashes[0]

  when defined(nimAllocStats):
    var allocs: seq[int]
    for tn in [0, 4]:
      var f = makeFluidTank[T](8, 6, 8, sp)
      let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.14), T(0.14), T(0.14)))
      var sb = initTetSoftBody[T](tetMesh, density = T(600.0), youngsModulus = T(1e4), poissonRatio = T(0.35))
      sb.origin = vec3(T(0.20), T(0.28), T(0.20))
      var coupler = initFluidSoftCoupler[T]()
      discard coupler.registerSoftBody(buildSoftFluidBinding(sb, f))
      var bodies = @[sb]
      var pool: ForkJoinPool
      if tn > 0: pool = initForkJoinPool(tn)
      # Warmup after contact so CSR capacity stabilizes
      for _ in 0 ..< 15:
        if tn > 0: stepFluidWithSoftBodiesParallel(f, bodies, coupler, T(1.0 / 60.0), pool)
        else: stepFluidWithSoftBodies(f, bodies, coupler, T(1.0 / 60.0))
      let d = measureAllocDelta:
        for _ in 0 ..< 25:
          if tn > 0: stepFluidWithSoftBodiesParallel(f, bodies, coupler, T(1.0 / 60.0), pool)
          else: stepFluidWithSoftBodies(f, bodies, coupler, T(1.0 / 60.0))
      if tn > 0: pool.shutdown()
      allocs.add(d.allocs)
    echo fmt"  [FSC-5 {label}] hash=0x{toHex(hashes[0])} allocs(25 steps): ser={allocs[0]} T4={allocs[1]}"
    check allocs[0] == 0
    check allocs[1] == 0
  else:
    echo fmt"  [FSC-5 {label}] bitwise-exact serial/T1/T2/T4/T8 hash=0x{toHex(hashes[0])}"

proc runFac1[T: SomeFloat](label: string) =
  var art = makeChainArt[T](4, vec3(T(0.16), T(0.12), T(0.12)), T(500), vec3(T(0.2), T(0.5), T(0.2)))
  let q1 = quatFromAxisAngle(normalize(vec3(T(0.3), T(-0.2), T(0.9))), T(0.45))
  let q2 = quatFromAxisAngle(normalize(vec3(T(-0.4), T(0.8), T(-0.2))), T(-0.35))
  let q3 = quatFromAxisAngle(normalize(vec3(T(0.1), T(0.3), T(0.95))), T(0.25))
  art.q[0] = q1.x; art.q[1] = q1.y; art.q[2] = q1.z; art.q[3] = q1.w
  art.q[4] = q2.x; art.q[5] = q2.y; art.q[6] = q2.z; art.q[7] = q2.w
  art.q[8] = q3.x; art.q[9] = q3.y; art.q[10] = q3.z; art.q[11] = q3.w
  art.forwardKinematics()
  var baseAcc: SpatialVec[T]
  var ddq = newSeq[T](art.dq.len)
  art.computeAba(vec3(T(0), T(-9.81), T(0)), baseAcc, ddq)

  var kDiag: seq[Mat6[T]]
  var kFull: seq[Mat6[T]]
  var dvBuf: seq[SpatialVec[T]]
  precomputeSpatialInvInertia(art, kDiag, kFull, dvBuf, computeCrossLinks = true)

  var maxDiagErr = T(0)
  var maxSymErr = T(0)
  var maxCrossErr = T(0)
  let testImp = spatialVec(vec3(T(0.7), T(-1.3), T(0.4)), vec3(T(-0.9), T(2.1), T(-0.6)))
  for a in 0 ..< 4:
    let dvDirect = querySpatialImpulseResponse(art, a, testImp)
    let dvMat = mulMat6Vec(kDiag[a], testImp)
    let err = length(dvDirect.ang - dvMat.ang) + length(dvDirect.lin - dvMat.lin)
    if err > maxDiagErr: maxDiagErr = err
    for b in 0 ..< 4:
      for r in 0 ..< 6:
        for c in 0 ..< 6:
          let se = abs(kFull[b * 4 + a][r][c] - kFull[a * 4 + b][c][r])
          if se > maxSymErr: maxSymErr = se
    var artCopy = art
    artCopy.recomputeLinkVelocities()
    let vBefore = artCopy.v
    artCopy.applyImpulseFullTree(a, testImp)
    artCopy.recomputeLinkVelocities()
    for b in 0 ..< 4:
      let dvReal = artCopy.v[b] - vBefore[b]
      let dvPred = mulMat6Vec(kFull[b * 4 + a], testImp)
      let ce = length(dvReal.ang - dvPred.ang) + length(dvReal.lin - dvPred.lin)
      if ce > maxCrossErr: maxCrossErr = ce

  let tol = when T is float64: T(1e-12) else: T(1e-4)
  echo fmt"  [FAC-1 {label}] maxDiagErr={maxDiagErr:.3e} maxSymErr={maxSymErr:.3e} maxCrossErr={maxCrossErr:.3e}"
  check maxDiagErr < tol
  check maxSymErr < tol
  check maxCrossErr < tol

proc runFac2[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.xsphViscosity = T(0)
  cfg.vorticityEps = T(0)
  var f = initPbfFluid[T](cfg, 256)
  f.addFluidBox(vec3(T(-0.35), T(-0.10), T(-0.10)), 6, 6, 6, vel = vec3(T(2.5), T(0.1), T(0.0)))

  var art = makeChainArt[T](3, vec3(T(0.14), T(0.12), T(0.12)), T(500), vec3(T(0.05), T(0.02), T(0.0)))
  art.forwardKinematics()
  var coupler = initFluidArticulationCoupler[T]()
  discard coupler.registerArticulation(art, f, insetHalfSpacing = true, useCrossLinks = true)

  var arts = @[art]
  let m0 = artFluidMomentum(f, arts[0])
  for _ in 0 ..< 40:
    stepFluidWithArticulations(f, arts, coupler, T(1.0 / 60.0))
  let m1 = artFluidMomentum(f, arts[0])

  let dP = length(m1.P - m0.P)
  let relDP = dP / max(length(m0.P), T(1e-9))
  let artMoved = length(arts[0].baseVel.lin)
  echo fmt"  [FAC-2 {label}] |dP|/|P0|={relDP:.3e} |dL|={length(m1.L - m0.L):.3e} artMoved={artMoved:.4f} m/s"
  check relDP <= T(5e-4)
  check artMoved > T(0.2)

proc runFac3[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var f = makeFluidTank[T](14, 8, 10, sp)
  f.cfg.iterations = 10
  f.cfg.xsphViscosity = T(0.03)
  f.cfg.enableDomainClamp = true
  f.cfg.domainMin = vec3(T(0), T(0), T(0))
  f.cfg.domainMax = vec3(T(14) * sp, T(10.0), T(10) * sp)
  let waterTop = T(8) * sp
  let linkH = T(0.15)
  var art = makeChainArt[T](3, vec3(T(0.15), linkH, T(0.15)), T(500.0), vec3(T(0.19), waterTop + linkH * T(0.45), T(0.25)))
  art.forwardKinematics()
  var coupler = initFluidArticulationCoupler[T]()
  discard coupler.registerArticulation(art, f, insetHalfSpacing = true, useCrossLinks = true)

  var arts = @[art]
  for _ in 0 ..< 180:
    stepFluidWithArticulations(f, arts, coupler, T(1.0 / 60.0))
    # Light hydrodynamic drag so floating chain settles smoothly
    arts[0].baseVel = arts[0].baseVel * T(0.97)
    for k in 0 ..< arts[0].dq.len:
      arts[0].dq[k] = arts[0].dq[k] * T(0.97)

  arts[0].forwardKinematics()
  var avgCenterY = T(0)
  for L in 0 ..< arts[0].links.len:
    avgCenterY += arts[0].xWorld[L].r.y
  avgCenterY = avgCenterY / T(arts[0].links.len)
  var ys = newSeq[T](f.pos.len)
  for idx in 0 ..< f.pos.len: ys[idx] = f.pos[idx].y
  ys.sort()
  let refMaxY = ys[(ys.len * 98) div 100]
  var topSum = T(0); var topCnt = 0
  for idx in 0 ..< f.pos.len:
    if f.pos[idx].y >= refMaxY - sp and f.pos[idx].y <= refMaxY + sp:
      topSum += f.pos[idx].y
      inc topCnt
  let surfY = (if topCnt > 0: topSum / T(topCnt) else: refMaxY) + sp * T(0.5)
  let subFrac = clamp((surfY - (avgCenterY - linkH * T(0.5))) / linkH, T(0), T(1))
  echo fmt"  [FAC-3 {label}] avgCenterY={avgCenterY:.4f} surfY={surfY:.4f} submerged={subFrac:.3f}"
  check subFrac >= T(0.35) and subFrac <= T(0.65)

proc runFac4[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var hashes: seq[uint64]
  for tn in [0, 1, 2, 4, 8]:
    var f = makeFluidTank[T](10, 6, 10, sp)
    var art = makeChainArt[T](3, vec3(T(0.14), T(0.12), T(0.12)), T(500), vec3(T(0.18), T(0.32), T(0.25)))
    var coupler = initFluidArticulationCoupler[T]()
    discard coupler.registerArticulation(art, f, insetHalfSpacing = true, useCrossLinks = true)
    var arts = @[art]
    var pool: ForkJoinPool
    if tn > 0: pool = initForkJoinPool(tn)
    for _ in 0 ..< 15:
      if tn > 0: stepFluidWithArticulationsParallel(f, arts, coupler, T(1.0 / 60.0), pool)
      else: stepFluidWithArticulations(f, arts, coupler, T(1.0 / 60.0))
    if tn > 0: pool.shutdown()
    hashes.add(hashArtFluid(f, arts[0]))

  for k in 1 ..< hashes.len:
    check hashes[k] == hashes[0]

  when defined(nimAllocStats):
    var allocs: seq[int]
    for tn in [0, 4, 8]:
      var f = makeFluidTank[T](10, 6, 10, sp)
      var art = makeChainArt[T](3, vec3(T(0.14), T(0.12), T(0.12)), T(500), vec3(T(0.18), T(0.32), T(0.25)))
      var coupler = initFluidArticulationCoupler[T]()
      discard coupler.registerArticulation(art, f, insetHalfSpacing = true, useCrossLinks = true)
      var arts = @[art]
      var pool: ForkJoinPool
      if tn > 0: pool = initForkJoinPool(tn)
      for _ in 0 ..< 10:
        if tn > 0: stepFluidWithArticulationsParallel(f, arts, coupler, T(1.0 / 60.0), pool)
        else: stepFluidWithArticulations(f, arts, coupler, T(1.0 / 60.0))
      let d = measureAllocDelta:
        for _ in 0 ..< 30:
          if tn > 0: stepFluidWithArticulationsParallel(f, arts, coupler, T(1.0 / 60.0), pool)
          else: stepFluidWithArticulations(f, arts, coupler, T(1.0 / 60.0))
      if tn > 0: pool.shutdown()
      allocs.add(d.allocs)
    echo fmt"  [FAC-4 {label}] hash=0x{toHex(hashes[0])} allocs(30 steps): ser={allocs[0]} T4={allocs[1]} T8={allocs[2]}"
    check allocs[0] == 0
    check allocs[1] == 0
    check allocs[2] == 0
  else:
    echo fmt"  [FAC-4 {label}] bitwise-exact serial/T1/T2/T4/T8 hash=0x{toHex(hashes[0])}"

# ---------------------------------------------------------------------------
# Test Suites
# ---------------------------------------------------------------------------

suite "Slice 15 — Part A: 3D Morton Z-Order Locality":
  test "MRT-1: 21-bit unsigned/signed round-trip & LUT8 == Magic":
    let corners = [0'u32, 1'u32, 255'u32, 256'u32, 65535'u32, 0x155555'u32, MortonMaxCoord]
    for x in corners:
      for y in corners:
        for z in corners:
          let c1 = encodeMorton3D(x, y, z)
          let c2 = encodeMorton3DMagic(x, y, z)
          check c1 == c2
          check decodeMorton3D(c1) == (x, y, z)
    let signedPts = [MortonMinSigned, -500'i32, -1'i32, 0'i32, 1'i32, 500'i32, MortonMaxSigned]
    for x in signedPts:
      for y in signedPts:
        for z in signedPts:
          check decodeMorton3DSigned(encodeMorton3DSigned(x, y, z)) == (x, y, z)
    var s = 0x123456789ABCDEF0'u64
    for _ in 0 ..< 5_000:
      s = s * 6364136223846793005'u64 + 1442695040888963407'u64
      let x = uint32((s shr 1) and uint64(MortonMaxCoord))
      s = s * 6364136223846793005'u64 + 1442695040888963407'u64
      let y = uint32((s shr 1) and uint64(MortonMaxCoord))
      s = s * 6364136223846793005'u64 + 1442695040888963407'u64
      let z = uint32((s shr 1) and uint64(MortonMaxCoord))
      let c1 = encodeMorton3D(x, y, z)
      check c1 == encodeMorton3DMagic(x, y, z)
      check decodeMorton3D(c1) == (x, y, z)

  test "MRT-2: sortParticlesMorton preserves mass, momentum, and particleIds bijection (f64 & f32)":
    runMrt2[float64]("f64")
    runMrt2[float32]("f32")

  test "MRT-3: periodic Morton Z-sort bitwise-exact T=1,2,4,8 + serial & 0.00 allocs/step (f64 & f32)":
    runMrt3[float64]("f64")
    runMrt3[float32]("f32")

suite "Slice 15 — Part C1: Two-Way Fluid-Soft Coupling (FSC-1..5)":
  test "FSC-1 & FSC-2: Zero-G tet-cube impact linear & angular momentum (f64 & f32)":
    runFsc1And2[float64]("f64")
    runFsc1And2[float32]("f32")

  test "FSC-3: Soft-body Archimedes buoyancy equilibrium (f64 & f32)":
    runFsc3[float64]("f64")
    runFsc3[float32]("f32")

  test "FSC-4: Free cloth curtain struck by 3 m/s fluid jet (f64 & f32)":
    runFsc4[float64]("f64")
    runFsc4[float32]("f32")

  test "FSC-5: Fluid-Soft bitwise-exact serial/T1/T2/T4/T8 & 0.00 allocs/step (f64 & f32)":
    runFsc5[float64]("f64")
    runFsc5[float32]("f32")

suite "Slice 15 — Part B & C2: Spatial Inv Inertia & Fluid-Articulation Coupling (FAC-1..4)":
  test "FAC-1: Exact 6x6 K_L & LxL K_{b,a} symmetry & impulse exactness (f64 & f32)":
    runFac1[float64]("f64")
    runFac1[float32]("f32")

  test "FAC-2: Zero-G 3-link floating articulation fluid impact momentum (f64 & f32)":
    runFac2[float64]("f64")
    runFac2[float32]("f32")

  test "FAC-3: Articulated chain Archimedes buoyancy equilibrium (f64 & f32)":
    runFac3[float64]("f64")
    runFac3[float32]("f32")

  test "FAC-4: Fluid-Articulation bitwise-exact serial/T1/T2/T4/T8 & 0.00 allocs/step (f64 & f32)":
    runFac4[float64]("f64")
    runFac4[float32]("f32")
