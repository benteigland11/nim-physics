## Cycle 73 (Slot 1) Prototype 2: Unified Multiphase XSPH, Vorticity & Inter-Phase Cohesion
## inside MultiPhysicsCoupler[T] (ContigSlab + CSR, Serial + Parallel T=1,4,8, Zero-Alloc, Exact Conservation)
## Verifies:
##   2A: Zero-G 4-paradigm 10:1 multiphase collision (Rigid + Soft + Articulation + 10:1 Fluid w/ Cleary XSPH + Cohesion)
##       -> exact |dP| conservation across all 4 paradigms
##   2B: Immiscible Oil-Water (500 vs 1000 kg/m^3) separation around dynamic Rigid + Soft bodies (baseline vs unified)
##   2C: Slab vs CSR exact parity, Serial == T=1 == T=4 == T=8, SSE2 ARC == AVX2 ARC == SSE2 ORC, 0.00 allocs/step

import std/[math, strformat, times]
import ../../src/nim_physics

type
  UnifiedFluidXsphCtx[T: SomeFloat] = object
    n: int
    m, rho0, vol0, h, h2, invH, cW, cGradW, normEps: T
    subDt, xsphC, vortEps: T
    isMultiphase, hasCohesion, useSlab, ffHasOv: bool
    ffMax: int32
    nPhases: int
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    rho: ptr UncheckedArray[T]
    vortX, vortY, vortZ, vortMag: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    pMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    cohesionMat: ptr UncheckedArray[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]

proc unifiedVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedFluidXsphCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    var wx = T(0); var wy = T(0); var wz = T(0)

    template accumVort(jRaw: int32) =
      let j = int(jRaw)
      if j != i:
        let rx = xi - c.px[j]; let ry = yi - c.py[j]; let rz = zi - c.pz[j]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2 and r2 > T(0):
          let q = sqrt(r2) * c.invH
          let d = T(1) - q
          let gs = c.cGradW * (d * d * d)
          let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
          let dvx = c.vx[j] - vxi; let dvy = c.vy[j] - vyi; let dvz = c.vz[j] - vzi
          wx += dvy * gz - dvz * gy
          wy += dvz * gx - dvx * gz
          wz += dvx * gy - dvy * gx

    if c.useSlab:
      let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax)
      for k in 0 ..< cnt: accumVort(c.ffSlab[base + k])
      if c.ffHasOv:
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumVort(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accumVort(c.ffIdx[e])

    c.vortX[i] = wx; c.vortY[i] = wy; c.vortZ[i] = wz
    c.vortMag[i] = sqrt(wx * wx + wy * wy + wz * wz)

proc unifiedXsphCohesionWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedFluidXsphCtx[T]](rawCtx)
  let vortNormEps = when T is float32: T(1e-4) else: T(1e-7)
  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    var dvx = T(0); var dvy = T(0); var dvz = T(0)
    var ex = T(0); var ey = T(0); var ez = T(0)

    if c.isMultiphase:
      let pi = int(c.phaseId[i])
      let phI = c.phases[pi]
      let mi = c.pMass[i]
      let ci = phI.xsphViscosity
      let vortEpsI = phI.vorticityEps
      let phiI = max(c.rho[i] / phI.restDensity, T(0.5))

      template accumMp(jRaw: int32) =
        let j = int(jRaw)
        if j != i:
          let rx = xi - c.px[j]; let ry = yi - c.py[j]; let rz = zi - c.pz[j]
          let r2 = rx * rx + ry * ry + rz * rz
          if r2 < c.h2:
            let r = sqrt(r2)
            let q = r * c.invH
            let d = T(1) - q
            let d2 = d * d
            let pj = int(c.phaseId[j])
            let mj = c.pMass[j]
            if ci > T(0):
              let phJ = c.phases[pj]
              let cj = phJ.xsphViscosity
              if cj > T(0):
                let cIJ = (T(2) * ci * cj) / (ci + cj)
                let phiJ = max(c.rho[j] / phJ.restDensity, T(0.5))
                let w = c.cW * (d2 * d2) * (T(1) + T(4) * q)
                let s = cIJ * (T(2) * mj / (mi + mj)) * (T(2) * c.vol0 / (phiI + phiJ)) * w
                dvx += (c.vx[j] - vxi) * s
                dvy += (c.vy[j] - vyi) * s
                dvz += (c.vz[j] - vzi) * s
            if c.hasCohesion and r > c.normEps:
              let gam = c.cohesionMat[pi * c.nPhases + pj]
              if gam != T(0):
                let cVal = evalCohesionC(r, c.h)
                if cVal != T(0):
                  let sc = -gam * mj * cVal * c.subDt / r
                  dvx += rx * sc; dvy += ry * sc; dvz += rz * sc
            if vortEpsI > T(0):
              let gs = c.cGradW * (d2 * d) * c.vortMag[j] * c.vol0
              ex += rx * gs; ey += ry * gs; ez += rz * gs

      if c.useSlab:
        let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax)
        for k in 0 ..< cnt: accumMp(c.ffSlab[base + k])
        if c.ffHasOv:
          for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumMp(c.ffOvIdx[e])
      else:
        for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accumMp(c.ffIdx[e])

      var vnx = vxi + dvx; var vny = vyi + dvy; var vnz = vzi + dvz
      if vortEpsI > T(0):
        let eLen = sqrt(ex * ex + ey * ey + ez * ez)
        if eLen > vortNormEps:
          let invE = T(1) / eLen
          let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
          let wx = c.vortX[i]; let wy = c.vortY[i]; let wz = c.vortZ[i]
          vnx += (ny * wz - nz * wy) * vortEpsI * c.subDt
          vny += (nz * wx - nx * wz) * vortEpsI * c.subDt
          vnz += (nx * wy - ny * wx) * vortEpsI * c.subDt
      c.dpx[i] = vnx; c.dpy[i] = vny; c.dpz[i] = vnz
    else:
      # Single-phase momentum-conserving symmetric XSPH: 2*m / (rho_i + rho_j)
      let rhoI = max(c.rho[i], T(0.5) * c.rho0)
      let ci = c.xsphC
      let vortEpsI = c.vortEps

      template accumSp(jRaw: int32) =
        let j = int(jRaw)
        if j != i:
          let rx = xi - c.px[j]; let ry = yi - c.py[j]; let rz = zi - c.pz[j]
          let r2 = rx * rx + ry * ry + rz * rz
          if r2 < c.h2:
            let r = sqrt(r2)
            let q = r * c.invH
            let d = T(1) - q
            let d2 = d * d
            if ci > T(0):
              let rhoJ = max(c.rho[j], T(0.5) * c.rho0)
              let w = c.cW * (d2 * d2) * (T(1) + T(4) * q)
              let s = ci * (T(2) * c.m / (rhoI + rhoJ)) * w
              dvx += (c.vx[j] - vxi) * s
              dvy += (c.vy[j] - vyi) * s
              dvz += (c.vz[j] - vzi) * s
            if vortEpsI > T(0):
              let gs = c.cGradW * (d2 * d) * c.vortMag[j] * (c.m / max(c.rho[j], T(0.5) * c.rho0))
              ex += rx * gs; ey += ry * gs; ez += rz * gs

      if c.useSlab:
        let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax)
        for k in 0 ..< cnt: accumSp(c.ffSlab[base + k])
        if c.ffHasOv:
          for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumSp(c.ffOvIdx[e])
      else:
        for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accumSp(c.ffIdx[e])

      var vnx = vxi + dvx; var vny = vyi + dvy; var vnz = vzi + dvz
      if vortEpsI > T(0):
        let eLen = sqrt(ex * ex + ey * ey + ez * ez)
        if eLen > vortNormEps:
          let invE = T(1) / eLen
          let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
          let wx = c.vortX[i]; let wy = c.vortY[i]; let wz = c.vortZ[i]
          vnx += (ny * wz - nz * wy) * vortEpsI * c.subDt
          vny += (nz * wx - nx * wz) * vortEpsI * c.subDt
          vnz += (nx * wy - ny * wx) * vortEpsI * c.subDt
      c.dpx[i] = vnx; c.dpy[i] = vny; c.dpz[i] = vnz

proc applyUnifiedFluidXsphCohesion[T: SomeFloat](
  f: var PbfFluidSystem[T];
  subDt: T;
  useSlab: bool;
  pool: ptr ForkJoinPool;
) =
  let nf = f.pos.len
  if nf == 0: return
  var needPass = false
  var needVort = false
  let hasCoh = f.isMultiphase and f.cohesionMatrix.len == f.phases.len * f.phases.len and f.phases.len > 0
  if f.isMultiphase:
    if hasCoh: needPass = true
    for ph in f.phases:
      if ph.xsphViscosity > T(0): needPass = true
      if ph.vorticityEps > T(0): needPass = true; needVort = true
  else:
    if f.cfg.xsphViscosity > T(0): needPass = true
    if f.cfg.vorticityEps > T(0): needPass = true; needVort = true
  if not needPass: return

  # Pack current positions & velocities into pre-allocated f.scratch SoA buffers (0 allocs)
  for i in 0 ..< nf:
    f.scratch.predX[i] = f.pos[i].x; f.scratch.predY[i] = f.pos[i].y; f.scratch.predZ[i] = f.pos[i].z
    f.scratch.velX[i] = f.vel[i].x; f.scratch.velY[i] = f.vel[i].y; f.scratch.velZ[i] = f.vel[i].z

  let h = f.kernel.h
  var ctx = UnifiedFluidXsphCtx[T](
    n: nf, m: f.particleMass, rho0: f.cfg.restDensity,
    vol0: f.cfg.particleSpacing * f.cfg.particleSpacing * f.cfg.particleSpacing,
    h: h, h2: f.kernel.h2, invH: T(1) / h,
    cW: f.kernel.cW, cGradW: f.kernel.cGradW, normEps: T(1e-6) * h,
    subDt: subDt, xsphC: f.cfg.xsphViscosity, vortEps: f.cfg.vorticityEps,
    isMultiphase: f.isMultiphase, hasCohesion: hasCoh,
    useSlab: useSlab, ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    ffMax: f.scratch.ffSlab.maxSlab,
    nPhases: f.phases.len,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    vx: cast[ptr UncheckedArray[T]](addr f.scratch.velX[0]),
    vy: cast[ptr UncheckedArray[T]](addr f.scratch.velY[0]),
    vz: cast[ptr UncheckedArray[T]](addr f.scratch.velZ[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    vortX: cast[ptr UncheckedArray[T]](addr f.scratch.vortX[0]),
    vortY: cast[ptr UncheckedArray[T]](addr f.scratch.vortY[0]),
    vortZ: cast[ptr UncheckedArray[T]](addr f.scratch.vortZ[0]),
    vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
    dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
    dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
    dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    cohesionMat: if hasCoh: cast[ptr UncheckedArray[T]](addr f.cohesionMatrix[0]) else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab and f.scratch.ffOff.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
  )
  if needVort:
    if pool != nil: pool[].parallelFor(nf, 32, unifiedVortCurlWorker[T], addr ctx)
    else: unifiedVortCurlWorker[T](0, nf, addr ctx)
  if pool != nil: pool[].parallelFor(nf, 32, unifiedXsphCohesionWorker[T], addr ctx)
  else: unifiedXsphCohesionWorker[T](0, nf, addr ctx)
  for i in 0 ..< nf:
    f.vel[i] = vec3(f.scratch.dpX[i], f.scratch.dpY[i], f.scratch.dpZ[i])

proc makeBoxInertia[T: SomeFloat](m: T; he: Vec3[T]): Mat3[T] =
  let b = boxInertia(m, he)
  mat3FromColumns(vec3(b.x, T(0), T(0)), vec3(T(0), b.y, T(0)), vec3(T(0), T(0), b.z))

proc total4ParadigmMom[T: SomeFloat](
  f: PbfFluidSystem[T]; w: PhysicsWorld[T]; rHandles: openArray[BodyHandle];
  softs: openArray[SoftBody[T]]; arts: var openArray[Articulation[T]];
): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    result = result + f.vel[i] * m
  for h in rHandles:
    let dIdx = w.arena.denseIndex(h)
    if dIdx >= 0 and w.arena.sims[dIdx].invMass > T(0):
      result = result + w.arena.states[dIdx].linVel * (T(1) / w.arena.sims[dIdx].invMass)
  for sb in softs:
    for i in 0 ..< sb.localPos.len:
      if sb.invMass[i] > T(0):
        result = result + sb.vel[i] * (T(1) / sb.invMass[i])
  for a in 0 ..< arts.len:
    arts[a].forwardKinematics()
    for l in 0 ..< arts[a].links.len:
      let m = arts[a].links[l].mass
      if m <= T(0): continue
      let xW = arts[a].xWorld[l]; let eT = transpose(xW.E)
      let wW = eT * arts[a].v[l].ang; let v0W = eT * arts[a].v[l].lin
      let vCom = v0W + cross(wW, eT * arts[a].links[l].com)
      result = result + vCom * m

proc phaseComY[T: SomeFloat](f: PbfFluidSystem[T]; pid: uint16): T =
  var s = T(0); var cnt = 0
  for i in 0 ..< f.pos.len:
    if f.phaseId[i] == pid: s += f.pos[i].y; inc cnt
  if cnt > 0: s / T(cnt) else: T(0)

proc fluidKE[T: SomeFloat](f: PbfFluidSystem[T]): T =
  result = T(0)
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    result += T(0.5) * m * lengthSq(f.vel[i])

proc runSuite[T: SomeFloat](label: string) =
  echo "=== ", label, " ==="
  let dt = T(1.0 / 60.0)
  let sp = T(0.05)

  # --- 2A: Zero-G 4-Paradigm 10:1 Multiphase Collision (Rigid + Soft + Art + 10:1 Fluid w/ Cleary XSPH + Cohesion) ---
  block:
    for useSlab in [true, false]:
      var fcfg = defaultPbfConfig[T](sp)
      fcfg.substeps = 1; fcfg.iterations = 4; fcfg.useSlabSimd = useSlab
      var f = initPbfFluid[T](fcfg, 256)
      let pHeavy = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(2000.0), xsphViscosity: T(0.08), vorticityEps: T(0)))
      let pLight = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(200.0), xsphViscosity: T(0.02), vorticityEps: T(0)))
      f.setPhaseCohesion(pHeavy, pHeavy, T(0.06))
      f.setPhaseCohesion(pLight, pLight, T(0.04))
      f.setPhaseCohesion(pHeavy, pLight, T(0.005))
      f.addFluidBox(vec3(T(0.00), T(5.00), T(0.00)), 4, 4, 4, pHeavy, vec3(T(0.4), T(0.1), T(0)))
      f.addFluidBox(vec3(T(0.22), T(5.02), T(0.00)), 4, 4, 4, pLight, vec3(T(-0.5), T(-0.1), T(0)))
      f.reserveFluidScratch(f.pos.len, 0, 256)

      var wcfg = defaultSolverConfig[T](); wcfg.gravity = zeroVec3[T](); wcfg.substeps = 1
      var w = initWorld[T](wcfg)
      var rDef = defaultBodyDef(boxShape(vec3(T(0.05), T(0.05), T(0.05))), btDynamic, pos = vec3(T(0.18), T(5.12), T(0.08)), mass = T(0.5))
      rDef.linVel = vec3(T(-0.2), T(-0.3), T(0.1)); rDef.linDamping = T(0); rDef.angDamping = T(0)
      let rH = w.createBody(rDef)

      var sb = initTetSoftBody[T](boxTetMesh[T](2, 2, 2, vec3(T(0.09), T(0.09), T(0.09))), T(600.0), T(1.5e4), T(0.3))
      sb.origin = vec3(T(0.10), T(5.18), T(0.08))
      for i in 0 ..< sb.vel.len: sb.vel[i] = vec3(T(0.1), T(-0.2), T(-0.1))
      var softs = @[sb]

      var art = initArticulation[T](floatingBase = true)
      let lHe = vec3(T(0.04), T(0.04), T(0.04))
      discard art.addLink(ArtLinkDef[T](
        parent: -1'i32, jointKind: ajFixed, xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
        mass: T(0.4), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(0.4), lHe),
        hasCollider: true, shape: boxShape(lHe), colliderOffset: identityTransform[T](),
        friction: T(0.2), restitution: T(0.0),
      ))
      art.finalizeArticulation()
      art.basePos = vec3(T(0.28), T(5.16), T(0.08))
      art.baseVel = spatialVec(zeroVec3[T](), vec3(T(-0.2), T(0.1), T(0)))
      var arts = @[art]

      var mcfg = defaultMultiPhysicsConfig[T]()
      mcfg.useSlabSimd = useSlab
      mcfg.boundaryViscosity = T(0.05)
      mcfg.adhesionBeta = T(0.02)
      var c = initMultiPhysicsCoupler[T](mcfg)
      c.registerRigid(w, f, rH)
      c.registerSoft(softs[0], f)
      c.registerArt(arts[0], f)

      let P0 = total4ParadigmMom(f, w, [rH], softs, arts)
      var maxXsphDp = T(0)
      for _ in 0 ..< 10:
        stepMultiPhysics(c, f, w, softs, arts, zeroVec3[T](), dt)
        let Px0 = total4ParadigmMom(f, w, [rH], softs, arts)
        applyUnifiedFluidXsphCohesion(f, dt, useSlab, nil)
        let Px1 = total4ParadigmMom(f, w, [rH], softs, arts)
        let xdp = length(Px1 - Px0)
        if xdp > maxXsphDp: maxXsphDp = xdp
      let P1 = total4ParadigmMom(f, w, [rH], softs, arts)
      let dP = length(P1 - P0)
      echo &"[2A] Zero-G 4-Paradigm 10:1 (useSlab={useSlab}): |P0|={float64(length(P0)):.4f}  total|dP|={float64(dP):.3e}  xsphCohMax|dP|={float64(maxXsphDp):.3e}"

  # --- 2B: Immiscible Oil-Water (500 vs 1000) Separation Around Submerged Rigid + Soft Bodies ---
  echo "[2B] Immiscible Oil-Water (500 vs 1000) Around Submerged Rigid + Soft (60 frames)"
  for enabled in [false, true]:
    var fcfg = defaultPbfConfig[T](sp)
    fcfg.substeps = 2; fcfg.iterations = 4; fcfg.useSlabSimd = true
    var f = initPbfFluid[T](fcfg, 512)
    let pWater = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.06), vorticityEps: T(0)))
    let pOil   = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0),  xsphViscosity: T(0.08), vorticityEps: T(0)))
    f.setPhaseCohesion(pWater, pWater, T(0.05))
    f.setPhaseCohesion(pOil,   pOil,   T(0.05))
    f.setPhaseCohesion(pWater, pOil,   T(0.002))
    # Inverted unstable start: light oil on bottom, heavy water on top -> Rayleigh-Taylor + immiscible separation
    f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 6, 3, 6, pOil)
    f.addFluidBox(vec3(T(0.05), T(0.20), T(0.05)), 6, 3, 6, pWater)
    let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.45), T(0.55), T(0.45)), sp, layers = 1, openTop = true)
    f.setStaticBoundaries(tank)
    f.reserveFluidScratch(f.pos.len, tank.len, 256)

    var wcfg = defaultSolverConfig[T](); wcfg.gravity = vec3(T(0), T(-9.81), T(0)); wcfg.substeps = 1
    var w = initWorld[T](wcfg)
    let rH = w.createBody(defaultBodyDef(boxShape(vec3(T(0.045), T(0.045), T(0.045))), btDynamic, pos = vec3(T(0.16), T(0.22), T(0.18)), mass = T(0.55)))
    var sb = initTetSoftBody[T](boxTetMesh[T](2, 2, 2, vec3(T(0.09), T(0.09), T(0.09))), T(750.0), T(1.5e4), T(0.3))
    sb.origin = vec3(T(0.28), T(0.22), T(0.18))
    var softs = @[sb]; var arts: seq[Articulation[T]] = @[]
    var c = initMultiPhysicsCoupler[T](defaultMultiPhysicsConfig[T]())
    c.registerRigid(w, f, rH); c.registerSoft(softs[0], f)

    let g = vec3(T(0), T(-9.81), T(0))
    for _ in 0 ..< 60:
      stepMultiPhysics(c, f, w, softs, arts, g, dt)
      if enabled:
        applyUnifiedFluidXsphCohesion(f, dt * T(0.5), true, nil)
    let yOil = phaseComY(f, pOil)
    let yWat = phaseComY(f, pWater)
    let ke = fluidKE(f)
    echo &"  unifiedXsphCoh={($enabled):5s}: yOil={float64(yOil):.4f}  yWater={float64(yWat):.4f}  dY(oil-wat)={float64(yOil - yWat):+.4f} m  fluidKE={float64(ke):.4f} J"

  # --- 2C: Slab vs CSR Parity, Thread Determinism (S==T1==T4==T8), Throughput & Zero-Alloc (N=2,048) ---
  block:
    proc build2k(useSlab: bool): tuple[c: MultiPhysicsCoupler[T], f: PbfFluidSystem[T], w: PhysicsWorld[T], softs: seq[SoftBody[T]], arts: seq[Articulation[T]]] =
      var fcfg = defaultPbfConfig[T](sp)
      fcfg.substeps = 1; fcfg.iterations = 4; fcfg.useSlabSimd = useSlab
      var f = initPbfFluid[T](fcfg, 2048)
      let pW = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1000.0), xsphViscosity: T(0.05), vorticityEps: T(0.02)))
      let pO = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0),  xsphViscosity: T(0.08), vorticityEps: T(0.02)))
      f.setPhaseCohesion(pW, pW, T(0.05)); f.setPhaseCohesion(pO, pO, T(0.05)); f.setPhaseCohesion(pW, pO, T(0.005))
      f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 16, 4, 16, pW)
      f.addFluidBox(vec3(T(0.05), T(0.25), T(0.05)), 16, 4, 16, pO)
      let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.95), T(0.65), T(0.95)), sp, layers = 1, openTop = true)
      f.setStaticBoundaries(tank)
      f.reserveFluidScratch(f.pos.len, tank.len, 256)
      var wcfg = defaultSolverConfig[T](); wcfg.gravity = vec3(T(0), T(-9.81), T(0)); wcfg.substeps = 1
      var w = initWorld[T](wcfg)
      let rH = w.createBody(defaultBodyDef(boxShape(vec3(T(0.06), T(0.06), T(0.06))), btDynamic, pos = vec3(T(0.45), T(0.30), T(0.45)), mass = T(1.0)))
      var mcfg = defaultMultiPhysicsConfig[T](); mcfg.useSlabSimd = useSlab
      var c = initMultiPhysicsCoupler[T](mcfg)
      c.registerRigid(w, f, rH)
      (c, f, w, newSeq[SoftBody[T]](), newSeq[Articulation[T]]())

    let g = vec3(T(0), T(-9.81), T(0))
    var (cSlab, fSlab, wSlab, sSlab, aSlab) = build2k(true)
    var (cCsr,  fCsr,  wCsr,  sCsr,  aCsr)  = build2k(false)
    # Warmup 2 steps
    for _ in 0 ..< 2:
      stepMultiPhysics(cSlab, fSlab, wSlab, sSlab, aSlab, g, dt)
      applyUnifiedFluidXsphCohesion(fSlab, dt, true, nil)
      stepMultiPhysics(cCsr, fCsr, wCsr, sCsr, aCsr, g, dt)
      applyUnifiedFluidXsphCohesion(fCsr, dt, false, nil)
    # Parity check
    var maxVdiff = T(0)
    for i in 0 ..< fSlab.vel.len:
      let d = length(fSlab.vel[i] - fCsr.vel[i])
      if d > maxVdiff: maxVdiff = d

    # Serial reference hash on next step
    var cSer = cSlab; var fSer = fSlab; var wSer = wSlab; var sSer = sSlab; var aSer = aSlab
    stepMultiPhysics(cSer, fSer, wSer, sSer, aSer, g, dt)
    applyUnifiedFluidXsphCohesion(fSer, dt, true, nil)
    let hSer = multiPhysicsStateHash(fSer, wSer, sSer, aSer)

    var allMatch = true
    var msT8 = 0.0
    for nT in [1, 4, 8]:
      var cP = cSlab; var fP = fSlab; var wP = wSlab; var sP = sSlab; var aP = aSlab
      var pool = initForkJoinPool(nT)
      let t0 = cpuTime()
      stepMultiPhysicsParallel(cP, fP, wP, sP, aP, g, dt, pool)
      applyUnifiedFluidXsphCohesion(fP, dt, true, addr pool)
      let t1 = cpuTime()
      if nT == 8: msT8 = (t1 - t0) * 1000.0
      let hP = multiPhysicsStateHash(fP, wP, sP, aP)
      if hP != hSer: allMatch = false
      pool.shutdown()

    # Zero-alloc check on steady-state coupled step + unified XSPH/cohesion
    var pool4 = initForkJoinPool(4)
    stepMultiPhysicsParallel(cSlab, fSlab, wSlab, sSlab, aSlab, g, dt, pool4)
    applyUnifiedFluidXsphCohesion(fSlab, dt, true, addr pool4)
    when defined(nimAllocStats):
      let a0 = getAllocStats()
      stepMultiPhysicsParallel(cSlab, fSlab, wSlab, sSlab, aSlab, g, dt, pool4)
      applyUnifiedFluidXsphCohesion(fSlab, dt, true, addr pool4)
      let a1 = getAllocStats()
      echo &"[2C] N=2048 Slab vs CSR maxVdiff={float64(maxVdiff):.3e} | S==T1==T4==T8={allMatch} | hash={hSer:016X} | T8={msT8:.2f}ms | stats={a1 - a0}"
    else:
      echo &"[2C] N=2048 Slab vs CSR maxVdiff={float64(maxVdiff):.3e} | S==T1==T4==T8={allMatch} | hash={hSer:016X} | T8={msT8:.2f}ms"
    pool4.shutdown()

runSuite[float64]("float64")
runSuite[float32]("float32")
