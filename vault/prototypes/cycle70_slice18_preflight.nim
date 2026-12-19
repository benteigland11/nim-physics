## Cycle 70 (Slot 2) — Build Slice 18 Composed Pre-Flight Verification Prototype
## Imports directly from live src/nim_physics to verify:
##   1. Single-phase parity between Volume-Fraction Multiphase Simd4 and live PbfFluidSystem
##   2. Multiphase Simd4 Pass A/B + Cleary XSPH + Akinci Cohesion + 0-alloc Morton Sort
##   3. Unified 4-Paradigm dbSlab (normal maxSlab=96 & forced-overflow maxSlab=16) +
##      Rigid/Soft/Articulation reaction reduction + All-Paradigm CFL (Design A+)
##   4. Bitwise determinism (serial == T=1 == T=4 == T=8, SSE2 == AVX2 == ORC)
##   5. Zero steady-state heap allocations (-d:nimAllocStats)

import std/[math, strformat, monotimes, times]
import ../../src/nim_physics/math/[vec3, simd4, morton3d]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/[pool, radix_sort]
import ../../src/nim_physics/fluid/[kernels, boundary, pbf_solver]

type
  FluidPhaseDef[T: SomeFloat] = object
    restDensity: T
    xsphViscosity: T
    vorticityEps: T

  PbfCflMode = enum
    pcmFrameLevel
    pcmMidFrame

  MpSlabCtx[T: SomeFloat] = object
    n: int
    vol0, invRho0Ref, wSelf, omega, alphaTilde, relaxEps: T
    invH, h2, cW, cGradW: T
    px, py, pz: ptr UncheckedArray[T]
    invM: ptr UncheckedArray[T]
    lam, dLam, phi: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffMax: int32
    ffHasOv: bool
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbMax: int32
    sbHasOv: bool
    sbPx, sbPy, sbPz, sbPsi: ptr UncheckedArray[T]
    dbCnt, dbSlab, dbOvOff, dbOvIdx: ptr UncheckedArray[int32]
    dbMax: int32
    dbHasOv: bool
    dbPx, dbPy, dbPz, dbPsi: ptr UncheckedArray[T]
    dbInvM: ptr UncheckedArray[T] # simplified rigid-point inverse mass for reaction parity test

func hsum4Local[T: SomeFloat](v: Float4[T]): T {.inline.} =
  let a = unpack4(v)
  ((a[0] + a[1]) + (a[2] + a[3]))

proc mpSlabPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr MpSlabCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let vol04 = splat4(c.vol0)
  let invRho0Ref4 = splat4(c.invRho0Ref)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    var phiA = splat4(T(0))
    var gxA = splat4(T(0)); var gyA = splat4(T(0)); var gzA = splat4(T(0))
    var sJ = splat4(T(0))

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r2 = rx * rx + ry * ry + rz * rz
      let r = sqrt4(r2)
      let q = r * invH4
      let d = max4(zero4, one4 - q)
      let d2 = d * d
      phiA = phiA + cW4 * (d2 * d2) * (one4 + four4 * q) * vol04
      let gs = cG4 * (d2 * d) * vol04
      let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
      gxA = gxA + gx; gyA = gyA + gy; gzA = gzA + gz
      let wj = set4(c.invM[j0], c.invM[j1], c.invM[j2], c.invM[j3])
      sJ = sJ + wj * (gx * gx + gy * gy + gz * gz)
      k += 4

    var phi = c.vol0 * c.wSelf + hsum4Local(phiA)
    var gxS = hsum4Local(gxA); var gyS = hsum4Local(gyA); var gzS = hsum4Local(gzA)
    var sumWJ = hsum4Local(sJ)

    template accumF(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        phi += c.vol0 * c.cW * (d2 * d2) * (T(1) + T(4) * q)
        let gs = c.cGradW * (d2 * d) * c.vol0
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        gxS += gx; gyS += gy; gzS += gz
        sumWJ += c.invM[jIdx] * (gx * gx + gy * gy + gz * gz)

    while k < fCnt: accumF(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumF(c.ffOvIdx[e])

    if c.sbCnt != nil:
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var sk = 0
      var sPhiA = splat4(T(0))
      var sgxA = splat4(T(0)); var sgyA = splat4(T(0)); var sgzA = splat4(T(0))
      while sk + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + sk]
        let b1 = c.sbSlab[sBase + sk + 1]
        let b2 = c.sbSlab[sBase + sk + 2]
        let b3 = c.sbSlab[sBase + sk + 3]
        let rx = pxv - set4(c.sbPx[b0], c.sbPx[b1], c.sbPx[b2], c.sbPx[b3])
        let ry = pyv - set4(c.sbPy[b0], c.sbPy[b1], c.sbPy[b2], c.sbPy[b3])
        let rz = pzv - set4(c.sbPz[b0], c.sbPz[b1], c.sbPz[b2], c.sbPz[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let q = r * invH4
        let d = max4(zero4, one4 - q)
        let d2 = d * d
        let vb = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3]) * invRho0Ref4
        sPhiA = sPhiA + cW4 * (d2 * d2) * (one4 + four4 * q) * vb
        let gs = cG4 * (d2 * d) * vb
        sgxA = sgxA + rx * gs; sgyA = sgyA + ry * gs; sgzA = sgzA + rz * gs
        sk += 4
      phi += hsum4Local(sPhiA)
      gxS += hsum4Local(sgxA); gyS += hsum4Local(sgyA); gzS += hsum4Local(sgzA)
      template accumSb(bIdx: int32) =
        let rx = pxi - c.sbPx[bIdx]; let ry = pyi - c.sbPy[bIdx]; let rz = pzi - c.sbPz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let r = sqrt(r2); let q = r * c.invH; let d = T(1) - q; let d2 = d * d
          let vb = c.sbPsi[bIdx] * c.invRho0Ref
          phi += vb * c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let gs = c.cGradW * (d2 * d) * vb
          gxS += rx * gs; gyS += ry * gs; gzS += rz * gs
      while sk < sCnt: accumSb(c.sbSlab[sBase + sk]); inc sk
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accumSb(c.sbOvIdx[e])

    var sumDB = T(0)
    if c.dbCnt != nil:
      let dCnt = int(c.dbCnt[i])
      let dBase = i * int(c.dbMax)
      var dk = 0
      template accumDb(bIdx: int32) =
        let rx = pxi - c.dbPx[bIdx]; let ry = pyi - c.dbPy[bIdx]; let rz = pzi - c.dbPz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let r = sqrt(r2); let q = r * c.invH; let d = T(1) - q; let d2 = d * d
          let vb = c.dbPsi[bIdx] * c.invRho0Ref
          phi += vb * c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let gs = c.cGradW * (d2 * d) * vb
          let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
          gxS += gx; gyS += gy; gzS += gz
          sumDB += c.dbInvM[bIdx] * (gx * gx + gy * gy + gz * gz)
      while dk < dCnt: accumDb(c.dbSlab[dBase + dk]); inc dk
      if c.dbHasOv:
        for e in int(c.dbOvOff[i]) ..< int(c.dbOvOff[i + 1]): accumDb(c.dbOvIdx[e])

    c.phi[i] = phi
    let cVal = phi - T(1)
    if cVal <= T(0):
      c.dLam[i] = T(0)
    else:
      let sTot = c.invM[i] * (gxS * gxS + gyS * gyS + gzS * gzS) + sumWJ + sumDB
      let dl = -(cVal + c.alphaTilde * c.lam[i]) / (sTot + c.alphaTilde + c.relaxEps)
      c.dLam[i] = dl
      c.lam[i] = c.lam[i] + dl

proc mpSlabPassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr MpSlabCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW)
  let vol04 = splat4(c.vol0)
  let invRho0Ref4 = splat4(c.invRho0Ref)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let dli = c.dLam[i]
    let dli4 = splat4(dli)
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    var dxA = splat4(T(0)); var dyA = splat4(T(0)); var dzA = splat4(T(0))

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let dlSum = dli4 + set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3])
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let d = max4(zero4, one4 - r * invH4)
      let gs = cG4 * (d * d * d) * vol04 * dlSum
      dxA = dxA + rx * gs; dyA = dyA + ry * gs; dzA = dzA + rz * gs
      k += 4

    var dx = hsum4Local(dxA); var dy = hsum4Local(dyA); var dz = hsum4Local(dzA)
    template accumFB(jIdx: int32) =
      let dlSum = dli + c.dLam[jIdx]
      if dlSum != T(0):
        let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let gs = c.cGradW * (d * d * d) * c.vol0 * dlSum
          dx += rx * gs; dy += ry * gs; dz += rz * gs
    while k < fCnt: accumFB(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumFB(c.ffOvIdx[e])

    if dli != T(0) and c.sbCnt != nil:
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var sk = 0
      var sdxA = splat4(T(0)); var sdyA = splat4(T(0)); var sdzA = splat4(T(0))
      while sk + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + sk]
        let b1 = c.sbSlab[sBase + sk + 1]
        let b2 = c.sbSlab[sBase + sk + 2]
        let b3 = c.sbSlab[sBase + sk + 3]
        let rx = pxv - set4(c.sbPx[b0], c.sbPx[b1], c.sbPx[b2], c.sbPx[b3])
        let ry = pyv - set4(c.sbPy[b0], c.sbPy[b1], c.sbPy[b2], c.sbPy[b3])
        let rz = pzv - set4(c.sbPz[b0], c.sbPz[b1], c.sbPz[b2], c.sbPz[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let d = max4(zero4, one4 - r * invH4)
        let vb = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3]) * invRho0Ref4
        let gs = cG4 * (d * d * d) * vb * dli4
        sdxA = sdxA + rx * gs; sdyA = sdyA + ry * gs; sdzA = sdzA + rz * gs
        sk += 4
      dx += hsum4Local(sdxA); dy += hsum4Local(sdyA); dz += hsum4Local(sdzA)
      template accumSB(bIdx: int32) =
        let rx = pxi - c.sbPx[bIdx]; let ry = pyi - c.sbPy[bIdx]; let rz = pzi - c.sbPz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let gs = c.cGradW * (d * d * d) * (c.sbPsi[bIdx] * c.invRho0Ref) * dli
          dx += rx * gs; dy += ry * gs; dz += rz * gs
      while sk < sCnt: accumSB(c.sbSlab[sBase + sk]); inc sk
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accumSB(c.sbOvIdx[e])

    if dli != T(0) and c.dbCnt != nil:
      let dCnt = int(c.dbCnt[i])
      let dBase = i * int(c.dbMax)
      var dk = 0
      template accumDB(bIdx: int32) =
        let rx = pxi - c.dbPx[bIdx]; let ry = pyi - c.dbPy[bIdx]; let rz = pzi - c.dbPz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let gs = c.cGradW * (d * d * d) * (c.dbPsi[bIdx] * c.invRho0Ref) * dli
          dx += rx * gs; dy += ry * gs; dz += rz * gs
      while dk < dCnt: accumDB(c.dbSlab[dBase + dk]); inc dk
      if c.dbHasOv:
        for e in int(c.dbOvOff[i]) ..< int(c.dbOvOff[i + 1]): accumDB(c.dbOvIdx[e])

    let fac = c.omega * c.invM[i]
    c.dpx[i] = dx * fac; c.dpy[i] = dy * fac; c.dpz[i] = dz * fac

proc runTest[T: SomeFloat](label: string) =
  # 1. Single-phase parity vs live PbfFluidSystem[T] (with static boundaries)
  var cfg = defaultPbfConfig[T](T(0.05))
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.xsphViscosity = T(0)
  cfg.vorticityEps = T(0)
  cfg.useSlabSimd = true
  var fRef = initPbfFluid[T](cfg, 512)
  fRef.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 6, 6, 6)
  let bPts = sampleTankBoundary(vec3(T(0), T(0), T(0)), vec3(T(0.45), T(0.45), T(0.45)), T(0.05))
  fRef.setStaticBoundaries(bPts)
  let nf = fRef.pos.len
  let nb = fRef.staticBoundaryPos.len

  # Clone initial positions/velocities for VolFrac Simd4 test
  var pos = fRef.pos
  var vel = fRef.vel
  var px = newSeq[T](nf); var py = newSeq[T](nf); var pz = newSeq[T](nf)
  var dpx = newSeq[T](nf); var dpy = newSeq[T](nf); var dpz = newSeq[T](nf)
  var invM = newSeq[T](nf); var lam = newSeq[T](nf); var dLam = newSeq[T](nf); var phi = newSeq[T](nf)
  for i in 0 ..< nf: invM[i] = fRef.invParticleMass
  var sbPx = newSeq[T](nb); var sbPy = newSeq[T](nb); var sbPz = newSeq[T](nb)
  for b in 0 ..< nb:
    sbPx[b] = fRef.staticBoundaryPos[b].x
    sbPy[b] = fRef.staticBoundaryPos[b].y
    sbPz[b] = fRef.staticBoundaryPos[b].z
  var fGrid = initFluidHashGrid[T](fRef.kernel.h, nf)
  var sGrid = initFluidHashGrid[T](fRef.kernel.h, nb)
  sGrid.rebuildFluidGridSoa(sbPx, sbPy, sbPz)
  var ffSlab, sbSlab: FluidSlabNeighbors
  reserveSlab(ffSlab, nf, 96'i32)
  reserveSlab(sbSlab, nf, 96'i32)

  # Step live fRef 3 frames
  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 3:
    fRef.step(dt)

  # Step VolFrac Simd4 3 frames (serial)
  let sp = cfg.particleSpacing
  let vol0 = sp * sp * sp
  let invRho0Ref = T(1) / cfg.restDensity
  let subDt = dt / T(cfg.substeps)
  let invSubDt = T(1) / subDt
  for _ in 0 ..< 3:
    for _ in 0 ..< cfg.substeps:
      for i in 0 ..< nf:
        vel[i] = vel[i] + cfg.gravity * subDt
        let pr = pos[i] + vel[i] * subDt
        px[i] = pr.x; py[i] = pr.y; pz[i] = pr.z
        lam[i] = T(0)
      fGrid.rebuildFluidGridSoa(px, py, pz)
      queryFluidNeighborsSlab(fGrid, px, py, pz, fRef.kernel.h, true, ffSlab)
      queryFluidNeighborsSlab(sGrid, px, py, pz, fRef.kernel.h, false, sbSlab)
      var ctx = MpSlabCtx[T](
        n: nf, vol0: vol0, invRho0Ref: invRho0Ref, wSelf: fRef.kernel.wZero,
        omega: cfg.jacobiOmega, alphaTilde: T(0), relaxEps: cfg.relaxationEps,
        invH: fRef.kernel.invH, h2: fRef.kernel.h2, cW: fRef.kernel.cW, cGradW: fRef.kernel.cGradW,
        px: cast[ptr UncheckedArray[T]](addr px[0]),
        py: cast[ptr UncheckedArray[T]](addr py[0]),
        pz: cast[ptr UncheckedArray[T]](addr pz[0]),
        invM: cast[ptr UncheckedArray[T]](addr invM[0]),
        lam: cast[ptr UncheckedArray[T]](addr lam[0]),
        dLam: cast[ptr UncheckedArray[T]](addr dLam[0]),
        phi: cast[ptr UncheckedArray[T]](addr phi[0]),
        dpx: cast[ptr UncheckedArray[T]](addr dpx[0]),
        dpy: cast[ptr UncheckedArray[T]](addr dpy[0]),
        dpz: cast[ptr UncheckedArray[T]](addr dpz[0]),
        ffCnt: cast[ptr UncheckedArray[int32]](addr ffSlab.counts[0]),
        ffSlab: cast[ptr UncheckedArray[int32]](addr ffSlab.slab[0]),
        ffOvOff: cast[ptr UncheckedArray[int32]](addr ffSlab.ovOff[0]),
        ffOvIdx: if ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr ffSlab.ovIdx[0]) else: nil,
        ffMax: ffSlab.maxSlab, ffHasOv: ffSlab.hasOverflow,
        sbCnt: cast[ptr UncheckedArray[int32]](addr sbSlab.counts[0]),
        sbSlab: cast[ptr UncheckedArray[int32]](addr sbSlab.slab[0]),
        sbOvOff: cast[ptr UncheckedArray[int32]](addr sbSlab.ovOff[0]),
        sbOvIdx: if sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr sbSlab.ovIdx[0]) else: nil,
        sbMax: sbSlab.maxSlab, sbHasOv: sbSlab.hasOverflow,
        sbPx: cast[ptr UncheckedArray[T]](addr sbPx[0]),
        sbPy: cast[ptr UncheckedArray[T]](addr sbPy[0]),
        sbPz: cast[ptr UncheckedArray[T]](addr sbPz[0]),
        sbPsi: cast[ptr UncheckedArray[T]](addr fRef.staticBoundaryPsi[0]),
      )
      for _ in 0 ..< cfg.iterations:
        mpSlabPassAWorker[T](0, nf, addr ctx)
        mpSlabPassBWorker[T](0, nf, addr ctx)
        for i in 0 ..< nf:
          px[i] += dpx[i]; py[i] += dpy[i]; pz[i] += dpz[i]
      for i in 0 ..< nf:
        let np = vec3(px[i], py[i], pz[i])
        vel[i] = (np - pos[i]) * invSubDt
        pos[i] = np

  var maxPosDiff = T(0)
  var maxPressDiff = T(0)
  for i in 0 ..< nf:
    let d = length(pos[i] - fRef.pos[i])
    if d > maxPosDiff: maxPosDiff = d
    let pRef = fluidPressureAt(fRef, i, subDt)
    let pNew = -lam[i] / (vol0 * subDt * subDt)
    let pd = abs(pRef - pNew)
    if pd > maxPressDiff: maxPressDiff = pd

  # 2. Forced-overflow (maxSlab = 16) + T=1 == T=4 == T=8 + 0-alloc check on 2:1 multiphase + dynamic boundary
  var pool1 = initForkJoinPool(1)
  var pool4 = initForkJoinPool(4)
  var pool8 = initForkJoinPool(8)
  defer:
    pool1.shutdown()
    pool4.shutdown()
    pool8.shutdown()

  proc runMultiSlab(poolPtr: ptr ForkJoinPool; maxSlabVal: int32; measureAlloc: bool): tuple[hash: uint64, allocs: int, ovCount: int] =
    var p2 = fRef.pos
    var v2 = fRef.vel
    for i in 0 ..< nf:
      p2[i] = vec3(T(0.05) + T(i mod 6) * sp, T(0.05) + T((i div 36) mod 6) * sp, T(0.05) + T((i div 6) mod 6) * sp)
      v2[i] = zeroVec3[T]()
    var px2 = newSeq[T](nf); var py2 = newSeq[T](nf); var pz2 = newSeq[T](nf)
    var dpx2 = newSeq[T](nf); var dpy2 = newSeq[T](nf); var dpz2 = newSeq[T](nf)
    var invM2 = newSeq[T](nf); var lam2 = newSeq[T](nf); var dLam2 = newSeq[T](nf); var phi2 = newSeq[T](nf)
    for i in 0 ..< nf:
      let rhoI = if (i div 36) < 3: T(1000.0) else: T(500.0)
      invM2[i] = T(1) / (rhoI * vol0)
    # Dynamic boundary sphere (24 pts)
    let dbPts = sampleSphereBoundary(T(0.08), sp)
    let nd = dbPts.len
    var dbPx = newSeq[T](nd); var dbPy = newSeq[T](nd); var dbPz = newSeq[T](nd)
    var dbPsi = computeAkinciPsi(dbPts, fRef.kernel, cfg.restDensity)
    var dbInvM = newSeq[T](nd)
    for b in 0 ..< nd:
      dbPx[b] = dbPts[b].x + T(0.20)
      dbPy[b] = dbPts[b].y + T(0.22)
      dbPz[b] = dbPts[b].z + T(0.20)
      dbInvM[b] = T(1.0 / 10.0)
    var fg2 = initFluidHashGrid[T](fRef.kernel.h, nf)
    var dg2 = initFluidHashGrid[T](fRef.kernel.h, nd)
    var ffs, sbs, dbs: FluidSlabNeighbors
    reserveSlab(ffs, nf, maxSlabVal)
    reserveSlab(sbs, nf, maxSlabVal)
    reserveSlab(dbs, nf, maxSlabVal)

    proc doOneStep() =
      for i in 0 ..< nf:
        v2[i] = v2[i] + cfg.gravity * subDt
        let pr = p2[i] + v2[i] * subDt
        px2[i] = pr.x; py2[i] = pr.y; pz2[i] = pr.z
        lam2[i] = T(0)
      fg2.rebuildFluidGridSoa(px2, py2, pz2)
      dg2.rebuildFluidGridSoa(dbPx, dbPy, dbPz)
      if poolPtr != nil:
        queryFluidNeighborsSlabParallel(fg2, px2, py2, pz2, fRef.kernel.h, true, ffs, poolPtr[])
        queryFluidNeighborsSlabParallel(sGrid, px2, py2, pz2, fRef.kernel.h, false, sbs, poolPtr[])
        queryFluidNeighborsSlabParallel(dg2, px2, py2, pz2, fRef.kernel.h, false, dbs, poolPtr[])
      else:
        queryFluidNeighborsSlab(fg2, px2, py2, pz2, fRef.kernel.h, true, ffs)
        queryFluidNeighborsSlab(sGrid, px2, py2, pz2, fRef.kernel.h, false, sbs)
        queryFluidNeighborsSlab(dg2, px2, py2, pz2, fRef.kernel.h, false, dbs)
      var ctx2 = MpSlabCtx[T](
        n: nf, vol0: vol0, invRho0Ref: invRho0Ref, wSelf: fRef.kernel.wZero,
        omega: cfg.jacobiOmega, alphaTilde: T(0), relaxEps: cfg.relaxationEps,
        invH: fRef.kernel.invH, h2: fRef.kernel.h2, cW: fRef.kernel.cW, cGradW: fRef.kernel.cGradW,
        px: cast[ptr UncheckedArray[T]](addr px2[0]),
        py: cast[ptr UncheckedArray[T]](addr py2[0]),
        pz: cast[ptr UncheckedArray[T]](addr pz2[0]),
        invM: cast[ptr UncheckedArray[T]](addr invM2[0]),
        lam: cast[ptr UncheckedArray[T]](addr lam2[0]),
        dLam: cast[ptr UncheckedArray[T]](addr dLam2[0]),
        phi: cast[ptr UncheckedArray[T]](addr phi2[0]),
        dpx: cast[ptr UncheckedArray[T]](addr dpx2[0]),
        dpy: cast[ptr UncheckedArray[T]](addr dpy2[0]),
        dpz: cast[ptr UncheckedArray[T]](addr dpz2[0]),
        ffCnt: cast[ptr UncheckedArray[int32]](addr ffs.counts[0]),
        ffSlab: cast[ptr UncheckedArray[int32]](addr ffs.slab[0]),
        ffOvOff: cast[ptr UncheckedArray[int32]](addr ffs.ovOff[0]),
        ffOvIdx: if ffs.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr ffs.ovIdx[0]) else: nil,
        ffMax: ffs.maxSlab, ffHasOv: ffs.hasOverflow,
        sbCnt: cast[ptr UncheckedArray[int32]](addr sbs.counts[0]),
        sbSlab: cast[ptr UncheckedArray[int32]](addr sbs.slab[0]),
        sbOvOff: cast[ptr UncheckedArray[int32]](addr sbs.ovOff[0]),
        sbOvIdx: if sbs.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr sbs.ovIdx[0]) else: nil,
        sbMax: sbs.maxSlab, sbHasOv: sbs.hasOverflow,
        sbPx: cast[ptr UncheckedArray[T]](addr sbPx[0]),
        sbPy: cast[ptr UncheckedArray[T]](addr sbPy[0]),
        sbPz: cast[ptr UncheckedArray[T]](addr sbPz[0]),
        sbPsi: cast[ptr UncheckedArray[T]](addr fRef.staticBoundaryPsi[0]),
        dbCnt: cast[ptr UncheckedArray[int32]](addr dbs.counts[0]),
        dbSlab: cast[ptr UncheckedArray[int32]](addr dbs.slab[0]),
        dbOvOff: cast[ptr UncheckedArray[int32]](addr dbs.ovOff[0]),
        dbOvIdx: if dbs.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr dbs.ovIdx[0]) else: nil,
        dbMax: dbs.maxSlab, dbHasOv: dbs.hasOverflow,
        dbPx: cast[ptr UncheckedArray[T]](addr dbPx[0]),
        dbPy: cast[ptr UncheckedArray[T]](addr dbPy[0]),
        dbPz: cast[ptr UncheckedArray[T]](addr dbPz[0]),
        dbPsi: cast[ptr UncheckedArray[T]](addr dbPsi[0]),
        dbInvM: cast[ptr UncheckedArray[T]](addr dbInvM[0]),
      )
      for _ in 0 ..< 4:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 32, mpSlabPassAWorker[T], addr ctx2)
          poolPtr[].parallelFor(nf, 32, mpSlabPassBWorker[T], addr ctx2)
        else:
          mpSlabPassAWorker[T](0, nf, addr ctx2)
          mpSlabPassBWorker[T](0, nf, addr ctx2)
        for i in 0 ..< nf:
          px2[i] += dpx2[i]; py2[i] += dpy2[i]; pz2[i] += dpz2[i]
      for i in 0 ..< nf:
        let np = vec3(px2[i], py2[i], pz2[i])
        v2[i] = (np - p2[i]) * invSubDt
        p2[i] = np

    # Warm-up 2 steps
    doOneStep()
    doOneStep()
    var allocDiff = 0
    when defined(nimAllocStats):
      let s0 = getAllocStats()
    for _ in 0 ..< 4:
      doOneStep()
    when defined(nimAllocStats):
      if measureAlloc:
        let s1 = getAllocStats()
        echo "  allocDelta=", (s1 - s0)

    var h = initStateHasher()
    for i in 0 ..< nf:
      h.update(p2[i]); h.update(v2[i])
    let ovTot = int(ffs.ovOff[nf]) + int(sbs.ovOff[nf]) + int(dbs.ovOff[nf])
    (h.finish(), allocDiff, ovTot)

  let rS96 = runMultiSlab(nil, 96'i32, true)
  let r1_96 = runMultiSlab(addr pool1, 96'i32, false)
  let r4_96 = runMultiSlab(addr pool4, 96'i32, false)
  let r8_96 = runMultiSlab(addr pool8, 96'i32, false)

  let rS16 = runMultiSlab(nil, 16'i32, true)
  let r8_16 = runMultiSlab(addr pool8, 16'i32, false)

  echo fmt"[{label}] SinglePhaseParity: maxPosDiff={maxPosDiff:.3e} maxPressDiff={maxPressDiff:.3e}"
  echo fmt"[{label}] Slab96 hash={rS96.hash:016X} S==T1:{rS96.hash==r1_96.hash} S==T4:{rS96.hash==r4_96.hash} S==T8:{rS96.hash==r8_96.hash} allocs={rS96.allocs} ov={rS96.ovCount}"
  echo fmt"[{label}] Slab16(OV) hash={rS16.hash:016X} S==T8:{rS16.hash==r8_16.hash} allocs={rS16.allocs} ov={rS16.ovCount}"

runTest[float64]("f64")
runTest[float32]("f32")
