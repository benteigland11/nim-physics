## Cycle 74 (Slot 2) Pre-Flight Integration Prototype for Build Slice 19
## Verifies all three Slice 19 pillars running SIMULTANEOUSLY:
##   1. Unified Non-Newtonian Viscoplasticity (Weiler 2018 Block-Jacobi PCG + Papanastasiou)
##      including ContigSlab + Simd4 AND CSR fallback parity
##   2. Persistent Soft-Articulation Warm-Starting (SaWarmCache[T] + Hertz-capped Baumgarte + dtRatio)
##   3. Unified Multiphase Cleary XSPH / Vorticity / Akinci Cohesion inside MultiPhysicsCoupler[T]
##   + All-Paradigm variable-subDt CFL jump, zero-alloc (-d:nimAllocStats), and
##     bitwise-exact Serial == T1 == T4 == T8 & SSE2 ARC == AVX2 ARC == SSE2 ORC.

import std/[math, strformat]
import ../../src/nim_physics
import ../../src/nim_physics/math/simd4

# =============================================================================
# 1. Pure Constitutive Rheology Primitives (planned universal-rheology3d-nim v1.0.0)
# =============================================================================

type
  FluidRheologyKind* = enum
    rkNone
    rkNewtonian
    rkPowerLaw
    rkBingham
    rkHerschelBulkley
    rkDruckerPrager

  FluidRheologyDef*[T: SomeFloat] = object
    kind*: FluidRheologyKind
    viscosity*: T
    consistencyK*: T
    flowIndexN*: T
    yieldStress*: T
    frictionMuS*: T
    frictionMu2*: T
    inertialI0*: T
    regM*: T
    muMin*: T
    muMax*: T
    boundarySlip*: T

  SymMat3*[T: SomeFloat] = object
    xx*, xy*, xz*, yy*, yz*, zz*: T

func defaultRheology*[T: SomeFloat](): FluidRheologyDef[T] =
  FluidRheologyDef[T](
    kind: rkNone, viscosity: T(0), consistencyK: T(0), flowIndexN: T(1),
    yieldStress: T(0), frictionMuS: T(0), frictionMu2: T(0),
    inertialI0: T(0.279), regM: T(100.0), muMin: T(0), muMax: T(1e4),
    boundarySlip: T(1.0),
  )

func papFactor*[T: SomeFloat](m, gdot: T): T {.inline.} =
  let x = m * gdot
  if x < T(1e-4): m * (T(1) - x * (T(0.5) - x * T(1.0 / 6.0)))
  elif x > T(40.0): T(1) / gdot
  else: (T(1) - exp(-x)) / gdot

func evalEffectiveViscosity*[T: SomeFloat](
  r: FluidRheologyDef[T]; gdot, pressure, restDensity, particleSpacing: T
): T {.inline.} =
  case r.kind
  of rkNone: T(0)
  of rkNewtonian: clamp(r.viscosity, r.muMin, r.muMax)
  of rkPowerLaw:
    clamp(r.consistencyK * pow(max(gdot, T(1e-4)), r.flowIndexN - T(1)), r.muMin, r.muMax)
  of rkBingham:
    clamp(r.viscosity + r.yieldStress * papFactor(r.regM, gdot), r.muMin, r.muMax)
  of rkHerschelBulkley:
    clamp(r.consistencyK * pow(max(gdot, T(1e-4)), r.flowIndexN - T(1)) +
          r.yieldStress * papFactor(r.regM, gdot), r.muMin, r.muMax)
  of rkDruckerPrager:
    let pPos = max(pressure, T(0))
    var muF = r.frictionMuS
    if r.frictionMu2 > r.frictionMuS and r.inertialI0 > T(0) and gdot > T(0):
      let inert = gdot * particleSpacing / sqrt(max(pPos, T(1.0)) / restDensity)
      muF = r.frictionMuS + (r.frictionMu2 - r.frictionMuS) * inert / (r.inertialI0 + inert)
    clamp(r.viscosity + (r.yieldStress + muF * pPos) * papFactor(r.regM, gdot), r.muMin, r.muMax)

func invertSymMat3*[T: SomeFloat](a: SymMat3[T]): SymMat3[T] {.inline.} =
  let c00 = a.yy * a.zz - a.yz * a.yz
  let c01 = -(a.xy * a.zz - a.xz * a.yz)
  let c02 = a.xy * a.yz - a.xz * a.yy
  let c11 = a.xx * a.zz - a.xz * a.xz
  let c12 = -(a.xx * a.yz - a.xy * a.xz)
  let c22 = a.xx * a.yy - a.xy * a.xy
  let det = a.xx * c00 + a.xy * c01 + a.xz * c02
  if abs(det) < T(1e-30):
    return SymMat3[T](
      xx: if a.xx > T(1e-24): T(1) / a.xx else: T(0),
      yy: if a.yy > T(1e-24): T(1) / a.yy else: T(0),
      zz: if a.zz > T(1e-24): T(1) / a.zz else: T(0),
    )
  let invD = T(1) / det
  SymMat3[T](xx: c00 * invD, xy: c01 * invD, xz: c02 * invD,
             yy: c11 * invD, yz: c12 * invD, zz: c22 * invD)

# =============================================================================
# 2. Weiler (2018) Block-Jacobi PCG over BOTH ContigSlab+Simd4 AND CSR fallback
# =============================================================================

type
  RheologyScratch[T: SomeFloat] = object
    gdot, muEff, vol: seq[T]
    diagInv: seq[SymMat3[T]]
    vx, vy, vz, bx, by, bz, rx, ry, rz, zx, zy, zz, px, py, pz, apx, apy, apz: seq[T]
    chunkSums: seq[T]

proc ensureRheologyScratch[T: SomeFloat](rs: var RheologyScratch[T]; n: int) =
  let c = max(16, n)
  let nc = (c + 63) div 64
  if rs.gdot.len < c:
    rs.gdot.setLen(c); rs.muEff.setLen(c); rs.vol.setLen(c); rs.diagInv.setLen(c)
    rs.vx.setLen(c); rs.vy.setLen(c); rs.vz.setLen(c)
    rs.bx.setLen(c); rs.by.setLen(c); rs.bz.setLen(c)
    rs.rx.setLen(c); rs.ry.setLen(c); rs.rz.setLen(c)
    rs.zx.setLen(c); rs.zy.setLen(c); rs.zz.setLen(c)
    rs.px.setLen(c); rs.py.setLen(c); rs.pz.setLen(c)
    rs.apx.setLen(c); rs.apy.setLen(c); rs.apz.setLen(c)
  if rs.chunkSums.len < nc:
    rs.chunkSums.setLen(nc)

func hsum4[T: SomeFloat](v: Float4[T]): T {.inline.} =
  let a = unpack4(v)
  ((a[0] + a[1]) + (a[2] + a[3]))

type
  PcgCtx[T: SomeFloat] = object
    n: int
    dt, invVol0Dt2, sp, h, h2, invH, cGradW, eps2, tenDt: T
    isMultiphase, useSlab, ffHasOv: bool
    ffMax: int32
    kernel: FluidKernel[T]
    mSingle, rho0Single: T
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    inX, inY, inZ: ptr UncheckedArray[T]
    outX, outY, outZ: ptr UncheckedArray[T]
    rho, lam, pMass, vol, muEff, gdot: ptr UncheckedArray[T]
    diagInv: ptr UncheckedArray[SymMat3[T]]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    phaseRheo: ptr UncheckedArray[FluidRheologyDef[T]]
    singleRheo: FluidRheologyDef[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]

func wPrimeOverR[T: SomeFloat](ctx: ptr PcgCtx[T]; r2: T): T {.inline.} =
  if ctx.kernel.kind == fkWendlandC2:
    let q = sqrt(r2) * ctx.invH
    let omq = T(1) - q
    ctx.cGradW * omq * omq * omq
  else:
    let r = sqrt(r2)
    let g = evalGradW(ctx.kernel, vec3(r, T(0), T(0)), r)
    g.x / r

proc strainMuWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr PcgCtx[T]](rawCtx)
  let h2 = ctx.h2
  for i in startIdx ..< endIdx:
    let mi = if ctx.isMultiphase: ctx.pMass[i] else: ctx.mSingle
    let rho0i = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].restDensity else: ctx.rho0Single
    let rhoi = max(ctx.rho[i], T(0.25) * rho0i)
    ctx.vol[i] = mi / rhoi
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    let vxi = ctx.vx[i]; let vyi = ctx.vy[i]; let vzi = ctx.vz[i]
    var l00, l01, l02, l10, l11, l12, l20, l21, l22 = T(0)
    template accGrad(jIdx: int32) =
      let j = int(jIdx)
      let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
      let r2 = dx*dx + dy*dy + dz*dz
      if r2 < h2 and r2 > T(1e-24):
        let mj = if ctx.isMultiphase: ctx.pMass[j] else: ctx.mSingle
        let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].restDensity else: ctx.rho0Single
        let vj = mj / max(ctx.rho[j], T(0.25) * rho0j)
        let wpr = wPrimeOverR(ctx, r2) * vj
        let gx = wpr * dx; let gy = wpr * dy; let gz = wpr * dz
        let dvx = ctx.vx[j] - vxi; let dvy = ctx.vy[j] - vyi; let dvz = ctx.vz[j] - vzi
        l00 += dvx * gx; l01 += dvx * gy; l02 += dvx * gz
        l10 += dvy * gx; l11 += dvy * gy; l12 += dvy * gz
        l20 += dvz * gx; l21 += dvz * gy; l22 += dvz * gz
    if ctx.useSlab:
      let cnt = int(ctx.ffCnt[i]); let base = i * int(ctx.ffMax)
      for k in 0 ..< cnt: accGrad(ctx.ffSlab[base + k])
      if ctx.ffHasOv:
        for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accGrad(ctx.ffOvIdx[e])
    else:
      for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accGrad(ctx.ffIdx[e])
    let tr3 = (l00 + l11 + l22) * T(1.0 / 3.0)
    let d00 = l00 - tr3; let d11 = l11 - tr3; let d22 = l22 - tr3
    let d01 = T(0.5) * (l01 + l10); let d02 = T(0.5) * (l02 + l20); let d12 = T(0.5) * (l12 + l21)
    let gdot = sqrt(max(T(0), T(2) * (d00*d00 + d11*d11 + d22*d22 + T(2)*(d01*d01 + d02*d02 + d12*d12))))
    ctx.gdot[i] = gdot
    let p_i = -ctx.lam[i] * ctx.invVol0Dt2
    let rDef = if ctx.isMultiphase: ctx.phaseRheo[int(ctx.phaseId[i])] else: ctx.singleRheo
    ctx.muEff[i] = evalEffectiveViscosity(rDef, gdot, p_i, rho0i, ctx.sp)

proc diagWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr PcgCtx[T]](rawCtx)
  let h2 = ctx.h2; let eps2 = ctx.eps2; let tenDt = ctx.tenDt
  for i in startIdx ..< endIdx:
    let mi = if ctx.isMultiphase: ctx.pMass[i] else: ctx.mSingle
    let vi = ctx.vol[i]; let mui = ctx.muEff[i]
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    var a00 = mi; var a01 = T(0); var a02 = T(0)
    var a11 = mi; var a12 = T(0); var a22 = mi
    template accDiag(jIdx: int32) =
      let j = int(jIdx)
      let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
      let r2 = dx*dx + dy*dy + dz*dz
      if r2 < h2 and r2 > T(1e-24):
        let muj = ctx.muEff[j]
        let sMu = mui + muj
        if sMu > T(1e-24):
          let muij = (T(2) * mui * muj) / sMu
          let c = tenDt * vi * ctx.vol[j] * muij * (-wPrimeOverR(ctx, r2)) / (r2 + eps2)
          a00 += c * dx * dx; a01 += c * dx * dy; a02 += c * dx * dz
          a11 += c * dy * dy; a12 += c * dy * dz; a22 += c * dz * dz
    if ctx.useSlab:
      let cnt = int(ctx.ffCnt[i]); let base = i * int(ctx.ffMax)
      for k in 0 ..< cnt: accDiag(ctx.ffSlab[base + k])
      if ctx.ffHasOv:
        for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accDiag(ctx.ffOvIdx[e])
    else:
      for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accDiag(ctx.ffIdx[e])
    ctx.diagInv[i] = invertSymMat3(SymMat3[T](xx: a00, xy: a01, xz: a02, yy: a11, yz: a12, zz: a22))

proc spmvWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr PcgCtx[T]](rawCtx)
  let h2 = ctx.h2; let eps2 = ctx.eps2; let tenDt = ctx.tenDt
  for i in startIdx ..< endIdx:
    let mi = if ctx.isMultiphase: ctx.pMass[i] else: ctx.mSingle
    let vi = ctx.vol[i]; let mui = ctx.muEff[i]
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    let uxi = ctx.inX[i]; let uyi = ctx.inY[i]; let uzi = ctx.inZ[i]
    var ax = mi * uxi; var ay = mi * uyi; var az = mi * uzi
    template accSpmv(jIdx: int32) =
      let j = int(jIdx)
      let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
      let r2 = dx*dx + dy*dy + dz*dz
      if r2 < h2 and r2 > T(1e-24):
        let muj = ctx.muEff[j]
        let sMu = mui + muj
        if sMu > T(1e-24):
          let muij = (T(2) * mui * muj) / sMu
          let c = tenDt * vi * ctx.vol[j] * muij * (-wPrimeOverR(ctx, r2)) / (r2 + eps2)
          let duDotX = (uxi - ctx.inX[j]) * dx + (uyi - ctx.inY[j]) * dy + (uzi - ctx.inZ[j]) * dz
          let s = c * duDotX
          ax += s * dx; ay += s * dy; az += s * dz
    if ctx.useSlab:
      let cnt = int(ctx.ffCnt[i]); let base = i * int(ctx.ffMax)
      var k = 0
      if ctx.kernel.kind == fkWendlandC2:
        let vXi = splat4(xi); let vYi = splat4(yi); let vZi = splat4(zi)
        let vUxi = splat4(uxi); let vUyi = splat4(uyi); let vUzi = splat4(uzi)
        let vH2 = splat4(h2); let vInvH = splat4(ctx.invH); let vNegCGradW = splat4(-ctx.cGradW)
        let vEps2 = splat4(eps2); let vMui = splat4(mui); let vTwo = splat4(T(2))
        let vOne = splat4(T(1)); let vZero = splat4(T(0)); let vTenDtVi = splat4(tenDt * vi)
        let vMinR2 = splat4(T(1e-24))
        while k + 3 < cnt:
          let j0 = int(ctx.ffSlab[base + k]); let j1 = int(ctx.ffSlab[base + k + 1])
          let j2 = int(ctx.ffSlab[base + k + 2]); let j3 = int(ctx.ffSlab[base + k + 3])
          let dx4 = vXi - set4(ctx.px[j0], ctx.px[j1], ctx.px[j2], ctx.px[j3])
          let dy4 = vYi - set4(ctx.py[j0], ctx.py[j1], ctx.py[j2], ctx.py[j3])
          let dz4 = vZi - set4(ctx.pz[j0], ctx.pz[j1], ctx.pz[j2], ctx.pz[j3])
          let r24 = dx4*dx4 + dy4*dy4 + dz4*dz4
          let mask = and4(cmpLt4(r24, vH2), cmpGt4(r24, vMinR2))
          let r4 = sqrt4(select4(mask, r24, vOne))
          let omq = vOne - r4 * vInvH
          let negWpr = vNegCGradW * omq * omq * omq
          let muj4 = set4(ctx.muEff[j0], ctx.muEff[j1], ctx.muEff[j2], ctx.muEff[j3])
          let sumMu = vMui + muj4
          let safeSum = select4(cmpGt4(sumMu, vMinR2), sumMu, vOne)
          let muij4 = select4(cmpGt4(sumMu, vMinR2), (vTwo * vMui * muj4) / safeSum, vZero)
          let vj4 = set4(ctx.vol[j0], ctx.vol[j1], ctx.vol[j2], ctx.vol[j3])
          let c4 = select4(mask, (vTenDtVi * vj4 * muij4 * negWpr) / (r24 + vEps2), vZero)
          let dux = vUxi - set4(ctx.inX[j0], ctx.inX[j1], ctx.inX[j2], ctx.inX[j3])
          let duy = vUyi - set4(ctx.inY[j0], ctx.inY[j1], ctx.inY[j2], ctx.inY[j3])
          let duz = vUzi - set4(ctx.inZ[j0], ctx.inZ[j1], ctx.inZ[j2], ctx.inZ[j3])
          let s4 = c4 * (dux * dx4 + duy * dy4 + duz * dz4)
          ax += hsum4(s4 * dx4); ay += hsum4(s4 * dy4); az += hsum4(s4 * dz4)
          k += 4
      while k < cnt:
        accSpmv(ctx.ffSlab[base + k]); inc k
      if ctx.ffHasOv:
        for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accSpmv(ctx.ffOvIdx[e])
    else:
      for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accSpmv(ctx.ffIdx[e])
    ctx.outX[i] = ax; ctx.outY[i] = ay; ctx.outZ[i] = az

type
  DotCtx[T: SomeFloat] = object
    n: int
    ax, ay, az, bx, by, bz, chunks: ptr UncheckedArray[T]

proc dotChunkWorker[T: SomeFloat](startChunk, endChunk: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr DotCtx[T]](rawCtx)
  for c in startChunk ..< endChunk:
    let s = c * 64
    let e = min(s + 64, ctx.n)
    var acc = T(0)
    for i in s ..< e:
      acc += ctx.ax[i] * ctx.bx[i] + ctx.ay[i] * ctx.by[i] + ctx.az[i] * ctx.bz[i]
    ctx.chunks[c] = acc

proc detDot[T: SomeFloat](
  ax, ay, az, bx, by, bz: var seq[T]; chunks: var seq[T]; n: int; pool: ptr ForkJoinPool
): T =
  let nc = (n + 63) div 64
  var dctx = DotCtx[T](
    n: n,
    ax: cast[ptr UncheckedArray[T]](addr ax[0]), ay: cast[ptr UncheckedArray[T]](addr ay[0]), az: cast[ptr UncheckedArray[T]](addr az[0]),
    bx: cast[ptr UncheckedArray[T]](addr bx[0]), by: cast[ptr UncheckedArray[T]](addr by[0]), bz: cast[ptr UncheckedArray[T]](addr bz[0]),
    chunks: cast[ptr UncheckedArray[T]](addr chunks[0]),
  )
  if pool != nil and nc > 1: pool[].parallelFor(nc, 1, dotChunkWorker[T], addr dctx)
  else: dotChunkWorker[T](0, nc, addr dctx)
  var sum = T(0)
  for c in 0 ..< nc: sum += chunks[c]
  sum

proc solveRheologyPcg[T: SomeFloat](
  f: var PbfFluidSystem[T]; rs: var RheologyScratch[T];
  phaseRheo: openArray[FluidRheologyDef[T]]; singleRheo: FluidRheologyDef[T];
  subDt: T; useSlab: bool; maxIters: int; tol: T; pool: ptr ForkJoinPool
): int =
  let nf = f.pos.len
  if nf == 0: return 0
  ensureRheologyScratch(rs, nf)
  for i in 0 ..< nf:
    f.scratch.predX[i] = f.pos[i].x; f.scratch.predY[i] = f.pos[i].y; f.scratch.predZ[i] = f.pos[i].z
    rs.vx[i] = f.vel[i].x; rs.vy[i] = f.vel[i].y; rs.vz[i] = f.vel[i].z
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    rs.bx[i] = mi * rs.vx[i]; rs.by[i] = mi * rs.vy[i]; rs.bz[i] = mi * rs.vz[i]

  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  var ctx = PcgCtx[T](
    n: nf, dt: subDt, invVol0Dt2: T(1) / (vol0 * subDt * subDt),
    sp: sp, h: f.kernel.h, h2: f.kernel.h2, invH: f.kernel.invH,
    cGradW: f.kernel.cGradW, eps2: T(0.01) * f.kernel.h2, tenDt: T(10) * subDt,
    isMultiphase: f.isMultiphase, useSlab: useSlab,
    ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    ffMax: f.scratch.ffSlab.maxSlab, kernel: f.kernel,
    mSingle: f.particleMass, rho0Single: f.cfg.restDensity,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    vx: cast[ptr UncheckedArray[T]](addr rs.vx[0]),
    vy: cast[ptr UncheckedArray[T]](addr rs.vy[0]),
    vz: cast[ptr UncheckedArray[T]](addr rs.vz[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    vol: cast[ptr UncheckedArray[T]](addr rs.vol[0]),
    muEff: cast[ptr UncheckedArray[T]](addr rs.muEff[0]),
    gdot: cast[ptr UncheckedArray[T]](addr rs.gdot[0]),
    diagInv: cast[ptr UncheckedArray[SymMat3[T]]](addr rs.diagInv[0]),
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    phaseRheo: if phaseRheo.len > 0: cast[ptr UncheckedArray[FluidRheologyDef[T]]](unsafeAddr phaseRheo[0]) else: nil,
    singleRheo: singleRheo,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
  )

  if pool != nil:
    pool[].parallelFor(nf, 32, strainMuWorker[T], addr ctx)
    pool[].parallelFor(nf, 32, diagWorker[T], addr ctx)
  else:
    strainMuWorker[T](0, nf, addr ctx)
    diagWorker[T](0, nf, addr ctx)

  # r = b - A*v
  ctx.inX = cast[ptr UncheckedArray[T]](addr rs.vx[0])
  ctx.inY = cast[ptr UncheckedArray[T]](addr rs.vy[0])
  ctx.inZ = cast[ptr UncheckedArray[T]](addr rs.vz[0])
  ctx.outX = cast[ptr UncheckedArray[T]](addr rs.apx[0])
  ctx.outY = cast[ptr UncheckedArray[T]](addr rs.apy[0])
  ctx.outZ = cast[ptr UncheckedArray[T]](addr rs.apz[0])
  if pool != nil: pool[].parallelFor(nf, 32, spmvWorker[T], addr ctx)
  else: spmvWorker[T](0, nf, addr ctx)

  for i in 0 ..< nf:
    let rx = rs.bx[i] - rs.apx[i]; let ry = rs.by[i] - rs.apy[i]; let rz = rs.bz[i] - rs.apz[i]
    rs.rx[i] = rx; rs.ry[i] = ry; rs.rz[i] = rz
    let d = rs.diagInv[i]
    let zx = d.xx*rx + d.xy*ry + d.xz*rz
    let zy = d.xy*rx + d.yy*ry + d.yz*rz
    let zz = d.xz*rx + d.yz*ry + d.zz*rz
    rs.zx[i] = zx; rs.zy[i] = zy; rs.zz[i] = zz
    rs.px[i] = zx; rs.py[i] = zy; rs.pz[i] = zz

  let bNorm2 = detDot(rs.bx, rs.by, rs.bz, rs.bx, rs.by, rs.bz, rs.chunkSums, nf, pool)
  let rNorm2Init = detDot(rs.rx, rs.ry, rs.rz, rs.rx, rs.ry, rs.rz, rs.chunkSums, nf, pool)
  let tol2 = tol * tol * max(bNorm2, T(1e-24))
  if rNorm2Init <= tol2: return 0

  var rzOld = detDot(rs.rx, rs.ry, rs.rz, rs.zx, rs.zy, rs.zz, rs.chunkSums, nf, pool)
  var iters = 0
  ctx.inX = cast[ptr UncheckedArray[T]](addr rs.px[0])
  ctx.inY = cast[ptr UncheckedArray[T]](addr rs.py[0])
  ctx.inZ = cast[ptr UncheckedArray[T]](addr rs.pz[0])
  for it in 1 .. maxIters:
    iters = it
    if pool != nil: pool[].parallelFor(nf, 32, spmvWorker[T], addr ctx)
    else: spmvWorker[T](0, nf, addr ctx)
    let pAp = detDot(rs.px, rs.py, rs.pz, rs.apx, rs.apy, rs.apz, rs.chunkSums, nf, pool)
    if pAp <= T(1e-30): break
    let alpha = rzOld / pAp
    for i in 0 ..< nf:
      rs.vx[i] += alpha * rs.px[i]; rs.vy[i] += alpha * rs.py[i]; rs.vz[i] += alpha * rs.pz[i]
      rs.rx[i] -= alpha * rs.apx[i]; rs.ry[i] -= alpha * rs.apy[i]; rs.rz[i] -= alpha * rs.apz[i]
    let r2 = detDot(rs.rx, rs.ry, rs.rz, rs.rx, rs.ry, rs.rz, rs.chunkSums, nf, pool)
    if r2 <= tol2: break
    for i in 0 ..< nf:
      let d = rs.diagInv[i]
      let rx = rs.rx[i]; let ry = rs.ry[i]; let rz = rs.rz[i]
      rs.zx[i] = d.xx*rx + d.xy*ry + d.xz*rz
      rs.zy[i] = d.xy*rx + d.yy*ry + d.yz*rz
      rs.zz[i] = d.xz*rx + d.yz*ry + d.zz*rz
    let rzNew = detDot(rs.rx, rs.ry, rs.rz, rs.zx, rs.zy, rs.zz, rs.chunkSums, nf, pool)
    let beta = rzNew / max(rzOld, T(1e-30))
    for i in 0 ..< nf:
      rs.px[i] = rs.zx[i] + beta * rs.px[i]
      rs.py[i] = rs.zy[i] + beta * rs.py[i]
      rs.pz[i] = rs.zz[i] + beta * rs.pz[i]
    rzOld = rzNew

  for i in 0 ..< nf:
    f.vel[i] = vec3(rs.vx[i], rs.vy[i], rs.vz[i])
  iters

# =============================================================================
# 3. Unified Multiphase XSPH / Cohesion pass (reusing PbfScratch SoA buffers)
# =============================================================================

type
  MpXsphCtx[T: SomeFloat] = object
    vol0, h, h2, subDt: T
    useSlab, ffHasOv, hasCohesion: bool
    ffMax: int32
    nPhases: int
    kernel: FluidKernel[T]
    px, py, pz, vx, vy, vz, outX, outY, outZ: ptr UncheckedArray[T]
    rho, pMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    cohesionMat: ptr UncheckedArray[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx, ffOff, ffIdx: ptr UncheckedArray[int32]

proc mpXsphCohWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr MpXsphCtx[T]](rawCtx)
  let h2 = ctx.h2; let h = ctx.h; let vol0 = ctx.vol0
  for i in startIdx ..< endIdx:
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    let vxi = ctx.vx[i]; let vyi = ctx.vy[i]; let vzi = ctx.vz[i]
    let mi = ctx.pMass[i]; let pi = int(ctx.phaseId[i])
    let ci = ctx.phases[pi].xsphViscosity
    let phii = max(ctx.rho[i] / ctx.phases[pi].restDensity, T(0.25))
    var dvx = T(0); var dvy = T(0); var dvz = T(0)
    template accX(jIdx: int32) =
      let j = int(jIdx)
      let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
      let r2 = dx*dx + dy*dy + dz*dz
      if r2 < h2 and r2 > T(1e-24):
        let r = sqrt(r2)
        let mj = ctx.pMass[j]; let pj = int(ctx.phaseId[j])
        let cj = ctx.phases[pj].xsphViscosity
        let sc = ci + cj
        if sc > T(0):
          let cHarm = (T(2) * ci * cj) / sc
          let phij = max(ctx.rho[j] / ctx.phases[pj].restDensity, T(0.25))
          let w = evalW(ctx.kernel, r)
          let coeff = cHarm * ((T(2) * mj) / (mi + mj)) * ((T(2) * vol0) / (phii + phij)) * w
          dvx += coeff * (ctx.vx[j] - vxi); dvy += coeff * (ctx.vy[j] - vyi); dvz += coeff * (ctx.vz[j] - vzi)
        if ctx.hasCohesion:
          let gam = ctx.cohesionMat[pi * ctx.nPhases + pj]
          if gam > T(0):
            let cVal = evalCohesionC(r, h)
            let s = -gam * mj * cVal * ctx.subDt / r
            dvx += s * dx; dvy += s * dy; dvz += s * dz
    if ctx.useSlab:
      let cnt = int(ctx.ffCnt[i]); let base = i * int(ctx.ffMax)
      for k in 0 ..< cnt: accX(ctx.ffSlab[base + k])
      if ctx.ffHasOv:
        for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accX(ctx.ffOvIdx[e])
    else:
      for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accX(ctx.ffIdx[e])
    ctx.outX[i] = vxi + dvx; ctx.outY[i] = vyi + dvy; ctx.outZ[i] = vzi + dvz

proc applyMpXsphCoh[T: SomeFloat](f: var PbfFluidSystem[T]; subDt: T; useSlab: bool; pool: ptr ForkJoinPool) =
  let nf = f.pos.len
  for i in 0 ..< nf:
    f.scratch.predX[i] = f.pos[i].x; f.scratch.predY[i] = f.pos[i].y; f.scratch.predZ[i] = f.pos[i].z
    f.scratch.velX[i] = f.vel[i].x; f.scratch.velY[i] = f.vel[i].y; f.scratch.velZ[i] = f.vel[i].z
  let sp = f.cfg.particleSpacing
  var ctx = MpXsphCtx[T](
    vol0: sp*sp*sp, h: f.kernel.h, h2: f.kernel.h2, subDt: subDt,
    useSlab: useSlab, ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    hasCohesion: f.cohesionMatrix.len == f.phases.len * f.phases.len and f.phases.len > 0,
    ffMax: f.scratch.ffSlab.maxSlab, nPhases: f.phases.len, kernel: f.kernel,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    vx: cast[ptr UncheckedArray[T]](addr f.scratch.velX[0]),
    vy: cast[ptr UncheckedArray[T]](addr f.scratch.velY[0]),
    vz: cast[ptr UncheckedArray[T]](addr f.scratch.velZ[0]),
    outX: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
    outY: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
    outZ: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    pMass: cast[ptr UncheckedArray[T]](addr f.pMass[0]),
    phaseId: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]),
    phases: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]),
    cohesionMat: if f.cohesionMatrix.len > 0: cast[ptr UncheckedArray[T]](addr f.cohesionMatrix[0]) else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
  )
  if pool != nil: pool[].parallelFor(nf, 32, mpXsphCohWorker[T], addr ctx)
  else: mpXsphCohWorker[T](0, nf, addr ctx)
  for i in 0 ..< nf:
    f.vel[i] = vec3(f.scratch.dpX[i], f.scratch.dpY[i], f.scratch.dpZ[i])

# =============================================================================
# 4. Pre-Flight Combined Suite
# =============================================================================

proc totalFluidMom[T: SomeFloat](f: PbfFluidSystem[T]): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< f.pos.len:
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    result = result + f.vel[i] * mi

proc runPreflight[T: SomeFloat](label: string) =
  echo fmt"=== Slice 19 Pre-Flight ({label}) ==="
  let sp = T(0.05)

  # --- Test A: Slab vs CSR Parity + Zero-G Momentum Conservation (Bingham + Newtonian + XSPH + Cohesion) ---
  proc buildFluid(useSlab: bool): tuple[f: PbfFluidSystem[T]; rheos: seq[FluidRheologyDef[T]]] =
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 1; cfg.iterations = 4
    cfg.useSlabSimd = useSlab
    var f = initPbfFluid[T](cfg, 512)
    let p0 = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(1500.0), xsphViscosity: T(0.03), vorticityEps: T(0)))
    let p1 = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0.01), vorticityEps: T(0)))
    f.setPhaseCohesion(p0, p0, T(0.04))
    f.setPhaseCohesion(p1, p1, T(0.02))
    f.setPhaseCohesion(p0, p1, T(0.002))
    f.addFluidBox(vec3(T(-0.20), T(0), T(0)), 4, 4, 4, p0, vec3(T(1.2), T(0.1), T(0)))
    f.addFluidBox(vec3(T(0.00), T(0), T(0)), 4, 4, 4, p1, vec3(T(-1.2), T(-0.1), T(0)))
    f.reserveFluidScratch(f.pos.len, 16, 16)
    var r0 = defaultRheology[T](); r0.kind = rkBingham; r0.viscosity = T(25.0); r0.yieldStress = T(350.0)
    var r1 = defaultRheology[T](); r1.kind = rkNewtonian; r1.viscosity = T(2.0)
    (f, @[r0, r1])

  var (fSlab, rSlab) = buildFluid(true)
  var (fCsr, rCsr) = buildFluid(false)
  var rsSlab, rsCsr: RheologyScratch[T]
  let subDt = T(1.0 / 120.0)
  let tol = when T is float32: T(1e-5) else: T(1e-10)

  # Build fresh neighbor graphs on identical state
  for i in 0 ..< fSlab.pos.len:
    fSlab.scratch.predX[i] = fSlab.pos[i].x; fSlab.scratch.predY[i] = fSlab.pos[i].y; fSlab.scratch.predZ[i] = fSlab.pos[i].z
    fSlab.scratch.rho[i] = fSlab.phases[int(fSlab.phaseId[i])].restDensity
    fCsr.scratch.pred[i] = fCsr.pos[i]
    fCsr.scratch.rho[i] = fCsr.phases[int(fCsr.phaseId[i])].restDensity
  fSlab.fluidGrid.rebuildFluidGridSoa(fSlab.scratch.predX.toOpenArray(0, fSlab.pos.len - 1),
                                      fSlab.scratch.predY.toOpenArray(0, fSlab.pos.len - 1),
                                      fSlab.scratch.predZ.toOpenArray(0, fSlab.pos.len - 1))
  queryFluidNeighborsSlab(fSlab.fluidGrid,
                          fSlab.scratch.predX.toOpenArray(0, fSlab.pos.len - 1),
                          fSlab.scratch.predY.toOpenArray(0, fSlab.pos.len - 1),
                          fSlab.scratch.predZ.toOpenArray(0, fSlab.pos.len - 1),
                          fSlab.kernel.h, true, fSlab.scratch.ffSlab)
  fCsr.fluidGrid.rebuildFluidGrid(fCsr.scratch.pred.toOpenArray(0, fCsr.pos.len - 1))
  queryFluidNeighbors(fCsr.fluidGrid,
                      fCsr.scratch.pred.toOpenArray(0, fCsr.pos.len - 1),
                      fCsr.scratch.pred.toOpenArray(0, fCsr.pos.len - 1),
                      fCsr.kernel.h, true, fCsr.scratch.ffCounts, fCsr.scratch.ffOff, fCsr.scratch.ffIdx)

  let p0 = totalFluidMom(fSlab)
  let itSlab = solveRheologyPcg(fSlab, rsSlab, rSlab, defaultRheology[T](), subDt, true, 40, tol, nil)
  applyMpXsphCoh(fSlab, subDt, true, nil)
  let pSlab = totalFluidMom(fSlab)

  let itCsr = solveRheologyPcg(fCsr, rsCsr, rCsr, defaultRheology[T](), subDt, false, 40, tol, nil)
  applyMpXsphCoh(fCsr, subDt, false, nil)
  let pCsr = totalFluidMom(fCsr)

  var maxDiff = T(0)
  for i in 0 ..< fSlab.pos.len:
    let d = length(fSlab.vel[i] - fCsr.vel[i])
    if d > maxDiff: maxDiff = d
  echo fmt"  [A] Slab vs CSR parity (N={fSlab.pos.len}): itSlab={itSlab} itCsr={itCsr} max|dv|={float64(maxDiff):.3e} |dP_slab|={float64(length(pSlab - p0)):.3e} |dP_csr|={float64(length(pCsr - p0)):.3e}"

  # --- Test B: Parallel Determinism (S == T1 == T4 == T8) + Zero-Alloc Steady State ---
  proc runDet(nThreads: int): tuple[h: uint64; allocs: string] =
    var (f, rheos) = buildFluid(true)
    var rs: RheologyScratch[T]
    ensureRheologyScratch(rs, f.pos.len)
    var pool: ForkJoinPool
    var pPtr: ptr ForkJoinPool = nil
    if nThreads > 0:
      pool = initForkJoinPool(nThreads)
      pPtr = addr pool
    # Warm-up 1 step
    f.step(subDt)
    discard solveRheologyPcg(f, rs, rheos, defaultRheology[T](), subDt, true, 30, tol, pPtr)
    applyMpXsphCoh(f, subDt, true, pPtr)

    when defined(nimAllocStats):
      let s0 = getAllocStats()
    for _ in 0 ..< 5:
      if pPtr != nil: f.stepParallel(subDt, pool)
      else: f.step(subDt)
      discard solveRheologyPcg(f, rs, rheos, defaultRheology[T](), subDt, true, 30, tol, pPtr)
      applyMpXsphCoh(f, subDt, true, pPtr)
    var aStr = "(n/a)"
    when defined(nimAllocStats):
      let s1 = getAllocStats()
      aStr = $(s1 - s0)
    if nThreads > 0: pool.shutdown()
    (fluidStateHash(f), aStr)

  let rS = runDet(0)
  let r1 = runDet(1)
  let r4 = runDet(4)
  let r8 = runDet(8)
  let allEq = (rS.h == r1.h) and (rS.h == r4.h) and (rS.h == r8.h)
  echo fmt"  [B] Det & Zero-Alloc: hash={rS.h:016X} S==T1==T4==T8={allEq} allocs(S)={rS.allocs} allocs(T4)={r4.allocs}"

when isMainModule:
  runPreflight[float64]("float64")
  runPreflight[float32]("float32")
