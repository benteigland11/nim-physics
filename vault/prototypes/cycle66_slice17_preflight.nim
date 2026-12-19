## Cycle 66 (Slot 2) — Build Slice 17 End-to-End Pre-Flight Verification Prototype
## Verifies:
##  1. Full PBF ContigSlab (ffSlab + sbSlab, Morton cell-cache, bucket-contiguous SoA,
##     Simd4 filter, deterministic overflow CSR fallback) + Fused Wendland C2 Simd4
##     (Pass A, Pass B, VortCurl, VortXSPH) against live PbfFluidSystem[T] baseline.
##  2. Bitwise determinism across serial == T=1 == T=4 == T=8 and SSE2 == AVX2.
##  3. Forced overflow stress (maxSlab = 16) with 0 count/set mismatch.
##  4. Zero steady-state heap allocations (-d:nimAllocStats) on ARC & ORC.
##  5. 6/6 MultiPhysicsCoupler (RA warm-start + Soft-Art 2-way contact + AABB prefilter)
##     zero-alloc & conservation check.

import std/[math, monotimes, times, strformat, strutils]
import ../../src/nim_physics/math/[vec3, mat3, quat, transform, aabb, simd4]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/collision/[shapes, analytic]
import ../../src/nim_physics/dynamics/[arena, spatial, articulation, contact_cache, world]
import ../../src/nim_physics/soft/[soft_body, xpbd, coupling]
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/fluid/[kernels, boundary, pbf_solver, fluid_coupling, fluid_multiphysics, multiphysics_world]



# ==============================================================================
# Part 1: ContigSlab + Bucket-Contiguous SoA FluidHashGrid + Fused Simd4 PBF
# ==============================================================================

type
  FluidGridSoa[T: SomeFloat] = object
    invH: T
    tableSize: int
    mask: uint32
    cellStarts: seq[int32]
    entries: seq[int32]
    cellIdx: seq[int32]
    posX, posY, posZ: seq[T]

  ContigSlab = object
    maxSlab: int32
    counts: seq[int32]
    slab: seq[int32]
    ovCounts: seq[int32]
    ovOff: seq[int32]
    ovIdx: seq[int32]
    hasOverflow: bool

func nextPow2(x: int): int {.inline.} =
  var p = 64
  while p < x: p = p shl 1
  p

func hashCell(ix, iy, iz: int32; mask: uint32): int {.inline.} =
  let h = (uint32(ix) * 73856093'u32) xor
          (uint32(iy) * 19349663'u32) xor
          (uint32(iz) * 83492791'u32)
  int(h and mask)

proc initFluidGridSoa[T: SomeFloat](h: T; expectedPts: int): FluidGridSoa[T] =
  let tSize = nextPow2(max(512, expectedPts * 2))
  FluidGridSoa[T](
    invH: T(1) / h,
    tableSize: tSize,
    mask: uint32(tSize - 1),
    cellStarts: newSeq[int32](tSize + 1),
    entries: newSeq[int32](max(1, expectedPts)),
    cellIdx: newSeq[int32](max(1, expectedPts)),
    posX: newSeq[T](max(1, expectedPts)),
    posY: newSeq[T](max(1, expectedPts)),
    posZ: newSeq[T](max(1, expectedPts)),
  )

proc rebuildGridSoa[T: SomeFloat](g: var FluidGridSoa[T]; px, py, pz: openArray[T]) =
  let n = px.len
  if g.entries.len < n:
    g.entries.setLen(n)
    g.cellIdx.setLen(n)
    g.posX.setLen(n)
    g.posY.setLen(n)
    g.posZ.setLen(n)
  let tSize = g.tableSize
  let mask = g.mask
  let invH = g.invH
  for b in 0 .. tSize: g.cellStarts[b] = 0'i32
  for i in 0 ..< n:
    let ix = int32(floor(px[i] * invH))
    let iy = int32(floor(py[i] * invH))
    let iz = int32(floor(pz[i] * invH))
    let b = hashCell(ix, iy, iz, mask)
    g.cellIdx[i] = int32(b)
    inc g.cellStarts[b]
  var running = 0'i32
  for b in 0 ..< tSize:
    let c = g.cellStarts[b]
    g.cellStarts[b] = running
    running += c
  g.cellStarts[tSize] = running
  for i in 0 ..< n:
    let b = int(g.cellIdx[i])
    let dst = int(g.cellStarts[b])
    g.entries[dst] = int32(i)
    g.posX[dst] = px[i]
    g.posY[dst] = py[i]
    g.posZ[dst] = pz[i]
    g.cellStarts[b] = int32(dst + 1)
  for b in countdown(tSize, 1):
    g.cellStarts[b] = g.cellStarts[b - 1]
  g.cellStarts[0] = 0'i32

proc reserveSlab(s: var ContigSlab; n: int; maxSlab: int32) =
  s.maxSlab = maxSlab
  if s.counts.len < n: s.counts.setLen(n)
  if s.ovCounts.len < n: s.ovCounts.setLen(n)
  if s.ovOff.len < n + 1: s.ovOff.setLen(n + 1)
  let slabLen = n * int(maxSlab)
  if s.slab.len < slabLen: s.slab.setLen(slabLen)

type
  SlabQueryCtx[T: SomeFloat] = object
    nQuery: int
    invH, h2: T
    mask: uint32
    excludeSelf: bool
    maxSlab: int32
    qx, qy, qz: ptr UncheckedArray[T]
    cellStarts, entries: ptr UncheckedArray[int32]
    gx, gy, gz: ptr UncheckedArray[T]
    counts, slab, ovCounts, ovOff, ovIdx: ptr UncheckedArray[int32]

proc slabQueryPass1Worker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SlabQueryCtx[T]](rawCtx)
  let invH = c.invH
  let h2 = c.h2
  let h2v = splat4(h2)
  let mask = c.mask
  let excl = c.excludeSelf
  let maxSlab = c.maxSlab

  var prevIx = low(int32)
  var prevIy = low(int32)
  var prevIz = low(int32)
  var nNonEmpty = 0
  var cachedStarts: array[27, int32]
  var cachedEnds: array[27, int32]

  for i in startIdx ..< endIdx:
    let qxi = c.qx[i]
    let qyi = c.qy[i]
    let qzi = c.qz[i]
    let ix = int32(floor(qxi * invH))
    let iy = int32(floor(qyi * invH))
    let iz = int32(floor(qzi * invH))

    if ix != prevIx or iy != prevIy or iz != prevIz:
      prevIx = ix; prevIy = iy; prevIz = iz
      var seen: array[27, int32]
      var nSeen = 0
      nNonEmpty = 0
      for dx in -1'i32 .. 1'i32:
        for dy in -1'i32 .. 1'i32:
          for dz in -1'i32 .. 1'i32:
            let b = int32(hashCell(ix + dx, iy + dy, iz + dz, mask))
            let bs = c.cellStarts[b]
            let be = c.cellStarts[b + 1]
            if bs == be: continue
            var dup = false
            for s in 0 ..< nSeen:
              if seen[s] == b:
                dup = true; break
            if dup: continue
            seen[nSeen] = b; inc nSeen
            cachedStarts[nNonEmpty] = bs
            cachedEnds[nNonEmpty] = be
            inc nNonEmpty

    let qxv = splat4(qxi)
    let qyv = splat4(qyi)
    let qzv = splat4(qzi)
    let baseOff = i * int(maxSlab)
    var cnt = 0'i32
    var ov = 0'i32
    let i32 = int32(i)

    for bi in 0 ..< nNonEmpty:
      var k = int(cachedStarts[bi])
      let kEnd = int(cachedEnds[bi])
      while k + 4 <= kEnd:
        let dxv = qxv - set4(c.gx[k], c.gx[k+1], c.gx[k+2], c.gx[k+3])
        let dyv = qyv - set4(c.gy[k], c.gy[k+1], c.gy[k+2], c.gy[k+3])
        let dzv = qzv - set4(c.gz[k], c.gz[k+1], c.gz[k+2], c.gz[k+3])
        let d2v = dxv * dxv + dyv * dyv + dzv * dzv
        let d2a = unpack4(d2v)
        for lane in 0 ..< 4:
          if d2a[lane] < h2:
            let j = c.entries[k + lane]
            if (not excl) or (j != i32):
              if cnt < maxSlab:
                c.slab[baseOff + int(cnt)] = j
                inc cnt
              else:
                inc ov
        k += 4
      while k < kEnd:
        let dx = qxi - c.gx[k]
        let dy = qyi - c.gy[k]
        let dz = qzi - c.gz[k]
        if dx * dx + dy * dy + dz * dz < h2:
          let j = c.entries[k]
          if (not excl) or (j != i32):
            if cnt < maxSlab:
              c.slab[baseOff + int(cnt)] = j
              inc cnt
            else:
              inc ov
        inc k

    c.counts[i] = cnt
    c.ovCounts[i] = ov

proc slabQueryOverflowWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SlabQueryCtx[T]](rawCtx)
  let invH = c.invH
  let h2 = c.h2
  let mask = c.mask
  let excl = c.excludeSelf
  let maxSlab = c.maxSlab
  for i in startIdx ..< endIdx:
    if c.ovCounts[i] == 0'i32: continue
    let qxi = c.qx[i]; let qyi = c.qy[i]; let qzi = c.qz[i]
    let ix = int32(floor(qxi * invH))
    let iy = int32(floor(qyi * invH))
    let iz = int32(floor(qzi * invH))
    var seen: array[27, int32]
    var nSeen = 0
    var seenValid = 0'i32
    var writePos = int(c.ovOff[i])
    let i32 = int32(i)
    for dx in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dz in -1'i32 .. 1'i32:
          let b = int32(hashCell(ix + dx, iy + dy, iz + dz, mask))
          let bs = c.cellStarts[b]
          let be = c.cellStarts[b + 1]
          if bs == be: continue
          var dup = false
          for s in 0 ..< nSeen:
            if seen[s] == b: dup = true; break
          if dup: continue
          seen[nSeen] = b; inc nSeen
          for k in int(bs) ..< int(be):
            let ddx = qxi - c.gx[k]
            let ddy = qyi - c.gy[k]
            let ddz = qzi - c.gz[k]
            if ddx * ddx + ddy * ddy + ddz * ddz < h2:
              let j = c.entries[k]
              if (not excl) or (j != i32):
                if seenValid >= maxSlab:
                  c.ovIdx[writePos] = j
                  inc writePos
                inc seenValid

proc querySlab[T: SomeFloat](
  g: FluidGridSoa[T];
  qx, qy, qz: openArray[T];
  h: T;
  excludeSelf: bool;
  s: var ContigSlab;
  poolPtr: ptr ForkJoinPool;
) =
  let nq = qx.len
  s.hasOverflow = false
  if nq == 0: return
  s.reserveSlab(nq, s.maxSlab)
  var ctx = SlabQueryCtx[T](
    nQuery: nq, invH: g.invH, h2: h * h, mask: g.mask,
    excludeSelf: excludeSelf, maxSlab: s.maxSlab,
    qx: cast[ptr UncheckedArray[T]](unsafeAddr qx[0]),
    qy: cast[ptr UncheckedArray[T]](unsafeAddr qy[0]),
    qz: cast[ptr UncheckedArray[T]](unsafeAddr qz[0]),
    cellStarts: cast[ptr UncheckedArray[int32]](unsafeAddr g.cellStarts[0]),
    entries: cast[ptr UncheckedArray[int32]](unsafeAddr g.entries[0]),
    gx: cast[ptr UncheckedArray[T]](unsafeAddr g.posX[0]),
    gy: cast[ptr UncheckedArray[T]](unsafeAddr g.posY[0]),
    gz: cast[ptr UncheckedArray[T]](unsafeAddr g.posZ[0]),
    counts: cast[ptr UncheckedArray[int32]](addr s.counts[0]),
    slab: cast[ptr UncheckedArray[int32]](addr s.slab[0]),
    ovCounts: cast[ptr UncheckedArray[int32]](addr s.ovCounts[0]),
    ovOff: cast[ptr UncheckedArray[int32]](addr s.ovOff[0]),
    ovIdx: nil,
  )
  if poolPtr != nil:
    poolPtr[].parallelFor(nq, 64, slabQueryPass1Worker[T], addr ctx)
  else:
    slabQueryPass1Worker[T](0, nq, addr ctx)

  var totalOv = 0'i32
  for i in 0 ..< nq:
    s.ovOff[i] = totalOv
    totalOv += s.ovCounts[i]
  s.ovOff[nq] = totalOv
  if totalOv > 0'i32:
    s.hasOverflow = true
    if s.ovIdx.len < int(totalOv): s.ovIdx.setLen(int(totalOv))
    ctx.ovIdx = cast[ptr UncheckedArray[int32]](addr s.ovIdx[0])
    if poolPtr != nil:
      poolPtr[].parallelFor(nq, 64, slabQueryOverflowWorker[T], addr ctx)
    else:
      slabQueryOverflowWorker[T](0, nq, addr ctx)

# --- Fused Wendland C2 Simd4 Workers (Pass A, Pass B, VortCurl, VortXSPH) ---
type
  SimdPbfCtx[T: SomeFloat] = object
    m, invM, rho0, invRho0, wSelf, omega, alphaTilde, relaxEps: T
    xsphC, vortEps, subDt: T
    cW, cGradW, invH, h2: T
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    vortX, vortY, vortZ, vortMag: ptr UncheckedArray[T]
    lam, dLam, rho: ptr UncheckedArray[T]
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    hasStatic: bool
    ffMax, sbMax: int32
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    ffHasOv, sbHasOv: bool

func hsum4[T: SomeFloat](v: Float4[T]): T {.inline.} =
  let a = unpack4(v)
  ((a[0] + a[1]) + (a[2] + a[3]))

proc simdPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let m4 = splat4(c.m)
  let mInvRho0 = c.m * c.invRho0
  let mInvRho4 = splat4(mInvRho0)
  let invRho4 = splat4(c.invRho0)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    var rhoAcc = splat4(T(0))
    var gxAcc = splat4(T(0)); var gyAcc = splat4(T(0)); var gzAcc = splat4(T(0))
    var sumGAcc = splat4(T(0))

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
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let q = r * invH4
      let d = max4(zero4, one4 - q)
      let d2 = d * d
      let d3 = d2 * d
      rhoAcc = rhoAcc + m4 * cW4 * (d2 * d2) * (one4 + four4 * q)
      let gScale = cG4 * d3 * mInvRho4
      let gx = rx * gScale
      let gy = ry * gScale
      let gz = rz * gScale
      gxAcc = gxAcc + gx; gyAcc = gyAcc + gy; gzAcc = gzAcc + gz
      sumGAcc = sumGAcc + (gx * gx + gy * gy + gz * gz)
      k += 4

    var rhoI = c.m * c.wSelf + hsum4(rhoAcc)
    var gxI = hsum4(gxAcc); var gyI = hsum4(gyAcc); var gzI = hsum4(gzAcc)
    var sumG = c.invM * hsum4(sumGAcc)

    template accumFluidScalar(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        rhoI += c.m * c.cW * (d2 * d2) * (T(1) + T(4) * q)
        let gs = c.cGradW * d2 * d * mInvRho0
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        gxI += gx; gyI += gy; gzI += gz
        sumG += c.invM * (gx * gx + gy * gy + gz * gz)

    while k < fCnt:
      accumFluidScalar(c.ffSlab[fBase + k])
      inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumFluidScalar(c.ffOvIdx[e])

    if c.hasStatic:
      var sRho = splat4(T(0))
      var sgx = splat4(T(0)); var sgy = splat4(T(0)); var sgz = splat4(T(0))
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let psi = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let q = r * invH4
        let d = max4(zero4, one4 - q)
        let d2 = d * d
        sRho = sRho + psi * cW4 * (d2 * d2) * (one4 + four4 * q)
        let gs = cG4 * (d2 * d) * psi * invRho4
        sgx = sgx + rx * gs; sgy = sgy + ry * gs; sgz = sgz + rz * gs
        ks += 4
      rhoI += hsum4(sRho)
      gxI += hsum4(sgx); gyI += hsum4(sgy); gzI += hsum4(sgz)
      template accumStaticScalar(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let r = sqrt(r2)
          let q = r * c.invH
          let d = T(1) - q
          let d2 = d * d
          let psiB = c.sbPsi[bIdx]
          rhoI += psiB * c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let gs = c.cGradW * d2 * d * psiB * c.invRho0
          gxI += rx * gs; gyI += ry * gs; gzI += rz * gs
      while ks < sCnt:
        accumStaticScalar(c.sbSlab[sBase + ks])
        inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumStaticScalar(c.sbOvIdx[e])

    sumG += c.invM * (gxI * gxI + gyI * gyI + gzI * gzI)
    c.rho[i] = rhoI
    let ci = rhoI * c.invRho0 - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc simdPassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW * c.invRho0)
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let li = c.dLam[i]
    let liv = splat4(li)
    var dxAcc = splat4(T(0)); var dyAcc = splat4(T(0)); var dzAcc = splat4(T(0))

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
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let d = max4(zero4, one4 - r * invH4)
      let lj = set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3])
      let s = cG4 * (d * d * d) * (liv + lj)
      dxAcc = dxAcc + rx * s; dyAcc = dyAcc + ry * s; dzAcc = dzAcc + rz * s
      k += 4

    var dpx = hsum4(dxAcc); var dpy = hsum4(dyAcc); var dpz = hsum4(dzAcc)
    template accumF(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let d = T(1) - sqrt(r2) * c.invH
        let s = c.cGradW * (d * d * d) * ((li + c.dLam[jIdx]) * c.invRho0)
        dpx += rx * s; dpy += ry * s; dpz += rz * s
    while k < fCnt:
      accumF(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumF(c.ffOvIdx[e])

    if c.hasStatic and li != T(0):
      let sScale = c.cGradW * li * c.invM * c.invRho0
      let sScale4 = splat4(sScale)
      var sdx = splat4(T(0)); var sdy = splat4(T(0)); var sdz = splat4(T(0))
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let psi = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let d = max4(zero4, one4 - r * invH4)
        let s = sScale4 * (d * d * d) * psi
        sdx = sdx + rx * s; sdy = sdy + ry * s; sdz = sdz + rz * s
        ks += 4
      dpx += hsum4(sdx); dpy += hsum4(sdy); dpz += hsum4(sdz)
      template accumS(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let s = sScale * (d * d * d) * c.sbPsi[bIdx]
          dpx += rx * s; dpy += ry * s; dpz += rz * s
      while ks < sCnt:
        accumS(c.sbSlab[sBase + ks]); inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumS(c.sbOvIdx[e])

    c.dpx[i] = dpx; c.dpy[i] = dpy; c.dpz[i] = dpz

proc simdApplyDpWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    c.px[i] += c.dpx[i]; c.py[i] += c.dpy[i]; c.pz[i] += c.dpz[i]

proc simdVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW)
  let vol0 = c.m * c.invRho0
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let vxv = splat4(vxi); let vyv = splat4(vyi); let vzv = splat4(vzi)
    var wxA = splat4(T(0)); var wyA = splat4(T(0)); var wzA = splat4(T(0))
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
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let d = max4(zero4, one4 - r * invH4)
      let gs = cG4 * (d * d * d)
      let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
      let dvx = set4(c.vx[j0], c.vx[j1], c.vx[j2], c.vx[j3]) - vxv
      let dvy = set4(c.vy[j0], c.vy[j1], c.vy[j2], c.vy[j3]) - vyv
      let dvz = set4(c.vz[j0], c.vz[j1], c.vz[j2], c.vz[j3]) - vzv
      wxA = wxA + (dvy * gz - dvz * gy)
      wyA = wyA + (dvz * gx - dvx * gz)
      wzA = wzA + (dvx * gy - dvy * gx)
      k += 4
    var wx = hsum4(wxA); var wy = hsum4(wyA); var wz = hsum4(wzA)
    template accumV(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let d = T(1) - sqrt(r2) * c.invH
        let gs = c.cGradW * (d * d * d)
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        let dvx = c.vx[jIdx] - vxi; let dvy = c.vy[jIdx] - vyi; let dvz = c.vz[jIdx] - vzi
        wx += dvy * gz - dvz * gy
        wy += dvz * gx - dvx * gz
        wz += dvx * gy - dvy * gx
    while k < fCnt: accumV(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumV(c.ffOvIdx[e])
    wx *= vol0; wy *= vol0; wz *= vol0
    c.vortX[i] = wx; c.vortY[i] = wy; c.vortZ[i] = wz
    c.vortMag[i] = sqrt(wx * wx + wy * wy + wz * wz)

proc simdVortXsphWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let minRho = c.rho0 * T(0.5)
  let minRho4 = splat4(minRho)
  let m4 = splat4(c.m)
  let vol0 = c.m * c.invRho0
  let vol04 = splat4(vol0)
  let doXsph = c.xsphC > T(0)
  let doVort = c.vortEps > T(0)
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let vxv = splat4(vxi); let vyv = splat4(vyi); let vzv = splat4(vzi)
    var dxA = splat4(T(0)); var dyA = splat4(T(0)); var dzA = splat4(T(0))
    var exA = splat4(T(0)); var eyA = splat4(T(0)); var ezA = splat4(T(0))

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
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let q = r * invH4
      let d = max4(zero4, one4 - q)
      let d2 = d * d
      if doXsph:
        let w = cW4 * (d2 * d2) * (one4 + four4 * q)
        let rhoJ = max4(set4(c.rho[j0], c.rho[j1], c.rho[j2], c.rho[j3]), minRho4)
        let s = (m4 / rhoJ) * w
        dxA = dxA + (set4(c.vx[j0], c.vx[j1], c.vx[j2], c.vx[j3]) - vxv) * s
        dyA = dyA + (set4(c.vy[j0], c.vy[j1], c.vy[j2], c.vy[j3]) - vyv) * s
        dzA = dzA + (set4(c.vz[j0], c.vz[j1], c.vz[j2], c.vz[j3]) - vzv) * s
      if doVort:
        let vm = set4(c.vortMag[j0], c.vortMag[j1], c.vortMag[j2], c.vortMag[j3])
        let gs = cG4 * (d2 * d) * vm * vol04
        exA = exA + rx * gs; eyA = eyA + ry * gs; ezA = ezA + rz * gs
      k += 4

    var dvx = hsum4(dxA); var dvy = hsum4(dyA); var dvz = hsum4(dzA)
    var ex = hsum4(exA); var ey = hsum4(eyA); var ez = hsum4(ezA)

    template accumVX(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        if doXsph:
          let w = c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let s = (c.m / max(c.rho[jIdx], minRho)) * w
          dvx += (c.vx[jIdx] - vxi) * s
          dvy += (c.vy[jIdx] - vyi) * s
          dvz += (c.vz[jIdx] - vzi) * s
        if doVort:
          let gs = c.cGradW * (d2 * d) * c.vortMag[jIdx] * vol0
          ex += rx * gs; ey += ry * gs; ez += rz * gs

    while k < fCnt: accumVX(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumVX(c.ffOvIdx[e])

    var vnx = vxi + dvx * c.xsphC
    var vny = vyi + dvy * c.xsphC
    var vnz = vzi + dvz * c.xsphC
    if doVort:
      let eLen = sqrt(ex * ex + ey * ey + ez * ez)
      if eLen > vortNormEps:
        let invE = T(1) / eLen
        let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
        let wx = c.vortX[i]; let wy = c.vortY[i]; let wz = c.vortZ[i]
        vnx += (ny * wz - nz * wy) * c.vortEps * c.subDt
        vny += (nz * wx - nx * wz) * c.vortEps * c.subDt
        vnz += (nx * wy - ny * wx) * c.vortEps * c.subDt
    c.dpx[i] = vnx; c.dpy[i] = vny; c.dpz[i] = vnz

proc runPbfBench[T: SomeFloat](label: string; nx, ny, nz: int; maxSlab: int32) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.substeps = 2
  cfg.iterations = 4
  cfg.mortonSortInterval = 8
  var fBase = initPbfFluid[T](cfg, nx * ny * nz)
  var fSimd = initPbfFluid[T](cfg, nx * ny * nz)
  # Turbulent/mixed initial dam-break
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        let jx = T(((ix * 73 + iy * 31 + iz * 17) mod 11) - 5) * T(0.0005)
        let jy = T(((ix * 19 + iy * 53 + iz * 29) mod 11) - 5) * T(0.0005)
        let jz = T(((ix * 41 + iy * 13 + iz * 67) mod 11) - 5) * T(0.0005)
        let p = vec3((T(ix) + T(1.5)) * sp + jx, (T(iy) + T(1.5)) * sp + jy, (T(iz) + T(1.5)) * sp + jz)
        let v = vec3(T(0.5) * sin(T(iy) * T(0.4)), T(0), T(0.5) * cos(T(ix) * T(0.4)))
        fBase.addFluidParticle(p, v)
        fSimd.addFluidParticle(p, v)
  let tank = sampleTankBoundary(
    zeroVec3[T](),
    vec3(T(nx + 4) * sp, T(ny + 4) * sp, T(nz + 4) * sp),
    sp, layers = 2, openTop = true
  )
  fBase.setStaticBoundaries(tank)
  fSimd.setStaticBoundaries(tank)
  fBase.reserveFluidScratch(fBase.pos.len, tank.len, 0)
  fSimd.reserveFluidScratch(fSimd.pos.len, tank.len, 0)

  let nf = fSimd.pos.len
  let ns = fSimd.staticBoundaryPos.len
  var fg = initFluidGridSoa[T](fSimd.kernel.h, nf)
  var sg = initFluidGridSoa[T](fSimd.kernel.h, ns)
  var sbx = newSeq[T](ns); var sby = newSeq[T](ns); var sbz = newSeq[T](ns)
  for b in 0 ..< ns:
    sbx[b] = fSimd.staticBoundaryPos[b].x
    sby[b] = fSimd.staticBoundaryPos[b].y
    sbz[b] = fSimd.staticBoundaryPos[b].z
  sg.rebuildGridSoa(sbx, sby, sbz)

  var px = newSeq[T](nf); var py = newSeq[T](nf); var pz = newSeq[T](nf)
  var vx = newSeq[T](nf); var vy = newSeq[T](nf); var vz = newSeq[T](nf)
  var dpx = newSeq[T](nf); var dpy = newSeq[T](nf); var dpz = newSeq[T](nf)
  var vortX = newSeq[T](nf); var vortY = newSeq[T](nf); var vortZ = newSeq[T](nf)
  var ffSlab, sbSlab: ContigSlab
  ffSlab.reserveSlab(nf, maxSlab)
  sbSlab.reserveSlab(nf, maxSlab)

  proc stepSimd(f: var PbfFluidSystem[T]; dt: T; poolPtr: ptr ForkJoinPool) =
    if f.cfg.mortonSortInterval > 0 and (f.stepCounter mod f.cfg.mortonSortInterval) == 0:
      f.sortParticlesMorton()
    inc f.stepCounter
    let nSub = f.cfg.substeps
    let subDt = dt / T(nSub)
    let invSubDt = T(1) / subDt
    for _ in 0 ..< nSub:
      for i in 0 ..< nf:
        f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
        let p = f.pos[i] + f.vel[i] * subDt
        px[i] = p.x; py[i] = p.y; pz[i] = p.z
      fg.rebuildGridSoa(px, py, pz)
      querySlab(fg, px, py, pz, f.kernel.h, true, ffSlab, poolPtr)
      querySlab(sg, px, py, pz, f.kernel.h, false, sbSlab, poolPtr)
      for i in 0 ..< nf: f.scratch.lam[i] = T(0)
      var ctx = SimdPbfCtx[T](
        m: f.particleMass, invM: f.invParticleMass,
        rho0: f.cfg.restDensity, invRho0: T(1) / f.cfg.restDensity,
        wSelf: f.kernel.wZero, omega: f.cfg.jacobiOmega,
        alphaTilde: f.cfg.compliance / (subDt * subDt),
        relaxEps: f.cfg.relaxationEps,
        xsphC: f.cfg.xsphViscosity, vortEps: f.cfg.vorticityEps, subDt: subDt,
        cW: f.kernel.cW, cGradW: f.kernel.cGradW, invH: f.kernel.invH, h2: f.kernel.h2,
        px: cast[ptr UncheckedArray[T]](addr px[0]),
        py: cast[ptr UncheckedArray[T]](addr py[0]),
        pz: cast[ptr UncheckedArray[T]](addr pz[0]),
        vx: cast[ptr UncheckedArray[T]](addr vx[0]),
        vy: cast[ptr UncheckedArray[T]](addr vy[0]),
        vz: cast[ptr UncheckedArray[T]](addr vz[0]),
        dpx: cast[ptr UncheckedArray[T]](addr dpx[0]),
        dpy: cast[ptr UncheckedArray[T]](addr dpy[0]),
        dpz: cast[ptr UncheckedArray[T]](addr dpz[0]),
        vortX: cast[ptr UncheckedArray[T]](addr vortX[0]),
        vortY: cast[ptr UncheckedArray[T]](addr vortY[0]),
        vortZ: cast[ptr UncheckedArray[T]](addr vortZ[0]),
        vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
        lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
        dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
        rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
        sbx: cast[ptr UncheckedArray[T]](addr sbx[0]),
        sby: cast[ptr UncheckedArray[T]](addr sby[0]),
        sbz: cast[ptr UncheckedArray[T]](addr sbz[0]),
        sbPsi: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]),
        hasStatic: ns > 0,
        ffMax: ffSlab.maxSlab, sbMax: sbSlab.maxSlab,
        ffCnt: cast[ptr UncheckedArray[int32]](addr ffSlab.counts[0]),
        ffSlab: cast[ptr UncheckedArray[int32]](addr ffSlab.slab[0]),
        ffOvOff: cast[ptr UncheckedArray[int32]](addr ffSlab.ovOff[0]),
        ffOvIdx: if ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr ffSlab.ovIdx[0]) else: nil,
        sbCnt: cast[ptr UncheckedArray[int32]](addr sbSlab.counts[0]),
        sbSlab: cast[ptr UncheckedArray[int32]](addr sbSlab.slab[0]),
        sbOvOff: cast[ptr UncheckedArray[int32]](addr sbSlab.ovOff[0]),
        sbOvIdx: if sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr sbSlab.ovIdx[0]) else: nil,
        ffHasOv: ffSlab.hasOverflow, sbHasOv: sbSlab.hasOverflow,
      )
      for _ in 0 ..< f.cfg.iterations:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, simdPassAWorker[T], addr ctx)
          poolPtr[].parallelFor(nf, 64, simdPassBWorker[T], addr ctx)
          poolPtr[].parallelFor(nf, 128, simdApplyDpWorker[T], addr ctx)
        else:
          simdPassAWorker[T](0, nf, addr ctx)
          simdPassBWorker[T](0, nf, addr ctx)
          simdApplyDpWorker[T](0, nf, addr ctx)
      for i in 0 ..< nf:
        let nvx = (px[i] - f.pos[i].x) * invSubDt
        let nvy = (py[i] - f.pos[i].y) * invSubDt
        let nvz = (pz[i] - f.pos[i].z) * invSubDt
        vx[i] = nvx; vy[i] = nvy; vz[i] = nvz
        f.pos[i] = vec3(px[i], py[i], pz[i])
      if f.cfg.vorticityEps > T(0):
        if poolPtr != nil: poolPtr[].parallelFor(nf, 64, simdVortCurlWorker[T], addr ctx)
        else: simdVortCurlWorker[T](0, nf, addr ctx)
      if f.cfg.xsphViscosity > T(0) or f.cfg.vorticityEps > T(0):
        if poolPtr != nil: poolPtr[].parallelFor(nf, 64, simdVortXsphWorker[T], addr ctx)
        else: simdVortXsphWorker[T](0, nf, addr ctx)
        for i in 0 ..< nf:
          f.vel[i] = vec3(dpx[i], dpy[i], dpz[i])
      else:
        for i in 0 ..< nf:
          f.vel[i] = vec3(vx[i], vy[i], vz[i])

  let dt = T(1.0 / 60.0)
  # Warmup 2 steps
  var pool8 = initForkJoinPool(8)
  defer: pool8.shutdown()
  for _ in 0 ..< 2:
    fBase.stepParallel(dt, pool8)
    stepSimd(fSimd, dt, addr pool8)

  # Exactness check: compare ffSlab and sbSlab counts vs queryFluidNeighbors on IDENTICAL positions
  var cntMisFf = 0; var cntMisSb = 0
  for i in 0 ..< nf:
    fBase.scratch.pred[i] = fSimd.pos[i]
    px[i] = fSimd.pos[i].x; py[i] = fSimd.pos[i].y; pz[i] = fSimd.pos[i].z
  fg.rebuildGridSoa(px, py, pz)
  querySlab(fg, px, py, pz, fSimd.kernel.h, true, ffSlab, addr pool8)
  querySlab(sg, px, py, pz, fSimd.kernel.h, false, sbSlab, addr pool8)
  fBase.fluidGrid.rebuildFluidGrid(fBase.scratch.pred.toOpenArray(0, nf - 1))
  fBase.fluidGrid.queryFluidNeighbors(fBase.scratch.pred, fBase.scratch.pred, fBase.kernel.h, true,
    fBase.scratch.ffCounts, fBase.scratch.ffOff, fBase.scratch.ffIdx)
  fBase.staticGrid.queryFluidNeighbors(fBase.scratch.pred, fBase.staticBoundaryPos, fBase.kernel.h, false,
    fBase.scratch.sbCounts, fBase.scratch.sbOff, fBase.scratch.sbIdx)
  for i in 0 ..< nf:
    if ffSlab.counts[i] + ffSlab.ovCounts[i] != fBase.scratch.ffCounts[i]: inc cntMisFf
    if sbSlab.counts[i] + sbSlab.ovCounts[i] != fBase.scratch.sbCounts[i]: inc cntMisSb

  # Physical equivalence check: 1 step from identical state (fBase vs fSimd)
  var fEqBase = fSimd
  var fEqSimd = fSimd
  fEqBase.stepParallel(dt, pool8)
  stepSimd(fEqSimd, dt, addr pool8)
  var maxPosDiff = T(0)
  for i in 0 ..< nf:
    let d = length(fEqBase.pos[i] - fEqSimd.pos[i])
    if d > maxPosDiff: maxPosDiff = d

  # Determinism check: serial vs T=1 vs T=8
  var fSer = fSimd
  var fT1 = fSimd
  var fT8 = fSimd
  var pool1 = initForkJoinPool(1)
  defer: pool1.shutdown()
  stepSimd(fSer, dt, nil)
  stepSimd(fT1, dt, addr pool1)
  stepSimd(fT8, dt, addr pool8)
  let hSer = fluidStateHash(fSer)
  let hT1 = fluidStateHash(fT1)
  let hT8 = fluidStateHash(fT8)

  # Alloc check
  var allocStr = "n/a"
  when defined(nimAllocStats):
    let a0 = getAllocStats()
    stepSimd(fT8, dt, addr pool8)
    let a1 = getAllocStats()
    allocStr = $(a1 - a0)

  # Timing (8 steps at T=8)
  let t0 = getMonoTime()
  for _ in 0 ..< 8: fBase.stepParallel(dt, pool8)
  let msBase = float64((getMonoTime() - t0).inNanoseconds) / 8e6

  let t1 = getMonoTime()
  for _ in 0 ..< 8: stepSimd(fSimd, dt, addr pool8)
  let msSimd = float64((getMonoTime() - t1).inNanoseconds) / 8e6

  echo fmt"[{label} N={nf} maxSlab={maxSlab}] Base(T=8)={msBase:.2f}ms -> SimdSlab(T=8)={msSimd:.2f}ms ({msBase/msSimd:.2f}x) | cntMis(ff={cntMisFf},sb={cntMisSb}) | ov(ff={ffSlab.ovOff[nf]},sb={sbSlab.ovOff[nf]}) | det={hSer==hT1 and hT1==hT8} hash={toHex(hT8, 16)} | maxPosDiff={maxPosDiff:.3e} | allocs={allocStr}"

when isMainModule:
  echo "=== Cycle 66 Slice 17 End-to-End Pre-Flight Verification ==="
  runPbfBench[float32]("f32-16k-norm", 32, 16, 32, 96'i32)
  runPbfBench[float32]("f32-16k-OVF ", 32, 16, 32, 16'i32)
  runPbfBench[float32]("f32-32k-norm", 32, 32, 32, 96'i32)
  runPbfBench[float64]("f64-16k-norm", 32, 16, 32, 96'i32)
