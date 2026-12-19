## Cycle 69 (Slot 1 — Build Slice 18 Research) Prototype:
##   Exp A: ContigSlab + Simd4 Unified 4-Paradigm Pass A/B (single-phase & multiphase)
##   Exp B: Multiphase 2:1 Oil-Water Interface Buoyancy & 10:1 Fluid-Rigid Momentum Conservation
##   Exp C: Unified 4-Paradigm Deterministic CFL Adaptive Substepping (Fast Solid Impact into Quiescent Fluid)
##   Exp D: Zero-Alloc Multiphase Morton Sort (-d:nimAllocStats) & Candidate 3 (SaWarmCache[T])

import std/[math, monotimes, times, strformat, strutils, algorithm]
import ../../src/nim_physics/math/[vec3, quat, mat3, transform, simd4, morton3d, inertia]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/[pool, radix_sort]
import ../../src/nim_physics/fluid/[kernels, boundary, pbf_solver]
import ../../src/nim_physics/dynamics/[spatial, articulation]
import ../../src/nim_physics/collision/[shapes, analytic]
import ../../src/nim_physics/soft/[soft_body, coupling]


# ==============================================================================
# Shared Helpers
# ==============================================================================

func hsum4[T: SomeFloat](v: Float4[T]): T {.inline.} =
  let a = unpack4(v)
  ((a[0] + a[1]) + a[2]) + a[3]

func duffOnb[T: SomeFloat](n: Vec3[T]): (Vec3[T], Vec3[T]) {.inline.} =
  let s = if n.z >= T(0): T(1) else: T(-1)
  let a = -T(1) / (s + n.z)
  let b = n.x * n.y * a
  let t1 = vec3(T(1) + s * n.x * n.x * a, s * b, -s * n.x)
  let t2 = vec3(b, s + n.y * n.y * a, -n.y)
  (t1, t2)

func hashSeqVec3[T: SomeFloat](s: openArray[Vec3[T]]): uint64 =
  var h = initStateHasher()
  for v in s:
    h.update(v)
  h.finish()

# ==============================================================================
# EXP A: ContigSlab + Simd4 Unified 4-Paradigm Pass A/B (Multiphase-ready)
# ==============================================================================

type
  MpRigidMini[T: SomeFloat] = object
    pos: Vec3[T]
    invMass: T
    invI: Mat3[T]
    isDyn: bool

  MpDynBoundary[T: SomeFloat] = object
    pos: seq[Vec3[T]]
    px, py, pz: seq[T]
    vB: seq[T]       # Phase-independent boundary volume V_b = psi_b / rho0_ref
    owner: seq[int32] # rigid index for this benchmark

  UnifiedCsrACtx[T: SomeFloat] = object
    n: int
    v0, wSelf, alphaTilde, relaxEps: T
    kernel: FluidKernel[T]
    pred: ptr UncheckedArray[Vec3[T]]
    invM: ptr UncheckedArray[T]
    lam, dLam: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbVB: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbVB: ptr UncheckedArray[T]
    dbOwner: ptr UncheckedArray[int32]
    rigids: ptr UncheckedArray[MpRigidMini[T]]

  UnifiedCsrBCtx[T: SomeFloat] = object
    n: int
    v0, omega: T
    kernel: FluidKernel[T]
    pred, dp: ptr UncheckedArray[Vec3[T]]
    invM, dLam: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbVB: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbVB: ptr UncheckedArray[T]

proc unifiedCsrAWorker[T: SomeFloat](startIdx, endIdx: int; raw: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedCsrACtx[T]](raw)
  let h2 = c.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = c.pred[i]
    var vol = c.v0 * c.wSelf
    var gx = T(0); var gy = T(0); var gz = T(0)
    var sumWGradSq = T(0)

    let fs = c.ffOff[i]; let fe = c.ffOff[i + 1]
    for e in fs ..< fe:
      let j = c.ffIdx[e]
      let diff = xi - c.pred[j]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let r = sqrt(r2)
        vol += c.v0 * evalW(c.kernel, r)
        let g = evalGradW(c.kernel, diff, r) * c.v0
        gx += g.x; gy += g.y; gz += g.z
        sumWGradSq += c.invM[j] * lengthSq(g)

    let ss = c.sbOff[i]; let se = c.sbOff[i + 1]
    for e in ss ..< se:
      let b = c.sbIdx[e]
      let diff = xi - c.sbPos[b]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let r = sqrt(r2)
        let vb = c.sbVB[b]
        vol += vb * evalW(c.kernel, r)
        let g = evalGradW(c.kernel, diff, r) * vb
        gx += g.x; gy += g.y; gz += g.z

    var rIds: array[8, int32]
    var rG: array[8, Vec3[T]]
    var rTau: array[8, Vec3[T]]
    var rCnt = 0
    let ds = c.dbOff[i]; let de = c.dbOff[i + 1]
    for e in ds ..< de:
      let b = c.dbIdx[e]
      let xb = c.dbPos[b]
      let diff = xi - xb
      let r2 = lengthSq(diff)
      if r2 < h2:
        let r = sqrt(r2)
        let vb = c.dbVB[b]
        vol += vb * evalW(c.kernel, r)
        let g = evalGradW(c.kernel, diff, r) * vb
        gx += g.x; gy += g.y; gz += g.z
        let own = c.dbOwner[b]
        let rv = c.rigids[own]
        if rv.isDyn:
          let tau = cross(xb - rv.pos, g)
          var found = -1
          for k in 0 ..< rCnt:
            if rIds[k] == own: found = k; break
          if found >= 0:
            rG[found] = rG[found] + g; rTau[found] = rTau[found] + tau
          elif rCnt < 8:
            rIds[rCnt] = own; rG[rCnt] = g; rTau[rCnt] = tau; inc rCnt

    let cVal = vol - T(1)
    if cVal <= T(0):
      c.dLam[i] = T(0)
      continue
    var sTot = c.invM[i] * (gx * gx + gy * gy + gz * gz) + sumWGradSq
    for k in 0 ..< rCnt:
      let rv = c.rigids[rIds[k]]
      sTot += rv.invMass * lengthSq(rG[k]) + dot(rTau[k], rv.invI * rTau[k])
    let dl = -(cVal + c.alphaTilde * c.lam[i]) / (sTot + c.alphaTilde + c.relaxEps)
    c.dLam[i] = dl
    c.lam[i] = c.lam[i] + dl

proc unifiedCsrBWorker[T: SomeFloat](startIdx, endIdx: int; raw: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedCsrBCtx[T]](raw)
  let h2 = c.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = c.pred[i]
    let dli = c.dLam[i]
    var dp = zeroVec3[T]()
    let fs = c.ffOff[i]; let fe = c.ffOff[i + 1]
    for e in fs ..< fe:
      let j = c.ffIdx[e]
      let dlSum = dli + c.dLam[j]
      if dlSum != T(0):
        let diff = xi - c.pred[j]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let g = evalGradW(c.kernel, diff, sqrt(r2)) * c.v0
          dp = dp + g * (c.invM[i] * dlSum)
    if dli != T(0):
      let ss = c.sbOff[i]; let se = c.sbOff[i + 1]
      for e in ss ..< se:
        let b = c.sbIdx[e]
        let diff = xi - c.sbPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2:
          dp = dp + evalGradW(c.kernel, diff, sqrt(r2)) * (c.sbVB[b] * c.invM[i] * dli)
      let ds = c.dbOff[i]; let de = c.dbOff[i + 1]
      for e in ds ..< de:
        let b = c.dbIdx[e]
        let diff = xi - c.dbPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2:
          dp = dp + evalGradW(c.kernel, diff, sqrt(r2)) * (c.dbVB[b] * c.invM[i] * dli)
    c.dp[i] = dp * c.omega

# --- Slab + Fused r-cancelled Wendland C2 Simd4 Unified Pass A & B ---

type
  UnifiedSlabACtx[T: SomeFloat] = object
    n: int
    v0, wSelf, alphaTilde, relaxEps: T
    h, h2, invH, wcW, wcGrad: T
    px, py, pz: ptr UncheckedArray[T]
    invM, lam, dLam: ptr UncheckedArray[T]
    ffMaxSlab, sbMaxSlab, dbMaxSlab: int32
    ffCounts, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    sbCounts, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    dbCounts, dbSlab, dbOvOff, dbOvIdx: ptr UncheckedArray[int32]
    ffHasOv, sbHasOv, dbHasOv: bool
    sbX, sbY, sbZ, sbVB: ptr UncheckedArray[T]
    dbX, dbY, dbZ, dbVB: ptr UncheckedArray[T]
    dbOwner: ptr UncheckedArray[int32]
    rigids: ptr UncheckedArray[MpRigidMini[T]]

  UnifiedSlabBCtx[T: SomeFloat] = object
    n: int
    v0, omega: T
    h, h2, invH, wcGrad: T
    px, py, pz, invM, dLam: ptr UncheckedArray[T]
    dp: ptr UncheckedArray[Vec3[T]]
    ffMaxSlab, sbMaxSlab, dbMaxSlab: int32
    ffCounts, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    sbCounts, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    dbCounts, dbSlab, dbOvOff, dbOvIdx: ptr UncheckedArray[int32]
    ffHasOv, sbHasOv, dbHasOv: bool
    sbX, sbY, sbZ, sbVB: ptr UncheckedArray[T]
    dbX, dbY, dbZ, dbVB: ptr UncheckedArray[T]

proc unifiedSlabAWorker[T: SomeFloat](startIdx, endIdx: int; raw: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedSlabACtx[T]](raw)
  let h2v = splat4(c.h2)
  let invHv = splat4(c.invH)
  let oneV = splat4(T(1))
  let fourV = splat4(T(4))
  let wcWv = splat4(c.wcW)
  let wcGv = splat4(c.wcGrad)
  let v0v = splat4(c.v0)
  let epsR2 = when T is float32: T(1e-12) else: T(1e-24)
  let epsR2v = splat4(epsR2)

  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let xiv = splat4(xi); let yiv = splat4(yi); let ziv = splat4(zi)

    var volV = splat4(T(0))
    var gxV = splat4(T(0)); var gyV = splat4(T(0)); var gzV = splat4(T(0))
    var sumWGradSqV = splat4(T(0))

    # 1. Fluid-Fluid 4-wide Simd4 over ContigSlab
    let ffBase = i * int(c.ffMaxSlab)
    let ffCnt = int(c.ffCounts[i])
    var k = 0
    while k + 4 <= ffCnt:
      let j0 = c.ffSlab[ffBase + k]; let j1 = c.ffSlab[ffBase + k + 1]
      let j2 = c.ffSlab[ffBase + k + 2]; let j3 = c.ffSlab[ffBase + k + 3]
      let dx = xiv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let dy = yiv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let dz = ziv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r2 = dx * dx + dy * dy + dz * dz
      let mIn = cmpLt4(r2, h2v)
      let r = sqrt4(r2)
      let q = r * invHv
      let omq = oneV - q
      let omq2 = omq * omq
      let omq3 = omq2 * omq
      let omq4 = omq2 * omq2
      let wVal = maskZero4(mIn, wcWv * omq4 * (oneV + fourV * q))
      volV = volV + v0v * wVal
      # r-cancelled Wendland C2 gradient: gradW = (wcGrad * (1-q)^3) * diff
      let mGrad = and4(mIn, cmpGt4(r2, epsR2v))
      let gCoef = maskZero4(mGrad, wcGv * omq3 * v0v)
      let gx = gCoef * dx; let gy = gCoef * dy; let gz = gCoef * dz
      gxV = gxV + gx; gyV = gyV + gy; gzV = gzV + gz
      let imJ = set4(c.invM[j0], c.invM[j1], c.invM[j2], c.invM[j3])
      sumWGradSqV = sumWGradSqV + imJ * (gx * gx + gy * gy + gz * gz)
      k += 4

    var vol = c.v0 * c.wSelf + hsum4(volV)
    var gxS = hsum4(gxV); var gyS = hsum4(gyV); var gzS = hsum4(gzV)
    var sumWGradSq = hsum4(sumWGradSqV)

    # Scalar tail + overflow for FF
    template accumFFScalar(jIdx: int32) =
      let j = jIdx
      let dx = xi - c.px[j]; let dy = yi - c.py[j]; let dz = zi - c.pz[j]
      let r2 = dx * dx + dy * dy + dz * dz
      if r2 < c.h2:
        let q = sqrt(r2) * c.invH
        let omq = T(1) - q
        let omq2 = omq * omq
        vol += c.v0 * c.wcW * omq2 * omq2 * (T(1) + T(4) * q)
        if r2 > epsR2:
          let gc = c.wcGrad * omq2 * omq * c.v0
          let gx = gc * dx; let gy = gc * dy; let gz = gc * dz
          gxS += gx; gyS += gy; gzS += gz
          sumWGradSq += c.invM[j] * (gx * gx + gy * gy + gz * gz)

    while k < ffCnt:
      accumFFScalar(c.ffSlab[ffBase + k]); inc k
    if c.ffHasOv:
      for e in c.ffOvOff[i] ..< c.ffOvOff[i + 1]:
        accumFFScalar(c.ffOvIdx[e])

    # 2. Static Boundaries 4-wide Simd4 over ContigSlab
    let sbBase = i * int(c.sbMaxSlab)
    let sbCnt = int(c.sbCounts[i])
    if sbCnt > 0:
      var sbVolV = splat4(T(0))
      var sbgxV = splat4(T(0)); var sbgyV = splat4(T(0)); var sbgzV = splat4(T(0))
      var ks = 0
      while ks + 4 <= sbCnt:
        let b0 = c.sbSlab[sbBase + ks]; let b1 = c.sbSlab[sbBase + ks + 1]
        let b2 = c.sbSlab[sbBase + ks + 2]; let b3 = c.sbSlab[sbBase + ks + 3]
        let dx = xiv - set4(c.sbX[b0], c.sbX[b1], c.sbX[b2], c.sbX[b3])
        let dy = yiv - set4(c.sbY[b0], c.sbY[b1], c.sbY[b2], c.sbY[b3])
        let dz = ziv - set4(c.sbZ[b0], c.sbZ[b1], c.sbZ[b2], c.sbZ[b3])
        let r2 = dx * dx + dy * dy + dz * dz
        let mIn = cmpLt4(r2, h2v)
        let q = sqrt4(r2) * invHv
        let omq = oneV - q
        let omq2 = omq * omq
        let vbV = set4(c.sbVB[b0], c.sbVB[b1], c.sbVB[b2], c.sbVB[b3])
        sbVolV = sbVolV + maskZero4(mIn, vbV * wcWv * omq2 * omq2 * (oneV + fourV * q))
        let mGrad = and4(mIn, cmpGt4(r2, epsR2v))
        let gc = maskZero4(mGrad, wcGv * omq2 * omq * vbV)
        sbgxV = sbgxV + gc * dx; sbgyV = sbgyV + gc * dy; sbgzV = sbgzV + gc * dz
        ks += 4
      vol += hsum4(sbVolV)
      gxS += hsum4(sbgxV); gyS += hsum4(sbgyV); gzS += hsum4(sbgzV)
      template accumSBScalar(bIdx: int32) =
        let b = bIdx
        let dx = xi - c.sbX[b]; let dy = yi - c.sbY[b]; let dz = zi - c.sbZ[b]
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 < c.h2:
          let q = sqrt(r2) * c.invH
          let omq = T(1) - q
          let omq2 = omq * omq
          let vb = c.sbVB[b]
          vol += vb * c.wcW * omq2 * omq2 * (T(1) + T(4) * q)
          if r2 > epsR2:
            let gc = c.wcGrad * omq2 * omq * vb
            gxS += gc * dx; gyS += gc * dy; gzS += gc * dz
      while ks < sbCnt:
        accumSBScalar(c.sbSlab[sbBase + ks]); inc ks
      if c.sbHasOv:
        for e in c.sbOvOff[i] ..< c.sbOvOff[i + 1]:
          accumSBScalar(c.sbOvIdx[e])

    # 3. Dynamic Solid Boundaries over ContigSlab (sparse: most fluid particles have dbCnt == 0!)
    var rIds: array[8, int32]
    var rG: array[8, Vec3[T]]
    var rTau: array[8, Vec3[T]]
    var rCnt = 0
    let dbCnt = int(c.dbCounts[i])
    if dbCnt > 0:
      let dbBase = i * int(c.dbMaxSlab)
      template accumDB(bIdx: int32) =
        let b = bIdx
        let xbx = c.dbX[b]; let xby = c.dbY[b]; let xbz = c.dbZ[b]
        let dx = xi - xbx; let dy = yi - xby; let dz = zi - xbz
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 < c.h2:
          let q = sqrt(r2) * c.invH
          let omq = T(1) - q
          let omq2 = omq * omq
          let vb = c.dbVB[b]
          vol += vb * c.wcW * omq2 * omq2 * (T(1) + T(4) * q)
          if r2 > epsR2:
            let gc = c.wcGrad * omq2 * omq * vb
            let g = vec3(gc * dx, gc * dy, gc * dz)
            gxS += g.x; gyS += g.y; gzS += g.z
            let own = c.dbOwner[b]
            let rv = c.rigids[own]
            if rv.isDyn:
              let tau = cross(vec3(xbx, xby, xbz) - rv.pos, g)
              var found = -1
              for kk in 0 ..< rCnt:
                if rIds[kk] == own: found = kk; break
              if found >= 0:
                rG[found] = rG[found] + g; rTau[found] = rTau[found] + tau
              elif rCnt < 8:
                rIds[rCnt] = own; rG[rCnt] = g; rTau[rCnt] = tau; inc rCnt
      for kd in 0 ..< dbCnt:
        accumDB(c.dbSlab[dbBase + kd])
      if c.dbHasOv:
        for e in c.dbOvOff[i] ..< c.dbOvOff[i + 1]:
          accumDB(c.dbOvIdx[e])

    let cVal = vol - T(1)
    if cVal <= T(0):
      c.dLam[i] = T(0)
      continue
    var sTot = c.invM[i] * (gxS * gxS + gyS * gyS + gzS * gzS) + sumWGradSq
    for kr in 0 ..< rCnt:
      let rv = c.rigids[rIds[kr]]
      sTot += rv.invMass * lengthSq(rG[kr]) + dot(rTau[kr], rv.invI * rTau[kr])
    let dl = -(cVal + c.alphaTilde * c.lam[i]) / (sTot + c.alphaTilde + c.relaxEps)
    c.dLam[i] = dl
    c.lam[i] = c.lam[i] + dl

proc unifiedSlabBWorker[T: SomeFloat](startIdx, endIdx: int; raw: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedSlabBCtx[T]](raw)
  let h2v = splat4(c.h2)
  let invHv = splat4(c.invH)
  let oneV = splat4(T(1))
  let wcGv = splat4(c.wcGrad)
  let v0v = splat4(c.v0)
  let epsR2 = when T is float32: T(1e-12) else: T(1e-24)
  let epsR2v = splat4(epsR2)

  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let dli = c.dLam[i]
    let imi = c.invM[i]
    let xiv = splat4(xi); let yiv = splat4(yi); let ziv = splat4(zi)
    let dliv = splat4(dli)

    var dpxV = splat4(T(0)); var dpyV = splat4(T(0)); var dpzV = splat4(T(0))
    let ffBase = i * int(c.ffMaxSlab)
    let ffCnt = int(c.ffCounts[i])
    var k = 0
    while k + 4 <= ffCnt:
      let j0 = c.ffSlab[ffBase + k]; let j1 = c.ffSlab[ffBase + k + 1]
      let j2 = c.ffSlab[ffBase + k + 2]; let j3 = c.ffSlab[ffBase + k + 3]
      let dx = xiv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let dy = yiv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let dz = ziv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r2 = dx * dx + dy * dy + dz * dz
      let mGrad = and4(cmpLt4(r2, h2v), cmpGt4(r2, epsR2v))
      let q = sqrt4(r2) * invHv
      let omq = oneV - q
      let omq3 = omq * omq * omq
      let dlSum = dliv + set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3])
      let coef = maskZero4(mGrad, wcGv * omq3 * v0v * dlSum)
      dpxV = dpxV + coef * dx; dpyV = dpyV + coef * dy; dpzV = dpzV + coef * dz
      k += 4

    var dpx = hsum4(dpxV); var dpy = hsum4(dpyV); var dpz = hsum4(dpzV)
    template accumFFBScalar(jIdx: int32) =
      let j = jIdx
      let dlSum = dli + c.dLam[j]
      if dlSum != T(0):
        let dx = xi - c.px[j]; let dy = yi - c.py[j]; let dz = zi - c.pz[j]
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 < c.h2 and r2 > epsR2:
          let q = sqrt(r2) * c.invH
          let omq = T(1) - q
          let coef = c.wcGrad * omq * omq * omq * c.v0 * dlSum
          dpx += coef * dx; dpy += coef * dy; dpz += coef * dz
    while k < ffCnt:
      accumFFBScalar(c.ffSlab[ffBase + k]); inc k
    if c.ffHasOv:
      for e in c.ffOvOff[i] ..< c.ffOvOff[i + 1]:
        accumFFBScalar(c.ffOvIdx[e])

    if dli != T(0):
      let sbCnt = int(c.sbCounts[i])
      if sbCnt > 0:
        let sbBase = i * int(c.sbMaxSlab)
        var sxV = splat4(T(0)); var syV = splat4(T(0)); var szV = splat4(T(0))
        var ks = 0
        while ks + 4 <= sbCnt:
          let b0 = c.sbSlab[sbBase + ks]; let b1 = c.sbSlab[sbBase + ks + 1]
          let b2 = c.sbSlab[sbBase + ks + 2]; let b3 = c.sbSlab[sbBase + ks + 3]
          let dx = xiv - set4(c.sbX[b0], c.sbX[b1], c.sbX[b2], c.sbX[b3])
          let dy = yiv - set4(c.sbY[b0], c.sbY[b1], c.sbY[b2], c.sbY[b3])
          let dz = ziv - set4(c.sbZ[b0], c.sbZ[b1], c.sbZ[b2], c.sbZ[b3])
          let r2 = dx * dx + dy * dy + dz * dz
          let mGrad = and4(cmpLt4(r2, h2v), cmpGt4(r2, epsR2v))
          let q = sqrt4(r2) * invHv
          let omq = oneV - q
          let vbV = set4(c.sbVB[b0], c.sbVB[b1], c.sbVB[b2], c.sbVB[b3])
          let coef = maskZero4(mGrad, wcGv * omq * omq * omq * vbV * dliv)
          sxV = sxV + coef * dx; syV = syV + coef * dy; szV = szV + coef * dz
          ks += 4
        dpx += hsum4(sxV); dpy += hsum4(syV); dpz += hsum4(szV)
        template accumSBBScalar(bIdx: int32) =
          let b = bIdx
          let dx = xi - c.sbX[b]; let dy = yi - c.sbY[b]; let dz = zi - c.sbZ[b]
          let r2 = dx * dx + dy * dy + dz * dz
          if r2 < c.h2 and r2 > epsR2:
            let q = sqrt(r2) * c.invH
            let omq = T(1) - q
            let coef = c.wcGrad * omq * omq * omq * c.sbVB[b] * dli
            dpx += coef * dx; dpy += coef * dy; dpz += coef * dz
        while ks < sbCnt:
          accumSBBScalar(c.sbSlab[sbBase + ks]); inc ks
        if c.sbHasOv:
          for e in c.sbOvOff[i] ..< c.sbOvOff[i + 1]:
            accumSBBScalar(c.sbOvIdx[e])

      let dbCnt = int(c.dbCounts[i])
      if dbCnt > 0:
        let dbBase = i * int(c.dbMaxSlab)
        template accumDBB(bIdx: int32) =
          let b = bIdx
          let dx = xi - c.dbX[b]; let dy = yi - c.dbY[b]; let dz = zi - c.dbZ[b]
          let r2 = dx * dx + dy * dy + dz * dz
          if r2 < c.h2 and r2 > epsR2:
            let q = sqrt(r2) * c.invH
            let omq = T(1) - q
            let coef = c.wcGrad * omq * omq * omq * c.dbVB[b] * dli
            dpx += coef * dx; dpy += coef * dy; dpz += coef * dz
        for kd in 0 ..< dbCnt:
          accumDBB(c.dbSlab[dbBase + kd])
        if c.dbHasOv:
          for e in c.dbOvOff[i] ..< c.dbOvOff[i + 1]:
            accumDBB(c.dbOvIdx[e])

    let s = imi * c.omega
    c.dp[i] = vec3(dpx * s, dpy * s, dpz * s)

proc runExpA[T: SomeFloat](label: string; nx, ny, nz: int) =
  let dx = T(0.05)
  let h = T(2.0) * dx
  let kern = initFluidKernel[T](h, fkWendlandC2)
  let v0 = dx * dx * dx
  let rho0Ref = T(1000)

  # Build fluid block (bottom half water=1000, top half oil=500)
  var pred = newSeqOfCap[Vec3[T]](nx * ny * nz)
  var invM = newSeqOfCap[T](nx * ny * nz)
  for iz in 0 ..< nz:
    for iy in 0 ..< ny:
      for ix in 0 ..< nx:
        # Slight compression so C_i > 0 everywhere
        let x = T(ix) * dx * T(0.96) + T(0.06)
        let y = T(iy) * dx * T(0.96) + T(0.06)
        let z = T(iz) * dx * T(0.96) + T(0.06)
        pred.add(vec3(x, y, z))
        let rho = if iy < ny div 2: T(1000) else: T(500)
        invM.add(T(1) / (rho * v0))
  let nf = pred.len

  # Static floor boundary
  var sbPos: seq[Vec3[T]] = @[]
  for iz in -1 .. nz:
    for ix in -1 .. nx:
      sbPos.add(vec3(T(ix) * dx + T(0.05), T(0.0), T(iz) * dx + T(0.05)))
  let sbPsi = computeAkinciPsi(sbPos, kern, rho0Ref)
  var sbVB = newSeq[T](sbPos.len)
  var sbX = newSeq[T](sbPos.len); var sbY = newSeq[T](sbPos.len); var sbZ = newSeq[T](sbPos.len)
  for i in 0 ..< sbPos.len:
    sbVB[i] = sbPsi[i] / rho0Ref
    sbX[i] = sbPos[i].x; sbY[i] = sbPos[i].y; sbZ[i] = sbPos[i].z

  # 4 submerged dynamic rigid spheres
  var rigids: seq[MpRigidMini[T]] = @[]
  var dbPos: seq[Vec3[T]] = @[]
  var dbOwner: seq[int32] = @[]
  let rad = T(0.12)
  let sphPts = sampleSphereBoundary(rad, dx)
  for rIdx in 0 ..< 4:
    let cx = T(0.25) + T(rIdx mod 2) * T(0.35)
    let cy = T(0.25) + T(rIdx div 2) * T(0.30)
    let cz = T(0.35)
    let cPos = vec3(cx, cy, cz)
    let massR = T(750) * (T(4.0 / 3.0) * T(PI) * rad * rad * rad)
    let iVal = T(0.4) * massR * rad * rad
    rigids.add(MpRigidMini[T](pos: cPos, invMass: T(1) / massR, invI: mat3FromColumns(vec3(T(1)/iVal, T(0), T(0)), vec3(T(0), T(1)/iVal, T(0)), vec3(T(0), T(0), T(1))/iVal), isDyn: true))
    for lp in sphPts:
      dbPos.add(cPos + lp)
      dbOwner.add(int32(rIdx))
  let dbPsi = computeAkinciPsi(dbPos, kern, rho0Ref)
  var dbVB = newSeq[T](dbPos.len)
  var dbX = newSeq[T](dbPos.len); var dbY = newSeq[T](dbPos.len); var dbZ = newSeq[T](dbPos.len)
  for i in 0 ..< dbPos.len:
    dbVB[i] = dbPsi[i] / rho0Ref
    dbX[i] = dbPos[i].x; dbY[i] = dbPos[i].y; dbZ[i] = dbPos[i].z

  var fGrid = initFluidHashGrid[T](h, nf)
  var sGrid = initFluidHashGrid[T](h, sbPos.len)
  var dGrid = initFluidHashGrid[T](h, dbPos.len)
  rebuildFluidGrid(fGrid, pred)
  rebuildFluidGrid(sGrid, sbPos)
  rebuildFluidGrid(dGrid, dbPos)

  var px = newSeq[T](nf); var py = newSeq[T](nf); var pz = newSeq[T](nf)
  for i in 0 ..< nf:
    px[i] = pred[i].x; py[i] = pred[i].y; pz[i] = pred[i].z
  rebuildFluidGridSoa(fGrid, px, py, pz)
  rebuildFluidGridSoa(sGrid, sbX, sbY, sbZ)
  rebuildFluidGridSoa(dGrid, dbX, dbY, dbZ)

  let wcW = T(21) / (T(2) * T(PI) * h * h * h)
  let wcGrad = -T(210) / (T(2) * T(PI) * h * h * h * h * h)

  proc benchMode(useSlab: bool; nThreads: int): (float64, uint64) =
    var pool = initForkJoinPool(nThreads)
    defer: pool.shutdown()
    var lam = newSeq[T](nf); var dLam = newSeq[T](nf); var dp = newSeq[Vec3[T]](nf)
    var ffC, ffO, ffI, sbC, sbO, sbI, dbC, dbO, dbI: seq[int32]
    var ffS, sbS, dbS: FluidSlabNeighbors
    ffS.reserveSlab(nf, 96'i32); sbS.reserveSlab(nf, 48'i32); dbS.reserveSlab(nf, 48'i32)

    # Warmup
    if useSlab:
      queryFluidNeighborsSlabParallel(fGrid, px, py, pz, h, true, ffS, pool)
      queryFluidNeighborsSlabParallel(sGrid, px, py, pz, h, false, sbS, pool)
      queryFluidNeighborsSlabParallel(dGrid, px, py, pz, h, false, dbS, pool)
    else:
      queryFluidNeighborsParallel(fGrid, pred, pred, h, true, ffC, ffO, ffI, pool)
      queryFluidNeighborsParallel(sGrid, pred, sbPos, h, false, sbC, sbO, sbI, pool)
      queryFluidNeighborsParallel(dGrid, pred, dbPos, h, false, dbC, dbO, dbI, pool)

    for i in 0 ..< nf: lam[i] = T(0); dLam[i] = T(0)
    let t0 = getMonoTime()
    if useSlab:
      queryFluidNeighborsSlabParallel(fGrid, px, py, pz, h, true, ffS, pool)
      queryFluidNeighborsSlabParallel(sGrid, px, py, pz, h, false, sbS, pool)
      queryFluidNeighborsSlabParallel(dGrid, px, py, pz, h, false, dbS, pool)
      var ctxA = UnifiedSlabACtx[T](
        n: nf, v0: v0, wSelf: kern.wZero, alphaTilde: T(0), relaxEps: T(1e-6),
        h: h, h2: h * h, invH: T(1) / h, wcW: wcW, wcGrad: wcGrad,
        px: cast[ptr UncheckedArray[T]](addr px[0]),
        py: cast[ptr UncheckedArray[T]](addr py[0]),
        pz: cast[ptr UncheckedArray[T]](addr pz[0]),
        invM: cast[ptr UncheckedArray[T]](addr invM[0]),
        lam: cast[ptr UncheckedArray[T]](addr lam[0]),
        dLam: cast[ptr UncheckedArray[T]](addr dLam[0]),
        ffMaxSlab: ffS.maxSlab, sbMaxSlab: sbS.maxSlab, dbMaxSlab: dbS.maxSlab,
        ffCounts: cast[ptr UncheckedArray[int32]](addr ffS.counts[0]),
        ffSlab: cast[ptr UncheckedArray[int32]](addr ffS.slab[0]),
        ffOvOff: cast[ptr UncheckedArray[int32]](addr ffS.ovOff[0]),
        ffOvIdx: if ffS.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr ffS.ovIdx[0]) else: nil,
        sbCounts: cast[ptr UncheckedArray[int32]](addr sbS.counts[0]),
        sbSlab: cast[ptr UncheckedArray[int32]](addr sbS.slab[0]),
        sbOvOff: cast[ptr UncheckedArray[int32]](addr sbS.ovOff[0]),
        sbOvIdx: if sbS.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr sbS.ovIdx[0]) else: nil,
        dbCounts: cast[ptr UncheckedArray[int32]](addr dbS.counts[0]),
        dbSlab: cast[ptr UncheckedArray[int32]](addr dbS.slab[0]),
        dbOvOff: cast[ptr UncheckedArray[int32]](addr dbS.ovOff[0]),
        dbOvIdx: if dbS.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr dbS.ovIdx[0]) else: nil,
        ffHasOv: ffS.hasOverflow, sbHasOv: sbS.hasOverflow, dbHasOv: dbS.hasOverflow,
        sbX: cast[ptr UncheckedArray[T]](addr sbX[0]),
        sbY: cast[ptr UncheckedArray[T]](addr sbY[0]),
        sbZ: cast[ptr UncheckedArray[T]](addr sbZ[0]),
        sbVB: cast[ptr UncheckedArray[T]](addr sbVB[0]),
        dbX: cast[ptr UncheckedArray[T]](addr dbX[0]),
        dbY: cast[ptr UncheckedArray[T]](addr dbY[0]),
        dbZ: cast[ptr UncheckedArray[T]](addr dbZ[0]),
        dbVB: cast[ptr UncheckedArray[T]](addr dbVB[0]),
        dbOwner: cast[ptr UncheckedArray[int32]](addr dbOwner[0]),
        rigids: cast[ptr UncheckedArray[MpRigidMini[T]]](addr rigids[0]),
      )
      var ctxB = UnifiedSlabBCtx[T](
        n: nf, v0: v0, omega: T(0.5),
        h: h, h2: h * h, invH: T(1) / h, wcGrad: wcGrad,
        px: ctxA.px, py: ctxA.py, pz: ctxA.pz, invM: ctxA.invM, dLam: ctxA.dLam,
        dp: cast[ptr UncheckedArray[Vec3[T]]](addr dp[0]),
        ffMaxSlab: ffS.maxSlab, sbMaxSlab: sbS.maxSlab, dbMaxSlab: dbS.maxSlab,
        ffCounts: ctxA.ffCounts, ffSlab: ctxA.ffSlab, ffOvOff: ctxA.ffOvOff, ffOvIdx: ctxA.ffOvIdx,
        sbCounts: ctxA.sbCounts, sbSlab: ctxA.sbSlab, sbOvOff: ctxA.sbOvOff, sbOvIdx: ctxA.sbOvIdx,
        dbCounts: ctxA.dbCounts, dbSlab: ctxA.dbSlab, dbOvOff: ctxA.dbOvOff, dbOvIdx: ctxA.dbOvIdx,
        ffHasOv: ffS.hasOverflow, sbHasOv: sbS.hasOverflow, dbHasOv: dbS.hasOverflow,
        sbX: ctxA.sbX, sbY: ctxA.sbY, sbZ: ctxA.sbZ, sbVB: ctxA.sbVB,
        dbX: ctxA.dbX, dbY: ctxA.dbY, dbZ: ctxA.dbZ, dbVB: ctxA.dbVB,
      )
      for _ in 0 ..< 6:
        pool.parallelFor(nf, 64, unifiedSlabAWorker[T], addr ctxA)
        pool.parallelFor(nf, 64, unifiedSlabBWorker[T], addr ctxB)
    else:
      queryFluidNeighborsParallel(fGrid, pred, pred, h, true, ffC, ffO, ffI, pool)
      queryFluidNeighborsParallel(sGrid, pred, sbPos, h, false, sbC, sbO, sbI, pool)
      queryFluidNeighborsParallel(dGrid, pred, dbPos, h, false, dbC, dbO, dbI, pool)
      var ctxA = UnifiedCsrACtx[T](
        n: nf, v0: v0, wSelf: kern.wZero, alphaTilde: T(0), relaxEps: T(1e-6), kernel: kern,
        pred: cast[ptr UncheckedArray[Vec3[T]]](addr pred[0]),
        invM: cast[ptr UncheckedArray[T]](addr invM[0]),
        lam: cast[ptr UncheckedArray[T]](addr lam[0]),
        dLam: cast[ptr UncheckedArray[T]](addr dLam[0]),
        ffOff: cast[ptr UncheckedArray[int32]](addr ffO[0]),
        ffIdx: cast[ptr UncheckedArray[int32]](addr ffI[0]),
        sbOff: cast[ptr UncheckedArray[int32]](addr sbO[0]),
        sbIdx: cast[ptr UncheckedArray[int32]](addr sbI[0]),
        dbOff: cast[ptr UncheckedArray[int32]](addr dbO[0]),
        dbIdx: cast[ptr UncheckedArray[int32]](addr dbI[0]),
        sbPos: cast[ptr UncheckedArray[Vec3[T]]](addr sbPos[0]),
        sbVB: cast[ptr UncheckedArray[T]](addr sbVB[0]),
        dbPos: cast[ptr UncheckedArray[Vec3[T]]](addr dbPos[0]),
        dbVB: cast[ptr UncheckedArray[T]](addr dbVB[0]),
        dbOwner: cast[ptr UncheckedArray[int32]](addr dbOwner[0]),
        rigids: cast[ptr UncheckedArray[MpRigidMini[T]]](addr rigids[0]),
      )
      var ctxB = UnifiedCsrBCtx[T](
        n: nf, v0: v0, omega: T(0.5), kernel: kern,
        pred: ctxA.pred, dp: cast[ptr UncheckedArray[Vec3[T]]](addr dp[0]),
        invM: ctxA.invM, dLam: ctxA.dLam,
        ffOff: ctxA.ffOff, ffIdx: ctxA.ffIdx, sbOff: ctxA.sbOff, sbIdx: ctxA.sbIdx,
        dbOff: ctxA.dbOff, dbIdx: ctxA.dbIdx,
        sbPos: ctxA.sbPos, sbVB: ctxA.sbVB, dbPos: ctxA.dbPos, dbVB: ctxA.dbVB,
      )
      for _ in 0 ..< 6:
        pool.parallelFor(nf, 64, unifiedCsrAWorker[T], addr ctxA)
        pool.parallelFor(nf, 64, unifiedCsrBWorker[T], addr ctxB)
    let dtMs = float64(inNanoseconds(getMonoTime() - t0)) * 1e-6
    (dtMs, hashSeqVec3(dp))

  let (csrT1, hCsr1) = benchMode(false, 1)
  let (csrT8, hCsr8) = benchMode(false, 8)
  let (slabT1, hSlab1) = benchMode(true, 1)
  let (slabT8, hSlab8) = benchMode(true, 8)
  echo fmt"[Exp A {label} N={nf} db={dbPos.len}] CSR T1={csrT1:.2f}ms T8={csrT8:.2f}ms | Slab+Simd4 T1={slabT1:.2f}ms T8={slabT8:.2f}ms | Speedup T1={csrT1/slabT1:.2f}x T8={csrT8/slabT8:.2f}x | Det(Slab T1==T8)={hSlab1 == hSlab8} hash={toHex(hSlab1)}"

# ==============================================================================
# EXP B: Multiphase 2:1 Oil-Water Buoyancy & 10:1 Fluid-Rigid Momentum Conservation
# ==============================================================================

type
  SimpleRigid[T: SomeFloat] = object
    pos, vel, omega: Vec3[T]
    rot: Quat[T]
    mass, invMass: T
    invIBody: Mat3[T]
    localPts: seq[Vec3[T]]
    vB: seq[T]
    rad: T

proc stepMultiphaseFluidRigid[T: SomeFloat](
  pos, vel: var seq[Vec3[T]];
  mass, invM, xsphC: openArray[T];
  v0, h, subDt: T;
  kern: FluidKernel[T];
  sbPos: openArray[Vec3[T]];
  sbVB: openArray[T];
  rigids: var seq[SimpleRigid[T]];
  gravity: Vec3[T];
  iters: int = 4;
  omegaJacobi: T = T(0.5);
  boxMin, boxMax: Vec3[T];
  useBox: bool = true;
) =
  let nf = pos.len
  let nr = rigids.len
  var pred = newSeq[Vec3[T]](nf)
  for i in 0 ..< nf:
    vel[i] = vel[i] + gravity * subDt
    pred[i] = pos[i] + vel[i] * subDt
  for r in 0 ..< nr:
    rigids[r].vel = rigids[r].vel + gravity * subDt
    rigids[r].pos = rigids[r].pos + rigids[r].vel * subDt
    # Rotate quaternion
    let w = rigids[r].omega
    let dq = quat(T(0.5) * subDt * (w.x * rigids[r].rot.w + w.y * rigids[r].rot.z - w.z * rigids[r].rot.y),
                  T(0.5) * subDt * (w.y * rigids[r].rot.w + w.z * rigids[r].rot.x - w.x * rigids[r].rot.z),
                  T(0.5) * subDt * (w.z * rigids[r].rot.w + w.x * rigids[r].rot.y - w.y * rigids[r].rot.x),
                  T(0.5) * subDt * (-w.x * rigids[r].rot.x - w.y * rigids[r].rot.y - w.z * rigids[r].rot.z))
    rigids[r].rot = normalize(quat(rigids[r].rot.x + dq.x, rigids[r].rot.y + dq.y, rigids[r].rot.z + dq.z, rigids[r].rot.w + dq.w))
    if useBox:
      if rigids[r].pos.y - rigids[r].rad < boxMin.y:
        rigids[r].pos.y = boxMin.y + rigids[r].rad
        if rigids[r].vel.y < T(0): rigids[r].vel.y = T(0)
      if rigids[r].pos.x - rigids[r].rad < boxMin.x:
        rigids[r].pos.x = boxMin.x + rigids[r].rad; if rigids[r].vel.x < T(0): rigids[r].vel.x = T(0)
      if rigids[r].pos.x + rigids[r].rad > boxMax.x:
        rigids[r].pos.x = boxMax.x - rigids[r].rad; if rigids[r].vel.x > T(0): rigids[r].vel.x = T(0)
      if rigids[r].pos.z - rigids[r].rad < boxMin.z:
        rigids[r].pos.z = boxMin.z + rigids[r].rad; if rigids[r].vel.z < T(0): rigids[r].vel.z = T(0)
      if rigids[r].pos.z + rigids[r].rad > boxMax.z:
        rigids[r].pos.z = boxMax.z - rigids[r].rad; if rigids[r].vel.z > T(0): rigids[r].vel.z = T(0)

  # Dynamic boundary world positions
  var dbPos: seq[Vec3[T]] = @[]
  var dbVB: seq[T] = @[]
  var dbOwner: seq[int32] = @[]
  for r in 0 ..< nr:
    for k in 0 ..< rigids[r].localPts.len:
      dbPos.add(rigids[r].pos + rotate(rigids[r].rot, rigids[r].localPts[k]))
      dbVB.add(rigids[r].vB[k])
      dbOwner.add(int32(r))

  var fGrid = initFluidHashGrid[T](h, max(16, nf))
  var sGrid = initFluidHashGrid[T](h, max(16, sbPos.len))
  var dGrid = initFluidHashGrid[T](h, max(16, dbPos.len))
  rebuildFluidGrid(fGrid, pred)
  if sbPos.len > 0: rebuildFluidGrid(sGrid, sbPos)
  if dbPos.len > 0: rebuildFluidGrid(dGrid, dbPos)

  var ffC, ffO, ffI, sbC, sbO, sbI, dbC, dbO, dbI: seq[int32]
  queryFluidNeighbors(fGrid, pred, pred, h, true, ffC, ffO, ffI)
  if sbPos.len > 0: queryFluidNeighbors(sGrid, pred, sbPos, h, false, sbC, sbO, sbI)
  else: sbO = newSeq[int32](nf + 1)
  if dbPos.len > 0: queryFluidNeighbors(dGrid, pred, dbPos, h, false, dbC, dbO, dbI)
  else: dbO = newSeq[int32](nf + 1)

  var rViews = newSeq[MpRigidMini[T]](nr)
  for r in 0 ..< nr:
    let rm = toMat3(rigids[r].rot)
    rViews[r] = MpRigidMini[T](pos: rigids[r].pos, invMass: rigids[r].invMass, invI: rm * rigids[r].invIBody * transpose(rm), isDyn: rigids[r].invMass > T(0))

  var lam = newSeq[T](nf); var dLam = newSeq[T](nf); var dp = newSeq[Vec3[T]](nf)
  var rLinImp = newSeq[Vec3[T]](nr); var rAngImp = newSeq[Vec3[T]](nr)
  let invSubDt = T(1) / subDt
  let h2 = kern.h2

  for _ in 0 ..< iters:
    var ctxA = UnifiedCsrACtx[T](
      n: nf, v0: v0, wSelf: kern.wZero, alphaTilde: T(0), relaxEps: T(1e-6), kernel: kern,
      pred: cast[ptr UncheckedArray[Vec3[T]]](addr pred[0]),
      invM: cast[ptr UncheckedArray[T]](unsafeAddr invM[0]),
      lam: cast[ptr UncheckedArray[T]](addr lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr dLam[0]),
      ffOff: cast[ptr UncheckedArray[int32]](addr ffO[0]),
      ffIdx: if ffI.len > 0: cast[ptr UncheckedArray[int32]](addr ffI[0]) else: nil,
      sbOff: cast[ptr UncheckedArray[int32]](addr sbO[0]),
      sbIdx: if sbI.len > 0: cast[ptr UncheckedArray[int32]](addr sbI[0]) else: nil,
      dbOff: cast[ptr UncheckedArray[int32]](addr dbO[0]),
      dbIdx: if dbI.len > 0: cast[ptr UncheckedArray[int32]](addr dbI[0]) else: nil,
      sbPos: if sbPos.len > 0: cast[ptr UncheckedArray[Vec3[T]]](unsafeAddr sbPos[0]) else: nil,
      sbVB: if sbVB.len > 0: cast[ptr UncheckedArray[T]](unsafeAddr sbVB[0]) else: nil,
      dbPos: if dbPos.len > 0: cast[ptr UncheckedArray[Vec3[T]]](addr dbPos[0]) else: nil,
      dbVB: if dbVB.len > 0: cast[ptr UncheckedArray[T]](addr dbVB[0]) else: nil,
      dbOwner: if dbOwner.len > 0: cast[ptr UncheckedArray[int32]](addr dbOwner[0]) else: nil,
      rigids: if nr > 0: cast[ptr UncheckedArray[MpRigidMini[T]]](addr rViews[0]) else: nil,
    )
    var ctxB = UnifiedCsrBCtx[T](
      n: nf, v0: v0, omega: omegaJacobi, kernel: kern,
      pred: ctxA.pred, dp: cast[ptr UncheckedArray[Vec3[T]]](addr dp[0]),
      invM: ctxA.invM, dLam: ctxA.dLam,
      ffOff: ctxA.ffOff, ffIdx: ctxA.ffIdx, sbOff: ctxA.sbOff, sbIdx: ctxA.sbIdx,
      dbOff: ctxA.dbOff, dbIdx: ctxA.dbIdx,
      sbPos: ctxA.sbPos, sbVB: ctxA.sbVB, dbPos: ctxA.dbPos, dbVB: ctxA.dbVB,
    )
    unifiedCsrAWorker[T](0, nf, addr ctxA)
    unifiedCsrBWorker[T](0, nf, addr ctxB)

    for i in 0 ..< nf:
      let dli = dLam[i]
      if dli != T(0) and dbPos.len > 0:
        let xi = pred[i]
        let scale = -omegaJacobi * dli * invSubDt
        for e in dbO[i] ..< dbO[i + 1]:
          let b = dbI[e]
          let xb = dbPos[b]
          let diff = xi - xb
          let r2 = lengthSq(diff)
          if r2 < h2:
            let imp = evalGradW(kern, diff, sqrt(r2)) * (dbVB[b] * scale)
            let own = dbOwner[b]
            if rViews[own].isDyn:
              rLinImp[own] = rLinImp[own] + imp
              rAngImp[own] = rAngImp[own] + cross(xb - rViews[own].pos, imp)
      pred[i] = pred[i] + dp[i]

  for i in 0 ..< nf:
    vel[i] = (pred[i] - pos[i]) * invSubDt
    pos[i] = pred[i]
    if useBox:
      if pos[i].x < boxMin.x: 
        pos[i].x = boxMin.x
        if vel[i].x < T(0): vel[i].x = T(0)
      if pos[i].x > boxMax.x: 
        pos[i].x = boxMax.x
        if vel[i].x > T(0): vel[i].x = T(0)
      if pos[i].y < boxMin.y: 
        pos[i].y = boxMin.y
        if vel[i].y < T(0): vel[i].y = T(0)
      if pos[i].z < boxMin.z: 
        pos[i].z = boxMin.z
        if vel[i].z < T(0): vel[i].z = T(0)
      if pos[i].z > boxMax.z: 
        pos[i].z = boxMax.z
        if vel[i].z > T(0): vel[i].z = T(0)

  for r in 0 ..< nr:
    if rViews[r].isDyn:
      rigids[r].vel = rigids[r].vel + rLinImp[r] * rViews[r].invMass
      rigids[r].omega = rigids[r].omega + rViews[r].invI * rAngImp[r]

  # Cleary harmonic-mean momentum-conserving multiphase XSPH
  var dv = newSeq[Vec3[T]](nf)
  for i in 0 ..< nf:
    var acc = zeroVec3[T]()
    let mi = mass[i]; let ci = xsphC[i]
    for e in ffO[i] ..< ffO[i + 1]:
      let j = ffI[e]
      let diff = pos[i] - pos[j]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let mj = mass[j]
        let cEff = (T(2) * ci * xsphC[j]) / max(ci + xsphC[j], T(1e-12))
        let mRed = (mi * mj) / (mi + mj)
        let w = evalW(kern, sqrt(r2))
        acc = acc + (vel[j] - vel[i]) * (cEff * T(2) * mRed * v0 * w * invM[i])
    dv[i] = acc
  for i in 0 ..< nf:
    vel[i] = vel[i] + dv[i]

proc runExpB[T: SomeFloat](label: string) =
  let dx = T(0.05)
  let h = T(2.0) * dx
  let kern = initFluidKernel[T](h, fkWendlandC2)
  let v0 = dx * dx * dx
  let rho0Ref = T(1000)

  # --- B1: Stratified 2:1 Oil-Water Buoyancy (rho=300, 750, 1500) ---
  var pos, vel: seq[Vec3[T]] = @[]
  var mass, invM, xsphC: seq[T] = @[]
  var isWater: seq[bool] = @[]
  let nx = 10; let ny = 10; let nz = 6
  for iz in 0 ..< nz:
    for iy in 0 ..< ny:
      for ix in 0 ..< nx:
        pos.add(vec3(T(ix) * dx + T(0.05), T(iy) * dx + T(0.05), T(iz) * dx + T(0.05)))
        vel.add(zeroVec3[T]())
        let wFlag = iy < 5
        isWater.add(wFlag)
        let rho = if wFlag: T(1000) else: T(500)
        let m = rho * v0
        mass.add(m); invM.add(T(1) / m); xsphC.add(T(0.02))

  let boxMin = vec3(T(0.025), T(0.025), T(0.025))
  let boxMax = vec3(T(nx) * dx + T(0.025), T(2.0), T(nz) * dx + T(0.025))

  # 3 spheres at different x positions: rho=300 (starts in water), rho=750 (starts in oil), rho=1500 (starts in oil)
  let rad = T(0.065)
  let sphPts = sampleSphereBoundary(rad, dx)
  let sphPsi = computeAkinciPsi(sphPts, kern, rho0Ref)
  var sphVB = newSeq[T](sphPts.len)
  for i in 0 ..< sphPts.len: sphVB[i] = sphPsi[i] / rho0Ref
  let volSph = T(4.0 / 3.0) * T(PI) * rad * rad * rad

  proc mkSph(p: Vec3[T]; rhoS: T): SimpleRigid[T] =
    let m = rhoS * volSph
    let iVal = T(0.4) * m * rad * rad
    SimpleRigid[T](pos: p, vel: zeroVec3[T](), omega: zeroVec3[T](), rot: identityQuat[T](),
      mass: m, invMass: T(1) / m, invIBody: mat3FromColumns(vec3(T(1)/iVal, T(0), T(0)), vec3(T(0), T(1)/iVal, T(0)), vec3(T(0), T(0), T(1))/iVal),
      localPts: sphPts, vB: sphVB, rad: rad)

  var rigids = @[
    mkSph(vec3(T(0.15), T(0.15), T(0.175)), T(300)),  # light: should rise above oil
    mkSph(vec3(T(0.30), T(0.42), T(0.175)), T(750)),  # medium: should sink in oil, float on water!
    mkSph(vec3(T(0.45), T(0.42), T(0.175)), T(1500)), # heavy: should sink to bottom
  ]
  var emptySb: seq[Vec3[T]] = @[]
  var emptySbV: seq[T] = @[]

  for step in 0 ..< 160:
    stepMultiphaseFluidRigid(pos, vel, mass, invM, xsphC, v0, h, T(1.0 / 120.0), kern, emptySb, emptySbV, rigids, vec3(T(0), T(-9.81), T(0)), 4, T(0.5), boxMin, boxMax, true)

  var yWat = T(0); var nWat = 0; var yOil = T(0); var nOil = 0
  for i in 0 ..< pos.len:
    if isWater[i]: yWat += pos[i].y; inc nWat
    else: yOil += pos[i].y; inc nOil
  yWat /= T(nWat); yOil /= T(nOil)
  let stratified = (rigids[2].pos.y < yWat) and (rigids[1].pos.y > yWat) and (rigids[1].pos.y < yOil) and (rigids[0].pos.y > yOil)
  echo fmt"[Exp B1 Buoyancy {label}] yHeavy(1500)={rigids[2].pos.y:.4f} < yWaterCOM={yWat:.4f} < yMed(750)={rigids[1].pos.y:.4f} < yOilCOM={yOil:.4f} < yLight(300)={rigids[0].pos.y:.4f} | stratified={stratified}"

  # --- B2: Zero-g 10:1 Multiphase Fluid-Rigid Momentum Conservation ---
  var p2, v2: seq[Vec3[T]] = @[]
  var m2, im2, c2: seq[T] = @[]
  for iz in 0 ..< 3:
    for iy in 0 ..< 3:
      for ix in 0 ..< 3:
        p2.add(vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx))
        v2.add(vec3(T(1.5), T(0.2), T(-0.1)))
        let rho = if ix < 2: T(500) else: T(5000) # 10:1 density ratio!
        let m = rho * v0
        m2.add(m); im2.add(T(1) / m); c2.add((if ix < 2: T(0.01) else: T(0.05)))
  var r2 = @[mkSph(vec3(T(0.24), T(0.08), T(0.06)), T(1200))]
  r2[0].vel = vec3(T(-0.8), T(0.0), T(0.1))

  proc totalP(ps: openArray[Vec3[T]]; vs: openArray[Vec3[T]]; ms: openArray[T]; rs: openArray[SimpleRigid[T]]): Vec3[T] =
    var p = zeroVec3[T]()
    for i in 0 ..< vs.len: p = p + vs[i] * ms[i]
    for r in rs: p = p + r.vel * r.mass
    p

  let p0 = totalP(p2, v2, m2, r2)
  for _ in 0 ..< 40:
    stepMultiphaseFluidRigid(p2, v2, m2, im2, c2, v0, h, T(1.0 / 240.0), kern, emptySb, emptySbV, r2, zeroVec3[T](), 4, T(0.5), boxMin, boxMax, false)
  let p1 = totalP(p2, v2, m2, r2)
  let dP = length(p1 - p0)
  let relP = dP / max(length(p0), T(1e-12))
  echo fmt"[Exp B2 10:1 Fluid-Rigid Zero-g {label}] |dP|={dP:.3e} rel={relP:.3e} rVelX={r2[0].vel.x:.4f}"

# ==============================================================================
# EXP C: Unified 4-Paradigm Deterministic CFL Adaptive Substepping
# ==============================================================================

proc runExpC[T: SomeFloat](label: string) =
  let dx = T(0.05)
  let h = T(2.0) * dx
  let kern = initFluidKernel[T](h, fkWendlandC2)
  let v0 = dx * dx * dx
  let rho0Ref = T(1000)
  let rad = T(0.07)
  let sphPts = sampleSphereBoundary(rad, dx)
  let sphPsi = computeAkinciPsi(sphPts, kern, rho0Ref)
  var sphVB = newSeq[T](sphPts.len)
  for i in 0 ..< sphPts.len: sphVB[i] = sphPsi[i] / rho0Ref
  let volSph = T(4.0 / 3.0) * T(PI) * rad * rad * rad

  # Fast rigid projectile (12 m/s downward) plunging into quiescent 2:1 oil-water pool
  proc simPolicy(mode: int): (int, T, T, uint64) =
    var pos, vel: seq[Vec3[T]] = @[]
    var mass, invM, xsphC: seq[T] = @[]
    for iz in 0 ..< 5:
      for iy in 0 ..< 6:
        for ix in 0 ..< 5:
          pos.add(vec3(T(ix) * dx + T(0.05), T(iy) * dx + T(0.05), T(iz) * dx + T(0.05)))
          vel.add(zeroVec3[T]())
          let rho = if iy < 3: T(1000) else: T(500)
          mass.add(rho * v0); invM.add(T(1) / (rho * v0)); xsphC.add(T(0.02))
    let m = T(900) * volSph
    let iVal = T(0.4) * m * rad * rad
    var rigids = @[SimpleRigid[T](
      pos: vec3(T(0.15), T(0.40), T(0.15)),
      vel: vec3(T(0), T(-12.0), T(0)),
      omega: zeroVec3[T](), rot: identityQuat[T](),
      mass: m, invMass: T(1) / m, invIBody: mat3FromColumns(vec3(T(1)/iVal, T(0), T(0)), vec3(T(0), T(1)/iVal, T(0)), vec3(T(0), T(0), T(1))/iVal),
      localPts: sphPts, vB: sphVB, rad: rad
    )]
    let boxMin = vec3(T(0.025), T(0.025), T(0.025))
    let boxMax = vec3(T(0.325), T(2.0), T(0.325))
    var emptySb: seq[Vec3[T]] = @[]
    var emptySbV: seq[T] = @[]
    let dtFrame = T(1.0 / 60.0)
    let cfl = T(0.45)
    let g = vec3(T(0), T(-9.81), T(0))
    var totalSubs = 0
    var maxSplashVy = T(0)

    for frame in 0 ..< 6:
      if mode == 0: # Fixed substeps = 2
        let nSub = 2
        for _ in 0 ..< nSub:
          stepMultiphaseFluidRigid(pos, vel, mass, invM, xsphC, v0, h, dtFrame / T(nSub), kern, emptySb, emptySbV, rigids, g, 4, T(0.5), boxMin, boxMax, true)
          inc totalSubs
      elif mode == 1: # Fluid-only Design A
        var vMax = T(0)
        for v in vel: vMax = max(vMax, length(v))
        vMax += length(g) * dtFrame
        let dtCfl = cfl * dx / max(vMax, T(1e-6))
        let nSub = clamp(int(ceil(float64(dtFrame / dtCfl))), 1, 16)
        for _ in 0 ..< nSub:
          stepMultiphaseFluidRigid(pos, vel, mass, invM, xsphC, v0, h, dtFrame / T(nSub), kern, emptySb, emptySbV, rigids, g, 4, T(0.5), boxMin, boxMax, true)
          inc totalSubs
      elif mode == 2: # All-Paradigm Frame-Level Design A+
        var vMax = T(0)
        for v in vel: vMax = max(vMax, length(v))
        for r in rigids: vMax = max(vMax, length(r.vel) + length(r.omega) * r.rad)
        vMax += length(g) * dtFrame
        let dtCfl = cfl * dx / max(vMax, T(1e-6))
        let nSub = clamp(int(ceil(float64(dtFrame / dtCfl))), 1, 16)
        for _ in 0 ..< nSub:
          stepMultiphaseFluidRigid(pos, vel, mass, invM, xsphC, v0, h, dtFrame / T(nSub), kern, emptySb, emptySbV, rigids, g, 4, T(0.5), boxMin, boxMax, true)
          inc totalSubs
      else: # All-Paradigm Mid-Frame Design B+
        var tRem = dtFrame
        var stepCnt = 0
        while tRem > T(1e-7) and stepCnt < 16:
          var vMax = T(0)
          for v in vel: vMax = max(vMax, length(v))
          for r in rigids: vMax = max(vMax, length(r.vel) + length(r.omega) * r.rad)
          vMax += length(g) * tRem
          let dtCfl = cfl * dx / max(vMax, T(1e-6))
          let subDt = if stepCnt == 15: tRem else: min(tRem, max(dtCfl, dtFrame / T(16)))
          stepMultiphaseFluidRigid(pos, vel, mass, invM, xsphC, v0, h, subDt, kern, emptySb, emptySbV, rigids, g, 4, T(0.5), boxMin, boxMax, true)
          tRem -= subDt; inc stepCnt; inc totalSubs
      for v in vel: maxSplashVy = max(maxSplashVy, abs(v.y))

    (totalSubs, rigids[0].pos.y, maxSplashVy, hashSeqVec3(pos))

  let (s0, y0, v0m, _) = simPolicy(0)
  let (s1, y1, v1m, _) = simPolicy(1)
  let (s2, y2, v2m, h2) = simPolicy(2)
  let (s3, y3, v3m, h3) = simPolicy(3)
  echo fmt"[Exp C CFL {label}] Fixed(2): subs={s0} ySph={y0:.4f} max|vy|={v0m:.2f} | FluidOnly-A: subs={s1} ySph={y1:.4f} max|vy|={v1m:.2f} | AllParadigm-A+: subs={s2} ySph={y2:.4f} max|vy|={v2m:.2f} hash={toHex(h2)} | MidFrame-B+: subs={s3} ySph={y3:.4f} max|vy|={v3m:.2f} hash={toHex(h3)}"

# ==============================================================================
# EXP D1: Zero-Alloc Multiphase Morton Sort
# ==============================================================================

type
  MpMortonBuf[T: SomeFloat] = object
    pos, vel: seq[Vec3[T]]
    ids: seq[int32]
    phaseId: seq[uint16]
    mass, invMass: seq[T]
    entries, scratch: seq[tuple[key: uint64, idx: int32]]
    tmpPos, tmpVel: seq[Vec3[T]]
    tmpIds: seq[int32]
    tmpPhase: seq[uint16]
    tmpMass, tmpInvMass: seq[T]

func mKey(e: tuple[key: uint64, idx: int32]): uint64 {.nimcall, gcsafe.} = e.key

proc sortMultiphaseMorton[T: SomeFloat](b: var MpMortonBuf[T]; invH: T) =
  let n = b.pos.len
  if n <= 1: return
  var minP = b.pos[0]
  for i in 1 ..< n:
    minP.x = min(minP.x, b.pos[i].x)
    minP.y = min(minP.y, b.pos[i].y)
    minP.z = min(minP.z, b.pos[i].z)
  for i in 0 ..< n:
    let cx = clamp(int32(floor((b.pos[i].x - minP.x) * invH)), 0'i32, 2097151'i32)
    let cy = clamp(int32(floor((b.pos[i].y - minP.y) * invH)), 0'i32, 2097151'i32)
    let cz = clamp(int32(floor((b.pos[i].z - minP.z) * invH)), 0'i32, 2097151'i32)
    b.entries[i] = (mortonCellKeyRelative(cx, cy, cz, 0'i32, 0'i32, 0'i32), int32(i))
  radixSortByKey(b.entries, b.scratch, mKey)
  for i in 0 ..< n:
    let src = int(b.entries[i].idx)
    b.tmpPos[i] = b.pos[src]; b.tmpVel[i] = b.vel[src]; b.tmpIds[i] = b.ids[src]
    b.tmpPhase[i] = b.phaseId[src]; b.tmpMass[i] = b.mass[src]; b.tmpInvMass[i] = b.invMass[src]
  swap(b.pos, b.tmpPos); swap(b.vel, b.tmpVel); swap(b.ids, b.tmpIds)
  swap(b.phaseId, b.tmpPhase); swap(b.mass, b.tmpMass); swap(b.invMass, b.tmpInvMass)

proc runExpD1[T: SomeFloat](label: string) =
  let n = 8192
  var b = MpMortonBuf[T](
    pos: newSeq[Vec3[T]](n), vel: newSeq[Vec3[T]](n), ids: newSeq[int32](n),
    phaseId: newSeq[uint16](n), mass: newSeq[T](n), invMass: newSeq[T](n),
    entries: newSeq[tuple[key: uint64, idx: int32]](n),
    scratch: newSeq[tuple[key: uint64, idx: int32]](n),
    tmpPos: newSeq[Vec3[T]](n), tmpVel: newSeq[Vec3[T]](n), tmpIds: newSeq[int32](n),
    tmpPhase: newSeq[uint16](n), tmpMass: newSeq[T](n), tmpInvMass: newSeq[T](n),
  )
  for i in 0 ..< n:
    b.pos[i] = vec3(T((i * 37) mod 32) * T(0.05), T((i * 17) mod 16) * T(0.05), T((i * 13) mod 16) * T(0.05))
    b.ids[i] = int32(i)
    b.phaseId[i] = uint16(i and 1)
    b.mass[i] = if (i and 1) == 0: T(0.125) else: T(0.0625)
    b.invMass[i] = T(1) / b.mass[i]
  # Warmup
  sortMultiphaseMorton(b, T(10.0))
  when defined(nimAllocStats):
    let st0 = getAllocStats()
  let t0 = getMonoTime()
  for _ in 0 ..< 10:
    sortMultiphaseMorton(b, T(10.0))
  let ms = float64(inNanoseconds(getMonoTime() - t0)) * 1e-6 / 10.0
  when defined(nimAllocStats):
    let st1 = getAllocStats()
    echo fmt"[Exp D1 Multiphase Morton {label} N={n}] {ms:.3f} ms/sort | stats={st1 - st0}"
  else:
    echo fmt"[Exp D1 Multiphase Morton {label} N={n}] {ms:.3f} ms/sort"

# ==============================================================================
# EXP D2: Candidate 3 — Persistent Soft-Articulation Warm-Starting (SaWarmCache)
# ==============================================================================

type
  SaWarmKey = object
    softIdx, vertIdx, artIdx, linkIdx: int32

  SaWarmEntry[T: SomeFloat] = object
    key: SaWarmKey
    jn: T
    jtWorld: Vec3[T]

func cmpSaKey(a, b: SaWarmKey): int {.inline.} =
  if a.softIdx != b.softIdx: return cmp(a.softIdx, b.softIdx)
  if a.vertIdx != b.vertIdx: return cmp(a.vertIdx, b.vertIdx)
  if a.artIdx != b.artIdx: return cmp(a.artIdx, b.artIdx)
  cmp(a.linkIdx, b.linkIdx)

proc runExpD2[T: SomeFloat](label: string) =
  # Soft vertex block (8 vertices, total mass 1.0 kg) resting on a 15-degree inclined
  # cantilevered 1-link articulated arm (revolute Z joint with spring k=60 N*m/rad, d=4).
  # Tests: (a) steady penetration, (b) tangential slip on 15-deg incline (mu=0.5 > tan 15=0.268),
  # (c) bounce restitution guard with poisoned cache.
  let subDt = T(1.0 / 240.0)
  let g = vec3(T(0), T(-9.81), T(0))

  proc simSa(pgsIters: int; wsScale: T; inclineDeg: T): (T, T, T) =
    # 1-DOF revolute Z arm, length 1.0 m, box half-extents (0.5, 0.05, 0.25)
    let ang0 = inclineDeg * T(PI) / T(180.0)
    let cA = cos(ang0); let sA = sin(ang0)
    let linkBox = boxShape[T](vec3(T(0.5), T(0.05), T(0.25)))
    let linkMass = T(2.0)
    let linkIDiag = boxInertia(linkMass, vec3(T(0.5), T(0.05), T(0.25)))
    let iTotal = linkIDiag.z + linkMass * T(0.25)
    let kArtScalar = T(1) / iTotal
    var q = T(0); var qd = T(0)

    # 8-vertex soft cube (side 0.2 m, mass 1.0 kg) resting on link top at x_local = 0.65
    var sPos = newSeq[Vec3[T]](8)
    var sVel = newSeq[Vec3[T]](8)
    let vInvM = T(8.0)
    for k in 0 ..< 8:
      let lx = T(0.55) + T(k and 1) * T(0.20)
      let ly = T(0.055) + T((k shr 1) and 1) * T(0.20)
      let lz = T(-0.10) + T((k shr 2) and 1) * T(0.20)
      sPos[k] = vec3(lx * cA - ly * sA, lx * sA + ly * cA, lz)
      sVel[k] = zeroVec3[T]()
    var restDist: array[8, array[8, T]]
    for i in 0 ..< 8:
      for j in 0 ..< 8:
        restDist[i][j] = length(sPos[j] - sPos[i])

    var prevCache: seq[SaWarmEntry[T]] = @[]
    var currCache: seq[SaWarmEntry[T]] = @[]
    let startPos = sPos[0]
    var maxPen = T(0)

    for step in 0 ..< 240:
      for i in 0 ..< 8:
        sVel[i] = sVel[i] + g * subDt
        sPos[i] = sPos[i] + sVel[i] * subDt
      for _ in 0 ..< 4:
        for i in 0 ..< 8:
          for j in i + 1 ..< 8:
            let d = sPos[j] - sPos[i]
            let l = length(d)
            if l > T(1e-9):
              let corr = (l - restDist[i][j]) * T(0.5) * (d * (T(1) / l))
              sPos[i] = sPos[i] + corr
              sPos[j] = sPos[j] - corr

      let effAng = ang0 + q
      let tauGrav = -linkMass * T(9.81) * T(0.5) * cos(effAng)
      let tauSpring = -T(80.0) * q - T(4.0) * qd
      qd = qd + (tauGrav + tauSpring) * kArtScalar * subDt
      q = q + qd * subDt

      let effAng2 = ang0 + q
      let linkRot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), effAng2)
      let linkCenter = vec3(T(0.5) * cos(effAng2), T(0.5) * sin(effAng2), T(0))
      let linkXf = Transform[T](translation: linkCenter, rotation: linkRot)

      type Ct = object
        vIdx: int32
        pt, nOnS, t1, t2: Vec3[T]
        pen, tVn, jn, jt1, jt2: T
      var cts: seq[Ct] = @[]
      for vi in 0 ..< 8:
        let hit = testVertexVsShape(sPos[vi], T(0.005), linkBox, linkXf)
        if hit.hit:
          if step >= 180: maxPen = max(maxPen, hit.penetration)
          let (t1, t2) = duffOnb(hit.normal)
          let tVn = (if hit.penetration > T(0.001): (T(0.2) / subDt) * (hit.penetration - T(0.001)) else: T(0))
          cts.add(Ct(vIdx: int32(vi), pt: sPos[vi], nOnS: hit.normal, t1: t1, t2: t2, pen: hit.penetration, tVn: tVn))

      if wsScale > T(0) and prevCache.len > 0:
        for ci in 0 ..< cts.len:
          let key = SaWarmKey(softIdx: 0, vertIdx: cts[ci].vIdx, artIdx: 0, linkIdx: 0)
          for pe in prevCache:
            if cmpSaKey(pe.key, key) == 0:
              let jn = max(T(0), pe.jn * wsScale)
              var jt1 = dot(pe.jtWorld, cts[ci].t1) * wsScale
              var jt2 = dot(pe.jtWorld, cts[ci].t2) * wsScale
              let maxF = T(0.5) * jn
              let jtLen = sqrt(jt1 * jt1 + jt2 * jt2)
              if jtLen > maxF and jtLen > T(1e-12):
                let sc = maxF / jtLen; jt1 *= sc; jt2 *= sc
              cts[ci].jn = jn; cts[ci].jt1 = jt1; cts[ci].jt2 = jt2
              let imp = cts[ci].nOnS * jn + cts[ci].t1 * jt1 + cts[ci].t2 * jt2
              sVel[cts[ci].vIdx] = sVel[cts[ci].vIdx] + imp * vInvM
              let rArm = cts[ci].pt
              qd -= (rArm.x * imp.y - rArm.y * imp.x) * kArtScalar
              break

      for _ in 0 ..< pgsIters:
        for ci in 0 ..< cts.len:
          let vi = cts[ci].vIdx
          let rArm = cts[ci].pt
          let vArt = cross(vec3(T(0), T(0), qd), rArm)
          let n = cts[ci].nOnS
          let rCn = rArm.x * n.y - rArm.y * n.x
          let kN = vInvM + rCn * rCn * kArtScalar
          let vn = dot(sVel[vi] - vArt, n)
          let oldJn = cts[ci].jn
          let newJn = max(T(0), oldJn + (cts[ci].tVn - vn) / kN)
          let dJn = newJn - oldJn
          cts[ci].jn = newJn
          let impN = n * dJn
          sVel[vi] = sVel[vi] + impN * vInvM
          qd -= (rArm.x * impN.y - rArm.y * impN.x) * kArtScalar

          let vArt2 = cross(vec3(T(0), T(0), qd), rArm)
          let vRel = sVel[vi] - vArt2
          let t1 = cts[ci].t1; let t2 = cts[ci].t2
          let rCt1 = rArm.x * t1.y - rArm.y * t1.x
          let rCt2 = rArm.x * t2.y - rArm.y * t2.x
          let kT1 = vInvM + rCt1 * rCt1 * kArtScalar
          let kT2 = vInvM + rCt2 * rCt2 * kArtScalar
          let old1 = cts[ci].jt1; let old2 = cts[ci].jt2
          var n1 = old1 - dot(vRel, t1) / kT1
          var n2 = old2 - dot(vRel, t2) / kT2
          let maxF = T(0.5) * cts[ci].jn
          let jtLen = sqrt(n1 * n1 + n2 * n2)
          if jtLen > maxF and jtLen > T(1e-12):
            let sc = maxF / jtLen; n1 *= sc; n2 *= sc
          cts[ci].jt1 = n1; cts[ci].jt2 = n2
          let impT = t1 * (n1 - old1) + t2 * (n2 - old2)
          sVel[vi] = sVel[vi] + impT * vInvM
          qd -= (rArm.x * impT.y - rArm.y * impT.x) * kArtScalar

      currCache.setLen(0)
      for ct in cts:
        currCache.add(SaWarmEntry[T](
          key: SaWarmKey(softIdx: 0, vertIdx: ct.vIdx, artIdx: 0, linkIdx: 0),
          jn: ct.jn,
          jtWorld: ct.t1 * ct.jt1 + ct.t2 * ct.jt2
        ))
      swap(prevCache, currCache)

    let tSlope = vec3(cA, sA, T(0))
    let slip = abs(dot(sPos[0] - startPos, tSlope))
    (maxPen, slip, q)

  let (pCold4, sCold4, qCold4) = simSa(4, T(0.0), T(15.0))
  let (pCold16, sCold16, qCold16) = simSa(16, T(0.0), T(15.0))
  let (pWs95, sWs95, qWs95) = simSa(4, T(0.95), T(15.0))
  echo fmt"[Exp D2 SaWarmCache 15deg {label}] Cold(4): pen={pCold4:.5f}m slip={sCold4:.5f}m q={qCold4:.5f} | Cold(16): pen={pCold16:.5f}m slip={sCold16:.5f}m q={qCold16:.5f} | WS(4,0.95): pen={pWs95:.5f}m slip={sWs95:.5f}m q={qWs95:.5f} | slipRatio={sCold4/max(sWs95, T(1e-9)):.2f}x"

when isMainModule:
  when defined(useFloat32):
    type F = float32
    const L = "f32"
  else:
    type F = float64
    const L = "f64"

  runExpA[F](L, 20, 20, 20)
  runExpA[F](L, 25, 25, 26)
  runExpB[F](L)
  runExpC[F](L)
  runExpD1[F](L)
  runExpD2[F](L)
