## Layer 5: Wide-4 SIMD AoSoA Coupled 2x2 Block Stable Neo-Hookean XPBD Kernel.
##
## Packs 4 vertex-disjoint tetrahedra from a hypergraph color bucket into
## `TetRestWide4[T]` and executes the exact same IEEE-754 floating-point
## operations as `solveStableNeoHookeanCoupled` in `constraints.nim` so
## Wide-4 SIMD SNH is 100% bitwise-identical to colored scalar SNH.

import ../math/[scalar, vec3, mat3, simd4]
import ../parallel/hypergraph_color
import ./constraints

type
  TetRestWide4*[T: SomeFloat] = object
    v0*, v1*, v2*, v3*: array[4, int32]
    dmInv*, qT*: Mat3x4[T]
    alphaD*, alphaH*: Float4[T]

proc packOneTetWide4*[T: SomeFloat](
  tets: openArray[TetRest[T]];
  ids: array[4, int32];
): TetRestWide4[T] {.inline.} =
  let t0 = tets[ids[0]]
  let t1 = tets[ids[1]]
  let t2 = tets[ids[2]]
  let t3 = tets[ids[3]]
  TetRestWide4[T](
    v0: [t0.v[0], t1.v[0], t2.v[0], t3.v[0]],
    v1: [t0.v[1], t1.v[1], t2.v[1], t3.v[1]],
    v2: [t0.v[2], t1.v[2], t2.v[2], t3.v[2]],
    v3: [t0.v[3], t1.v[3], t2.v[3], t3.v[3]],
    dmInv: packMat3x4(t0.dmInv, t1.dmInv, t2.dmInv, t3.dmInv),
    qT: packMat3x4(transpose(t0.dmInv), transpose(t1.dmInv), transpose(t2.dmInv), transpose(t3.dmInv)),
    alphaD: set4(t0.alphaD, t1.alphaD, t2.alphaD, t3.alphaD),
    alphaH: set4(t0.alphaH, t1.alphaH, t2.alphaH, t3.alphaH),
  )

proc packTetBucketsWide4*[T: SomeFloat](
  tets: openArray[TetRest[T]];
  colors: HypergraphColorResult;
  outChunks: var seq[TetRestWide4[T]];
  outOffsets: var seq[int32];
  outTailStart: var seq[int32];
) =
  let nColors = colors.buckets.len
  outOffsets.setLen(nColors + 1)
  outTailStart.setLen(nColors)
  var total = 0
  for c in 0 ..< nColors:
    outOffsets[c] = int32(total)
    let nCh = colors.buckets[c].len div 4
    outTailStart[c] = int32(nCh * 4)
    total += nCh
  outOffsets[nColors] = int32(total)
  outChunks.setLen(total)

  var idx = 0
  for c in 0 ..< nColors:
    let nCh = colors.buckets[c].len div 4
    for ch in 0 ..< nCh:
      let b = ch * 4
      outChunks[idx] = packOneTetWide4(tets, [
        colors.buckets[c][b],
        colors.buckets[c][b + 1],
        colors.buckets[c][b + 2],
        colors.buckets[c][b + 3],
      ])
      inc idx

proc solveTetChunkWide4*[T: SomeFloat](
  localPos: var seq[Vec3[T]];
  invMass: openArray[T];
  w: TetRestWide4[T];
  gamma, h: T;
  invStiffScale: T = T(1);
  invThermalStretch: T = T(1);
) {.inline.} =
  let h2 = splat4(h * h)
  let gammaV = splat4(gamma)
  let oneV = splat4(T(1))
  let rsEps = splat4(T(1e-12))
  let detEps = splat4(T(1e-30))

  let x0 = packVec3x4(localPos[w.v0[0]], localPos[w.v0[1]], localPos[w.v0[2]], localPos[w.v0[3]])
  let x1 = packVec3x4(localPos[w.v1[0]], localPos[w.v1[1]], localPos[w.v1[2]], localPos[w.v1[3]])
  let x2 = packVec3x4(localPos[w.v2[0]], localPos[w.v2[1]], localPos[w.v2[2]], localPos[w.v2[3]])
  let x3 = packVec3x4(localPos[w.v3[0]], localPos[w.v3[1]], localPos[w.v3[2]], localPos[w.v3[3]])

  let ds = Mat3x4[T](c0: x1 - x0, c1: x2 - x0, c2: x3 - x0)
  let fRaw = mulMatMat4(ds, w.dmInv)
  let f =
    if invThermalStretch == T(1):
      fRaw
    else:
      let sV = splat4(invThermalStretch)
      Mat3x4[T](c0: fRaw.c0 * sV, c1: fRaw.c1 * sV, c2: fRaw.c2 * sV)
  let qT =
    if invThermalStretch == T(1):
      w.qT
    else:
      let sV = splat4(invThermalStretch)
      Mat3x4[T](c0: w.qT.c0 * sV, c1: w.qT.c1 * sV, c2: w.qT.c2 * sV)

  let rs = sqrt4(lengthSq4(f.c0) + lengthSq4(f.c1) + lengthSq4(f.c2))
  let rsMask = cmpGt4(rs, rsEps)
  let invR = maskZero4(rsMask, oneV / select4(rsMask, rs, oneV))

  let mD = mulMatMat4(f, qT)
  let gd1 = mD.c0 * invR
  let gd2 = mD.c1 * invR
  let gd3 = mD.c2 * invR
  let gd0 = -(gd1 + gd2 + gd3)
  let cD = maskZero4(rsMask, rs)

  let cH = dot4(f.c0, cross4(f.c1, f.c2)) - gammaV
  let cof = Mat3x4[T](
    c0: cross4(f.c1, f.c2),
    c1: cross4(f.c2, f.c0),
    c2: cross4(f.c0, f.c1),
  )
  let mH = mulMatMat4(cof, qT)
  let gh1 = mH.c0
  let gh2 = mH.c1
  let gh3 = mH.c2
  let gh0 = -(gh1 + gh2 + gh3)

  let w0 = set4(invMass[w.v0[0]], invMass[w.v0[1]], invMass[w.v0[2]], invMass[w.v0[3]])
  let w1 = set4(invMass[w.v1[0]], invMass[w.v1[1]], invMass[w.v1[2]], invMass[w.v1[3]])
  let w2 = set4(invMass[w.v2[0]], invMass[w.v2[1]], invMass[w.v2[2]], invMass[w.v2[3]])
  let w3 = set4(invMass[w.v3[0]], invMass[w.v3[1]], invMass[w.v3[2]], invMass[w.v3[3]])

  let aD = if invStiffScale == T(1): w.alphaD else: w.alphaD * splat4(invStiffScale)
  let aH = if invStiffScale == T(1): w.alphaH else: w.alphaH * splat4(invStiffScale)
  let a11 = w0 * lengthSq4(gd0) + w1 * lengthSq4(gd1) + w2 * lengthSq4(gd2) + w3 * lengthSq4(gd3) + aD / h2
  let a22 = w0 * lengthSq4(gh0) + w1 * lengthSq4(gh1) + w2 * lengthSq4(gh2) + w3 * lengthSq4(gh3) + aH / h2
  let a12 = w0 * dot4(gd0, gh0) + w1 * dot4(gd1, gh1) + w2 * dot4(gd2, gh2) + w3 * dot4(gd3, gh3)

  const ScaleThresh = when T is float32: T(1e15) else: T(1e140)
  let maxDiagArr = unpack4(max4(a11, a22))
  var dlD, dlH: Float4[T]
  if maxDiagArr[0] > ScaleThresh or maxDiagArr[1] > ScaleThresh or
     maxDiagArr[2] > ScaleThresh or maxDiagArr[3] > ScaleThresh:
    let a11Arr = unpack4(a11)
    let a22Arr = unpack4(a22)
    let a12Arr = unpack4(a12)
    let cDArr = unpack4(cD)
    let cHArr = unpack4(cH)
    var dlDArr, dlHArr: array[4, T]
    for lane in 0 ..< 4:
      let md = maxDiagArr[lane]
      if md > ScaleThresh:
        let invS = T(1) / md
        let a11n = a11Arr[lane] * invS
        let a22n = a22Arr[lane] * invS
        let a12n = a12Arr[lane] * invS
        let detN = a11n * a22n - a12n * a12n
        if detN > T(1e-30) and isFinite(detN):
          let invDetN = invS / detN
          let d0 = (-a22n * cDArr[lane] + a12n * cHArr[lane]) * invDetN
          let d1 = (a12n * cDArr[lane] - a11n * cHArr[lane]) * invDetN
          if isFinite(d0) and isFinite(d1):
            dlDArr[lane] = d0
            dlHArr[lane] = d1
      else:
        let detL = a11Arr[lane] * a22Arr[lane] - a12Arr[lane] * a12Arr[lane]
        if detL > T(1e-30) and isFinite(detL):
          let invDetL = T(1) / detL
          let d0 = (-a22Arr[lane] * cDArr[lane] + a12Arr[lane] * cHArr[lane]) * invDetL
          let d1 = (a12Arr[lane] * cDArr[lane] - a11Arr[lane] * cHArr[lane]) * invDetL
          if isFinite(d0) and isFinite(d1):
            dlDArr[lane] = d0
            dlHArr[lane] = d1
    dlD = set4(dlDArr[0], dlDArr[1], dlDArr[2], dlDArr[3])
    dlH = set4(dlHArr[0], dlHArr[1], dlHArr[2], dlHArr[3])
  else:
    let det = a11 * a22 - a12 * a12
    let detMask = cmpGt4(det, detEps)
    let invDet = maskZero4(detMask, oneV / select4(detMask, det, oneV))
    dlD = (neg4(a22) * cD + a12 * cH) * invDet
    dlH = (a12 * cD - a11 * cH) * invDet

  let nx0 = unpackVec3x4(x0 + (gd0 * dlD + gh0 * dlH) * w0)
  let nx1 = unpackVec3x4(x1 + (gd1 * dlD + gh1 * dlH) * w1)
  let nx2 = unpackVec3x4(x2 + (gd2 * dlD + gh2 * dlH) * w2)
  let nx3 = unpackVec3x4(x3 + (gd3 * dlD + gh3 * dlH) * w3)

  for k in 0 ..< 4:
    localPos[w.v0[k]] = nx0[k]
    localPos[w.v1[k]] = nx1[k]
    localPos[w.v2[k]] = nx2[k]
    localPos[w.v3[k]] = nx3[k]
