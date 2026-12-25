## Layer 3: Wide-4 SIMD AoSoA TGS_Soft Contact Solver parameterized over `T: SomeFloat`.
##
## Packs 4 body-disjoint contacts from a graph-colored bucket into 4-wide SIMD lanes
## (`SolverContactWide4[T]`) and executes the exact same IEEE-754 floating-point
## operations as `solver.nim` so `soColoredSimd` is 100% bitwise-identical to
## `soColoredScalar` under `-ffp-contract=off`.

import ../math/[scalar, vec3, mat3, simd4]
import ./arena
import ./graph_color
import ./solver

const MaxSimdColors* = 64

type
  SolverPointWide4*[T: SomeFloat] = object
    rA*, rB*: Vec3x4[T]
    sep0*: Float4[T]
    normalImpulse*: Float4[T]
    totalNormalImpulse*: Float4[T]
    tImpulse1*, tImpulse2*: Float4[T]
    normalMass*: Float4[T]
    k11*, k12*, k22*: Float4[T]
    restitutionBias*: Float4[T]
    activeMask*: Mask4[T]

  SolverContactWide4*[T: SomeFloat] = object
    bodyA*, bodyB*: array[4, int32]
    dynA*, dynB*: array[4, bool]
    contactIdx*: array[4, int32]
    pointCount*: array[4, int8]
    imA*, imB*: Float4[T]
    iIA*, iIB*: Mat3x4[T]
    normal*, t1*, t2*: Vec3x4[T]
    friction*: Float4[T]
    frictionEnergyJ*: Float4[T]
    maxCount*: int
    points*: array[4, SolverPointWide4[T]]

  ColoredSimdScratch*[T: SomeFloat] = object
    chunks*: seq[SolverContactWide4[T]]
    colorChunkStart*: array[MaxSimdColors, int32]
    colorChunkCount*: array[MaxSimdColors, int32]
    colorTailStart*: array[MaxSimdColors, int32]
    colorTailCount*: array[MaxSimdColors, int32]
    numColors*: int
    overflowColor*: int

proc packOneWide4*[T: SomeFloat](
  arena: BodyArena[T];
  contacts: openArray[SolverContact[T]];
  cIds: array[4, int32];
  dst: var SolverContactWide4[T];
) {.inline.} =
  var imA, imB: array[4, T]
  var iIA, iIB: array[4, Mat3[T]]
  var n, t1, t2: array[4, Vec3[T]]
  var mu, fEnergy: array[4, T]
  var maxCnt = 0

  for k in 0 ..< 4:
    let ci = int(cIds[k])
    let ia = contacts[ci].bodyA
    let ib = contacts[ci].bodyB
    let dA = arena.sims[ia].kind == btDynamic
    let dB = arena.sims[ib].kind == btDynamic
    dst.bodyA[k] = ia
    dst.bodyB[k] = ib
    dst.dynA[k] = dA
    dst.dynB[k] = dB
    dst.contactIdx[k] = cIds[k]
    dst.pointCount[k] = int8(contacts[ci].count)
    if contacts[ci].count > maxCnt:
      maxCnt = contacts[ci].count
    imA[k] = if dA: arena.states[ia].invMass else: T(0)
    imB[k] = if dB: arena.states[ib].invMass else: T(0)
    iIA[k] = if dA: arena.sims[ia].invInertiaWorld else: zeroMat3[T]()
    iIB[k] = if dB: arena.sims[ib].invInertiaWorld else: zeroMat3[T]()
    n[k] = contacts[ci].normal
    t1[k] = contacts[ci].t1
    t2[k] = contacts[ci].t2
    mu[k] = contacts[ci].friction
    fEnergy[k] = contacts[ci].frictionEnergyJ

  dst.imA = pack4(imA)
  dst.imB = pack4(imB)
  dst.iIA = packMat3x4(iIA[0], iIA[1], iIA[2], iIA[3])
  dst.iIB = packMat3x4(iIB[0], iIB[1], iIB[2], iIB[3])
  dst.normal = packVec3x4(n[0], n[1], n[2], n[3])
  dst.t1 = packVec3x4(t1[0], t1[1], t1[2], t1[3])
  dst.t2 = packVec3x4(t2[0], t2[1], t2[2], t2[3])
  dst.friction = pack4(mu)
  dst.frictionEnergyJ = pack4(fEnergy)
  dst.maxCount = maxCnt

  for pi in 0 ..< maxCnt:
    var rA, rB: array[4, Vec3[T]]
    var sep0, nImp, totNImp, tI1, tI2, nMass, k11, k12, k22, rBias: array[4, T]
    var act: array[4, bool]
    for k in 0 ..< 4:
      let ci = int(cIds[k])
      if pi < contacts[ci].count:
        act[k] = true
        rA[k] = contacts[ci].points[pi].rA
        rB[k] = contacts[ci].points[pi].rB
        sep0[k] = contacts[ci].points[pi].sep0
        nImp[k] = contacts[ci].points[pi].normalImpulse
        totNImp[k] = contacts[ci].points[pi].totalNormalImpulse
        tI1[k] = contacts[ci].points[pi].tImpulse1
        tI2[k] = contacts[ci].points[pi].tImpulse2
        nMass[k] = contacts[ci].points[pi].normalMass
        k11[k] = contacts[ci].points[pi].k11
        k12[k] = contacts[ci].points[pi].k12
        k22[k] = contacts[ci].points[pi].k22
        rBias[k] = contacts[ci].points[pi].restitutionBias
      else:
        act[k] = false
        rA[k] = zeroVec3[T]()
        rB[k] = zeroVec3[T]()
        sep0[k] = T(0)
        nImp[k] = T(0)
        totNImp[k] = T(0)
        tI1[k] = T(0)
        tI2[k] = T(0)
        nMass[k] = T(0)
        k11[k] = T(0)
        k12[k] = T(0)
        k22[k] = T(0)
        rBias[k] = T(0)

    dst.points[pi] = SolverPointWide4[T](
      rA: packVec3x4(rA[0], rA[1], rA[2], rA[3]),
      rB: packVec3x4(rB[0], rB[1], rB[2], rB[3]),
      sep0: pack4(sep0),
      normalImpulse: pack4(nImp),
      totalNormalImpulse: pack4(totNImp),
      tImpulse1: pack4(tI1),
      tImpulse2: pack4(tI2),
      normalMass: pack4(nMass),
      k11: pack4(k11),
      k12: pack4(k12),
      k22: pack4(k22),
      restitutionBias: pack4(rBias),
      activeMask: makeMask4[T](act[0], act[1], act[2], act[3]),
    )

proc packColorBucketsWide4*[T: SomeFloat](
  arena: BodyArena[T];
  contacts: openArray[SolverContact[T]];
  colors: GraphColorResult;
  scratch: var ColoredSimdScratch[T];
) =
  ## Packs non-overflow color buckets `0 ..< OverflowColor` into 4-wide AoSoA chunks
  ## inside `scratch.chunks` with zero steady-state heap allocations.
  let ov = colors.overflowColor
  scratch.numColors = colors.numColors
  scratch.overflowColor = ov
  var totalChunks = 0
  for c in 0 ..< ov:
    let bLen = colors.buckets[c].len
    let nChunks = bLen div 4
    scratch.colorChunkStart[c] = int32(totalChunks)
    scratch.colorChunkCount[c] = int32(nChunks)
    scratch.colorTailStart[c] = int32(nChunks * 4)
    scratch.colorTailCount[c] = int32(bLen - nChunks * 4)
    totalChunks += nChunks
  # Overflow color is always executed serially in scalar order (may share bodies)
  scratch.colorChunkStart[ov] = int32(totalChunks)
  scratch.colorChunkCount[ov] = 0'i32
  scratch.colorTailStart[ov] = 0'i32
  scratch.colorTailCount[ov] = int32(colors.buckets[ov].len)

  if scratch.chunks.len < totalChunks:
    scratch.chunks.setLen(totalChunks)

  var chunkIdx = 0
  for c in 0 ..< ov:
    let nChunks = int(scratch.colorChunkCount[c])
    for ch in 0 ..< nChunks:
      let base = ch * 4
      let ids = [
        colors.buckets[c][base],
        colors.buckets[c][base + 1],
        colors.buckets[c][base + 2],
        colors.buckets[c][base + 3],
      ]
      packOneWide4(arena, contacts, ids, scratch.chunks[chunkIdx])
      inc chunkIdx

proc warmStartColorChunkWide4*[T: SomeFloat](
  arena: var BodyArena[T];
  w: var SolverContactWide4[T];
) {.inline.} =
  let ia0 = w.bodyA[0]; let ia1 = w.bodyA[1]; let ia2 = w.bodyA[2]; let ia3 = w.bodyA[3]
  let ib0 = w.bodyB[0]; let ib1 = w.bodyB[1]; let ib2 = w.bodyB[2]; let ib3 = w.bodyB[3]

  var vA = packVec3x4(arena.states[ia0].linVel, arena.states[ia1].linVel, arena.states[ia2].linVel, arena.states[ia3].linVel)
  var wA = packVec3x4(arena.states[ia0].angVel, arena.states[ia1].angVel, arena.states[ia2].angVel, arena.states[ia3].angVel)
  var vB = packVec3x4(arena.states[ib0].linVel, arena.states[ib1].linVel, arena.states[ib2].linVel, arena.states[ib3].linVel)
  var wB = packVec3x4(arena.states[ib0].angVel, arena.states[ib1].angVel, arena.states[ib2].angVel, arena.states[ib3].angVel)

  let zeroV = splat4(T(0))
  let n = w.normal
  let t1 = w.t1
  let t2 = w.t2

  let halfV = splat4(T(0.5))
  for pi in 0 ..< w.maxCount:
    let act = and4(w.points[pi].activeMask, cmpLe4(w.points[pi].sep0, zeroV))
    let rA = w.points[pi].rA
    let rB = w.points[pi].rB
    let nImp = maskZero4(act, w.points[pi].normalImpulse)
    let tI1 = maskZero4(act, w.points[pi].tImpulse1)
    let tI2 = maskZero4(act, w.points[pi].tImpulse2)
    w.points[pi].normalImpulse = nImp
    w.points[pi].tImpulse1 = tI1
    w.points[pi].tImpulse2 = tI2
    let vpAB = vA + cross4(wA, rA)
    let vpBB = vB + cross4(wB, rB)
    let vRelB = vpBB - vpAB
    let vt1B = dot4(vRelB, t1)
    let vt2B = dot4(vRelB, t2)
    let p = n * nImp + t1 * tI1 + t2 * tI2
    vA = vA - p * w.imA
    wA = wA - mulMatVec4(w.iIA, cross4(rA, p))
    vB = vB + p * w.imB
    wB = wB + mulMatVec4(w.iIB, cross4(rB, p))
    let vpAA = vA + cross4(wA, rA)
    let vpBA = vB + cross4(wB, rB)
    let vRelA = vpBA - vpAA
    let vt1A = dot4(vRelA, t1)
    let vt2A = dot4(vRelA, t2)
    w.frictionEnergyJ = w.frictionEnergyJ - halfV * ((vt1B + vt1A) * tI1 + (vt2B + vt2A) * tI2)

  let vAu = unpackVec3x4(vA)
  let wAu = unpackVec3x4(wA)
  let vBu = unpackVec3x4(vB)
  let wBu = unpackVec3x4(wB)
  for k in 0 ..< 4:
    if w.dynA[k]:
      let ia = w.bodyA[k]
      arena.states[ia].linVel = vAu[k]
      arena.states[ia].angVel = wAu[k]
    if w.dynB[k]:
      let ib = w.bodyB[k]
      arena.states[ib].linVel = vBu[k]
      arena.states[ib].angVel = wBu[k]

proc resetColorChunkWide4*[T: SomeFloat](w: var SolverContactWide4[T]) {.inline.} =
  let zeroV = splat4(T(0))
  for pi in 0 ..< w.maxCount:
    w.points[pi].normalImpulse = zeroV
    w.points[pi].tImpulse1 = zeroV
    w.points[pi].tImpulse2 = zeroV

proc solveColorChunkWide4*[T: SomeFloat](
  arena: var BodyArena[T];
  w: var SolverContactWide4[T];
  soft: SoftCoeffs[T];
  h: T;
  maxPenBias: T;
  useBias: bool;
) {.inline.} =
  let ia0 = w.bodyA[0]; let ia1 = w.bodyA[1]; let ia2 = w.bodyA[2]; let ia3 = w.bodyA[3]
  let ib0 = w.bodyB[0]; let ib1 = w.bodyB[1]; let ib2 = w.bodyB[2]; let ib3 = w.bodyB[3]

  var vA = packVec3x4(arena.states[ia0].linVel, arena.states[ia1].linVel, arena.states[ia2].linVel, arena.states[ia3].linVel)
  var wA = packVec3x4(arena.states[ia0].angVel, arena.states[ia1].angVel, arena.states[ia2].angVel, arena.states[ia3].angVel)
  var vB = packVec3x4(arena.states[ib0].linVel, arena.states[ib1].linVel, arena.states[ib2].linVel, arena.states[ib3].linVel)
  var wB = packVec3x4(arena.states[ib0].angVel, arena.states[ib1].angVel, arena.states[ib2].angVel, arena.states[ib3].angVel)

  let dpA = packVec3x4(arena.states[ia0].deltaPos, arena.states[ia1].deltaPos, arena.states[ia2].deltaPos, arena.states[ia3].deltaPos)
  let drA = packVec3x4(arena.states[ia0].deltaRotVec, arena.states[ia1].deltaRotVec, arena.states[ia2].deltaRotVec, arena.states[ia3].deltaRotVec)
  let dpB = packVec3x4(arena.states[ib0].deltaPos, arena.states[ib1].deltaPos, arena.states[ib2].deltaPos, arena.states[ib3].deltaPos)
  let drB = packVec3x4(arena.states[ib0].deltaRotVec, arena.states[ib1].deltaRotVec, arena.states[ib2].deltaRotVec, arena.states[ib3].deltaRotVec)

  let zeroV = splat4(T(0))
  let oneV = splat4(T(1))
  let hV = splat4(h)
  let biasRateV = splat4(soft.biasRate)
  let negMaxPenV = splat4(-maxPenBias)
  let softMassV = splat4(soft.massCoeff)
  let softImpV = splat4(soft.impulseCoeff)
  let epsSqV = splat4(eps[T]() * eps[T]())

  let n = w.normal
  let t1 = w.t1
  let t2 = w.t2
  let mu = w.friction

  for pi in 0 ..< w.maxCount:
    let rA = w.points[pi].rA
    let rB = w.points[pi].rB
    let act = w.points[pi].activeMask

    let vpA = vA + cross4(wA, rA)
    let vpB = vB + cross4(wB, rB)
    let vn = dot4(vpB - vpA, n)

    var bias = zeroV
    var mCoeff = oneV
    var iCoeff = zeroV
    let dA = dpA + cross4(drA, rA)
    let dB = dpB + cross4(drB, rB)
    let sep = w.points[pi].sep0 + dot4(dB - dA, n)
    let posMask = cmpGt4(sep, zeroV)
    let specBias = sep / hV
    if useBias:
      let penBias = max4(biasRateV * sep, negMaxPenV)
      bias = select4(posMask, specBias, penBias)
      mCoeff = select4(posMask, oneV, softMassV)
      iCoeff = select4(posMask, zeroV, softImpV)
    else:
      bias = select4(posMask, specBias, zeroV)

    let oldN = w.points[pi].normalImpulse
    let dLambdaN = neg4(w.points[pi].normalMass) * mCoeff * (vn + bias) - iCoeff * oldN
    let newN = max4(oldN + dLambdaN, zeroV)
    let deltaN = maskZero4(act, newN - oldN)
    w.points[pi].normalImpulse = select4(act, newN, oldN)
    w.points[pi].totalNormalImpulse = select4(act, max4(w.points[pi].totalNormalImpulse, newN), w.points[pi].totalNormalImpulse)

    let pN = n * deltaN
    vA = vA - pN * w.imA
    wA = wA - mulMatVec4(w.iIA, cross4(rA, pN))
    vB = vB + pN * w.imB
    wB = wB + mulMatVec4(w.iIB, cross4(rB, pN))

    let vpA2 = vA + cross4(wA, rA)
    let vpB2 = vB + cross4(wB, rB)
    let vRel2 = vpB2 - vpA2
    let vt1 = dot4(vRel2, t1)
    let vt2 = dot4(vRel2, t2)

    let k11 = w.points[pi].k11
    let k12 = w.points[pi].k12
    let k22 = w.points[pi].k22
    let det = k11 * k22 - k12 * k12
    let detMask = cmpGt4(det, epsSqV)
    let safeDet = select4(detMask, det, oneV)
    let invDet = oneV / safeDet
    let dJ1 = maskZero4(detMask, neg4(k22 * vt1 - k12 * vt2) * invDet)
    let dJ2 = maskZero4(detMask, neg4(neg4(k12) * vt1 + k11 * vt2) * invDet)

    let oldJ1 = w.points[pi].tImpulse1
    let oldJ2 = w.points[pi].tImpulse2
    var newJ1 = oldJ1 + dJ1
    var newJ2 = oldJ2 + dJ2

    let maxF = mu * w.points[pi].normalImpulse
    let magSq = newJ1 * newJ1 + newJ2 * newJ2
    let clampMask = cmpGt4(magSq, maxF * maxF)
    let safeMagSq = select4(clampMask, magSq, oneV)
    let mag = sqrt4(safeMagSq)
    let magPos = cmpGt4(mag, zeroV)
    let doClamp = and4(clampMask, magPos)
    let zeroOut = and4(clampMask, not4(magPos))
    let scale = maxF / select4(doClamp, mag, oneV)
    newJ1 = select4(doClamp, newJ1 * scale, select4(zeroOut, zeroV, newJ1))
    newJ2 = select4(doClamp, newJ2 * scale, select4(zeroOut, zeroV, newJ2))

    let deltaJ1 = maskZero4(act, newJ1 - oldJ1)
    let deltaJ2 = maskZero4(act, newJ2 - oldJ2)
    w.points[pi].tImpulse1 = select4(act, newJ1, oldJ1)
    w.points[pi].tImpulse2 = select4(act, newJ2, oldJ2)
    let dQ = (vt1 * deltaJ1 + vt2 * deltaJ2) +
      splat4(T(0.5)) * (k11 * deltaJ1 * deltaJ1 + splat4(T(2)) * k12 * deltaJ1 * deltaJ2 + k22 * deltaJ2 * deltaJ2)
    w.frictionEnergyJ = w.frictionEnergyJ - dQ

    let pT = t1 * deltaJ1 + t2 * deltaJ2
    vA = vA - pT * w.imA
    wA = wA - mulMatVec4(w.iIA, cross4(rA, pT))
    vB = vB + pT * w.imB
    wB = wB + mulMatVec4(w.iIB, cross4(rB, pT))

  let vAu = unpackVec3x4(vA)
  let wAu = unpackVec3x4(wA)
  let vBu = unpackVec3x4(vB)
  let wBu = unpackVec3x4(wB)
  for k in 0 ..< 4:
    if w.dynA[k]:
      let ia = w.bodyA[k]
      arena.states[ia].linVel = vAu[k]
      arena.states[ia].angVel = wAu[k]
    if w.dynB[k]:
      let ib = w.bodyB[k]
      arena.states[ib].linVel = vBu[k]
      arena.states[ib].angVel = wBu[k]

proc applyRestitutionColorChunkWide4*[T: SomeFloat](
  arena: var BodyArena[T];
  w: var SolverContactWide4[T];
) {.inline.} =
  let ia0 = w.bodyA[0]; let ia1 = w.bodyA[1]; let ia2 = w.bodyA[2]; let ia3 = w.bodyA[3]
  let ib0 = w.bodyB[0]; let ib1 = w.bodyB[1]; let ib2 = w.bodyB[2]; let ib3 = w.bodyB[3]

  var vA = packVec3x4(arena.states[ia0].linVel, arena.states[ia1].linVel, arena.states[ia2].linVel, arena.states[ia3].linVel)
  var wA = packVec3x4(arena.states[ia0].angVel, arena.states[ia1].angVel, arena.states[ia2].angVel, arena.states[ia3].angVel)
  var vB = packVec3x4(arena.states[ib0].linVel, arena.states[ib1].linVel, arena.states[ib2].linVel, arena.states[ib3].linVel)
  var wB = packVec3x4(arena.states[ib0].angVel, arena.states[ib1].angVel, arena.states[ib2].angVel, arena.states[ib3].angVel)

  let pAcur = packVec3x4(
    arena.sims[ia0].pos + arena.states[ia0].deltaPos,
    arena.sims[ia1].pos + arena.states[ia1].deltaPos,
    arena.sims[ia2].pos + arena.states[ia2].deltaPos,
    arena.sims[ia3].pos + arena.states[ia3].deltaPos,
  )
  let pBcur = packVec3x4(
    arena.sims[ib0].pos + arena.states[ib0].deltaPos,
    arena.sims[ib1].pos + arena.states[ib1].deltaPos,
    arena.sims[ib2].pos + arena.states[ib2].deltaPos,
    arena.sims[ib3].pos + arena.states[ib3].deltaPos,
  )

  let zeroV = splat4(T(0))
  let halfV = splat4(T(0.5))
  let n = w.normal

  for pi in 0 ..< w.maxCount:
    let restBias = w.points[pi].restitutionBias
    let eligible = and4(
      w.points[pi].activeMask,
      and4(cmpGt4(restBias, zeroV), cmpGt4(w.points[pi].totalNormalImpulse, zeroV)),
    )
    let midCur = (pAcur + w.points[pi].rA + pBcur + w.points[pi].rB) * halfV
    let rA = midCur - pAcur
    let rB = midCur - pBcur
    let vpA = vA + cross4(wA, rA)
    let vpB = vB + cross4(wB, rB)
    let vn = dot4(vpB - vpA, n)
    let dLambda = neg4(w.points[pi].normalMass) * (vn - restBias)
    let applyMask = and4(eligible, cmpGt4(dLambda, zeroV))
    let dL = maskZero4(applyMask, dLambda)
    w.points[pi].totalNormalImpulse = w.points[pi].totalNormalImpulse + dL
    let pN = n * dL
    vA = vA - pN * w.imA
    wA = wA - mulMatVec4(w.iIA, cross4(rA, pN))
    vB = vB + pN * w.imB
    wB = wB + mulMatVec4(w.iIB, cross4(rB, pN))
    w.points[pi].restitutionBias = select4(eligible, zeroV, restBias)

  let vAu = unpackVec3x4(vA)
  let wAu = unpackVec3x4(wA)
  let vBu = unpackVec3x4(vB)
  let wBu = unpackVec3x4(wB)
  for k in 0 ..< 4:
    if w.dynA[k]:
      let ia = w.bodyA[k]
      arena.states[ia].linVel = vAu[k]
      arena.states[ia].angVel = wAu[k]
    if w.dynB[k]:
      let ib = w.bodyB[k]
      arena.states[ib].linVel = vBu[k]
      arena.states[ib].angVel = wBu[k]

proc unpackColorBucketsWide4*[T: SomeFloat](
  contacts: var seq[SolverContact[T]];
  scratch: ColoredSimdScratch[T];
) =
  ## Writes updated normal/tangent impulses and restitutionBias back to `contacts`
  ## so contact cache persistence matches scalar execution identically.
  var totalChunks = 0
  for c in 0 ..< scratch.overflowColor:
    totalChunks += int(scratch.colorChunkCount[c])
  for ch in 0 ..< totalChunks:
    let w = scratch.chunks[ch]
    let fE = unpack4(w.frictionEnergyJ)
    for k in 0 ..< 4:
      contacts[int(w.contactIdx[k])].frictionEnergyJ = fE[k]
    for pi in 0 ..< w.maxCount:
      let nImp = unpack4(w.points[pi].normalImpulse)
      let totNImp = unpack4(w.points[pi].totalNormalImpulse)
      let tI1 = unpack4(w.points[pi].tImpulse1)
      let tI2 = unpack4(w.points[pi].tImpulse2)
      let rBias = unpack4(w.points[pi].restitutionBias)
      for k in 0 ..< 4:
        if pi < int(w.pointCount[k]):
          let ci = int(w.contactIdx[k])
          contacts[ci].points[pi].normalImpulse = nImp[k]
          contacts[ci].points[pi].totalNormalImpulse = totNImp[k]
          contacts[ci].points[pi].tImpulse1 = tI1[k]
          contacts[ci].points[pi].tImpulse2 = tI2[k]
          contacts[ci].points[pi].restitutionBias = rBias[k]
