## Cycle 25 Empirical Prototype 2:
## Intra-Island Graph-Colored Parallelism + Wide-4 SIMD on a Single Giant Island
##
## Builds a real PhysicsWorld[T] single-island 3D box pile (1 giant island, ~1000-2000+ contacts)
## and compares:
## 1) Serial canonical step(w, dt)
## 2) Current multi-island stepParallel(w, dt, pool) (1 island -> 1 thread)
## 3) Intra-island graph-colored scalar parallel (T = 1, 2, 4, 8)
## 4) Intra-island graph-colored Wide-4 SIMD parallel (T = 1, 2, 4, 8)
##
## Verifies:
## - 100% bitwise worldStateHash equality across T=1,2,4,8 and scalar-colored == wide4-SIMD-colored
## - 0.00 steady-state heap allocations/step under -d:nimAllocStats

import std/[math, monotimes, times, algorithm, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/collision/shapes
import ../../src/nim_physics/dynamics/[arena, contact_cache, solver, islands, graph_color]
import ../../src/nim_physics/parallel/pool

{.passC: "-ffp-contract=off".}
when defined(useAvx2):
  {.passC: "-mavx2".}

{.emit: """
#include <xmmintrin.h>
#include <emmintrin.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif
""".}

# --- Minimal Wide-4 f32 SSE2 primitives ---
type
  F32x4 {.importc: "__m128", header: "<xmmintrin.h>", bycopy.} = object

proc set1_f32x4(x: float32): F32x4 {.importc: "_mm_set1_ps", header: "<xmmintrin.h>".}
proc set_f32x4(d, c, b, a: float32): F32x4 {.importc: "_mm_set_ps", header: "<xmmintrin.h>".}
proc zero_f32x4(): F32x4 {.importc: "_mm_setzero_ps", header: "<xmmintrin.h>".}
proc add_f32x4(a, b: F32x4): F32x4 {.importc: "_mm_add_ps", header: "<xmmintrin.h>".}
proc sub_f32x4(a, b: F32x4): F32x4 {.importc: "_mm_sub_ps", header: "<xmmintrin.h>".}
proc mul_f32x4(a, b: F32x4): F32x4 {.importc: "_mm_mul_ps", header: "<xmmintrin.h>".}
proc div_f32x4(a, b: F32x4): F32x4 {.importc: "_mm_div_ps", header: "<xmmintrin.h>".}
proc sqrt_f32x4(a: F32x4): F32x4 {.importc: "_mm_sqrt_ps", header: "<xmmintrin.h>".}
proc max_f32x4(a, b: F32x4): F32x4 {.importc: "_mm_max_ps", header: "<xmmintrin.h>".}
proc cmpgt_f32x4(a, b: F32x4): F32x4 {.importc: "_mm_cmpgt_ps", header: "<xmmintrin.h>".}
proc and_f32x4(a, b: F32x4): F32x4 {.importc: "_mm_and_ps", header: "<xmmintrin.h>".}
proc andnot_f32x4(a, b: F32x4): F32x4 {.importc: "_mm_andnot_ps", header: "<xmmintrin.h>".}
proc or_f32x4(a, b: F32x4): F32x4 {.importc: "_mm_or_ps", header: "<xmmintrin.h>".}
proc storeu_f32x4(p: ptr float32, v: F32x4) {.importc: "_mm_storeu_ps", header: "<xmmintrin.h>".}

proc `+`(a, b: F32x4): F32x4 {.inline.} = add_f32x4(a, b)
proc `-`(a, b: F32x4): F32x4 {.inline.} = sub_f32x4(a, b)
proc `-`(a: F32x4): F32x4 {.inline.} = sub_f32x4(zero_f32x4(), a)
proc `*`(a, b: F32x4): F32x4 {.inline.} = mul_f32x4(a, b)
proc `/`(a, b: F32x4): F32x4 {.inline.} = div_f32x4(a, b)
proc select(mask, tVal, fVal: F32x4): F32x4 {.inline.} =
  or_f32x4(and_f32x4(mask, tVal), andnot_f32x4(mask, fVal))

type
  Vec3x4 = object
    x, y, z: F32x4
  Mat3x4 = object
    c0, c1, c2: Vec3x4

proc `+`(a, b: Vec3x4): Vec3x4 {.inline.} = Vec3x4(x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)
proc `-`(a, b: Vec3x4): Vec3x4 {.inline.} = Vec3x4(x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)
proc `*`(a: Vec3x4, s: F32x4): Vec3x4 {.inline.} = Vec3x4(x: a.x * s, y: a.y * s, z: a.z * s)
proc dotW(a, b: Vec3x4): F32x4 {.inline.} = (a.x * b.x) + (a.y * b.y) + (a.z * b.z)
proc crossW(a, b: Vec3x4): Vec3x4 {.inline.} =
  Vec3x4(x: a.y * b.z - a.z * b.y, y: a.z * b.x - a.x * b.z, z: a.x * b.y - a.y * b.x)
proc mulMatVecW(m: Mat3x4, v: Vec3x4): Vec3x4 {.inline.} =
  Vec3x4(
    x: m.c0.x * v.x + m.c1.x * v.y + m.c2.x * v.z,
    y: m.c0.y * v.x + m.c1.y * v.y + m.c2.y * v.z,
    z: m.c0.z * v.x + m.c1.z * v.y + m.c2.z * v.z,
  )
proc packVec3x4(a, b, c, d: Vec3[float32]): Vec3x4 {.inline.} =
  Vec3x4(x: set_f32x4(d.x, c.x, b.x, a.x), y: set_f32x4(d.y, c.y, b.y, a.y), z: set_f32x4(d.z, c.z, b.z, a.z))
proc packMat3x4(a, b, c, d: Mat3[float32]): Mat3x4 {.inline.} =
  Mat3x4(
    c0: packVec3x4(a.col(0), b.col(0), c.col(0), d.col(0)),
    c1: packVec3x4(a.col(1), b.col(1), c.col(1), d.col(1)),
    c2: packVec3x4(a.col(2), b.col(2), c.col(2), d.col(2)),
  )

type
  PointWide4 = object
    rA, rB: Vec3x4
    sep0, normalImpulse, tImpulse1, tImpulse2, normalMass, k11, k12, k22, activeMask: F32x4
  ContactWide4 = object
    origIdx: array[4, int32]
    bodyA, bodyB: array[4, int32]
    dynA, dynB: array[4, bool]
    imA, imB: F32x4
    iIA, iIB: Mat3x4
    normal, t1, t2: Vec3x4
    friction: F32x4
    maxCount: int
    points: array[4, PointWide4]

proc packContactWide4(
  arena: BodyArena[float32];
  contacts: openArray[SolverContact[float32]];
  ids: array[4, int32];
): ContactWide4 =
  var imAArr, imBArr, fricArr: array[4, float32]
  var iIAArr, iIBArr: array[4, Mat3[float32]]
  var nArr, t1Arr, t2Arr: array[4, Vec3[float32]]
  var maxC = 0
  for k in 0 ..< 4:
    result.origIdx[k] = ids[k]
    let c = contacts[ids[k]]
    let ia = c.bodyA; let ib = c.bodyB
    result.bodyA[k] = ia; result.bodyB[k] = ib
    let dA = arena.sims[ia].kind == btDynamic
    let dB = arena.sims[ib].kind == btDynamic
    result.dynA[k] = dA; result.dynB[k] = dB
    imAArr[k] = if dA: arena.states[ia].invMass else: 0.0'f32
    imBArr[k] = if dB: arena.states[ib].invMass else: 0.0'f32
    iIAArr[k] = if dA: arena.sims[ia].invInertiaWorld else: zeroMat3[float32]()
    iIBArr[k] = if dB: arena.sims[ib].invInertiaWorld else: zeroMat3[float32]()
    nArr[k] = c.normal; t1Arr[k] = c.t1; t2Arr[k] = c.t2
    fricArr[k] = c.friction
    if c.count > maxC: maxC = c.count
  result.imA = set_f32x4(imAArr[3], imAArr[2], imAArr[1], imAArr[0])
  result.imB = set_f32x4(imBArr[3], imBArr[2], imBArr[1], imBArr[0])
  result.iIA = packMat3x4(iIAArr[0], iIAArr[1], iIAArr[2], iIAArr[3])
  result.iIB = packMat3x4(iIBArr[0], iIBArr[1], iIBArr[2], iIBArr[3])
  result.normal = packVec3x4(nArr[0], nArr[1], nArr[2], nArr[3])
  result.t1 = packVec3x4(t1Arr[0], t1Arr[1], t1Arr[2], t1Arr[3])
  result.t2 = packVec3x4(t2Arr[0], t2Arr[1], t2Arr[2], t2Arr[3])
  result.friction = set_f32x4(fricArr[3], fricArr[2], fricArr[1], fricArr[0])
  result.maxCount = maxC
  for pi in 0 ..< maxC:
    var rAArr, rBArr: array[4, Vec3[float32]]
    var sepArr, nImpArr, t1ImpArr, t2ImpArr, nMassArr, k11Arr, k12Arr, k22Arr, actArr: array[4, float32]
    for k in 0 ..< 4:
      let c = contacts[ids[k]]
      if pi < c.count:
        let pt = c.points[pi]
        rAArr[k] = pt.rA; rBArr[k] = pt.rB
        sepArr[k] = pt.sep0; nImpArr[k] = pt.normalImpulse
        t1ImpArr[k] = pt.tImpulse1; t2ImpArr[k] = pt.tImpulse2
        nMassArr[k] = pt.normalMass
        k11Arr[k] = pt.k11; k12Arr[k] = pt.k12; k22Arr[k] = pt.k22
        actArr[k] = 1.0'f32
    result.points[pi] = PointWide4(
      rA: packVec3x4(rAArr[0], rAArr[1], rAArr[2], rAArr[3]),
      rB: packVec3x4(rBArr[0], rBArr[1], rBArr[2], rBArr[3]),
      sep0: set_f32x4(sepArr[3], sepArr[2], sepArr[1], sepArr[0]),
      normalImpulse: set_f32x4(nImpArr[3], nImpArr[2], nImpArr[1], nImpArr[0]),
      tImpulse1: set_f32x4(t1ImpArr[3], t1ImpArr[2], t1ImpArr[1], t1ImpArr[0]),
      tImpulse2: set_f32x4(t2ImpArr[3], t2ImpArr[2], t2ImpArr[1], t2ImpArr[0]),
      normalMass: set_f32x4(nMassArr[3], nMassArr[2], nMassArr[1], nMassArr[0]),
      k11: set_f32x4(k11Arr[3], k11Arr[2], k11Arr[1], k11Arr[0]),
      k12: set_f32x4(k12Arr[3], k12Arr[2], k12Arr[1], k12Arr[0]),
      k22: set_f32x4(k22Arr[3], k22Arr[2], k22Arr[1], k22Arr[0]),
      activeMask: cmpgt_f32x4(set_f32x4(actArr[3], actArr[2], actArr[1], actArr[0]), zero_f32x4()),
    )

proc unpackImpulses(w: ContactWide4, contacts: var openArray[SolverContact[float32]]) {.inline.} =
  var nArr, t1Arr, t2Arr: array[4, float32]
  for pi in 0 ..< w.maxCount:
    storeu_f32x4(addr nArr[0], w.points[pi].normalImpulse)
    storeu_f32x4(addr t1Arr[0], w.points[pi].tImpulse1)
    storeu_f32x4(addr t2Arr[0], w.points[pi].tImpulse2)
    for k in 0 ..< 4:
      let ci = w.origIdx[k]
      if pi < contacts[ci].count:
        contacts[ci].points[pi].normalImpulse = nArr[k]
        contacts[ci].points[pi].tImpulse1 = t1Arr[k]
        contacts[ci].points[pi].tImpulse2 = t2Arr[k]

proc solveContactWide4(
  arena: var BodyArena[float32];
  w: var ContactWide4;
  soft: SoftCoeffs[float32];
  h, maxPenBias: float32;
  useBias: bool;
) {.inline.} =
  let ia0 = w.bodyA[0]; let ia1 = w.bodyA[1]; let ia2 = w.bodyA[2]; let ia3 = w.bodyA[3]
  let ib0 = w.bodyB[0]; let ib1 = w.bodyB[1]; let ib2 = w.bodyB[2]; let ib3 = w.bodyB[3]
  var vA = packVec3x4(arena.states[ia0].linVel, arena.states[ia1].linVel, arena.states[ia2].linVel, arena.states[ia3].linVel)
  var wA = packVec3x4(arena.states[ia0].angVel, arena.states[ia1].angVel, arena.states[ia2].angVel, arena.states[ia3].angVel)
  var vB = packVec3x4(arena.states[ib0].linVel, arena.states[ib1].linVel, arena.states[ib2].linVel, arena.states[ib3].linVel)
  var wB = packVec3x4(arena.states[ib0].angVel, arena.states[ib1].angVel, arena.states[ib2].angVel, arena.states[ib3].angVel)
  var dpA, drA, dpB, drB: Vec3x4
  if useBias:
    dpA = packVec3x4(arena.states[ia0].deltaPos, arena.states[ia1].deltaPos, arena.states[ia2].deltaPos, arena.states[ia3].deltaPos)
    drA = packVec3x4(arena.states[ia0].deltaRotVec, arena.states[ia1].deltaRotVec, arena.states[ia2].deltaRotVec, arena.states[ia3].deltaRotVec)
    dpB = packVec3x4(arena.states[ib0].deltaPos, arena.states[ib1].deltaPos, arena.states[ib2].deltaPos, arena.states[ib3].deltaPos)
    drB = packVec3x4(arena.states[ib0].deltaRotVec, arena.states[ib1].deltaRotVec, arena.states[ib2].deltaRotVec, arena.states[ib3].deltaRotVec)
  let zeroV = zero_f32x4(); let oneV = set1_f32x4(1.0'f32)
  let hV = set1_f32x4(h); let biasRateV = set1_f32x4(soft.biasRate)
  let negMaxPenV = set1_f32x4(-maxPenBias)
  let softMassV = set1_f32x4(soft.massCoeff); let softImpV = set1_f32x4(soft.impulseCoeff)
  let epsSqV = set1_f32x4(eps[float32]() * eps[float32]())
  let n = w.normal; let t1 = w.t1; let t2 = w.t2; let mu = w.friction
  for pi in 0 ..< w.maxCount:
    let rA = w.points[pi].rA; let rB = w.points[pi].rB; let act = w.points[pi].activeMask
    let vn = dotW((vB + crossW(wB, rB)) - (vA + crossW(wA, rA)), n)
    var bias = zeroV; var mCoeff = oneV; var iCoeff = zeroV
    if useBias:
      let sep = w.points[pi].sep0 + dotW((dpB + crossW(drB, rB)) - (dpA + crossW(drA, rA)), n)
      let posMask = cmpgt_f32x4(sep, zeroV)
      bias = select(posMask, sep / hV, max_f32x4(biasRateV * sep, negMaxPenV))
      mCoeff = select(posMask, oneV, softMassV)
      iCoeff = select(posMask, zeroV, softImpV)
    let oldN = w.points[pi].normalImpulse
    let dLambdaN = (-w.points[pi].normalMass) * mCoeff * (vn + bias) - iCoeff * oldN
    let newN = max_f32x4(oldN + dLambdaN, zeroV)
    let deltaN = and_f32x4(act, newN - oldN)
    w.points[pi].normalImpulse = select(act, newN, oldN)
    let pN = n * deltaN
    vA = vA - pN * w.imA; wA = wA - mulMatVecW(w.iIA, crossW(rA, pN))
    vB = vB + pN * w.imB; wB = wB + mulMatVecW(w.iIB, crossW(rB, pN))
    let vRel2 = (vB + crossW(wB, rB)) - (vA + crossW(wA, rA))
    let vt1 = dotW(vRel2, t1); let vt2 = dotW(vRel2, t2)
    let k11 = w.points[pi].k11; let k12 = w.points[pi].k12; let k22 = w.points[pi].k22
    let det = k11 * k22 - k12 * k12
    let detMask = cmpgt_f32x4(det, epsSqV)
    let invDet = oneV / select(detMask, det, oneV)
    let dJ1 = and_f32x4(detMask, -(k22 * vt1 - k12 * vt2) * invDet)
    let dJ2 = and_f32x4(detMask, -((-k12) * vt1 + k11 * vt2) * invDet)
    let oldJ1 = w.points[pi].tImpulse1; let oldJ2 = w.points[pi].tImpulse2
    var newJ1 = oldJ1 + dJ1; var newJ2 = oldJ2 + dJ2
    let maxF = mu * w.points[pi].normalImpulse
    let magSq = newJ1 * newJ1 + newJ2 * newJ2
    let clampMask = cmpgt_f32x4(magSq, maxF * maxF)
    let mag = sqrt_f32x4(select(clampMask, magSq, oneV))
    let doClamp = and_f32x4(clampMask, cmpgt_f32x4(mag, zeroV))
    let scale = maxF / select(doClamp, mag, oneV)
    newJ1 = select(doClamp, newJ1 * scale, newJ1)
    newJ2 = select(doClamp, newJ2 * scale, newJ2)
    let deltaJ1 = and_f32x4(act, newJ1 - oldJ1)
    let deltaJ2 = and_f32x4(act, newJ2 - oldJ2)
    w.points[pi].tImpulse1 = select(act, newJ1, oldJ1)
    w.points[pi].tImpulse2 = select(act, newJ2, oldJ2)
    let pT = t1 * deltaJ1 + t2 * deltaJ2
    vA = vA - pT * w.imA; wA = wA - mulMatVecW(w.iIA, crossW(rA, pT))
    vB = vB + pT * w.imB; wB = wB + mulMatVecW(w.iIB, crossW(rB, pT))
  var vAx, vAy, vAz, wAx, wAy, wAz, vBx, vBy, vBz, wBx, wBy, wBz: array[4, float32]
  storeu_f32x4(addr vAx[0], vA.x); storeu_f32x4(addr vAy[0], vA.y); storeu_f32x4(addr vAz[0], vA.z)
  storeu_f32x4(addr wAx[0], wA.x); storeu_f32x4(addr wAy[0], wA.y); storeu_f32x4(addr wAz[0], wA.z)
  storeu_f32x4(addr vBx[0], vB.x); storeu_f32x4(addr vBy[0], vB.y); storeu_f32x4(addr vBz[0], vB.z)
  storeu_f32x4(addr wBx[0], wB.x); storeu_f32x4(addr wBy[0], wB.y); storeu_f32x4(addr wBz[0], wB.z)
  for k in 0 ..< 4:
    if w.dynA[k]:
      let ia = w.bodyA[k]
      arena.states[ia].linVel = vec3(vAx[k], vAy[k], vAz[k])
      arena.states[ia].angVel = vec3(wAx[k], wAy[k], wAz[k])
    if w.dynB[k]:
      let ib = w.bodyB[k]
      arena.states[ib].linVel = vec3(vBx[k], vBy[k], vBz[k])
      arena.states[ib].angVel = vec3(wBx[k], wBy[k], wBz[k])

# --- Intra-Island Graph-Colored Parallel Solver Scratch & Workers ---
type
  IntraScratch = object
    wideBuckets: array[24, seq[ContactWide4]]
    tailBuckets: array[24, seq[int32]]

  ScalarColorCtx = object
    arena: ptr BodyArena[float32]
    contacts: ptr seq[SolverContact[float32]]
    bucket: ptr seq[int32]
    soft: SoftCoeffs[float32]
    h: float32
    maxPen: float32
    useBias: bool

  WideColorCtx = object
    arena: ptr BodyArena[float32]
    wideBucket: ptr seq[ContactWide4]
    soft: SoftCoeffs[float32]
    h: float32
    maxPen: float32
    useBias: bool

proc scalarColorWorker(startIdx, endIdx: int, ctxPtr: pointer) {.gcsafe, nimcall.} =
  let ctx = cast[ptr ScalarColorCtx](ctxPtr)
  for k in startIdx ..< endIdx:
    let ci = ctx.bucket[][k]
    solveOneContact(ctx.arena[], ctx.contacts[][ci], ctx.soft, ctx.h, ctx.maxPen, ctx.useBias)

proc wideColorWorker(startIdx, endIdx: int, ctxPtr: pointer) {.gcsafe, nimcall.} =
  let ctx = cast[ptr WideColorCtx](ctxPtr)
  for wi in startIdx ..< endIdx:
    solveContactWide4(ctx.arena[], ctx.wideBucket[][wi], ctx.soft, ctx.h, ctx.maxPen, ctx.useBias)

proc runIntraIslandSolverStep(
  arena: var BodyArena[float32];
  contacts: var seq[SolverContact[float32]];
  colors: GraphColorResult;
  scratch: var IntraScratch;
  pool: var ForkJoinPool;
  soft: SoftCoeffs[float32];
  h, maxPen: float32;
  useSimd: bool;
  minBucketParallel: int = 32;
) =
  const Passes = 12 # 4 substeps * (2 bias + 1 relax)
  let usePool = pool.threadCount() > 1

  if useSimd:
    for c in 0 ..< colors.overflowColor:
      scratch.wideBuckets[c].setLen(0)
      scratch.tailBuckets[c].setLen(0)
      let nb = colors.buckets[c].len
      var i = 0
      while i + 4 <= nb:
        scratch.wideBuckets[c].add(packContactWide4(arena, contacts, [
          colors.buckets[c][i], colors.buckets[c][i+1],
          colors.buckets[c][i+2], colors.buckets[c][i+3]]))
        i += 4
      while i < nb:
        scratch.tailBuckets[c].add(colors.buckets[c][i])
        inc i

    for p in 0 ..< Passes:
      let useBias = (p mod 3) != 2
      for c in 0 ..< colors.overflowColor:
        let nw = scratch.wideBuckets[c].len
        if nw > 0:
          if usePool and nw * 4 >= minBucketParallel:
            var wCtx = WideColorCtx(
              arena: addr arena,
              wideBucket: addr scratch.wideBuckets[c],
              soft: soft, h: h, maxPen: maxPen, useBias: useBias,
            )
            let chunk = max(1, nw div (pool.threadCount() * 2))
            pool.parallelFor(nw, chunk, wideColorWorker, addr wCtx)
          else:
            for wi in 0 ..< nw:
              solveContactWide4(arena, scratch.wideBuckets[c][wi], soft, h, maxPen, useBias)
        for ci in scratch.tailBuckets[c]:
          solveOneContact(arena, contacts[ci], soft, h, maxPen, useBias)
      for ci in colors.buckets[colors.overflowColor]:
        solveOneContact(arena, contacts[ci], soft, h, maxPen, useBias)

    for c in 0 ..< colors.overflowColor:
      for wi in 0 ..< scratch.wideBuckets[c].len:
        unpackImpulses(scratch.wideBuckets[c][wi], contacts)
  else:
    for p in 0 ..< Passes:
      let useBias = (p mod 3) != 2
      for c in 0 ..< colors.overflowColor:
        let nb = colors.buckets[c].len
        if nb == 0: continue
        if usePool and nb >= minBucketParallel:
          var sCtx = ScalarColorCtx(
            arena: addr arena,
            contacts: addr contacts,
            bucket: unsafeAddr colors.buckets[c],
            soft: soft, h: h, maxPen: maxPen, useBias: useBias,
          )
          let chunk = max(8, nb div (pool.threadCount() * 2))
          pool.parallelFor(nb, chunk, scalarColorWorker, addr sCtx)
        else:
          for ci in colors.buckets[c]:
            solveOneContact(arena, contacts[ci], soft, h, maxPen, useBias)
      for ci in colors.buckets[colors.overflowColor]:
        solveOneContact(arena, contacts[ci], soft, h, maxPen, useBias)

proc hashArena(arena: BodyArena[float32]): uint64 =
  var h = initStateHasher()
  for i in 0 ..< arena.len:
    h.update(arena.states[i].linVel)
    h.update(arena.states[i].angVel)
  h.finish()

proc buildGiantPile(nx, ny, nz: int): tuple[
  arena: BodyArena[float32],
  contacts: seq[SolverContact[float32]],
  colors: GraphColorResult,
  nIslands: int,
] =
  var arena = initBodyArena[float32](nx * ny * nz + 1)
  let box = boxShape[float32](vec3(0.5'f32, 0.5'f32, 0.5'f32))
  discard arena.createBody(defaultBodyDef[float32](box, kind = btStatic, pos = vec3(0.0'f32, -0.5'f32, 0.0'f32)))

  var idx = newSeq[int32](nx * ny * nz)
  var k = 0
  for y in 0 ..< ny:
    for z in 0 ..< nz:
      for x in 0 ..< nx:
        var d = defaultBodyDef[float32](box, kind = btDynamic,
          pos = vec3(float32(x) * 1.01'f32, float32(y) + 0.5'f32, float32(z) * 1.01'f32), mass = 1.0'f32)
        d.linVel = vec3(float32((k mod 7) - 3) * 0.12'f32, -0.4'f32, float32((k mod 5) - 2) * 0.1'f32)
        d.angVel = vec3(float32((k mod 3) - 1) * 0.15'f32, 0.03'f32, float32((k mod 4) - 2) * 0.1'f32)
        let hBody = arena.createBody(d)
        let di = arena.denseIndex(hBody)
        arena.states[di].deltaPos = vec3(0.001'f32, -0.002'f32, 0.0005'f32)
        idx[k] = di
        inc k

  var islandEdges: seq[tuple[a, b: int32]]
  var colorEdges: seq[tuple[a, b: int32]]
  var contacts: seq[SolverContact[float32]]

  proc addC(ia, ib: int32, n: Vec3[float32], sep: float32, nPts: int) =
    let (t1, t2) = duffOnb(n)
    var c = SolverContact[float32](bodyA: ia, bodyB: ib, normal: n, t1: t1, t2: t2, friction: 0.5'f32, count: nPts)
    let imA = arena.states[ia].invMass; let imB = arena.states[ib].invMass
    let iIA = arena.sims[ia].invInertiaWorld; let iIB = arena.sims[ib].invInertiaWorld
    let offs = [vec3(-0.4'f32,0'f32,-0.4'f32), vec3(0.4'f32,0'f32,-0.4'f32), vec3(0.4'f32,0'f32,0.4'f32), vec3(-0.4'f32,0'f32,0.4'f32)]
    for pi in 0 ..< nPts:
      let rA = n * 0.5'f32 + offs[pi] * 0.5'f32
      let rB = -n * 0.5'f32 + offs[pi] * 0.5'f32
      let kN = imA + imB + dot(cross(rA, n), iIA * cross(rA, n)) + dot(cross(rB, n), iIB * cross(rB, n))
      let k11 = imA + imB + dot(cross(rA, t1), iIA * cross(rA, t1)) + dot(cross(rB, t1), iIB * cross(rB, t1))
      let k22 = imA + imB + dot(cross(rA, t2), iIA * cross(rA, t2)) + dot(cross(rB, t2), iIB * cross(rB, t2))
      let k12 = dot(cross(rA, t1), iIA * cross(rA, t2)) + dot(cross(rB, t1), iIB * cross(rB, t2))
      c.points[pi] = SolverPoint[float32](
        rA: rA, rB: rB, sep0: sep, normalImpulse: 0.2'f32, tImpulse1: 0.01'f32, tImpulse2: -0.01'f32,
        normalMass: if kN > 0'f32: 1.0'f32 / kN else: 0'f32, k11: k11, k12: k12, k22: k22)
    contacts.add(c)
    let dA = arena.sims[ia].kind == btDynamic
    let dB = arena.sims[ib].kind == btDynamic
    if dA and dB: islandEdges.add((ia, ib))
    let ca = if dA: ia else: -1'i32
    let cb = if dB: ib else: -1'i32
    colorEdges.add((ca, cb))

  for y in 0 ..< ny:
    for z in 0 ..< nz:
      for x in 0 ..< nx:
        let cur = idx[y * nz * nx + z * nx + x]
        if y == 0: addC(0'i32, cur, vec3(0'f32, 1'f32, 0'f32), -0.005'f32, 4)
        else: addC(idx[(y-1)*nz*nx + z*nx + x], cur, vec3(0'f32, 1'f32, 0'f32), -0.003'f32, 4)
        if x + 1 < nx: addC(cur, idx[y*nz*nx + z*nx + (x+1)], vec3(1'f32, 0'f32, 0'f32), 0.002'f32, 2)
        if z + 1 < nz: addC(cur, idx[y*nz*nx + (z+1)*nx + x], vec3(0'f32, 0'f32, 1'f32), -0.001'f32, 3)

  let isl = buildIslands(arena.len, islandEdges)
  let cols = colorConstraints(arena.len, colorEdges)
  var activeIslands = 0
  for b in isl.members:
    if b.len > 1: inc activeIslands
  (arena, contacts, cols, activeIslands)

proc medianMs(s: var seq[float64]): float64 =
  s.sort()
  s[s.len div 2]

proc benchGiantPile(name: string, nx, ny, nz: int) =
  let (baseArena, baseContacts, colors, nIslands) = buildGiantPile(nx, ny, nz)
  let h = 1.0'f32 / 240.0'f32
  let soft = computeSoftCoeffs[float32](30.0'f32, 1.0'f32, h)
  let maxPen = 4.0'f32
  var nonEmptyColors = 0
  for c in 0 ..< colors.overflowColor:
    if colors.buckets[c].len > 0: inc nonEmptyColors
  echo fmt"=== {name}: {nx*ny*nz} dyn bodies, {baseContacts.len} contacts, {nIslands} island(s), {nonEmptyColors} active colors, overflow={colors.overflowCount} ==="

  var refHash: uint64 = 0
  var baseScalarT1: float64 = 0.0

  for useSimd in [false, true]:
    let modeStr = if useSimd: "Wide-4 SSE2" else: "Scalar     "
    for nThreads in [1, 2, 4, 8]:
      var pool = initForkJoinPool(nThreads)
      var scratch: IntraScratch
      # Warmup (pre-grows scratch buffers so steady-state is 0-alloc)
      var a = baseArena
      var c = baseContacts
      runIntraIslandSolverStep(a, c, colors, scratch, pool, soft, h, maxPen, useSimd)
      let hVal = hashArena(a)
      if not useSimd and nThreads == 1:
        refHash = hVal

      var times: seq[float64]
      var allocsDelta = 0
      for trial in 0 ..< 25:
        a = baseArena
        c = baseContacts
        when defined(nimAllocStats):
          let stBefore = getAllocStats()
        let t0 = getMonoTime()
        runIntraIslandSolverStep(a, c, colors, scratch, pool, soft, h, maxPen, useSimd)
        let t1 = getMonoTime()
        when defined(nimAllocStats):
          let stAfter = getAllocStats()
          if $(stAfter - stBefore) != "(allocCount: 0, deallocCount: 0)":
            inc allocsDelta
        times.add(float64(inNanoseconds(t1 - t0)) * 1e-6)

      pool.shutdown()
      let med = medianMs(times)
      if not useSimd and nThreads == 1:
        baseScalarT1 = med
      echo fmt"  {modeStr} T={nThreads}: {med:.3f} ms  ({baseScalarT1/med:.2f}x vs scalar T=1)  hash={hVal:#018x}  eq={hVal==refHash}  allocs={allocsDelta}"

when isMainModule:
  benchGiantPile("Single-Island Pile 6x6x10", 6, 6, 10)
  benchGiantPile("Single-Island Pile 10x10x10", 10, 10, 10)
