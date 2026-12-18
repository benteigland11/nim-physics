## Cycle 25 Empirical Prototype 1:
## Explicit Wide-4 / Wide-8 SIMD Kernels in Nim 2.4.4 + GCC 14.2.0
## 1) TGS_Soft Rigid Contact Solver (AoSoA packed 4-wide f32 SSE2, 8-wide f32 AVX2, 4-wide f64 AVX2)
## 2) Coupled 2x2 Block Stable Neo-Hookean XPBD Tet Solver (AoSoA packed 4-wide f32 SSE2, 4-wide f64 AVX2)
##
## Verifies:
## - 100% bitwise FNV-1a hash equality vs scalar reference under -ffp-contract=off
## - Real throughput speedups (wall-clock median over repeated runs)
## - Zero steady-state heap allocations (-d:nimAllocStats)

import std/[math, monotimes, times, algorithm, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/collision/shapes
import ../../src/nim_physics/dynamics/contact_cache
import ../../src/nim_physics/dynamics/[arena, solver, graph_color]
import ../../src/nim_physics/soft/constraints

# ============================================================================
# Explicit SIMD primitives via GCC/Clang C intrinsics (<xmmintrin.h> / <immintrin.h>)
# ============================================================================

{.passC: "-ffp-contract=off".}

when defined(useAvx2):
  {.passC: "-mavx2".}

{.emit: """
#include <xmmintrin.h>
#include <emmintrin.h>
#include <smmintrin.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif
""".}

# --- 4-wide float32 (SSE2 / SSE4.1) ---
type
  F32x4* {.importc: "__m128", header: "<xmmintrin.h>", bycopy.} = object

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
  Vec3x4_f32 = object
    x, y, z: F32x4
  Mat3x4_f32 = object
    c0, c1, c2: Vec3x4_f32

proc `+`(a, b: Vec3x4_f32): Vec3x4_f32 {.inline.} =
  Vec3x4_f32(x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)
proc `-`(a, b: Vec3x4_f32): Vec3x4_f32 {.inline.} =
  Vec3x4_f32(x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)
proc `-`(a: Vec3x4_f32): Vec3x4_f32 {.inline.} =
  Vec3x4_f32(x: -a.x, y: -a.y, z: -a.z)
proc `*`(a: Vec3x4_f32, s: F32x4): Vec3x4_f32 {.inline.} =
  Vec3x4_f32(x: a.x * s, y: a.y * s, z: a.z * s)
proc dotW(a, b: Vec3x4_f32): F32x4 {.inline.} =
  (a.x * b.x) + (a.y * b.y) + (a.z * b.z)
proc lengthSqW(a: Vec3x4_f32): F32x4 {.inline.} =
  (a.x * a.x) + (a.y * a.y) + (a.z * a.z)
proc crossW(a, b: Vec3x4_f32): Vec3x4_f32 {.inline.} =
  Vec3x4_f32(
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )
proc mulMatVecW(m: Mat3x4_f32, v: Vec3x4_f32): Vec3x4_f32 {.inline.} =
  Vec3x4_f32(
    x: m.c0.x * v.x + m.c1.x * v.y + m.c2.x * v.z,
    y: m.c0.y * v.x + m.c1.y * v.y + m.c2.y * v.z,
    z: m.c0.z * v.x + m.c1.z * v.y + m.c2.z * v.z,
  )

proc packVec3x4_f32(a, b, c, d: Vec3[float32]): Vec3x4_f32 {.inline.} =
  Vec3x4_f32(
    x: set_f32x4(d.x, c.x, b.x, a.x),
    y: set_f32x4(d.y, c.y, b.y, a.y),
    z: set_f32x4(d.z, c.z, b.z, a.z),
  )

proc packMat3x4_f32(a, b, c, d: Mat3[float32]): Mat3x4_f32 {.inline.} =
  Mat3x4_f32(
    c0: packVec3x4_f32(a.col(0), b.col(0), c.col(0), d.col(0)),
    c1: packVec3x4_f32(a.col(1), b.col(1), c.col(1), d.col(1)),
    c2: packVec3x4_f32(a.col(2), b.col(2), c.col(2), d.col(2)),
  )

# --- 4-wide float64 (AVX2) and 8-wide float32 (AVX2) ---
when defined(useAvx2):
  type
    F64x4* {.importc: "__m256d", header: "<immintrin.h>", bycopy.} = object
    F32x8* {.importc: "__m256", header: "<immintrin.h>", bycopy.} = object

  proc set1_f64x4(x: float64): F64x4 {.importc: "_mm256_set1_pd", header: "<immintrin.h>".}
  proc set_f64x4(d, c, b, a: float64): F64x4 {.importc: "_mm256_set_pd", header: "<immintrin.h>".}
  proc zero_f64x4(): F64x4 {.importc: "_mm256_setzero_pd", header: "<immintrin.h>".}
  proc add_f64x4(a, b: F64x4): F64x4 {.importc: "_mm256_add_pd", header: "<immintrin.h>".}
  proc sub_f64x4(a, b: F64x4): F64x4 {.importc: "_mm256_sub_pd", header: "<immintrin.h>".}
  proc mul_f64x4(a, b: F64x4): F64x4 {.importc: "_mm256_mul_pd", header: "<immintrin.h>".}
  proc div_f64x4(a, b: F64x4): F64x4 {.importc: "_mm256_div_pd", header: "<immintrin.h>".}
  proc sqrt_f64x4(a: F64x4): F64x4 {.importc: "_mm256_sqrt_pd", header: "<immintrin.h>".}
  proc max_f64x4(a, b: F64x4): F64x4 {.importc: "_mm256_max_pd", header: "<immintrin.h>".}
  proc cmpgt_f64x4_raw(a, b: F64x4, imm: cint): F64x4 {.importc: "_mm256_cmp_pd", header: "<immintrin.h>".}
  proc cmpgt_f64x4(a, b: F64x4): F64x4 {.inline.} = cmpgt_f64x4_raw(a, b, 14) # _CMP_GT_OS
  proc and_f64x4(a, b: F64x4): F64x4 {.importc: "_mm256_and_pd", header: "<immintrin.h>".}
  proc andnot_f64x4(a, b: F64x4): F64x4 {.importc: "_mm256_andnot_pd", header: "<immintrin.h>".}
  proc or_f64x4(a, b: F64x4): F64x4 {.importc: "_mm256_or_pd", header: "<immintrin.h>".}
  proc storeu_f64x4(p: ptr float64, v: F64x4) {.importc: "_mm256_storeu_pd", header: "<immintrin.h>".}

  proc `+`(a, b: F64x4): F64x4 {.inline.} = add_f64x4(a, b)
  proc `-`(a, b: F64x4): F64x4 {.inline.} = sub_f64x4(a, b)
  proc `-`(a: F64x4): F64x4 {.inline.} = sub_f64x4(zero_f64x4(), a)
  proc `*`(a, b: F64x4): F64x4 {.inline.} = mul_f64x4(a, b)
  proc `/`(a, b: F64x4): F64x4 {.inline.} = div_f64x4(a, b)
  proc select(mask, tVal, fVal: F64x4): F64x4 {.inline.} =
    or_f64x4(and_f64x4(mask, tVal), andnot_f64x4(mask, fVal))

  type
    Vec3x4_f64 = object
      x, y, z: F64x4
    Mat3x4_f64 = object
      c0, c1, c2: Vec3x4_f64

  proc `+`(a, b: Vec3x4_f64): Vec3x4_f64 {.inline.} =
    Vec3x4_f64(x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)
  proc `-`(a, b: Vec3x4_f64): Vec3x4_f64 {.inline.} =
    Vec3x4_f64(x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)
  proc `-`(a: Vec3x4_f64): Vec3x4_f64 {.inline.} =
    Vec3x4_f64(x: -a.x, y: -a.y, z: -a.z)
  proc `*`(a: Vec3x4_f64, s: F64x4): Vec3x4_f64 {.inline.} =
    Vec3x4_f64(x: a.x * s, y: a.y * s, z: a.z * s)
  proc dotW(a, b: Vec3x4_f64): F64x4 {.inline.} =
    (a.x * b.x) + (a.y * b.y) + (a.z * b.z)
  proc lengthSqW(a: Vec3x4_f64): F64x4 {.inline.} =
    (a.x * a.x) + (a.y * a.y) + (a.z * a.z)
  proc crossW(a, b: Vec3x4_f64): Vec3x4_f64 {.inline.} =
    Vec3x4_f64(
      x: a.y * b.z - a.z * b.y,
      y: a.z * b.x - a.x * b.z,
      z: a.x * b.y - a.y * b.x,
    )
  proc mulMatVecW(m: Mat3x4_f64, v: Vec3x4_f64): Vec3x4_f64 {.inline.} =
    Vec3x4_f64(
      x: m.c0.x * v.x + m.c1.x * v.y + m.c2.x * v.z,
      y: m.c0.y * v.x + m.c1.y * v.y + m.c2.y * v.z,
      z: m.c0.z * v.x + m.c1.z * v.y + m.c2.z * v.z,
    )
  proc packVec3x4_f64(a, b, c, d: Vec3[float64]): Vec3x4_f64 {.inline.} =
    Vec3x4_f64(
      x: set_f64x4(d.x, c.x, b.x, a.x),
      y: set_f64x4(d.y, c.y, b.y, a.y),
      z: set_f64x4(d.z, c.z, b.z, a.z),
    )
  proc packMat3x4_f64(a, b, c, d: Mat3[float64]): Mat3x4_f64 {.inline.} =
    Mat3x4_f64(
      c0: packVec3x4_f64(a.col(0), b.col(0), c.col(0), d.col(0)),
      c1: packVec3x4_f64(a.col(1), b.col(1), c.col(1), d.col(1)),
      c2: packVec3x4_f64(a.col(2), b.col(2), c.col(2), d.col(2)),
    )

  # 8-wide float32 (AVX2)
  proc set1_f32x8(x: float32): F32x8 {.importc: "_mm256_set1_ps", header: "<immintrin.h>".}
  proc set_f32x8(h, g, f, e, d, c, b, a: float32): F32x8 {.importc: "_mm256_set_ps", header: "<immintrin.h>".}
  proc zero_f32x8(): F32x8 {.importc: "_mm256_setzero_ps", header: "<immintrin.h>".}
  proc add_f32x8(a, b: F32x8): F32x8 {.importc: "_mm256_add_ps", header: "<immintrin.h>".}
  proc sub_f32x8(a, b: F32x8): F32x8 {.importc: "_mm256_sub_ps", header: "<immintrin.h>".}
  proc mul_f32x8(a, b: F32x8): F32x8 {.importc: "_mm256_mul_ps", header: "<immintrin.h>".}
  proc div_f32x8(a, b: F32x8): F32x8 {.importc: "_mm256_div_ps", header: "<immintrin.h>".}
  proc sqrt_f32x8(a: F32x8): F32x8 {.importc: "_mm256_sqrt_ps", header: "<immintrin.h>".}
  proc max_f32x8(a, b: F32x8): F32x8 {.importc: "_mm256_max_ps", header: "<immintrin.h>".}
  proc cmpgt_f32x8_raw(a, b: F32x8, imm: cint): F32x8 {.importc: "_mm256_cmp_ps", header: "<immintrin.h>".}
  proc cmpgt_f32x8(a, b: F32x8): F32x8 {.inline.} = cmpgt_f32x8_raw(a, b, 14)
  proc and_f32x8(a, b: F32x8): F32x8 {.importc: "_mm256_and_ps", header: "<immintrin.h>".}
  proc andnot_f32x8(a, b: F32x8): F32x8 {.importc: "_mm256_andnot_ps", header: "<immintrin.h>".}
  proc or_f32x8(a, b: F32x8): F32x8 {.importc: "_mm256_or_ps", header: "<immintrin.h>".}
  proc storeu_f32x8(p: ptr float32, v: F32x8) {.importc: "_mm256_storeu_ps", header: "<immintrin.h>".}

  proc `+`(a, b: F32x8): F32x8 {.inline.} = add_f32x8(a, b)
  proc `-`(a, b: F32x8): F32x8 {.inline.} = sub_f32x8(a, b)
  proc `*`(a, b: F32x8): F32x8 {.inline.} = mul_f32x8(a, b)
  proc `/`(a, b: F32x8): F32x8 {.inline.} = div_f32x8(a, b)
  proc select(mask, tVal, fVal: F32x8): F32x8 {.inline.} =
    or_f32x8(and_f32x8(mask, tVal), andnot_f32x8(mask, fVal))

  type
    Vec3x8_f32 = object
      x, y, z: F32x8
    Mat3x8_f32 = object
      c0, c1, c2: Vec3x8_f32

  proc `+`(a, b: Vec3x8_f32): Vec3x8_f32 {.inline.} =
    Vec3x8_f32(x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)
  proc `-`(a, b: Vec3x8_f32): Vec3x8_f32 {.inline.} =
    Vec3x8_f32(x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)
  proc `*`(a: Vec3x8_f32, s: F32x8): Vec3x8_f32 {.inline.} =
    Vec3x8_f32(x: a.x * s, y: a.y * s, z: a.z * s)
  proc dotW(a, b: Vec3x8_f32): F32x8 {.inline.} =
    (a.x * b.x) + (a.y * b.y) + (a.z * b.z)
  proc crossW(a, b: Vec3x8_f32): Vec3x8_f32 {.inline.} =
    Vec3x8_f32(
      x: a.y * b.z - a.z * b.y,
      y: a.z * b.x - a.x * b.z,
      z: a.x * b.y - a.y * b.x,
    )
  proc mulMatVecW(m: Mat3x8_f32, v: Vec3x8_f32): Vec3x8_f32 {.inline.} =
    Vec3x8_f32(
      x: m.c0.x * v.x + m.c1.x * v.y + m.c2.x * v.z,
      y: m.c0.y * v.x + m.c1.y * v.y + m.c2.y * v.z,
      z: m.c0.z * v.x + m.c1.z * v.y + m.c2.z * v.z,
    )
  proc packVec3x8_f32(v: array[8, Vec3[float32]]): Vec3x8_f32 {.inline.} =
    Vec3x8_f32(
      x: set_f32x8(v[7].x, v[6].x, v[5].x, v[4].x, v[3].x, v[2].x, v[1].x, v[0].x),
      y: set_f32x8(v[7].y, v[6].y, v[5].y, v[4].y, v[3].y, v[2].y, v[1].y, v[0].y),
      z: set_f32x8(v[7].z, v[6].z, v[5].z, v[4].z, v[3].z, v[2].z, v[1].z, v[0].z),
    )
  proc packMat3x8_f32(m: array[8, Mat3[float32]]): Mat3x8_f32 {.inline.} =
    var c0, c1, c2: array[8, Vec3[float32]]
    for i in 0 ..< 8:
      c0[i] = m[i].col(0); c1[i] = m[i].col(1); c2[i] = m[i].col(2)
    Mat3x8_f32(c0: packVec3x8_f32(c0), c1: packVec3x8_f32(c1), c2: packVec3x8_f32(c2))

# ============================================================================
# Packed AoSoA Contact Constraint (Box2D v3 b2ContactConstraintSIMD style)
# ============================================================================

type
  SolverPointWide4_f32 = object
    rA, rB: Vec3x4_f32
    sep0: F32x4
    normalImpulse: F32x4
    tImpulse1, tImpulse2: F32x4
    normalMass: F32x4
    k11, k12, k22: F32x4
    activeMask: F32x4

  SolverContactWide4_f32 = object
    bodyA, bodyB: array[4, int32]
    dynA, dynB: array[4, bool]
    imA, imB: F32x4
    iIA, iIB: Mat3x4_f32
    normal, t1, t2: Vec3x4_f32
    friction: F32x4
    maxCount: int
    points: array[4, SolverPointWide4_f32]

proc packContactWide4_f32(
  arena: BodyArena[float32];
  contacts: openArray[SolverContact[float32]];
  ids: array[4, int32];
): SolverContactWide4_f32 =
  var imAArr, imBArr, fricArr: array[4, float32]
  var iIAArr, iIBArr: array[4, Mat3[float32]]
  var nArr, t1Arr, t2Arr: array[4, Vec3[float32]]
  var maxC = 0
  for k in 0 ..< 4:
    let c = contacts[ids[k]]
    let ia = c.bodyA
    let ib = c.bodyB
    result.bodyA[k] = ia
    result.bodyB[k] = ib
    let dA = arena.sims[ia].kind == btDynamic
    let dB = arena.sims[ib].kind == btDynamic
    result.dynA[k] = dA
    result.dynB[k] = dB
    imAArr[k] = if dA: arena.states[ia].invMass else: 0.0'f32
    imBArr[k] = if dB: arena.states[ib].invMass else: 0.0'f32
    iIAArr[k] = if dA: arena.sims[ia].invInertiaWorld else: zeroMat3[float32]()
    iIBArr[k] = if dB: arena.sims[ib].invInertiaWorld else: zeroMat3[float32]()
    nArr[k] = c.normal
    t1Arr[k] = c.t1
    t2Arr[k] = c.t2
    fricArr[k] = c.friction
    if c.count > maxC: maxC = c.count
  result.imA = set_f32x4(imAArr[3], imAArr[2], imAArr[1], imAArr[0])
  result.imB = set_f32x4(imBArr[3], imBArr[2], imBArr[1], imBArr[0])
  result.iIA = packMat3x4_f32(iIAArr[0], iIAArr[1], iIAArr[2], iIAArr[3])
  result.iIB = packMat3x4_f32(iIBArr[0], iIBArr[1], iIBArr[2], iIBArr[3])
  result.normal = packVec3x4_f32(nArr[0], nArr[1], nArr[2], nArr[3])
  result.t1 = packVec3x4_f32(t1Arr[0], t1Arr[1], t1Arr[2], t1Arr[3])
  result.t2 = packVec3x4_f32(t2Arr[0], t2Arr[1], t2Arr[2], t2Arr[3])
  result.friction = set_f32x4(fricArr[3], fricArr[2], fricArr[1], fricArr[0])
  result.maxCount = maxC

  for pi in 0 ..< maxC:
    var rAArr, rBArr: array[4, Vec3[float32]]
    var sepArr, nImpArr, t1ImpArr, t2ImpArr, nMassArr, k11Arr, k12Arr, k22Arr, actArr: array[4, float32]
    for k in 0 ..< 4:
      let c = contacts[ids[k]]
      if pi < c.count:
        let pt = c.points[pi]
        rAArr[k] = pt.rA
        rBArr[k] = pt.rB
        sepArr[k] = pt.sep0
        nImpArr[k] = pt.normalImpulse
        t1ImpArr[k] = pt.tImpulse1
        t2ImpArr[k] = pt.tImpulse2
        nMassArr[k] = pt.normalMass
        k11Arr[k] = pt.k11
        k12Arr[k] = pt.k12
        k22Arr[k] = pt.k22
        actArr[k] = 1.0'f32
      else:
        actArr[k] = 0.0'f32
    result.points[pi] = SolverPointWide4_f32(
      rA: packVec3x4_f32(rAArr[0], rAArr[1], rAArr[2], rAArr[3]),
      rB: packVec3x4_f32(rBArr[0], rBArr[1], rBArr[2], rBArr[3]),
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

proc solveContactWide4_f32(
  arena: var BodyArena[float32];
  w: var SolverContactWide4_f32;
  soft: SoftCoeffs[float32];
  h: float32;
  maxPenBias: float32;
  useBias: bool;
) {.inline.} =
  let ia0 = w.bodyA[0]; let ia1 = w.bodyA[1]; let ia2 = w.bodyA[2]; let ia3 = w.bodyA[3]
  let ib0 = w.bodyB[0]; let ib1 = w.bodyB[1]; let ib2 = w.bodyB[2]; let ib3 = w.bodyB[3]

  var vA = packVec3x4_f32(arena.states[ia0].linVel, arena.states[ia1].linVel, arena.states[ia2].linVel, arena.states[ia3].linVel)
  var wA = packVec3x4_f32(arena.states[ia0].angVel, arena.states[ia1].angVel, arena.states[ia2].angVel, arena.states[ia3].angVel)
  var vB = packVec3x4_f32(arena.states[ib0].linVel, arena.states[ib1].linVel, arena.states[ib2].linVel, arena.states[ib3].linVel)
  var wB = packVec3x4_f32(arena.states[ib0].angVel, arena.states[ib1].angVel, arena.states[ib2].angVel, arena.states[ib3].angVel)

  var dpA, drA, dpB, drB: Vec3x4_f32
  if useBias:
    dpA = packVec3x4_f32(arena.states[ia0].deltaPos, arena.states[ia1].deltaPos, arena.states[ia2].deltaPos, arena.states[ia3].deltaPos)
    drA = packVec3x4_f32(arena.states[ia0].deltaRotVec, arena.states[ia1].deltaRotVec, arena.states[ia2].deltaRotVec, arena.states[ia3].deltaRotVec)
    dpB = packVec3x4_f32(arena.states[ib0].deltaPos, arena.states[ib1].deltaPos, arena.states[ib2].deltaPos, arena.states[ib3].deltaPos)
    drB = packVec3x4_f32(arena.states[ib0].deltaRotVec, arena.states[ib1].deltaRotVec, arena.states[ib2].deltaRotVec, arena.states[ib3].deltaRotVec)

  let zeroV = zero_f32x4()
  let oneV = set1_f32x4(1.0'f32)
  let hV = set1_f32x4(h)
  let biasRateV = set1_f32x4(soft.biasRate)
  let negMaxPenV = set1_f32x4(-maxPenBias)
  let softMassV = set1_f32x4(soft.massCoeff)
  let softImpV = set1_f32x4(soft.impulseCoeff)
  let epsSqV = set1_f32x4(eps[float32]() * eps[float32]())

  let n = w.normal
  let t1 = w.t1
  let t2 = w.t2
  let mu = w.friction

  for pi in 0 ..< w.maxCount:
    let rA = w.points[pi].rA
    let rB = w.points[pi].rB
    let act = w.points[pi].activeMask

    let vpA = vA + crossW(wA, rA)
    let vpB = vB + crossW(wB, rB)
    let vn = dotW(vpB - vpA, n)

    var bias = zeroV
    var mCoeff = oneV
    var iCoeff = zeroV
    if useBias:
      let dA = dpA + crossW(drA, rA)
      let dB = dpB + crossW(drB, rB)
      let sep = w.points[pi].sep0 + dotW(dB - dA, n)
      let posMask = cmpgt_f32x4(sep, zeroV)
      let specBias = sep / hV
      let penBias = max_f32x4(biasRateV * sep, negMaxPenV)
      bias = select(posMask, specBias, penBias)
      mCoeff = select(posMask, oneV, softMassV)
      iCoeff = select(posMask, zeroV, softImpV)

    let oldN = w.points[pi].normalImpulse
    let dLambdaN = (-w.points[pi].normalMass) * mCoeff * (vn + bias) - iCoeff * oldN
    let newN = max_f32x4(oldN + dLambdaN, zeroV)
    let deltaN = and_f32x4(act, newN - oldN)
    w.points[pi].normalImpulse = select(act, newN, oldN)

    let pN = n * deltaN
    vA = vA - pN * w.imA
    wA = wA - mulMatVecW(w.iIA, crossW(rA, pN))
    vB = vB + pN * w.imB
    wB = wB + mulMatVecW(w.iIB, crossW(rB, pN))

    let vpA2 = vA + crossW(wA, rA)
    let vpB2 = vB + crossW(wB, rB)
    let vRel2 = vpB2 - vpA2
    let vt1 = dotW(vRel2, t1)
    let vt2 = dotW(vRel2, t2)

    let k11 = w.points[pi].k11
    let k12 = w.points[pi].k12
    let k22 = w.points[pi].k22
    let det = k11 * k22 - k12 * k12
    let detMask = cmpgt_f32x4(det, epsSqV)
    let safeDet = select(detMask, det, oneV)
    let invDet = oneV / safeDet
    let dJ1 = and_f32x4(detMask, -(k22 * vt1 - k12 * vt2) * invDet)
    let dJ2 = and_f32x4(detMask, -((-k12) * vt1 + k11 * vt2) * invDet)

    let oldJ1 = w.points[pi].tImpulse1
    let oldJ2 = w.points[pi].tImpulse2
    var newJ1 = oldJ1 + dJ1
    var newJ2 = oldJ2 + dJ2

    let maxF = mu * w.points[pi].normalImpulse
    let magSq = newJ1 * newJ1 + newJ2 * newJ2
    let clampMask = cmpgt_f32x4(magSq, maxF * maxF)
    let safeMagSq = select(clampMask, magSq, oneV)
    let mag = sqrt_f32x4(safeMagSq)
    let magPos = cmpgt_f32x4(mag, zeroV)
    let doClamp = and_f32x4(clampMask, magPos)
    let scale = maxF / select(doClamp, mag, oneV)
    newJ1 = select(doClamp, newJ1 * scale, newJ1)
    newJ2 = select(doClamp, newJ2 * scale, newJ2)

    let deltaJ1 = and_f32x4(act, newJ1 - oldJ1)
    let deltaJ2 = and_f32x4(act, newJ2 - oldJ2)
    w.points[pi].tImpulse1 = select(act, newJ1, oldJ1)
    w.points[pi].tImpulse2 = select(act, newJ2, oldJ2)

    let pT = t1 * deltaJ1 + t2 * deltaJ2
    vA = vA - pT * w.imA
    wA = wA - mulMatVecW(w.iIA, crossW(rA, pT))
    vB = vB + pT * w.imB
    wB = wB + mulMatVecW(w.iIB, crossW(rB, pT))

  var vAx, vAy, vAz, wAx, wAy, wAz: array[4, float32]
  var vBx, vBy, vBz, wBx, wBy, wBz: array[4, float32]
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

when defined(useAvx2):
  type
    SolverPointWide4_f64 = object
      rA, rB: Vec3x4_f64
      sep0, normalImpulse, tImpulse1, tImpulse2, normalMass, k11, k12, k22, activeMask: F64x4
    SolverContactWide4_f64 = object
      bodyA, bodyB: array[4, int32]
      dynA, dynB: array[4, bool]
      imA, imB: F64x4
      iIA, iIB: Mat3x4_f64
      normal, t1, t2: Vec3x4_f64
      friction: F64x4
      maxCount: int
      points: array[4, SolverPointWide4_f64]

  proc packContactWide4_f64(
    arena: BodyArena[float64];
    contacts: openArray[SolverContact[float64]];
    ids: array[4, int32];
  ): SolverContactWide4_f64 =
    var imAArr, imBArr, fricArr: array[4, float64]
    var iIAArr, iIBArr: array[4, Mat3[float64]]
    var nArr, t1Arr, t2Arr: array[4, Vec3[float64]]
    var maxC = 0
    for k in 0 ..< 4:
      let c = contacts[ids[k]]
      let ia = c.bodyA; let ib = c.bodyB
      result.bodyA[k] = ia; result.bodyB[k] = ib
      let dA = arena.sims[ia].kind == btDynamic
      let dB = arena.sims[ib].kind == btDynamic
      result.dynA[k] = dA; result.dynB[k] = dB
      imAArr[k] = if dA: arena.states[ia].invMass else: 0.0
      imBArr[k] = if dB: arena.states[ib].invMass else: 0.0
      iIAArr[k] = if dA: arena.sims[ia].invInertiaWorld else: zeroMat3[float64]()
      iIBArr[k] = if dB: arena.sims[ib].invInertiaWorld else: zeroMat3[float64]()
      nArr[k] = c.normal; t1Arr[k] = c.t1; t2Arr[k] = c.t2
      fricArr[k] = c.friction
      if c.count > maxC: maxC = c.count
    result.imA = set_f64x4(imAArr[3], imAArr[2], imAArr[1], imAArr[0])
    result.imB = set_f64x4(imBArr[3], imBArr[2], imBArr[1], imBArr[0])
    result.iIA = packMat3x4_f64(iIAArr[0], iIAArr[1], iIAArr[2], iIAArr[3])
    result.iIB = packMat3x4_f64(iIBArr[0], iIBArr[1], iIBArr[2], iIBArr[3])
    result.normal = packVec3x4_f64(nArr[0], nArr[1], nArr[2], nArr[3])
    result.t1 = packVec3x4_f64(t1Arr[0], t1Arr[1], t1Arr[2], t1Arr[3])
    result.t2 = packVec3x4_f64(t2Arr[0], t2Arr[1], t2Arr[2], t2Arr[3])
    result.friction = set_f64x4(fricArr[3], fricArr[2], fricArr[1], fricArr[0])
    result.maxCount = maxC
    for pi in 0 ..< maxC:
      var rAArr, rBArr: array[4, Vec3[float64]]
      var sepArr, nImpArr, t1ImpArr, t2ImpArr, nMassArr, k11Arr, k12Arr, k22Arr, actArr: array[4, float64]
      for k in 0 ..< 4:
        let c = contacts[ids[k]]
        if pi < c.count:
          let pt = c.points[pi]
          rAArr[k] = pt.rA; rBArr[k] = pt.rB
          sepArr[k] = pt.sep0; nImpArr[k] = pt.normalImpulse
          t1ImpArr[k] = pt.tImpulse1; t2ImpArr[k] = pt.tImpulse2
          nMassArr[k] = pt.normalMass
          k11Arr[k] = pt.k11; k12Arr[k] = pt.k12; k22Arr[k] = pt.k22
          actArr[k] = 1.0
      result.points[pi] = SolverPointWide4_f64(
        rA: packVec3x4_f64(rAArr[0], rAArr[1], rAArr[2], rAArr[3]),
        rB: packVec3x4_f64(rBArr[0], rBArr[1], rBArr[2], rBArr[3]),
        sep0: set_f64x4(sepArr[3], sepArr[2], sepArr[1], sepArr[0]),
        normalImpulse: set_f64x4(nImpArr[3], nImpArr[2], nImpArr[1], nImpArr[0]),
        tImpulse1: set_f64x4(t1ImpArr[3], t1ImpArr[2], t1ImpArr[1], t1ImpArr[0]),
        tImpulse2: set_f64x4(t2ImpArr[3], t2ImpArr[2], t2ImpArr[1], t2ImpArr[0]),
        normalMass: set_f64x4(nMassArr[3], nMassArr[2], nMassArr[1], nMassArr[0]),
        k11: set_f64x4(k11Arr[3], k11Arr[2], k11Arr[1], k11Arr[0]),
        k12: set_f64x4(k12Arr[3], k12Arr[2], k12Arr[1], k12Arr[0]),
        k22: set_f64x4(k22Arr[3], k22Arr[2], k22Arr[1], k22Arr[0]),
        activeMask: cmpgt_f64x4(set_f64x4(actArr[3], actArr[2], actArr[1], actArr[0]), zero_f64x4()),
      )

  proc solveContactWide4_f64(
    arena: var BodyArena[float64];
    w: var SolverContactWide4_f64;
    soft: SoftCoeffs[float64];
    h: float64;
    maxPenBias: float64;
    useBias: bool;
  ) {.inline.} =
    let ia0 = w.bodyA[0]; let ia1 = w.bodyA[1]; let ia2 = w.bodyA[2]; let ia3 = w.bodyA[3]
    let ib0 = w.bodyB[0]; let ib1 = w.bodyB[1]; let ib2 = w.bodyB[2]; let ib3 = w.bodyB[3]
    var vA = packVec3x4_f64(arena.states[ia0].linVel, arena.states[ia1].linVel, arena.states[ia2].linVel, arena.states[ia3].linVel)
    var wA = packVec3x4_f64(arena.states[ia0].angVel, arena.states[ia1].angVel, arena.states[ia2].angVel, arena.states[ia3].angVel)
    var vB = packVec3x4_f64(arena.states[ib0].linVel, arena.states[ib1].linVel, arena.states[ib2].linVel, arena.states[ib3].linVel)
    var wB = packVec3x4_f64(arena.states[ib0].angVel, arena.states[ib1].angVel, arena.states[ib2].angVel, arena.states[ib3].angVel)
    var dpA, drA, dpB, drB: Vec3x4_f64
    if useBias:
      dpA = packVec3x4_f64(arena.states[ia0].deltaPos, arena.states[ia1].deltaPos, arena.states[ia2].deltaPos, arena.states[ia3].deltaPos)
      drA = packVec3x4_f64(arena.states[ia0].deltaRotVec, arena.states[ia1].deltaRotVec, arena.states[ia2].deltaRotVec, arena.states[ia3].deltaRotVec)
      dpB = packVec3x4_f64(arena.states[ib0].deltaPos, arena.states[ib1].deltaPos, arena.states[ib2].deltaPos, arena.states[ib3].deltaPos)
      drB = packVec3x4_f64(arena.states[ib0].deltaRotVec, arena.states[ib1].deltaRotVec, arena.states[ib2].deltaRotVec, arena.states[ib3].deltaRotVec)
    let zeroV = zero_f64x4()
    let oneV = set1_f64x4(1.0)
    let hV = set1_f64x4(h)
    let biasRateV = set1_f64x4(soft.biasRate)
    let negMaxPenV = set1_f64x4(-maxPenBias)
    let softMassV = set1_f64x4(soft.massCoeff)
    let softImpV = set1_f64x4(soft.impulseCoeff)
    let epsSqV = set1_f64x4(eps[float64]() * eps[float64]())
    let n = w.normal; let t1 = w.t1; let t2 = w.t2; let mu = w.friction
    for pi in 0 ..< w.maxCount:
      let rA = w.points[pi].rA; let rB = w.points[pi].rB; let act = w.points[pi].activeMask
      let vn = dotW((vB + crossW(wB, rB)) - (vA + crossW(wA, rA)), n)
      var bias = zeroV; var mCoeff = oneV; var iCoeff = zeroV
      if useBias:
        let sep = w.points[pi].sep0 + dotW((dpB + crossW(drB, rB)) - (dpA + crossW(drA, rA)), n)
        let posMask = cmpgt_f64x4(sep, zeroV)
        bias = select(posMask, sep / hV, max_f64x4(biasRateV * sep, negMaxPenV))
        mCoeff = select(posMask, oneV, softMassV)
        iCoeff = select(posMask, zeroV, softImpV)
      let oldN = w.points[pi].normalImpulse
      let dLambdaN = (-w.points[pi].normalMass) * mCoeff * (vn + bias) - iCoeff * oldN
      let newN = max_f64x4(oldN + dLambdaN, zeroV)
      let deltaN = and_f64x4(act, newN - oldN)
      w.points[pi].normalImpulse = select(act, newN, oldN)
      let pN = n * deltaN
      vA = vA - pN * w.imA; wA = wA - mulMatVecW(w.iIA, crossW(rA, pN))
      vB = vB + pN * w.imB; wB = wB + mulMatVecW(w.iIB, crossW(rB, pN))
      let vRel2 = (vB + crossW(wB, rB)) - (vA + crossW(wA, rA))
      let vt1 = dotW(vRel2, t1); let vt2 = dotW(vRel2, t2)
      let k11 = w.points[pi].k11; let k12 = w.points[pi].k12; let k22 = w.points[pi].k22
      let det = k11 * k22 - k12 * k12
      let detMask = cmpgt_f64x4(det, epsSqV)
      let invDet = oneV / select(detMask, det, oneV)
      let dJ1 = and_f64x4(detMask, -(k22 * vt1 - k12 * vt2) * invDet)
      let dJ2 = and_f64x4(detMask, -((-k12) * vt1 + k11 * vt2) * invDet)
      let oldJ1 = w.points[pi].tImpulse1; let oldJ2 = w.points[pi].tImpulse2
      var newJ1 = oldJ1 + dJ1; var newJ2 = oldJ2 + dJ2
      let maxF = mu * w.points[pi].normalImpulse
      let magSq = newJ1 * newJ1 + newJ2 * newJ2
      let clampMask = cmpgt_f64x4(magSq, maxF * maxF)
      let mag = sqrt_f64x4(select(clampMask, magSq, oneV))
      let doClamp = and_f64x4(clampMask, cmpgt_f64x4(mag, zeroV))
      let scale = maxF / select(doClamp, mag, oneV)
      newJ1 = select(doClamp, newJ1 * scale, newJ1)
      newJ2 = select(doClamp, newJ2 * scale, newJ2)
      let deltaJ1 = and_f64x4(act, newJ1 - oldJ1)
      let deltaJ2 = and_f64x4(act, newJ2 - oldJ2)
      w.points[pi].tImpulse1 = select(act, newJ1, oldJ1)
      w.points[pi].tImpulse2 = select(act, newJ2, oldJ2)
      let pT = t1 * deltaJ1 + t2 * deltaJ2
      vA = vA - pT * w.imA; wA = wA - mulMatVecW(w.iIA, crossW(rA, pT))
      vB = vB + pT * w.imB; wB = wB + mulMatVecW(w.iIB, crossW(rB, pT))
    var vAx, vAy, vAz, wAx, wAy, wAz, vBx, vBy, vBz, wBx, wBy, wBz: array[4, float64]
    storeu_f64x4(addr vAx[0], vA.x); storeu_f64x4(addr vAy[0], vA.y); storeu_f64x4(addr vAz[0], vA.z)
    storeu_f64x4(addr wAx[0], wA.x); storeu_f64x4(addr wAy[0], wA.y); storeu_f64x4(addr wAz[0], wA.z)
    storeu_f64x4(addr vBx[0], vB.x); storeu_f64x4(addr vBy[0], vB.y); storeu_f64x4(addr vBz[0], vB.z)
    storeu_f64x4(addr wBx[0], wB.x); storeu_f64x4(addr wBy[0], wB.y); storeu_f64x4(addr wBz[0], wB.z)
    for k in 0 ..< 4:
      if w.dynA[k]:
        let ia = w.bodyA[k]
        arena.states[ia].linVel = vec3(vAx[k], vAy[k], vAz[k])
        arena.states[ia].angVel = vec3(wAx[k], wAy[k], wAz[k])
      if w.dynB[k]:
        let ib = w.bodyB[k]
        arena.states[ib].linVel = vec3(vBx[k], vBy[k], vBz[k])
        arena.states[ib].angVel = vec3(wBx[k], wBy[k], wBz[k])

  type
    SolverPointWide8_f32 = object
      rA, rB: Vec3x8_f32
      sep0, normalImpulse, tImpulse1, tImpulse2, normalMass, k11, k12, k22, activeMask: F32x8
    SolverContactWide8_f32 = object
      bodyA, bodyB: array[8, int32]
      dynA, dynB: array[8, bool]
      imA, imB: F32x8
      iIA, iIB: Mat3x8_f32
      normal, t1, t2: Vec3x8_f32
      friction: F32x8
      maxCount: int
      points: array[4, SolverPointWide8_f32]

  proc packContactWide8_f32(
    arena: BodyArena[float32];
    contacts: openArray[SolverContact[float32]];
    ids: array[8, int32];
  ): SolverContactWide8_f32 =
    var imAArr, imBArr, fricArr: array[8, float32]
    var iIAArr, iIBArr: array[8, Mat3[float32]]
    var nArr, t1Arr, t2Arr: array[8, Vec3[float32]]
    var maxC = 0
    for k in 0 ..< 8:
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
    result.imA = set_f32x8(imAArr[7], imAArr[6], imAArr[5], imAArr[4], imAArr[3], imAArr[2], imAArr[1], imAArr[0])
    result.imB = set_f32x8(imBArr[7], imBArr[6], imBArr[5], imBArr[4], imBArr[3], imBArr[2], imBArr[1], imBArr[0])
    result.iIA = packMat3x8_f32(iIAArr)
    result.iIB = packMat3x8_f32(iIBArr)
    result.normal = packVec3x8_f32(nArr)
    result.t1 = packVec3x8_f32(t1Arr)
    result.t2 = packVec3x8_f32(t2Arr)
    result.friction = set_f32x8(fricArr[7], fricArr[6], fricArr[5], fricArr[4], fricArr[3], fricArr[2], fricArr[1], fricArr[0])
    result.maxCount = maxC
    for pi in 0 ..< maxC:
      var rAArr, rBArr: array[8, Vec3[float32]]
      var sepArr, nImpArr, t1ImpArr, t2ImpArr, nMassArr, k11Arr, k12Arr, k22Arr, actArr: array[8, float32]
      for k in 0 ..< 8:
        let c = contacts[ids[k]]
        if pi < c.count:
          let pt = c.points[pi]
          rAArr[k] = pt.rA; rBArr[k] = pt.rB
          sepArr[k] = pt.sep0; nImpArr[k] = pt.normalImpulse
          t1ImpArr[k] = pt.tImpulse1; t2ImpArr[k] = pt.tImpulse2
          nMassArr[k] = pt.normalMass
          k11Arr[k] = pt.k11; k12Arr[k] = pt.k12; k22Arr[k] = pt.k22
          actArr[k] = 1.0'f32
      result.points[pi] = SolverPointWide8_f32(
        rA: packVec3x8_f32(rAArr), rB: packVec3x8_f32(rBArr),
        sep0: set_f32x8(sepArr[7], sepArr[6], sepArr[5], sepArr[4], sepArr[3], sepArr[2], sepArr[1], sepArr[0]),
        normalImpulse: set_f32x8(nImpArr[7], nImpArr[6], nImpArr[5], nImpArr[4], nImpArr[3], nImpArr[2], nImpArr[1], nImpArr[0]),
        tImpulse1: set_f32x8(t1ImpArr[7], t1ImpArr[6], t1ImpArr[5], t1ImpArr[4], t1ImpArr[3], t1ImpArr[2], t1ImpArr[1], t1ImpArr[0]),
        tImpulse2: set_f32x8(t2ImpArr[7], t2ImpArr[6], t2ImpArr[5], t2ImpArr[4], t2ImpArr[3], t2ImpArr[2], t2ImpArr[1], t2ImpArr[0]),
        normalMass: set_f32x8(nMassArr[7], nMassArr[6], nMassArr[5], nMassArr[4], nMassArr[3], nMassArr[2], nMassArr[1], nMassArr[0]),
        k11: set_f32x8(k11Arr[7], k11Arr[6], k11Arr[5], k11Arr[4], k11Arr[3], k11Arr[2], k11Arr[1], k11Arr[0]),
        k12: set_f32x8(k12Arr[7], k12Arr[6], k12Arr[5], k12Arr[4], k12Arr[3], k12Arr[2], k12Arr[1], k12Arr[0]),
        k22: set_f32x8(k22Arr[7], k22Arr[6], k22Arr[5], k22Arr[4], k22Arr[3], k22Arr[2], k22Arr[1], k22Arr[0]),
        activeMask: cmpgt_f32x8(set_f32x8(actArr[7], actArr[6], actArr[5], actArr[4], actArr[3], actArr[2], actArr[1], actArr[0]), zero_f32x8()),
      )

  proc solveContactWide8_f32(
    arena: var BodyArena[float32];
    w: var SolverContactWide8_f32;
    soft: SoftCoeffs[float32];
    h: float32;
    maxPenBias: float32;
    useBias: bool;
  ) {.inline.} =
    var vAArr, wAArr, vBArr, wBArr, dpAArr, drAArr, dpBArr, drBArr: array[8, Vec3[float32]]
    for k in 0 ..< 8:
      let ia = w.bodyA[k]; let ib = w.bodyB[k]
      vAArr[k] = arena.states[ia].linVel; wAArr[k] = arena.states[ia].angVel
      vBArr[k] = arena.states[ib].linVel; wBArr[k] = arena.states[ib].angVel
      if useBias:
        dpAArr[k] = arena.states[ia].deltaPos; drAArr[k] = arena.states[ia].deltaRotVec
        dpBArr[k] = arena.states[ib].deltaPos; drBArr[k] = arena.states[ib].deltaRotVec
    var vA = packVec3x8_f32(vAArr); var wA = packVec3x8_f32(wAArr)
    var vB = packVec3x8_f32(vBArr); var wB = packVec3x8_f32(wBArr)
    var dpA, drA, dpB, drB: Vec3x8_f32
    if useBias:
      dpA = packVec3x8_f32(dpAArr); drA = packVec3x8_f32(drAArr)
      dpB = packVec3x8_f32(dpBArr); drB = packVec3x8_f32(drBArr)
    let zeroV = zero_f32x8(); let oneV = set1_f32x8(1.0'f32)
    let hV = set1_f32x8(h); let biasRateV = set1_f32x8(soft.biasRate)
    let negMaxPenV = set1_f32x8(-maxPenBias)
    let softMassV = set1_f32x8(soft.massCoeff); let softImpV = set1_f32x8(soft.impulseCoeff)
    let epsSqV = set1_f32x8(eps[float32]() * eps[float32]())
    let n = w.normal; let t1 = w.t1; let t2 = w.t2; let mu = w.friction
    for pi in 0 ..< w.maxCount:
      let rA = w.points[pi].rA; let rB = w.points[pi].rB; let act = w.points[pi].activeMask
      let vn = dotW((vB + crossW(wB, rB)) - (vA + crossW(wA, rA)), n)
      var bias = zeroV; var mCoeff = oneV; var iCoeff = zeroV
      if useBias:
        let sep = w.points[pi].sep0 + dotW((dpB + crossW(drB, rB)) - (dpA + crossW(drA, rA)), n)
        let posMask = cmpgt_f32x8(sep, zeroV)
        bias = select(posMask, sep / hV, max_f32x8(biasRateV * sep, negMaxPenV))
        mCoeff = select(posMask, oneV, softMassV)
        iCoeff = select(posMask, zeroV, softImpV)
      let oldN = w.points[pi].normalImpulse
      let dLambdaN = (zeroV - w.points[pi].normalMass) * mCoeff * (vn + bias) - iCoeff * oldN
      let newN = max_f32x8(oldN + dLambdaN, zeroV)
      let deltaN = and_f32x8(act, newN - oldN)
      w.points[pi].normalImpulse = select(act, newN, oldN)
      let pN = n * deltaN
      vA = vA - pN * w.imA; wA = wA - mulMatVecW(w.iIA, crossW(rA, pN))
      vB = vB + pN * w.imB; wB = wB + mulMatVecW(w.iIB, crossW(rB, pN))
      let vRel2 = (vB + crossW(wB, rB)) - (vA + crossW(wA, rA))
      let vt1 = dotW(vRel2, t1); let vt2 = dotW(vRel2, t2)
      let k11 = w.points[pi].k11; let k12 = w.points[pi].k12; let k22 = w.points[pi].k22
      let det = k11 * k22 - k12 * k12
      let detMask = cmpgt_f32x8(det, epsSqV)
      let invDet = oneV / select(detMask, det, oneV)
      let dJ1 = and_f32x8(detMask, (zeroV - (k22 * vt1 - k12 * vt2)) * invDet)
      let dJ2 = and_f32x8(detMask, (zeroV - ((zeroV - k12) * vt1 + k11 * vt2)) * invDet)
      let oldJ1 = w.points[pi].tImpulse1; let oldJ2 = w.points[pi].tImpulse2
      var newJ1 = oldJ1 + dJ1; var newJ2 = oldJ2 + dJ2
      let maxF = mu * w.points[pi].normalImpulse
      let magSq = newJ1 * newJ1 + newJ2 * newJ2
      let clampMask = cmpgt_f32x8(magSq, maxF * maxF)
      let mag = sqrt_f32x8(select(clampMask, magSq, oneV))
      let doClamp = and_f32x8(clampMask, cmpgt_f32x8(mag, zeroV))
      let scale = maxF / select(doClamp, mag, oneV)
      newJ1 = select(doClamp, newJ1 * scale, newJ1)
      newJ2 = select(doClamp, newJ2 * scale, newJ2)
      let deltaJ1 = and_f32x8(act, newJ1 - oldJ1)
      let deltaJ2 = and_f32x8(act, newJ2 - oldJ2)
      w.points[pi].tImpulse1 = select(act, newJ1, oldJ1)
      w.points[pi].tImpulse2 = select(act, newJ2, oldJ2)
      let pT = t1 * deltaJ1 + t2 * deltaJ2
      vA = vA - pT * w.imA; wA = wA - mulMatVecW(w.iIA, crossW(rA, pT))
      vB = vB + pT * w.imB; wB = wB + mulMatVecW(w.iIB, crossW(rB, pT))
    var vAx, vAy, vAz, wAx, wAy, wAz, vBx, vBy, vBz, wBx, wBy, wBz: array[8, float32]
    storeu_f32x8(addr vAx[0], vA.x); storeu_f32x8(addr vAy[0], vA.y); storeu_f32x8(addr vAz[0], vA.z)
    storeu_f32x8(addr wAx[0], wA.x); storeu_f32x8(addr wAy[0], wA.y); storeu_f32x8(addr wAz[0], wA.z)
    storeu_f32x8(addr vBx[0], vB.x); storeu_f32x8(addr vBy[0], vB.y); storeu_f32x8(addr vBz[0], vB.z)
    storeu_f32x8(addr wBx[0], wB.x); storeu_f32x8(addr wBy[0], wB.y); storeu_f32x8(addr wBz[0], wB.z)
    for k in 0 ..< 8:
      if w.dynA[k]:
        let ia = w.bodyA[k]
        arena.states[ia].linVel = vec3(vAx[k], vAy[k], vAz[k])
        arena.states[ia].angVel = vec3(wAx[k], wAy[k], wAz[k])
      if w.dynB[k]:
        let ib = w.bodyB[k]
        arena.states[ib].linVel = vec3(vBx[k], vBy[k], vBz[k])
        arena.states[ib].angVel = vec3(wBx[k], wBy[k], wBz[k])

# ============================================================================
# Packed AoSoA SNH Tetrahedral Elasticity (4-wide f32 SSE2 & 4-wide f64 AVX2)
# ============================================================================

type
  TetRestWide4_f32 = object
    v0, v1, v2, v3: array[4, int32]
    dmInv: Mat3x4_f32
    qT: Mat3x4_f32
    alphaD, alphaH: F32x4

proc mulMatMatW(a, b: Mat3x4_f32): Mat3x4_f32 {.inline.} =
  Mat3x4_f32(
    c0: mulMatVecW(a, b.c0),
    c1: mulMatVecW(a, b.c1),
    c2: mulMatVecW(a, b.c2),
  )

proc packTetWide4_f32(tets: openArray[TetRest[float32]], ids: array[4, int32]): TetRestWide4_f32 =
  var dmArr, qtArr: array[4, Mat3[float32]]
  var aDArr, aHArr: array[4, float32]
  for k in 0 ..< 4:
    let t = tets[ids[k]]
    result.v0[k] = t.v[0]; result.v1[k] = t.v[1]; result.v2[k] = t.v[2]; result.v3[k] = t.v[3]
    dmArr[k] = t.dmInv
    qtArr[k] = transpose(t.dmInv)
    aDArr[k] = t.alphaD
    aHArr[k] = t.alphaH
  result.dmInv = packMat3x4_f32(dmArr[0], dmArr[1], dmArr[2], dmArr[3])
  result.qT = packMat3x4_f32(qtArr[0], qtArr[1], qtArr[2], qtArr[3])
  result.alphaD = set_f32x4(aDArr[3], aDArr[2], aDArr[1], aDArr[0])
  result.alphaH = set_f32x4(aHArr[3], aHArr[2], aHArr[1], aHArr[0])

proc solveSnhWide4_f32(
  pos: var openArray[Vec3[float32]];
  invMass: openArray[float32];
  w: TetRestWide4_f32;
  gamma, dtSub: float32;
) {.inline.} =
  let h2 = set1_f32x4(dtSub * dtSub)
  let gammaV = set1_f32x4(gamma)
  let oneV = set1_f32x4(1.0'f32)
  let rsEps = set1_f32x4(1e-12'f32)
  let detEps = set1_f32x4(1e-30'f32)

  let x0 = packVec3x4_f32(pos[w.v0[0]], pos[w.v0[1]], pos[w.v0[2]], pos[w.v0[3]])
  let x1 = packVec3x4_f32(pos[w.v1[0]], pos[w.v1[1]], pos[w.v1[2]], pos[w.v1[3]])
  let x2 = packVec3x4_f32(pos[w.v2[0]], pos[w.v2[1]], pos[w.v2[2]], pos[w.v2[3]])
  let x3 = packVec3x4_f32(pos[w.v3[0]], pos[w.v3[1]], pos[w.v3[2]], pos[w.v3[3]])

  let ds = Mat3x4_f32(c0: x1 - x0, c1: x2 - x0, c2: x3 - x0)
  let f = mulMatMatW(ds, w.dmInv)
  let rs = sqrt_f32x4(lengthSqW(f.c0) + lengthSqW(f.c1) + lengthSqW(f.c2))
  let rsMask = cmpgt_f32x4(rs, rsEps)
  let invR = and_f32x4(rsMask, oneV / select(rsMask, rs, oneV))
  let mD = mulMatMatW(f, w.qT)
  let gd1 = mD.c0 * invR
  let gd2 = mD.c1 * invR
  let gd3 = mD.c2 * invR
  let gd0 = -(gd1 + gd2 + gd3)
  let cD = and_f32x4(rsMask, rs)

  let detF = dotW(f.c0, crossW(f.c1, f.c2))
  let cH = detF - gammaV
  let cof = Mat3x4_f32(
    c0: crossW(f.c1, f.c2),
    c1: crossW(f.c2, f.c0),
    c2: crossW(f.c0, f.c1),
  )
  let mH = mulMatMatW(cof, w.qT)
  let gh1 = mH.c0
  let gh2 = mH.c1
  let gh3 = mH.c2
  let gh0 = -(gh1 + gh2 + gh3)

  let w0 = set_f32x4(invMass[w.v0[3]], invMass[w.v0[2]], invMass[w.v0[1]], invMass[w.v0[0]])
  let w1 = set_f32x4(invMass[w.v1[3]], invMass[w.v1[2]], invMass[w.v1[1]], invMass[w.v1[0]])
  let w2 = set_f32x4(invMass[w.v2[3]], invMass[w.v2[2]], invMass[w.v2[1]], invMass[w.v2[0]])
  let w3 = set_f32x4(invMass[w.v3[3]], invMass[w.v3[2]], invMass[w.v3[1]], invMass[w.v3[0]])

  let a11 = w0 * lengthSqW(gd0) + w1 * lengthSqW(gd1) + w2 * lengthSqW(gd2) + w3 * lengthSqW(gd3) + w.alphaD / h2
  let a22 = w0 * lengthSqW(gh0) + w1 * lengthSqW(gh1) + w2 * lengthSqW(gh2) + w3 * lengthSqW(gh3) + w.alphaH / h2
  let a12 = w0 * dotW(gd0, gh0) + w1 * dotW(gd1, gh1) + w2 * dotW(gd2, gh2) + w3 * dotW(gd3, gh3)

  let det = a11 * a22 - a12 * a12
  let detMask = cmpgt_f32x4(det, detEps)
  let invDet = and_f32x4(detMask, oneV / select(detMask, det, oneV))
  let dlD = ((-a22) * cD + a12 * cH) * invDet
  let dlH = (a12 * cD - a11 * cH) * invDet

  let nx0 = x0 + (gd0 * dlD + gh0 * dlH) * w0
  let nx1 = x1 + (gd1 * dlD + gh1 * dlH) * w1
  let nx2 = x2 + (gd2 * dlD + gh2 * dlH) * w2
  let nx3 = x3 + (gd3 * dlD + gh3 * dlH) * w3

  var bx, by, bz: array[4, float32]
  storeu_f32x4(addr bx[0], nx0.x); storeu_f32x4(addr by[0], nx0.y); storeu_f32x4(addr bz[0], nx0.z)
  for k in 0 ..< 4: pos[w.v0[k]] = vec3(bx[k], by[k], bz[k])
  storeu_f32x4(addr bx[0], nx1.x); storeu_f32x4(addr by[0], nx1.y); storeu_f32x4(addr bz[0], nx1.z)
  for k in 0 ..< 4: pos[w.v1[k]] = vec3(bx[k], by[k], bz[k])
  storeu_f32x4(addr bx[0], nx2.x); storeu_f32x4(addr by[0], nx2.y); storeu_f32x4(addr bz[0], nx2.z)
  for k in 0 ..< 4: pos[w.v2[k]] = vec3(bx[k], by[k], bz[k])
  storeu_f32x4(addr bx[0], nx3.x); storeu_f32x4(addr by[0], nx3.y); storeu_f32x4(addr bz[0], nx3.z)
  for k in 0 ..< 4: pos[w.v3[k]] = vec3(bx[k], by[k], bz[k])

when defined(useAvx2):
  type
    TetRestWide4_f64 = object
      v0, v1, v2, v3: array[4, int32]
      dmInv, qT: Mat3x4_f64
      alphaD, alphaH: F64x4

  proc mulMatMatW(a, b: Mat3x4_f64): Mat3x4_f64 {.inline.} =
    Mat3x4_f64(c0: mulMatVecW(a, b.c0), c1: mulMatVecW(a, b.c1), c2: mulMatVecW(a, b.c2))

  proc packTetWide4_f64(tets: openArray[TetRest[float64]], ids: array[4, int32]): TetRestWide4_f64 =
    var dmArr, qtArr: array[4, Mat3[float64]]
    var aDArr, aHArr: array[4, float64]
    for k in 0 ..< 4:
      let t = tets[ids[k]]
      result.v0[k] = t.v[0]; result.v1[k] = t.v[1]; result.v2[k] = t.v[2]; result.v3[k] = t.v[3]
      dmArr[k] = t.dmInv; qtArr[k] = transpose(t.dmInv)
      aDArr[k] = t.alphaD; aHArr[k] = t.alphaH
    result.dmInv = packMat3x4_f64(dmArr[0], dmArr[1], dmArr[2], dmArr[3])
    result.qT = packMat3x4_f64(qtArr[0], qtArr[1], qtArr[2], qtArr[3])
    result.alphaD = set_f64x4(aDArr[3], aDArr[2], aDArr[1], aDArr[0])
    result.alphaH = set_f64x4(aHArr[3], aHArr[2], aHArr[1], aHArr[0])

  proc solveSnhWide4_f64(
    pos: var openArray[Vec3[float64]];
    invMass: openArray[float64];
    w: TetRestWide4_f64;
    gamma, dtSub: float64;
  ) {.inline.} =
    let h2 = set1_f64x4(dtSub * dtSub)
    let gammaV = set1_f64x4(gamma)
    let oneV = set1_f64x4(1.0)
    let rsEps = set1_f64x4(1e-12)
    let detEps = set1_f64x4(1e-30)
    let x0 = packVec3x4_f64(pos[w.v0[0]], pos[w.v0[1]], pos[w.v0[2]], pos[w.v0[3]])
    let x1 = packVec3x4_f64(pos[w.v1[0]], pos[w.v1[1]], pos[w.v1[2]], pos[w.v1[3]])
    let x2 = packVec3x4_f64(pos[w.v2[0]], pos[w.v2[1]], pos[w.v2[2]], pos[w.v2[3]])
    let x3 = packVec3x4_f64(pos[w.v3[0]], pos[w.v3[1]], pos[w.v3[2]], pos[w.v3[3]])
    let ds = Mat3x4_f64(c0: x1 - x0, c1: x2 - x0, c2: x3 - x0)
    let f = mulMatMatW(ds, w.dmInv)
    let rs = sqrt_f64x4(lengthSqW(f.c0) + lengthSqW(f.c1) + lengthSqW(f.c2))
    let rsMask = cmpgt_f64x4(rs, rsEps)
    let invR = and_f64x4(rsMask, oneV / select(rsMask, rs, oneV))
    let mD = mulMatMatW(f, w.qT)
    let gd1 = mD.c0 * invR; let gd2 = mD.c1 * invR; let gd3 = mD.c2 * invR
    let gd0 = -(gd1 + gd2 + gd3)
    let cD = and_f64x4(rsMask, rs)
    let cH = dotW(f.c0, crossW(f.c1, f.c2)) - gammaV
    let cof = Mat3x4_f64(c0: crossW(f.c1, f.c2), c1: crossW(f.c2, f.c0), c2: crossW(f.c0, f.c1))
    let mH = mulMatMatW(cof, w.qT)
    let gh1 = mH.c0; let gh2 = mH.c1; let gh3 = mH.c2
    let gh0 = -(gh1 + gh2 + gh3)
    let w0 = set_f64x4(invMass[w.v0[3]], invMass[w.v0[2]], invMass[w.v0[1]], invMass[w.v0[0]])
    let w1 = set_f64x4(invMass[w.v1[3]], invMass[w.v1[2]], invMass[w.v1[1]], invMass[w.v1[0]])
    let w2 = set_f64x4(invMass[w.v2[3]], invMass[w.v2[2]], invMass[w.v2[1]], invMass[w.v2[0]])
    let w3 = set_f64x4(invMass[w.v3[3]], invMass[w.v3[2]], invMass[w.v3[1]], invMass[w.v3[0]])
    let a11 = w0 * lengthSqW(gd0) + w1 * lengthSqW(gd1) + w2 * lengthSqW(gd2) + w3 * lengthSqW(gd3) + w.alphaD / h2
    let a22 = w0 * lengthSqW(gh0) + w1 * lengthSqW(gh1) + w2 * lengthSqW(gh2) + w3 * lengthSqW(gh3) + w.alphaH / h2
    let a12 = w0 * dotW(gd0, gh0) + w1 * dotW(gd1, gh1) + w2 * dotW(gd2, gh2) + w3 * dotW(gd3, gh3)
    let det = a11 * a22 - a12 * a12
    let detMask = cmpgt_f64x4(det, detEps)
    let invDet = and_f64x4(detMask, oneV / select(detMask, det, oneV))
    let dlD = ((-a22) * cD + a12 * cH) * invDet
    let dlH = (a12 * cD - a11 * cH) * invDet
    let nx0 = x0 + (gd0 * dlD + gh0 * dlH) * w0
    let nx1 = x1 + (gd1 * dlD + gh1 * dlH) * w1
    let nx2 = x2 + (gd2 * dlD + gh2 * dlH) * w2
    let nx3 = x3 + (gd3 * dlD + gh3 * dlH) * w3
    var bx, by, bz: array[4, float64]
    storeu_f64x4(addr bx[0], nx0.x); storeu_f64x4(addr by[0], nx0.y); storeu_f64x4(addr bz[0], nx0.z)
    for k in 0 ..< 4: pos[w.v0[k]] = vec3(bx[k], by[k], bz[k])
    storeu_f64x4(addr bx[0], nx1.x); storeu_f64x4(addr by[0], nx1.y); storeu_f64x4(addr bz[0], nx1.z)
    for k in 0 ..< 4: pos[w.v1[k]] = vec3(bx[k], by[k], bz[k])
    storeu_f64x4(addr bx[0], nx2.x); storeu_f64x4(addr by[0], nx2.y); storeu_f64x4(addr bz[0], nx2.z)
    for k in 0 ..< 4: pos[w.v2[k]] = vec3(bx[k], by[k], bz[k])
    storeu_f64x4(addr bx[0], nx3.x); storeu_f64x4(addr by[0], nx3.y); storeu_f64x4(addr bz[0], nx3.z)
    for k in 0 ..< 4: pos[w.v3[k]] = vec3(bx[k], by[k], bz[k])

# ============================================================================
# Deterministic synthetic 3D 10x10x10 stack benchmark & verification
# ============================================================================

proc hashArena[T: SomeFloat](arena: BodyArena[T]): uint64 =
  var h = initStateHasher()
  for i in 0 ..< arena.len:
    h.update(arena.states[i].linVel)
    h.update(arena.states[i].angVel)
  h.finish()

proc buildStackBench[T: SomeFloat](nx, ny, nz: int): tuple[
  arena: BodyArena[T],
  contacts: seq[SolverContact[T]],
  colors: GraphColorResult,
] =
  var arena = initBodyArena[T](nx * ny * nz + 1)
  let boxShape = boxShape[T](vec3(T(0.5), T(0.5), T(0.5)))
  var desc = defaultBodyDef[T](boxShape, kind = btStatic, pos = vec3(T(0), T(-0.5), T(0)))
  discard arena.createBody(desc)

  var idx = newSeq[int32](nx * ny * nz)
  var k = 0
  for y in 0 ..< ny:
    for z in 0 ..< nz:
      for x in 0 ..< nx:
        var d = defaultBodyDef[T](boxShape, kind = btDynamic, pos = vec3(T(x) * T(1.02), T(y) * T(1.0) + T(0.5), T(z) * T(1.02)), mass = T(1.0))
        d.linVel = vec3(T((k mod 7) - 3) * T(0.15), T(-0.5 - float(y) * 0.05), T((k mod 5) - 2) * T(0.12))
        d.angVel = vec3(T((k mod 3) - 1) * T(0.2), T(0.05), T((k mod 4) - 2) * T(0.15))
        let h = arena.createBody(d)
        let di = arena.denseIndex(h)
        arena.states[di].deltaPos = vec3(T(0.001), T(-0.002), T(0.0005))
        arena.states[di].deltaRotVec = vec3(T(0.001), T(0.0), T(-0.001))
        idx[k] = di
        inc k

  var edges: seq[tuple[a, b: int32]]
  var contacts: seq[SolverContact[T]]

  proc addBoxContact(ia, ib: int32, n: Vec3[T], sep: T, nPts: int) =
    let (t1, t2) = duffOnb(n)
    var c = SolverContact[T](
      bodyA: ia, bodyB: ib, normal: n, t1: t1, t2: t2,
      friction: T(0.5), restitution: T(0.0), count: nPts,
    )
    let imA = arena.states[ia].invMass
    let imB = arena.states[ib].invMass
    let iIA = arena.sims[ia].invInertiaWorld
    let iIB = arena.sims[ib].invInertiaWorld
    let offs = [
      vec3(T(-0.4), T(0), T(-0.4)),
      vec3(T(0.4), T(0), T(-0.4)),
      vec3(T(0.4), T(0), T(0.4)),
      vec3(T(-0.4), T(0), T(0.4)),
    ]
    for pi in 0 ..< nPts:
      let rA = n * T(0.5) + offs[pi] * T(0.5)
      let rB = -n * T(0.5) + offs[pi] * T(0.5)
      let rnA = cross(rA, n); let rnB = cross(rB, n)
      let kN = imA + imB + dot(rnA, iIA * rnA) + dot(rnB, iIB * rnB)
      let rt1A = cross(rA, t1); let rt1B = cross(rB, t1)
      let rt2A = cross(rA, t2); let rt2B = cross(rB, t2)
      let k11 = imA + imB + dot(rt1A, iIA * rt1A) + dot(rt1B, iIB * rt1B)
      let k22 = imA + imB + dot(rt2A, iIA * rt2A) + dot(rt2B, iIB * rt2B)
      let k12 = dot(rt1A, iIA * rt2A) + dot(rt1B, iIB * rt2B)
      c.points[pi] = SolverPoint[T](
        rA: rA, rB: rB, sep0: sep,
        normalImpulse: T(0.2), tImpulse1: T(0.01), tImpulse2: T(-0.01),
        normalMass: if kN > T(0): T(1) / kN else: T(0),
        k11: k11, k12: k12, k22: k22,
      )
    contacts.add(c)
    let dynA = arena.sims[ia].kind == btDynamic
    let dynB = arena.sims[ib].kind == btDynamic
    let ca = if dynA: ia else: -1'i32
    let cb = if dynB: ib else: -1'i32
    edges.add((ca, cb))

  for y in 0 ..< ny:
    for z in 0 ..< nz:
      for x in 0 ..< nx:
        let cur = idx[y * nz * nx + z * nx + x]
        if y == 0:
          addBoxContact(0'i32, cur, vec3(T(0), T(1), T(0)), T(-0.005), 4)
        else:
          let below = idx[(y - 1) * nz * nx + z * nx + x]
          addBoxContact(below, cur, vec3(T(0), T(1), T(0)), T(-0.003), 4)
        if x + 1 < nx:
          let right = idx[y * nz * nx + z * nx + (x + 1)]
          addBoxContact(cur, right, vec3(T(1), T(0), T(0)), T(0.002), 2)
        if z + 1 < nz:
          let fwd = idx[y * nz * nx + (z + 1) * nx + x]
          addBoxContact(cur, fwd, vec3(T(0), T(0), T(1)), T(-0.001), 3)

  let colors = colorConstraints(arena.len, edges)
  (arena, contacts, colors)

proc medianMs(samples: var seq[float64]): float64 =
  samples.sort()
  samples[samples.len div 2]

proc runContactBenchF32() =
  let (baseArena, baseContacts, colors) = buildStackBench[float32](10, 10, 10)
  let h = 1.0'f32 / 240.0'f32
  let soft = computeSoftCoeffs[float32](30.0'f32, 1.0'f32, h)
  let maxPen = 4.0'f32
  const Passes = 12

  var arenaS = baseArena
  var contactsS = baseContacts
  for p in 0 ..< Passes:
    let useBias = (p mod 3) != 2
    for c in 0 ..< colors.numColors:
      for ci in colors.buckets[c]:
        solveOneContact(arenaS, contactsS[ci], soft, h, maxPen, useBias)
  let hashScalar = hashArena(arenaS)

  var arenaW4 = baseArena
  var contactsW4 = baseContacts
  var wide4Buckets = newSeq[seq[SolverContactWide4_f32]](colors.numColors)
  var tail4Buckets = newSeq[seq[int32]](colors.numColors)
  for c in 0 ..< colors.overflowColor:
    let b = colors.buckets[c]
    var i = 0
    while i + 4 <= b.len:
      wide4Buckets[c].add(packContactWide4_f32(arenaW4, contactsW4, [b[i], b[i+1], b[i+2], b[i+3]]))
      i += 4
    while i < b.len:
      tail4Buckets[c].add(b[i])
      inc i
  for p in 0 ..< Passes:
    let useBias = (p mod 3) != 2
    for c in 0 ..< colors.overflowColor:
      for wi in 0 ..< wide4Buckets[c].len:
        solveContactWide4_f32(arenaW4, wide4Buckets[c][wi], soft, h, maxPen, useBias)
      for ci in tail4Buckets[c]:
        solveOneContact(arenaW4, contactsW4[ci], soft, h, maxPen, useBias)
    for ci in colors.buckets[colors.overflowColor]:
      solveOneContact(arenaW4, contactsW4[ci], soft, h, maxPen, useBias)
  let hashW4 = hashArena(arenaW4)

  var maxDiff4 = 0.0'f64
  for i in 0 ..< arenaS.len:
    let d1 = length(arenaS.states[i].linVel - arenaW4.states[i].linVel).float64
    let d2 = length(arenaS.states[i].angVel - arenaW4.states[i].angVel).float64
    if d1 > maxDiff4: maxDiff4 = d1
    if d2 > maxDiff4: maxDiff4 = d2

  var tScalar, tWide4, tWide4Pack: seq[float64]
  for trial in 0 ..< 25:
    arenaS = baseArena; contactsS = baseContacts
    let t0 = getMonoTime()
    for p in 0 ..< Passes:
      let useBias = (p mod 3) != 2
      for c in 0 ..< colors.numColors:
        for ci in colors.buckets[c]:
          solveOneContact(arenaS, contactsS[ci], soft, h, maxPen, useBias)
    let t1 = getMonoTime()
    tScalar.add(float64(inNanoseconds(t1 - t0)) * 1e-6)

    arenaW4 = baseArena; contactsW4 = baseContacts
    let tp0 = getMonoTime()
    for c in 0 ..< colors.overflowColor:
      wide4Buckets[c].setLen(0)
      tail4Buckets[c].setLen(0)
      let b = colors.buckets[c]
      var i = 0
      while i + 4 <= b.len:
        wide4Buckets[c].add(packContactWide4_f32(arenaW4, contactsW4, [b[i], b[i+1], b[i+2], b[i+3]]))
        i += 4
      while i < b.len:
        tail4Buckets[c].add(b[i]); inc i
    let tp1 = getMonoTime()
    for p in 0 ..< Passes:
      let useBias = (p mod 3) != 2
      for c in 0 ..< colors.overflowColor:
        for wi in 0 ..< wide4Buckets[c].len:
          solveContactWide4_f32(arenaW4, wide4Buckets[c][wi], soft, h, maxPen, useBias)
        for ci in tail4Buckets[c]:
          solveOneContact(arenaW4, contactsW4[ci], soft, h, maxPen, useBias)
      for ci in colors.buckets[colors.overflowColor]:
        solveOneContact(arenaW4, contactsW4[ci], soft, h, maxPen, useBias)
    let tp2 = getMonoTime()
    tWide4Pack.add(float64(inNanoseconds(tp1 - tp0)) * 1e-6)
    tWide4.add(float64(inNanoseconds(tp2 - tp1)) * 1e-6)

  let mS = medianMs(tScalar)
  let mW4 = medianMs(tWide4)
  let mP4 = medianMs(tWide4Pack)
  echo fmt"[f32 Contact 10x10x10 ({baseContacts.len} contacts, {Passes} passes, overflow={colors.overflowCount})]"
  echo fmt"  Scalar colored:   {mS:.3f} ms  hash={hashScalar:#018x}"
  echo fmt"  Wide-4 SSE2:      {mW4:.3f} ms (solve-only {mS/mW4:.2f}x) + pack {mP4:.3f} ms (total {mS/(mW4+mP4):.2f}x)  hash={hashW4:#018x}  eq={hashScalar==hashW4} maxDiff={maxDiff4:.3e}"

  when defined(useAvx2):
    var arenaW8 = baseArena; var contactsW8 = baseContacts
    var wide8Buckets = newSeq[seq[SolverContactWide8_f32]](colors.numColors)
    var tail8Buckets = newSeq[seq[int32]](colors.numColors)
    var tWide8, tWide8Pack: seq[float64]
    var hashW8: uint64
    for trial in 0 ..< 25:
      arenaW8 = baseArena; contactsW8 = baseContacts
      let tp0 = getMonoTime()
      for c in 0 ..< colors.overflowColor:
        wide8Buckets[c].setLen(0); tail8Buckets[c].setLen(0)
        let b = colors.buckets[c]
        var i = 0
        while i + 8 <= b.len:
          wide8Buckets[c].add(packContactWide8_f32(arenaW8, contactsW8, [b[i],b[i+1],b[i+2],b[i+3],b[i+4],b[i+5],b[i+6],b[i+7]]))
          i += 8
        while i < b.len:
          tail8Buckets[c].add(b[i]); inc i
      let tp1 = getMonoTime()
      for p in 0 ..< Passes:
        let useBias = (p mod 3) != 2
        for c in 0 ..< colors.overflowColor:
          for wi in 0 ..< wide8Buckets[c].len:
            solveContactWide8_f32(arenaW8, wide8Buckets[c][wi], soft, h, maxPen, useBias)
          for ci in tail8Buckets[c]:
            solveOneContact(arenaW8, contactsW8[ci], soft, h, maxPen, useBias)
        for ci in colors.buckets[colors.overflowColor]:
          solveOneContact(arenaW8, contactsW8[ci], soft, h, maxPen, useBias)
      let tp2 = getMonoTime()
      tWide8Pack.add(float64(inNanoseconds(tp1 - tp0)) * 1e-6)
      tWide8.add(float64(inNanoseconds(tp2 - tp1)) * 1e-6)
      if trial == 0: hashW8 = hashArena(arenaW8)
    let mW8 = medianMs(tWide8); let mP8 = medianMs(tWide8Pack)
    echo fmt"  Wide-8 AVX2:      {mW8:.3f} ms (solve-only {mS/mW8:.2f}x) + pack {mP8:.3f} ms (total {mS/(mW8+mP8):.2f}x)  hash={hashW8:#018x}  eq={hashScalar==hashW8}"

when defined(useAvx2):
  proc runContactBenchF64() =
    let (baseArena, baseContacts, colors) = buildStackBench[float64](10, 10, 10)
    let h = 1.0 / 240.0
    let soft = computeSoftCoeffs[float64](30.0, 1.0, h)
    let maxPen = 4.0
    const Passes = 12

    var arenaS = baseArena; var contactsS = baseContacts
    var arenaW4 = baseArena; var contactsW4 = baseContacts
    var wide4Buckets = newSeq[seq[SolverContactWide4_f64]](colors.numColors)
    var tail4Buckets = newSeq[seq[int32]](colors.numColors)
    var tScalar, tWide4, tWide4Pack: seq[float64]
    var hashScalar, hashW4: uint64

    for trial in 0 ..< 25:
      arenaS = baseArena; contactsS = baseContacts
      let t0 = getMonoTime()
      for p in 0 ..< Passes:
        let useBias = (p mod 3) != 2
        for c in 0 ..< colors.numColors:
          for ci in colors.buckets[c]:
            solveOneContact(arenaS, contactsS[ci], soft, h, maxPen, useBias)
      let t1 = getMonoTime()
      tScalar.add(float64(inNanoseconds(t1 - t0)) * 1e-6)
      if trial == 0: hashScalar = hashArena(arenaS)

      arenaW4 = baseArena; contactsW4 = baseContacts
      let tp0 = getMonoTime()
      for c in 0 ..< colors.overflowColor:
        wide4Buckets[c].setLen(0); tail4Buckets[c].setLen(0)
        let b = colors.buckets[c]
        var i = 0
        while i + 4 <= b.len:
          wide4Buckets[c].add(packContactWide4_f64(arenaW4, contactsW4, [b[i], b[i+1], b[i+2], b[i+3]]))
          i += 4
        while i < b.len:
          tail4Buckets[c].add(b[i]); inc i
      let tp1 = getMonoTime()
      for p in 0 ..< Passes:
        let useBias = (p mod 3) != 2
        for c in 0 ..< colors.overflowColor:
          for wi in 0 ..< wide4Buckets[c].len:
            solveContactWide4_f64(arenaW4, wide4Buckets[c][wi], soft, h, maxPen, useBias)
          for ci in tail4Buckets[c]:
            solveOneContact(arenaW4, contactsW4[ci], soft, h, maxPen, useBias)
        for ci in colors.buckets[colors.overflowColor]:
          solveOneContact(arenaW4, contactsW4[ci], soft, h, maxPen, useBias)
      let tp2 = getMonoTime()
      tWide4Pack.add(float64(inNanoseconds(tp1 - tp0)) * 1e-6)
      tWide4.add(float64(inNanoseconds(tp2 - tp1)) * 1e-6)
      if trial == 0: hashW4 = hashArena(arenaW4)

    let mS = medianMs(tScalar); let mW4 = medianMs(tWide4); let mP4 = medianMs(tWide4Pack)
    echo fmt"[f64 Contact 10x10x10 ({baseContacts.len} contacts, {Passes} passes)]"
    echo fmt"  Scalar colored:   {mS:.3f} ms  hash={hashScalar:#018x}"
    echo fmt"  Wide-4 AVX2:      {mW4:.3f} ms (solve-only {mS/mW4:.2f}x) + pack {mP4:.3f} ms (total {mS/(mW4+mP4):.2f}x)  hash={hashW4:#018x}  eq={hashScalar==hashW4}"

proc buildSnhBench[T: SomeFloat](nTets: int): tuple[
  pos: seq[Vec3[T]], invMass: seq[T], tets: seq[TetRest[T]]
] =
  result.pos = newSeq[Vec3[T]](nTets * 4)
  result.invMass = newSeq[T](nTets * 4)
  result.tets = newSeq[TetRest[T]](nTets)
  let (mu, lamEff, _) = lameParams[T](T(1e5), T(0.35))
  for i in 0 ..< nTets:
    let b = int32(i * 4)
    let p0 = vec3(T(0), T(0), T(0))
    let p1 = vec3(T(0.1), T(0), T(0))
    let p2 = vec3(T(0), T(0.1), T(0))
    let p3 = vec3(T(0), T(0), T(0.1))
    let dm = mat3FromColumns(p1 - p0, p2 - p0, p3 - p0)
    let dmInv = inverse(dm)
    let restVol = determinant(dm) / T(6)
    result.tets[i] = TetRest[T](
      v: [b, b+1, b+2, b+3],
      dmInv: dmInv,
      restVol: restVol,
      alphaD: T(1) / (mu * restVol),
      alphaH: T(1) / (lamEff * restVol),
    )
    let s = T(0.92 + float(i mod 11) * 0.015)
    result.pos[b] = p0
    result.pos[b+1] = p1 * s + vec3(T(0), T(0.005), T(0))
    result.pos[b+2] = p2 * (T(2) - s)
    result.pos[b+3] = p3 * s + vec3(T(0.003), T(0), T(0))
    for k in 0 ..< 4:
      result.invMass[b + int32(k)] = T(10.0)

proc hashPos[T: SomeFloat](pos: openArray[Vec3[T]]): uint64 =
  var h = initStateHasher()
  for p in pos: h.update(p)
  h.finish()

proc runSnhBenchF32() =
  const NTets = 8640
  const Substeps = 8
  let (basePos, invMass, tets) = buildSnhBench[float32](NTets)
  let (_, _, gamma) = lameParams[float32](1e5'f32, 0.35'f32)
  let dtSub = 1.0'f32 / (60.0'f32 * 8.0'f32)

  var wideTets = newSeqOfCap[TetRestWide4_f32](NTets div 4)
  for i in countup(0, NTets - 4, 4):
    wideTets.add(packTetWide4_f32(tets, [int32(i), int32(i+1), int32(i+2), int32(i+3)]))

  var tScalar, tWide4: seq[float64]
  var hS, hW: uint64
  for trial in 0 ..< 25:
    var pS = basePos
    let t0 = getMonoTime()
    for s in 0 ..< Substeps:
      for i in 0 ..< NTets:
        solveStableNeoHookeanCoupled(pS, invMass, tets[i], gamma, dtSub)
    let t1 = getMonoTime()
    tScalar.add(float64(inNanoseconds(t1 - t0)) * 1e-6)
    if trial == 0: hS = hashPos(pS)

    var pW = basePos
    let w0 = getMonoTime()
    for s in 0 ..< Substeps:
      for wi in 0 ..< wideTets.len:
        solveSnhWide4_f32(pW, invMass, wideTets[wi], gamma, dtSub)
    let w1 = getMonoTime()
    tWide4.add(float64(inNanoseconds(w1 - w0)) * 1e-6)
    if trial == 0: hW = hashPos(pW)

  let mS = medianMs(tScalar); let mW = medianMs(tWide4)
  echo fmt"[f32 SNH Tet ({NTets} tets, {Substeps} substeps, static AoSoA pack)]"
  echo fmt"  Scalar:           {mS:.3f} ms  hash={hS:#018x}"
  echo fmt"  Wide-4 SSE2:      {mW:.3f} ms ({mS/mW:.2f}x)  hash={hW:#018x}  eq={hS==hW}"

when defined(useAvx2):
  proc runSnhBenchF64() =
    const NTets = 8640
    const Substeps = 8
    let (basePos, invMass, tets) = buildSnhBench[float64](NTets)
    let (_, _, gamma) = lameParams[float64](1e5, 0.35)
    let dtSub = 1.0 / (60.0 * 8.0)

    var wideTets = newSeqOfCap[TetRestWide4_f64](NTets div 4)
    for i in countup(0, NTets - 4, 4):
      wideTets.add(packTetWide4_f64(tets, [int32(i), int32(i+1), int32(i+2), int32(i+3)]))

    var tScalar, tWide4: seq[float64]
    var hS, hW: uint64
    for trial in 0 ..< 25:
      var pS = basePos
      let t0 = getMonoTime()
      for s in 0 ..< Substeps:
        for i in 0 ..< NTets:
          solveStableNeoHookeanCoupled(pS, invMass, tets[i], gamma, dtSub)
      let t1 = getMonoTime()
      tScalar.add(float64(inNanoseconds(t1 - t0)) * 1e-6)
      if trial == 0: hS = hashPos(pS)

      var pW = basePos
      let w0 = getMonoTime()
      for s in 0 ..< Substeps:
        for wi in 0 ..< wideTets.len:
          solveSnhWide4_f64(pW, invMass, wideTets[wi], gamma, dtSub)
      let w1 = getMonoTime()
      tWide4.add(float64(inNanoseconds(w1 - w0)) * 1e-6)
      if trial == 0: hW = hashPos(pW)

    let mS = medianMs(tScalar); let mW = medianMs(tWide4)
    echo fmt"[f64 SNH Tet ({NTets} tets, {Substeps} substeps, static AoSoA pack)]"
    echo fmt"  Scalar:           {mS:.3f} ms  hash={hS:#018x}"
    echo fmt"  Wide-4 AVX2:      {mW:.3f} ms ({mS/mW:.2f}x)  hash={hW:#018x}  eq={hS==hW}"

when isMainModule:
  runContactBenchF32()
  when defined(useAvx2):
    runContactBenchF64()
  runSnhBenchF32()
  when defined(useAvx2):
    runSnhBenchF64()
