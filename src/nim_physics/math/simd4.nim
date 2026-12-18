## Layer 0: Portable Wide-4 SIMD Primitives parameterized over `T: SomeFloat`.
##
## Uses:
## - Hardware SSE2 `__m128` for `float32` on x86-64 (GCC/Clang, default build)
## - Hardware AVX2 `__m256d` for `float64` on x86-64 when compiled with `-d:useAvx2`
## - Cartograph widget `universal-simd4-nim` portable `array[4, T]` backend for
##   `float64` default builds, non-x86-64 architectures, or `-d:simd4Scalar`.
##
## All backends obey IEEE-754 arithmetic under `-ffp-contract=off` and produce
## bitwise-identical results to scalar evaluation.

import std/math
import ./vec3
import ./mat3
from ../../../cg/universal_simd4_nim/src/simd4_lib as portable_simd4 import nil

when defined(amd64) and (defined(gcc) or defined(clang)) and not defined(simd4Scalar):
  const useSse2F32* = true
else:
  const useSse2F32* = false

when defined(amd64) and (defined(gcc) or defined(clang)) and defined(useAvx2) and not defined(simd4Scalar):
  const useAvx2F64* = true
  {.passC: "-mavx2".}
else:
  const useAvx2F64* = false

template useWide4Kernel*(T: typedesc): bool =
  ## Returns true when Wide-4 AoSoA SIMD uses hardware vector instructions for `T`
  ## (SSE2 for float32, AVX2 for float64 with -d:useAvx2). Skips AoSoA pack/unpack
  ## overhead when `T` would otherwise fall back to scalar array[4, T].
  (T is float32 and useSse2F32) or (T is float64 and useAvx2F64)

when useSse2F32:
  {.emit: """
  #include <xmmintrin.h>
  #include <emmintrin.h>
  """.}

  type
    M128 {.importc: "__m128", header: "<xmmintrin.h>", bycopy.} = object

  func mmSet1Ps(x: float32): M128 {.importc: "_mm_set1_ps", header: "<xmmintrin.h>".}
  func mmSetPs(d, c, b, a: float32): M128 {.importc: "_mm_set_ps", header: "<xmmintrin.h>".}
  func mmAddPs(a, b: M128): M128 {.importc: "_mm_add_ps", header: "<xmmintrin.h>".}
  func mmSubPs(a, b: M128): M128 {.importc: "_mm_sub_ps", header: "<xmmintrin.h>".}
  func mmMulPs(a, b: M128): M128 {.importc: "_mm_mul_ps", header: "<xmmintrin.h>".}
  func mmDivPs(a, b: M128): M128 {.importc: "_mm_div_ps", header: "<xmmintrin.h>".}
  func mmSqrtPs(a: M128): M128 {.importc: "_mm_sqrt_ps", header: "<xmmintrin.h>".}
  func mmMinPs(a, b: M128): M128 {.importc: "_mm_min_ps", header: "<xmmintrin.h>".}
  func mmMaxPs(a, b: M128): M128 {.importc: "_mm_max_ps", header: "<xmmintrin.h>".}
  func mmCmpGtPs(a, b: M128): M128 {.importc: "_mm_cmpgt_ps", header: "<xmmintrin.h>".}
  func mmCmpGePs(a, b: M128): M128 {.importc: "_mm_cmpge_ps", header: "<xmmintrin.h>".}
  func mmCmpLtPs(a, b: M128): M128 {.importc: "_mm_cmplt_ps", header: "<xmmintrin.h>".}
  func mmCmpLePs(a, b: M128): M128 {.importc: "_mm_cmple_ps", header: "<xmmintrin.h>".}
  func mmAndPs(a, b: M128): M128 {.importc: "_mm_and_ps", header: "<xmmintrin.h>".}
  func mmAndNotPs(a, b: M128): M128 {.importc: "_mm_andnot_ps", header: "<xmmintrin.h>".}
  func mmOrPs(a, b: M128): M128 {.importc: "_mm_or_ps", header: "<xmmintrin.h>".}
  func mmXorPs(a, b: M128): M128 {.importc: "_mm_xor_ps", header: "<xmmintrin.h>".}
  proc mmStoreuPs(p: ptr float32; v: M128) {.importc: "_mm_storeu_ps", header: "<xmmintrin.h>".}
  func mmLoaduPs(p: ptr float32): M128 {.importc: "_mm_loadu_ps", header: "<xmmintrin.h>".}

when not useSse2F32:
  type M128 = object
when not useAvx2F64:
  type M256d = object

when useAvx2F64:
  {.emit: """
  #include <immintrin.h>
  """.}

  type
    M256d {.importc: "__m256d", header: "<immintrin.h>", bycopy.} = object

  func mm256Set1Pd(x: float64): M256d {.importc: "_mm256_set1_pd", header: "<immintrin.h>".}
  func mm256SetPd(d, c, b, a: float64): M256d {.importc: "_mm256_set_pd", header: "<immintrin.h>".}
  func mm256AddPd(a, b: M256d): M256d {.importc: "_mm256_add_pd", header: "<immintrin.h>".}
  func mm256SubPd(a, b: M256d): M256d {.importc: "_mm256_sub_pd", header: "<immintrin.h>".}
  func mm256MulPd(a, b: M256d): M256d {.importc: "_mm256_mul_pd", header: "<immintrin.h>".}
  func mm256DivPd(a, b: M256d): M256d {.importc: "_mm256_div_pd", header: "<immintrin.h>".}
  func mm256SqrtPd(a: M256d): M256d {.importc: "_mm256_sqrt_pd", header: "<immintrin.h>".}
  func mm256MinPd(a, b: M256d): M256d {.importc: "_mm256_min_pd", header: "<immintrin.h>".}
  func mm256MaxPd(a, b: M256d): M256d {.importc: "_mm256_max_pd", header: "<immintrin.h>".}
  func mm256CmpPd(a, b: M256d; imm8: cint): M256d {.importc: "_mm256_cmp_pd", header: "<immintrin.h>".}
  func mm256AndPd(a, b: M256d): M256d {.importc: "_mm256_and_pd", header: "<immintrin.h>".}
  func mm256AndNotPd(a, b: M256d): M256d {.importc: "_mm256_andnot_pd", header: "<immintrin.h>".}
  func mm256OrPd(a, b: M256d): M256d {.importc: "_mm256_or_pd", header: "<immintrin.h>".}
  func mm256XorPd(a, b: M256d): M256d {.importc: "_mm256_xor_pd", header: "<immintrin.h>".}
  proc mm256StoreuPd(p: ptr float64; v: M256d) {.importc: "_mm256_storeu_pd", header: "<immintrin.h>".}
  func mm256LoaduPd(p: ptr float64): M256d {.importc: "_mm256_loadu_pd", header: "<immintrin.h>".}

type
  Float4*[T: SomeFloat] = object
    when T is float32 and useSse2F32:
      raw*: M128
    elif T is float64 and useAvx2F64:
      raw*: M256d
    else:
      raw*: portable_simd4.Float4[T]

  Mask4*[T: SomeFloat] = object
    when T is float32 and useSse2F32:
      raw*: M128
    elif T is float64 and useAvx2F64:
      raw*: M256d
    else:
      raw*: portable_simd4.Mask4[T]

  Vec3x4*[T: SomeFloat] = object
    x*, y*, z*: Float4[T]

  Mat3x4*[T: SomeFloat] = object
    c0*, c1*, c2*: Vec3x4[T]

func splat4*[T: SomeFloat](v: T): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmSet1Ps(v))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256Set1Pd(v))
  else:
    Float4[T](raw: portable_simd4.splat4(v))

func set4*[T: SomeFloat](v0, v1, v2, v3: T): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmSetPs(v3, v2, v1, v0))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256SetPd(v3, v2, v1, v0))
  else:
    Float4[T](raw: portable_simd4.set4(v0, v1, v2, v3))

func pack4*[T: SomeFloat](arr: array[4, T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    var tmp = arr
    Float4[float32](raw: mmLoaduPs(addr tmp[0]))
  elif T is float64 and useAvx2F64:
    var tmp = arr
    Float4[float64](raw: mm256LoaduPd(addr tmp[0]))
  else:
    Float4[T](raw: portable_simd4.pack4(arr))

func unpack4*[T: SomeFloat](v: Float4[T]): array[4, T] {.inline.} =
  when T is float32 and useSse2F32:
    mmStoreuPs(addr result[0], v.raw)
  elif T is float64 and useAvx2F64:
    mm256StoreuPd(addr result[0], v.raw)
  else:
    result = portable_simd4.unpack4(v.raw)

func `+`*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmAddPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256AddPd(a.raw, b.raw))
  else:
    Float4[T](raw: portable_simd4.`+`(a.raw, b.raw))

func `-`*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmSubPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256SubPd(a.raw, b.raw))
  else:
    Float4[T](raw: portable_simd4.`-`(a.raw, b.raw))

func `*`*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmMulPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256MulPd(a.raw, b.raw))
  else:
    Float4[T](raw: portable_simd4.`*`(a.raw, b.raw))

func `/`*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmDivPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256DivPd(a.raw, b.raw))
  else:
    Float4[T](raw: portable_simd4.`/`(a.raw, b.raw))

func neg4*[T: SomeFloat](a: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmXorPs(a.raw, mmSet1Ps(-0.0'f32)))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256XorPd(a.raw, mm256Set1Pd(-0.0'f64)))
  else:
    Float4[T](raw: portable_simd4.neg4(a.raw))

func `-`*[T: SomeFloat](a: Float4[T]): Float4[T] {.inline.} =
  neg4(a)

func sqrt4*[T: SomeFloat](a: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmSqrtPs(a.raw))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256SqrtPd(a.raw))
  else:
    Float4[T](raw: portable_simd4.sqrt4(a.raw))

func abs4*[T: SomeFloat](a: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmAndNotPs(mmSet1Ps(-0.0'f32), a.raw))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256AndNotPd(mm256Set1Pd(-0.0'f64), a.raw))
  else:
    Float4[T](raw: portable_simd4.abs4(a.raw))

func min4*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmMinPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256MinPd(a.raw, b.raw))
  else:
    Float4[T](raw: portable_simd4.min4(a.raw, b.raw))

func max4*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmMaxPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256MaxPd(a.raw, b.raw))
  else:
    Float4[T](raw: portable_simd4.max4(a.raw, b.raw))

func clamp4*[T: SomeFloat](v, lo, hi: Float4[T]): Float4[T] {.inline.} =
  min4(max4(v, lo), hi)

func cmpGt4*[T: SomeFloat](a, b: Float4[T]): Mask4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Mask4[float32](raw: mmCmpGtPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Mask4[float64](raw: mm256CmpPd(a.raw, b.raw, 30.cint)) # _CMP_GT_OQ
  else:
    Mask4[T](raw: portable_simd4.cmpGt4(a.raw, b.raw))

func cmpGe4*[T: SomeFloat](a, b: Float4[T]): Mask4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Mask4[float32](raw: mmCmpGePs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Mask4[float64](raw: mm256CmpPd(a.raw, b.raw, 29.cint)) # _CMP_GE_OQ
  else:
    Mask4[T](raw: portable_simd4.cmpGe4(a.raw, b.raw))

func cmpLt4*[T: SomeFloat](a, b: Float4[T]): Mask4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Mask4[float32](raw: mmCmpLtPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Mask4[float64](raw: mm256CmpPd(a.raw, b.raw, 17.cint)) # _CMP_LT_OQ
  else:
    Mask4[T](raw: portable_simd4.cmpLt4(a.raw, b.raw))

func cmpLe4*[T: SomeFloat](a, b: Float4[T]): Mask4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Mask4[float32](raw: mmCmpLePs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Mask4[float64](raw: mm256CmpPd(a.raw, b.raw, 18.cint)) # _CMP_LE_OQ
  else:
    Mask4[T](raw: portable_simd4.cmpLe4(a.raw, b.raw))

func makeMask4*[T: SomeFloat](m0, m1, m2, m3: bool): Mask4[T] {.inline.} =
  cmpGt4(
    set4(
      (if m0: T(1) else: T(0)),
      (if m1: T(1) else: T(0)),
      (if m2: T(1) else: T(0)),
      (if m3: T(1) else: T(0)),
    ),
    splat4(T(0)),
  )

func and4*[T: SomeFloat](a, b: Mask4[T]): Mask4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Mask4[float32](raw: mmAndPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Mask4[float64](raw: mm256AndPd(a.raw, b.raw))
  else:
    Mask4[T](raw: portable_simd4.and4(a.raw, b.raw))

func or4*[T: SomeFloat](a, b: Mask4[T]): Mask4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Mask4[float32](raw: mmOrPs(a.raw, b.raw))
  elif T is float64 and useAvx2F64:
    Mask4[float64](raw: mm256OrPd(a.raw, b.raw))
  else:
    Mask4[T](raw: portable_simd4.or4(a.raw, b.raw))

func not4*[T: SomeFloat](a: Mask4[T]): Mask4[T] {.inline.} =
  when T is float32 and useSse2F32:
    let allOnes = mmCmpLePs(mmSet1Ps(0.0'f32), mmSet1Ps(0.0'f32))
    Mask4[float32](raw: mmAndNotPs(a.raw, allOnes))
  elif T is float64 and useAvx2F64:
    let allOnes = mm256CmpPd(mm256Set1Pd(0.0'f64), mm256Set1Pd(0.0'f64), 18.cint)
    Mask4[float64](raw: mm256AndNotPd(a.raw, allOnes))
  else:
    Mask4[T](raw: portable_simd4.not4(a.raw))

func select4*[T: SomeFloat](mask: Mask4[T]; trueVal, falseVal: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmOrPs(mmAndPs(mask.raw, trueVal.raw), mmAndNotPs(mask.raw, falseVal.raw)))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256OrPd(mm256AndPd(mask.raw, trueVal.raw), mm256AndNotPd(mask.raw, falseVal.raw)))
  else:
    Float4[T](raw: portable_simd4.select4(mask.raw, trueVal.raw, falseVal.raw))

func maskZero4*[T: SomeFloat](mask: Mask4[T]; val: Float4[T]): Float4[T] {.inline.} =
  when T is float32 and useSse2F32:
    Float4[float32](raw: mmAndPs(mask.raw, val.raw))
  elif T is float64 and useAvx2F64:
    Float4[float64](raw: mm256AndPd(mask.raw, val.raw))
  else:
    Float4[T](raw: portable_simd4.maskZero4(mask.raw, val.raw))

func vec3x4*[T: SomeFloat](x, y, z: Float4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: x, y: y, z: z)

func zeroVec3x4*[T: SomeFloat](): Vec3x4[T] {.inline.} =
  let z = splat4(T(0))
  Vec3x4[T](x: z, y: z, z: z)

func packVec3x4*[T: SomeFloat](a, b, c, d: Vec3[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](
    x: set4(a.x, b.x, c.x, d.x),
    y: set4(a.y, b.y, c.y, d.y),
    z: set4(a.z, b.z, c.z, d.z),
  )

func unpackVec3x4*[T: SomeFloat](v: Vec3x4[T]): array[4, Vec3[T]] {.inline.} =
  let xs = unpack4(v.x)
  let ys = unpack4(v.y)
  let zs = unpack4(v.z)
  [
    vec3(xs[0], ys[0], zs[0]),
    vec3(xs[1], ys[1], zs[1]),
    vec3(xs[2], ys[2], zs[2]),
    vec3(xs[3], ys[3], zs[3]),
  ]

func packMat3x4*[T: SomeFloat](a, b, c, d: Mat3[T]): Mat3x4[T] {.inline.} =
  Mat3x4[T](
    c0: packVec3x4(a.col(0), b.col(0), c.col(0), d.col(0)),
    c1: packVec3x4(a.col(1), b.col(1), c.col(1), d.col(1)),
    c2: packVec3x4(a.col(2), b.col(2), c.col(2), d.col(2)),
  )

func `+`*[T: SomeFloat](a, b: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `-`*[T: SomeFloat](a: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: neg4(a.x), y: neg4(a.y), z: neg4(a.z))

func `*`*[T: SomeFloat](a: Vec3x4[T]; s: Float4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: a.x * s, y: a.y * s, z: a.z * s)

func dot4*[T: SomeFloat](a, b: Vec3x4[T]): Float4[T] {.inline.} =
  (a.x * b.x) + (a.y * b.y) + (a.z * b.z)

func lengthSq4*[T: SomeFloat](a: Vec3x4[T]): Float4[T] {.inline.} =
  dot4(a, a)

func cross4*[T: SomeFloat](a, b: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func mulMatVec4*[T: SomeFloat](m: Mat3x4[T]; v: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](
    x: m.c0.x * v.x + m.c1.x * v.y + m.c2.x * v.z,
    y: m.c0.y * v.x + m.c1.y * v.y + m.c2.y * v.z,
    z: m.c0.z * v.x + m.c1.z * v.y + m.c2.z * v.z,
  )

func mulMatMat4*[T: SomeFloat](a, b: Mat3x4[T]): Mat3x4[T] {.inline.} =
  Mat3x4[T](
    c0: mulMatVec4(a, b.c0),
    c1: mulMatVec4(a, b.c1),
    c2: mulMatVec4(a, b.c2),
  )
