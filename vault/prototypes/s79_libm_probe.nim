## Slice 79 probe (Note 313): hash float64/float32 libm outputs over fixed pseudo-random inputs, per function.
## Run twice, with and without GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,..., and compare the digests.
import std/[math, strutils]
var s = 0x9E3779B97F4A7C15'u64
proc nxt(): float64 =
  s = s xor (s shl 13); s = s xor (s shr 7); s = s xor (s shl 17)
  float64(s shr 11) / float64(1'u64 shl 53)
proc fnv(h: var uint64; x: float64) =
  let b = cast[uint64](x)
  for i in 0..7: h = (h xor ((b shr (8*i)) and 0xff)) * 0x100000001b3'u64
proc fnv32(h: var uint64; x: float32) = fnv(h, float64(x))
const N = 200000
template probe(name: string; body: untyped; body32: untyped) =
  s = 0x9E3779B97F4A7C15'u64
  var h64 = 0xcbf29ce484222325'u64
  var h32 = 0xcbf29ce484222325'u64
  for i in 0 ..< N:
    let u {.inject.} = nxt()
    let x {.inject.} = (u - 0.5) * 20.0
    let p {.inject.} = u * 10.0 + 1e-3
    fnv(h64, body)
    let x32 {.inject.} = float32(x)
    let p32 {.inject.} = float32(p)
    fnv32(h32, body32)
  echo name, " f64=", toHex(h64), " f32=", toHex(h32)
probe("sin", sin(x), sin(x32))
probe("cos", cos(x), cos(x32))
probe("tan", tan(x), tan(x32))
probe("exp", exp(x), exp(x32))
probe("ln", ln(p), ln(p32))
probe("pow", pow(p, x * 0.1), pow(p32, x32 * 0.1'f32))
probe("arctan", arctan(x), arctan(x32))
probe("arctan2", arctan2(x, p - 5.0), arctan2(x32, p32 - 5'f32))
probe("tanh", tanh(x * 0.3), tanh(x32 * 0.3'f32))
probe("sinh", sinh(x * 0.3), sinh(x32 * 0.3'f32))
probe("cosh", cosh(x * 0.3), cosh(x32 * 0.3'f32))
probe("arccos", arccos(u * 2.0 - 1.0), arccos(float32(u) * 2'f32 - 1'f32))
probe("erf", erf(x * 0.2), erf(x32 * 0.2'f32))
probe("cbrt", cbrt(x), cbrt(x32))
probe("hypot", hypot(x, p), hypot(x32, p32))
probe("log10", log10(p), log10(p32))
probe("sqrt", sqrt(p), sqrt(p32))
