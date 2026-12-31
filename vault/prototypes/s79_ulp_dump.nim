## Slice 79 probe (Note 314): dump float64 inputs/outputs as hex for an mpmath ULP check, plus ns/call timing.
import std/[math, strutils, times, monotimes]
var s = 0x243F6A8885A308D3'u64
proc nxt(): float64 =
  s = s xor (s shl 13); s = s xor (s shr 7); s = s xor (s shl 17)
  float64(s shr 11) / float64(1'u64 shl 53)
const N = 3000
template dump(name: string; gen: untyped; f: untyped) =
  var sinkv = 0.0
  var xs: seq[float64]
  for i in 0 ..< N:
    let u {.inject.} = nxt()
    xs.add gen
  for x {.inject.} in xs:
    let y = f
    echo name, " ", toHex(cast[uint64](x)), " ", toHex(cast[uint64](y))
  let t0 = getMonoTime()
  for rep in 0 ..< 200:
    for x {.inject.} in xs: sinkv += f
  let ns = float((getMonoTime() - t0).inNanoseconds) / float(200 * N)
  stderr.writeLine name, " ns/call=", formatFloat(ns, ffDecimal, 2), " ", sinkv > 1e300
dump("sin", (u - 0.5) * 200.0, sin(x))
dump("cos", (u - 0.5) * 200.0, cos(x))
dump("tan", (u - 0.5) * 3.0, tan(x))
dump("exp", (u - 0.5) * 60.0, exp(x))
dump("log", u * 1e3 + 1e-6, ln(x))
dump("pow", u * 10.0 + 0.01, pow(x, 1.7))
dump("atan", (u - 0.5) * 40.0, arctan(x))
dump("atan2", (u - 0.5) * 40.0, arctan2(x, 1.3))
dump("tanh", (u - 0.5) * 10.0, tanh(x))
dump("sinh", (u - 0.5) * 10.0, sinh(x))
dump("cosh", (u - 0.5) * 10.0, cosh(x))
dump("acos", u * 2.0 - 1.0, arccos(x))
dump("erf", (u - 0.5) * 6.0, erf(x))
dump("cbrt", (u - 0.5) * 100.0, cbrt(x))
dump("hypot", u * 50.0, hypot(x, 3.7))
dump("log10", u * 1e3 + 1e-6, log10(x))
