## Build Slice 79 (Notes 313-316): deterministic float64 libm — gates S79-1..4.
## S79-1 probe digests (f64 stored; f32 reported), S79-2 ULP vs mpmath, S79-3 no hidden glibc float64 math,
## S79-4 end-to-end world digests (step/tryStep) identical when this binary reruns under a different glibc
## code path (GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F,-AVX), swept over scenes and time steps.
import std/[unittest, math, strutils, os, osproc, strtabs, strformat, algorithm, streams]
import nim_physics
import ./slice67_nonfinite_fixtures
import ./slice79_ulp_ref

const tunable79 = "glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F,-AVX"

# --- S79-1 probe (same inputs and hashing as vault/prototypes/s79_libm_probe.nim) ---------------------------
var s79 = 0x9E3779B97F4A7C15'u64
proc nxt79(): float64 =
  s79 = s79 xor (s79 shl 13); s79 = s79 xor (s79 shr 7); s79 = s79 xor (s79 shl 17)
  float64(s79 shr 11) / float64(1'u64 shl 53)
proc fnv79(h: var uint64; x: float64) =
  let b = cast[uint64](x)
  for i in 0..7: h = (h xor ((b shr (8*i)) and 0xff)) * 0x100000001b3'u64
template probe79(acc: var seq[string]; name: string; body, body32: untyped) =
  s79 = 0x9E3779B97F4A7C15'u64
  var h64 = 0xcbf29ce484222325'u64
  var h32 = 0xcbf29ce484222325'u64
  for i in 0 ..< 200000:
    let u {.inject.} = nxt79()
    let x {.inject.} = (u - 0.5) * 20.0
    let p {.inject.} = u * 10.0 + 1e-3
    fnv79(h64, body)
    let x32 {.inject.} = float32(x)
    let p32 {.inject.} = float32(p)
    fnv79(h32, float64(body32))
  acc.add name & " f64=" & toHex(h64) & " f32=" & toHex(h32)

proc probeDigests79(): seq[string] =
  probe79(result, "sin", sin(x), sin(x32))
  probe79(result, "cos", cos(x), cos(x32))
  probe79(result, "tan", tan(x), tan(x32))
  probe79(result, "exp", exp(x), exp(x32))
  probe79(result, "ln", ln(p), ln(p32))
  probe79(result, "pow", pow(p, x * 0.1), pow(p32, x32 * 0.1'f32))
  probe79(result, "arctan", arctan(x), arctan(x32))
  probe79(result, "arctan2", arctan2(x, p - 5.0), arctan2(x32, p32 - 5'f32))
  probe79(result, "tanh", tanh(x * 0.3), tanh(x32 * 0.3'f32))
  probe79(result, "sinh", sinh(x * 0.3), sinh(x32 * 0.3'f32))
  probe79(result, "cosh", cosh(x * 0.3), cosh(x32 * 0.3'f32))
  probe79(result, "arccos", arccos(u * 2.0 - 1.0), arccos(float32(u) * 2'f32 - 1'f32))
  probe79(result, "erf", erf(x * 0.2), erf(x32 * 0.2'f32))
  probe79(result, "cbrt", cbrt(x), cbrt(x32))
  probe79(result, "hypot", hypot(x, p), hypot(x32, p32))
  probe79(result, "log10", log10(p), log10(p32))
  probe79(result, "sqrt", sqrt(p), sqrt(p32))
  # sincos pattern (gcc fuses sin+cos of one argument into sincos) and asinh
  probe79(result, "sincos", sin(x) * 3.0 + cos(x), sin(x32) * 3'f32 + cos(x32))
  probe79(result, "arcsinh", arcsinh(x * 5.0), arcsinh(x32 * 5'f32))

const stored64 = [
  ("sin", "6F5035AB0AF91067"), ("cos", "B38A4D5487BE4AA2"), ("tan", "C12D0E9CA2FF9553"),
  ("exp", "D405DA7E34FED53E"), ("ln", "EB95C1DE0CA2ABD6"), ("pow", "B661C9E552DEA420"),
  ("arctan", "CB0BD4BD5D66026A"), ("arctan2", "2B4445DD488B1AFA"), ("tanh", "803233225F9B0535"),
  ("sinh", "8270C68BD018E76E"), ("cosh", "820AB04B94C6C0A8"), ("arccos", "094E2DA46628BB16"),
  ("erf", "93DC742E48EA64AA"), ("cbrt", "221273D7D5B01CC2"), ("hypot", "0603A2A04030B2FC"),
  ("log10", "67F2F865DAD2CB02"), ("sqrt", "FC2E04CE1F2BB1FC")]

# --- S79-4 end-to-end scenes ---------------------------------------------------------------------------------
const scenes79 = ["vehicle", "mooring", "mpm", "combined", "rod", "aero", "orbital", "art"]
const dtScale79 = [1.0, 0.25, 0.0625]

proc sceneDigests79[T: SomeFloat](): seq[string] =
  for name in scenes79:
    for k in dtScale79:
      var w = makeScene[T](name)
      var ok = true
      let dt = dtOf[T](name) * T(k)
      for i in 0 ..< 12:
        if i mod 2 == 0: ok = ok and w.tryStep(dt).isOk
        else: w.step(dt)
      result.add &"{$T} {name} k={k} ok={ok} {digest(w)}"

proc childLines79(): seq[string] =
  result.add probeDigests79()
  result.add sceneDigests79[float64]()
  result.add sceneDigests79[float32]()

if getEnv("S79_CHILD") == "1":
  for l in childLines79(): echo l
  quit(0)

proc runChild79(tunable: string): seq[string] =
  var env = newStringTable(modeCaseSensitive)
  for k, v in envPairs(): env[k] = v
  env["S79_CHILD"] = "1"
  if tunable.len > 0: env["GLIBC_TUNABLES"] = tunable
  let p = startProcess(getAppFilename(), args = [], env = env, options = {poStdErrToStdOut})
  let outp = p.outputStream.readAll()
  let code = p.waitForExit()
  p.close()
  doAssert code == 0, "child failed: " & outp
  outp.strip.splitLines

func ulpDist(a, b: float64): uint64 =
  proc key(x: float64): int64 =
    let i = cast[int64](x)
    if i < 0: int64.low - i else: i
  let d = key(a) - key(b)
  uint64(abs(d))

suite "Slice 79 deterministic float64 libm":
  test "S79-1 probe digests":
    let lines = probeDigests79()
    echo "S79-1 libm: ", detLibmVersion()
    var matched = 0
    for (name, hv) in stored64:
      for l in lines:
        if l.startsWith(name & " f64="):
          let got = l.split(" ")[1][4 .. ^1]
          if got == hv: inc matched
          else: checkpoint &"{name}: f64={got} stored={hv}"
    echo &"S79-1 f64 stored digests matched {matched}/{stored64.len} (f32 digests reported only: platform libm)"
    for l in lines: echo "  ", l
    when detLibmEnabled:
      check matched == stored64.len

  test "S79-2 accuracy vs mpmath (200-bit, round-to-nearest)":
    var worst: seq[(string, uint64)]
    var maxAll = 0'u64
    var i = 0
    while i < ulpRef79.len:
      let name = ulpRef79[i][0]
      var w = 0'u64
      while i < ulpRef79.len and ulpRef79[i][0] == name:
        let x = cast[float64](ulpRef79[i][1])
        let want = cast[float64](ulpRef79[i][2])
        let got = case name
          of "sin": sin(x)
          of "cos": cos(x)
          of "tan": tan(x)
          of "exp": exp(x)
          of "ln": ln(x)
          of "pow17": pow(x, 1.7)
          of "arctan": arctan(x)
          of "arctan2": arctan2(x, 1.3)
          of "tanh": tanh(x)
          of "sinh": sinh(x)
          of "cosh": cosh(x)
          of "arccos": arccos(x)
          of "arcsin": arcsin(x)
          of "erf": erf(x)
          of "cbrt": cbrt(x)
          of "hypot": hypot(x, 3.7)
          of "log10": log10(x)
          of "arcsinh": arcsinh(x)
          else: NaN
        w = max(w, ulpDist(got, want))
        inc i
      worst.add (name, w)
      maxAll = max(maxAll, w)
    echo "S79-2 max ULP distance to the correctly rounded value per function: ", worst
    check maxAll <= 2

  test "S79-3 no float64 libm imports from the shared library":
    let nmExe = findExe("nm")
    if nmExe.len == 0:
      echo "S79-3 skipped: nm not found"
    else:
      let (o, code) = execCmdEx(nmExe & " -D " & quoteShell(getAppFilename()))
      check code == 0
      const banned = ["exp", "log", "log10", "log2", "pow", "sin", "cos", "tan", "sincos", "atan", "atan2",
        "asin", "acos", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "erf", "erfc", "expm1", "log1p",
        "cbrt", "hypot"]
      var found: seq[string]
      for line in o.splitLines:
        let parts = line.splitWhitespace
        if parts.len >= 2 and parts[^2] == "U":
          let sym = parts[^1].split('@')[0]
          if sym in banned: found.add sym
      found.sort()
      echo "S79-3 float64 libm imports: ", (if found.len == 0: "none" else: found.join(","))
      when detLibmEnabled:
        check found.len == 0

  test "S79-4 world digests identical across glibc code paths (scenes x dt sweep, f64 and f32)":
    when defined(linux):
      let a = runChild79("")
      let b = runChild79(tunable79)
      check a.len == b.len
      var same = 0
      var sceneLines = 0
      for i in 0 ..< min(a.len, b.len):
        if a[i] == b[i]: inc same
        else: checkpoint "differs: " & a[i] & "  vs  " & b[i]
        if a[i].startsWith("float"): inc sceneLines
      echo &"S79-4 identical lines {same}/{a.len} ({sceneLines} scene digests = {scenes79.len} scenes x {dtScale79.len} dt x 2 precisions; rest are probe digests)"
      for l in a:
        if "ok=false" in l: checkpoint "tryStep failed: " & l
      when detLibmEnabled:
        check same == a.len
        for l in a: check "ok=false" notin l
    else:
      echo "S79-4 skipped: GLIBC_TUNABLES is Linux/glibc only"
