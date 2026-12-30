# Compile against the isolated fast-hash variant to check digest identity.
import std/[os, json, monotimes, times, strutils]
import ../../cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib

when not compiles(referenceSha256Hex("")):
  {.error: "compile this check inside the isolated fast-hash project".}
else:
  var checked = 0
  var seed = 305'u32
  for n in [0, 1, 2, 3, 55, 56, 57, 63, 64, 65, 127, 128, 255, 256, 257, 511, 512, 1024, 16383, 16384, 16385, 65536, 1048576]:
    var s = newString(n)
    for i in 0 ..< n:
      seed = seed * 1664525'u32 + 1013904223'u32
      s[i] = char(seed shr 24)
    doAssert sha256Hex(s) == referenceSha256Hex(s)
    inc checked
  doAssert sha256Hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
  var files: seq[string]
  for root in ["src", "tools", "cg"]:
    for p in walkDirRec(root):
      if p.endsWith(".nim"): files.add p
  for p in files:
    let s = readFile(p)
    doAssert sha256Hex(s) == referenceSha256Hex(s)
  let nim = readFile(findExe("nim"))
  doAssert sha256Hex(nim) == referenceSha256Hex(nim)
  echo $(%*{"boundary_cases": checked, "project_files": files.len, "compiler_bytes": nim.len, "mismatches": 0})
  for round in 0 ..< 4:
    let order = if round mod 2 == 0: @["reference", "fast"] else: @["fast", "reference"]
    for v in order:
      let t = getMonoTime()
      let h = if v == "fast": sha256Hex(nim) else: referenceSha256Hex(nim)
      let e = float(inNanoseconds(getMonoTime() - t)) / 1e9
      echo $(%*{"round": round, "variant": v, "seconds": e, "sha256": h})
