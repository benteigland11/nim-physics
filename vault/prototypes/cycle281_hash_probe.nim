## Cycle 281 probe: measure the runner widget's actual SHA-256 on all baseline sources and binaries.
import std/[os, strutils, monotimes, times, json]
import ../../cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib

proc elapsed(t: MonoTime): float = float(inNanoseconds(getMonoTime() - t)) / 1e9

proc measure(label: string; files: seq[string]) =
  for round in 0 ..< 3:
    let t = getMonoTime()
    var total = 0
    var fields: seq[string]
    for f in files:
      let data = readFile(f)
      total += data.len
      fields.add f
      fields.add sha256Hex(data)
    let key = canonicalKey("probe:", label, fields)
    echo $(%*{"label": label, "round": round, "files": files.len, "bytes": total,
              "seconds": elapsed(t), "key": key})

let root = "/workspace/nim-physics"
doAssert sha256Hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
var sources: seq[string]
var manifest: seq[string]
for line in readFile("/workspace/nim-physics/vault/prototypes/cycle281_logs/tracked_files.txt").splitLines:
  if line.len > 0:
    let path = root / line
    if symlinkExists(path):
      discard # directory symlink src/cg; its target is hashed under cg/
    else:
      sources.add path
var binaries: seq[string]
for n in readFile("/workspace/nim-physics/vault/prototypes/cycle281_logs/manifest.txt").splitLines:
  if n.len > 0: binaries.add root / "build" / "tests" / n
measure("sources", sources)
measure("binaries", binaries)
measure("nim_compiler", @[expandFilename(findExe("nim"))])
