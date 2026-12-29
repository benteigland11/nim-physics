## Compare recorded test logs, ignoring only declared measured-clock fields.
## Usage: compare_test_logs <before-dir> <after-dir>
import std/[os, strutils, algorithm]
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib

proc rulesFor*(name: string): seq[TimingRule] =
  case name
  of "test_slice57_snapshot_subsystems":
    result.add timingRule("N1", [lit("[S57-A "), choice(["float32", "float64"]),
      lit("] cases="), digits(), lit(", all immediate+60-step hashes equal: "),
      choice(["true", "false"]), lit(", elapsed "), num(), lit(" s")])
  of "test_slice65_snapshot_wave4":
    result.add timingRule("N2", [lit("[S65-7 "), choice(["f32", "f64"]), lit("] "),
      anyText(), lit("mismatches=0 ("), num(), lit(" s) -> PASS")])
    result.add timingRule("N3", [lit("[S65-7 "), choice(["f32", "f64"]),
      lit("] sweep wall time "), num(), lit(" s")])
  of "test_slice43_ccd_and_scaling":
    for unit in ["us", "ms"]:
      let base = @[lit("[SCALE-2] "), anyText(), lit(": T4="), num(), lit(unit),
                   lit(" T8="), num(), lit(unit), lit(" ratio="), num(), lit("x")]
      result.add timingRule("N4", base)
      result.add timingRule("N4", base & @[lit(" hash=0x"), anyText()])
    # Allow mixed units between the two measurements.
    for a in ["us", "ms"]:
      for b in ["us", "ms"]:
        if a != b:
          let base = @[lit("[SCALE-2] "), anyText(), lit(": T4="), num(), lit(a),
                       lit(" T8="), num(), lit(b), lit(" ratio="), num(), lit("x")]
          result.add timingRule("N4", base)
          result.add timingRule("N4", base & @[lit(" hash=0x"), anyText()])
  of "test_slice61_snapshot_wave2", "test_slice63_snapshot_wave3":
    let tag = if name == "test_slice61_snapshot_wave2": "S61-8" else: "S63-8"
    result.add timingRule("N5", [lit("[" & tag & " "), choice(["float32", "float64"]),
      lit("] "), anyText(), lit(": bytes="), digits(), lit(" step_median_us="), num(),
      lit(" save_median_us="), num(), lit(" ("), num(), lit("% of step) restore_median_us="),
      num(), lit(" ("), num(), lit("% of step)")])
  of "test_slice66_eulerian_flows":
    result.add timingRule("N6", [lit("[S66-3 "), choice(["float32", "float64"]),
      lit("] "), anyText(), lit("(Ghia -0.21090) "), num(), lit("s")])
  of "test_slice68_two_way_coupling", "test_slice68_two_way_coupling32":
    result.add timingRule("N7", [lit("[S68-10 "), anyText(), lit("] "), anyText(),
      num(), lit(" ms/step"), anyText(), num(), lit(" ms/step"), anyText()])
  of "test_slice68_two_way_sweep", "test_slice68_two_way_sweep32":
    result.add timingRule("N8", [lit("[S68-sweep "), anyText(), lit("] "), digits(),
      lit(" cases in "), num(), lit(" s:"), anyText()])
  of "test_slice68_two_way_world", "test_slice68_two_way_world32":
    result.add timingRule("N9", [lit("[S68-7 "), anyText(), lit("] 2 x "), digits(),
      lit(" steps in "), num(), lit(" s;"), anyText()])
  else: discard

proc optionalRead(path: string): string =
  if fileExists(path): readFile(path) else: ""

proc main() =
  if paramCount() != 2:
    quit("usage: compare_test_logs <before-dir> <after-dir>", 2)
  let before = paramStr(1)
  let after = paramStr(2)
  if not dirExists(before) or not dirExists(after):
    quit("compare_test_logs: input directory does not exist", 2)
  var names: seq[string]
  if fileExists(before / "manifest.txt"):
    for line in readFile(before / "manifest.txt").splitLines:
      if line.strip.len > 0: names.add line.strip
  else:
    for p in walkFiles(before / "test_*.log"):
      let n = extractFilename(p).changeFileExt("")
      if n.endsWith(".compile") or n.endsWith(".run") or "__shard" in n: continue
      names.add n
  names.sort()
  if names.len == 0: quit("compare_test_logs: no baseline files", 1)

  var failures, identical, timingOnly = 0
  for n in names:
    let hasSeparated = fileExists(before / (n & ".run.log"))
    let bp = if hasSeparated: before / (n & ".run.log") else: before / (n & ".log")
    let ap = after / (n & ".run.log")
    if not fileExists(bp) or not fileExists(ap):
      echo n, " DIFF missing ", (if not fileExists(bp): bp else: ap)
      inc failures
      continue
    try:
      var old = readFile(bp)
      if hasSeparated: old = optionalRead(before / (n & ".compile.log")) & old
      let current = readFile(ap)
      let compiled = optionalRead(after / (n & ".compile.log"))
      let sharded = fileExists(after / (n & "__shard0.log"))
      let c = compareTestLogs(old, current, rulesFor(n), sharded, compiled)
      echo n, " ", c.status
      case c.status
      of "identical": inc identical
      of "timing-only": inc timingOnly
      else:
        echo "  ", c.detail
        inc failures
    except CatchableError as e:
      echo n, " DIFF ", e.msg
      inc failures
  echo "compare_test_logs: ", names.len, " files, ", identical, " identical, ",
    timingOnly, " timing-only, ", failures, " differences"
  quit(if failures == 0: 0 else: 1)

when isMainModule:
  main()
