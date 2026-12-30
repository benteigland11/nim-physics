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

func normalizeN10*(name, text: string): string =
  ## N10: only the final wall-clock field of the four Slice 70 test logs.
  if name notin ["test_slice70_free_surface", "test_slice70_free_surface32",
                 "test_slice70_free_surface_sweep", "test_slice70_free_surface_world"]:
    return text
  for line in rawLines(text):
    let body = lineBody(line)
    var start = -1
    if body.endsWith("s"):
      let at = body.rfind("retries=")
      if at >= 0 and (at == 0 or body[at - 1] in {' ', '\t'}):
        var i = at + "retries=".len
        let d = i
        while i < body.len and body[i] in Digits: inc i
        if i > d and body.continuesWith(" time=", i):
          i += " time=".len
          let n = i
          while i < body.len and body[i] in Digits: inc i
          var valid = i > n
          if valid and i < body.len and body[i] == '.':
            inc i
            let f = i
            while i < body.len and body[i] in Digits: inc i
            valid = i > f
          if valid and i == body.len - 1 and body[i] == 's':
            start = n
    if start >= 0:
      result.add body[0 ..< start] & "<TIME>s"
      result.add line[body.len .. ^1]
    else:
      result.add line

proc compareNamedLogs*(name, before, current: string; sharded = false;
                       compiled = ""): LogComparison =
  result = compareTestLogs(before, current, rulesFor(name), sharded, compiled)
  if result.status == "DIFF":
    let nb = normalizeN10(name, before)
    let nc = normalizeN10(name, current)
    if nb != before or nc != current:
      # Compiler output itself is never normalized by N10.
      let c = compareTestLogs(nb, nc, rulesFor(name), sharded, compiled)
      if c.status in ["identical", "timing-only"]:
        result = LogComparison(status: "timing-only")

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
      let c = compareNamedLogs(n, old, current, sharded, compiled)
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
