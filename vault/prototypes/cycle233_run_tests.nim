## Cycle 233 prototype: parallel test runner for nim-physics (Slice 59 candidate).
## Usage: run_tests [-j:N] [--tag:NAME] [--flags:"..."] [--resume] [--only:substr] [--timeout:SEC]
import std/[os, osproc, strutils, algorithm, tables, times, parseopt, sequtils, hashes]

type Job = object
  name, file: string
  p: Process
  start: float

proc readTimings(path: string): Table[string, float] =
  if fileExists(path):
    for line in lines(path):
      let f = line.split('\t')
      if f.len == 2: result[f[0]] = parseFloat(f[1])

proc countLines(log, pat: string): int =
  if fileExists(log):
    for l in lines(log):
      if pat in l: inc result

proc runKey(): string =
  let (h, _) = execCmdEx("git rev-parse HEAD")
  let (s, _) = execCmdEx("git status --porcelain -- src tests cg nim_physics.nimble config.nims")
  let (d, _) = execCmdEx("git diff -- src tests cg nim_physics.nimble config.nims")
  h.strip & "-" & $hash(s & d)

proc main() =
  var jobs = min(countProcessors(), 8)
  var tag = "default"
  var flags = ""
  var resume = false
  var only = ""
  var timeout = 0.0
  for kind, key, val in getopt():
    case key
    of "j": jobs = parseInt(val)
    of "tag": tag = val
    of "flags": flags = val
    of "resume": resume = true
    of "only": only = val
    of "timeout": timeout = parseFloat(val)
    else: discard
  let key = runKey()
  let runDir = "build/test_runs" / tag
  createDir(runDir); createDir("build/tests_" & tag); createDir("build/nimcache_" & tag)
  # manifest
  var files: seq[string]
  for f in walkFiles("tests/test_*.nim"):
    if only.len == 0 or only in f: files.add f
  files.sort()
  writeFile(runDir / "manifest.txt", files.join("\n") & "\n")
  # resume: keep passing results with same key
  var done: Table[string, string]
  let resPath = runDir / "results.tsv"
  if resume and fileExists(runDir / "runkey.txt") and readFile(runDir / "runkey.txt").strip == key and fileExists(resPath):
    for line in lines(resPath):
      let f = line.split('\t')
      if f.len >= 5 and f[1] == "0" and f[4] == "0": done[f[0]] = line
  else:
    writeFile(resPath, "")
  writeFile(runDir / "runkey.txt", key & "\n")
  # LPT order using stored timings (unknown first)
  let timings = readTimings("build/test_runs/timings.tsv")
  var queue = files.filterIt(it.extractFilename.changeFileExt("") notin done)
  queue.sort(proc(a, b: string): int =
    let ta = timings.getOrDefault(a.extractFilename.changeFileExt(""), 1e9)
    let tb = timings.getOrDefault(b.extractFilename.changeFileExt(""), 1e9)
    cmp(tb, ta))
  echo "run_tests: ", files.len, " files, ", done.len, " reused, ", queue.len, " to run, j=", jobs, " tag=", tag
  let t0 = epochTime()
  var running: seq[Job]
  var newTimes = timings
  var qi = 0
  while qi < queue.len or running.len > 0:
    while running.len < jobs and qi < queue.len:
      let f = queue[qi]; inc qi
      let n = f.extractFilename.changeFileExt("")
      let log = runDir / (n & ".log")
      let cmd = "nim c -r --hints:off --path:src " & flags & " --nimcache:build/nimcache_" & tag & "/" & n &
        " -o:build/tests_" & tag & "/" & n & " " & f & " > " & quoteShell(log) & " 2>&1"
      running.add Job(name: n, file: f, p: startProcess("/bin/sh", args = ["-c", cmd], options = {}), start: epochTime())
    var i = 0
    while i < running.len:
      let j = running[i]
      let el = epochTime() - j.start
      if timeout > 0 and el > timeout and j.p.running: j.p.kill()
      if not j.p.running:
        let code = j.p.waitForExit()
        j.p.close()
        let log = runDir / (j.name & ".log")
        let ok = countLines(log, "[OK]")
        let failed = countLines(log, "[FAILED]")
        let line = [j.name, $code, formatFloat(el, ffDecimal, 1), $ok, $failed].join("\t")
        let f = open(resPath, fmAppend); f.writeLine(line); f.close()
        newTimes[j.name] = el
        echo (if code == 0 and failed == 0 and ok > 0: "PASS " else: "FAIL "), j.name, " ", formatFloat(el, ffDecimal, 1), "s ok=", ok, " failed=", failed
        running.delete(i)
      else: inc i
    sleep(100)
  # timings
  var tl: seq[string]
  for k, v in newTimes: tl.add k & "\t" & formatFloat(v, ffDecimal, 1)
  tl.sort(); writeFile("build/test_runs/timings.tsv", tl.join("\n") & "\n")
  # verdict
  var res: Table[string, seq[string]]
  for line in lines(resPath):
    let f = line.split('\t')
    if f.len >= 5: res[f[0]] = f
  var failures: seq[string]
  var totalOk = 0
  for f in files:
    let n = f.extractFilename.changeFileExt("")
    if n notin res: failures.add n & " (MISSING)"; continue
    let r = res[n]
    totalOk += parseInt(r[3])
    if r[1] != "0" or r[4] != "0" or r[3] == "0":
      failures.add n & " (exit=" & r[1] & " ok=" & r[3] & " failed=" & r[4] & ")"
  echo "run_tests: wall ", formatFloat(epochTime() - t0, ffDecimal, 1), " s, files ", files.len, ", total [OK] ", totalOk, ", failures ", failures.len
  for x in failures:
    echo "  FAILED: ", x
    let lg = runDir / (x.split(' ')[0] & ".log")
    if fileExists(lg):
      let ls = readFile(lg).splitLines
      for l in ls[max(0, ls.len - 15) .. ^1]: echo "    | ", l
  quit(if failures.len == 0: 0 else: 1)

main()
