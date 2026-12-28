## nim-physics parallel test runner (Build Slice 59, spec: vault Note 235).
## Default 'nimble test' entry point. Runs every <tests-dir>/test_*.nim as its own
## compile-then-run job on a bounded pool of worker threads, longest-first, and fails on
## any failed, crashed, timed-out, regressed or missing file.
##
## Usage: run_tests [-j:N] [--fast] [--resume] [--only:SUBSTR]... [--timeout:SEC]
##                  [--flags:"..."] [--update-baseline] [--tests-dir:DIR] [--build-dir:DIR]
##                  [--src-path:DIR] [--nim:EXE]
## Env: NIM_PHYSICS_TEST_JOBS (worker count), NIM_PHYSICS_TEST_ARGS (extra args).
import std/[os, osproc, strutils, tables, times, parseopt, locks, streams, algorithm]
when defined(posix):
  import std/posix
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib

type
  JobSpec = object
    name, file, log, bin: string
    args: seq[string]

var
  gJobs: seq[JobSpec]
  gNext: int
  gLock: Lock
  gChan: Channel[RunResult]
  gProcs: seq[Process]
  gStarts: seq[float]
  gTimeout: float
  gNim: string
  gEcho: bool
  gResPath: string

proc worker() {.thread.} =
  {.cast(gcsafe).}:
    while true:
      var idx: int
      acquire(gLock)
      idx = gNext
      inc gNext
      release(gLock)
      if idx >= gJobs.len: break
      let j = gJobs[idx]
      let t0 = epochTime()
      var r = RunResult(name: j.name)
      var logF = open(j.log, fmWrite)
      proc runStreamed(exe: string; args: seq[string]; countMarkers: bool): int =
        # Spawn under gLock: otherwise a child spawned by another worker can inherit
        # this child's pipe write end and the reader never sees EOF.
        acquire(gLock)
        let p = try: startProcess(exe, args = args, options = {poUsePath, poStdErrToStdOut})
                finally: release(gLock)
        acquire(gLock); gProcs[idx] = p; release(gLock)
        let outS = p.outputStream
        var line = ""
        while outS.readLine(line):
          logF.writeLine(line)
          if gEcho: stdout.writeLine(line)
          if countMarkers:
            let s = line.strip
            if s.startsWith("[OK]"): inc r.okCount
            elif s.startsWith("[FAILED]"): inc r.failedCount
        result = p.waitForExit()
        acquire(gLock); gProcs[idx] = nil; release(gLock)
        p.close()
      try:
        acquire(gLock); gStarts[idx] = t0; release(gLock)
        # Compile and run as separate processes so timeouts and Ctrl-C reach the
        # test binary itself (nim c -r would leave it as an orphaned grandchild).
        let cc = runStreamed(gNim, j.args, false)
        if cc != 0:
          logF.writeLine("run_tests: compilation failed with exit code " & $cc)
          r.exitCode = cc
        else:
          r.exitCode = runStreamed(j.bin, @[], true)
        acquire(gLock); r.timedOut = gStarts[idx] < 0; release(gLock)
      except CatchableError as e:
        logF.writeLine("run_tests: failed to start: " & e.msg)
        r.exitCode = 127
      logF.close()
      r.seconds = epochTime() - t0
      gChan.send(r)

proc killAll() =
  {.cast(gcsafe).}:
    acquire(gLock)
    for p in gProcs:
      if p != nil:
        try: p.kill() except CatchableError: discard
    release(gLock)

proc onCtrlC() {.noconv.} =
  killAll()
  stdout.writeLine("\nrun_tests: interrupted; completed results kept in " & gResPath &
    "; rerun with: nimble test --resume")
  stdout.flushFile()
  when defined(posix):
    exitnow(130)   # _exit: quit() from the hook runs thread/exit teardown and reports 127
  else:
    quit(130)

proc safeRead(path: string): string =
  if fileExists(path): readFile(path) else: ""

proc computeKey(testsDir, srcPath: string): string =
  var parts: seq[string]
  let paths = "src tests cg tools nim_physics.nimble config.nims"
  for cmd in ["git rev-parse HEAD", "git status --porcelain -- " & paths, "git diff -- " & paths]:
    try:
      let (o, code) = execCmdEx(cmd)
      parts.add(if code == 0: o else: "nogit")
    except CatchableError:
      parts.add "nogit"
  var files: seq[string]
  for d in [testsDir, srcPath]:
    if dirExists(d):
      for f in walkDirRec(d):
        try: files.add f & "|" & $getFileSize(f) & "|" & $getLastModificationTime(f).toUnix
        except CatchableError: discard
  files.sort()
  parts.add files.join("\n")
  resumeKey(parts)

proc main() =
  var jobs = min(countProcessors(), 8)
  let envJobs = getEnv("NIM_PHYSICS_TEST_JOBS")
  if envJobs.len > 0: jobs = parseInt(envJobs)
  var testsDir = "tests"
  var buildDir = "build"
  var srcPath = "src"
  var extra: seq[string]
  var resume, updateBaseline = false
  var only: seq[string]
  gNim = "nim"
  var argv = commandLineParams()
  let envArgs = getEnv("NIM_PHYSICS_TEST_ARGS")
  if envArgs.len > 0: argv.add envArgs.splitWhitespace
  var p = initOptParser(argv)
  for kind, key, val in p.getopt():
    case key
    of "j", "jobs": jobs = parseInt(val)
    of "fast": extra.add "--opt:speed"
    of "flags": extra.add val.splitWhitespace
    of "resume": resume = true
    of "only": only.add val
    of "timeout": gTimeout = parseFloat(val)
    of "update-baseline": updateBaseline = true
    of "tests-dir": testsDir = val
    of "build-dir": buildDir = val
    of "src-path": srcPath = val
    of "nim": gNim = val
    else:
      echo "run_tests: unknown option ", key
      quit(2)
  jobs = max(1, jobs)
  gEcho = jobs == 1
  let runDir = buildDir / "test_runs" / "current"
  createDir(runDir); createDir(buildDir / "tests"); createDir(buildDir / "nimcache")
  var manifest: seq[string]
  var fileOf = initTable[string, string]()
  for f in walkFiles(testsDir / "test_*.nim"):
    let n = f.extractFilename.changeFileExt("")
    var keep = only.len == 0
    for o in only:
      if o in n: keep = true
    if keep:
      manifest.add n; fileOf[n] = f
  manifest.sort()
  let baselinePath = testsDir / "expected_ok.tsv"
  let baseline = decodeIntTable(safeRead(baselinePath))
  if only.len == 0:
    for n in baseline.keys:
      if n notin fileOf: manifest.add n   # deleted/renamed test files surface as MISSING
  if manifest.len == 0:
    echo "run_tests: no ", testsDir / "test_*.nim", " files matched"
    quit(1)
  writeFile(runDir / "manifest.txt", manifest.join("\n") & "\n")
  gResPath = runDir / "results.tsv"
  let key = computeKey(testsDir, srcPath)
  var prior: seq[RunResult]
  if resume and safeRead(runDir / "runkey.txt").strip == key:
    for r in decodeResults(safeRead(gResPath)):
      if r.exitCode == 0 and r.failedCount == 0 and not r.timedOut and r.name in fileOf: prior.add r
  writeFile(runDir / "runkey.txt", key & "\n")
  var resF = open(gResPath, fmWrite)
  for r in prior: resF.writeLine(encodeResult(r))
  resF.flushFile()
  var done = initTable[string, bool]()
  for r in prior: done[r.name] = true
  var timings = decodeFloatTable(safeRead(testsDir / "timings_seed.tsv"))
  for k, v in decodeFloatTable(safeRead(buildDir / "test_runs" / "timings.tsv")): timings[k] = v
  var todo: seq[string]
  for n in manifest:
    if n notin done and n in fileOf: todo.add n
  let order = if jobs == 1: todo else: lptOrder(todo, timings)
  let pb = max(1, countProcessors() div jobs)
  gJobs = @[]
  for n in order:
    var args = @["c", "--hints:off", "--path:" & srcPath, "--parallelBuild:" & $pb,
                 "--nimcache:" & buildDir / "nimcache" / n, "-o:" & buildDir / "tests" / n]
    args.add extra
    args.add fileOf[n]
    gJobs.add JobSpec(name: n, file: fileOf[n], log: runDir / (n & ".log"), args: args,
                      bin: absolutePath(buildDir / "tests" / n.addFileExt(ExeExt)))
  gNext = 0
  gProcs = newSeq[Process](gJobs.len)
  gStarts = newSeq[float](gJobs.len)
  initLock(gLock)
  gChan.open()
  setControlCHook(onCtrlC)
  echo "run_tests: ", manifest.len, " files (", prior.len, " reused by --resume), ", gJobs.len,
    " to run, ", jobs, " workers, parallelBuild ", pb, (if extra.len > 0: ", flags " & extra.join(" ") else: "")
  let t0 = epochTime()
  var threads = newSeq[Thread[void]](min(jobs, max(1, gJobs.len)))
  if gJobs.len > 0:
    for i in 0 ..< threads.len: createThread(threads[i], worker)
  var results = prior
  var got = 0
  while got < gJobs.len:
    let (ok, r) = gChan.tryRecv()
    if ok:
      inc got
      results.add r
      resF.writeLine(encodeResult(r)); resF.flushFile()
      timings[r.name] = r.seconds
      let good = r.exitCode == 0 and r.failedCount == 0 and not r.timedOut
      echo (if good: "PASS " else: "FAIL "), r.name, " ", formatFloat(r.seconds, ffDecimal, 1),
        "s ok=", r.okCount, " failed=", r.failedCount, " [", got, "/", gJobs.len, "]"
    else:
      if gTimeout > 0:
        acquire(gLock)
        for i in 0 ..< gProcs.len:
          if gProcs[i] != nil and gStarts[i] > 0 and epochTime() - gStarts[i] > gTimeout:
            gStarts[i] = -1.0
            try: gProcs[i].kill() except CatchableError: discard
        release(gLock)
      sleep(50)
  if gJobs.len > 0: joinThreads(threads)
  resF.close()
  writeFile(buildDir / "test_runs" / "timings.tsv", encodeTable(timings))
  let v = verdict(manifest, results, baseline)
  let wall = epochTime() - t0
  for f in v.files:
    if f.status == fsNew or (f.status == fsPass and f.detail.len > 0):
      echo "NOTE ", f.name, ": ", f.detail
  echo "run_tests: wall ", formatFloat(wall, ffDecimal, 1), " s, files ", manifest.len,
    ", [OK] ", v.totalOk, ", failures ", v.failures.len
  for f in v.failures:
    echo "  FAILED ", f.name, " (", f.status, ": ", f.detail, ")"
    let lines = safeRead(runDir / (f.name & ".log")).splitLines
    for l in lines[max(0, lines.len - 20) .. ^1]: echo "    | ", l
  writeFile(runDir / "summary.json", "{\"wall_s\": " & formatFloat(wall, ffDecimal, 1) &
    ", \"files\": " & $manifest.len & ", \"ok\": " & $v.totalOk & ", \"failures\": " &
    $v.failures.len & ", \"workers\": " & $jobs & "}\n")
  if updateBaseline and v.passed and only.len == 0:
    var t = initTable[string, int]()
    for r in results: t[r.name] = r.okCount
    writeFile(baselinePath, encodeTable(t))
    echo "run_tests: wrote baseline ", baselinePath
  quit(if v.passed: 0 else: 1)

main()
