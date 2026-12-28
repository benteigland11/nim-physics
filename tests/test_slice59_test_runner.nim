## Build Slice 59: parallel default 'nimble test' runner (tools/run_tests.nim).
## Gates S59-1..S59-6 (vault Note 235). The end-to-end gates compile the real runner
## and point it only at throwaway test projects in a temp dir (never at tests/),
## so this file cannot recurse into the suite.
import std/[unittest, os, osproc, strutils, tables, times, algorithm, streams]
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib
when defined(posix):
  import std/posix

const repoRoot = currentSourcePath().parentDir.parentDir
let tmpRoot = getTempDir() / ("nphys_s59_" & $getCurrentProcessId())
let runner = tmpRoot / "run_tests".addFileExt(ExeExt)

proc writeProject(dir: string; files: openArray[(string, string)]; baseline: string) =
  createDir(dir)
  for (n, body) in files: writeFile(dir / n, body)
  writeFile(dir / "expected_ok.tsv", baseline)

proc runRunner(args: string): tuple[output: string, exitCode: int] =
  execCmdEx(quoteShell(runner) & " " & args, workingDir = repoRoot)

const passSrc = "import std/unittest\nsuite \"s\":\n  test \"a\": check true\n  test \"b\": check true\n"
const failSrc = "import std/unittest\nsuite \"s\":\n  test \"bad\": check 1 == 2\n"
const crashSrc = "var p: ptr int = nil\necho \"boom\"\np[] = 1\n"
const zeroSrc = "echo \"ALL GATES PASSED\"\n"
const slowSrc = "import std/[unittest, os]\nsuite \"s\":\n  test \"slow\":\n    sleep(1500)\n    check true\n"
const hangSrc = "import std/os\nwriteFile(paramStr(0) & \".pid\", $getCurrentProcessId())\nsleep(600000)\n"

createDir(tmpRoot)
let (ccOut, ccCode) = execCmdEx("nim c -d:release --hints:off --path:" & quoteShell(repoRoot) &
  " --nimcache:" & quoteShell(tmpRoot / "nimcache_runner") & " -o:" & quoteShell(runner) & " " &
  quoteShell(repoRoot / "tools" / "run_tests.nim"))
if ccCode != 0: echo ccOut

suite "Slice 59 parallel test runner":
  test "S59-0: runner compiles":
    check ccCode == 0
    check fileExists(runner)

  test "S59-1: LPT order and Graham bound (widget)":
    let tm = {"a": 3.0, "b": 10.0, "c": 3.0}.toTable
    check lptOrder(["c", "a", "new", "b"], tm) == @["new", "b", "a", "c"]
    # suite-like durations (seconds, from the Note 235 run) on 2..8 workers
    var d = @[491.8, 457.6, 410.9, 351.4, 335.4, 279.8, 183.1, 137.4, 41.2, 36.5, 22.8, 17.0, 3.9]
    d.sort(Descending)
    for m in 2 .. 8:
      var total = 0.0
      for x in d: total += x
      let lower = max(d[0], total / float(m))     # makespan lower bound
      let lpt = simulateMakespan(d, m)
      check lpt >= lower - 1e-9
      check lpt <= total / float(m) + d[0] + 1e-9   # list-scheduling bound vs. lower bound
      check grahamLptBound(m) < 4.0 / 3.0

  test "S59-2: log marker parsing (widget)":
    let c = parseLogCounts("[Suite] x\n  [OK] one\n    [FAILED] two\n  [OK] three\n[f64] PASS line\n")
    check c.ok == 2
    check c.failed == 1
    check c.okNames == @["one", "three"]

  test "S59-3: verdict table (widget)":
    let base = {"p": 2, "z": 0, "r": 3, "gone": 1}.toTable
    let v = verdict(["p", "z", "r", "gone", "n"], [
      RunResult(name: "p", okCount: 2), RunResult(name: "z"),
      RunResult(name: "r", okCount: 2), RunResult(name: "n", okCount: 1)], base)
    check v.failures.len == 2
    check not v.passed
    var st = initTable[string, FileStatus]()
    for f in v.files: st[f.name] = f.status
    check st["p"] == fsPass and st["z"] == fsPass and st["n"] == fsNew
    check st["r"] == fsRegressed and st["gone"] == fsMissing

  test "S59-4: end-to-end verdicts identical across -j 1/2/4/8 (adversarial)":
    let proj = tmpRoot / "proj4"
    writeProject(proj, [("test_pass.nim", passSrc), ("test_checkfail.nim", failSrc),
      ("test_crash.nim", crashSrc), ("test_zero.nim", zeroSrc), ("test_slow.nim", slowSrc)],
      "test_pass\t2\ntest_zero\t0\ntest_checkfail\t1\ntest_crash\t0\ntest_slow\t1\ntest_gone\t1\n")
    for j in [1, 2, 4, 8]:
      let b = tmpRoot / ("build4_j" & $j)
      let (o, code) = runRunner("-j:" & $j & " --tests-dir:" & quoteShell(proj) & " --build-dir:" &
        quoteShell(b) & " --src-path:" & quoteShell(proj))
      checkpoint("j=" & $j & "\n" & o)
      check code == 1
      check "FAILED test_checkfail (fsFail" in o
      check "FAILED test_crash (fsCrash" in o
      check "FAILED test_gone (fsMissing" in o
      check "FAILED test_pass" notin o
      check "FAILED test_zero" notin o
      check "FAILED test_slow" notin o
      check "files 6, [OK] 3, failures 3" in o
      check decodeResults(readFile(b / "test_runs" / "current" / "results.tsv")).len == 5

  test "S59-5: resume reruns only what is missing; a source change invalidates it":
    let proj = tmpRoot / "proj5"
    writeProject(proj, [("test_pass.nim", passSrc), ("test_zero.nim", zeroSrc), ("test_slow.nim", slowSrc)],
      "test_pass\t2\ntest_zero\t0\ntest_slow\t1\n")
    let b = tmpRoot / "build5"
    let common = " --tests-dir:" & quoteShell(proj) & " --build-dir:" & quoteShell(b) & " --src-path:" & quoteShell(proj)
    # an interrupted run that only finished two files
    let (o1, c1) = runRunner("-j:2 --only:test_pass --only:test_zero" & common)
    check c1 == 0
    let passLog = b / "test_runs" / "current" / "test_pass.log"
    let m1 = getLastModificationTime(passLog)
    sleep(1100)
    let (o2, c2) = runRunner("-j:2 --resume" & common)
    checkpoint(o1 & "\n" & o2)
    check c2 == 0
    check "(2 reused by --resume), 1 to run" in o2
    check getLastModificationTime(passLog) == m1
    check "files 3, [OK] 3, failures 0" in o2
    # editing a test changes the resume key: everything reruns
    writeFile(proj / "test_zero.nim", zeroSrc & "echo \"edited\"\n")
    let (o3, c3) = runRunner("-j:2 --resume" & common)
    checkpoint(o3)
    check c3 == 0
    check "(0 reused by --resume), 3 to run" in o3

  test "S59-6: timeout and Ctrl-C kill the test binary itself":
    let proj = tmpRoot / "proj6"
    writeProject(proj, [("test_hang.nim", hangSrc)], "test_hang\t0\n")
    let b = tmpRoot / "build6"
    let common = " --tests-dir:" & quoteShell(proj) & " --build-dir:" & quoteShell(b) & " --src-path:" & quoteShell(proj)
    let t0 = epochTime()
    let (o, code) = runRunner("-j:2 --timeout:30" & common)
    checkpoint(o)
    check code == 1
    check "FAILED test_hang (fsTimeout" in o
    check epochTime() - t0 < 120.0
    when defined(posix):
      let pidFile = b / "tests" / "test_hang.pid"
      check fileExists(pidFile)
      if fileExists(pidFile):
        let pid = Pid(parseInt(readFile(pidFile).strip))
        check posix.kill(pid, 0) != 0            # no orphan left behind
        removeFile(pidFile)
      # SIGINT: wait until the hang binary is running, interrupt, expect exit 130
      let p = startProcess(runner, workingDir = repoRoot, args = ["-j:1", "--tests-dir:" & proj,
        "--build-dir:" & b, "--src-path:" & proj], options = {poStdErrToStdOut})
      var waited = 0
      while not fileExists(pidFile) and waited < 600:
        sleep(100); inc waited
      check fileExists(pidFile)
      sleep(300)
      discard posix.kill(Pid(p.processID), SIGINT)
      let ec = p.waitForExit()
      let outText = p.outputStream.readAll
      p.close()
      checkpoint(outText)
      check ec == 130
      check "rerun with: nimble test --resume" in outText
      if fileExists(pidFile):
        let pid2 = Pid(parseInt(readFile(pidFile).strip))
        sleep(200)
        check posix.kill(pid2, 0) != 0

removeDir(tmpRoot)
