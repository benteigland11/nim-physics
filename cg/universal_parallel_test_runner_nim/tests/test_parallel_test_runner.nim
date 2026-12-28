import std/[unittest, tables, algorithm, math]
import parallel_test_runner_lib

proc bruteOpt(d: seq[float]; m: int): float =
  var best = Inf
  let total = m ^ d.len
  for code in 0 ..< total:
    var load = newSeq[float](m)
    var c = code
    for i in 0 ..< d.len:
      load[c mod m] += d[i]
      c = c div m
    var mx = 0.0
    for x in load: mx = max(mx, x)
    best = min(best, mx)
  best

suite "parallel test runner logic":
  test "lptOrder puts unknown first, then descending, ties by name":
    let t = {"a": 5.0, "b": 9.0, "c": 5.0}.toTable
    check lptOrder(["a", "b", "c", "z"], t) == @["z", "b", "a", "c"]

  test "LPT within Graham bound on small instances":
    var seed = 12345'u32
    proc rnd(): float =
      seed = seed * 1664525'u32 + 1013904223'u32
      1.0 + float(seed shr 8) / float(1 shl 24) * 99.0
    for m in 2 .. 4:
      for trial in 0 ..< 20:
        var d: seq[float]
        for i in 0 ..< 7: d.add rnd()
        var s = d
        s.sort(Descending)
        let lpt = simulateMakespan(s, m)
        let opt = bruteOpt(d, m)
        check lpt <= grahamLptBound(m) * opt + 1e-9

  test "parseLogCounts counts markers and names":
    let log = "[Suite] s\n  [OK] alpha\n  [FAILED] beta\n  [OK] gamma\nPASS other line\n"
    let c = parseLogCounts(log)
    check c.ok == 2
    check c.failed == 1
    check c.okNames == @["alpha", "gamma"]
    check parseLogCounts("ALL GATES PASSED").ok == 0

  test "verdict table":
    let base = {"pass": 3, "zero": 0, "reg": 5, "gone": 1, "fail": 2, "crash": 1, "slow": 1}.toTable
    let res = @[
      RunResult(name: "pass", exitCode: 0, okCount: 4),
      RunResult(name: "zero", exitCode: 0, okCount: 0),
      RunResult(name: "reg", exitCode: 0, okCount: 4),
      RunResult(name: "fail", exitCode: 0, okCount: 1, failedCount: 1),
      RunResult(name: "crash", exitCode: 139),
      RunResult(name: "slow", exitCode: -9, timedOut: true),
      RunResult(name: "fresh", exitCode: 0, okCount: 2)]
    let v = verdict(["pass", "zero", "reg", "gone", "fail", "crash", "slow", "fresh"], res, base)
    var st = initTable[string, FileStatus]()
    for f in v.files: st[f.name] = f.status
    check st["pass"] == fsPass
    check st["zero"] == fsPass
    check st["reg"] == fsRegressed
    check st["gone"] == fsMissing
    check st["fail"] == fsFail
    check st["crash"] == fsCrash
    check st["slow"] == fsTimeout
    check st["fresh"] == fsNew
    check v.failures.len == 5
    check not v.passed
    check v.totalOk == 11
    check verdict(["pass"], res, base).passed

  test "resumeKey is stable and sensitive":
    check resumeKey(["abc", "x"]) == resumeKey(["abc", "x"])
    check resumeKey(["abc", "x"]) != resumeKey(["ab", "cx"])
    check resumeKey(["abc", "x"]) != resumeKey(["abc", "y"])

  test "TSV round trips":
    let r = RunResult(name: "n", exitCode: 1, seconds: 2.5, okCount: 3, failedCount: 4, timedOut: true)
    let back = decodeResults(encodeResult(r) & "\nbad line\n")
    check back.len == 1
    check back[0] == r
    let t = {"b": 2.0, "a": 1.5}.toTable
    check decodeFloatTable(encodeTable(t)) == t
    let ti = {"x": 7}.toTable
    check decodeIntTable(encodeTable(ti)) == ti
