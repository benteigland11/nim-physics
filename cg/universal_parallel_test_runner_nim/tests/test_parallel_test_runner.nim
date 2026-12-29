import std/strutils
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

suite "test sharding, hashing and budgets":
  let source = sha256Hex("source")
  let plan = ShardPlan(sourceSha256: source,
    inventory: @[
      TestEntry(suite: "A", test: "one", seconds: 3),
      TestEntry(suite: "A", test: "two", seconds: 2),
      TestEntry(suite: "B", test: "one", seconds: 1)],
    shards: @[@[0], @[1, 2]])
  let log0 = "\n[Suite] A\n  first output\n  [OK] one\n\n[Suite] B\n"
  let log1 = "\n[Suite] A\n  [OK] two\n\n[Suite] B\n  [OK] one\n"

  test "sha256 and canonical encoding":
    check sha256Hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    check sha256Hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    check canonicalEncode(["ab", "c"]) != canonicalEncode(["a", "bc"])
    check canonicalKey("v:", "d", ["x"]).startsWith("v:")

  test "manifest parsing and partitioning":
    var m: ShardManifest
    m.files["sample"] = plan
    let decoded = parseShardManifest(encodeShardManifest(m))
    check decoded.files["sample"] == plan
    check lptPartition([3.0, 2.0, 1.0], 2) == @[@[0], @[1, 2]]
    check lptPartition([1.0, 1.0, 1.0], 2) == @[@[0, 2], @[1]]
    check selectorMatches("A", "abc", "A::a*")
    check not selectorMatches("B", "abc", "A::a*")
    check selectorMatches("B", "A::abc", "A::abc")
    for bad in ["", "{}", "{\"schema\":1,\"schema\":1,\"files\":{}}",
                "{\"schema\":2,\"files\":{}}"]:
      expect ValueError:
        discard parseShardManifest(bad)
    var empty = plan
    empty.shards[0] = @[]
    expect ValueError:
      discard shardSelectors(empty, 0)

  test "shard verification and merging":
    let good = @[ShardResult(index: 1, log: log1), ShardResult(index: 0, log: log0)]
    let a = aggregateShards(plan, good)
    check a.passed
    check a.okCount == 3
    check a.merged == "\n[Suite] A\n  first output\n  [OK] one\n  [OK] two\n\n[Suite] B\n  [OK] one\n"
    check not aggregateShards(plan, good[0 .. 0]).passed
    check not aggregateShards(plan, good & @[good[0]]).passed
    check not aggregateShards(plan, @[good[0], ShardResult(index: 0, log: log0, exitCode: 7)]).passed
    check not aggregateShards(plan, @[good[0], ShardResult(index: 0, log: log0, timedOut: true)]).passed
    check verifyShardLog(plan, 0, log0 & "unexpected\n").len > 0

  test "maintenance preserves assignments":
    let full = "\n[Suite] A\n  [OK] one\n  [OK] two\n  [OK] three\n\n[Suite] B\n  [OK] one\n"
    let updated = updateShardPlan(plan, full, sha256Hex("new"))
    check updated.shards == @[@[0, 2], @[1, 3]]
    check updated.inventory[2].seconds == 0
    expect ValueError:
      discard updateShardPlan(plan, "\n[Suite] A\n  [OK] one\n", source)

  test "time budgets and normalized comparisons":
    let b = parseTimeBudget("# schema=1\n@target_s\t10\n@limit_s\t20\n@baseline_wall_s\tnone\nsample\t4\n")
    check parseTimeBudget(encodeTimeBudget(b)) == b
    let rules = BudgetRules(fileFactor: 1.5, fileSlackS: 20, newFileS: 120, suiteFactor: 1.2)
    var run = BudgetRun(wallS: 21, eligible: true, strict: true, selectedFiles: 1,
                        budgetPresent: true)
    check evaluateBudget(b, run, rules).strictFailed
    run.coldFiles = 1
    check not evaluateBudget(b, run, rules).strictFailed
    run.eligible = false
    check evaluateBudget(b, run, rules).status == "exempt"
    expect ValueError:
      discard parseTimeBudget("# schema=1\n")
    let timing = @[timingRule("clock", [lit("value="), digits(), lit(" elapsed "), num()])]
    let x = "  value=4 elapsed 1.20\r\nother 3.0\n"
    let y = "  value=4 elapsed 2.30\r\nother 3.0\n"
    check normalizeTimings(x, timing) == "  value=4 elapsed <TIME>\r\nother 3.0\n"
    check compareTestLogs(x, x, timing).status == "identical"
    check compareTestLogs(x, y, timing).status == "timing-only"
    check compareTestLogs(x, y.replace("value=4", "value=5"), timing).status == "DIFF"
