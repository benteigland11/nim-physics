import std/[math, strutils, unittest]
import ../src/bench_stats_lib

suite "universal-bench-stats-nim":
  test "empty and single-element samples":
    let empty = computeBenchStats(@[])
    check empty.count == 0
    check empty.medianMs == 0.0
    check empty.stepsPerSec == 0.0

    let one = computeBenchStats(@[2.5])
    check one.count == 1
    check abs(one.medianMs - 2.5) < 1e-12
    check abs(one.iqrMs) < 1e-12
    check abs(one.madMs) < 1e-12
    check abs(one.stepsPerSec - 400.0) < 1e-9

  test "known unsorted distribution":
    let samples = @[9.0, 1.0, 5.0, 3.0, 7.0, 2.0, 8.0, 4.0, 6.0]
    let s = computeBenchStats(samples)
    check s.count == 9
    check abs(s.minMs - 1.0) < 1e-12
    check abs(s.maxMs - 9.0) < 1e-12
    check abs(s.p25Ms - 3.0) < 1e-12
    check abs(s.medianMs - 5.0) < 1e-12
    check abs(s.p75Ms - 7.0) < 1e-12
    check abs(s.iqrMs - 4.0) < 1e-12
    check abs(s.madMs - 2.0) < 1e-12
    check abs(s.meanMs - 5.0) < 1e-12
    check abs(s.p95Ms - 8.6) < 1e-12
    check abs(s.p99Ms - 8.92) < 1e-12
    check abs(s.stepsPerSec - 200.0) < 1e-9

  test "even sample count median and IQR":
    let samples = @[10.0, 2.0, 4.0, 8.0]
    let s = computeBenchStats(samples)
    check abs(s.medianMs - 6.0) < 1e-12
    check abs(s.p25Ms - 3.5) < 1e-12
    check abs(s.p75Ms - 8.5) < 1e-12
    check abs(s.iqrMs - 5.0) < 1e-12

  test "parseAllocStatsText supports both Nim formats":
    let d1 = parseAllocStatsText("(allocCount: 42, deallocCount: 40)")
    check d1.allocs == 42
    check d1.deallocs == 40

    let d2 = parseAllocStatsText("(allocs: 120, deallocs: 118)")
    check d2.allocs == 120
    check d2.deallocs == 118

    let d3 = parseAllocStatsText("unrelated text")
    check d3.allocs == 0
    check d3.deallocs == 0

  test "measureAllocDelta compiles and executes body":
    var acc = 0
    let d = measureAllocDelta:
      for i in 1..10:
        acc += i
    check acc == 55
    check d.allocs >= 0

  test "markdown and csv formatting":
    let s = computeBenchStats(@[1.0, 2.0, 3.0])
    let md = formatMarkdownRow("sample_case", "f64", s, 0.0, "DEADBEEF")
    check md.contains("sample_case")
    check md.contains("2.0000")
    check md.contains("DEADBEEF")

    let csv = formatCsvRow("sample_case", "f64", 4, s, 0.0, "DEADBEEF")
    check csv.startsWith("sample_case,f64,4,3,")
    check csv.endsWith(",DEADBEEF")

proc transientAllocation(): int {.noinline.} =
  var values = newSeq[int](16)
  values[3] = 7
  values[3] + values.len

var escapedAllocation: seq[int]

proc retainAllocation() {.noinline.} =
  escapedAllocation = newSeq[int](8)

suite "allocation audits":
  test "strict decoding":
    let a = decodeAllocStats("(allocCount: 42, deallocCount: 40)")
    check a.ok and a.delta.allocs == 42 and a.delta.deallocs == 40
    let b = decodeAllocStats("(deallocs: 3, allocs: 2)")
    check b.ok and b.delta.allocs == 2 and b.delta.deallocs == 3
    let m = decodeAllocStats("(allocs: 9223372036854775807, deallocs: 0)")
    check m.ok and m.delta.allocs == high(int64)
    for bad in ["", "()", "unrelated", "(allocs: 1)", "(deallocs: 1)",
                "(allocs: 1, allocs: 2, deallocs: 0)",
                "(allocs: 1, allocCount: 1, deallocs: 0)",
                "(allocs: -1, deallocs: 0)", "(allocs: 1, deallocs: -2)",
                "(allocs: 1x, deallocs: 0)", "(allocs: , deallocs: 0)",
                "(allocs: 9223372036854775808, deallocs: 0)",
                "(allocs: 1, deallocs: 0", "(allocs: 1, deallocs: 0) junk",
                "(allocs: 1, other: 0)", "(allocs: 1, deallocs: 0,)",
                "(xallocs: 1, deallocs: 0)"]:
      check not decodeAllocStats(bad).ok

  test "empty, default and warmup audits":
    var a = initAllocAudit()
    check not auditPassed(a)
    check not auditPassed(AllocAudit())
    check a.firstViolatingStep == -1
    var n = 0
    auditWarmup(a, 3):
      for _ in 0 ..< 3:
        n += transientAllocation()
    check n == 69
    check a.warmupSteps == 3
    check a.steps == 0 and a.allocs == 0 and a.deallocs == 0
    auditStep(a):
      discard
    check a.steps == 1
    when defined(nimAllocStats):
      check auditPassed(a)
      check a.warmupAllocs == 3 and a.warmupDeallocs == 3
    else:
      check not auditPassed(a)
      check not a.instrumented

  test "allocation, deallocation and aggregate windows":
    var a = initAllocAudit()
    for i in 1 .. 10:
      auditStep(a):
        if i == 4:
          discard transientAllocation()
    auditStep(a):
      retainAllocation()
    auditStep(a):
      escapedAllocation = @[]
    check a.steps == 12
    var w = initAllocAudit()
    auditWindow(w, 5):
      for _ in 0 ..< 5:
        discard transientAllocation()
    check w.steps == 5 and w.aggregateOnly
    check w.firstViolatingStep == -1
    var z = initAllocAudit()
    auditWindow(z, 5):
      for i in 0 ..< 5:
        discard i
    when defined(nimAllocStats):
      check a.steps == 12
      check a.violatingSteps == 3
      check a.firstViolatingStep == 4
      check a.allocs == 2 and a.deallocs == 2
      check a.maxStepAllocs == 1
      check not auditPassed(a)
      check w.allocs == 5 and w.deallocs == 5 and w.violatingSteps == 1
      check not auditPassed(w)
      check auditPassed(z)
      let d = countAllocs:
        discard transientAllocation()
      check d.allocs == 1 and d.deallocs == 1
      var outer = initAllocAudit()
      var inner = initAllocAudit()
      auditStep(outer):
        for _ in 0 ..< 100:
          auditStep(inner):
            discard
      check auditPassed(outer)
    else:
      check not auditPassed(a)
      check not auditPassed(w)
      check not auditPassed(z)
      var executed = false
      expect ValueError:
        discard countAllocs:
          executed = true
      check not executed

  test "exceptions record deltas and invalidate audits":
    var a = initAllocAudit()
    var raised = false
    try:
      auditStep(a):
        discard transientAllocation()
        raise newException(ValueError, "test exception")
    except ValueError:
      raised = true
    check raised
    check a.invalid and a.steps == 1
    check not auditPassed(a)
    when defined(nimAllocStats):
      check a.allocs >= 1 and a.deallocs >= 1
