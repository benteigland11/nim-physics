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
