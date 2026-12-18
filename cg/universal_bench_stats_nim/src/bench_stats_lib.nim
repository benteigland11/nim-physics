## Non-parametric benchmark timing statistics, Nim allocation-stats parsing,
## and Markdown/CSV formatting utilities.

import std/[algorithm, math, strutils]

type
  BenchStats* = object
    count*: int
    minMs*: float64
    p25Ms*: float64
    medianMs*: float64
    p75Ms*: float64
    p95Ms*: float64
    p99Ms*: float64
    maxMs*: float64
    meanMs*: float64
    iqrMs*: float64
    madMs*: float64
    stepsPerSec*: float64

  AllocDelta* = object
    allocs*: int64
    deallocs*: int64

func percentileSorted*(sorted: openArray[float64]; p: float64): float64 =
  ## Linearly interpolated percentile on a non-empty sorted slice (p in [0.0, 1.0]).
  if sorted.len == 0:
    return 0.0
  if sorted.len == 1:
    return sorted[0]
  let clamped = clamp(p, 0.0, 1.0)
  let pos = clamped * float64(sorted.len - 1)
  let lo = int(floor(pos))
  let hi = min(lo + 1, sorted.len - 1)
  let frac = pos - float64(lo)
  sorted[lo] * (1.0 - frac) + sorted[hi] * frac

func computeBenchStats*(samplesMs: openArray[float64]): BenchStats =
  ## Computes non-parametric timing statistics from millisecond frame samples.
  let n = samplesMs.len
  result.count = n
  if n == 0:
    return

  var sorted = newSeq[float64](n)
  var sum = 0.0
  for i in 0 ..< n:
    sorted[i] = samplesMs[i]
    sum += samplesMs[i]
  sort(sorted)

  result.minMs = sorted[0]
  result.maxMs = sorted[^1]
  result.meanMs = sum / float64(n)
  result.p25Ms = percentileSorted(sorted, 0.25)
  result.medianMs = percentileSorted(sorted, 0.50)
  result.p75Ms = percentileSorted(sorted, 0.75)
  result.p95Ms = percentileSorted(sorted, 0.95)
  result.p99Ms = percentileSorted(sorted, 0.99)
  result.iqrMs = result.p75Ms - result.p25Ms

  var absDevs = newSeq[float64](n)
  for i in 0 ..< n:
    absDevs[i] = abs(sorted[i] - result.medianMs)
  sort(absDevs)
  result.madMs = percentileSorted(absDevs, 0.50)

  if result.medianMs > 0.0:
    result.stepsPerSec = 1000.0 / result.medianMs
  else:
    result.stepsPerSec = 0.0

func extractIntAfterKey(txt, key: string): tuple[found: bool; value: int64] =
  let idx = txt.find(key)
  if idx < 0:
    return (false, 0'i64)
  var pos = idx + key.len
  while pos < txt.len and txt[pos] in {' ', ':', '=', '\t'}:
    inc pos
  var sign = 1'i64
  if pos < txt.len and txt[pos] == '-':
    sign = -1'i64
    inc pos
  var hasDigits = false
  var acc = 0'i64
  while pos < txt.len and txt[pos] in {'0'..'9'}:
    hasDigits = true
    acc = acc * 10'i64 + int64(ord(txt[pos]) - ord('0'))
    inc pos
  if not hasDigits:
    return (false, 0'i64)
  (true, sign * acc)

func parseAllocStatsText*(txt: string): AllocDelta =
  ## Parses Nim's $(getAllocStats() - s0) output, supporting both
  ## (allocCount: N, deallocCount: M) and (allocs: N, deallocs: M).
  let a1 = extractIntAfterKey(txt, "allocCount")
  if a1.found:
    result.allocs = a1.value
  else:
    let a2 = extractIntAfterKey(txt, "allocs")
    if a2.found:
      result.allocs = a2.value

  let d1 = extractIntAfterKey(txt, "deallocCount")
  if d1.found:
    result.deallocs = d1.value
  else:
    let d2 = extractIntAfterKey(txt, "deallocs")
    if d2.found:
      result.deallocs = d2.value

template measureAllocDelta*(body: untyped): AllocDelta =
  ## Measures heap allocations/deallocations inside body when compiled with
  ## -d:nimAllocStats. Returns zeroes when nimAllocStats is not defined.
  block:
    when defined(nimAllocStats):
      let s0 = getAllocStats()
      body
      let s1 = getAllocStats()
      parseAllocStatsText($(s1 - s0))
    else:
      body
      AllocDelta(allocs: 0'i64, deallocs: 0'i64)

func formatFixed*(val: float64; decimals: int = 4): string =
  formatFloat(val, ffDecimal, decimals)

func formatMarkdownHeader*(): string =
  "| Name | Precision | Med (ms) | IQR (ms) | p95 (ms) | p99 (ms) | Steps/s | Allocs/step | Hash |"

func formatMarkdownSeparator*(): string =
  "| --- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |"

func formatMarkdownRow*(
  name, prec: string;
  s: BenchStats;
  allocsPerStep: float64 = -1.0;
  hashHex: string = "";
): string =
  let allocStr = if allocsPerStep >= 0.0: formatFixed(allocsPerStep, 2) else: "n/a"
  let hashStr = if hashHex.len > 0: hashHex else: "-"
  "| " & name & " | " & prec & " | " &
    formatFixed(s.medianMs, 4) & " | " &
    formatFixed(s.iqrMs, 4) & " | " &
    formatFixed(s.p95Ms, 4) & " | " &
    formatFixed(s.p99Ms, 4) & " | " &
    formatFixed(s.stepsPerSec, 1) & " | " &
    allocStr & " | " & hashStr & " |"

func formatCsvHeader*(): string =
  "name,precision,threads,count,min_ms,p25_ms,median_ms,p75_ms,p95_ms,p99_ms,max_ms,mean_ms,iqr_ms,mad_ms,steps_per_sec,allocs_per_step,hash"

func formatCsvRow*(
  name, prec: string;
  threads: int;
  s: BenchStats;
  allocsPerStep: float64 = -1.0;
  hashHex: string = "";
): string =
  let allocStr = if allocsPerStep >= 0.0: formatFixed(allocsPerStep, 4) else: ""
  name & "," & prec & "," & $threads & "," & $s.count & "," &
    formatFixed(s.minMs, 6) & "," &
    formatFixed(s.p25Ms, 6) & "," &
    formatFixed(s.medianMs, 6) & "," &
    formatFixed(s.p75Ms, 6) & "," &
    formatFixed(s.p95Ms, 6) & "," &
    formatFixed(s.p99Ms, 6) & "," &
    formatFixed(s.maxMs, 6) & "," &
    formatFixed(s.meanMs, 6) & "," &
    formatFixed(s.iqrMs, 6) & "," &
    formatFixed(s.madMs, 6) & "," &
    formatFixed(s.stepsPerSec, 2) & "," &
    allocStr & "," & hashHex
