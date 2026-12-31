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

const AllocStatsEnabled* = defined(nimAllocStats)

type
  AllocAudit* = object
    ## nimAllocStats counts allocations and deallocations; ordinary reallocations
    ## of existing blocks are not counted.
    steps*, allocs*, deallocs*: int64
    violatingSteps*, firstViolatingStep*, maxStepAllocs*: int64
    warmupSteps*, warmupAllocs*, warmupDeallocs*: int64
    instrumented*, invalid*, aggregateOnly*: bool

func initAllocAudit*(): AllocAudit =
  AllocAudit(instrumented: AllocStatsEnabled, firstViolatingStep: -1)

func decodeAllocStats*(txt: string): tuple[ok: bool; delta: AllocDelta] =
  ## Strictly decodes (allocCount: N, deallocCount: M) or (allocs: N, deallocs: M).
  var a = 0
  var b = txt.len
  while a < b and txt[a] in Whitespace: inc a
  while b > a and txt[b-1] in Whitespace: dec b
  if b - a < 2 or txt[a] != '(' or txt[b-1] != ')': return
  inc a
  dec b
  var pos = a
  var seenAlloc, seenDealloc = false
  var fields = 0
  var delta = AllocDelta()
  while pos < b:
    while pos < b and txt[pos] in {' ', '\t'}: inc pos
    let keyStart = pos
    while pos < b and txt[pos] in Letters: inc pos
    let keyLen = pos - keyStart
    var kind = 0
    template keyIs(k: string): bool =
      keyLen == k.len and (block:
        var same = true
        for j in 0 ..< keyLen:
          if txt[keyStart+j] != k[j]: same = false
        same)
    if keyIs("allocCount") or keyIs("allocs"): kind = 1
    elif keyIs("deallocCount") or keyIs("deallocs"): kind = 2
    if kind == 0: return
    if kind == 1:
      if seenAlloc: return
      seenAlloc = true
    else:
      if seenDealloc: return
      seenDealloc = true
    while pos < b and txt[pos] in {' ', '\t'}: inc pos
    if pos >= b or txt[pos] notin {':', '='}: return
    inc pos
    while pos < b and txt[pos] in {' ', '\t'}: inc pos
    let digitStart = pos
    var value = 0'i64
    while pos < b and txt[pos] in {'0'..'9'}:
      let digit = int64(ord(txt[pos]) - ord('0'))
      if value > (high(int64) - digit) div 10'i64: return
      value = value * 10'i64 + digit
      inc pos
    if pos == digitStart: return
    if kind == 1: delta.allocs = value
    else: delta.deallocs = value
    inc fields
    while pos < b and txt[pos] in {' ', '\t'}: inc pos
    if pos < b:
      if txt[pos] != ',': return
      inc pos
      if pos >= b: return
      if fields >= 2: return
  if fields == 2 and seenAlloc and seenDealloc:
    result = (true, delta)

template captureAuditDelta(before, after: AllocStats): untyped =
  ## Internal helper; the zero fast path creates no string.
  block:
    var captured: tuple[ok: bool; delta: AllocDelta] = (true, AllocDelta())
    let difference = after - before
    if difference != AllocStats():
      captured = decodeAllocStats($difference)
    captured

func recordAuditDelta(audit: var AllocAudit; ok: bool; delta: AllocDelta;
                       iterations: int64; mode: int; completed: bool) =
  ## mode 0: one step; mode 1: aggregate window; mode 2: warmup.
  if not ok or not completed or iterations < 0:
    audit.invalid = true
  if not AllocStatsEnabled:
    audit.instrumented = false
    audit.invalid = true
  if mode == 2:
    if iterations > 0: audit.warmupSteps += iterations
    if ok:
      audit.warmupAllocs += delta.allocs
      audit.warmupDeallocs += delta.deallocs
    return
  if iterations > 0: audit.steps += iterations
  if mode == 1: audit.aggregateOnly = true
  if ok:
    audit.allocs += delta.allocs
    audit.deallocs += delta.deallocs
    audit.maxStepAllocs = max(audit.maxStepAllocs, delta.allocs)
    if delta.allocs != 0 or delta.deallocs != 0:
      if mode == 1:
        audit.violatingSteps = 1
        audit.firstViolatingStep = -1
      else:
        if audit.violatingSteps == 0 and not audit.aggregateOnly:
          audit.firstViolatingStep = audit.steps
        inc audit.violatingSteps
  if audit.aggregateOnly:
    audit.firstViolatingStep = -1

template auditInternal(audit: untyped; iterations: untyped; mode: static[int]; body: untyped) =
  block:
    let auditIterations = int64(iterations)
    when defined(nimAllocStats):
      var auditCompleted = false
      let auditStart = getAllocStats()
      try:
        block:
          body
        auditCompleted = true
      finally:
        let auditEnd = getAllocStats()
        let auditCaptured = captureAuditDelta(auditStart, auditEnd)
        recordAuditDelta(audit, auditCaptured.ok, auditCaptured.delta, auditIterations, mode, auditCompleted)
    else:
      var auditCompleted = false
      try:
        block:
          body
        auditCompleted = true
      finally:
        recordAuditDelta(audit, true, AllocDelta(), auditIterations, mode, auditCompleted)

template auditStep*(audit: var AllocAudit; body: untyped) =
  auditInternal(audit, 1, 0, body)

template auditWindow*(audit: var AllocAudit; iterations: int; body: untyped) =
  ## Measures body as a whole; body should contain the entire benchmark loop.
  auditInternal(audit, iterations, 1, body)

template auditWarmup*(audit: var AllocAudit; iterations: int; body: untyped) =
  ## Measures body as a whole warmup loop, separately from measured steps.
  auditInternal(audit, iterations, 2, body)

template countAllocs*(body: untyped): AllocDelta =
  block:
    when not defined(nimAllocStats):
      raise newException(ValueError, "allocation counting requires compiling with -d:nimAllocStats")
      AllocDelta()
    else:
      var countValue: tuple[ok: bool; delta: AllocDelta]
      let countStart = getAllocStats()
      try:
        block:
          body
      finally:
        let countEnd = getAllocStats()
        countValue = captureAuditDelta(countStart, countEnd)
      if not countValue.ok:
        raise newException(ValueError, "could not decode allocation statistics")
      countValue.delta

func auditPassed*(a: AllocAudit): bool =
  AllocStatsEnabled and a.instrumented and not a.invalid and a.steps >= 1 and
    a.allocs == 0 and a.deallocs == 0 and a.violatingSteps == 0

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
