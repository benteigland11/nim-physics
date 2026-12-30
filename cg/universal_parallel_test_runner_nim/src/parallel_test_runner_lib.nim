## Pure scheduling, log-parsing, verdict and resume-key logic for running a
## suite of independent test programs in parallel. No I/O: callers own
## processes, files and clocks.
import std/[algorithm, strutils, tables]
import parallel_test_shards, parallel_test_budget, parallel_test_binary_cache
import parallel_test_fast_sha256
export parallel_test_shards, parallel_test_budget, parallel_test_binary_cache, parallel_test_fast_sha256

type
  FileStatus* = enum
    fsPass, fsFail, fsCrash, fsTimeout, fsMissing, fsRegressed, fsNew
  RunResult* = object
    name*: string
    exitCode*: int
    seconds*: float
    okCount*: int
    failedCount*: int
    timedOut*: bool
  LogCounts* = object
    ok*, failed*: int
    okNames*: seq[string]
  FileVerdict* = object
    name*: string
    status*: FileStatus
    detail*: string
  Verdict* = object
    files*: seq[FileVerdict]
    totalOk*: int
    failures*: seq[FileVerdict]
    passed*: bool

const unknownTiming* = Inf

func lptOrder*(names: openArray[string]; timings: Table[string, float]): seq[string] =
  ## Longest-processing-time-first order. Names without a timing run first;
  ## ties break by name so the order is deterministic.
  result = @names
  result.sort(proc (a, b: string): int =
    let ta = timings.getOrDefault(a, unknownTiming)
    let tb = timings.getOrDefault(b, unknownTiming)
    if ta != tb: cmp(tb, ta) else: cmp(a, b))

func simulateMakespan*(durations: openArray[float]; workers: int): float =
  ## Makespan of greedy list scheduling in the given order onto workers.
  doAssert workers >= 1
  var load = newSeq[float](workers)
  for d in durations:
    var k = 0
    for i in 1 ..< workers:
      if load[i] < load[k]: k = i
    load[k] += d
  for x in load: result = max(result, x)

func grahamLptBound*(workers: int): float =
  ## LPT makespan <= (4/3 - 1/(3m)) * OPT (Graham 1969).
  4.0 / 3.0 - 1.0 / (3.0 * float(workers))

func parseLogCounts*(text: string; okMarker = "[OK]"; failMarker = "[FAILED]"): LogCounts =
  ## Counts unittest-style result markers and collects passing test names.
  for line in text.splitLines:
    let s = line.strip
    if s.startsWith(okMarker):
      inc result.ok
      result.okNames.add s[okMarker.len .. ^1].strip
    elif s.startsWith(failMarker):
      inc result.failed

func classify*(r: RunResult; baseline: Table[string, int]): FileVerdict =
  ## Status of one finished file against an optional baseline OK count.
  result.name = r.name
  if r.timedOut:
    result.status = fsTimeout; result.detail = "timed out"
  elif r.exitCode != 0 and r.failedCount == 0 and r.okCount == 0:
    result.status = fsCrash; result.detail = "exit=" & $r.exitCode & " with no results"
  elif r.exitCode != 0 or r.failedCount > 0:
    result.status = fsFail
    result.detail = "exit=" & $r.exitCode & " ok=" & $r.okCount & " failed=" & $r.failedCount
  elif r.name notin baseline:
    result.status = fsNew; result.detail = "not in baseline, ok=" & $r.okCount
  elif r.okCount < baseline[r.name]:
    result.status = fsRegressed
    result.detail = "ok=" & $r.okCount & " < baseline " & $baseline[r.name]
  else:
    result.status = fsPass
    if r.okCount > baseline[r.name]:
      result.detail = "ok=" & $r.okCount & " > baseline " & $baseline[r.name]

func isFailure*(s: FileStatus): bool =
  s in {fsFail, fsCrash, fsTimeout, fsMissing, fsRegressed}

func verdict*(manifest: openArray[string]; results: openArray[RunResult];
              baseline: Table[string, int]): Verdict =
  ## Overall verdict: every manifest entry needs a result; any failure fails.
  var byName = initTable[string, RunResult]()
  for r in results: byName[r.name] = r
  for name in manifest:
    var fv: FileVerdict
    if name notin byName:
      fv = FileVerdict(name: name, status: fsMissing, detail: "no result")
    else:
      fv = classify(byName[name], baseline)
      result.totalOk += byName[name].okCount
    result.files.add fv
    if fv.status.isFailure: result.failures.add fv
  result.passed = result.failures.len == 0

func fnv1a64*(data: string): uint64 =
  result = 0xcbf29ce484222325'u64
  for ch in data:
    result = (result xor uint64(ord(ch))) * 0x100000001b3'u64

func resumeKey*(parts: openArray[string]): string =
  ## Stable key over the inputs that define a run (revision, dirty state...).
  var acc = ""
  for p in parts:
    acc.add $p.len & ":" & p & ";"
  toHex(fnv1a64(acc), 16)

func encodeResult*(r: RunResult): string =
  [r.name, $r.exitCode, formatFloat(r.seconds, ffDecimal, 1), $r.okCount,
   $r.failedCount, (if r.timedOut: "1" else: "0")].join("\t")

func decodeResults*(text: string): seq[RunResult] =
  for line in text.splitLines:
    let f = line.split('\t')
    if f.len >= 5:
      try:
        result.add RunResult(name: f[0], exitCode: parseInt(f[1]), seconds: parseFloat(f[2]),
          okCount: parseInt(f[3]), failedCount: parseInt(f[4]),
          timedOut: f.len >= 6 and f[5] == "1")
      except ValueError:
        discard

func decodeFloatTable*(text: string): Table[string, float] =
  for line in text.splitLines:
    let f = line.split('\t')
    if f.len == 2:
      try: result[f[0]] = parseFloat(f[1])
      except ValueError: discard

func decodeIntTable*(text: string): Table[string, int] =
  for line in text.splitLines:
    let f = line.split('\t')
    if f.len == 2:
      try: result[f[0]] = parseInt(f[1])
      except ValueError: discard

func encodeTable*[V: float or int](t: Table[string, V]): string =
  var keys: seq[string]
  for k in t.keys: keys.add k
  keys.sort()
  for k in keys:
    when V is float: result.add k & "\t" & formatFloat(t[k], ffDecimal, 1) & "\n"
    else: result.add k & "\t" & $t[k] & "\n"
