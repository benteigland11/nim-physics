
## Build Slice 83 subprocess probe for the shared strict parser and allocation evaluator.
import std/[os, strutils]
import ../benchmarks/bench_alloc_gate

proc probeMain() =
  let all = commandLineParams()
  if all.len == 0:
    stderr.writeLine("ERROR: probe scenario required")
    quit(2)
  let scenario = all[0]
  let args = if all.len > 1: all[1 .. ^1] else: @[]
  var opt: BenchCliOptions
  var expected: seq[AllocExpected]
  var manifest: seq[AllocManifestEntry]
  try:
    case scenario
    of "bad-manifest-empty": discard parseAllocManifest("")
    of "bad-manifest-row": discard parseAllocManifest("selector\tbroken\n")
    of "bad-manifest-duplicate":
      let lines = EmbeddedAllocManifest.splitLines()
      discard parseAllocManifest(lines[0] & "\n" & lines[1] & "\n" & lines[1] & "\n")
    else: discard
    manifest = loadAllocManifest()
    opt = parseStrictBenchCli(args,manifest)
    expected = expandAllocManifest(manifest,opt.scene,opt.prec,opt.threads)
    if not AllocStatsEnabled and scenario != "expand":
      raise newException(BenchUsageError,"allocation audit requires compiling with -d:nimAllocStats")
  except CatchableError as e:
    stderr.writeLine("ERROR: " & e.msg)
    quit(2)

  if scenario == "expand":
    echo "expanded=",expected.len," selectors=",selectedAllocScenes(manifest,opt.scene).len
    quit(0)

  var actual: seq[AllocGateRecord]
  for e in expected:
    var a = initAllocAudit()
    if AllocStatsEnabled:
      auditStep(a):
        discard
    let timing = e.entry.cls == acTiming
    actual.add(AllocGateRecord(key:e.key,measured:not timing,audit:a))

  proc firstOf(actual: seq[AllocGateRecord]; expected: seq[AllocExpected]; cls: AllocClass): int =
    for i in 0 ..< actual.len:
      for e in expected:
        if e.key == actual[i].key and e.entry.cls == cls: return i
    -1

  let steady = firstOf(actual,expected,acSteady)
  let wave = firstOf(actual,expected,acCheckpointWave2)
  var hashOk = true
  template violate(i: int; allocations, deallocations: int64) =
    if i >= 0:
      actual[i].audit.allocs = allocations
      actual[i].audit.deallocs = deallocations
      actual[i].audit.maxStepAllocs = allocations
      actual[i].audit.violatingSteps = 1
      actual[i].audit.firstViolatingStep = 1

  case scenario
  of "zero", "timing": discard
  of "missing": actual.delete(0)
  of "duplicate": actual.add(actual[0])
  of "unexpected":
    var r = actual[0]
    r.key.record = "not_in_manifest"
    actual.add(r)
  of "none": actual.setLen(0)
  of "unmeasured": actual[steady].measured = false
  of "zero-steps": actual[steady].audit = initAllocAudit()
  of "invalid": actual[steady].audit.invalid = true
  of "allocation": violate(steady,1,1)
  of "deallocation": violate(steady,0,1)
  of "hash": hashOk = false
  of "allocation-missing":
    violate(steady,1,1)
    for i in countdown(actual.len-1,0):
      if i != steady:
        actual.delete(i)
        break
  of "wave340", "wave341":
    let n = if scenario == "wave340": 340'i64 else: 341'i64
    for i in 0 ..< actual.len:
      if expected[i].entry.cls == acCheckpointWave2:
        actual[i].audit.allocs = n
        actual[i].audit.deallocs = n
        actual[i].audit.maxStepAllocs = n
        actual[i].audit.violatingSteps = 1
        actual[i].audit.firstViolatingStep = 1
    if wave < 0:
      stderr.writeLine("ERROR: no wave-2 record selected")
      quit(2)
  of "nonwave340": violate(steady,340,340)
  else:
    stderr.writeLine("ERROR: unknown probe scenario: " & scenario)
    quit(2)

  var gate = evaluateAllocGate(expected,actual,hashOk,opt.reportOnly)
  var csv = @["record,precision,threads,allocs,deallocs"]
  for r in actual:
    echo "RECORD ",keyText(r.key)," allocs=",r.audit.allocs," deallocs=",r.audit.deallocs
    csv.add(r.key.record & "," & r.key.precision & "," & $r.key.threads & "," & $r.audit.allocs & "," & $r.audit.deallocs)
  for m in gate.messages: echo m
  if opt.csvPath.len > 0:
    try:
      writeFile(opt.csvPath,csv.join("\n") & "\n")
    except CatchableError as e:
      stderr.writeLine("ERROR: could not write CSV: " & e.msg)
      gate.code = 2
  quit(gate.code)

when isMainModule:
  probeMain()
