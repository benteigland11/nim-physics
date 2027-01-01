## Fail-closed allocation manifest, strict command-line parser and evaluator.
import std/[strutils, tables, sets, unicode]
import ./bench_harness
export bench_harness

const BenchSelectors* = [
  "rigid_pyramid", "rigid_ragdoll_islands", "bvh_scaling", "soft_snh_cube",
  "cloth_self_collision", "fields_yoshida4", "single_island_pile_simd",
  "cloth_swept_ccd", "cloth_swept_ccd_par", "terrain_heightfield",
  "compound_tables_8", "articulation_ragdolls_8", "rotational_ccd_blades",
  "pbf_dam_break_1728", "pbf_morton_mixed_16k", "pbf_morton_mixed_32k",
  "multiphysics_world_6way", "cosserat_rods_world", "public_api_queries_events",
  "mls_mpm_continuum", "ccd_small_bullets", "electromagnetics_world",
  "brittle_fracture_world", "aerodynamics_world", "vehicle_world",
  "vehicle_drivetrain", "tracked_vehicle", "tracked_vehicle_legacy", "tracked_vehicle_lowspeed", "vehicle_aero", "orbital_world", "snapshot_save_restore",
  "snapshot_wave2_save_restore", "snapshot_wave3_save_restore", "snapshot_subsystems",
  "marine_world", "mooring_world", "propulsion_world", "steep_waves_eval",
  "granular_pour", "eulerian_smoke_32", "eulerian_two_way_32",
  "eulerian_free_surface_32", "tendon_world", "free_surface_resting",
  "hydroelastic_stack", "cfd_dem_bed"
]

const EmbeddedAllocManifest* = staticRead("alloc_manifest.tsv")
const AllocReallocationNote* = "NOTE: ordinary reallocations are not counted by nimAllocStats (OQ-S83-5)."

const TimingRecords = [
  "propulsion_kernel_ns_per_body",
  "steep_waves_linear_ms_per_1M", "steep_waves_stokes5_ms_per_1M",
  "steep_waves_gerstner_ms_per_1M", "streamfn_solve_N16_ms",
  "streamfn_solve_N32_ms", "streamfn_solve_N56_ms",
  "steep_waves_streamfn_ms_per_1M"
]
const Wave2Records = ["snapshot_wave2_save_restore_save", "snapshot_wave2_save_restore_restore"]

type
  BenchUsageError* = object of ValueError
  AllocClass* = enum acUnclassified, acSteady, acCheckpoint, acCheckpointWave2, acTiming

  AllocManifestEntry* = object
    selector*, record*, precision*, threads*: string
    cls*: AllocClass
    ci*: bool
    defaultWarmup*, minWarmup*, defaultFrames*: int
    exception*: string

  AllocKey* = object
    record*, precision*: string
    threads*: int

  AllocExpected* = object
    entry*: AllocManifestEntry
    key*: AllocKey

  AllocGateRecord* = object
    key*: AllocKey
    measured*: bool
    audit*: AllocAudit

  AllocGateResult* = object
    code*: int
    messages*: seq[string]

proc fail(msg: string) {.noreturn.} =
  raise newException(BenchUsageError, msg)

proc decimal(s: string; lo, hi: int; what: string): int =
  if s.len == 0: fail("empty numeric value for " & what)
  for ch in s:
    if ch notin {'0'..'9'}: fail("invalid numeric value for " & what & ": " & s)
  for ch in s:
    let d = ord(ch) - ord('0')
    if result > (high(int) - d) div 10:
      fail("numeric overflow for " & what & ": " & s)
    result = result * 10 + d
  if result < lo or result > hi:
    fail(what & " must be in " & $lo & ".." & $hi & ": " & s)

func className*(c: AllocClass): string =
  case c
  of acUnclassified: "unclassified"
  of acSteady: "steady"
  of acCheckpoint: "checkpoint"
  of acCheckpointWave2: "checkpoint_wave2"
  of acTiming: "timing"

func keyText*(k: AllocKey): string =
  k.record & " (" & k.precision & ", T=" & $k.threads & ")"

func isStrict*(opt: BenchCliOptions): bool =
  opt.requireZeroAlloc or opt.reportOnly or opt.allocAudit

proc fixedThreads(s: string): seq[int] =
  if not s.startsWith("fixed:"): fail("invalid threads specification: " & s)
  for part in s[6 .. ^1].split(','):
    let n = decimal(part, 1, 256, "manifest threads")
    if n in result: fail("duplicate threads in manifest: " & s)
    result.add(n)

proc threadOverlap(a, b: string): bool =
  if a.startsWith("fixed:") and b.startsWith("fixed:"):
    let bt = fixedThreads(b)
    for t in fixedThreads(a):
      if t in bt: return true
    return false
  true

proc parseAllocManifest*(text: string): seq[AllocManifestEntry] =
  let header = "selector\trecord\tprecision\tthreads\tclass\tci\tdefault_warmup\tmin_warmup\tdefault_frames\texception"
  var lines = text.split('\n')
  if lines.len > 0 and lines[^1] == "": lines.setLen(lines.len-1)
  if lines.len < 2: fail("empty or missing allocation manifest")
  if lines[0].strip(chars = {'\r'}) != header: fail("invalid allocation manifest header")
  var selectors = initTable[string, AllocManifestEntry]()
  for li in 1 ..< lines.len:
    var line = lines[li]
    if line.endsWith("\r"): line.setLen(line.len-1)
    let c = line.split('\t')
    if c.len != 10: fail("malformed allocation manifest row " & $(li+1))
    for field in c:
      if field.len == 0: fail("empty field in allocation manifest row " & $(li+1))
      for ch in field:
        if ch in Whitespace or ord(ch) < 32: fail("invalid character in allocation manifest row " & $(li+1))
    var e = AllocManifestEntry(selector: c[0], record: c[1], precision: c[2], threads: c[3], exception: c[9])
    if e.selector in ["all", "ci"] or ',' in e.selector or ',' in e.record:
      fail("invalid selector or record in allocation manifest row " & $(li+1))
    if e.precision notin ["both", "f32", "f64"]: fail("invalid manifest precision: " & e.precision)
    if e.threads.startsWith("fixed:"): discard fixedThreads(e.threads)
    elif e.threads notin ["selected", "tendon"]: fail("invalid manifest threads: " & e.threads)
    e.cls = case c[4]
      of "steady": acSteady
      of "checkpoint": acCheckpoint
      of "checkpoint_wave2": acCheckpointWave2
      of "timing": acTiming
      else: fail("unknown allocation class: " & c[4])
    e.ci = case c[5]
      of "1": true
      of "0": false
      else: fail("invalid CI flag: " & c[5])
    e.defaultWarmup = decimal(c[6], 0, 1_000_000, "manifest default warmup")
    e.minWarmup = decimal(c[7], 0, 1_000_000, "manifest minimum warmup")
    e.defaultFrames = decimal(c[8], 1, 1_000_000, "manifest default frames")
    if e.defaultWarmup < e.minWarmup: fail("manifest default warmup below minimum: " & e.record)
    if e.cls == acCheckpointWave2:
      if e.selector != "snapshot_wave2_save_restore" or e.record notin Wave2Records or e.exception != "OQ-S83-6:340":
        fail("invalid checkpoint exception for " & e.record)
    elif e.exception != "-":
      fail("unexpected allocation exception for " & e.record)
    if e.cls == acTiming:
      if e.record notin TimingRecords or e.selector notin ["propulsion_world", "steep_waves_eval"]:
        fail("record is not allowed to be timing-only: " & e.record)
    if e.selector in selectors:
      let p = selectors[e.selector]
      if p.ci != e.ci or p.defaultWarmup != e.defaultWarmup or p.minWarmup != e.minWarmup or
         p.defaultFrames != e.defaultFrames:
        fail("inconsistent settings for selector " & e.selector)
    else:
      selectors[e.selector] = e

    for previous in result:
      if previous.record == e.record and
         (previous.precision == "both" or e.precision == "both" or previous.precision == e.precision) and
         threadOverlap(previous.threads, e.threads):
        fail("duplicate allocation manifest identity: " & e.record)
    result.add(e)

proc checkManifestSelectors*(m: openArray[AllocManifestEntry]) =
  var found = initHashSet[string]()
  for e in m:
    if e.selector notin BenchSelectors: fail("manifest selector has no benchmark dispatcher: " & e.selector)
    found.incl(e.selector)
  for s in BenchSelectors:
    if s notin found: fail("benchmark dispatcher missing from manifest: " & s)

proc loadAllocManifest*(): seq[AllocManifestEntry] =
  result = parseAllocManifest(EmbeddedAllocManifest)
  checkManifestSelectors(result)

proc selectedAllocScenes*(m: openArray[AllocManifestEntry]; scene: string): seq[string] =
  var available: seq[string]
  for e in m:
    if e.selector notin available: available.add(e.selector)
  if scene.len == 0: fail("empty scene selection")
  if scene == "all": return available
  if scene == "ci":
    for e in m:
      if e.ci and e.selector notin result: result.add(e.selector)
    if result.len == 0: fail("CI allocation manifest is empty")
    return
  for p in scene.split(','):
    if p.len == 0: fail("empty selector in scene list: " & scene)
    if p in ["all", "ci"]: fail(p & " cannot be a member of a scene list")
    if p notin available: fail("unknown scene: " & p)
    if p in result: fail("duplicate scene selector: " & p)
    result.add(p)

proc expandThreads(e: AllocManifestEntry; threads: string): seq[int] =
  if e.threads.startsWith("fixed:"):
    fixedThreads(e.threads)
  elif e.threads == "selected":
    if threads == "all": @[1, 2, 4, 8]
    else: @[decimal(threads, 1, 256, "threads")]
  elif e.threads == "tendon":
    var r = @[4]
    if threads != "all":
      let n = decimal(threads, 1, 256, "threads")
      if n != 4: r.add(n)
    r
  else:
    fail("invalid manifest threads: " & e.threads)

proc expandAllocManifest*(m: openArray[AllocManifestEntry]; scene, prec, threads: string): seq[AllocExpected] =
  if m.len == 0: fail("empty allocation manifest")
  let scenes = selectedAllocScenes(m, scene)
  if prec notin ["f32", "f64", "both"]: fail("invalid precision: " & prec)
  if threads != "all": discard decimal(threads, 1, 256, "threads")
  let precs = if prec == "both": @["f32", "f64"] else: @[prec]
  for p in precs:
    for e in m:
      if e.selector in scenes and (e.precision == "both" or e.precision == p):
        for t in expandThreads(e, threads):
          result.add(AllocExpected(entry: e, key: AllocKey(record: e.record, precision: p, threads: t)))
  # The f64 stream-function kernel runs once, in the first selected precision pass,
  # even when only f32 is selected.
  if prec == "f32":
    for e in m:
      if e.selector in scenes and e.cls == acTiming and e.record.startsWith("streamfn_solve_"):
        for t in expandThreads(e, threads):
          result.add(AllocExpected(entry: e, key: AllocKey(record: e.record, precision: "f64", threads: t)))
  if result.len == 0: fail("scene selection expands to no records")

proc applySceneDefaults*(opt: BenchCliOptions; selector: string; m: openArray[AllocManifestEntry]): BenchCliOptions =
  result = opt
  for e in m:
    if e.selector == selector:
      if opt.warmupGiven:
        if opt.warmup < e.minWarmup:
          fail("warmup " & $opt.warmup & " is below minimum " & $e.minWarmup & " for " & selector)
      else:
        result.warmup = e.defaultWarmup
      if not opt.framesGiven:
        result.frames = e.defaultFrames
      return
  fail("unknown scene: " & selector)

proc parseStrictBenchCli*(args: openArray[string]; m: openArray[AllocManifestEntry]): BenchCliOptions =
  result = BenchCliOptions(scene: "all", prec: "both", threads: "4", warmup: 60, frames: 20,
                           allocAudit: true, validateHashes: true)
  var seen = initHashSet[string]()
  for arg in args:
    var key, value: string
    if arg in ["--alloc-audit", "--require-zero-alloc", "--alloc-report-only", "--validate-hashes"]:
      key = arg
    else:
      let eq = arg.find('=')
      if eq < 0: fail("unknown or positional argument: " & arg)
      key = arg[0 ..< eq]
      value = arg[eq+1 .. ^1]
      if key notin ["--scene", "--prec", "--threads", "--warmup", "--frames", "--csv"]:
        fail("unknown option: " & key)
      if value.len == 0: fail("empty value for " & key)
      for r in value.runes:
        let cp = r.int32
        if cp <= 32 or cp == 127 or (cp >= 128 and cp <= 160) or
           cp in [0x1680'i32, 0x2028'i32, 0x2029'i32, 0x202F'i32, 0x205F'i32, 0x3000'i32] or
           (cp >= 0x2000 and cp <= 0x200A):
          fail("whitespace in value for " & key)
    if key in seen: fail("duplicate option: " & key)
    seen.incl(key)
    case key
    of "--scene": result.scene = value
    of "--prec": result.prec = value
    of "--threads": result.threads = value
    of "--warmup":
      result.warmup = decimal(value, 0, 1_000_000, "warmup")
      result.warmupGiven = true
    of "--frames":
      result.frames = decimal(value, 1, 1_000_000, "frames")
      result.framesGiven = true
    of "--csv": result.csvPath = value
    of "--require-zero-alloc": result.requireZeroAlloc = true
    of "--alloc-report-only": result.reportOnly = true
    else: discard
  if result.reportOnly and result.requireZeroAlloc:
    fail("--alloc-report-only cannot be combined with --require-zero-alloc")
  if not result.reportOnly:
    result.requireZeroAlloc = true
  discard expandAllocManifest(m, result.scene, result.prec, result.threads)
  for s in selectedAllocScenes(m, result.scene):
    discard applySceneDefaults(result, s, m)

proc evaluateOne*(e: AllocManifestEntry; r: AllocGateRecord): tuple[code: int; status: string] =
  if e.cls == acUnclassified: return (2, "unclassified")
  if e.cls == acTiming: return (0, "timing-only")
  if not r.measured: return (2, "unmeasured")
  let a = r.audit
  if not a.instrumented: return (2, "uninstrumented; compile with -d:nimAllocStats")
  if a.invalid: return (2, "invalid")
  if a.steps < 1: return (2, "zero-steps")
  if a.allocs < 0 or a.deallocs < 0 or a.maxStepAllocs < 0: return (2, "invalid")
  if e.cls == acCheckpointWave2:
    if e.record notin Wave2Records or e.exception != "OQ-S83-6:340":
      return (2, "invalid-exception")
    if a.aggregateOnly:
      return (2, "wave2-requires-per-iteration-audit")
    if a.maxStepAllocs > 340:
      return (1, "allocation-violation")
    return (0, "exception-combined")
  if a.allocs != 0 or a.deallocs != 0 or a.violatingSteps != 0:
    return (1, "allocation-violation")
  (0, "ok")

proc evaluateAllocGate*(expected: openArray[AllocExpected]; actual: openArray[AllocGateRecord];
                        hashOk: bool; reportOnly = false): AllocGateResult =
  var structural = false
  var violation = false
  template structuralError(msg: string) =
    structural = true
    result.messages.add("ERROR: " & msg)

  if expected.len == 0: structuralError("no expected allocation records")
  if actual.len == 0: structuralError("no benchmark records emitted")
  var expectedIndex = initTable[string, int]()
  for i, e in expected:
    let k = keyText(e.key)
    if k in expectedIndex: structuralError("duplicate expected record: " & k)
    else: expectedIndex[k] = i
  var counts = initCountTable[string]()
  for r in actual:
    let k = keyText(r.key)
    counts.inc(k)
    if counts[k] > 1:
      structuralError("duplicate record: " & k)
    if k notin expectedIndex:
      structuralError("unexpected or unclassified record: " & k)
      continue
    let e = expected[expectedIndex[k]].entry
    let verdict = evaluateOne(e, r)
    if e.cls == acCheckpointWave2:
      result.messages.add("EXCEPTION " & k & ": combined save/restore, max " &
        $r.audit.maxStepAllocs & " allocations/iteration, limit 340 (OQ-S83-6)")
    if verdict.code == 2:
      structuralError(k & ": " & verdict.status)
    elif verdict.code == 1:
      let detail = k & ": allocation violation allocs=" & $r.audit.allocs & " deallocs=" & $r.audit.deallocs &
        (if r.audit.aggregateOnly: " (aggregate window)" else: " first=" & $r.audit.firstViolatingStep)
      if reportOnly:
        result.messages.add("WARNING (report-only): " & detail)
      else:
        violation = true
        result.messages.add("FAIL: " & detail)
  for e in expected:
    if keyText(e.key) notin counts:
      structuralError("missing record: " & keyText(e.key))
  if not hashOk:
    violation = true
    result.messages.add("FAIL: hash mismatch")
  result.code = if structural: 2 elif violation: 1 else: 0
