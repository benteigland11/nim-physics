## Pure time-budget evaluation and line-preserving normalization of measured
## timing fields. No I/O; all rules and thresholds are supplied by the caller.
import std/[algorithm, math, strutils, tables]
import parallel_test_shards

type
  TimeBudget* = object
    targetS*, limitS*, baselineWallS*: float
    hasBaseline*: bool
    files*: Table[string, float]
  BudgetRules* = object
    fileFactor*: float        ## per-file multiplicative allowance
    fileSlackS*: float        ## per-file additive allowance
    newFileS*: float          ## warning threshold for files without a baseline
    suiteFactor*: float       ## allowance relative to baseline wall time
  BudgetRun* = object
    wallS*: float
    files*: Table[string, float]
    eligible*: bool
    strict*: bool
    coldFiles*, selectedFiles*: int
    budgetPresent*: bool
    budgetRequired*: bool
    enforceCold*: bool
  BudgetReport* = object
    status*: string           ## pass, warn, fail, exempt, cold
    warnings*: seq[string]
    cold*: bool
    strictFailed*: bool

  PatternKind* = enum
    pkLiteral, pkNumber, pkDigits, pkAny, pkChoice
  PatternPart* = object
    kind*: PatternKind
    text*: string             ## literal, or choices separated by "|"
    capture*: bool
  TimingRule* = object
    name*: string
    parts*: seq[PatternPart]

func lit*(text: string): PatternPart = PatternPart(kind: pkLiteral, text: text)
func num*(): PatternPart = PatternPart(kind: pkNumber, capture: true)
func digits*(): PatternPart = PatternPart(kind: pkDigits)
func anyText*(): PatternPart = PatternPart(kind: pkAny)
func choice*(options: openArray[string]): PatternPart =
  PatternPart(kind: pkChoice, text: options.join("|"))

func timingRule*(name: string; parts: openArray[PatternPart]): TimingRule =
  TimingRule(name: name, parts: @parts)

func isDecimal(s: string): bool =
  if s.len == 0 or not s[0].isDigit: return false
  var dots = 0
  for i in 1 ..< s.len:
    if s[i] == '.':
      inc dots
      if dots > 1 or i == s.high: return false
    elif not s[i].isDigit: return false
  true

proc parseBudgetNumber(s, what: string): float =
  if not isDecimal(s): raise newException(ValueError, "invalid budget value for " & what & ": " & s)
  try: result = parseFloat(s)
  except ValueError: raise newException(ValueError, "invalid budget value for " & what)
  if not finite(result) or result <= 0:
    raise newException(ValueError, "budget value must be positive and finite for " & what)

proc parseTimeBudget*(text: string): TimeBudget =
  var lines = text.split('\n')
  if lines.len > 0 and lines[^1].len == 0: discard lines.pop()
  if lines.len == 0 or lines[0] != "# schema=1":
    raise newException(ValueError, "invalid time budget header")
  var seen = initTable[string, bool]()
  for i in 1 ..< lines.len:
    let f = lines[i].split('\t')
    if f.len != 2 or f[0].len == 0:
      raise newException(ValueError, "malformed time budget line " & $(i + 1))
    let k = f[0]
    let v = f[1]
    if k in seen: raise newException(ValueError, "duplicate time budget row: " & k)
    seen[k] = true
    case k
    of "@target_s": result.targetS = parseBudgetNumber(v, k)
    of "@limit_s": result.limitS = parseBudgetNumber(v, k)
    of "@baseline_wall_s":
      if v != "none":
        result.baselineWallS = parseBudgetNumber(v, k)
        result.hasBaseline = true
    else:
      if k.startsWith("@") or k.startsWith("#") or k.strip != k:
        raise newException(ValueError, "invalid time budget key: " & k)
      result.files[k] = parseBudgetNumber(v, k)
  for k in ["@target_s", "@limit_s", "@baseline_wall_s"]:
    if k notin seen: raise newException(ValueError, "missing time budget field: " & k)
  if result.limitS < result.targetS:
    raise newException(ValueError, "time budget limit is below target")

func budgetNumber(x: float): string =
  var v = x
  if v < 0.001: v = 0.001
  formatFloat(v, ffDecimal, 3)

func encodeTimeBudget*(b: TimeBudget): string =
  func plain(x: float): string =
    if x == floor(x) and abs(x) < 1e15: $int64(x) else: $x
  result = "# schema=1\n@target_s\t" & plain(b.targetS) & "\n@limit_s\t" & plain(b.limitS) &
    "\n@baseline_wall_s\t" & (if b.hasBaseline: budgetNumber(b.baselineWallS) else: "none") & "\n"
  var keys: seq[string]
  for k in b.files.keys: keys.add k
  keys.sort()
  for k in keys: result.add k & "\t" & budgetNumber(b.files[k]) & "\n"

func isColdRun*(coldFiles, selectedFiles: int): bool =
  selectedFiles > 0 and coldFiles * 2 >= selectedFiles

func fmt(x: float): string = formatFloat(x, ffDecimal, 1)

func selectSuiteBudget*(b: TimeBudget; budgetClass: string;
                        warmTarget, warmLimit, coldTarget, coldLimit: float): TimeBudget =
  ## Return a copy with the limits for the selected run class.
  result = b
  result.files = b.files
  case budgetClass
  of "W":
    result.targetS = warmTarget
    result.limitS = warmLimit
  of "C":
    result.targetS = coldTarget
    result.limitS = coldLimit
  of "F": discard
  else: raise newException(ValueError, "unknown budget class: " & budgetClass)

func evaluateBudget*(b: TimeBudget; run: BudgetRun; rules: BudgetRules): BudgetReport =
  result.cold = isColdRun(run.coldFiles, run.selectedFiles)
  if result.cold:
    result.warnings.add "cold run: " & $run.coldFiles & "/" & $run.selectedFiles & " files have cold caches"
  if not run.budgetPresent:
    if run.budgetRequired:
      result.warnings.add "time budget file is missing"
      result.strictFailed = run.strict
    result.status = if result.strictFailed: "fail" elif result.warnings.len > 0: "warn" else: "pass"
    return
  var keys: seq[string]
  for k in run.files.keys: keys.add k
  keys.sort()
  for k in keys:
    let cur = run.files[k]
    if k in b.files:
      let base = b.files[k]
      let allowed = max(rules.fileFactor * base, base + rules.fileSlackS)
      if cur > allowed:
        result.warnings.add k & " took " & fmt(cur) & " s > " & fmt(allowed) &
          " s (baseline " & fmt(base) & " s)"
    elif cur > rules.newFileS:
      result.warnings.add k & " has no baseline and took " & fmt(cur) & " s > " & fmt(rules.newFileS) & " s"
  if not run.eligible:
    result.status = "exempt"
    return
  if run.enforceCold and (not finite(run.wallS) or run.wallS < 0):
    result.warnings.add "full suite reported an invalid wall time"
    if run.strict: result.strictFailed = true
  if run.wallS > b.targetS:
    result.warnings.add "full suite took " & fmt(run.wallS) & " s > target " & fmt(b.targetS) & " s"
  if b.hasBaseline and run.wallS > rules.suiteFactor * b.baselineWallS:
    result.warnings.add "full suite took " & fmt(run.wallS) & " s > " &
      $rules.suiteFactor & " x baseline " & fmt(b.baselineWallS) & " s"
  if run.wallS > b.limitS:
    result.warnings.add "full suite took " & fmt(run.wallS) & " s > limit " & fmt(b.limitS) & " s"
    if run.strict and (not result.cold or run.enforceCold): result.strictFailed = true
  if result.strictFailed: result.status = "fail"
  elif result.cold: result.status = "cold"
  elif result.warnings.len > 0: result.status = "warn"
  else: result.status = "pass"

func matchParts(parts: seq[PatternPart]; pi: int; s: string; pos: int;
                spans: var seq[(int, int)]): bool =
  if pi == parts.len: return pos == s.len
  let p = parts[pi]
  if p.kind == pkLiteral:
    if s.len - pos >= p.text.len and s.continuesWith(p.text, pos):
      return matchParts(parts, pi + 1, s, pos + p.text.len, spans)
    return false
  if p.kind == pkChoice:
    for c in p.text.split('|'):
      if s.len - pos >= c.len and s.continuesWith(c, pos):
        if matchParts(parts, pi + 1, s, pos + c.len, spans): return true
    return false
  var ends: seq[int]
  case p.kind
  of pkAny:
    for e in pos .. s.len: ends.add e
  of pkDigits, pkNumber:
    var e = pos
    while e < s.len and s[e].isDigit:
      inc e
      ends.add e
    if p.kind == pkNumber and e > pos and e + 1 < s.len and s[e] == '.' and s[e + 1].isDigit:
      inc e
      while e < s.len and s[e].isDigit:
        inc e
        ends.add e
  else: discard
  # Prefer whole numbers; for free text prefer the shortest candidate.
  if p.kind in {pkDigits, pkNumber}: ends.reverse()
  for e in ends:
    let saved = spans.len
    if p.capture: spans.add (pos, e)
    if matchParts(parts, pi + 1, s, e, spans): return true
    spans.setLen(saved)
  false

func normalizeTimings*(text: string; rules: openArray[TimingRule];
                       prefix = "  "; replacement = "<TIME>"): string =
  ## Replace captured numeric timing fields in matching lines only. Every other
  ## byte, including line endings, is preserved. The first matching rule wins.
  if rules.len == 0: return text
  for line in rawLines(text):
    let body = lineBody(line)
    var done = false
    if body.startsWith(prefix):
      let s = body[prefix.len .. ^1]
      for r in rules:
        var spans: seq[(int, int)]
        if matchParts(r.parts, 0, s, 0, spans):
          var outLine = prefix
          var last = 0
          for (a, z) in spans:
            outLine.add s[last ..< a]
            outLine.add replacement
            last = z
          outLine.add s[last .. ^1]
          outLine.add line[body.len .. ^1]
          result.add outLine
          done = true
          break
    if not done: result.add line

type
  LogComparison* = object
    status*: string   ## identical, timing-only, DIFF
    detail*: string

func firstDifference*(a, b: string): string =
  let x = rawLines(a)
  let y = rawLines(b)
  for i in 0 ..< max(x.len, y.len):
    let l = if i < x.len: x[i] else: "<end>"
    let r = if i < y.len: y[i] else: "<end>"
    if l != r:
      return "line " & $(i + 1) & ": before " & escape(l) & " after " & escape(r)
  ""

func sameBlocks(a, b: ParsedTestLog): bool =
  if a.outside.len > 0 or b.outside.len > 0: return false
  if a.blocks.len != b.blocks.len: return false
  for i in 0 ..< a.blocks.len:
    let x = a.blocks[i]
    let y = b.blocks[i]
    if x.suite != y.suite or x.test != y.test or x.status != y.status or x.text != y.text:
      return false
  true

func compareTestLogs*(before, afterRun: string; rules: openArray[TimingRule];
                      sharded = false; afterCompile = ""): LogComparison =
  ## Compare a previous combined or execution log with a new run.
  let combined = afterCompile & afterRun
  if before == combined: return LogComparison(status: "identical")
  if sharded:
    var beforeRun = before
    var splitOk = true
    if afterCompile.len > 0:
      if before.startsWith(afterCompile):
        beforeRun = before[afterCompile.len .. ^1]
      else:
        splitOk = false
    if splitOk:
      if sameBlocks(parseTestLog(beforeRun), parseTestLog(afterRun)):
        return LogComparison(status: "identical")
      let nb = normalizeTimings(beforeRun, rules)
      let na = normalizeTimings(afterRun, rules)
      if sameBlocks(parseTestLog(nb), parseTestLog(na)):
        return LogComparison(status: "timing-only")
      return LogComparison(status: "DIFF", detail: firstDifference(nb, na))
    return LogComparison(status: "DIFF", detail: "compiler output differs: " &
      firstDifference(before, combined))
  let nb = normalizeTimings(before, rules)
  let na = normalizeTimings(combined, rules)
  if nb == na: return LogComparison(status: "timing-only")
  LogComparison(status: "DIFF", detail: firstDifference(nb, na))
