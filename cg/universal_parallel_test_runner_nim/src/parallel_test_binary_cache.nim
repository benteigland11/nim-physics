## Pure decisions, dependency parsing and compile-time input analysis for
## verified reuse of compiled test binaries. Callers own all I/O.
import std/[algorithm, json, strutils, tables, sets]
import parallel_test_shards, parallel_test_budget

const binarySchema* = "s71-v1"

const keyGroupOrder* = ["identity", "arguments", "toolchain", "dependencies", "widgets",
  "configuration", "inventory", "runner", "environment", "dependency_mode", "build_group"]

type
  GroupDigest* = object
    name*, digest*: string
  Invalidation* = object
    kind*: string          ## hit, new, uncacheable, invalid, changed, forced
    groups*: seq[string]
    reason*: string

type
  DependencyMode* = enum
    dmExact = "exact"
    dmGlobal = "global"
  ReuseDecision* = enum
    rdHit, rdMissing, rdInvalid, rdInputsChanged, rdBinaryChanged, rdLogChanged, rdForced
  InputGroup* = tuple[name: string, fields: seq[string]]
  BinaryMetadata* = object
    test*, compileKey*, binaryKey*: string
    mode*: DependencyMode
    dependencies*: seq[string]
    binarySha256*: string
    binarySize*: int
    compileLogSha256*: string
    keyGroups*: seq[GroupDigest]
  CacheSafety* = enum
    csExact, csGlobal, csUncached
  SourceAnalysis* = object
    safety*: CacheSafety
    literalInputs*: seq[string]
    cInputs*: seq[string]          ## literal {.compile("x.c", "flags").} sources, relative to the module
    reasons*: seq[string]

func compileInputKey*(groups: openArray[InputGroup]): string =
  var fields = @[binarySchema, $groups.len]
  for g in groups:
    fields.add g.name
    fields.add $g.fields.len
    fields.add canonicalEncode(g.fields)
  canonicalKey(binarySchema & ":", "binary", fields)

func decideBinaryReuse*(metadataPresent, metadataValid, inputsMatch, binaryMatch,
                        logMatch, binaryExecutable, forceRebuild: bool): ReuseDecision =
  if forceRebuild: return rdForced
  if not metadataPresent: return rdMissing
  if not metadataValid: return rdInvalid
  if not inputsMatch: return rdInputsChanged
  if not binaryMatch or not binaryExecutable: return rdBinaryChanged
  if not logMatch: return rdLogChanged
  rdHit

func classifySourceChange*(selected, unavailable, changed: int): string =
  if selected <= 0 or unavailable * 2 >= selected: "unavailable"
  elif changed * 2 >= selected: "broad"
  elif changed > 0: "partial"
  else: "unchanged"

func classifyBudgetRun*(coldFiles, selectedFiles, reusedFiles: int): string =
  if isColdRun(coldFiles, selectedFiles): "C"
  elif selectedFiles > 0 and reusedFiles == selectedFiles: "W"
  else: "F"

func splitProcessingOutput*(output: string): tuple[paths: seq[string], cleaned: string, valid: bool] =
  result.valid = true
  var seen = initHashSet[string]()
  for raw in rawLines(output):
    let line = lineBody(raw)
    if line.startsWith("Hint: ") and line.endsWith(" [Processing]"):
      let content = line[6 ..< line.len - " [Processing]".len]
      var at = -1
      var width = 0
      for d in [": import: ", ": include: "]:
        let p = content.find(d)
        if p >= 0 and (at < 0 or p < at):
          at = p
          width = d.len
      if at < 0 or content[at + width .. ^1].len == 0:
        result.valid = false
        result.cleaned.add raw
      else:
        let path = content[at + width .. ^1]
        if path notin seen:
          seen.incl path
          result.paths.add path
    else:
      result.cleaned.add raw
  result.paths.sort()
  if result.paths.len == 0: result.valid = false

func isSha*(s: string): bool =
  s.len == 64 and s.allCharsInSet({'0'..'9', 'a'..'f'})

proc parseBinaryMetadata*(text, test: string): BinaryMetadata =
  ## Raise ValueError unless the metadata is exactly a completed entry for this test.
  let n = strictJson(text)
  var required = @["schema", "state", "test", "compile_key", "binary_key", "mode",
                   "dependencies", "binary_sha256", "binary_size", "compile_log_sha256"]
  if n != nil and n.kind == JObject and n.hasKey("key_groups"):
    required.add "key_groups"
  requireFields(n, required, "binary metadata")
  if n.hasKey("key_groups"):
    let kg = n["key_groups"]
    if kg.kind != JObject or kg.len == 0:
      raise newException(ValueError, "binary metadata: invalid key_groups")
    for k, v in kg:
      if k notin keyGroupOrder:
        raise newException(ValueError, "binary metadata: unknown key group")
      if v.kind != JString or not isSha(v.getStr):
        raise newException(ValueError, "binary metadata: malformed key group digest")
    for k in keyGroupOrder:
      if k in kg:
        result.keyGroups.add GroupDigest(name: k, digest: kg[k].getStr)
      elif k != "build_group":
        raise newException(ValueError, "binary metadata: missing key group")
  for k in ["schema", "state", "test", "compile_key", "binary_key", "mode",
            "binary_sha256", "compile_log_sha256"]:
    if n[k].kind != JString: raise newException(ValueError, "binary metadata: wrong type for " & k)
  if n["schema"].getStr != binarySchema: raise newException(ValueError, "unknown binary metadata schema")
  if n["state"].getStr != "complete": raise newException(ValueError, "incomplete binary metadata")
  if n["test"].getStr != test: raise newException(ValueError, "binary metadata belongs to another test")
  if n["dependencies"].kind != JArray or n["dependencies"].len == 0:
    raise newException(ValueError, "binary metadata: invalid dependencies")
  if n["binary_size"].kind != JInt or n["binary_size"].getBiggestInt <= 0:
    raise newException(ValueError, "binary metadata: invalid binary size")
  case n["mode"].getStr
  of "exact": result.mode = dmExact
  of "global": result.mode = dmGlobal
  else: raise newException(ValueError, "binary metadata: unknown dependency mode")
  for d in n["dependencies"]:
    if d.kind != JString or d.getStr.len == 0:
      raise newException(ValueError, "binary metadata: invalid dependency path")
    let path = d.getStr
    if not (path[0] in {'/', '\\'} or (path.len > 2 and path[1] == ':')):
      raise newException(ValueError, "binary metadata: relative dependency path")
    result.dependencies.add path
  result.test = test
  result.compileKey = n["compile_key"].getStr
  result.binaryKey = n["binary_key"].getStr
  result.binarySha256 = n["binary_sha256"].getStr
  result.binarySize = int(n["binary_size"].getBiggestInt)
  result.compileLogSha256 = n["compile_log_sha256"].getStr
  let prefix = binarySchema & ":"
  if not result.binaryKey.startsWith(prefix) or not isSha(result.binaryKey[prefix.len .. ^1]):
    raise newException(ValueError, "binary metadata: invalid binary key")
  if not isSha(result.binarySha256) or not isSha(result.compileLogSha256):
    raise newException(ValueError, "binary metadata: invalid digest")
  if result.compileKey.len == 0:
    raise newException(ValueError, "binary metadata: empty compile key")

func encodeBinaryMetadata*(m: BinaryMetadata): string =
  let n = %*{
    "schema": binarySchema, "state": "complete", "test": m.test,
    "compile_key": m.compileKey, "binary_key": m.binaryKey,
    "mode": $m.mode, "dependencies": m.dependencies,
    "binary_sha256": m.binarySha256, "binary_size": m.binarySize,
    "compile_log_sha256": m.compileLogSha256}
  if m.keyGroups.len > 0:
    var kg = newJObject()
    for g in m.keyGroups:
      kg[g.name] = %g.digest
    n["key_groups"] = kg
  $n & "\n"

func digestGroups*(groups: openArray[InputGroup]): seq[GroupDigest] =
  for name in keyGroupOrder:
    for g in groups:
      if g.name == name:
        result.add GroupDigest(name: name,
          digest: sha256Hex(canonicalEncode(@[g.name] & g.fields)))

func explainReuse*(previous, current: openArray[GroupDigest]): Invalidation =
  var changes: seq[string]
  for name in keyGroupOrder:
    var before, after = ""
    var hasBefore, hasAfter = false
    for g in previous:
      if g.name == name:
        before = g.digest; hasBefore = true
    for g in current:
      if g.name == name:
        after = g.digest; hasAfter = true
    if hasBefore != hasAfter or before != after:
      changes.add name
  if changes.len == 0:
    Invalidation(kind: "hit", groups: @[], reason: "")
  else:
    Invalidation(kind: "changed", groups: changes, reason: "inputs")

func nimName*(s: string): string =
  ## Nim identifier equivalence: first character exact, the rest case-insensitive,
  ## underscores after the first character ignored.
  for i, c in s:
    if i == 0: result.add c
    elif c != '_': result.add c.toLowerAscii

type
  TokKind = enum tkIdent, tkString, tkPunct
  Tok = object
    kind: TokKind
    text: string
    line: int
    pragma: bool

proc tokenize(src: string): seq[Tok] =
  var i = 0
  var line = 0
  var depth = 0
  template add(k: TokKind; s: string) =
    result.add Tok(kind: k, text: s, line: line, pragma: depth > 0)
  while i < src.len:
    let c = src[i]
    if c == '\n':
      inc line; inc i
    elif c in {' ', '\t', '\r'}:
      inc i
    elif c == '#':
      if i + 1 < src.len and src[i + 1] == '[':
        var nest = 1
        i += 2
        while i < src.len and nest > 0:
          if src[i] == '\n': inc line; inc i
          elif i + 1 < src.len and src[i] == '#' and src[i + 1] == '[':
            inc nest; i += 2
          elif i + 1 < src.len and src[i] == ']' and src[i + 1] == '#':
            dec nest; i += 2
          else: inc i
      else:
        while i < src.len and src[i] != '\n': inc i
    elif c == '"' or (c == 'r' and i + 1 < src.len and src[i + 1] == '"'):
      var raw = false
      if c != '"':
        raw = true; inc i
      var text = ""
      if i + 2 < src.len and src[i + 1] == '"' and src[i + 2] == '"':
        i += 3
        while i < src.len:
          if src[i] == '"' and i + 2 < src.len and src[i + 1] == '"' and src[i + 2] == '"':
            i += 3
            break
          if src[i] == '\n': inc line
          text.add src[i]; inc i
      else:
        inc i
        while i < src.len and src[i] != '\n':
          if src[i] == '"':
            if raw and i + 1 < src.len and src[i + 1] == '"':
              text.add '"'; i += 2; continue
            inc i
            break
          if src[i] == '\\' and not raw and i + 1 < src.len:
            text.add src[i]; text.add src[i + 1]; i += 2
            continue
          text.add src[i]; inc i
      add(tkString, text)
    elif c == '\'':
      var j = i + 1
      if j < src.len and src[j] == '\\': j += 2
      else: inc j
      while j < src.len and j <= i + 10 and src[j] != '\'' and src[j] != '\n': inc j
      add(tkPunct, "'")
      if j < src.len and src[j] == '\'': i = j + 1
      else: inc i
    elif c in IdentStartChars:
      var j = i + 1
      while j < src.len and src[j] in IdentChars: inc j
      add(tkIdent, nimName(src[i ..< j]))
      i = j
    elif c == '{' and i + 1 < src.len and src[i + 1] == '.':
      inc depth
      add(tkPunct, "{.")
      i += 2
    elif c == '.' and i + 1 < src.len and src[i + 1] == '}' and depth > 0:
      add(tkPunct, ".}")
      dec depth
      i += 2
    else:
      add(tkPunct, $c)
      inc i
proc analyzeSource*(text: string; rejectFileEmission = false): SourceAnalysis =
  ## Find compile-time inputs that compiler dependency messages do not describe.
  ## csGlobal means every finding is a literal static read, which the caller must
  ## still resolve to a file covered by its global source inventory.
  let toks = tokenize(text)
  let lines = text.split('\n')
  var ioN = initHashSet[string]()
  for x in ["readFile", "readLines", "fileExists", "dirExists", "getEnv", "existsEnv",
            "walkDir", "walkFiles", "walkDirRec", "listFiles", "execCmd", "execCmdEx",
            "startProcess"]:
    ioN.incl nimName(x)
  var alwaysN = initHashSet[string]()
  for x in ["gorge", "gorgeEx", "staticExec", "CompileDate", "CompileTime"]:
    alwaysN.incl nimName(x)
  let headers = ["<immintrin.h>", "<xmmintrin.h>", "<math.h>", "<sched.h>",
                 "<unistd.h>", "<sys/file.h>", "<windows.h>"]

  template unsafe(why: string) =
    result.safety = csUncached
    let w = why
    if w notin result.reasons: result.reasons.add w

  var firstTok = newSeq[int](lines.len + 1)
  var p = 0
  for l in 0 .. lines.len:
    while p < toks.len and toks[p].line < l: inc p
    firstTok[l] = p

  var nesting = newSeq[int](lines.len + 1)
  block:
    var open = 0
    for l in 0 ..< lines.len:
      for k in firstTok[l] ..< firstTok[l + 1]:
        if toks[k].kind == tkPunct:
          case toks[k].text
          of "(", "[", "{", "{.": inc open
          of ")", "]", "}", ".}": dec open
          else: discard
      nesting[l] = open

  proc indent(l: int): int =
    while result < lines[l].len and lines[l][result] in {' ', '\t'}: inc result

  proc endOf(startToken: int): int =
    ## Exclusive token end of the declaration containing startToken.
    let startLine = toks[startToken].line
    let base = indent(startLine)
    var l = startLine + 1
    var last = startLine + 1
    while l < lines.len:
      let s = lines[l].strip
      if s.len == 0 or s.startsWith("#"):
        inc l
        continue
      if indent(l) > base or nesting[l - 1] > max(0, (if startLine > 0: nesting[startLine - 1] else: 0)):
        inc l
        last = l
        continue
      break
    firstTok[min(last, lines.len)]

  for i, t in toks:
    if t.kind != tkIdent: continue
    if t.text in alwaysN:
      unsafe("compile-time " & t.text)
    elif t.text == nimName("staticRead") or t.text == nimName("slurp"):
      var literal = ""
      if i + 3 < toks.len and toks[i + 1].kind == tkPunct and toks[i + 1].text == "(" and
         toks[i + 2].kind == tkString and toks[i + 3].kind == tkPunct and toks[i + 3].text == ")":
        literal = toks[i + 2].text
      elif i + 1 < toks.len and toks[i + 1].kind == tkString:
        literal = toks[i + 1].text
      if literal.len > 0 and '\\' notin literal:
        if result.safety == csExact: result.safety = csGlobal
        result.literalInputs.add literal
      else:
        unsafe("non-literal " & t.text)
    if t.pragma:
      if t.text == "compile":
        # Exact only for literal forms: {.compile: "x.c".} or {.compile("x.c", "flags").}. The caller hashes
        # the C file and the headers beside it as dependencies; anything computed stays uncached.
        var literal = ""
        if i + 2 < toks.len and toks[i + 1].kind == tkPunct and toks[i + 1].text == ":" and
           toks[i + 2].kind == tkString:
          literal = toks[i + 2].text
        elif i + 3 < toks.len and toks[i + 1].kind == tkPunct and toks[i + 1].text == "(" and
             toks[i + 2].kind == tkString and toks[i + 3].kind == tkPunct and toks[i + 3].text in [")", ","]:
          literal = toks[i + 2].text
          if toks[i + 3].text == "," and not (i + 5 < toks.len and toks[i + 4].kind == tkString and
              toks[i + 5].kind == tkPunct and toks[i + 5].text == ")"):
            literal = ""
        if literal.len > 0 and '\\' notin literal and not literal.startsWith("/") and ".." notin literal:
          result.cInputs.add literal
        else:
          unsafe("non-literal compile pragma")
      elif t.text == "link" or t.text == nimName("dynlib"):
        unsafe("foreign pragma " & t.text)
      elif t.text == "header":
        var allowed = false
        if i + 2 < toks.len and toks[i + 1].text == ":" and toks[i + 2].kind == tkString:
          allowed = toks[i + 2].text in headers
        if not allowed: unsafe("foreign header")
      elif rejectFileEmission and t.text == "emit":
        unsafe("inline emission")

  type Routine = object
    name: string
    a, b: int
  const routineKinds = ["proc", "func", "template", "iterator", "converter", "macro"]
  var routines: seq[Routine]
  var contexts: seq[tuple[a, b: int]]
  var anyIo = false
  for t in toks:
    if t.kind == tkIdent and t.text in ioN:
      anyIo = true
      break
  if not anyIo: return

  for i, t in toks:
    if t.kind != tkIdent: continue
    if t.text in routineKinds and i + 1 < toks.len:
      var j = i + 1
      if toks[j].kind == tkPunct and toks[j].text == $char(96): inc j
      if j < toks.len and toks[j].kind == tkIdent:
        routines.add Routine(name: toks[j].text, a: i, b: endOf(i))

  for i, t in toks:
    if t.kind != tkIdent: continue
    case t.text
    of "const", "macro":
      contexts.add (a: i, b: endOf(i))
    of "static":
      if i + 1 < toks.len and toks[i + 1].kind == tkPunct and toks[i + 1].text in [":", "("]:
        contexts.add (a: i, b: endOf(i))
    else:
      if t.pragma and t.text == nimName("compileTime"):
        var found = false
        for q in countdown(routines.len - 1, 0):
          if routines[q].a <= i and i < routines[q].b:
            contexts.add (a: routines[q].a, b: routines[q].b)
            found = true
            break
        if not found: contexts.add (a: i, b: endOf(i))

  var names = initHashSet[string]()
  for r in routines: names.incl r.name
  var routineIo = initHashSet[string]()
  var callers = initTable[string, seq[string]]()
  for r in routines:
    for k in r.a ..< r.b:
      if toks[k].kind != tkIdent: continue
      let name = toks[k].text
      if name in ioN: routineIo.incl r.name
      elif k > r.a + 1 and name in names:
        callers.mgetOrPut(name, @[]).add r.name
  var queue: seq[string]
  for n in routineIo: queue.add n
  while queue.len > 0:
    let n = queue.pop()
    for c in callers.getOrDefault(n):
      if c notin routineIo:
        routineIo.incl c
        queue.add c

  var visited = newSeq[bool](toks.len)
  for c in contexts:
    for k in c.a ..< c.b:
      if visited[k]: continue
      visited[k] = true
      if toks[k].kind != tkIdent: continue
      let name = toks[k].text
      if name in ioN:
        unsafe("compile-time I/O " & name)
      elif name in routineIo:
        let declaration = k > 0 and toks[k - 1].kind == tkIdent and toks[k - 1].text in routineKinds
        if not declaration: unsafe("compile-time call to " & name)

func splitFlag*(flag: string): tuple[name, value: string, hasDash: bool] =
  var x = flag
  var i = 0
  while i < x.len and x[i] == '-': inc i
  result.hasDash = i > 0
  x = x[i .. ^1]
  result.name = x
  for j, c in x:
    if c in {':', '='}:
      result.name = x[0 ..< j]
      result.value = x[j + 1 .. ^1]
      break
  result.name = result.name.toLowerAscii.multiReplace(("_", ""), ("-", ""))

func cacheableFlag*(name, value: string): bool =
  ## Pure compiler settings that do not introduce additional input files.
  case name
  of "d", "define", "u", "undef", "opt", "mm", "threads", "assertions", "checks",
     "boundchecks", "overflowchecks", "rangechecks", "fieldchecks", "objchecks",
     "floatchecks", "nanchecks", "infchecks", "stacktrace", "linetrace", "linedir",
     "debuginfo", "deadcode", "warnings", "warning", "hints", "hint", "verbosity",
     "colors", "stylecheck", "stylecheckhints", "deprecation", "panichecks",
     "exceptionsd", "exceptions", "deepcopy", "deepcopychecks":
    true
  of "passc":
    value in ["-ffp-contract=off", "-O0", "-O1", "-O2", "-O3", "-g", "-Wall", "-Wextra"]
  else: false

proc analyzeConfig*(text: string; kind: string; rootConfig = false; systemConfig = false): string =
  ## Return an empty string when a compiler configuration is safe to cache.
  ## kind: "nims", "cfg" or "nimble".
  if systemConfig or text.len == 0: return ""
  if kind == "nimble":
    # Nimble manifests are hashed as a whole. Only compiler-relevant settings
    # outside tasks can change compilation.
    var taskIndent = -1
    for raw in text.splitLines:
      if raw.strip.len == 0: continue
      var ind = 0
      while ind < raw.len and raw[ind] in {' ', '\t'}: inc ind
      if taskIndent >= 0 and ind > taskIndent: continue
      taskIndent = -1
      let s = raw.strip
      if s.startsWith("#"): continue
      if s.startsWith("task ") or s.startsWith("proc ") or s.startsWith("before ") or
         s.startsWith("after "):
        if s.startsWith("before ") or s.startsWith("after "):
          # Build hooks may change compiler inputs.
          if "build" in s.toLowerAscii: return "nimble build hook: " & s
        taskIndent = ind
        continue
      let a = s.replace("_", "").toLowerAscii
      if a.startsWith("switch") or a.startsWith("patchfile") or a.startsWith("--") or
         a.startsWith("setcommand") or a.startsWith("gc_") or "srcdirs" in a:
        return "unsupported nimble setting: " & s
    return ""
  for raw in text.splitLines:
    var s = raw.strip
    if s.len == 0 or s.startsWith("#"): continue
    if kind == "nims":
      if s.startsWith("when defined(") and s.endsWith(":"):
        continue
      if s.startsWith("switch(") or s.startsWith("switch ("):
        let l = s.find('(')
        if not s.endsWith(")"): return "unsupported configuration: " & s
        let inner = s[l + 1 ..< s.len - 1]
        let comma = inner.find(',')
        var key, value: string
        if comma < 0: key = inner.strip
        else:
          key = inner[0 ..< comma].strip
          value = inner[comma + 1 .. ^1].strip
        proc unquote(x: string): tuple[s: string, ok: bool] =
          if x.len >= 2 and x[0] == '"' and x[^1] == '"' and '"' notin x[1 ..< x.len - 1]:
            (x[1 ..< x.len - 1], true)
          else: ("", false)
        let k = unquote(key)
        if not k.ok: return "unsupported configuration: " & s
        var v = ""
        if comma >= 0:
          let q = unquote(value)
          if not q.ok: return "unsupported configuration: " & s
          v = q.s
        let name = splitFlag(k.s).name
        if rootConfig and name == "path" and v in ["src", "."]: continue
        if cacheableFlag(name, v): continue
        return "unsupported configuration: " & s
      return "unsupported configuration: " & s
    else:
      let hashAt = s.find(" #")
      if hashAt >= 0: s = s[0 ..< hashAt].strip
      let f = splitFlag(s)
      var value = f.value.strip
      if value.len >= 2 and value[0] == '"' and value[^1] == '"':
        value = value[1 ..< value.len - 1]
      if rootConfig and f.name == "path" and value in ["src", "."]: continue
      if cacheableFlag(f.name, value): continue
      return "unsupported configuration: " & s
  ""
