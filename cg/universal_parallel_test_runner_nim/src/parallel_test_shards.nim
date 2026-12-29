## Pure shard manifests, unittest selector matching, log verification and
## SHA-256 hashing for parallel test runs. No I/O.
import std/[algorithm, json, math, strutils, tables, hashes]

const
  shaK: array[64, uint32] = [0x428a2f98'u32, 0x71374491'u32, 0xb5c0fbcf'u32, 0xe9b5dba5'u32, 0x3956c25b'u32, 0x59f111f1'u32, 0x923f82a4'u32, 0xab1c5ed5'u32, 0xd807aa98'u32, 0x12835b01'u32, 0x243185be'u32, 0x550c7dc3'u32, 0x72be5d74'u32, 0x80deb1fe'u32, 0x9bdc06a7'u32, 0xc19bf174'u32, 0xe49b69c1'u32, 0xefbe4786'u32, 0x0fc19dc6'u32, 0x240ca1cc'u32, 0x2de92c6f'u32, 0x4a7484aa'u32, 0x5cb0a9dc'u32, 0x76f988da'u32, 0x983e5152'u32, 0xa831c66d'u32, 0xb00327c8'u32, 0xbf597fc7'u32, 0xc6e00bf3'u32, 0xd5a79147'u32, 0x06ca6351'u32, 0x14292967'u32, 0x27b70a85'u32, 0x2e1b2138'u32, 0x4d2c6dfc'u32, 0x53380d13'u32, 0x650a7354'u32, 0x766a0abb'u32, 0x81c2c92e'u32, 0x92722c85'u32, 0xa2bfe8a1'u32, 0xa81a664b'u32, 0xc24b8b70'u32, 0xc76c51a3'u32, 0xd192e819'u32, 0xd6990624'u32, 0xf40e3585'u32, 0x106aa070'u32, 0x19a4c116'u32, 0x1e376c08'u32, 0x2748774c'u32, 0x34b0bcb5'u32, 0x391c0cb3'u32, 0x4ed8aa4a'u32, 0x5b9cca4f'u32, 0x682e6ff3'u32, 0x748f82ee'u32, 0x78a5636f'u32, 0x84c87814'u32, 0x8cc70208'u32, 0x90befffa'u32, 0xa4506ceb'u32, 0xbef9a3f7'u32, 0xc67178f2'u32]

func rotr(x: uint32; n: int): uint32 {.inline.} =
  (x shr n) or (x shl (32 - n))

func shaCompress(h: var array[8, uint32]; data: string; off: int) =
  var w: array[64, uint32]
  for i in 0 ..< 16:
    let p = off + 4 * i
    w[i] = (uint32(ord(data[p])) shl 24) or (uint32(ord(data[p + 1])) shl 16) or
           (uint32(ord(data[p + 2])) shl 8) or uint32(ord(data[p + 3]))
  for i in 16 ..< 64:
    let a = w[i - 15]
    let b = w[i - 2]
    let s0 = rotr(a, 7) xor rotr(a, 18) xor (a shr 3)
    let s1 = rotr(b, 17) xor rotr(b, 19) xor (b shr 10)
    w[i] = w[i - 16] + s0 + w[i - 7] + s1
  var a = h[0]
  var b = h[1]
  var c = h[2]
  var d = h[3]
  var e = h[4]
  var f = h[5]
  var g = h[6]
  var k = h[7]
  for i in 0 ..< 64:
    let s1 = rotr(e, 6) xor rotr(e, 11) xor rotr(e, 25)
    let ch = (e and f) xor ((not e) and g)
    let t1 = k + s1 + ch + shaK[i] + w[i]
    let s0 = rotr(a, 2) xor rotr(a, 13) xor rotr(a, 22)
    let mj = (a and b) xor (a and c) xor (b and c)
    let t2 = s0 + mj
    k = g; g = f; f = e; e = d + t1
    d = c; c = b; b = a; a = t1 + t2
  h[0] += a; h[1] += b; h[2] += c; h[3] += d
  h[4] += e; h[5] += f; h[6] += g; h[7] += k

type Sha256State* = object
  h: array[8, uint32]
  buffer: string
  total: uint64
  finished: bool

func initSha256*(): Sha256State =
  result.h = [0x6a09e667'u32, 0xbb67ae85'u32, 0x3c6ef372'u32,
    0xa54ff53a'u32, 0x510e527f'u32, 0x9b05688c'u32, 0x1f83d9ab'u32, 0x5be0cd19'u32]

func shaUpdate(s: var Sha256State; data: string) =
  if s.finished: raise newException(ValueError, "SHA-256 state is already finished")
  s.total += uint64(data.len)
  var off = 0
  if s.buffer.len > 0:
    let take = min(64 - s.buffer.len, data.len)
    if take > 0: s.buffer.add data[0 ..< take]
    off = take
    if s.buffer.len == 64:
      shaCompress(s.h, s.buffer, 0)
      s.buffer.setLen(0)
  while off + 64 <= data.len:
    shaCompress(s.h, data, off)
    off += 64
  if off < data.len:
    s.buffer.add data[off .. ^1]

func shaFinish(s: var Sha256State): string =
  if s.finished: raise newException(ValueError, "SHA-256 state is already finished")
  var tail = s.buffer
  tail.add('\x80')
  while tail.len mod 64 != 56: tail.add('\0')
  let bits = s.total * 8'u64
  for i in countdown(7, 0):
    tail.add char((bits shr (8 * i)) and 255'u64)
  var off = 0
  while off < tail.len:
    shaCompress(s.h, tail, off)
    off += 64
  s.finished = true
  s.buffer.setLen(0)
  for x in s.h: result.add toHex(x, 8).toLowerAscii

proc updateSha256*(s: var Sha256State; data: string) = shaUpdate(s, data)
proc finishSha256*(s: var Sha256State): string = shaFinish(s)

func sha256Hex*(data: string): string =
  ## FIPS 180-4 SHA-256 as 64 lowercase hexadecimal characters.
  var s = initSha256()
  shaUpdate(s, data)
  shaFinish(s)

func canonicalEncode*(fields: openArray[string]): string =
  ## Unambiguous encoding: each UTF-8 field becomes \`<byte length>:<field>;\`.
  for f in fields:
    result.add $f.len & ":" & f & ";"

func canonicalKey*(prefix, domain: string; fields: openArray[string]): string =
  var all = @[domain]
  all.add fields
  prefix & sha256Hex(canonicalEncode(all))

func finite*(x: float): bool =
  x.classify notin {fcNan, fcInf, fcNegInf}

type
  TestEntry* = object
    suite*, test*: string
    seconds*: float
  ShardPlan* = object
    sourceSha256*: string
    inventory*: seq[TestEntry]
    shards*: seq[seq[int]]
  ShardManifest* = object
    files*: OrderedTable[string, ShardPlan]
  TestBlock* = object
    suite*, test*, status*, text*: string
  ParsedTestLog* = object
    blocks*: seq[TestBlock]
    outside*: seq[string]
  ShardResult* = object
    index*: int
    exitCode*: int
    timedOut*: bool
    log*: string
  ShardAggregate* = object
    passed*: bool
    errors*: seq[string]
    merged*: string
    okCount*, failedCount*: int

func hash*(e: tuple[a, b: string]): Hash =
  hash(canonicalEncode([e.a, e.b]))

func fail(msg: string) {.noreturn.} =
  raise newException(ValueError, msg)

proc checkDuplicateKeys(text: string) =
  ## Reject duplicate object keys instead of silently keeping the last value.
  type Frame = object
    isObject: bool
    expectKey: bool
    keys: seq[string]
  var stack: seq[Frame]
  var i = 0
  while i < text.len:
    let c = text[i]
    if c == '"':
      var j = i + 1
      while j < text.len and text[j] != '"':
        if text[j] == '\\': inc j
        inc j
      if j >= text.len: fail("unterminated JSON string")
      if stack.len > 0 and stack[^1].isObject and stack[^1].expectKey:
        let key = parseJson(text[i .. j]).getStr
        if key in stack[^1].keys: fail("duplicate JSON field: " & key)
        stack[^1].keys.add key
        stack[^1].expectKey = false
      i = j + 1
      continue
    elif c == '{': stack.add Frame(isObject: true, expectKey: true)
    elif c == '[': stack.add Frame(isObject: false)
    elif c == '}' or c == ']':
      if stack.len > 0: discard stack.pop()
    elif c == ',':
      if stack.len > 0 and stack[^1].isObject: stack[^1].expectKey = true
    inc i

proc strictJson*(text: string): JsonNode =
  ## Parse one JSON document, rejecting duplicate keys.
  result = parseJson(text)
  checkDuplicateKeys(text)

proc requireFields*(n: JsonNode; fields: openArray[string]; what: string) =
  if n.isNil or n.kind != JObject: fail(what & " must be an object")
  for k in n.keys:
    if k notin fields: fail(what & ": unknown field " & k)
  for k in fields:
    if not n.hasKey(k): fail(what & ": missing field " & k)

func singleGlob*(matcher, filter: string): bool =
  ## Unittest glob: a single \`*\`; an empty filter matches everything.
  if filter.len == 0: return true
  if '*' notin filter: return matcher == filter
  let parts = filter.split('*', maxsplit = 1)
  if parts.len == 1: return matcher.startsWith(parts[0])
  if matcher.len < filter.len - 1: return false
  matcher.startsWith(parts[0]) and matcher.endsWith(parts[1])

func selectorMatches*(suite, test, selector: string): bool =
  ## Exact bare test-name match, or suite and test globs.
  if selector.len == 0: return true
  if test == selector: return true
  let parts = selector.split("::", maxsplit = 1)
  if parts.len == 1: return singleGlob(test, parts[0])
  singleGlob(suite, parts[0]) and singleGlob(test, parts[1])

func selector*(e: TestEntry): string = e.suite & "::" & e.test

func lptPartition*(weights: openArray[float]; count: int): seq[seq[int]] =
  ## Weighted longest-processing-time partition; deterministic ties.
  if count < 1: fail("shard count must be positive")
  var order = newSeq[int](weights.len)
  for i in 0 ..< weights.len:
    if not finite(weights[i]) or weights[i] < 0: fail("invalid partition weight")
    order[i] = i
  let w = @weights
  order.sort(proc (a, b: int): int =
    let c = cmp(w[b], w[a])
    if c != 0: c else: cmp(a, b))
  result = newSeq[seq[int]](count)
  var sums = newSeq[float](count)
  for i in order:
    var k = 0
    for j in 1 ..< count:
      if sums[j] < sums[k]: k = j
    result[k].add i
    sums[k] += weights[i]
  for k in 0 ..< count: result[k].sort()

func hasControl(s: string): bool =
  for c in s:
    if ord(c) < 32 or ord(c) == 127: return true

proc validateShardPlan*(plan: ShardPlan) =
  ## Raise ValueError unless the plan is an exact, unambiguous partition.
  if plan.sourceSha256.len != 64 or not plan.sourceSha256.allCharsInSet({'0'..'9', 'a'..'f'}):
    fail("source_sha256 must be 64 lowercase hex characters")
  var seen = initTable[(string, string), bool]()
  for i, e in plan.inventory:
    if e.suite.len == 0 or e.test.len == 0: fail("empty suite or test name")
    if hasControl(e.suite) or hasControl(e.test): fail("control character in test identity")
    if "::" in e.suite: fail("suite contains ::")
    if e.suite.strip != e.suite or e.test.strip != e.test:
      fail("test identity has leading or trailing whitespace")
    if not finite(e.seconds) or e.seconds < 0: fail("invalid test duration")
    if (e.suite, e.test) in seen: fail("duplicate inventory entry: " & e.selector)
    seen[(e.suite, e.test)] = true
  for i, e in plan.inventory:
    let s = e.selector
    for j, other in plan.inventory:
      let m = selectorMatches(other.suite, other.test, s)
      if i != j and m: fail("ambiguous selector " & s & " also matches " & other.selector)
      if i == j and not m: fail("selector does not match its test: " & s)
  if plan.shards.len < 2: fail("fewer than two shards")
  var assigned = newSeq[bool](plan.inventory.len)
  for k, sh in plan.shards:
    if sh.len == 0: fail("empty shard " & $k)
    var prev = -1
    for i in sh:
      if i < 0 or i >= plan.inventory.len: fail("index outside inventory: " & $i)
      if assigned[i]: fail("duplicate assignment: " & $i)
      if i < prev: fail("shard indices are not ascending")
      assigned[i] = true
      prev = i
  for i, a in assigned:
    if not a: fail("unassigned inventory entry: " & $i)

func shardSelectors*(plan: ShardPlan; index: int): seq[string] =
  ## Build process arguments. Raises rather than returning an empty list.
  if index < 0 or index >= plan.shards.len:
    raise newException(ValueError, "unknown shard")
  for i in plan.shards[index]:
    if i < 0 or i >= plan.inventory.len:
      raise newException(ValueError, "index outside inventory")
    result.add plan.inventory[i].selector
  if result.len == 0:
    raise newException(ValueError, "empty selector list")

proc parseShardManifest*(text: string): ShardManifest =
  try:
    let n = strictJson(text)
    requireFields(n, ["schema", "files"], "manifest")
    if n["schema"].kind != JInt or n["schema"].getInt != 1: fail("unknown manifest schema")
    if n["files"].kind != JObject: fail("files must be an object")
    for name, f in n["files"]:
      if name.len == 0 or name == "." or name == ".." or '/' in name or '\\' in name or hasControl(name):
        fail("manifest filename is not a plain basename: " & name)
      requireFields(f, ["source_sha256", "inventory", "shards"], name)
      if f["source_sha256"].kind != JString: fail(name & ": source_sha256 must be a string")
      if f["inventory"].kind != JArray or f["shards"].kind != JArray:
        fail(name & ": inventory and shards must be arrays")
      var p = ShardPlan(sourceSha256: f["source_sha256"].getStr)
      for e in f["inventory"]:
        requireFields(e, ["suite", "test", "seconds"], name & " inventory")
        if e["suite"].kind != JString or e["test"].kind != JString or
           e["seconds"].kind notin {JInt, JFloat}:
          fail(name & ": invalid inventory field type")
        p.inventory.add TestEntry(suite: e["suite"].getStr, test: e["test"].getStr,
                                  seconds: e["seconds"].getFloat)
      for sh in f["shards"]:
        if sh.kind != JArray: fail(name & ": shard must be an array")
        var ids: seq[int]
        for i in sh:
          if i.kind != JInt: fail(name & ": shard index must be an integer")
          let v = i.getBiggestInt
          if v < 0 or v >= p.inventory.len: fail(name & ": index outside inventory: " & $v)
          ids.add int(v)
        p.shards.add ids
      try: validateShardPlan(p)
      except ValueError as e: fail(name & ": " & e.msg)
      result.files[name] = p
  except ValueError: raise
  except CatchableError as e:
    raise newException(ValueError, "invalid shard manifest: " & e.msg)

func shardPlanJson*(p: ShardPlan): JsonNode =
  var inv = newJArray()
  for e in p.inventory:
    inv.add %*{"suite": e.suite, "test": e.test, "seconds": e.seconds}
  %*{"source_sha256": p.sourceSha256, "inventory": inv, "shards": p.shards}

func shardPlanHash*(p: ShardPlan): string =
  sha256Hex($shardPlanJson(p))

func encodeShardManifest*(m: ShardManifest): string =
  var files = newJObject()
  for k, v in m.files: files[k] = shardPlanJson(v)
  pretty(%*{"schema": 1, "files": files}) & "\n"

func rawLines*(text: string): seq[string] =
  ## Split after newline bytes, preserving every byte.
  var i = 0
  while i < text.len:
    let s = i
    while i < text.len and text[i] != '\n': inc i
    if i < text.len: inc i
    result.add text[s ..< i]

func lineBody*(line: string): string =
  result = line
  if result.endsWith("\n"):
    result.setLen(result.len - 1)
    if result.endsWith("\r"): result.setLen(result.len - 1)

func markerStatus*(line: string): string =
  let s = line.strip
  for st in ["OK", "FAILED", "SKIPPED"]:
    if s.startsWith("[" & st & "]"): return st

func parseTestLog*(text: string): ParsedTestLog =
  var suite = ""
  var blockText = ""
  for line in rawLines(text):
    let body = lineBody(line)
    if body.startsWith("[Suite] "):
      if blockText.strip.len > 0: result.outside.add blockText
      blockText = ""
      suite = body[8 .. ^1]
    else:
      let st = markerStatus(body)
      if st.len > 0:
        result.blocks.add TestBlock(suite: suite, test: body.strip[(st.len + 2) .. ^1].strip,
                                    status: st, text: blockText & line)
        blockText = ""
      else:
        blockText.add line
  if blockText.strip.len > 0: result.outside.add blockText

func verifyShardLog*(plan: ShardPlan; index: int; log: string): string =
  ## Return an empty string if the log is exactly the successful shard, else an error.
  if index < 0 or index >= plan.shards.len: return "unknown shard " & $index
  let p = parseTestLog(log)
  if p.outside.len > 0: return "output outside test blocks: " & p.outside[0].strip
  let ids = plan.shards[index]
  for j, b in p.blocks:
    if b.status != "OK": return "test " & b.suite & "::" & b.test & " is " & b.status
    if j >= ids.len: return "extra test: " & b.suite & "::" & b.test
    let e = plan.inventory[ids[j]]
    if b.suite != e.suite or b.test != e.test:
      return "expected " & e.selector & ", got " & b.suite & "::" & b.test
  if p.blocks.len < ids.len:
    return "missing test: " & plan.inventory[ids[p.blocks.len]].selector
  ""

func mergeTestBlocks*(blocks: openArray[TestBlock]): string =
  var first = true
  var suite = ""
  for b in blocks:
    if first or b.suite != suite:
      result.add "\n[Suite] " & b.suite & "\n"
      suite = b.suite
      first = false
    result.add b.text
    if result.len > 0 and not result.endsWith("\n"): result.add "\n"

func aggregateShards*(plan: ShardPlan; results: openArray[ShardResult]): ShardAggregate =
  ## Verify every shard and their exact union before merging in inventory order.
  var indexOf = newSeq[int](plan.shards.len)
  for k in 0 ..< indexOf.len: indexOf[k] = -1
  var blocks = newSeq[TestBlock](plan.inventory.len)
  var found = newSeq[int](plan.inventory.len)
  var lookup = initTable[(string, string), int]()
  for i, e in plan.inventory: lookup[(e.suite, e.test)] = i
  for j, r in results:
    if r.index < 0 or r.index >= plan.shards.len:
      result.errors.add "unknown shard " & $r.index
      continue
    if indexOf[r.index] >= 0:
      result.errors.add "duplicate result for shard " & $r.index
      continue
    indexOf[r.index] = j
    if r.timedOut: result.errors.add "shard " & $r.index & " timed out"
    elif r.exitCode != 0: result.errors.add "shard " & $r.index & " exited " & $r.exitCode
    let err = verifyShardLog(plan, r.index, r.log)
    if err.len > 0: result.errors.add "shard " & $r.index & ": " & err
    for b in parseTestLog(r.log).blocks:
      if b.status == "OK": inc result.okCount
      elif b.status == "FAILED": inc result.failedCount
      let key = (b.suite, b.test)
      if key notin lookup:
        result.errors.add "unexpected test: " & b.suite & "::" & b.test
      else:
        let i = lookup[key]
        inc found[i]
        blocks[i] = b
  for k in 0 ..< plan.shards.len:
    if indexOf[k] < 0: result.errors.add "missing shard " & $k
  for i, c in found:
    if c == 0: result.errors.add "union missing test: " & plan.inventory[i].selector
    elif c > 1: result.errors.add "union duplicated test: " & plan.inventory[i].selector
  result.passed = result.errors.len == 0
  if result.passed:
    result.merged = mergeTestBlocks(blocks)
  else:
    for k in 0 ..< plan.shards.len:
      if indexOf[k] >= 0:
        let l = results[indexOf[k]].log
        result.merged.add l
        if l.len > 0 and not l.endsWith("\n"): result.merged.add "\n"
    for e in result.errors: result.merged.add "shard verification: " & e & "\n"

func inventoryDiff*(plan: ShardPlan; log: string): seq[string] =
  ## Report identity differences between a recorded inventory and a new log.
  var old, now: seq[string]
  for e in plan.inventory: old.add e.selector
  for b in parseTestLog(log).blocks: now.add b.suite & "::" & b.test
  for s in now:
    if s notin old: result.add "only in new output: " & s
  for s in old:
    if s notin now: result.add "only in old inventory: " & s

proc updateShardPlan*(previous: ShardPlan; log, sourceSha256: string): ShardPlan =
  ## Update a plan from a successful unsharded run, preserving existing assignments.
  let p = parseTestLog(log)
  if p.outside.len > 0: fail("output outside test blocks")
  if p.blocks.len < 2: fail("fewer than two tests remain")
  var old = initTable[(string, string), tuple[shard: int, seconds: float]]()
  for k, sh in previous.shards:
    for i in sh:
      let e = previous.inventory[i]
      old[(e.suite, e.test)] = (k, e.seconds)
  result.sourceSha256 = sourceSha256
  result.shards = newSeq[seq[int]](previous.shards.len)
  for i, b in p.blocks:
    if b.status != "OK": fail("test did not pass: " & b.suite & "::" & b.test)
    let key = (b.suite, b.test)
    result.inventory.add TestEntry(suite: b.suite, test: b.test,
      seconds: (if key in old: old[key].seconds else: 0.0))
    if key in old: result.shards[old[key].shard].add i
  if result.shards.len < 2: fail("fewer than two shards")
  for i, b in p.blocks:
    if (b.suite, b.test) notin old:
      var k = 0
      for j in 1 ..< result.shards.len:
        if result.shards[j].len < result.shards[k].len: k = j
      result.shards[k].add i
  var empty = false
  for k in 0 ..< result.shards.len:
    result.shards[k].sort()
    if result.shards[k].len == 0: empty = true
  if empty:
    if result.inventory.len < result.shards.len:
      fail("not enough tests for the previous shard count")
    var w: seq[float]
    for e in result.inventory: w.add e.seconds
    result.shards = lptPartition(w, result.shards.len)
  validateShardPlan(result)
