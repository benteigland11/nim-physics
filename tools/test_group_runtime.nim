## Compile-time expansion and runtime dispatch for grouped test compilation.
import std/[os, strutils, macros]

const groupGenerator* = "s77-group-v2"

type
  GroupSource* = object
    files*: seq[string]
    reason*: string

proc groupName(s: string): string =
  for i, c in s:
    if i == 0: result.add c
    elif c != '_': result.add c.toLowerAscii

const sourceContextNames = ["currentsourcepath", "ismainmodule", "instantiationinfo", "getappfilename"]

proc pathText(n: NimNode): tuple[ok: bool, text: string] =
  case n.kind
  of nnkIdent, nnkSym: (true, $n)
  of nnkStrLit .. nnkTripleStrLit: (true, n.strVal)
  of nnkPrefix:
    if n.len == 2 and n[0].kind == nnkIdent:
      let sub = pathText(n[1])
      if sub.ok: (true, $n[0] & sub.text) else: (false, "")
    else: (false, "")
  of nnkInfix:
    if n.len == 3 and n[0].kind == nnkIdent and $n[0] == "/":
      let a = pathText(n[1])
      let b = pathText(n[2])
      if a.ok and b.ok: (true, a.text & "/" & b.text) else: (false, "")
    else: (false, "")
  else: (false, "")

proc normalizePath(p: string): string = normalizedPath(p)

proc isRelative(p: string): bool =
  p.startsWith("./") or p.startsWith("../") or p == "." or p == ".."

proc moduleFile(base, p: string): string =
  result = normalizePath(if isAbsolute(p): p else: base / p)
  if result.endsWith(".nim"): discard
  elif fileExists(result): discard
  elif not result.endsWith(".inc"):
    result.add ".nim"

proc resolveInclude(base, p, project, srcPath: string): string =
  let direct = moduleFile(base, p)
  if isAbsolute(p) or isRelative(p):
    if fileExists(direct): return direct
    return ""
  var found: seq[string]
  for candidate in [direct, moduleFile(project / srcPath, p), moduleFile(project, p)]:
    if fileExists(candidate) and candidate notin found: found.add candidate
  if fileExists(direct): return direct
  if found.len == 1: return found[0]
  ""

proc importTarget(n: NimNode): NimNode =
  if n.kind == nnkInfix and n.len == 3 and n[0].kind == nnkIdent and $n[0] == "as":
    n[1]
  else: n

proc rewriteImport(n: NimNode; base: string): bool =
  ## Rewrite one import path, including bracket lists. Returns false if malformed.
  let target = importTarget(n)
  if target.kind == nnkInfix and target.len == 3 and $target[0] == "/" and
     target[2].kind == nnkBracket:
    let prefix = pathText(target[1])
    if not prefix.ok: return false
    if not isRelative(prefix.text): return true
    let rewritten = newStmtList()
    for child in target[2]:
      let c = pathText(importTarget(child))
      if not c.ok: return false
      let full = normalizePath(base / prefix.text / c.text)
      let lit = newLit(full)
      copyLineInfo(lit, child)
      if child.kind == nnkInfix and $child[0] == "as":
        child[1] = lit
      else:
        # Replace the child below through its parent.
        discard
      rewritten.add child
    # Bracket rewriting is performed by expanding into one import statement.
    for i in 0 ..< target[2].len:
      let child = target[2][i]
      if child.kind != nnkInfix or not (child.len == 3 and $child[0] == "as"):
        let c = pathText(child)
        target[2][i] = newLit(normalizePath(base / prefix.text / c.text))
        copyLineInfo(target[2][i], child)
    # Mark expansion by replacing the bracket prefix with a sentinel-free form.
    target[1] = newLit("")
    copyLineInfo(target[1], target)
    return true
  let p = pathText(target)
  if not p.ok: return false
  if isRelative(p.text):
    let lit = newLit(normalizePath(base / p.text))
    copyLineInfo(lit, target)
    if n.kind == nnkInfix and n.len == 3 and $n[0] == "as":
      n[1] = lit
    else:
      return false
  true

proc rewriteImportAt(parent: NimNode; idx: int; base: string): bool =
  let n = parent[idx]
  let p = pathText(n)
  if n.kind != nnkInfix or not (n.len == 3 and n[0].kind == nnkIdent and $n[0] == "as"):
    if p.ok and isRelative(p.text):
      let lit = newLit(normalizePath(base / p.text))
      copyLineInfo(lit, n)
      parent[idx] = lit
      return true
  rewriteImport(n, base)


proc scanNode(n: NimNode; top: bool; reason: var string) =
  if n == nil or reason.len > 0: return
  if n.kind in {nnkIdent, nnkSym}:
    let name = groupName($n)
    if name in sourceContextNames:
      reason = "uses " & name
      return
  if n.kind in {nnkImportStmt, nnkImportExceptStmt, nnkFromStmt, nnkIncludeStmt} and not top:
    reason = "nested or conditional import/include"
    return
  if n.kind in {nnkExportStmt, nnkExportExceptStmt}:
    reason = "exports symbols"
    return
  if n.kind == nnkPragma:
    for child in n:
      var c = child
      if c.kind == nnkExprColonExpr and c.len > 0: c = c[0]
      if c.kind in {nnkIdent, nnkSym} and groupName($c) in ["push", "pop"]:
        reason = "global push/pop pragma"
        return
      if c.kind in {nnkIdent, nnkSym} and groupName($c) == "line":
        reason = "line directive"
        return
  for child in n:
    scanNode(child, false, reason)

proc importPaths(n: NimNode): seq[NimNode] =
  case n.kind
  of nnkImportStmt:
    for c in n: result.add c
  of nnkImportExceptStmt, nnkFromStmt:
    if n.len > 0: result.add n[0]
  else: discard

proc liftImport(n: NimNode): seq[NimNode] =
  ## Expand rewritten relative bracket imports into ordinary absolute imports.
  result.add n
  for idx in 0 ..< n.len:
    if n.kind != nnkImportStmt and idx > 0: break
    if n.kind notin {nnkImportStmt, nnkImportExceptStmt, nnkFromStmt}: break
    let target = importTarget(n[idx])
    if target.kind == nnkInfix and target.len == 3 and $target[0] == "/" and
       target[1].kind == nnkStrLit and target[1].strVal.len == 0 and
       target[2].kind == nnkBracket:
      if n.kind != nnkImportStmt:
        # from/except forms can refer to only one module in Nim; retain one.
        if target[2].len == 1:
          n[idx] = target[2][0]
          continue
        raise newException(ValueError, "unsupported relative bracket import")
      var expanded = nnkImportStmt.newTree()
      copyLineInfo(expanded, n)
      for j, original in n:
        if j != idx:
          let t2 = importTarget(original)
          if t2.kind == nnkInfix and t2.len == 3 and $t2[0] == "/" and
             t2[1].kind == nnkStrLit and t2[1].strVal.len == 0 and t2[2].kind == nnkBracket:
            let originalTarget = t2
            for child in originalTarget[2]: expanded.add child
          else:
            expanded.add original
        else:
          for child in target[2]: expanded.add child
      return @[expanded]
  discard

proc expandGroupSource(path, project, srcPath: string; depth: int;
                       stack: var seq[string]; files: var seq[string];
                       imports, body: NimNode; reason: var string) =
  if reason.len > 0: return
  if depth > 16:
    reason = "include depth exceeds 16"
    return
  let canonical = normalizedPath(path)
  if canonical in stack:
    reason = "include cycle"
    return
  var text = ""
  try:
    text = readFile(path)
  except CatchableError:
    reason = "unreadable source"
    return
  if path notin files: files.add path
  var tree: NimNode
  try:
    tree = parseStmt(text, path)
  except CatchableError:
    reason = "syntax error"
    return
  stack.add canonical
  try:
    for n in tree:
      scanNode(n, true, reason)
      if reason.len > 0: return
      case n.kind
      of nnkImportStmt, nnkImportExceptStmt, nnkFromStmt:
        try:
          let count = if n.kind == nnkImportStmt: n.len else: min(1, n.len)
          for idx in 0 ..< count:
            if not rewriteImportAt(n, idx, path.parentDir):
              reason = "unsupported import"
              return
          for lifted in liftImport(n): imports.add lifted
        except CatchableError:
          reason = "unsupported import"
          return
      of nnkIncludeStmt:
        if n.len == 0:
          reason = "nonliteral include"
          return
        for c in n:
          let p = pathText(c)
          if not p.ok:
            reason = "nonliteral include"
            return
          let inc = resolveInclude(path.parentDir, p.text, project, srcPath)
          if inc.len == 0:
            reason = "unresolved include"
            return
          expandGroupSource(inc, project, srcPath, depth + 1, stack, files,
                            imports, body, reason)
          if reason.len > 0: return
      of nnkCommentStmt:
        body.add n
      else:
        body.add n
  finally:
    discard stack.pop()

proc macroNamesIn(dir: string): seq[string] =
  ## Known top-level calls from std/unittest execute tests and do not emit declarations.
  @["suite", "test", "check", "echo", "discard"]

proc topMacroReason(body: NimNode; files: seq[string]): string =
  ## Reject top-level invocations that may emit declarations.
  var macros: seq[string]
  var definedProcs: seq[string]
  for f in files:
    var tree: NimNode
    try: tree = parseStmt(readFile(f), f)
    except CatchableError: return "syntax error"
    proc collect(n: NimNode; ms, ps: var seq[string]) =
      if n.kind in {nnkMacroDef, nnkTemplateDef, nnkProcDef, nnkFuncDef,
                    nnkIteratorDef, nnkConverterDef} and n.len > 0:
        var name = n[0]
        if name.kind == nnkPostfix and name.len == 2: name = name[1]
        if n.kind in {nnkMacroDef, nnkTemplateDef}:
          ms.add groupName($name)
        else:
          ps.add groupName($name)
      for c in n: collect(c, ms, ps)
    collect(tree, macros, definedProcs)

  proc visit(n: NimNode): string =
    if n.kind == nnkWhenStmt:
      for branch in n:
        if branch.len > 0:
          let b = if branch.kind == nnkElifBranch and branch.len > 1: branch[1] else: branch[^1]
          let r = visit(b)
          if r.len > 0: return r
      return ""
    if n.kind == nnkStmtList:
      for c in n:
        let r = visit(c)
        if r.len > 0: return r
      return ""
    var callee: NimNode = nil
    if n.kind in {nnkCall, nnkCommand, nnkInfix, nnkPrefix, nnkPostfix} and n.len > 0:
      callee = n[0]
    elif n.kind in {nnkIdent, nnkSym}:
      callee = n
    if callee != nil:
      let name = groupName(callee.repr)
      if name in macros:
        return "top-level declaration macro: " & name
      if name notin definedProcs and name notin macroNamesIn(""):
        # Imported macros can emit declarations. Runtime calls to imported
        # procedures are also common, so distinguish command/block syntax and
        # conventional macro invocations conservatively.
        let hasBody = n.len > 0 and n[^1].kind == nnkStmtList
        if hasBody:
          return "top-level declaration macro: " & name
        if n.kind in {nnkIdent, nnkSym}:
          return "top-level declaration macro: " & name
    if n.kind == nnkPragma:
      return "top-level pragma"
    ""
  for n in body:
    let r = visit(n)
    if r.len > 0: return r
  ""

proc inspectGroupSource*(path, project: string; srcPath = "src"): GroupSource =
  let imports = newStmtList()
  let body = newStmtList()
  var stack: seq[string]
  expandGroupSource(path, project, srcPath, 0, stack, result.files, imports, body, result.reason)
  if result.reason.len == 0:
    result.reason = topMacroReason(body, result.files)

proc selectGroupMember*(members: openArray[string]): string =
  let selected = getEnv("NIM_PHYSICS_GROUP_MEMBER")
  if selected.len == 0 or selected notin members:
    stderr.writeLine("test group: missing or unknown NIM_PHYSICS_GROUP_MEMBER")
    quit(2)
  selected

proc isGroupMember*(selected, member: string): bool = selected == member

proc qualify(q: string): NimNode = newDotExpr(ident("s77Runtime"), ident(q))

macro addGroupedTests*(members, paths: static openArray[string];
                       project, srcPath: static string): untyped =
  result = newStmtList()
  var bodies = newStmtList()
  let selected = genSym(nskLet, "s77Selected")
  var list = newNimNode(nnkBracket)
  for m in members: list.add newLit(m)
  result.add newLetStmt(selected, newCall(qualify("selectGroupMember"), list))
  for i in 0 ..< members.len:
    let imports = newStmtList()
    let body = newStmtList()
    var stack, files: seq[string]
    var reason = ""
    expandGroupSource(paths[i], project, srcPath, 0, stack, files, imports, body, reason)
    if reason.len == 0: reason = topMacroReason(body, files)
    if reason.len > 0:
      error("ineligible grouped test " & members[i] & ": " & reason)
    for imp in imports: result.add imp
    let cond = newCall(qualify("isGroupMember"), selected, newLit(members[i]))
    bodies.add nnkBlockStmt.newTree(newEmptyNode(), newIfStmt((cond, body)))
  result.add bodies

template groupedValue*(active: bool; value: untyped): untyped =
  if active:
    value
  else:
    default(typeof(value))

template groupedTypedValue*(active: bool; T: typedesc; value: untyped): untyped =
  if active:
    value
  else:
    default(T)

proc moduleBody(n: NimNode; active: NimNode; outBody: NimNode) =
  case n.kind
  of nnkCommentStmt, nnkProcDef, nnkFuncDef, nnkIteratorDef, nnkTemplateDef,
     nnkMacroDef, nnkConverterDef, nnkTypeSection, nnkConstSection,
     nnkBindStmt, nnkMixinStmt, nnkUsingStmt, nnkStaticStmt:
    outBody.add n
  of nnkWhenStmt:
    let w = copyNimNode(n)
    for branch in n:
      let b = copyNimNode(branch)
      let start = if branch.kind == nnkElse: 0 else: 1
      if start == 1: b.add branch[0]
      let inner = newStmtList()
      for k in start ..< branch.len:
        moduleBody(branch[k], active, inner)
      b.add inner
      w.add b
    outBody.add w
  of nnkStmtList:
    for child in n: moduleBody(child, active, outBody)
  of nnkLetSection, nnkVarSection:
    for d in n:
      var conditional = false
      if d.kind in {nnkIdentDefs, nnkVarTuple} and d[^1].kind != nnkEmpty:
        conditional = d[^1].kind notin {nnkCharLit .. nnkTripleStrLit, nnkIntLit .. nnkUInt64Lit,
                                       nnkFloatLit .. nnkFloat128Lit, nnkNilLit}
      if conditional:
        let info = d[^1]
        var call: NimNode
        if d.kind == nnkIdentDefs and d[^2].kind != nnkEmpty:
          call = newCall(qualify("groupedTypedValue"), active, d[^2], d[^1])
        else:
          call = newCall(qualify("groupedValue"), active, d[^1])
        copyLineInfo(call, info)
        d[^1] = call
    outBody.add n
  else:
    let guard = newIfStmt((active, newStmtList(n)))
    outBody.add guard

macro addGroupedMember*(members: static openArray[string]; member, path, project,
                        srcPath: static string): untyped =
  result = newStmtList()
  let imports = newStmtList()
  let body = newStmtList()
  var stack, files: seq[string]
  var reason = ""
  expandGroupSource(path, project, srcPath, 0, stack, files, imports, body, reason)
  if reason.len == 0: reason = topMacroReason(body, files)
  if reason.len > 0:
    error("ineligible grouped test " & member & ": " & reason)
  for imp in imports: result.add imp
  var list = newNimNode(nnkBracket)
  for m in members: list.add newLit(m)
  let active = genSym(nskLet, "s77Active")
  result.add newLetStmt(active, newCall(qualify("isGroupMember"),
    newCall(qualify("selectGroupMember"), list), newLit(member)))
  for n in body: moduleBody(n, active, result)
  result.add parseStmt("proc s77MemberMarker*(): bool = true")

type RtTok = object
  kind: char
  text: string
  line, col, depth: int
  pragma: bool

proc rtTokenize(src: string): seq[RtTok] =
  var i, line, col, depth, pragmas = 0
  template advance() =
    if src[i] == '\n':
      inc line
      col = 0
    else: inc col
    inc i
  while i < src.len:
    let c = src[i]
    let sl = line
    let sc = col
    let sd = depth
    var kind = 'p'
    var text = ""
    if c in Whitespace:
      advance()
      continue
    elif c == '#':
      if i + 1 < src.len and src[i + 1] == '[':
        var nest = 1
        advance(); advance()
        while i < src.len and nest > 0:
          if i + 1 < src.len and src[i] == '#' and src[i+1] == '[':
            inc nest
            advance(); advance()
          elif i + 1 < src.len and src[i] == ']' and src[i+1] == '#':
            dec nest
            advance(); advance()
          else: advance()
      else:
        while i < src.len and src[i] != '\n': advance()
      continue
    elif c == '"':
      kind = 's'
      let raw = result.len > 0 and result[^1].kind == 'i' and result[^1].line == line
      if i + 2 < src.len and src[i+1] == '"' and src[i+2] == '"':
        for _ in 0 ..< 3: advance()
        while i < src.len:
          if i + 2 < src.len and src[i] == '"' and src[i+1] == '"' and src[i+2] == '"':
            for _ in 0 ..< 3: advance()
            break
          text.add src[i]
          advance()
      else:
        advance()
        while i < src.len and src[i] != '\n':
          if src[i] == '"':
            advance()
            break
          if src[i] == '\\' and not raw and i + 1 < src.len:
            advance()
          text.add src[i]
          advance()
    elif c == '\'' and i + 1 < src.len and
         (src[i+1] == '\\' or (i + 2 < src.len and src[i+2] == '\'')):
      kind = 's'
      advance()
      if i < src.len and src[i] == '\\': advance()
      if i < src.len: advance()
      while i < src.len and src[i] != '\'' and src[i] != '\n': advance()
      if i < src.len and src[i] == '\'': advance()
    elif c in IdentStartChars:
      kind = 'i'
      while i < src.len and src[i] in IdentChars:
        text.add src[i]
        advance()
      text = groupName(text)
    elif c in {'0'..'9'}:
      kind = 'n'
      while i < src.len and src[i] in IdentChars:
        text.add src[i]
        advance()
    else:
      text = $c
      if i + 1 < src.len and ((c == '{' and src[i+1] == '.') or
                              (c == '.' and src[i+1] == '}' and pragmas > 0)):
        text.add src[i+1]
        advance()
      advance()
      if text in ["(", "[", "{"]: inc depth
      elif text == "{.": inc pragmas
      elif text == ".}": pragmas = max(0, pragmas - 1)
      elif text in [")", "]", "}"]: depth = max(0, depth - 1)
    result.add RtTok(kind: kind, text: text, line: sl, col: sc, depth: sd,
                     pragma: pragmas > 0)

proc rtSourcePath(source: string): tuple[ok: bool, text: string] =
  let s = source.strip
  if s.len == 0: return (false, "")
  if s.len >= 2 and s[0] == '"' and s[^1] == '"':
    return (true, s[1 ..< s.len-1])
  for c in s:
    if c notin IdentChars and c notin {'/', '.'}:
      return (false, "")
  (true, s)

proc rtExpand(path, project, srcPath: string; depth: int; stack: var seq[string];
              result: var GroupSource) =
  if result.reason.len > 0: return
  if depth > 16:
    result.reason = "include depth exceeds 16"; return
  let canonical = try: expandFilename(path) except CatchableError: path
  if canonical in stack:
    result.reason = "include cycle"; return
  var text = ""
  try: text = readFile(path)
  except CatchableError:
    result.reason = "unreadable source"; return
  if path notin result.files: result.files.add path
  let lines = text.split('\n')
  let toks = rtTokenize(text)
  var macros, declared: seq[string]
  for k, t in toks:
    if t.kind != 'i': continue
    if t.text in sourceContextNames:
      result.reason = "uses " & t.text; return
    if t.text == "export":
      result.reason = "exports symbols"; return
    if t.pragma and t.text in ["push", "pop"]:
      result.reason = "global push/pop pragma"; return
    if t.pragma and t.text == "line":
      result.reason = "line directive"; return
    if t.text in ["macro", "template", "proc", "func", "iterator", "converter"] and k + 1 < toks.len:
      let name = if toks[k+1].text == "`" and k + 2 < toks.len: toks[k+2].text
                 else: toks[k+1].text
      if t.text in ["macro", "template"]: macros.add name
      else: declared.add name
    if t.text in ["import", "from", "include"]:
      let line = lines[t.line]
      let before = line[0 ..< min(t.col, line.len)].strip
      let fromClause = t.text == "import" and before.split(";")[^1].strip.startsWith("from ")
      let top = t.depth == 0 and (before.len == 0 or before.endsWith(";") or fromClause) and
                line.len > 0 and line[0] notin {' ', '\t'}
      if not top:
        result.reason = "nested or conditional import/include"; return
      if t.text == "include":
        var tail = line[min(line.len, t.col + "include".len) .. ^1]
        let hashAt = tail.find('#')
        if hashAt >= 0 and not tail.strip.startsWith("\""):
          tail = tail[0 ..< hashAt]
        for part in tail.split(';')[0].split(','):
          let p = rtSourcePath(part)
          if not p.ok:
            result.reason = "nonliteral include"; return
          let inc = resolveInclude(path.parentDir, p.text, project, srcPath)
          if inc.len == 0:
            result.reason = "unresolved include"; return
          stack.add canonical
          rtExpand(inc, project, srcPath, depth + 1, stack, result)
          discard stack.pop()
          if result.reason.len > 0: return

  let declarations = ["proc", "func", "iterator", "converter", "macro", "template",
    "type", "const", "let", "var", "import", "from", "include", "block", "if", "for",
    "while", "case", "try", "when", "else", "elif", "static", "discard", "return",
    "defer", "raise", "break", "continue", "asm", "bind", "mixin", "using"]
  let allowed = ["suite", "test", "check", "echo", "discard"]
  var eligibleLines = newSeq[bool](lines.len)
  var parents: seq[tuple[indent: int, conditional: bool]]
  var activeLines = newSeq[bool](lines.len)
  for t in toks:
    if t.depth == 0: activeLines[t.line] = true
  var firstDepth = newSeq[int](lines.len)
  for l in 0 ..< lines.len: firstDepth[l] = -1
  for t in toks:
    if firstDepth[t.line] < 0: firstDepth[t.line] = t.depth
  for l, line in lines:
    if not activeLines[l] or firstDepth[l] != 0: continue
    var ind = 0
    while ind < line.len and line[ind] == ' ': inc ind
    while parents.len > 0 and parents[^1].indent >= ind:
      discard parents.pop()
    eligibleLines[l] = ind == 0 or (parents.len > 0 and parents[^1].conditional)
    let ps = line.strip
    let conditional = eligibleLines[l] and
      (ps.startsWith("when ") or ps.startsWith("elif ") or ps.startsWith("else:"))
    parents.add (ind, conditional)

  for k, t in toks:
    if t.depth != 0 or not eligibleLines[t.line]: continue
    let line = lines[t.line]
    let before = line[0 ..< min(t.col, line.len)].strip
    if before.len > 0 and not before.endsWith(";"): continue
    if t.text == "{.":
      result.reason = "top-level pragma"; return
    if t.kind != 'i' or t.text in declarations: continue
    var endK = k + 1
    while endK < toks.len and toks[endK].line == t.line and toks[endK].text != ";":
      inc endK
    var name = t.text
    var callAt = k + 1
    while callAt + 1 < endK and toks[callAt].text == "." and toks[callAt+1].kind == 'i':
      name = toks[callAt+1].text
      callAt += 2
    let assignment = callAt < endK and toks[callAt].text in ["=", "["]
    if assignment: continue
    if t.text in macros or name in macros:
      result.reason = "top-level declaration macro: " & name; return
    if t.text notin declared and t.text notin allowed and
       name notin declared and name notin allowed:
      let hasBody = endK > k + 1 and toks[endK-1].text == ":"
      let bare = endK == k + 1
      if hasBody or bare:
        result.reason = "top-level declaration macro: " & name; return

proc inspectGroupSourceRuntime*(path, project: string; srcPath = "src"): GroupSource =
  var stack: seq[string]
  rtExpand(path, project, srcPath, 0, stack, result)
