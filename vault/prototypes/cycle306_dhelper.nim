import std/[os, strutils, macros]

proc currentMember*(): string =
  let v = getEnv("NIMTEST_S77_MEMBER")
  result = v

macro addMember*(path: static string; member: static string): untyped =
  let tree = parseStmt(staticRead(path), path)
  result = newStmtList()
  var body = newStmtList()
  for n in tree:
    if n.kind in {nnkImportStmt, nnkFromStmt, nnkExportStmt, nnkExportExceptStmt, nnkImportExceptStmt}:
      result.add n
    else:
      body.add n
  let blk = nnkBlockStmt.newTree(newEmptyNode(), 
    newIfStmt((newCall(newDotExpr(ident("dhelper"), ident("isMember")), newLit(member)), body)))
  result.add blk

proc isMember*(m: string): bool = currentMember() == m
