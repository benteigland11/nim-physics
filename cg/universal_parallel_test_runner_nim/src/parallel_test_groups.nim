## Pure validation and partitioning of grouped compilation manifests.
import std/[json, strutils, sets]
import parallel_test_shards

type
  CompileGroup* = object
    id*: string
    members*: seq[string]
  GroupPlan* = object
    id*: string                 ## unique generated identifier, including subset suffix
    sourceId*: string
    members*: seq[string]
    subset*: bool

const maxCompileGroup* = 4

proc parseCompileGroups*(text: string; existing: openArray[string]): seq[CompileGroup] =
  let n = strictJson(text)
  requireFields(n, ["schema", "groups"], "compile groups")
  if n["schema"].kind != JInt or n["schema"].getInt != 1:
    raise newException(ValueError, "compile groups: unsupported schema")
  if n["groups"].kind != JArray:
    raise newException(ValueError, "compile groups: groups must be an array")
  var ids, used: HashSet[string]
  var available: HashSet[string]
  for e in existing: available.incl e
  for g in n["groups"]:
    requireFields(g, ["id", "members"], "compile group")
    if g["id"].kind != JString:
      raise newException(ValueError, "compile groups: id must be a string")
    let id = g["id"].getStr
    if id.len == 0 or not id.allCharsInSet({'a'..'z', '0'..'9', '_'}):
      raise newException(ValueError, "compile groups: invalid id")
    if id in ids:
      raise newException(ValueError, "compile groups: duplicate id: " & id)
    ids.incl id
    if g["members"].kind != JArray or g["members"].len < 2 or g["members"].len > maxCompileGroup:
      raise newException(ValueError, "compile groups: group " & id & " must have 2 to 4 members")
    var group = CompileGroup(id: id)
    for m in g["members"]:
      if m.kind != JString:
        raise newException(ValueError, "compile groups: member must be a string")
      let name = m.getStr
      if name notin available:
        raise newException(ValueError, "compile groups: missing member: " & name)
      if name in used:
        raise newException(ValueError, "compile groups: duplicate member: " & name)
      used.incl name
      group.members.add name
    result.add group

proc partitionCompileGroups*(manifest: openArray[CompileGroup];
                             remaining: openArray[string]): seq[GroupPlan] =
  ## Keep manifest order and form a separate subset plan when some members are absent.
  var active: HashSet[string]
  for n in remaining: active.incl n
  var generated: HashSet[string]
  for g in manifest: generated.incl g.id
  for g in manifest:
    var selected: seq[string]
    for m in g.members:
      if m in active: selected.add m
    if selected.len < 2: continue
    if selected.len == g.members.len:
      result.add GroupPlan(id: g.id, sourceId: g.id, members: selected)
    else:
      let suffix = sha256Hex(canonicalEncode(selected))[0 ..< 12]
      result.add GroupPlan(id: g.id & "_" & suffix, sourceId: g.id,
                           members: selected, subset: true)

func normalizeTestConfig*(text: string): string =
  ## Only comment-only and blank lines are ignored.
  for line in text.splitLines:
    let s = line.strip
    if s.len == 0 or s.startsWith("#"): continue
    result.add line
    result.add "\n"
