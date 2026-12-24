## Disjoint-Set Forest (Union-Find) & Deterministic Canonical Island Builder.
##
## Wraps Cartograph widget `cg/universal_union_find_nim` for `UnionFind`,
## `initUnionFind`, `find`, `unite`, and `buildIslands`, while keeping the
## zero-allocation steady-state `buildIslandsInto` path in `src/`.

import cg/universal_union_find_nim/src/union_find_lib

export UnionFind, initUnionFind, find, unite

type
  IslandResult* = object
    islandOf*: seq[int32]
    islandCount*: int
    members*: seq[seq[int32]]

proc buildIslands*(
  bodyCount: int;
  edges: openArray[tuple[a, b: int32]];
): IslandResult =
  ## Partitions `0 ..< bodyCount` into connected components defined by `edges`,
  ## assigning canonical island IDs `0 ..< islandCount` ordered by minimum body index.
  var comp = connectedComponents(bodyCount, edges)
  result.islandOf = move(comp.componentOf)
  result.islandCount = comp.componentCount
  result.members = move(comp.members)

proc buildIslandsInto*(
  bodyCount: int;
  edges: openArray[tuple[a, b: int32]];
  res: var IslandResult;
  ufParent: var seq[int32];
  ufRank: var seq[uint8];
  rootToIsland: var seq[int32];
) =
  ## Zero-allocation steady-state canonical island builder reusing caller buffers.
  res.islandOf.setLen(bodyCount)
  if bodyCount <= 0:
    res.islandCount = 0
    return

  ufParent.setLen(bodyCount)
  ufRank.setLen(bodyCount)
  rootToIsland.setLen(bodyCount)
  for i in 0 ..< bodyCount:
    ufParent[i] = int32(i)
    ufRank[i] = 0'u8
    rootToIsland[i] = -1'i32

  template findRoot(x: int32): int32 =
    var cur = x
    while ufParent[cur] != cur:
      ufParent[cur] = ufParent[ufParent[cur]]
      cur = ufParent[cur]
    cur

  for e in edges:
    if e.a >= 0 and int(e.a) < bodyCount and e.b >= 0 and int(e.b) < bodyCount:
      var ra = findRoot(e.a)
      var rb = findRoot(e.b)
      if ra != rb:
        if ufRank[ra] < ufRank[rb]:
          swap(ra, rb)
        ufParent[rb] = ra
        if ufRank[ra] == ufRank[rb]:
          inc ufRank[ra]

  var nextId = 0'i32
  for i in 0 ..< bodyCount:
    let r = findRoot(int32(i))
    if rootToIsland[r] < 0:
      rootToIsland[r] = nextId
      inc nextId
    res.islandOf[i] = rootToIsland[r]

  res.islandCount = int(nextId)
  if res.members.len < res.islandCount:
    res.members.setLen(res.islandCount)
  for k in 0 ..< res.islandCount:
    res.members[k].setLen(0)
  for i in 0 ..< bodyCount:
    res.members[int(res.islandOf[i])].add(int32(i))
