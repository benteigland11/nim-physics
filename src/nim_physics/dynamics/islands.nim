## Disjoint-Set Forest (Union-Find) & Deterministic Canonical Island Builder.
##
## Uses path-halving + union-by-rank and assigns canonical island IDs sorted by
## the minimum body index in each connected component, making island labeling
## strictly independent of edge insertion order.

type
  UnionFind* = object
    parent*: seq[int32]
    rank*: seq[uint8]

  IslandResult* = object
    islandOf*: seq[int32]
    islandCount*: int
    members*: seq[seq[int32]]

proc initUnionFind*(n: int): UnionFind =
  result.parent = newSeq[int32](n)
  result.rank = newSeq[uint8](n)
  for i in 0 ..< n:
    result.parent[i] = int32(i)

proc find*(uf: var UnionFind; x: int32): int32 {.inline.} =
  ## Iterative path-halving find.
  var cur = x
  while uf.parent[cur] != cur:
    uf.parent[cur] = uf.parent[uf.parent[cur]]
    cur = uf.parent[cur]
  cur

proc unite*(uf: var UnionFind; a, b: int32): bool {.inline.} =
  ## Union-by-rank. Returns true if `a` and `b` were in distinct sets.
  var ra = uf.find(a)
  var rb = uf.find(b)
  if ra == rb:
    return false
  if uf.rank[ra] < uf.rank[rb]:
    swap(ra, rb)
  uf.parent[rb] = ra
  if uf.rank[ra] == uf.rank[rb]:
    inc uf.rank[ra]
  true

proc buildIslands*(
  bodyCount: int;
  edges: openArray[tuple[a, b: int32]];
): IslandResult =
  ## Partitions `0 ..< bodyCount` into connected components defined by `edges`,
  ## assigning canonical island IDs `0 ..< islandCount` ordered by minimum body index.
  result.islandOf = newSeq[int32](bodyCount)
  if bodyCount <= 0:
    return

  var uf = initUnionFind(bodyCount)
  for e in edges:
    if e.a >= 0 and int(e.a) < bodyCount and e.b >= 0 and int(e.b) < bodyCount:
      discard uf.unite(e.a, e.b)

  # Map each root to its minimum body index (guaranteed canonical since we scan 0 ..< bodyCount)
  var rootToIsland = newSeq[int32](bodyCount)
  for i in 0 ..< bodyCount:
    rootToIsland[i] = -1'i32

  var nextId = 0'i32
  for i in 0 ..< bodyCount:
    let r = uf.find(int32(i))
    if rootToIsland[r] < 0:
      rootToIsland[r] = nextId
      inc nextId
    result.islandOf[i] = rootToIsland[r]

  result.islandCount = int(nextId)
  result.members = newSeq[seq[int32]](result.islandCount)
  for i in 0 ..< bodyCount:
    result.members[int(result.islandOf[i])].add(int32(i))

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
