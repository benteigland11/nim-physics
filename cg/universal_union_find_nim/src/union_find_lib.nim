## Disjoint-set forest (Union-Find) with path-halving, union-by-rank,
## and deterministic canonical component labeling ordered by minimum node index.

type
  UnionFind* = object
    parent*: seq[int32]
    rank*: seq[uint8]

  ComponentResult* = object
    componentOf*: seq[int32]
    componentCount*: int
    members*: seq[seq[int32]]

func initUnionFind*(n: int): UnionFind =
  let count = max(0, n)
  result.parent = newSeq[int32](count)
  result.rank = newSeq[uint8](count)
  for i in 0 ..< count:
    result.parent[i] = int32(i)

func find*(uf: var UnionFind; x: int32): int32 {.inline.} =
  var cur = x
  while uf.parent[cur] != cur:
    uf.parent[cur] = uf.parent[uf.parent[cur]]
    cur = uf.parent[cur]
  cur

func unite*(uf: var UnionFind; a, b: int32): bool {.inline.} =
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

func connectedComponents*(
  nodeCount: int;
  edges: openArray[tuple[a, b: int32]];
): ComponentResult =
  let n = max(0, nodeCount)
  result.componentOf = newSeq[int32](n)
  if n == 0:
    return

  var uf = initUnionFind(n)
  for e in edges:
    if e.a >= 0 and int(e.a) < n and e.b >= 0 and int(e.b) < n:
      discard uf.unite(e.a, e.b)

  var rootToComp = newSeq[int32](n)
  for i in 0 ..< n:
    rootToComp[i] = -1'i32

  var nextId = 0'i32
  for i in 0 ..< n:
    let r = uf.find(int32(i))
    if rootToComp[r] < 0:
      rootToComp[r] = nextId
      inc nextId
    result.componentOf[i] = rootToComp[r]

  result.componentCount = int(nextId)
  result.members = newSeq[seq[int32]](result.componentCount)
  for i in 0 ..< n:
    result.members[int(result.componentOf[i])].add(int32(i))
