## Greedy Bitmask Edge Graph Colorer for Lock-Free Parallel Constraint Solving.
##
## Wraps Cartograph widget `cg/universal_graph_coloring_nim` for `GraphColorResult`
## and `colorConstraints`, while keeping the zero-allocation steady-state
## `colorConstraintsInto` path in `src/`.

import std/bitops
import cg/universal_graph_coloring_nim/src/graph_coloring_lib

type
  GraphColorResult* = EdgeColorResult

proc colorConstraints*(
  bodyCount: int;
  edges: openArray[tuple[a, b: int32]];
  numColors: int = 24;
  staticColorStart: int = 20;
): GraphColorResult =
  ## Greedily colors undirected constraint edges using 64-bit per-body color bitmasks.
  ## A negative endpoint (`< 0`) denotes a static / infinite-mass body that does not
  ## introduce a write-conflict.
  colorEdges(bodyCount, edges, numColors, staticColorStart)

proc colorConstraintsInto*(
  bodyCount: int;
  edges: openArray[tuple[a, b: int32]];
  res: var GraphColorResult;
  bodyMask: var seq[uint64];
  numColors: int = 24;
  staticColorStart: int = 20;
) =
  ## Zero-allocation steady-state constraint graph colorer reusing caller buffers.
  let nColors = clamp(numColors, 2, 64)
  let overflow = nColors - 1
  let staticStart = clamp(staticColorStart, 0, overflow)

  res.numColors = nColors
  res.overflowColor = overflow
  res.overflowCount = 0
  res.colorOf.setLen(edges.len)
  if res.buckets.len != nColors:
    res.buckets.setLen(nColors)
  for c in 0 ..< nColors:
    res.buckets[c].setLen(0)

  let nb = max(0, bodyCount)
  bodyMask.setLen(nb)
  for i in 0 ..< nb:
    bodyMask[i] = 0'u64

  let dynAllowedMask = if overflow == 64: high(uint64) else: (1'u64 shl overflow) - 1'u64
  let staticRangeMask =
    if staticStart < overflow:
      ((1'u64 shl overflow) - 1'u64) and (not ((1'u64 shl staticStart) - 1'u64))
    else:
      0'u64

  for ei in 0 ..< edges.len:
    let a = edges[ei].a
    let b = edges[ei].b
    let hasA = a >= 0 and int(a) < bodyCount
    let hasB = b >= 0 and int(b) < bodyCount
    let isStaticPair = (hasA xor hasB)

    var used = 0'u64
    if hasA: used = used or bodyMask[int(a)]
    if hasB: used = used or bodyMask[int(b)]

    var chosen = overflow
    if isStaticPair and staticRangeMask != 0'u64:
      let availStatic = (not used) and staticRangeMask
      if availStatic != 0'u64:
        chosen = countTrailingZeroBits(availStatic)
      else:
        let availDyn = (not used) and dynAllowedMask
        if availDyn != 0'u64:
          chosen = countTrailingZeroBits(availDyn)
    else:
      let avail = (not used) and dynAllowedMask
      if avail != 0'u64:
        chosen = countTrailingZeroBits(avail)

    if chosen == overflow:
      inc res.overflowCount
    else:
      let bit = 1'u64 shl chosen
      if hasA: bodyMask[int(a)] = bodyMask[int(a)] or bit
      if hasB: bodyMask[int(b)] = bodyMask[int(b)] or bit

    res.colorOf[ei] = int32(chosen)
    res.buckets[chosen].add(int32(ei))
