## Greedy bitmask undirected edge graph colorer with configurable priority
## color range (e.g., for single-endpoint edges) and overflow bucket.

import std/bitops

type
  EdgeColorResult* = object
    colorOf*: seq[int32]
    buckets*: seq[seq[int32]]
    numColors*: int
    overflowColor*: int
    overflowCount*: int

func colorEdges*(
  nodeCount: int;
  edges: openArray[tuple[a, b: int32]];
  numColors: int = 24;
  priorityColorStart: int = 20;
): EdgeColorResult =
  ## Greedily colors undirected edges using 64-bit per-node color bitmasks so no
  ## two edges sharing a node receive the same non-overflow color.
  ## A negative endpoint (< 0) denotes an unshared/fixed endpoint with no conflict.
  let nColors = clamp(numColors, 2, 64)
  let overflow = nColors - 1
  let prioStart = clamp(priorityColorStart, 0, overflow)

  result.numColors = nColors
  result.overflowColor = overflow
  result.colorOf = newSeq[int32](edges.len)
  result.buckets = newSeq[seq[int32]](nColors)

  var nodeMask = newSeq[uint64](max(0, nodeCount))
  let dynAllowedMask = if overflow == 64: high(uint64) else: (1'u64 shl overflow) - 1'u64
  let prioRangeMask =
    if prioStart < overflow:
      ((1'u64 shl overflow) - 1'u64) and (not ((1'u64 shl prioStart) - 1'u64))
    else:
      0'u64

  for ei in 0 ..< edges.len:
    let a = edges[ei].a
    let b = edges[ei].b
    let hasA = a >= 0 and int(a) < nodeCount
    let hasB = b >= 0 and int(b) < nodeCount
    let isSingleEnded = (hasA xor hasB)

    var used = 0'u64
    if hasA: used = used or nodeMask[int(a)]
    if hasB: used = used or nodeMask[int(b)]

    var chosen = overflow
    if isSingleEnded and prioRangeMask != 0'u64:
      let availPrio = (not used) and prioRangeMask
      if availPrio != 0'u64:
        chosen = countTrailingZeroBits(availPrio)
      else:
        let availDyn = (not used) and dynAllowedMask
        if availDyn != 0'u64:
          chosen = countTrailingZeroBits(availDyn)
    else:
      let avail = (not used) and dynAllowedMask
      if avail != 0'u64:
        chosen = countTrailingZeroBits(avail)

    if chosen == overflow:
      inc result.overflowCount
    else:
      let bit = 1'u64 shl chosen
      if hasA: nodeMask[int(a)] = nodeMask[int(a)] or bit
      if hasB: nodeMask[int(b)] = nodeMask[int(b)] or bit

    result.colorOf[ei] = int32(chosen)
    result.buckets[chosen].add(int32(ei))
