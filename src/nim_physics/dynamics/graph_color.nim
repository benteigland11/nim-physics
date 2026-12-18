## Greedy Bitmask Edge Graph Colorer for Lock-Free Parallel Constraint Solving.
##
## Assigns each constraint edge `(a, b)` (with `a` or `b` optionally `< 0` for static
## bodies) a color in `0 ..< numColors` such that no two edges sharing a dynamic body
## receive the same non-overflow color.
##
## Dynamic-static edges are placed into `staticColorStart ..< numColors - 1` so
## static-anchored constraints solve last (Box2D v3 / Jolt priority), and any
## high-degree overflow lands in `numColors - 1`.

import std/bitops

type
  GraphColorResult* = object
    colorOf*: seq[int32]
    buckets*: seq[seq[int32]]
    numColors*: int
    overflowColor*: int
    overflowCount*: int

proc colorConstraints*(
  bodyCount: int;
  edges: openArray[tuple[a, b: int32]];
  numColors: int = 24;
  staticColorStart: int = 20;
): GraphColorResult =
  ## Greedily colors undirected constraint edges using 64-bit per-body color bitmasks.
  ## A negative endpoint (`< 0`) denotes a static / infinite-mass body that does not
  ## introduce a write-conflict.
  let nColors = clamp(numColors, 2, 64)
  let overflow = nColors - 1
  let staticStart = clamp(staticColorStart, 0, overflow)

  result.numColors = nColors
  result.overflowColor = overflow
  result.colorOf = newSeq[int32](edges.len)
  result.buckets = newSeq[seq[int32]](nColors)

  var bodyMask = newSeq[uint64](max(0, bodyCount))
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
      inc result.overflowCount
    else:
      let bit = 1'u64 shl chosen
      if hasA: bodyMask[int(a)] = bodyMask[int(a)] or bit
      if hasB: bodyMask[int(b)] = bodyMask[int(b)] or bit

    result.colorOf[ei] = int32(chosen)
    result.buckets[chosen].add(int32(ei))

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
