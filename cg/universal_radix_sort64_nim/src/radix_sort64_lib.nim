## Pure-Nim, zero-allocation deterministic 8-pass byte LSD radix sort
## with constant-byte zero-pass skip.

func radixSortU64*(keys: var seq[uint64]; scratch: var seq[uint64]) {.gcsafe.} =
  ## Sorts `keys` in ascending uint64 order using a stable 8-pass byte LSD
  ## radix sort. Constant bytes across all elements are skipped automatically.
  ## Reuses `scratch` (growing only when `scratch.len < keys.len`) for zero
  ## steady-state heap allocations.
  let n = keys.len
  if n <= 1:
    return

  var counts: array[8, array[256, int]]
  for i in 0 ..< n:
    let k = keys[i]
    inc counts[0][int(k and 0xFF'u64)]
    inc counts[1][int((k shr 8) and 0xFF'u64)]
    inc counts[2][int((k shr 16) and 0xFF'u64)]
    inc counts[3][int((k shr 24) and 0xFF'u64)]
    inc counts[4][int((k shr 32) and 0xFF'u64)]
    inc counts[5][int((k shr 40) and 0xFF'u64)]
    inc counts[6][int((k shr 48) and 0xFF'u64)]
    inc counts[7][int((k shr 56) and 0xFF'u64)]

  if scratch.len < n:
    scratch.setLen(n)

  let firstKey = keys[0]
  var srcIsKeys = true

  for b in 0 ..< 8:
    let shift = b * 8
    let firstByte = int((firstKey shr shift) and 0xFF'u64)
    if counts[b][firstByte] == n:
      continue

    var offsets: array[256, int]
    var sum = 0
    for c in 0 ..< 256:
      offsets[c] = sum
      sum += counts[b][c]

    if srcIsKeys:
      for i in 0 ..< n:
        let k = keys[i]
        let bucket = int((k shr shift) and 0xFF'u64)
        scratch[offsets[bucket]] = k
        inc offsets[bucket]
    else:
      for i in 0 ..< n:
        let k = scratch[i]
        let bucket = int((k shr shift) and 0xFF'u64)
        keys[offsets[bucket]] = k
        inc offsets[bucket]

    srcIsKeys = not srcIsKeys

  if not srcIsKeys:
    for i in 0 ..< n:
      keys[i] = scratch[i]

proc radixSortByKey*[T](
  items: var seq[T];
  scratch: var seq[T];
  keyFn: proc(item: T): uint64 {.nimcall, gcsafe.};
) {.gcsafe.} =
  ## Stably sorts `items` in ascending order of `keyFn(item)` using an 8-pass
  ## byte LSD radix sort with constant-byte zero-pass skip. Reuses `scratch`
  ## (growing only when `scratch.len < items.len`) for zero steady-state allocs.
  let n = items.len
  if n <= 1:
    return

  var counts: array[8, array[256, int]]
  for i in 0 ..< n:
    let k = keyFn(items[i])
    inc counts[0][int(k and 0xFF'u64)]
    inc counts[1][int((k shr 8) and 0xFF'u64)]
    inc counts[2][int((k shr 16) and 0xFF'u64)]
    inc counts[3][int((k shr 24) and 0xFF'u64)]
    inc counts[4][int((k shr 32) and 0xFF'u64)]
    inc counts[5][int((k shr 40) and 0xFF'u64)]
    inc counts[6][int((k shr 48) and 0xFF'u64)]
    inc counts[7][int((k shr 56) and 0xFF'u64)]

  if scratch.len < n:
    scratch.setLen(n)

  let firstKey = keyFn(items[0])
  var srcIsItems = true

  for b in 0 ..< 8:
    let shift = b * 8
    let firstByte = int((firstKey shr shift) and 0xFF'u64)
    if counts[b][firstByte] == n:
      continue

    var offsets: array[256, int]
    var sum = 0
    for c in 0 ..< 256:
      offsets[c] = sum
      sum += counts[b][c]

    if srcIsItems:
      for i in 0 ..< n:
        let it = items[i]
        let bucket = int((keyFn(it) shr shift) and 0xFF'u64)
        scratch[offsets[bucket]] = it
        inc offsets[bucket]
    else:
      for i in 0 ..< n:
        let it = scratch[i]
        let bucket = int((keyFn(it) shr shift) and 0xFF'u64)
        items[offsets[bucket]] = it
        inc offsets[bucket]

    srcIsItems = not srcIsItems

  if not srcIsItems:
    for i in 0 ..< n:
      items[i] = scratch[i]
