## Generic zero-allocation frame-to-frame pair lifecycle tracker.
##
## Tracks canonical 128-bit unordered pair keys `(a, b)` with `a <= b` and
## arbitrary user payloads `P`. Each frame:
## 1. `beginFrame` clears working buffers while retaining capacity.
## 2. `addPair` appends observed pairs for the current frame.
## 3. `finishFrame` sorts pairs in-place (0 heap allocations), deduplicates
##    identical keys via `mergeFn`, and performs an O(N + M) sorted merge-diff
##    against the previous frame to emit `beginEvents`, `persistEvents`, and
##    `endEvents`, optionally retaining inactive pairs via `keepSleepingFn`.

type
  PairKey128* = object
    a*: uint64
    b*: uint64

  ActivePair*[P] = object
    key*: PairKey128
    payload*: P

  PairEventBuffers*[P] = object
    beginEvents*: seq[ActivePair[P]]
    persistEvents*: seq[ActivePair[P]]
    endEvents*: seq[ActivePair[P]]

  PairEventTracker*[P] = object
    prev*: seq[ActivePair[P]]
    curr*: seq[ActivePair[P]]
    nextPrev*: seq[ActivePair[P]]
    events*: PairEventBuffers[P]

func makeCanonicalPairKey*(a, b: uint64): PairKey128 {.inline.} =
  ## Builds a canonical unordered pair key with `result.a <= result.b`.
  if a <= b:
    PairKey128(a: a, b: b)
  else:
    PairKey128(a: b, b: a)

func pairKeyLess*(x, y: PairKey128): bool {.inline.} =
  ## Strict lexicographical ordering on `PairKey128`.
  if x.a != y.a:
    x.a < y.a
  else:
    x.b < y.b

func `==`*(x, y: PairKey128): bool {.inline.} =
  x.a == y.a and x.b == y.b

func initPairEventTracker*[P](initialCap = 64): PairEventTracker[P] =
  ## Initializes a `PairEventTracker` with pre-reserved scratch buffers.
  let cap = max(0, initialCap)
  result.prev = newSeqOfCap[ActivePair[P]](cap)
  result.curr = newSeqOfCap[ActivePair[P]](cap)
  result.nextPrev = newSeqOfCap[ActivePair[P]](cap)
  result.events.beginEvents = newSeqOfCap[ActivePair[P]](cap)
  result.events.persistEvents = newSeqOfCap[ActivePair[P]](cap)
  result.events.endEvents = newSeqOfCap[ActivePair[P]](cap)

func reserve*[P](t: var PairEventTracker[P]; cap: int) =
  ## Pre-reserves capacity on all internal buffers to avoid steady-state allocations.
  let c = max(0, cap)
  if t.prev.len == 0:
    t.prev = newSeqOfCap[ActivePair[P]](c)
  if t.curr.len == 0:
    t.curr = newSeqOfCap[ActivePair[P]](c)
  if t.nextPrev.len == 0:
    t.nextPrev = newSeqOfCap[ActivePair[P]](c)
  if t.events.beginEvents.len == 0:
    t.events.beginEvents = newSeqOfCap[ActivePair[P]](c)
  if t.events.persistEvents.len == 0:
    t.events.persistEvents = newSeqOfCap[ActivePair[P]](c)
  if t.events.endEvents.len == 0:
    t.events.endEvents = newSeqOfCap[ActivePair[P]](c)

func clearAll*[P](t: var PairEventTracker[P]) {.inline.} =
  ## Clears both previous-frame state and current-frame buffers without releasing capacity.
  t.prev.setLen(0)
  t.curr.setLen(0)
  t.nextPrev.setLen(0)
  t.events.beginEvents.setLen(0)
  t.events.persistEvents.setLen(0)
  t.events.endEvents.setLen(0)

func beginFrame*[P](t: var PairEventTracker[P]) {.inline.} =
  ## Resets per-frame working and event buffers while preserving `prev` and capacity.
  t.curr.setLen(0)
  t.nextPrev.setLen(0)
  t.events.beginEvents.setLen(0)
  t.events.persistEvents.setLen(0)
  t.events.endEvents.setLen(0)

func addPair*[P](t: var PairEventTracker[P]; key: PairKey128; payload: P) {.inline.} =
  ## Appends an active pair for the current frame.
  t.curr.add(ActivePair[P](key: key, payload: payload))

func siftDown[P](arr: var openArray[ActivePair[P]]; startIdx, endIdx: int) {.inline.} =
  var root = startIdx
  while true:
    let left = root * 2 + 1
    if left > endIdx:
      break
    var largest = root
    if pairKeyLess(arr[largest].key, arr[left].key):
      largest = left
    let right = left + 1
    if right <= endIdx and pairKeyLess(arr[largest].key, arr[right].key):
      largest = right
    if largest == root:
      break
    swap(arr[root], arr[largest])
    root = largest

func sortActivePairsInPlace*[P](arr: var openArray[ActivePair[P]]) =
  ## Sorts `arr` ascending by `key` using insertion sort for `n <= 32` and
  ## heapsort for `n > 32`. Strictly zero heap allocations.
  let n = arr.len
  if n <= 1:
    return
  if n <= 32:
    for i in 1 ..< n:
      let item = arr[i]
      var j = i - 1
      while j >= 0 and pairKeyLess(item.key, arr[j].key):
        arr[j + 1] = arr[j]
        dec j
      arr[j + 1] = item
  else:
    var start = (n - 2) div 2
    while start >= 0:
      siftDown(arr, start, n - 1)
      dec start
    var endIdx = n - 1
    while endIdx > 0:
      swap(arr[endIdx], arr[0])
      dec endIdx
      siftDown(arr, 0, endIdx)

proc finishFrame*[P](
  t: var PairEventTracker[P];
  mergeFn: proc(dst: var P; src: P) {.nimcall, gcsafe.};
  keepSleepingFn: proc(key: PairKey128; ctx: pointer): bool {.nimcall, gcsafe.} = nil;
  keepCtx: pointer = nil;
) =
  ## Sorts and deduplicates `curr`, diffs it against `prev` to populate
  ## `events.beginEvents`, `events.persistEvents`, and `events.endEvents`,
  ## and swaps `nextPrev` into `prev`.
  let n = t.curr.len
  if n > 1:
    sortActivePairsInPlace(t.curr)
    var w = 0
    for r in 1 ..< n:
      if t.curr[r].key == t.curr[w].key:
        if mergeFn != nil:
          mergeFn(t.curr[w].payload, t.curr[r].payload)
      else:
        inc w
        if w != r:
          t.curr[w] = t.curr[r]
    t.curr.setLen(w + 1)

  t.nextPrev.setLen(0)
  t.events.beginEvents.setLen(0)
  t.events.persistEvents.setLen(0)
  t.events.endEvents.setLen(0)

  var i = 0
  var j = 0
  let prevLen = t.prev.len
  let currLen = t.curr.len

  while i < prevLen and j < currLen:
    let pk = t.prev[i].key
    let ck = t.curr[j].key
    if pk == ck:
      t.events.persistEvents.add(t.curr[j])
      t.nextPrev.add(t.curr[j])
      inc i
      inc j
    elif pairKeyLess(pk, ck):
      if keepSleepingFn != nil and keepSleepingFn(pk, keepCtx):
        t.nextPrev.add(t.prev[i])
      else:
        t.events.endEvents.add(t.prev[i])
      inc i
    else:
      t.events.beginEvents.add(t.curr[j])
      t.nextPrev.add(t.curr[j])
      inc j

  while i < prevLen:
    let pk = t.prev[i].key
    if keepSleepingFn != nil and keepSleepingFn(pk, keepCtx):
      t.nextPrev.add(t.prev[i])
    else:
      t.events.endEvents.add(t.prev[i])
    inc i

  while j < currLen:
    t.events.beginEvents.add(t.curr[j])
    t.nextPrev.add(t.curr[j])
    inc j

  swap(t.prev, t.nextPrev)

func activePairs*[P](t: PairEventTracker[P]): lent seq[ActivePair[P]] {.inline.} =
  ## Zero-copy view of the canonical sorted active pairs after `finishFrame`.
  t.prev

func frameEvents*[P](t: PairEventTracker[P]): lent PairEventBuffers[P] {.inline.} =
  ## Zero-copy view of the `beginEvents`, `persistEvents`, and `endEvents` from the last `finishFrame`.
  t.events
