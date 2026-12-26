## Generic 64-bit generational handle arena with FIFO slot recycling
## and O(1) swap-remove dense backing storage.

type
  GenHandle* = object
    index*: uint32
    gen*: uint32

  SlotEntry = object
    gen: uint32
    denseIdx: int32

  GenArena*[T] = object
    slots: seq[SlotEntry]
    freeQueue: seq[uint32]
    freeHead: int
    denseToSlot: seq[uint32]
    items*: seq[T]

const
  InvalidGenHandle* = GenHandle(index: high(uint32), gen: 0'u32)

func `==`*(a, b: GenHandle): bool {.inline.} =
  a.index == b.index and a.gen == b.gen

func isValid*(h: GenHandle): bool {.inline.} =
  h.index != high(uint32) and h.gen != 0'u32

func initGenArena*[T](initialCap: int = 16): GenArena[T] =
  let cap = max(0, initialCap)
  GenArena[T](
    slots: newSeqOfCap[SlotEntry](cap),
    freeQueue: newSeqOfCap[uint32](cap),
    freeHead: 0,
    denseToSlot: newSeqOfCap[uint32](cap),
    items: newSeqOfCap[T](cap),
  )

func len*[T](a: GenArena[T]): int {.inline.} =
  a.items.len

func isAlive*[T](a: GenArena[T]; h: GenHandle): bool {.inline.} =
  let idx = int(h.index)
  idx >= 0 and idx < a.slots.len and a.slots[idx].gen == h.gen and a.slots[idx].denseIdx >= 0

func denseIndex*[T](a: GenArena[T]; h: GenHandle): int32 {.inline.} =
  if not a.isAlive(h): return -1'i32
  a.slots[int(h.index)].denseIdx

func insert*[T](a: var GenArena[T]; value: T): GenHandle =
  var slotIdx: uint32
  if a.freeHead < a.freeQueue.len:
    slotIdx = a.freeQueue[a.freeHead]
    inc a.freeHead
    if a.freeHead > 64 and a.freeHead * 2 >= a.freeQueue.len:
      a.freeQueue = a.freeQueue[a.freeHead .. ^1]
      a.freeHead = 0
  else:
    slotIdx = uint32(a.slots.len)
    a.slots.add(SlotEntry(gen: 1'u32, denseIdx: -1'i32))

  let dIdx = int32(a.items.len)
  a.slots[int(slotIdx)].denseIdx = dIdx
  a.denseToSlot.add(slotIdx)
  a.items.add(value)
  GenHandle(index: slotIdx, gen: a.slots[int(slotIdx)].gen)

func remove*[T](a: var GenArena[T]; h: GenHandle): bool =
  if not a.isAlive(h):
    return false
  let slotIdx = int(h.index)
  let dIdx = int(a.slots[slotIdx].denseIdx)
  let lastIdx = a.items.len - 1

  if dIdx != lastIdx:
    let movedSlot = a.denseToSlot[lastIdx]
    a.denseToSlot[dIdx] = movedSlot
    a.items[dIdx] = a.items[lastIdx]
    a.slots[int(movedSlot)].denseIdx = int32(dIdx)

  a.denseToSlot.setLen(lastIdx)
  a.items.setLen(lastIdx)
  a.slots[slotIdx].denseIdx = -1'i32
  inc a.slots[slotIdx].gen
  if a.slots[slotIdx].gen == 0'u32:
    a.slots[slotIdx].gen = 1'u32
  a.freeQueue.add(uint32(slotIdx))
  true

func get*[T](a: GenArena[T]; h: GenHandle): T {.inline.} =
  a.items[int(a.slots[int(h.index)].denseIdx)]

func getMut*[T](a: var GenArena[T]; h: GenHandle): var T {.inline.} =
  a.items[int(a.slots[int(h.index)].denseIdx)]

type
  GenSlotTable* = object
    ## Payload-free generational slot table for SoA / multi-array arenas.
    slots: seq[SlotEntry]
    freeQueue: seq[uint32]
    freeHead: int
    denseToSlot: seq[uint32]

func initGenSlotTable*(initialCap: int = 64): GenSlotTable =
  let cap = max(0, initialCap)
  GenSlotTable(
    slots: newSeqOfCap[SlotEntry](cap),
    freeQueue: newSeqOfCap[uint32](cap),
    freeHead: 0,
    denseToSlot: newSeqOfCap[uint32](cap),
  )

func len*(t: GenSlotTable): int {.inline.} =
  t.denseToSlot.len

func isAlive*(t: GenSlotTable; h: GenHandle): bool {.inline.} =
  let idx = int(h.index)
  idx >= 0 and idx < t.slots.len and t.slots[idx].gen == h.gen and t.slots[idx].denseIdx >= 0

func denseIndex*(t: GenSlotTable; h: GenHandle): int32 {.inline.} =
  if not t.isAlive(h): return -1'i32
  t.slots[int(h.index)].denseIdx

func handleAt*(t: GenSlotTable; denseIdx: int): GenHandle {.inline.} =
  let slotIdx = t.denseToSlot[denseIdx]
  GenHandle(index: slotIdx, gen: t.slots[int(slotIdx)].gen)

func allocSlot*(t: var GenSlotTable): tuple[handle: GenHandle, denseIdx: int] =
  var slotIdx: uint32
  if t.freeHead < t.freeQueue.len:
    slotIdx = t.freeQueue[t.freeHead]
    inc t.freeHead
    if t.freeHead > 64 and t.freeHead * 2 >= t.freeQueue.len:
      t.freeQueue = t.freeQueue[t.freeHead .. ^1]
      t.freeHead = 0
  else:
    slotIdx = uint32(t.slots.len)
    t.slots.add(SlotEntry(gen: 1'u32, denseIdx: -1'i32))

  let dIdx = t.denseToSlot.len
  t.slots[int(slotIdx)].denseIdx = int32(dIdx)
  t.denseToSlot.add(slotIdx)
  (GenHandle(index: slotIdx, gen: t.slots[int(slotIdx)].gen), dIdx)

func freeSlot*(t: var GenSlotTable; h: GenHandle): tuple[ok: bool, denseIdx: int, lastIdx: int] =
  if not t.isAlive(h):
    return (false, -1, -1)
  let slotIdx = int(h.index)
  let dIdx = int(t.slots[slotIdx].denseIdx)
  let lastIdx = t.denseToSlot.len - 1

  if dIdx != lastIdx:
    let movedSlot = t.denseToSlot[lastIdx]
    t.denseToSlot[dIdx] = movedSlot
    t.slots[int(movedSlot)].denseIdx = int32(dIdx)

  t.denseToSlot.setLen(lastIdx)
  t.slots[slotIdx].denseIdx = -1'i32
  inc t.slots[slotIdx].gen
  if t.slots[slotIdx].gen == 0'u32:
    t.slots[slotIdx].gen = 1'u32
  t.freeQueue.add(uint32(slotIdx))
  (true, dIdx, lastIdx)

# ---------------------------------------------------------------------------
# v1.2.0: zero-allocation GenSlotTable snapshots with structural validation
# ---------------------------------------------------------------------------

type
  SlotEntrySnapshot* = object
    gen*: uint32
    denseIdx*: int32

  GenSlotTableSnapshot* = object
    slots*: seq[SlotEntrySnapshot]
    freeQueue*: seq[uint32]   ## compacted: only entries at index >= freeHead are live
    freeHead*: int
    denseToSlot*: seq[uint32]

  GenSlotTableError* = enum
    gseOk
    gseZeroGen
    gseDenseIdxOutOfRange
    gseDenseToSlotOutOfRange
    gseBijectionBroken
    gseFreeHeadInvalid
    gseFreeSlotOutOfRange
    gseFreeSlotAlive
    gseDuplicateFreeSlot

proc copySeqReuse[T](dst: var seq[T]; src: openArray[T]) {.inline.} =
  dst.setLen(src.len)
  for i in 0 ..< src.len:
    dst[i] = src[i]

proc saveSnapshot*(t: GenSlotTable; dst: var GenSlotTableSnapshot) =
  ## Copies the table into `dst`, reusing `dst` capacities. The free queue is
  ## compacted so `dst.freeHead == 0` and no consumed prefix is stored.
  dst.slots.setLen(t.slots.len)
  for i in 0 ..< t.slots.len:
    dst.slots[i] = SlotEntrySnapshot(gen: t.slots[i].gen, denseIdx: t.slots[i].denseIdx)
  let head = max(0, min(t.freeHead, t.freeQueue.len))
  let rem = t.freeQueue.len - head
  dst.freeQueue.setLen(rem)
  for i in 0 ..< rem:
    dst.freeQueue[i] = t.freeQueue[head + i]
  dst.freeHead = 0
  copySeqReuse(dst.denseToSlot, t.denseToSlot)

proc validateSnapshot*(s: GenSlotTableSnapshot; seenScratch: var seq[uint8]): GenSlotTableError =
  ## Checks generation, range, slot/dense bijection, and free-queue integrity.
  let nSlots = s.slots.len
  let nDense = s.denseToSlot.len
  if s.freeHead < 0 or s.freeHead > s.freeQueue.len:
    return gseFreeHeadInvalid
  for d in 0 ..< nDense:
    let slotIdx = int(s.denseToSlot[d])
    if slotIdx < 0 or slotIdx >= nSlots: return gseDenseToSlotOutOfRange
  for i in 0 ..< nSlots:
    if s.slots[i].gen == 0'u32: return gseZeroGen
    let d = s.slots[i].denseIdx
    if d < -1'i32 or int(d) >= nDense: return gseDenseIdxOutOfRange
    if d >= 0'i32 and int(s.denseToSlot[int(d)]) != i: return gseBijectionBroken
  for d in 0 ..< nDense:
    let slotIdx = int(s.denseToSlot[d])
    if int(s.slots[slotIdx].denseIdx) != d: return gseBijectionBroken
  seenScratch.setLen(nSlots)
  for i in 0 ..< nSlots: seenScratch[i] = 0'u8
  for k in s.freeHead ..< s.freeQueue.len:
    let slotIdx = int(s.freeQueue[k])
    if slotIdx < 0 or slotIdx >= nSlots: return gseFreeSlotOutOfRange
    if s.slots[slotIdx].denseIdx >= 0'i32: return gseFreeSlotAlive
    if seenScratch[slotIdx] != 0'u8: return gseDuplicateFreeSlot
    seenScratch[slotIdx] = 1'u8
  gseOk

proc restoreSnapshot*(t: var GenSlotTable; s: GenSlotTableSnapshot;
                      seenScratch: var seq[uint8]): GenSlotTableError =
  ## Validates `s` first; on any error `t` is left unchanged.
  let err = validateSnapshot(s, seenScratch)
  if err != gseOk: return err
  t.slots.setLen(s.slots.len)
  for i in 0 ..< s.slots.len:
    t.slots[i] = SlotEntry(gen: s.slots[i].gen, denseIdx: s.slots[i].denseIdx)
  copySeqReuse(t.freeQueue, s.freeQueue)
  t.freeHead = s.freeHead
  copySeqReuse(t.denseToSlot, s.denseToSlot)
  gseOk
