import std/unittest
import pair_events_lib

type
  ItemPayload = object
    weight: float64
    count: int

proc mergeItemPayload(dst: var ItemPayload; src: ItemPayload) {.nimcall, gcsafe.} =
  dst.weight += src.weight
  dst.count += src.count

proc keepEvenKey(key: PairKey128; ctx: pointer): bool {.nimcall, gcsafe.} =
  (ctx != nil) and ((key.a and 1'u64) == 0'u64)

suite "universal-pair-events-nim":
  test "canonical key construction and ordering":
    let k1 = makeCanonicalPairKey(10'u64, 3'u64)
    let k2 = makeCanonicalPairKey(3'u64, 10'u64)
    check k1 == k2
    check k1.a == 3'u64 and k1.b == 10'u64
    check pairKeyLess(makeCanonicalPairKey(1'u64, 5'u64), makeCanonicalPairKey(2'u64, 3'u64))
    check pairKeyLess(makeCanonicalPairKey(2'u64, 3'u64), makeCanonicalPairKey(2'u64, 4'u64))
    check not pairKeyLess(k1, k2)

  test "begin, persist, end lifecycle and duplicate merging":
    var tracker = initPairEventTracker[ItemPayload](16)
    let kA = makeCanonicalPairKey(1'u64, 2'u64)
    let kB = makeCanonicalPairKey(2'u64, 5'u64)
    let kC = makeCanonicalPairKey(3'u64, 4'u64)

    # Frame 1: kB (twice) and kA -> begin(kA, kB) in canonical order
    tracker.beginFrame()
    tracker.addPair(kB, ItemPayload(weight: 1.5, count: 1))
    tracker.addPair(kA, ItemPayload(weight: 2.0, count: 1))
    tracker.addPair(kB, ItemPayload(weight: 0.5, count: 2))
    tracker.finishFrame(mergeItemPayload)

    check tracker.frameEvents.beginEvents.len == 2
    check tracker.frameEvents.persistEvents.len == 0
    check tracker.frameEvents.endEvents.len == 0
    check tracker.frameEvents.beginEvents[0].key == kA
    check tracker.frameEvents.beginEvents[1].key == kB
    check tracker.frameEvents.beginEvents[1].payload.weight == 2.0
    check tracker.frameEvents.beginEvents[1].payload.count == 3
    check tracker.activePairs.len == 2

    # Frame 2: kB persists, kA ends, kC begins
    tracker.beginFrame()
    tracker.addPair(kC, ItemPayload(weight: 4.0, count: 1))
    tracker.addPair(kB, ItemPayload(weight: 3.0, count: 1))
    tracker.finishFrame(mergeItemPayload)

    check tracker.frameEvents.beginEvents.len == 1
    check tracker.frameEvents.beginEvents[0].key == kC
    check tracker.frameEvents.persistEvents.len == 1
    check tracker.frameEvents.persistEvents[0].key == kB
    check tracker.frameEvents.endEvents.len == 1
    check tracker.frameEvents.endEvents[0].key == kA
    check tracker.activePairs.len == 2
    check tracker.activePairs[0].key == kB
    check tracker.activePairs[1].key == kC

  test "retained pair callback prevents spurious end and begin":
    var tracker = initPairEventTracker[ItemPayload](8)
    let kEven = makeCanonicalPairKey(2'u64, 9'u64)
    let kOdd = makeCanonicalPairKey(1'u64, 9'u64)
    var retainEnabled = true

    tracker.beginFrame()
    tracker.addPair(kEven, ItemPayload(weight: 1.0, count: 1))
    tracker.addPair(kOdd, ItemPayload(weight: 1.0, count: 1))
    tracker.finishFrame(mergeItemPayload, keepEvenKey, addr retainEnabled)
    check tracker.frameEvents.beginEvents.len == 2

    # Frame 2: neither reported; kEven retained, kOdd ends
    tracker.beginFrame()
    tracker.finishFrame(mergeItemPayload, keepEvenKey, addr retainEnabled)
    check tracker.frameEvents.beginEvents.len == 0
    check tracker.frameEvents.persistEvents.len == 0
    check tracker.frameEvents.endEvents.len == 1
    check tracker.frameEvents.endEvents[0].key == kOdd
    check tracker.activePairs.len == 1
    check tracker.activePairs[0].key == kEven

    # Frame 3: kEven wakes up -> persists without spurious begin
    tracker.beginFrame()
    tracker.addPair(kEven, ItemPayload(weight: 2.0, count: 1))
    tracker.finishFrame(mergeItemPayload, keepEvenKey, addr retainEnabled)
    check tracker.frameEvents.beginEvents.len == 0
    check tracker.frameEvents.persistEvents.len == 1
    check tracker.frameEvents.persistEvents[0].key == kEven
    check tracker.frameEvents.endEvents.len == 0

    # Frame 4: retain disabled & not reported -> kEven ends
    retainEnabled = false
    let disabledCtx: pointer = if retainEnabled: addr retainEnabled else: nil
    tracker.beginFrame()
    tracker.finishFrame(mergeItemPayload, keepEvenKey, disabledCtx)
    check tracker.frameEvents.endEvents.len == 1
    check tracker.frameEvents.endEvents[0].key == kEven
    check tracker.activePairs.len == 0

  test "hybrid in-place sort across sizes 0, 1, 32, 33, 512":
    for n in [0, 1, 2, 31, 32, 33, 64, 512]:
      var tracker = initPairEventTracker[ItemPayload](n)
      tracker.beginFrame()
      var state = 0x1234_5678_9abc_def0'u64 + uint64(n)
      for i in 0 ..< n:
        state = state * 6364136223846793005'u64 + 1442695040888963407'u64
        let a = state mod 500'u64
        let b = (state shr 16) mod 500'u64
        tracker.addPair(makeCanonicalPairKey(a, b), ItemPayload(weight: 1.0, count: 1))
      tracker.finishFrame(mergeItemPayload)
      let act = tracker.activePairs
      for i in 1 ..< act.len:
        check pairKeyLess(act[i - 1].key, act[i].key)
      tracker.clearAll()
      check tracker.activePairs.len == 0
