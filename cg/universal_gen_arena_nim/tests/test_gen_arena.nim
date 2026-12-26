import std/[unittest, random]
import ../src/gen_arena_lib

suite "GenArena":
  test "FIFO slot recycling and stale handle rejection":
    var arena = initGenArena[string](4)
    let h0 = arena.insert("alpha")
    let h1 = arena.insert("beta")
    check arena.len == 2
    check arena.isAlive(h0)
    check arena.get(h0) == "alpha"
    check arena.remove(h0)
    check not arena.isAlive(h0)
    check not arena.remove(h0)
    let h2 = arena.insert("gamma")
    check h2.index == h0.index
    check h2.gen == h0.gen + 1'u32
    check arena.get(h1) == "beta"
    check arena.get(h2) == "gamma"

  test "randomized swap-remove integrity across 500 ops":
    var arena = initGenArena[int](16)
    var rng = initRand(99)
    var live: seq[tuple[h: GenHandle, v: int]] = @[]
    var dead: seq[GenHandle] = @[]
    for step in 1 .. 500:
      if live.len == 0 or (live.len < 40 and rng.rand(1.0) < 0.6):
        let h = arena.insert(step)
        live.add((h, step))
      else:
        let pick = rng.rand(live.len - 1)
        let rem = live[pick]
        live.del(pick)
        check arena.remove(rem.h)
        dead.add(rem.h)
      check arena.len == live.len
      for item in live:
        check arena.isAlive(item.h)
        check arena.get(item.h) == item.v
      for k in 0 ..< min(dead.len, 10):
        check not arena.isAlive(dead[^(k + 1)])

suite "GenSlotTable v1.1.0":
  test "allocSlot, freeSlot, FIFO recycling, swap-remove, handleAt, stale rejection":
    var t = initGenSlotTable(4)
    check t.len == 0
    check not t.isAlive(InvalidGenHandle)
    check t.denseIndex(InvalidGenHandle) == -1'i32
    check not t.freeSlot(InvalidGenHandle).ok

    var payload: seq[int] = @[]
    let a = t.allocSlot(); payload.add(10)
    let b = t.allocSlot(); payload.add(20)
    let c = t.allocSlot(); payload.add(30)
    check a.denseIdx == 0 and b.denseIdx == 1 and c.denseIdx == 2
    check t.len == 3
    check t.handleAt(0) == a.handle
    check t.handleAt(1) == b.handle
    check t.handleAt(2) == c.handle

    # Free first element -> c swaps into dense 0
    let fa = t.freeSlot(a.handle)
    check fa.ok and fa.denseIdx == 0 and fa.lastIdx == 2
    payload[fa.denseIdx] = payload[fa.lastIdx]
    payload.setLen(fa.lastIdx)
    check not t.isAlive(a.handle)
    check t.denseIndex(a.handle) == -1'i32
    check not t.freeSlot(a.handle).ok
    check t.len == 2
    check t.denseIndex(c.handle) == 0'i32
    check t.handleAt(0) == c.handle
    check payload[int(t.denseIndex(c.handle))] == 30

    # Free b -> FIFO queue has [a.index, b.index]
    let fb = t.freeSlot(b.handle)
    check fb.ok and fb.denseIdx == 1 and fb.lastIdx == 1
    payload.setLen(fb.lastIdx)

    # Next two allocs recycle a.index then b.index in FIFO order with incremented gen
    let d = t.allocSlot(); payload.add(40)
    let e = t.allocSlot(); payload.add(50)
    check d.handle.index == a.handle.index
    check d.handle.gen == a.handle.gen + 1'u32
    check e.handle.index == b.handle.index
    check e.handle.gen == b.handle.gen + 1'u32
    check not t.isAlive(a.handle)
    check not t.isAlive(b.handle)
    check t.isAlive(d.handle) and t.isAlive(e.handle)

  test "churn compaction over 200 cycles":
    var t = initGenSlotTable(8)
    var live: seq[GenHandle] = @[]
    for round in 0 ..< 200:
      let s = t.allocSlot()
      live.add(s.handle)
      if live.len > 10:
        let victim = live[0]
        live.delete(0)
        let fr = t.freeSlot(victim)
        check fr.ok
        check not t.isAlive(victim)
    check t.len == live.len
    for i in 0 ..< t.len:
      let h = t.handleAt(i)
      check t.isAlive(h)
      check int(t.denseIndex(h)) == i

suite "GenSlotTable snapshots (v1.2.0)":
  test "FIFO handle replay after restore":
    var t = initGenSlotTable(8)
    var hs: seq[GenHandle] = @[]
    for _ in 0 ..< 8: hs.add(t.allocSlot().handle)
    check t.freeSlot(hs[2]).ok
    check t.freeSlot(hs[5]).ok
    check t.freeSlot(hs[7]).ok
    let recycled = t.allocSlot().handle
    check recycled.index == hs[2].index and recycled.gen == 2'u32
    var snap: GenSlotTableSnapshot
    saveSnapshot(t, snap)
    check snap.freeHead == 0
    let expectA = t.allocSlot().handle
    let expectB = t.allocSlot().handle
    # mutate after snapshot
    for _ in 0 ..< 5: discard t.allocSlot()
    var seen: seq[uint8] = @[]
    check restoreSnapshot(t, snap, seen) == gseOk
    let gotA = t.allocSlot().handle
    let gotB = t.allocSlot().handle
    check gotA == expectA and gotB == expectB
    check expectA.index == hs[5].index

  test "compaction drops consumed free prefix":
    var t = initGenSlotTable(4)
    var hs: seq[GenHandle] = @[]
    for _ in 0 ..< 200: hs.add(t.allocSlot().handle)
    for i in 0 ..< 150: check t.freeSlot(hs[i]).ok
    for _ in 0 ..< 70: discard t.allocSlot()
    var snap: GenSlotTableSnapshot
    saveSnapshot(t, snap)
    check snap.freeHead == 0
    var seen: seq[uint8] = @[]
    check validateSnapshot(snap, seen) == gseOk
    var t2 = initGenSlotTable()
    check restoreSnapshot(t2, snap, seen) == gseOk
    check t2.len == t.len
    for _ in 0 ..< 20:
      check t2.allocSlot().handle == t.allocSlot().handle

  test "8 corruption classes":
    var t = initGenSlotTable(4)
    var hs: seq[GenHandle] = @[]
    for _ in 0 ..< 6: hs.add(t.allocSlot().handle)
    check t.freeSlot(hs[1]).ok
    check t.freeSlot(hs[3]).ok
    var good: GenSlotTableSnapshot
    saveSnapshot(t, good)
    var seen: seq[uint8] = @[]
    check validateSnapshot(good, seen) == gseOk

    var s = good; s.slots[0].gen = 0'u32
    check validateSnapshot(s, seen) == gseZeroGen
    s = good; s.slots[0].denseIdx = 999'i32
    check validateSnapshot(s, seen) == gseDenseIdxOutOfRange
    s = good; s.denseToSlot[0] = 999'u32
    check validateSnapshot(s, seen) == gseDenseToSlotOutOfRange
    s = good
    # swap two dense mappings without updating slots -> bijection broken
    swap(s.denseToSlot[0], s.denseToSlot[1])
    check validateSnapshot(s, seen) == gseBijectionBroken
    s = good; s.freeHead = s.freeQueue.len + 1
    check validateSnapshot(s, seen) == gseFreeHeadInvalid
    s = good; s.freeQueue[0] = 999'u32
    check validateSnapshot(s, seen) == gseFreeSlotOutOfRange
    s = good; s.freeQueue[0] = s.denseToSlot[0]
    check validateSnapshot(s, seen) == gseFreeSlotAlive
    s = good; s.freeQueue[1] = s.freeQueue[0]
    check validateSnapshot(s, seen) == gseDuplicateFreeSlot

    # failed restore leaves table unchanged
    var before: GenSlotTableSnapshot
    saveSnapshot(t, before)
    check restoreSnapshot(t, s, seen) == gseDuplicateFreeSlot
    var after: GenSlotTableSnapshot
    saveSnapshot(t, after)
    check before.slots == after.slots and before.freeQueue == after.freeQueue and
      before.denseToSlot == after.denseToSlot
