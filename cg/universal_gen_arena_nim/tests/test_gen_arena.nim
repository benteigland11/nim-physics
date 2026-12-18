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
