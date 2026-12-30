import std/unittest

block memberA:
  type Item = object
    x: int
  const c = 3
  var value = Item(x: c)
  proc get(): int = value.x
  template twice(a: untyped): untyped = 2 * a
  suite "a":
    test "a1": check twice(get()) == 6

block memberB:
  type Item = object
    y: float
  var value = Item(y: 1.5)
  proc get(): float = value.y
  suite "b":
    test "b1": check get() == 1.5
echo "done"
