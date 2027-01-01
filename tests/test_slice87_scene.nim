## Build Slice 87: compressed 12 s precision-positioning scene smoke test.
## The full 190 s proof is examples/crawler_precision_positioning.nim.
import std/unittest
import ../examples/crawler_precision_positioning

suite "Build Slice 87 precision positioning scene":
  test "compressed scene float64":
    check smokePositioning[float64]()
  test "compressed scene float32":
    check smokePositioning[float32]()
