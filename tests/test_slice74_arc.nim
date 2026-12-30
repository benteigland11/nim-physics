## Build Slice 74 (Note 295): S74-14 determinism under ARC.
## The digests below cover all 120 frames and are also reproduced by the ORC runtime tests.
import std/[math, strformat, random, os, strutils]
import nim_physics
import ../examples/tendon_crane
import ./slice74_common
import std/unittest
import cg/universal_binary_codec_nim/src/binary_codec_lib as cgCodec74
import ./slice71_world_trace
include ./slice74_mechanics_more
include ./slice74_dynamics_gates
include ./slice74_runtime_gates


proc digest74(h: seq[uint64]): uint64 =
  result = 14695981039346656037'u64
  for x in h:
    result = (result xor x) * 1099511628211'u64

proc arcCheck[T: SomeFloat](): Report =
  var r: Report
  let team = runMixedReference[T](true, r)
  let island = runMixedReference[T](false, r)
  for mode in 0 .. 6:
    let got = runMixed[T](mode, r)
    let expected = if mode in [4, 5]: island else: team
    r.expect(got == expected, "S74-14 ARC mode mismatch " & $mode)
  let expectedTeam = when T is float32: 11572247882927748206'u64 else: 12617712665616875100'u64
  let expectedIsland = when T is float32: 5838245342180624258'u64 else: 13825822044490903440'u64
  r.expect(digest74(team) == expectedTeam, "S74-14 team trajectory differs from ORC reference")
  r.expect(digest74(island) == expectedIsland, "S74-14 island trajectory differs from ORC reference")
  const mm = when defined(gcArc): "ARC" elif defined(gcOrc): "ORC" else: "other"
  r.expect(mm == "ARC", "S74-14 expected ARC build, got " & mm)
  echo "  [S74-14 ", $T, "] memory manager=", mm, ", team digest=", digest74(team), ", island digest=", digest74(island)
  result = r

suite "Slice 74 tendon ARC determinism":
  test "S74-14 float64 ARC":
    let r = arcCheck[float64]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0
  test "S74-14 float32 ARC":
    let r = arcCheck[float32]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0
