import std/[algorithm, unittest]
import ../src/radix_sort64_lib

type
  KeyedRecord = object
    key: uint64
    seqId: int

func recordKey(r: KeyedRecord): uint64 {.nimcall, gcsafe.} =
  r.key

func splitMix64(state: var uint64): uint64 =
  state += 0x9E3779B97F4A7C15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xBF58476D1CE4E5B9'u64
  z = (z xor (z shr 27)) * 0x94D049BB133111EB'u64
  z xor (z shr 31)

suite "universal-radix-sort64-nim":
  test "edge cases: empty, single, constant, already sorted, reverse":
    var scratch: seq[uint64]
    var emptyKeys: seq[uint64] = @[]
    radixSortU64(emptyKeys, scratch)
    check emptyKeys.len == 0

    var one = @[42'u64]
    radixSortU64(one, scratch)
    check one == @[42'u64]

    var constant = @[0xDEADBEEF12345678'u64, 0xDEADBEEF12345678'u64, 0xDEADBEEF12345678'u64]
    radixSortU64(constant, scratch)
    check constant == @[0xDEADBEEF12345678'u64, 0xDEADBEEF12345678'u64, 0xDEADBEEF12345678'u64]

    var rev = @[high(uint64), 1'u64 shl 63, 1'u64 shl 32, 256'u64, 255'u64, 1'u64, 0'u64]
    var expected = rev
    expected.sort()
    radixSortU64(rev, scratch)
    check rev == expected

  test "random full-64-bit keys match std/algorithm.sort":
    var rng = 0x123456789ABCDEF0'u64
    var scratch: seq[uint64]
    for n in [2, 17, 100, 1024, 10_000]:
      var keys = newSeq[uint64](n)
      for i in 0 ..< n:
        keys[i] = splitMix64(rng)
      var expected = keys
      expected.sort()
      radixSortU64(keys, scratch)
      check keys == expected

  test "clustered keys exercise constant-byte skip (odd and even active passes)":
    var rng = 0xCAFEBABE'u64
    var scratch: seq[uint64]
    # Only byte 0 active (1 pass -> odd copy-back)
    var b1 = newSeq[uint64](500)
    for i in 0 ..< b1.len:
      b1[i] = 0xAA00_BB00_CC00_DD00'u64 or (splitMix64(rng) and 0xFF'u64)
    var exp1 = b1
    exp1.sort()
    radixSortU64(b1, scratch)
    check b1 == exp1

    # Bytes 0 and 4 active (2 passes -> even)
    var b2 = newSeq[uint64](500)
    for i in 0 ..< b2.len:
      let lo = splitMix64(rng) and 0xFF'u64
      let hi = (splitMix64(rng) and 0xFF'u64) shl 32
      b2[i] = hi or lo
    var exp2 = b2
    exp2.sort()
    radixSortU64(b2, scratch)
    check b2 == exp2

  test "radixSortByKey is strictly stable on duplicate keys":
    var rng = 0x99887766'u64
    var items = newSeq[KeyedRecord](2000)
    for i in 0 ..< items.len:
      # Only 16 distinct keys so duplicates are plentiful
      items[i] = KeyedRecord(key: (splitMix64(rng) and 0x0F'u64) shl 16, seqId: i)
    var scratch: seq[KeyedRecord]
    radixSortByKey(items, scratch, recordKey)
    for i in 1 ..< items.len:
      check items[i - 1].key <= items[i].key
      if items[i - 1].key == items[i].key:
        check items[i - 1].seqId < items[i].seqId

  test "scratch buffer reuse across varying lengths":
    var scratch: seq[uint64]
    var a = @[5'u64, 3, 1, 4, 2]
    radixSortU64(a, scratch)
    check a == @[1'u64, 2, 3, 4, 5]
    let capAfterFirst = scratch.len
    var b = @[9'u64, 7, 8]
    radixSortU64(b, scratch)
    check b == @[7'u64, 8, 9]
    check scratch.len == capAfterFirst
