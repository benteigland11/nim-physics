import radix_sort64_lib

type
  Item = object
    priority: uint64
    label: string

func itemKey(it: Item): uint64 {.nimcall, gcsafe.} =
  it.priority

var keys = @[300'u64, 12'u64, 999999'u64, 12'u64, 42'u64]
var keyScratch: seq[uint64]
radixSortU64(keys, keyScratch)
echo "Sorted uint64 keys: ", keys

var items = @[
  Item(priority: 20'u64, label: "second-a"),
  Item(priority: 10'u64, label: "first"),
  Item(priority: 20'u64, label: "second-b"),
  Item(priority: 5'u64, label: "zeroth"),
]
var itemScratch: seq[Item]
radixSortByKey(items, itemScratch, itemKey)
for it in items:
  echo it.priority, ": ", it.label
