
import ../src/parallel_test_runner_lib
import ../src/parallel_test_groups

doAssert fastSha256Hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
var data = ""
for i in 0 ..< 1000: data.add char(i mod 256)
doAssert fastSha256Hex(data) == sha256Hex(data)
doAssert fastSha256Hex(data, true) == sha256Hex(data)
let h = newFastSha256()
updateFastSha256(h, unsafeAddr data[0], 500)
updateFastSha256(h, unsafeAddr data[500], 500)
doAssert finishFastSha256(h) == sha256Hex(data)
doAssert sha256Backend() in ["openssl", "pure"]

let manifest = parseCompileGroups(
  """{"schema":1,"groups":[{"id":"pair","members":["test_a","test_b","test_c"]}]}""",
  ["test_a", "test_b", "test_c"])
let full = partitionCompileGroups(manifest, ["test_c", "test_b", "test_a"])
doAssert full.len == 1 and full[0].id == "pair" and not full[0].subset
let part = partitionCompileGroups(manifest, ["test_c", "test_a"])
doAssert part.len == 1 and part[0].subset and part[0].members == @["test_a", "test_c"]
doAssert partitionCompileGroups(manifest, ["test_a"]).len == 0
var rejected = false
try:
  discard parseCompileGroups(
    """{"schema":1,"groups":[{"id":"x","members":["test_a","test_a"]}]}""",
    ["test_a"])
except ValueError: rejected = true
doAssert rejected

let a = digestGroups([(name: "identity", fields: @["a"]), (name: "arguments", fields: @["x"])])
let b = digestGroups([(name: "identity", fields: @["b"]), (name: "arguments", fields: @["x"])])
doAssert explainReuse(a, a).kind == "hit"
doAssert explainReuse(a, b).groups == @["identity"]
echo "fast hashing, group planning and diagnostics passed"
