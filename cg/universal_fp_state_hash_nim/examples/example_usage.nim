import std/strformat
import ../src/fp_state_hash_lib

var hasher = initFpStateHasher()
hasher.updateFloats([1.0'f64, -0.0'f64, 3.141592653589793'f64])
echo &"Digest: 0x{hasher.finish():016x}"
