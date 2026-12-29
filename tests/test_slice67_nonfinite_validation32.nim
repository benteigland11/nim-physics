## Build Slice 67 verification suite — float32.
## The core file is split by precision to stay within the 120 s per-file budget.
const s67Part = "core"
include ./slice67_nonfinite_gates
runCore[float32]("float32")
