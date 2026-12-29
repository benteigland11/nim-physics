## Build Slice 67 verification suite.
const s67Part = "core"
include ./slice67_nonfinite_gates
runCore[float64]("float64")
