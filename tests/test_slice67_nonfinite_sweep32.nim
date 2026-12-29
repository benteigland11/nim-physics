## Build Slice 67 verification suite — S67-4 adversarial sweep, float32.
const s67Part = "sweep"
include ./slice67_nonfinite_gates
runSweep[float32]("float32")
