## Build Slice 67 verification suite — S67-4 adversarial sweep, float64.
const s67Part = "sweep"
include ./slice67_nonfinite_gates
runSweep[float64]("float64")
