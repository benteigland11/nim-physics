## Build Slice 68 adversarial sweep (float64; float32 in test_slice68_two_way_sweep32).
const s68Part = "sweep"
include ./slice68_two_way_gates
runSweep[float64]("float64")
