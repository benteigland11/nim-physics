## Build Slice 68 adversarial sweep (float32).
const s68Part = "sweep"
include ./slice68_two_way_gates
runSweep[float32]("float32")
