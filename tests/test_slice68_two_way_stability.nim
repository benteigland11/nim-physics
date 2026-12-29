## Build Slice 68 verification suite — stability matrix S68-5 (float64).
const s68Part = "stability"
include ./slice68_two_way_gates
runStability[float64]("float64")
