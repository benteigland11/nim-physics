## Build Slice 68 verification suite — core gates S68-1, 2, 3, 4, 6, 8, 9, 10 (float64).
const s68Part = "core"
include ./slice68_two_way_gates
runCore[float64]("float64")
