## Build Slice 68 verification suite — end-to-end world S68-7 (float64).
const s68Part = "world"
include ./slice68_two_way_gates
runWorld[float64]("float64")
