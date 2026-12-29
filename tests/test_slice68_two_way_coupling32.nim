## Build Slice 68 verification suite — core gates (float32); split by precision for the 120 s budget.
const s68Part = "core"
include ./slice68_two_way_gates
runCore[float32]("float32")
