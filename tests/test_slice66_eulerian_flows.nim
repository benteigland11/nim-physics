## Build Slice 66 Verification Suite — validation flows S66-3 / 3b Ghia cavity and S66-6 buoyant plume (f64 + f32; f32 Ghia behind -d:slowTests).
## Gate bodies live in tests/slice66_eulerian_gates.nim. Compiled with --opt:speed and -d:nimAllocStats
## (the matching .nims file).
const s66Part = "flows"
include ./slice66_eulerian_gates

runSuite[float64]("float64")
runSuite[float32]("float32")
