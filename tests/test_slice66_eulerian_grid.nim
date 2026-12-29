## Build Slice 66 Verification Suite — core gates S66-1, 2, 4, 5, 7, 9, 10 and config validation (f64 + f32).
## Gate bodies live in tests/slice66_eulerian_gates.nim. Compiled with --opt:speed and -d:nimAllocStats
## (the matching .nims file).
const s66Part = "core"
include ./slice66_eulerian_gates

runSuite[float64]("float64")
runSuite[float32]("float32")
