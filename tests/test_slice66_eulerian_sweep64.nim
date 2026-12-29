## Build Slice 66 Verification Suite — S66-8 adversarial sweep, float64.
## Gate bodies live in tests/slice66_eulerian_gates.nim. Compiled with --opt:speed and -d:nimAllocStats
## (the matching .nims file).
const s66Part = "sweep"
include ./slice66_eulerian_gates

runSuite[float64]("float64")
