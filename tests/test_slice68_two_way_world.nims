# Slice 68 two-way coupling gates: C optimisation with all Nim runtime checks on, and
# -d:nimAllocStats so the S68-10 zero-allocation gate counts real allocations (as Slice 66/67).
switch("opt", "speed")
switch("define", "nimAllocStats")
