# Slice 66 Eulerian grid gates run long CFD relaxations (Ghia cavity to steady state,
# Taylor-Green, a 24x48x24 plume, the 54-run sweep). Compile with C optimisation while keeping
# all Nim runtime checks (bounds, overflow, assertions) on, same as the Slice 56/57 suites, and
# with -d:nimAllocStats so the S66-10 zero-allocation gate counts real allocations.
# Root config.nims keeps -ffp-contract=off, so results stay bitwise-identical (Note 007).
switch("opt", "speed")
switch("define", "nimAllocStats")
