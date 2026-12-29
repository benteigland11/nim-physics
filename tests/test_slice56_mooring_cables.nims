# Slice 56 mooring tests run long quasi-static relaxations (S56-1/5/8). Compile this
# test with C optimisation while keeping all Nim runtime checks (bounds, overflow,
# assertions) enabled, so `nimble test` stays within a wake's time budget.
# Root config.nims keeps -ffp-contract=off, so results stay bitwise-identical (Note 007).
switch("opt", "speed")
