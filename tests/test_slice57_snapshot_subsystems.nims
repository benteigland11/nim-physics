# Slice 57 snapshot gates step the ocean scene (4 mooring lines, JONSWAP sea,
# Cosserat rods) through many configurations (S57-1 x stepParallel threads, S57-4
# corruption sweep, S57-A grid). Compile with C optimisation while keeping all Nim
# runtime checks (bounds, overflow, assertions) on, same as the Slice 56 suite.
# Root config.nims keeps -ffp-contract=off, so results stay bitwise-identical (Note 007).
switch("opt", "speed")
