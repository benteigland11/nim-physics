# Root Nim configuration for nim-physics.
# Disable FMA contraction on GCC/Clang so Debug, Release, Danger, and -march=native
# produce bitwise-identical floating-point results (Note 007).
when defined(gcc) or defined(clang):
  switch("passC", "-ffp-contract=off")

switch("path", "src")
switch("path", ".")
