when defined(gcc) or defined(clang):
  switch("passC", "-ffp-contract=off")
switch("define", "nimAllocStats")
