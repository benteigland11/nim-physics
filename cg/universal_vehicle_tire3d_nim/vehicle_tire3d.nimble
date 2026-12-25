# Package
version = "1.0.0"
author = "Widget Author"
description = "Generic 3D Pacejka MF5.2/6.1 tire, implicit wheel-spin relaxation, Bekker-Wong-Reece terramechanics, Ackermann steering & differentials"
license = "MIT"
srcDir = "src"

# Dependencies
requires "nim >= 2.0.0"

# Tasks
task test, "run tests":
  for f in listFiles("tests"):
    if f.endsWith(".nim"):
      exec "nimble c -r --path:src " & f
