# Package
version       = "1.0.0"
author        = "Cartograph Widget Author"
description   = "Generic 3D MLS-MPM elastoplasticity solver and exact signed 3x3 SVD"
license       = "MIT"
srcDir        = "src"

# Dependencies
requires "nim >= 2.0.0"

# Tasks
task test, "run tests":
  for f in listFiles("tests"):
    if f.endsWith(".nim"):
      exec "nimble c -r --path:src " & f
