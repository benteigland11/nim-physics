# Package
version = "1.0.0"
author = "Widget Author"
description = "Generic 6D Plucker spatial algebra and Featherstone O(n) ABA/RNEA multibody dynamics"
license = "MIT"
srcDir = "src"

# Dependencies
requires "nim >= 2.0.0"

# Tasks
task test, "run tests":
  for f in listFiles("tests"):
    if f.endsWith(".nim"):
      exec "nimble c -r --path:src " & f
