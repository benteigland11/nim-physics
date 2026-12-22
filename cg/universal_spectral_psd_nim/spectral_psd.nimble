# Package
version = "1.0.0"
author = "Cartograph Widget Author"
description = "IEC 61260-1 / ISO 18405 broadband spectral PSD & zero-alloc radix-2 FFT"
license = "MIT"
srcDir = "src"

# Dependencies
requires "nim >= 2.0.0"

# Tasks
task test, "run tests":
  for f in listFiles("tests"):
    if f.endsWith(".nim"):
      exec "nimble c -r --path:src " & f
