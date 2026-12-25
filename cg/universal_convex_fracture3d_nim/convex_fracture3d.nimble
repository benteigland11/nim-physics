# Package
version = "1.0.0"
author = "Widget Author"
description = "Generic 3D convex polyhedron half-space clipping, bounded Voronoi fracture, Griffith energy, and zero-momentum blast projection"
license = "MIT"
srcDir = "src"

# Dependencies
requires "nim >= 2.0.0"

# Tasks
task test, "run tests":
  for f in listFiles("tests"):
    if f.endsWith(".nim"):
      exec "nimble c -r --path:src " & f
