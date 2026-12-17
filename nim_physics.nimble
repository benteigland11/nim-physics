# Package

version       = "0.1.0"
author        = "Ben Teigland (via Grok Bot)"
description   = "Autonomous general-purpose 3D physics engine in Nim"
license       = "MIT"
srcDir        = "src"

# Dependencies

requires "nim >= 2.0.0"

# Tasks

import std/[algorithm, strutils]

task test, "Run all unit and physics invariant tests":
  mkDir("build/tests")
  var files = listFiles("tests")
  files.sort()
  var ran = 0
  for path in files:
    let fileName = path.split({'/', '\\'})[^1]
    if fileName.startsWith("test_") and fileName.endsWith(".nim"):
      let binName = "build/tests/" & fileName[0 .. ^5]
      echo "=== Running " & path & " ==="
      exec "nim c -r --hints:off --path:src -o:" & binName & " " & path
      inc ran
  if ran == 0:
    echo "No tests/test_*.nim files found!"
    quit(1)
