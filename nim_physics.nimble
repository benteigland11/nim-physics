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

task bench, "Run reproducible benchmark suite (-d:release --mm:arc, no nimAllocStats)":
  mkDir("build/benchmarks")
  exec "nim c -r -d:release --mm:arc --hints:off --path:src -o:build/benchmarks/bench_suite benchmarks/bench_suite.nim --validate-hashes"

task bench_allocs, "Run steady-state allocation audit (-d:release -d:nimAllocStats --mm:arc)":
  mkDir("build/benchmarks")
  exec "nim c -r -d:release -d:nimAllocStats --mm:arc --hints:off --path:src -o:build/benchmarks/bench_suite_allocs benchmarks/bench_suite.nim --alloc-audit --warmup=10 --frames=20 --validate-hashes"
