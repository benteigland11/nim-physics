import std/[unittest, json, strutils]
import parallel_test_runner_lib

proc rejects(text: string): bool =
  try:
    discard parseBinaryMetadata(text, "test_a")
    false
  except CatchableError:
    true

suite "verified binary reuse":
  test "streaming SHA-256 across chunk boundaries":
    check sha256Hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    for length in [0, 1, 55, 56, 63, 64, 65, 127, 128, 129, 1024]:
      var data = ""
      for i in 0 ..< length: data.add char(i mod 251)
      for chunk in [1, 7, 64, 100]:
        var s = initSha256()
        var i = 0
        while i < data.len:
          let n = min(chunk, data.len - i)
          s.updateSha256(data[i ..< i + n])
          i += n
        check s.finishSha256() == sha256Hex(data)
    var finished = initSha256()
    discard finished.finishSha256()
    expect ValueError:
      finished.updateSha256("x")

  test "dependency messages preserve other diagnostics":
    let output = "Hint: > (toplevel): import: /p/t.nim [Processing]\n" &
      "Hint: >> t: import: /p/leaf.nim [Processing]\n" &
      "Hint: > t: include: /p/inc.nim [Processing]\n" &
      "Hint: > t: import: /p/leaf.nim [Processing]\n" &
      "Hint: (nims) configuration\n/p/t.nim(1, 1) Warning: something\n"
    let p = splitProcessingOutput(output)
    check p.valid
    check p.paths == @["/p/inc.nim", "/p/leaf.nim", "/p/t.nim"]
    check p.cleaned == "Hint: (nims) configuration\n/p/t.nim(1, 1) Warning: something\n"
    check not splitProcessingOutput("").valid
    let unknown = splitProcessingOutput("Hint: unexpected [Processing]\n")
    check not unknown.valid
    check unknown.cleaned == "Hint: unexpected [Processing]\n"

  test "keys, metadata and decisions":
    let a = compileInputKey([(name: "a", fields: @["x", "y"]), (name: "b", fields: newSeq[string]())])
    let b = compileInputKey([(name: "a", fields: @["x"]), (name: "b", fields: @["y"])])
    check a.startsWith("s71-v1:")
    check a != b
    let m = BinaryMetadata(test: "test_a", compileKey: "global", binaryKey: a,
      mode: dmExact, dependencies: @["/p/test_a.nim"], binarySha256: sha256Hex("bin"),
      binarySize: 3, compileLogSha256: sha256Hex(""))
    let encoded = encodeBinaryMetadata(m)
    check parseBinaryMetadata(encoded, "test_a") == m
    check rejects("{")
    check rejects("{\"extra\":1," & encoded.strip[1 .. ^1])
    check rejects("{\"state\":\"complete\"," & encoded.strip[1 .. ^1])
    let j = parseJson(encoded)
    j["dependencies"] = newJArray()
    check rejects($j)

    check decideBinaryReuse(true, true, true, true, true, true, false) == rdHit
    check decideBinaryReuse(false, false, false, false, false, false, false) == rdMissing
    check decideBinaryReuse(true, false, true, true, true, true, false) == rdInvalid
    check decideBinaryReuse(true, true, false, true, true, true, false) == rdInputsChanged
    check decideBinaryReuse(true, true, true, false, true, true, false) == rdBinaryChanged
    check decideBinaryReuse(true, true, true, true, false, true, false) == rdLogChanged
    check decideBinaryReuse(true, true, true, true, true, false, false) == rdBinaryChanged
    check decideBinaryReuse(true, true, true, true, true, true, true) == rdForced

  test "compile-time input analysis":
    check analyzeSource("# staticRead(\"ignored\")\nlet x = readFile(\"runtime\")\n").safety == csExact
    check analyzeSource("const x = staticRead(\"data.txt\")\n").safety == csGlobal
    check analyzeSource("let x = static_exec(\"date\")\n").safety == csUncached
    check analyzeSource("const x = getEnv(\"X\")\n").safety == csUncached
    check analyzeSource("proc f(): string = readFile(\"x\")\nconst y = f()\n").safety == csUncached
    check analyzeSource("proc f() {.header: \"<math.h>\".}\n").safety == csExact
    check analyzeSource("proc f() {.header: \"local.h\".}\n").safety == csUncached
    # literal C compile inputs stay exact and are reported for dependency hashing; computed ones do not
    let lit = analyzeSource("{.compile(\"c/a.c\", \"-O2 -fno-builtin\").}\n{.compile: \"b.c\".}\n")
    check lit.safety == csExact
    check lit.cInputs == @["c/a.c", "b.c"]
    check analyzeSource("const d = \"c\"\n{.compile(d & \"/a.c\").}\n").safety == csUncached
    check analyzeSource("{.compile: \"../outside.c\".}\n").safety == csUncached
    check analyzeSource("{.compile: \"/abs/a.c\".}\n").safety == csUncached
    check analyzeSource("{.link: \"x.o\".}\n").safety == csUncached
    check analyzeConfig("switch(\"define\", \"abc\")\n", "nims") == ""
    check analyzeConfig("switch(\"path\", \"elsewhere\")\n", "nims").len > 0
    check not cacheableFlag("path", "elsewhere")
    check cacheableFlag("d", "abc")

  test "budget classes and source changes":
    let b = parseTimeBudget("# schema=1\n@target_s\t600\n@limit_s\t660\n@baseline_wall_s\tnone\n")
    check selectSuiteBudget(b, "W", 550, 600, 1800, 2100).targetS == 550
    check selectSuiteBudget(b, "C", 550, 600, 1800, 2100).limitS == 2100
    check selectSuiteBudget(b, "F", 550, 600, 1800, 2100).limitS == 660
    expect ValueError:
      discard selectSuiteBudget(b, "unknown", 550, 600, 1800, 2100)
    check classifyBudgetRun(0, 3, 3) == "W"
    check classifyBudgetRun(0, 3, 2) == "F"
    check classifyBudgetRun(2, 3, 0) == "C"
    check classifySourceChange(3, 0, 0) == "unchanged"
    check classifySourceChange(3, 0, 1) == "partial"
    check classifySourceChange(3, 0, 2) == "broad"
    check classifySourceChange(3, 2, 0) == "unavailable"
