import mooring_cable3d_lib

proc checkTangents[T: SomeFloat]() =
  var lt = defaultMoorLineType[T]()
  lt.diameter = T(0.1)
  lt.massPerLen = T(5)
  lt.ea = T(1.0e5)
  let env = defaultMoorEnv[T]()
  for segments in [1, 2, 5]:
    var line = initMoorLine(lt, segments, T(segments), moorVec3(T(0), T(0), T(0)),
                            moorVec3(T(segments), T(0), T(0)), env)
    for k in 0 .. segments:
      var expected = moorVec3(T(0), T(0), T(0))
      if k == 0: expected = line.pos[1] - line.pos[0]
      elif k == segments: expected = line.pos[segments] - line.pos[segments-1]
      else:
        for j in [k-1, k]:
          let a = line.pos[j+1] - line.pos[j]
          let n = moorNorm(a)
          expected = expected + (if n > T(0): a / n else: a)
      updateMoorTangents(line)
      let n = moorNorm(expected)
      let want = if n > T(1e-20): expected / n else: moorVec3(T(0), T(1), T(0))
      doAssert line.tangent[k] == want
    # A collapsed segment retains the original degenerate-segment behavior.
    if segments > 1:
      line.pos[1] = line.pos[0]
      updateMoorTangents(line)
      doAssert line.tangent[0] == moorVec3(T(0), T(1), T(0))

checkTangents[float32]()
checkTangents[float64]()
echo "carried mooring tangents passed"
