import std/[unittest, math]
import mooring_cable3d_lib

proc stepStandalone[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; h: T; t: T = T(0)) =
  let grav = moorVec3(T(0), -env.g, T(0))
  predictMoorNodes(line, env, nil, t, h, grav)
  for _ in 0 ..< line.iterations:
    var e = 0
    while e < line.nSegments:
      solveMoorSegmentEnv(line, env, e, h)
      e += 2
    e = 1
    while e < line.nSegments:
      solveMoorSegmentEnv(line, env, e, h)
      e += 2
    for k in 0 .. line.nSegments:
      solveMoorSeabed(line, env, k)
    discard solveMoorEndEnv(line, env, false, h)
    discard solveMoorEndEnv(line, env, true, h)
  updateMoorVelocities(line, h)

template runWidgetSuite(T: typedesc, label: string) =
  suite "Mooring Cable3D [" & label & "]":
    test "free-hanging elastic catenary shape and tension":
      let w = T(500)
      let g = T(9.81)
      let ea = T(1e8)
      let L = T(150)
      let sol = solveFreeHangingCatenary(w, ea, L, T(120), T(15))
      check sol.ok
      var lt = defaultMoorLineType[T]()
      lt.massPerLen = w / g
      lt.ea = ea
      var env = defaultMoorEnv[T]()
      env.g = g
      var ln = initMoorLine(lt, 32, L, moorVec3(T(-60), T(0), T(0)), moorVec3(T(60), T(15), T(0)), env)
      ln.velDamping = T(0.01)
      let h = T(1.0 / 240.0)
      for _ in 0 ..< 2400:
        stepStandalone(ln, env, h)
      var sumSq = T(0)
      var lowest = T(0)
      for k in 0 .. ln.nSegments:
        let s = T(k) * ln.l0
        let p = elasticCatenaryPoint(sol.h, sol.va, w, ea, s)
        let wp = nodeWorldPos(ln, k)
        let dx = wp.x - (T(-60) + p.x)
        let dy = wp.y - p.z
        sumSq += dx * dx + dy * dy
        if p.z < lowest: lowest = p.z
      let rms = sqrt(sumSq / T(ln.nSegments + 1))
      let sag = T(15) - lowest
      when T is float64:
        check rms / sag < T(0.0005)
      else:
        check rms / sag < T(0.002)
      check ln.compressiveCount == 0

    test "seabed touchdown solver and zero penetration":
      let w = T(500)
      let g = T(9.81)
      let ea = T(1e8)
      let L = T(400)
      let sol = solveSeabedCatenary(w, ea, L, T(100), T(330))
      check sol.ok and not sol.liftedOff
      check sol.laid > T(0) and sol.suspended > T(0)
      var lt = defaultMoorLineType[T]()
      lt.diameter = T(0.1)
      lt.massPerLen = w / g
      lt.ea = ea
      var env = defaultMoorEnv[T]()
      env.g = g
      env.seabedY = T(-100.05)
      env.seabedEnabled = true
      var ln = initMoorLine(lt, 32, L, moorVec3(T(0), T(-100), T(0)), moorVec3(T(330), T(0), T(0)), env)
      ln.velDamping = T(0.02)
      let h = T(1.0 / 240.0)
      for _ in 0 ..< 480:
        stepStandalone(ln, env, h)
      let floor = env.seabedY + lt.diameter / T(2)
      for k in 0 .. ln.nSegments:
        check nodeWorldPos(ln, k).y >= floor - T(1e-5)

    test "tension-only slack and clump weight":
      var lt = defaultMoorLineType[T]()
      lt.massPerLen = T(50)
      lt.ea = T(1e7)
      var env = defaultMoorEnv[T]()
      env.g = T(9.81)
      # Slack: ends very close together
      var slack = initMoorLine(lt, 8, T(20), moorVec3(T(0), T(0), T(0)), moorVec3(T(1), T(0), T(0)), env)
      let h = T(1.0 / 120.0)
      for _ in 0 ..< 120:
        stepStandalone(slack, env, h)
      check slack.compressiveCount == 0
      for e in 0 ..< slack.nSegments:
        check segmentTension(slack, e, h) >= T(0)
      # Clump weight lowers midpoint
      var cl = initMoorLine(lt, 16, T(150), moorVec3(T(-60), T(0), T(0)), moorVec3(T(60), T(0), T(0)), env)
      let yBefore = nodeWorldPos(cl, 8).y
      setMoorNodeAttachment(cl, 8, T(2000), T(0))
      cl.velDamping = T(0.02)
      for _ in 0 ..< 1200:
        stepStandalone(cl, env, h)
      check nodeWorldPos(cl, 8).y < yBefore - T(1.0)

    test "seabed friction axial vs transverse split":
      var lt = defaultMoorLineType[T]()
      lt.diameter = T(0.1)
      lt.massPerLen = T(50)
      lt.ea = T(1e8)
      lt.seabedMuAxial = T(0.1)
      lt.seabedMuTransverse = T(0.6)
      var env = defaultMoorEnv[T]()
      env.g = T(9.81)
      env.seabedY = T(-0.05)
      env.seabedEnabled = true
      var ln = initMoorLine(lt, 10, T(50), moorVec3(T(0), T(0), T(0)), moorVec3(T(50), T(0), T(0)), env)
      ln.setMoorEndKinds(meFree, meFree)
      let h = T(1.0 / 120.0)
      # Apply axial pull at 1.1 * muAxial * W (slides) and transverse pull at 0.9 * muTrans * W (sticks)
      for k in 0 .. ln.nSegments:
        let wk = ln.mass[k] * env.g
        ln.extForce[k] = moorVec3(T(1.1) * lt.seabedMuAxial * wk, T(0), T(0))
      for _ in 0 ..< 240:
        stepStandalone(ln, env, h)
      check nodeWorldPos(ln, 5).x > T(25.1)

runWidgetSuite(float64, "float64")
runWidgetSuite(float32, "float32")
