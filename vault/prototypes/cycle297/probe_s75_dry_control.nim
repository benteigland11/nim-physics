## Cycle 297 probe (OQ-S75-1c): dry rigid control with no fluid. A 0.25 m cube (31.25 kg) resting on a static box floor.
import std/[math, strformat]
import nim_physics

proc run[T](label: string; floorHe, floorC: Vec3[T]; substeps: int; gap = 0.0; mu = 0.5) =
  var wc = defaultSolverConfig[T]()
  wc.gravity = vec3(T(0), T(0), T(-9.81))
  if substeps > 0: wc.substeps = substeps
  var sc = defaultSleepConfig[T]()
  sc.timeBeforeSleep = T(1e9)
  var w = initWorld[T](wc, sc)
  discard w.createStaticBox(floorHe, floorC, friction = T(mu))
  var bd = defaultBodyDef[T](boxShape[T](vec3(T(0.125), T(0.125), T(0.125))), btDynamic, vec3(T(0.3125), T(0.1875), T(0.125 + gap)))
  bd.mass = T(31.25)
  let b = w.createBody(bd)
  var maxW, maxFd, minUp = 0.0
  minUp = 1.0
  var qprev = w.arena.getSim(b).rot
  for step in 1 .. 120:
    w.step(T(1.0/60.0))
    let q = w.arena.getSim(b).rot
    let dq = abs(float64(q.x*qprev.x + q.y*qprev.y + q.z*qprev.z + q.w*qprev.w))
    qprev = q
    if step >= 31:
      maxW = max(maxW, float64(length(w.arena.getState(b).angVel)))
      maxFd = max(maxFd, 2.0 * arccos(min(1.0, dq)) * 60.0)
      minUp = min(minUp, float64(rotate(q, vec3(T(0), T(0), T(1))).z))
  echo &"T={$T} {label} substeps={(if substeps > 0: $substeps else: \"default \" & $defaultSolverConfig[T]().substeps)} gap={gap} max|w|={maxW:.4f} maxFD={maxFd:.4f} minUpZ={minUp:.7f}"

proc all[T]() =
  let bigHe = vec3(T(0.3125 + 0.75), T(0.1875 + 0.75), T(0.375))
  let bigC = vec3(T(0.3125), T(0.1875), T(-0.375))
  let smallHe = vec3(T(1), T(1), T(0.05))
  let smallC = vec3(T(0.3125), T(0.1875), T(-0.05))
  run[T]("tank-floor box", bigHe, bigC, 1)
  run[T]("thin floor box", smallHe, smallC, 1)
  run[T]("tank-floor box", bigHe, bigC, 0)
  run[T]("tank-floor box", bigHe, bigC, 1, 0.01)
  run[T]("tank-floor box", bigHe, bigC, 4)

all[float64]()
all[float32]()
