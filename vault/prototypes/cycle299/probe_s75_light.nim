import std/[math, strformat]
import nim_physics
import ../../../tests/slice70_free_surface_gates
proc run[T](mode: int; shape: int; ratio: float64) =
  var m: Metrics70
  var s = make70[T](16, 16, 12, 1.0/16)
  if mode > 0:
    var c = defaultFreeSurfaceConfig[T]()
    c.containToleranceCells = T(0.5)
    c.angularPredictor = mode == 2
    s.w.setEulerianFreeSurface(s.fh, c)
  let c = v[T](0.5, 0.5, 0.45)
  let b = (if shape == 0: s.cube70(c, 0.25, ratio) else: s.sphere70(c, 0.125, ratio))
  s.pool70(0.45)
  var lv, av: array[3, float64]
  for step in 1 .. 180:
    s.step70(m)
    let k = (if step <= 60: 0 elif step <= 120: 1 else: 2)
    lv[k] = max(lv[k], float64(length(s.w.arena.getState(b).linVel)))
    av[k] = max(av[k], float64(length(s.w.arena.getState(b).angVel)))
  let p = s.pos70(b)
  echo &"mode={mode} shape={shape} ratio={ratio} max|v| per 60-step window={lv[0]:.3f},{lv[1]:.3f},{lv[2]:.3f} max|w|={av[0]:.3f},{av[1]:.3f},{av[2]:.3f} final pos=({p.x:.3f},{p.y:.3f},{p.z:.3f})"
for ratio in [0.2, 0.5, 0.8]:
  for mode in 0 .. 2:
    run[float64](mode, 0, ratio)
run[float64](0, 1, 0.2)
run[float64](2, 1, 0.2)
