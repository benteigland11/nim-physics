## Cycle 291 probe: is the Slice 71 free_4x5x3 trace serial == parallel1 == parallel4 == tryStep after Slice 73?
import nim_physics
import ../../../tests/slice71_world_trace

proc run(label: string; threads: int; tx: bool; clamp, legacy: bool) =
  var s = makeFluid[float64]("free", 4, 5, 3)
  if clamp or legacy:
    var c = s.w.eulerian(s.fh).freeSurface.config
    if clamp: c.wallMode = fwClampOnly
    c.legacySweptScaling = legacy
    s.w.eulerian(s.fh).freeSurface.config = c
  for l in s.runScene(threads, transactional = tx): echo label, " clamp=", clamp, " legacy=", legacy, " ", l

for (clamp, legacy) in [(false, false), (true, false), (true, true)]:
  run("serial", 0, false, clamp, legacy)
  run("p1", 1, false, clamp, legacy)
  run("p4", 4, false, clamp, legacy)
  run("try", 0, true, clamp, legacy)
