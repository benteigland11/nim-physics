## Cycle 339: classify the low-belt-speed yaw-rate ripple found by S85-6.
## nim c -r -d:release --threads:on vault/prototypes/cycle339_lowspeed_ripple_probe.nim
import std/[math, strformat]
import nim_physics
import ../../tests/slice85_common

proc probe(belt, mu: float; pitchDiv = 20) =
  let g = RefGeom(mass: 11000, L: 2.67, gauge: 2.2, width: 0.38, mu: mu, K: 0.025)
  var w = engineWorld[float64](g, true, sandyLoamSoil[float64]())
  let h = 1.0 / 240.0
  for i in 0 ..< 240: w.step(h)
  w.setTrackedControls(0'i32, TrackedControls[float64](speedLeft: -belt, speedRight: belt))
  let secs = max(20.0, 1.5 * g.L / belt + 6.0)
  let total = int(secs * 240)
  var ys: seq[float]
  for i in 0 ..< total:
    w.step(h)
    if i >= total - 240 * 10: ys.add float(w.trackedState(0).yawRate)
  var m = 0.0
  for y in ys: m += y
  m /= float(ys.len)
  var crossings = 0
  var mn = Inf
  var mx = -Inf
  for i in 1 ..< ys.len:
    if (ys[i-1] - m) * (ys[i] - m) < 0: inc crossings
    mn = min(mn, ys[i]); mx = max(mx, ys[i])
  let freq = float(crossings) / 2.0 / 10.0
  let pitch = g.L / 20.0
  echo &"belt={belt} mu={mu}: mean yaw={m:.5f} min={mn:.5f} max={mx:.5f} p2p/mean={(mx-mn)/m:.3f} dominant freq≈{freq:.3f} Hz; shoe-pass freq v/pitch={belt/pitch:.3f} Hz; ring pitch={pitch:.4f} m"

for (b, mu) in [(0.1, 0.8), (0.1, 0.3), (0.2, 0.8), (0.3, 0.8), (0.6, 0.8)]:
  probe(b, mu)
