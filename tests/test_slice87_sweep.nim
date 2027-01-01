## Build Slice 87 adversarial sweep: 48 frozen cases, five named cases and
## four two-substep cases per precision, through PhysicsWorld.step().
import std/[unittest, math, strformat]
import nim_physics
import ./slice87_common

func strict87(c: Sweep87): bool =
  let b = abs(c.belt)
  b >= 0.05 and b < 8.0 and slowest87(c.steer * c.belt, c.belt) >= 0.05 and
    c.shoes >= 20 and (c.loam or c.mu != 0) and c.zeta > 0

proc runSweep87[T: SomeFloat](c: Sweep87; id: int): bool =
  let g = geom87(c.geom, c.mu, c.kShear, c.loam)
  var r = rig87[T](g, shoes = c.shoes, loam = c.loam, substeps = c.substeps)
  check r.veh87.states[0].ring.n == c.shoes
  check r.veh87.states[1].ring.n == c.shoes
  r.w.setTrackedSoilResponse(r.vi, tsrContinuousYaw, T(c.zeta))
  let h = T(1) / T(c.hz)
  let ch = r.veh87.chassis
  let initialY = float(r.w.bodyPos(ch).y)
  var a = initAudit87()
  for i in 0 ..< c.hz:
    r.w.step(h)
    a.observe87(r.w, r.vi, false)
  let strict = c.strict87()
  var secs: float
  if strict:
    secs = steady87(g, c.steer * c.belt, c.belt)
    if c.reverse: secs *= 2
  else:
    secs = if abs(c.belt) == 8.0: 5.0 else: 10.0
  let total = int(round(secs * float(c.hz)))
  let mid = total div 2
  r.w.drive87(r.vi, c.steer * c.belt, c.belt)
  var win: Window87
  var peak, imbalance, maxVertical = 0.0
  var allocs = 0'i64
  for i in 0 ..< total:
    if c.reverse and i == mid:
      r.w.drive87(r.vi, -c.steer * c.belt, -c.belt)
    when defined(nimAllocStats):
      if i >= c.hz:
        let d = countAllocs:
          r.w.step(h)
        allocs += d.allocs
      else:
        r.w.step(h)
    else:
      r.w.step(h)
    a.observe87(r.w, r.vi)
    let v = addr r.veh87
    for s in 0 .. 1:
      peak = max(peak, sqrt(float(v[].states[s].fx)^2 + float(v[].states[s].fy)^2))
    imbalance = max(imbalance, abs(float(v[].states[0].normalLoad) - float(v[].states[1].normalLoad)))
    maxVertical = max(maxVertical, abs(float(r.w.bodyPos(ch).y) - initialY))
    if i >= total - 5 * c.hz:
      win.add87(r.w, r.vi)

  var restoredOk = true
  if c.substeps == 2:
    let saved = r.w.save87()
    var other = rig87[T](g, shoes = c.shoes, loam = c.loam, substeps = c.substeps)
    restoredOk = other.w.restoreWorldBytes(saved) == seOk
    for i in 0 ..< 12:
      r.w.step(h)
      other.w.step(h)
      if r.w.worldStateHash() != other.w.worldStateHash(): restoredOk = false

  let m = win.mean87()
  echo &"S87 sweep {$T} #{id} {c.geom} belt={c.belt} loam={c.loam} mu={c.mu} steer={c.steer} shoes={c.shoes} hz={c.hz} sub={c.substeps} K={c.kShear} zeta={c.zeta} strict={strict}: yaw={win.yaw:.5f} cv={win.cv87:.2e} sd={win.sd87:.2e} closure={m.closure87:.2e} peakF={peak:.1f} imbalance={imbalance:.1f} ledger={a.worstAbs:.2e}/{a.worstRel:.2e} vertical={maxVertical:.3f} allocs={allocs}"
  check a.finite
  check a.ledgerOk
  check a.fixed
  check a.bounded
  check maxVertical <= 3.0
  check allocs == 0
  check restoredOk
  result = a.good87 and maxVertical <= 3.0 and allocs == 0 and restoredOk
  if strict:
    check win.steadyOk87
    check m.closure87 <= 1e-3
    result = result and win.steadyOk87 and m.closure87 <= 1e-3

proc declareSweep87[T: SomeFloat]() =
  var all: seq[Sweep87]
  for c in FrozenSweep87: all.add c
  for c in namedSweep87(): all.add c
  doAssert all.len == 57
  # Long strict reversals run alone; shorter robustness cases share a group.
  var groups: seq[seq[int]]
  var current: seq[int]
  var cost = 0.0
  for i, c in all:
    var secs: float
    if c.strict87:
      secs = steady87(geom87(c.geom), c.steer*c.belt, c.belt) * (if c.reverse: 2.0 else: 1.0)
    else:
      secs = if abs(c.belt) == 8: 5.0 else: 10.0
    let cc = (secs + 1) * float(c.hz) * float(c.substeps) * (0.6 + float(c.shoes) / 50.0)
    if current.len >= 8 or (current.len > 0 and cost + cc > 30000):
      groups.add current
      current = @[]
      cost = 0
    current.add i
    cost += cc
  if current.len > 0: groups.add current
  var count = 0
  for gr in groups: count += gr.len
  doAssert count == 57
  suite "Build Slice 87 adversarial sweep " & $T:
    for gi in 0 ..< groups.len:
      let group = groups[gi]
      let cases = all
      test "S87 sweep group " & $gi & " cases " & $group[0] & "-" & $group[^1]:
        for i in group:
          discard runSweep87[T](cases[i], i)

when not defined(nimAllocStats):
  {.error: "test_slice87_sweep requires -d:nimAllocStats".}

declareSweep87[float64]()
declareSweep87[float32]()
