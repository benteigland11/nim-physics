## Build Slice 85 S85-6 / Build Slice 87 S87-1: adversarial tracked-turning sweep
## through the real step() API.
## mass {2, 11, 40 t} x belt {0.1, 0.6, 2.0 m/s} x mu {0.3, 0.8} x steer ratio {-1, -0.5, 0}.
import std/[unittest, math, strformat]
import nim_physics
import ./slice85_common

var failures85s = 0
proc gate(ok: bool; msg: string) =
  if not ok:
    inc failures85s
    echo "  FAILED check: " & msg
  check(ok)

const Geoms = [(2000.0, 1.5, 1.2, 0.25), (11000.0, 2.67, 2.2, 0.38), (40000.0, 4.0, 2.8, 0.7)]

proc sweep85Group[T: SomeFloat](geometry: int; belt: float) =
  let (mass, L, gauge, width) = Geoms[geometry]
  var bad = 0
  for mu in [0.3, 0.8]:
    let g = RefGeom(mass: mass, L: L, gauge: gauge, width: width, mu: mu, K: 0.025)
    var er, rr: array[3, float]
    for k, ratio in [-1.0, -0.5, 0.0]:
      # Run long enough for every shoe present at the drive command to leave the
      # patch (1.5 transits of the slowest moving belt), then average the last 5 s.
      let slow = if ratio == 0.0: belt else: abs(ratio) * belt
      let secs = max(20.0, 1.5 * L / slow + 6.0)
      let e = runEngineCase[T](g, ratio * belt, belt, seconds = secs, avgFrom = secs - 5.0,
                               monitorLedger = true)
      let r = refSteadyTurn(rlBristle, g, ratio * belt, belt)
      let close = abs(e.netMz) / max(abs(e.couple), 1e-9)
      er[k] = e.ratio
      rr[k] = r.ratio
      let ok = e.finite and e.ledgerOk and e.couple != 0.0 and e.yaw != 0.0 and
               close <= 1e-3 and e.yawCv <= 0.02 and r.ok
      if not ok: inc bad
      echo &"S85-6 {$T} m={mass:.0f} belt={belt} mu={mu} steer={ratio}: yaw={e.yaw:.5f} V={e.v:.4f} ratio={e.ratio:.4f} ref={r.ratio:.4f} (ok={r.ok}) closure={close:.2e} ledger={e.ledgerRel:.2e} cv={e.yawCv:.2e} finite={e.finite}"
      gate(ok, &"S87-1 {$T} m={mass:.0f} belt={belt} mu={mu} steer={ratio}: finite, steady, yaw-closed and ledger-closed")
    gate(er[0] > er[1] and er[1] > er[2], &"S85-6 engine turning resistance falls with turn radius (mu={mu})")
    gate(rr[0] > rr[1] and rr[1] > rr[2], &"S85-6 reference turning resistance falls with turn radius (mu={mu})")
  gate(bad == 0, "S85-6 sweep group: finite, ledger-closed, steady and yaw-closed at every speed")

template declareSweep(T: typedesc) =
  suite "Build Slice 85 turning sweep " & $T:
    for geometry in 0 ..< 3:
      for belt in [0.1, 0.6, 2.0]:
        let gi = geometry
        let b = belt
        test "S87-1 " & $T & " mass " & $int(Geoms[gi][0]) & " kg belt " & $b & " m/s":
          sweep85Group[T](gi, b)

declareSweep(float64)
declareSweep(float32)

if failures85s > 0:
  echo &"Slice 85 sweep failed checks: {failures85s}"
  quit(1)
