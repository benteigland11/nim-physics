## Slice 88: free dynamic host with two opposing flexible beams, 60 s.
import std/[unittest, math, strformat]
import ./slice88_common
import ./slice88_pair

proc momentumTests[T: SomeFloat](label: string) =
  suite "Slice 88 momentum " & label:
    test "free spinning host conserves angular momentum and energy ledger":
      var p = makePair[T](0.1, v88[T](0,0,2))
      let m0 = totalMomentum(p)
      var drift, driftNoPending, residual = 0.0
      let e0 = float64(p.w.flexEnergy(p.beams[0]).total)
      for i in 0 ..< 60*60:
        p.w.step(T(1.0/60.0))
        if (i+1) mod 30 == 0:
          let m = totalMomentum(p)
          drift = max(drift, length(m.ang-m0.ang)/length(m0.ang))
          var pending = zeroVec3[float64]()
          for b in p.beams:
            let st = p.w.flexBodyView(b).state
            pending = pending + vec3(float64(st.pendingTorque.x), float64(st.pendingTorque.y), float64(st.pendingTorque.z))
            residual = max(residual, abs(p.w.flexLedgerResidual(b))/max(e0, abs(float64(p.w.flexEnergy(b).total))))
          driftNoPending = max(driftNoPending, length(m.ang-pending-m0.ang)/length(m0.ang))
      echo &"S88 momentum {label}: initial angular {m0.ang.z:.6f}; max drift {drift:.3e} (without in-flight impulse {driftNoPending:.3e}); ledger residual {residual:.3e}"
      let gate = when T is float64: 1e-5 else: 1e-3
      check drift < gate
      check driftNoPending < gate
      let lgate = when T is float64: 1e-6 else: 1e-3
      check residual < lgate

momentumTests[float64]("f64")
momentumTests[float32]("f32")
