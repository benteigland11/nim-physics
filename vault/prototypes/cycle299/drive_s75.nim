import std/[times, strformat, strutils]
import nim_physics
import ../../../tests/slice75_gates
template t(name: string; body: untyped) =
  let t0 = epochTime()
  body
  echo name, " took ", formatFloat(epochTime() - t0, ffDecimal, 1), " s"
t("S75-5 coarse f32"): gateAdversarial75[float32](false)
t("S75-5 fine f64"): gateAdversarial75[float64](true)
t("S75-5 fine f32"): gateAdversarial75[float32](true)
t("S75-1 f64"): gateResting75[float64]()
t("S75-2 f64"): gateDry75[float64]()
t("S75-6 f32"): gateLight75[float32]()
t("S75-8 f32"): discard gateDeterminism75[float32]()
