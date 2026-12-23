import std/[strformat, math]
import ../src/vibro_panel3d_lib

proc main() =
  let spec = ElasticWallSpec[float64](
    lx: 1.0, ly: 1.0, thickness: 0.006,
    rhoSolid: 7850.0, youngE: 200.0e9, poissonNu: 0.30,
    lossFactor: 0.01, bc: wbcSimplySupported,
    maxModeM: 3, maxModeN: 3,
    rhoFluidInt: 1000.0, cFluidInt: 1480.0,
    rhoFluidExt: 1.225, cFluidExt: 343.0,
  )
  var panel = initElasticWallPanel[float64](spec)
  var fModal: array[MaxWallModes, float64]
  var sI, sE = 0.0
  let dt = 1.0e-4
  for step in 0 ..< 500:
    let p = if step < 10: 5.0e4 * sin(PI * float64(step + 1) / 10.0) else: 0.0
    projectUniformPressure(panel, p, fModal)
    stepPanelNewmarkTrapezoidal(panel, fModal, dt, sI, sE)
  echo fmt"modes={panel.nModes} f(1,1) vacuo={panel.modes[0].fVacuo:.2f} Hz wet={panel.modes[0].fWet:.2f} Hz"
  echo fmt"radiated interior={panel.eRadInt:.4e} J exterior={panel.eRadExt:.4e} J hash=0x{vibroPanelStateHash(panel):016x}"

main()
