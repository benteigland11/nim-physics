import std/[unittest, math]
import vibro_panel3d_lib

proc steelPanel[T: SomeFloat](): ElasticWallPanel[T] =
  let spec = ElasticWallSpec[T](
    lx: T(1.0), ly: T(1.0), thickness: T(0.006),
    rhoSolid: T(7850.0), youngE: T(200.0e9), poissonNu: T(0.30),
    lossFactor: T(0.01), bc: wbcSimplySupported,
    maxModeM: 4, maxModeN: 4,
    rhoFluidInt: T(1000.0), cFluidInt: T(1480.0),
    rhoFluidExt: T(1.225), cFluidExt: T(343.0),
  )
  initElasticWallPanel[T](spec)

suite "VibroPanel3D":
  test "fluid-loaded wet frequency shift (float64 & float32)":
    template runFor(T: typedesc) =
      let panel = steelPanel[T]()
      check panel.nModes == 16
      let m0 = panel.modes[0]
      let f0 = float64(m0.fVacuo)
      let fw = float64(m0.omegaWet) / (2.0 * PI)
      check fw / f0 > 0.40 and fw / f0 < 0.43
      let beta11 = (1000.0 + 1.225) / (float64(panel.arealMass) * float64(m0.kb))
      let fwInc = f0 / sqrt(1.0 + beta11)
      check abs(fw - fwInc) / fwInc < 1e-4
    runFor(float64)
    runFor(float32)

  test "Wallace radiation efficiency low-k asymptote and coincidence peak":
    let panel = steelPanel[float64]()
    let s11 = evalWallaceRadiationEfficiency(0.1, 1.0, 1.0, 1, 1)
    let a11 = evalWallaceLowFreqAsymptote(0.1, 1.0, 1.0, 1, 1)
    check abs(s11 - a11) / a11 < 1e-3
    let kb = float64(panel.modes[0].kb)
    check evalWallaceRadiationEfficiency(kb, 1.0, 1.0, 1, 1) > 1.05
    check abs(evalWallaceRadiationEfficiency(5.0 * kb, 1.0, 1.0, 1, 1) - 1.0) < 0.05

  test "Cremer transmission loss mass-law slope and coincidence damping":
    let panel = steelPanel[float64]()
    let ms = float64(panel.arealMass)
    let fc = float64(panel.fCritExt)
    let t250 = evalCremerTransmissionLossDb(250.0, ms, fc, 0.01, 1.225, 343.0).tlNormalDb
    let t500 = evalCremerTransmissionLossDb(500.0, ms, fc, 0.01, 1.225, 343.0).tlNormalDb
    check abs((t500 - t250) - 6.021) < 0.05
    let dip = evalCremerTransmissionLossDb(fc * 1.05, ms, fc, 0.10, 1.225, 343.0).tlFieldDb -
      evalCremerTransmissionLossDb(fc * 1.05, ms, fc, 0.01, 1.225, 343.0).tlFieldDb
    check dip > 9.0 and dip < 13.0

  test "Newmark trapezoidal energy conservation and exact exponential phase":
    var panel = steelPanel[float64]()
    var fModal, zeroF: array[MaxWallModes, float64]
    var sI, sE = 0.0
    let dt = 1.0e-4
    for step in 0 ..< 1000:
      let p = if step < 10: 5.0e4 * sin(PI * float64(step + 1) / 10.0) else: 0.0
      projectUniformPressure(panel, p, fModal)
      stepPanelNewmarkTrapezoidal(panel, fModal, dt, sI, sE)
    let eOut = panelMechanicalEnergy(panel) + panel.eDissipStruct + panel.eRadInt + panel.eRadExt
    check abs(eOut - panel.eWorkIn) / abs(panel.eWorkIn) < 1e-11
    check panel.eRadInt > 0.0 and panel.eRadExt > 0.0

    var pExp = steelPanel[float64]()
    let w0 = float64(pExp.modes[0].omegaWet)
    let dtS = 1.0 / w0
    precomputeExactExpCoeffs(pExp, dtS)
    pExp.modes[0].q = 1.0e-3
    for _ in 0 ..< 20:
      stepPanelExactExp(pExp, zeroF, dtS)
    let z0 = float64(pExp.modes[0].zetaStruct + pExp.modes[0].zetaRadInt + pExp.modes[0].zetaRadExt)
    let wd = w0 * sqrt(1.0 - z0 * z0)
    let tEnd = 20.0 * dtS
    let qExact = 1.0e-3 * exp(-z0 * w0 * tEnd) * (cos(wd * tEnd) + (z0 * w0 / wd) * sin(wd * tEnd))
    check abs(pExp.modes[0].q - qExact) < 1e-9

  test "state hash changes with modal state and is deterministic":
    var a = steelPanel[float64]()
    let b = steelPanel[float64]()
    check vibroPanelStateHash(a) == vibroPanelStateHash(b)
    a.modes[0].q = 1e-4
    check vibroPanelStateHash(a) != vibroPanelStateHash(b)
