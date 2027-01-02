## Slice 88: mass-ratio sweep, stiff modes, buckling and lifecycle.
import std/[unittest, math, strformat]
import ./slice88_common
import ./slice88_pair

type SweepResult = object
  maxRatio: float64
  finite: bool
  warnings: uint32

proc sweep[T: SomeFloat](ratio: float64; seconds = 20.0; specificInertia = 150.0): SweepResult =
  var p = makePair[T](ratio, v88[T](0, 0, 2), specificInertia)
  let e0 = totalEnergy(p)
  result.finite = true
  result.maxRatio = 1.0
  for i in 0 ..< int(seconds*60.0):
    p.w.step(T(1.0/60.0))
    let e = totalEnergy(p)
    if classify(e) in {fcNan, fcInf, fcNegInf}:
      result.finite = false
      break
    result.maxRatio = max(result.maxRatio, e/e0)
    if result.maxRatio > 10.0: break
  result.warnings = p.w.flexCouplingWarning()

proc adversarialTests[T: SomeFloat](label: string) =
  suite "Slice 88 adversarial " & label:
    test "mass-ratio sweep and detection beyond the supported range":
      var firstFailure = -1.0
      var firstWarning = -1.0
      for ratio in [0.01, 0.1, 1.0, 3.0, 5.0, 10.0, 30.0, 100.0]:
        let r = sweep[T](ratio)
        echo &"S88 mass ratio {label}: {ratio:.2f} max E/E0 {r.maxRatio:.6f}; finite {r.finite}; coupling warnings {r.warnings}"
        let failed = not r.finite or r.maxRatio > 1.01
        if failed and firstFailure < 0.0: firstFailure = ratio
        if r.warnings > 0 and firstWarning < 0.0: firstWarning = ratio
        # Slice 89 (Note 363): the condensed coupling removed the lagged-coupling failure, so every
        # ratio through 100 must now stay within 1% (previously only ratios <= 3 were required).
        check not failed
      if firstFailure < 0.0:
        echo &"S88 mass ratio {label}: no energy failure observed up to ratio 100"
      else:
        echo &"S88 mass ratio {label}: first lagged-coupling failure at ratio {firstFailure:.2f}; first warning at {firstWarning:.2f}"

    test "compact host records sensitivity to rotational inertia":
      var first = -1.0
      for ratio in [0.01, 0.1, 1.0, 3.0]:
        let r = sweep[T](ratio, 5.0, 10.0)
        echo &"S88 compact host {label}: ratio {ratio:.2f} max E/E0 {r.maxRatio:.6f}; finite {r.finite}; coupling warnings {r.warnings}"
        if (not r.finite or r.maxRatio > 1.01) and first < 0.0:
          first = ratio
      if first < 0.0:
        echo &"S88 compact host {label}: no failure up to ratio 3"
      else:
        echo &"S88 compact host {label}: first failure at ratio {first:.2f}"
      check first < 0.0   # Slice 89: no failure up to ratio 3 on the compact host
      check sweep[T](0.01, 5.0, 10.0).maxRatio <= 1.01

    test "stiff modes remain bounded up to omega*h = 1000":
      for target in [10.0, 100.0, 1000.0]:
        var w = world88[T]()
        let host = w.body88(btStatic)
        var d = kaneDef88[T](host, 4, 2)
        let base = initFlexBody(d)
        let hstep = 1.0/240.0
        let desired = target/hstep
        let scale = (desired*desired)/float64(base.lambda[0])
        d.E = T(float64(d.E)*scale)
        d.G = T(float64(d.G)*scale)
        let h = w.addFlexBeam(d)
        w.setFlexModalState(h, [T(0.01), T(0.01)], [T(0), T(0)])
        var initial = float64(w.flexEnergy(h).total)
        var maxE = initial
        for i in 0 ..< 300:
          w.step(T(1.0/60.0))
          let e = float64(w.flexEnergy(h).total)
          doAssert classify(e) notin {fcNan, fcInf, fcNegInf}
          maxE = max(maxE, e)
        let actual = float64(w.flexModeFrequencies(h)[0])*hstep
        echo &"S88 stiff {label}: omega*h {actual:.2f}; max E/E0 {maxE/initial:.6f}"
        check abs(actual-target)/target < 0.01
        check maxE <= initial*(when T is float64: 1.0001 else: 1.01)

    test "compressive acceleration beyond buckling raises growth flag":
      var w = world88[T]()
      let host = w.body88(btKinematic)
      let d = kaneDef88[T](host, 6, 4)
      let h = w.addFlexBeam(d)
      w.setFlexModalState(h, [T(0.001),T(0),T(0),T(0)], [T(0),T(0),T(0),T(0)])
      let critical = 7.84*float64(d.E)*float64(d.Iz)/(float64(d.L)*float64(d.L)) /
                     (float64(d.rho)*float64(d.A)*float64(d.L))
      let acc = 1.05*critical
      var finite = true
      for i in 0 ..< 120:
        discard w.setBodyLinVel(host, v88[T](acc*float64(i+1)/60.0, 0, 0))
        w.step(T(1.0/60.0))
        if not flexFinite(w.flexTipDeflectionLocal(h)): finite = false
      echo &"S88 compression {label}: critical {critical:.4f} m/s^2, applied {acc:.4f}; flag {w.flexModalGrowth(h)}; tip {float64(w.flexTipDeflectionLocal(h).y):.3e}"
      check finite
      check w.flexModalGrowth(h)

    test "removal and re-adding mid-run":
      var w = world88[T](true)
      let host = w.body88(btStatic)
      let d = kaneDef88[T](host, 4, 4)
      let a = w.addFlexBeam(d)
      let b = w.addFlexBeam(d)
      for _ in 0 ..< 10: w.step(T(1.0/60.0))
      check w.removeFlexBeam(a)
      check not w.removeFlexBeam(a)
      check not w.isFlexBeamAlive(a)
      expect ValueError:
        discard w.flexTipDeflectionLocal(a)
      w.step(T(1.0/60.0))
      let c = w.addFlexBeam(d)
      check c.index == a.index
      check c.gen != a.gen
      check length(w.flexTipDeflectionLocal(c)) == T(0)
      for _ in 0 ..< 10: w.step(T(1.0/60.0))
      check length(w.flexTipDeflectionLocal(c)) > T(0)
      check w.flexBeamCount() == 2
      check w.removeFlexBeam(b)
      check w.removeFlexBeam(c)
      check w.flexBeamCount() == 0
      w.step(T(1.0/60.0))
      let dyn = w.body88(btDynamic)
      let e = w.addFlexBeam(kaneDef88[T](dyn, 4, 4))
      check w.destroyBody(dyn)
      check not w.isFlexBeamAlive(e)
      w.step(T(1.0/60.0))

adversarialTests[float64]("f64")
adversarialTests[float32]("f32")
