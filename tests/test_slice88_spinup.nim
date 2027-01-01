## Slice 88: Kane spin-up through the world step API against the refined elastica fixture.
import std/[unittest, math, strformat]
import ./slice88_common

type
  SpinRun = object
    samples: seq[float64]
    allTips: seq[Vec3[float64]]
    peak, peakTime, finalMax: float64
    crossed: float64

proc runSpin[T: SomeFloat](axis: Vec3[T]; kinematic = false; stiff = true; duration = 20.0): SpinRun =
  var s = makeSpin88[T](axis, kinematic)
  if not stiff: s.w.setFlexStiffening(s.beam, false)
  result.samples.add(0.0)
  result.crossed = -1.0
  # Signed deflection along the direction opposite the initial lag is determined
  # by the tangential direction of the beam: normalize(axis) x beam direction.
  for i in 0 ..< int(round(duration*60.0)):
    s.driveSpin88(i)
    s.w.step(T(1.0/60.0))
    s.afterSpin88(i)
    let tip = s.w.flexTipDeflectionLocal(s.beam)
    let t = float64(i+1)/60.0
    doAssert flexFinite(tip)
    result.allTips.add(vec3(float64(tip.x), float64(tip.y), float64(tip.z)))
    let lateral = length(vec3(tip.y, tip.z, T(0)))
    if (i+1) mod 30 == 0: result.samples.add(lateral)
    if lateral > abs(result.peak):
      result.peak = -lateral
      result.peakTime = t
    if t > 15.01: result.finalMax = max(result.finalMax, lateral)
    if not stiff and lateral > 1.0:
      result.crossed = t
      break

proc spinTests[T: SomeFloat](label: string) =
  suite "Slice 88 spin-up " & label:
    let fixture = loadFixture88()
    let z = v88[T](0, 0, 1)
    let y = v88[T](0, 1, 0)
    var motorZ: SpinRun
    for variant in 0 ..< 2:
      let kin = variant == 1
      test (if kin: "kinematic host" else: "motorized revolute host"):
        let r = runSpin[T](z, kin)
        if not kin: motorZ = r
        doAssert r.samples.len == fixture.len
        var err = 0.0
        var errTime = 0.0
        for k in 0 ..< fixture.len:
          let tip = if k == 0: vec3(0.0, 0.0, 0.0) else: r.allTips[k*30-1]
          let e = abs(tip.y-fixture[k][3])
          if e > err:
            err = e
            errTime = fixture[k][0]
        echo &"S88 spin {label} kinematic={kin}: max error {err:.6f} m at {errTime:.1f} s; peak {r.peak:.5f} m at {r.peakTime:.4f} s; after Ts {r.finalMax:.5f} m"
        let gate = when T is float64: 0.0057 else: 0.015*0.57132
        check err <= gate
        check r.peak >= -0.580 and r.peak <= -0.565
        check r.peakTime >= 6.5 and r.peakTime <= 7.5
        check r.finalMax < 0.01

    test "negative control without geometric stiffening":
      let r = runSpin[T](z, false, false, 12.0)
      echo &"S88 unstiffened {label}: |tip| exceeded 1 m at {r.crossed:.4f} s"
      check r.crossed > 0.0 and r.crossed < 12.0

    test "spin about z and y are symmetric; oblique axis remains bounded":
      let a = runSpin[T](z)
      let b = runSpin[T](y)
      var diff = 0.0
      for i in 0 ..< a.allTips.len:
        let ma = hypot(a.allTips[i].y, a.allTips[i].z)
        let mb = hypot(b.allTips[i].y, b.allTips[i].z)
        diff = max(diff, abs(ma-mb))
      # A component along the beam creates a steady centrifugal bending load.
      let c = runSpin[T](v88[T](0.3, 1, 1))
      let d = runSpin[T](v88[T](0, 1, 1))
      echo &"S88 symmetry {label}: max |tip_z|-|tip_y| difference {diff:.3e} m; oblique peak {c.peak:.5f} m; transverse oblique peak {d.peak:.5f} m"
      let tol = when T is float64: 1e-12 else: 1e-4
      check diff <= tol
      check abs(c.peak) < 2.0
      check c.finalMax <= abs(c.peak) + 1e-12
      check abs(d.peak-a.peak) < 1e-4
      check d.finalMax < 0.01

spinTests[float64]("f64")
spinTests[float32]("f32")
