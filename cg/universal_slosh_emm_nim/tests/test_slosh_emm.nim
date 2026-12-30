import std/[unittest, math]
import ../src/slosh_emm_lib

func tol[T](): float64 = (when T is float32: 2e-5 else: 1e-12)

proc checkTable[T]() =
  # Dodge (2000) Table 3.2, first mode, values rounded to 4 decimals.
  let rows = [(0.5, 1.0, 0.2271, 0.2719, 0.2554), (0.5, 0.25, 0.6603, 0.3740, 0.2653),
              (1.0, 0.5, 0.6603, 0.7480, 0.5306), (2.0, 4.0, 0.2271, 1.0877, 1.0217),
              (0.5, 0.05, 0.8277, 1.4919, 1.4670)]
  for (r, h, mr, l, hh) in rows:
    let m = dodgeCylinderMode[T](T(r), T(h))
    check abs(float64(m.massRatio) - mr) < 6e-5
    check abs(float64(m.length) - l) < 6e-5
    check abs(float64(m.hingeHeight) - hh) < 1.2e-4
    check abs(float64(m.omega2OverG * m.length) - 1.0) < tol[T]()

suite "Slosh EMM":
  test "Table 3.2 values (f64, f32)":
    checkTable[float64]()
    checkTable[float32]()

  test "frequency matches pendulum length":
    for (r, h) in [(0.5, 0.125), (2.0, 4.0), (1.0, 1.0)]:
      let m = dodgeCylinderMode[float64](r, h)
      let f = naturalFrequencyHz[float64](r, h, 9.81)
      check abs(f - sqrt(9.81 / m.length) / (2 * PI)) < 1e-12

  test "model centre of mass identity":
    for (r, h) in [(0.5, 0.05), (0.5, 1.0), (2.0, 0.5)]:
      let mliq = 123.0
      let m = dodgeCylinderMode[float64](r, h)
      let h0 = rigidPartOffset(mliq, m)
      let m1 = mliq * m.massRatio
      check abs((mliq - m1) * h0 + m1 * (m.hingeHeight - m.length)) < 1e-12 * mliq

  test "Mikishev damping deep-tank value":
    let g = mikishevDamping[float64](0.5, 4.0, 1e-6, 9.81)
    check abs(g - 7.51e-4) < 1e-6
    check mikishevDamping[float64](0.5, 0.0, 1e-6, 9.81) == 0.0

  test "higher modes and degenerate input":
    check sloshRoot[float64](4) > sloshRoot[float64](3)
    check dodgeCylinderMode[float64](0.0, 1.0).length == 0.0
    let m2 = dodgeCylinderMode[float64](0.5, 1.0, 2)
    check m2.massRatio > 0.0 and m2.massRatio < 0.05

  test "bob step conserves momentum and holds length":
    var xb: SVec3[float64] = [0.0, -0.5, 0.0]
    var vb: SVec3[float64] = [0.3, 0.0, 0.0]
    var xc: SVec3[float64] = [0.0, 0.0, 0.0]
    var vc: SVec3[float64] = [0.0, 0.0, 0.0]
    let mb = 2.0
    let mc = 50.0
    let p0 = [mb * vb[0] + mc * vc[0], mb * vb[1] + mc * vc[1], mb * vb[2] + mc * vc[2]]
    var maxErr = 0.0
    for k in 0 ..< 2000:
      let r = sloshBobStep(xb, vb, mb, xc, vc, mc, [0.0, 0.0, 0.0], 0.5, 0.0, 1e-3)
      for a in 0 .. 2: vc[a] -= r.impulse[a] / mc
      for a in 0 .. 2: xc[a] += vc[a] * 1e-3
      if k > 0: maxErr = max(maxErr, abs(r.lengthError))
    for a in 0 .. 2:
      check abs(mb * vb[a] + mc * vc[a] - p0[a]) < 1e-12
    check maxErr < 1e-4

  test "damping decays amplitude at gamma*omega":
    let L = 0.5
    let g = 9.81
    let w = sqrt(g / L)
    let gam = 0.01
    var xb: SVec3[float64] = [L * sin(0.05), -L * cos(0.05), 0.0]
    var vb: SVec3[float64] = [0.0, 0.0, 0.0]
    let h = 1e-3
    var peaks: seq[float64]
    var prev = xb[0]
    var prev2 = xb[0]
    for k in 0 ..< 40000:
      discard sloshBobStep(xb, vb, 1.0, [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], 0.0, [0.0, -g, 0.0], L, 2 * gam * w, h)
      if prev > prev2 and prev > xb[0]: peaks.add prev
      prev2 = prev
      prev = xb[0]
    let t = float64(peaks.len - 1) * 2 * PI / w
    let rate = ln(peaks[0] / peaks[^1]) / t
    check abs(rate / (gam * w) - 1.0) < 0.05
