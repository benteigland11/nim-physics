# Cycle 252 prototype: Hertz normal impact + Tsuji damping, velocity Verlet.
# Measures contact duration vs closed form and COR vs impact speed.
import std/[math, strformat]

proc integ(): float =
  # I = int_0^1 dx / sqrt(1 - x^(5/2)); substitute x = 1 - s^2 to remove endpoint singularity
  let n = 200000
  var acc = 0.0
  for i in 0..<n:
    let s = (i.float + 0.5) / n.float
    let x = 1.0 - s*s
    acc += 2.0*s / sqrt(1.0 - pow(x, 2.5))
  acc / n.float

proc impact[T: SomeFloat](E, nu, R, rho, v0: T; alpha: T; nSteps: int): (T, T, T) =
  let Es = E / (T(2) * (T(1) - nu*nu))          # sphere-sphere, same material
  let Rs = R / T(2)
  let m = rho * T(4)/T(3) * T(PI) * R*R*R
  let ms = m / T(2)
  let kh = T(4)/T(3) * Es * sqrt(Rs)
  let dmax = pow(T(15)*ms*v0*v0 / (T(16)*Es*sqrt(Rs)), T(0.4))
  let tGuess = T(3.3) * dmax / v0
  let h = tGuess / T(nSteps)
  var d = T(0); var v = v0                      # relative overlap and approach speed
  proc acc(d, v: T): T =
    if d <= T(0): return T(0)
    let f = kh * pow(d, T(1.5)) + alpha * sqrt(ms*kh) * pow(d, T(0.25)) * v
    -max(f, T(0)) / ms
  var t = T(0); var a = acc(d, v)
  while true:
    v += T(0.5)*h*a; d += h*v; a = acc(d, v); v += T(0.5)*h*a; t += h
    if d <= T(0) and t > h: break
  (t, -v / v0, dmax)

let I = integ()
echo &"I = {I:.6f}"
for (name, E, nu, R, rho) in [("glass", 63e9, 0.23, 0.0025, 2500.0), ("steel", 210e9, 0.29, 0.005, 7850.0), ("rubber", 5e6, 0.49, 0.01, 1100.0)]:
  for v0 in [0.01, 0.1, 1.0, 10.0]:
    let (tc, e, dmax) = impact[float64](E, nu, R, rho, v0, 0.0, 4000)
    let tA = 2.0 * dmax / v0 * I
    let (tc32, e32, _) = impact[float32](E.float32, nu.float32, R.float32, rho.float32, v0.float32, 0'f32, 4000)
    echo &"{name} v={v0:5.2f} tc_num={tc:.4e} tc_an={tA:.4e} rel={(tc-tA)/tA:+.2e} e_undamped={e:.6f} f32 rel={(tc32.float-tA)/tA:+.2e} e32={e32:.5f}"
echo "Tsuji damping: COR vs speed (glass, alpha sweep)"
for alpha in [0.1, 0.5, 1.0, 1.5]:
  var line = &"alpha={alpha:.2f}:"
  for v0 in [0.01, 0.1, 1.0, 10.0]:
    let (_, e, _) = impact[float64](63e9, 0.23, 0.0025, 2500.0, v0, alpha, 4000)
    line &= &" e({v0})={e:.5f}"
  echo line
