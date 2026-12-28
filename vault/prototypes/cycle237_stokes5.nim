## Cycle 237 prototype: Fenton (1985) fifth-order Stokes wave, Stokes' 1st definition
## (zero Eulerian mean current). Coefficient formulas: Fenton 1985 Table 1, as transcribed in
## raschii 2.0.0 (Apache-2.0, T. Landet) wave_stokes.py; transcription checked independently here
## by free-surface boundary-condition residual order (should be O(eps^6)).
## Coordinates: x horizontal, z measured up from the flat bed, still depth d.
import std/[math, tables, strutils]

proc sech(x: float): float = 2 * exp(x) / (exp(2 * x) + 1)
proc csch(x: float): float = 2 * exp(x) / (exp(2 * x) - 1)
proc cotanh(x: float): float = (1 + exp(-2 * x)) / (1 - exp(-2 * x))

proc stokesCoefficients*(kdIn: float): Table[string, float] =
  var kd = kdIn
  if kd > 50 * PI or kd < 0: kd = 50 * PI
  let S = sech(2 * kd)
  let Sh = sinh(kd)
  let Th = tanh(kd)
  let CTh = cotanh(kd)
  var d = initTable[string, float]()
  for n in ["A11","A22","A31","A33","A42","A44","A51","A53","A55","B22","B31","B42","B44","B53","B55","C0","C2","C4","D2","D4","E2","E4"]:
    d[n] = 0.0
  d["A11"] = csch(kd)
  d["C0"] = sqrt(Th)
  d["A22"] = 3 * pow(S, 2) / (2 * pow(1 - S, 2))
  d["B22"] = CTh * (1 + 2 * S) / (2 * (1 - S))
  d["C2"] = sqrt(Th) * (2 + 7 * pow(S, 2)) / (4 * pow(1 - S, 2))
  d["D2"] = -sqrt(CTh) / 2
  d["E2"] = Th * (2 + 2 * S + 5 * pow(S, 2)) / (4 * pow(1 - S, 2))
  d["A31"] = (-4 - 20 * S + 10 * pow(S, 2) - 13 * pow(S, 3)) / (8 * Sh * pow(1 - S, 3))
  d["A33"] = (-2 * pow(S, 2) + 11 * pow(S, 3)) / (8 * Sh * pow(1 - S, 3))
  d["B31"] = -3 * (1 + 3 * S + 3 * pow(S, 2) + 2 * pow(S, 3)) / (8 * pow(1 - S, 3))
  d["A42"] = (12 * S - 14 * pow(S, 2) - 264 * pow(S, 3) - 45 * pow(S, 4) - 13 * pow(S, 5)) / ( 24 * pow(1 - S, 5) )
  d["A44"] = (10 * pow(S, 3) - 174 * pow(S, 4) + 291 * pow(S, 5) + 278 * pow(S, 6)) / ( 48 * (3 + 2 * S) * pow(1 - S, 5) )
  d["B42"] = ( CTh * (6 - 26 * S - 182 * pow(S, 2) - 204 * pow(S, 3) - 25 * pow(S, 4) + 26 * pow(S, 5)) / (6 * (3 + 2 * S) * pow(1 - S, 4)) )
  d["B44"] = ( CTh * (24 + 92 * S + 122 * pow(S, 2) + 66 * pow(S, 3) + 67 * pow(S, 4) + 34 * pow(S, 5)) / (24 * (3 + 2 * S) * pow(1 - S, 4)) )
  d["C4"] = ( sqrt(Th) * (4 + 32 * S - 116 * pow(S, 2) - 400 * pow(S, 3) - 71 * pow(S, 4) + 146 * pow(S, 5)) / (32 * pow(1 - S, 5)) )
  d["D4"] = sqrt(CTh) * (2 + 4 * S + pow(S, 2) + 2 * pow(S, 3)) / (8 * pow(1 - S, 3))
  d["E4"] = ( Th * (8 + 12 * S - 152 * pow(S, 2) - 308 * pow(S, 3) - 42 * pow(S, 4) + 77 * pow(S, 5)) / (32 * pow(1 - S, 5)) )
  d["A51"] = ( -1184 + 32 * S + 13232 * pow(S, 2) + 21712 * pow(S, 3) + 20940 * pow(S, 4) + 12554 * pow(S, 5) - 500 * pow(S, 6) - 3341 * pow(S, 7) - 670 * pow(S, 8) ) / (64 * Sh * (3 + 2 * S) * (4 + S) * pow(1 - S, 6))
  d["A53"] = ( 4 * S + 105 * pow(S, 2) + 198 * pow(S, 3) - 1376 * pow(S, 4) - 1302 * pow(S, 5) - 117 * pow(S, 6) + 58 * pow(S, 7) ) / (32 * Sh * (3 + 2 * S) * pow(1 - S, 6))
  d["A55"] = ( -6 * pow(S, 3) + 272 * pow(S, 4) - 1552 * pow(S, 5) + 852 * pow(S, 6) + 2029 * pow(S, 7) + 430 * pow(S, 8) ) / (64 * Sh * (3 + 2 * S) * (4 + S) * pow(1 - S, 6))
  d["B53"] = ( 9 * ( 132 + 17 * S - 2216 * pow(S, 2) - 5897 * pow(S, 3) - 6292 * pow(S, 4) - 2687 * pow(S, 5) + 194 * pow(S, 6) + 467 * pow(S, 7) + 82 * pow(S, 8) ) / (128 * (3 + 2 * S) * (4 + S) * pow(1 - S, 6)) )
  d["B55"] = ( 5 * ( 300 + 1579 * S + 3176 * pow(S, 2) + 2949 * pow(S, 3) + 1188 * pow(S, 4) + 675 * pow(S, 5) + 1326 * pow(S, 6) + 827 * pow(S, 7) + 130 * pow(S, 8) ) / (384 * (3 + 2 * S) * (4 + S) * pow(1 - S, 6)) )
  d

type Stokes5* = object
  H*, d*, L*, k*, eps*, c*, g*: float
  co*: Table[string, float]

proc initStokes5*(H, d, L: float; g = 9.81): Stokes5 =
  result = Stokes5(H: H, d: d, L: L, g: g, k: 2 * PI / L)
  result.eps = result.k * H / 2
  result.co = stokesCoefficients(result.k * d)
  let e = result.eps
  result.c = (result.co["C0"] + e*e*result.co["C2"] + e*e*e*e*result.co["C4"]) * sqrt(g / result.k)

proc eta*(w: Stokes5; x, t: float): float =
  ## free-surface height above the bed
  let D = w.co
  let e = w.eps
  let th = w.k * (x - w.c * t)
  w.d + (e * cos(th) + e^2 * D["B22"] * cos(2*th) + e^3 * D["B31"] * (cos(th) - cos(3*th)) +
    e^4 * (D["B42"] * cos(2*th) + D["B44"] * cos(4*th)) +
    e^5 * (-(D["B53"] + D["B55"]) * cos(th) + D["B53"] * cos(3*th) + D["B55"] * cos(5*th))) / w.k

const terms = [(1,1),(2,2),(3,1),(3,3),(4,2),(4,4),(5,1),(5,3),(5,5)]

proc phi*(w: Stokes5; x, z, t: float): float =
  let scale = w.co["C0"] * sqrt(w.g / w.k^3)
  let th = w.k * (x - w.c * t)
  for (i, j) in terms:
    let a = w.co["A" & $i & $j]
    if a != 0: result += w.eps^i * a * cosh(float(j) * w.k * z) * sin(float(j) * th)
  result *= scale

proc vel*(w: Stokes5; x, z, t: float): (float, float) =
  let scale = w.co["C0"] * sqrt(w.g / w.k^3)
  let th = w.k * (x - w.c * t)
  var u, v = 0.0
  for (i, j) in terms:
    let a = w.co["A" & $i & $j]
    if a != 0:
      let jk = float(j) * w.k
      u += w.eps^i * a * jk * cosh(jk * z) * cos(float(j) * th)
      v += w.eps^i * a * jk * sinh(jk * z) * sin(float(j) * th)
  (u * scale, v * scale)

proc bcResiduals*(w: Stokes5; n = 256): (float, float) =
  ## Steady frame moving with c: kinematic (u-c) eta_x - v = 0 and Bernoulli
  ## 0.5((u-c)^2+v^2) + g eta = R on the surface. Returns (max|kin|/c, (maxB-minB)/(g H)).
  var kinMax = 0.0
  var bMin = Inf
  var bMax = -Inf
  for i in 0 ..< n:
    let x = w.L * float(i) / float(n)
    let h = w.L * 1e-6
    let et = w.eta(x, 0)
    let ex = (w.eta(x + h, 0) - w.eta(x - h, 0)) / (2 * h)
    let (u, v) = w.vel(x, et, 0)
    kinMax = max(kinMax, abs((u - w.c) * ex - v) / w.c)
    let bb = 0.5 * ((u - w.c)^2 + v^2) + w.g * et
    bMin = min(bMin, bb); bMax = max(bMax, bb)
  (kinMax, (bMax - bMin) / (w.g * w.H))

proc laplaceResidual*(w: Stokes5): float =
  ## max |phi_xx + phi_zz| * L^2 / max|phi| over interior points (FD, h = L/2000)
  let h = w.L / 2000
  var r, pm = 0.0
  for i in 0 ..< 16:
    for jz in 1 .. 8:
      let x = w.L * float(i) / 16
      let z = w.d * float(jz) / 9
      let p0 = w.phi(x, z, 0)
      let lap = (w.phi(x+h, z, 0) + w.phi(x-h, z, 0) + w.phi(x, z+h, 0) + w.phi(x, z-h, 0) - 4*p0) / (h*h)
      r = max(r, abs(lap)); pm = max(pm, abs(p0))
  r * w.L * w.L / pm

when isMainModule:
  echo "== BC residual order (ε halves) =="
  for kd in [0.8, 1.5, 3.0, 10.0]:
    let L = 100.0
    let d = kd * L / (2 * PI)
    var prevK, prevB = 0.0
    var line = "kd=" & $kd & ":"
    for eps in [0.2, 0.1, 0.05, 0.025]:
      let H = 2 * eps / (2 * PI / L)
      let w = initStokes5(H, d, L)
      let (rk, rb) = w.bcResiduals()
      if prevK > 0:
        line.add "  eps=" & $eps & " kin=" & formatFloat(rk, ffScientific, 2) & " (p=" & formatFloat(log2(prevK/rk), ffDecimal, 2) &
          ") bern=" & formatFloat(rb, ffScientific, 2) & " (p=" & formatFloat(log2(prevB/rb), ffDecimal, 2) & ")"
      else:
        line.add "  eps=" & $eps & " kin=" & formatFloat(rk, ffScientific, 2) & " bern=" & formatFloat(rb, ffScientific, 2)
      prevK = rk; prevB = rb
    echo line
  echo "== Laplace FD residual =="
  for kd in [0.8, 3.0]:
    let w = initStokes5(10.0, kd * 100 / (2*PI), 100)
    echo "kd=", kd, " ", formatFloat(w.laplaceResidual, ffScientific, 2)
  echo "== fixture (for raschii compare) =="
  for (H, d, L) in [(5.0, 12.73, 100.0), (10.0, 47.75, 100.0), (2.0, 159.15, 100.0)]:
    let w = initStokes5(H, d, L)
    let (u, v) = w.vel(13.0, d * 0.8, 0.7)
    echo "FIX ", H, " ", d, " ", L, " c=", formatFloat(w.c, ffDecimal, 12), " eta0=", formatFloat(w.eta(0, 0), ffDecimal, 12),
      " etaHalf=", formatFloat(w.eta(L/2, 0), ffDecimal, 12), " u=", formatFloat(u, ffDecimal, 12), " v=", formatFloat(v, ffDecimal, 12)
