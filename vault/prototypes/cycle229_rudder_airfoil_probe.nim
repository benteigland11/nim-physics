## Cycle 229 (Slice 58 Slot 1) probe (c): does universal-aerodynamics3d-nim evalAirfoil360 fit rudder large-angle loads?
## Ephemeral prototype. Run: nim c -r -d:release --hints:off --path:src vault/prototypes/cycle229_rudder_airfoil_probe.nim
import std/[math, strformat]
import nim_physics

proc cnFoil[T: SomeFloat](p: AirfoilPolar[T]; aDeg: float): tuple[cn, cl, cd: T] =
  let a = T(aDeg * PI / 180.0)
  let (cl, cd, _) = evalAirfoil360(p, a)
  (cl * cos(a) + cd * sin(a), cl, cd)

proc run[T: SomeFloat](label: string) =
  let lam = T(1.801)  # Yoshimura 2005 Table 2 rudder aspect ratio
  let fujii = T(6.13) * lam / (T(2.25) + lam)
  echo &"== {label}: Fujii f_alpha(Lambda=1.801) = {float(fujii):.4f} /rad"
  # symmetric section: alphaStall chosen at 20 deg (Sutulo: Fujii sin form matches nonlinear form at 15-20 deg)
  for stallDeg in [15.0, 20.0, 25.0]:
    let p = AirfoilPolar[T](clAlpha: T(2*PI), alphaZero: T(0), alphaStall: T(stallDeg*PI/180), cd0: T(0.02), cm0: T(0), aspectRatio: lam, oswaldE: T(1.0))
    let slope = finiteWingLiftSlope(T(2*PI), lam, T(1.0))
    echo &"  stall={stallDeg} deg: Prandtl finite-wing slope = {float(slope):.4f} /rad (Fujii {float(fujii):.4f}, ratio {float(slope/fujii):.4f})"
    for aDeg in [5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 45.0, 60.0, 75.0, 90.0, 105.0, 135.0, 180.0]:
      let r = cnFoil(p, aDeg)
      let cnSin = fujii * T(sin(aDeg*PI/180))
      echo &"    alpha={aDeg:6.1f}  CN_airfoil={float(r.cn):8.4f}  CL={float(r.cl):8.4f} CD={float(r.cd):7.4f}  CN_Fujii_sin={float(cnSin):8.4f}  ratio={float(r.cn/cnSin):7.4f}"
  # low aspect ratio clamp check
  let s05 = finiteWingLiftSlope(T(2*PI), T(0.5), T(1.0))
  let s10 = finiteWingLiftSlope(T(2*PI), T(1.0), T(1.0))
  echo &"  finiteWingLiftSlope AR=0.5 -> {float(s05):.4f}, AR=1.0 -> {float(s10):.4f} (AR clamped to >= 1)"
  # continuity scan
  var maxJump: T = 0
  var atDeg = 0.0
  let p = AirfoilPolar[T](clAlpha: T(2*PI), alphaZero: T(0), alphaStall: T(20*PI/180), cd0: T(0.02), cm0: T(0), aspectRatio: lam, oswaldE: T(1.0))
  var prev = cnFoil(p, -180.0).cn
  var a = -180.0 + 0.05
  while a <= 180.0:
    let c = cnFoil(p, a).cn
    if abs(c - prev) > maxJump:
      maxJump = abs(c - prev)
      atDeg = a
    prev = c
    a += 0.05
  echo &"  max |dCN| per 0.05 deg over [-180,180] = {float(maxJump):.5f} near {atDeg:.2f} deg"

run[float64]("f64")
run[float32]("f32")
