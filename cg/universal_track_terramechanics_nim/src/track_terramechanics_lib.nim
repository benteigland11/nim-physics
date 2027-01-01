## Lagrangian track-shoe ring with two-dimensional Janosi-Hanamoto shear,
## trapezoidal contact pressure and Bekker sinkage and compaction.

import std/math

type
  SoilParams*[T: SomeFloat] = object
    ## Standalone Bekker soil; soil functions also accept any object with kc, kPhi and n.
    kc*, kPhi*, n*: T
    c*, phi*, kShear*: T

  ShoeRing*[T: SomeFloat] = object
    ## One track's ground patch. Shear is stored in the track frame (x forward, y left)
    ## as the displacement of the belt surface relative to the ground.
    length*, width*, pitch*: T
    n*: int
    phase*: T
    exitX*, exitY*: T        ## Shear displacement of the last shoe that left the patch
    transitions*: int        ## Number of shoes replaced by the most recent advance
    jx*, jy*: seq[T]

  HighPass*[T: SomeFloat] = object
    ufx*, ufy*: T
    tauF*: T

  ShoeLaw*[T: SomeFloat] = object
    c*, phi*, kShear*: T

func shoeLawFromSoil*[S](soil: S): auto =
  ## Shear law of a deformable soil object exposing c, phi and kShear.
  ShoeLaw[typeof(soil.c)](c: soil.c, phi: soil.phi, kShear: soil.kShear)

func firmShoeLaw*[T: SomeFloat](mu: T; kShear: T = T(0.025)): ShoeLaw[T] =
  ## Cohesionless firm ground with friction coefficient mu.
  ShoeLaw[T](c: T(0), phi: arctan(max(mu, T(0))), kShear: kShear)

func initHighPass*[T: SomeFloat](tauF: T = T(0.5)): HighPass[T] =
  HighPass[T](tauF: tauF)

func updateHighPass*[T: SomeFloat](f: var HighPass[T]; ux, uy, h: T; tauF: T) {.inline.} =
  ## Low-pass update; the high-pass signal is u - uf.
  if tauF > T(0):
    let a = min(T(1), h / tauF)
    f.ufx += (ux - f.ufx) * a
    f.ufy += (uy - f.ufy) * a
  else:
    f.ufx = ux
    f.ufy = uy

func initShoeRing*[T: SomeFloat](length, width, pitch: T): ShoeRing[T] =
  ## Creates a ring of round(length / pitch) shoes. The stored pitch is adjusted to
  ## length / n so that the shoes exactly cover the patch.
  if not (length > T(0) and width > T(0) and pitch > T(0)) or
     classify(length) in {fcNan, fcInf, fcNegInf} or
     classify(width) in {fcNan, fcInf, fcNegInf} or
     classify(pitch) in {fcNan, fcInf, fcNegInf}:
    raise newException(ValueError, "shoe ring dimensions must be finite and positive")
  let count = round(length / pitch)
  if count > T(100_000):
    raise newException(ValueError, "shoe ring has too many shoes")
  let n = max(1, int(count))
  result = ShoeRing[T](length: length, width: width, pitch: length / T(n), n: n,
                       jx: newSeq[T](n), jy: newSeq[T](n))

func shoeXFromFront*[T: SomeFloat](r: ShoeRing[T]; k: int): T {.inline.} =
  ## Distance of shoe centre k from the front of the patch, always within [0, length].
  ## Equal to phase + (k + 0.5) * pitch shifted by a whole pitch when phase >= pitch / 2.
  let offset = if r.phase < T(0.5) * r.pitch: r.phase else: r.phase - r.pitch
  offset + (T(k) + T(0.5)) * r.pitch

func accumulateSlip*[T: SomeFloat](r: var ShoeRing[T]; k: int; ux, uy, h: T) {.inline.} =
  r.jx[k] += ux * h
  r.jy[k] += uy * h

func tauLimit*[T: SomeFloat](law: ShoeLaw[T]; p: T): T {.inline.} =
  if p <= T(0): T(0)
  else: max(T(0), law.c + p * tan(law.phi))

func oneMinusExp[T: SomeFloat](z: T): T {.inline.} =
  if abs(z) < T(1e-4):
    z * (T(1) + z * (T(-0.5) + z * (T(1.0 / 6.0) + z * T(-1.0 / 24.0))))
  else:
    T(1) - exp(-z)

func shoeStress*[T: SomeFloat](law: ShoeLaw[T]; p, jx, jy: T): tuple[tx, ty: T] =
  ## Stress on the track: tau_max(p) (1 - exp(-|j| / K)) along -j. Zero at j = 0 or no load.
  let jm = sqrt(jx * jx + jy * jy)
  if jm <= T(0) or p <= T(0) or law.kShear <= T(0):
    return (T(0), T(0))
  let tm = tauLimit(law, p)
  let f = -tm * oneMinusExp(jm / law.kShear) / jm
  (f * jx, f * jy)

func shoeShearEnergy*[T: SomeFloat](law: ShoeLaw[T]; p, j: T): T =
  ## Integral of the shear stress magnitude from zero to |j|, per unit area [J/m^2].
  let a = abs(j)
  if a <= T(0) or p <= T(0) or law.kShear <= T(0):
    return T(0)
  let z = a / law.kShear
  let tm = tauLimit(law, p)
  if z < T(0.01):
    let series = T(1.0 / 2.0) + z * (T(-1.0 / 6.0) + z * (T(1.0 / 24.0) + z * (T(-1.0 / 120.0) +
                 z * (T(1.0 / 720.0) + z * T(-1.0 / 5040.0)))))
    return tm * a * z * series
  tm * (a - law.kShear * (T(1) - exp(-z)))

func shoeTangentStiffness*[T: SomeFloat](law: ShoeLaw[T]; p, j: T): T {.inline.} =
  ## Radial tangent stiffness per unit area [Pa/m].
  if p <= T(0) or law.kShear <= T(0): T(0)
  else: tauLimit(law, p) * exp(-abs(j) / law.kShear) / law.kShear

func beltOffset*[T: SomeFloat](r: ShoeRing[T]): T {.inline.} =
  ## Signed offset of the centred shoe cells, in [-pitch/2, pitch/2).
  ## phase itself is the belt travel modulo pitch.
  if r.phase < T(0.5) * r.pitch: r.phase
  else: r.phase - r.pitch

func advanceBelt*[T: SomeFloat](r: var ShoeRing[T]; vBelt, h, entryUx, entryUy: T) =
  ## Moves the belt (positive vBelt: ground shoes move rearward) with exact sub-step
  ## entry correction in both directions.
  r.transitions = 0
  if r.n > 0 and vBelt != T(0) and h > T(0):
    let halfPitch = T(0.5) * r.pitch
    var q = r.beltOffset() + vBelt * h
    if vBelt > T(0):
      while q >= halfPitch:
        q -= r.pitch
        let ex = r.jx[r.n - 1]
        let ey = r.jy[r.n - 1]
        r.exitX = ex
        r.exitY = ey
        inc r.transitions
        for k in countdown(r.n - 1, 1):
          r.jx[k] = r.jx[k - 1]
          r.jy[k] = r.jy[k - 1]
        let tEntry = (q + halfPitch) / vBelt
        r.jx[0] = entryUx * tEntry
        r.jy[0] = entryUy * tEntry
    else:
      while q < -halfPitch:
        q += r.pitch
        let ex = r.jx[0]
        let ey = r.jy[0]
        r.exitX = ex
        r.exitY = ey
        inc r.transitions
        for k in 0 ..< r.n - 1:
          r.jx[k] = r.jx[k + 1]
          r.jy[k] = r.jy[k + 1]
        let rear = max(T(0), halfPitch - q)
        let tEntry = rear / (-vBelt)
        r.jx[r.n - 1] = entryUx * tEntry
        r.jy[r.n - 1] = entryUy * tEntry
    r.phase = if q < T(0): q + r.pitch else: q
    if r.phase >= r.pitch:
      r.phase = T(0)

func trapezoidPressure*[T: SomeFloat](load, pitchMoment, length, width, x: T): T =
  ## Linear pressure along the patch; x is measured forward from the patch centre.
  ## Negative values are clamped to zero and the remainder is renormalised to carry load.
  if load <= T(0) or length <= T(0) or width <= T(0):
    return T(0)
  let half = T(0.5) * length
  let xx = clamp(x, -half, half)
  let p0 = load / (length * width)
  let g = T(12) * pitchMoment / (width * length * length * length)
  let left = p0 - g * half
  let right = p0 + g * half
  let raw = max(T(0), p0 + g * xx)
  if left >= T(0) and right >= T(0):
    return raw
  if raw <= T(0):
    return T(0)
  # The remaining support is a triangle. Its integral must equal the original load.
  var kept: T
  if g > T(0):
    let span = right / g
    kept = T(0.5) * span * right
  else:
    let span = left / (-g)
    kept = T(0.5) * span * left
  if kept <= T(0):
    return p0
  p0 * length / kept * raw

func janosiHanamotoTraction*[T: SomeFloat](c, phi, K, W, A, s, L: T): T =
  ## Steady traction under uniform pressure. Signed in s.
  if K <= T(0) or L <= T(0):
    return T(0)
  let x = abs(s) * L / K
  var f: T
  if x < T(0.01):
    # 1 - (1 - exp(-x)) / x = x/2 - x^2/6 + x^3/24 - x^4/120 + ...
    f = x * (T(1.0 / 2.0) + x * (T(-1.0 / 6.0) + x * (T(1.0 / 24.0) + x * (T(-1.0 / 120.0) +
        x * (T(1.0 / 720.0) + x * T(-1.0 / 5040.0))))))
  else:
    f = T(1) - (T(1) - exp(-x)) / x
  let magnitude = (A * c + W * tan(phi)) * f
  if s < T(0): -magnitude else: magnitude

func bekkerTrackSinkage*[T: SomeFloat; S](soil: S; p, width: T): T =
  ## Bekker sinkage z = (p / (kc / width + kPhi))^(1/n).
  if p <= T(0) or width <= T(0):
    return T(0)
  let keq = T(soil.kc) / width + T(soil.kPhi)
  let n = T(soil.n)
  if keq <= T(0) or n <= T(0):
    return T(0)
  pow(p / keq, T(1) / n)

func bekkerTrackCompaction*[T: SomeFloat; S](soil: S; p, width: T): T =
  ## Compaction resistance b (kc / b + kPhi) z^(n+1) / (n+1) [N].
  let z = bekkerTrackSinkage[T, S](soil, p, width)
  if z <= T(0):
    return T(0)
  let keq = T(soil.kc) / width + T(soil.kPhi)
  let n = T(soil.n)
  width * keq * pow(z, n + T(1)) / (n + T(1))

func highPassGuardZeta*[T: SomeFloat](zeta, omega, h: T): T =
  ## Explicit stability guard keeping 2 zeta omega h <= 1.
  if omega <= T(0) or h <= T(0):
    return zeta
  min(zeta, T(0.5) / (omega * h))
