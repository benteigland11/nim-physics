## Cycle 332 prototype: Lagrangian track-shoe shear memory (Janosi-Hanamoto) for tracked vehicles.
## Standalone; not part of src/. Run: nim c -r -d:release cycle332_track_shoe_proto.nim
import std/[math, strformat]

type
  Track[T] = object
    L, b, pitch: T          # patch length, width, shoe pitch
    phase: T                # belt travel modulo pitch
    jx, jy: seq[T]          # per-shoe shear displacement (longitudinal, lateral)
    n: int

proc initTrack[T](L, b, pitch: T): Track[T] =
  result = Track[T](L: L, b: b, pitch: pitch, n: int(round(L / pitch)))
  result.jx = newSeq[T](result.n); result.jy = newSeq[T](result.n)

func shoeX[T](t: Track[T]; k: int): T =
  ## distance of shoe k from the patch front
  t.phase + T(k) * t.pitch

proc advance[T](t: var Track[T]; vb, h: T; vsx: T = 0, vsy: T = 0) =
  ## belt moves rearward at vb; shoes that leave one end re-enter the other with j = 0
  t.phase += vb * h
  while t.phase >= t.pitch:
    t.phase -= t.pitch
    for k in countdown(t.n - 1, 1): (t.jx[k] = t.jx[k-1]; t.jy[k] = t.jy[k-1])
    t.jx[0] = vsx * t.phase / vb; t.jy[0] = vsy * t.phase / vb   # sub-step entry correction
  while t.phase < 0:
    t.phase += t.pitch
    for k in 0 ..< t.n - 1: (t.jx[k] = t.jx[k+1]; t.jy[k] = t.jy[k+1])
    t.jx[t.n-1] = vsx * (t.phase - t.pitch) / vb; t.jy[t.n-1] = vsy * (t.phase - t.pitch) / vb

func tauMax[T](c, p, phi: T): T = c + p * tan(phi)

proc forceX[T](t: Track[T]; c, p, phi, K: T): T =
  ## total longitudinal shear force (positive = tractive, on vehicle)
  for k in 0 ..< t.n:
    let j = abs(t.jx[k])
    result += sgn(t.jx[k]).T * t.b * t.pitch * tauMax(c, p, phi) * (T(1) - exp(-j / K))

func jhClosed[T](c, W, A, phi, K, s, L: T): T =
  let x = s * L / K
  (A * c + W * tan(phi)) * (T(1) - (T(1) - exp(-x)) / x)

proc steadySweep[T](label: string) =
  # sandy loam (Wong 2001 values as used by the tire widget): c = 1720 Pa, phi = 29 deg, K = 0.025 m
  let c = T(1720.0); let phi = T(29.0 * PI / 180.0); let K = T(0.025)
  let L = T(2.67); let b = T(0.38); let W = T(54_000.0)   # one track of an ~11 t vehicle
  let p = W / (b * L)
  var worst = T(0)
  for pitchDiv in [20, 40, 80]:
    for s in [T(0.02), T(0.05), T(0.1), T(0.2), T(0.4), T(0.8)]:
      var tr = initTrack[T](L, b, L / T(pitchDiv))
      let vb = T(5.0); let V = vb * (T(1) - s); let h = T(1.0/240.0)
      var acc = T(0); var cnt = 0
      for step in 0 ..< 240 * 6:
        for k in 0 ..< tr.n: tr.jx[k] += (vb - V) * h
        tr.advance(vb, h, vb - V)
        if step >= 240 * 3: (acc += tr.forceX(c, p, phi, K); inc cnt)
      let fnum = acc / T(cnt)
      let fcl = jhClosed(c, W, b * L, phi, K, s, L)
      let rel = (fnum - fcl) / fcl
      if pitchDiv == 40: worst = max(worst, abs(rel))
      echo &"{label} N={pitchDiv:3} s={s:5.2f} F={fnum:10.1f} JH={fcl:10.1f} rel={rel:+.3e}"
  echo &"{label} worst |rel| at N=40: {worst:.3e}"

proc dynamicLaunch[T](label: string; zeta: T) =
  ## 1-DOF hull + belt-speed DOF, constant sprocket torque, explicit shoe stress with optional
  ## Kelvin-Voigt soil damping c_d = 2 zeta sqrt(k0 m_eff) on shear rate. Reports ringing and energy ledger.
  let c = T(1720.0); let phi = T(29.0 * PI / 180.0); let K = T(0.025)
  let L = T(2.67); let b = T(0.38); let m = T(11_000.0); let W = m * T(9.81) / T(2)
  let p = W / (b * L); let r = T(0.3); let I = T(60.0); let pitch = L / T(40)
  var tr = initTrack[T](L, b, pitch)
  let k0 = tauMax(c, p, phi) * b * L / K         # initial shear stiffness per track
  let mEff = I / (r * r)
  let cd = T(2) * zeta * sqrt(k0 * mEff) / T(tr.n)  # per-shoe damping
  var V, om: T
  let h = T(1.0/240.0)
  var workIn, slipDiss = T(0)
  var vPrev = T(0); var signChanges = 0; var aPrev = T(0)
  let tq = T(6000.0)
  for step in 0 ..< 240 * 20:
    let t = T(step) * h
    let torque = if t < T(10): tq else: T(0)     # drive 10 s then coast with tracks free
    let vb = om * r; let vs = vb - V
    var F = T(0)
    for k in 0 ..< tr.n:
      let j = tr.jx[k]
      F += sgn(j).T * b * pitch * tauMax(c, p, phi) * (T(1) - exp(-abs(j) / K)) + cd * vs
    # two tracks symmetric: hull gets 2F, each belt gets -F r
    V += T(2) * F / m * h
    om += (torque - F * r) / I * h
    workIn += torque * om * h
    slipDiss += F * (om * r - V) * h * T(2)
    for k in 0 ..< tr.n: tr.jx[k] += (om * r - V) * h
    tr.advance(om * r, h)
    let a = (V - vPrev) / h
    if step > 240 * 11 and a * aPrev < 0: inc signChanges
    aPrev = a; vPrev = V
  let ke = T(0.5) * m * V * V + T(2) * T(0.5) * I * om * om
  echo &"{label} zeta={zeta:.2f} V(20s)={V:.4f} m/s  slip-ish={(om*r - V):+.3e}  coast accel sign flips={signChanges}  nan={V.isNaN}"
  echo &"{label}   ledger: workIn(2 tracks)={2*workIn:.1f} J  KE={ke:.1f} J  note: stored shear energy not tracked"

steadySweep[float64]("f64")
steadySweep[float32]("f32")
