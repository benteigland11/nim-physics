## Cycle 333 probes for Slice 84 (tracked vehicles): OQ-S84-1 damping vs implicit, OQ-S84-3 pressure, OQ-S84-4 pivot moment.
## Standalone; not part of src/. Run: nim c -r -d:release cycle333_track_probes.nim
import std/[math, strformat]

type Track[T] = object
  L, b, pitch, phase: T
  n: int
  jx, jy, p: seq[T]           # shear displacement and per-shoe pressure (set per position)

proc initTrack[T](L, b: T; n: int): Track[T] =
  result = Track[T](L: L, b: b, pitch: L / T(n), n: n)
  result.jx = newSeq[T](n); result.jy = newSeq[T](n); result.p = newSeq[T](n)

func xFront[T](t: Track[T]; k: int): T = t.phase + T(k) * t.pitch   # distance from patch front

proc advance[T](t: var Track[T]; vb, h, vsx, vsy: T) =
  t.phase += vb * h
  while t.phase >= t.pitch:
    t.phase -= t.pitch
    for k in countdown(t.n - 1, 1): (t.jx[k] = t.jx[k-1]; t.jy[k] = t.jy[k-1])
    t.jx[0] = vsx * t.phase / vb; t.jy[0] = vsy * t.phase / vb
  while t.phase < 0:
    t.phase += t.pitch
    for k in 0 ..< t.n - 1: (t.jx[k] = t.jx[k+1]; t.jy[k] = t.jy[k+1])
    t.jx[t.n-1] = vsx * (t.phase - t.pitch) / vb; t.jy[t.n-1] = vsy * (t.phase - t.pitch) / vb

func jhClosed[T](c, W, A, phi, K, s, L: T): T =
  let x = s * L / K
  (A * c + W * tan(phi)) * (T(1) - (T(1) - exp(-x)) / x)

# ---------------- OQ-S84-1: explicit+KV damping vs linearised implicit belt-shear solve ----------------
proc launch[T](label: string; mode: int; zeta, h: T): tuple[flips: int; amp, steadyErr, vEnd: T; nan: bool] =
  ## mode 0 explicit (+ Kelvin-Voigt zeta), mode 1 linearised backward-Euler on shear force (no KV).
  ## Symmetric 2-track vehicle, sandy loam, drive 8 s at constant torque vs compaction resistance, then
  ## hold the belt speed fixed for 4 s (steady slip -> compare with closed form), then cut torque and coast.
  let c = T(1720); let phi = T(29.0*PI/180); let K = T(0.025)
  let L = T(2.67); let b = T(0.38); let m = T(11000); let W = m * T(9.81) / T(2)
  let pUni = W / (b * L); let tm = c + pUni * tan(phi)
  let r = T(0.3); let I = T(60); let n = 40
  var tr = initTrack[T](L, b, n)
  let Rc = T(0.06) * W                       # per-track compaction resistance stand-in (~6 % of load)
  let k0 = tm * b * L / K; let mEff = I / (r*r)
  let cd = T(2) * zeta * sqrt(k0 * mEff)     # total KV damping per track (on slip rate)
  var V, om: T
  var flips = 0; var prevU = T(0); var amp = T(0); var steadyAcc = T(0); var steadyN = 0
  let nSteps = int(T(22) / h)
  var uf = T(0); let tauF = T(0.5)
  var vbHold = T(0)
  result.nan = false
  for step in 0 ..< nSteps:
    let t = T(step) * h
    let phaseId = (if t < T(8): 0 elif t < T(16): 1 else: 2)
    let torque = (if phaseId == 0: T(2500) else: T(0))
    let resist = Rc * tanh(V / T(0.05))
    # shear force and tangent stiffness at current j
    var F0, kT: T
    for k in 0 ..< n:
      let j = tr.jx[k]; let e = exp(-abs(j) / K)
      F0 += sgn(j).T * b * tr.pitch * tm * (T(1) - e)
      kT += b * tr.pitch * tm * e / K
    var u1: T
    if phaseId == 1:
      if vbHold == 0: vbHold = om * r
      # prescribed belt speed: only hull is dynamic
      let uStar = vbHold - (V + h * (T(2)*F0 - resist) / m)
      u1 = (if mode == 1: uStar / (T(1) + h*h*kT*T(2)/m) else: uStar)
      let u0 = vbHold - V
      let F = (if mode == 1: F0 + kT*h*u1 elif mode == 2: F0 + cd*(u0 - uf) else: F0 + cd*u0)
      uf += (u0 - uf) * h / tauF
      V += h * (T(2)*F - resist) / m
      om = vbHold / r
      u1 = om*r - V
      if t > T(12): (steadyAcc += (om*r - V) / (om*r); inc steadyN)
    else:
      let u0 = om*r - V
      if mode == 1:
        let uStar = u0 + h * (torque*r/I + resist/m - F0*(r*r/I + T(2)/m))
        u1 = uStar / (T(1) + h*h*kT*(r*r/I + T(2)/m))
        let F = F0 + kT*h*u1
        V += h * (T(2)*F - resist) / m
        om += h * (torque - F*r) / I
      else:
        let F = (if mode == 2: F0 + cd*(u0 - uf) else: F0 + cd*u0)
        uf += (u0 - uf) * h / tauF
        V += h * (T(2)*F - resist) / m
        om += h * (torque - F*r) / I
      u1 = om*r - V
    for k in 0 ..< n: tr.jx[k] += u1 * h
    tr.advance(om*r, h, u1, T(0))
    if V.isNaN or om.isNaN: (result.nan = true; break)
    if phaseId == 2 and t > T(16.2):
      if u1 * prevU < 0: inc flips
      amp = max(amp, abs(u1))
    prevU = u1
  result.flips = flips; result.amp = amp; result.vEnd = V
  # steady-slip check at the held belt speed: 2F = resist -> compare mean slip with closed-form inversion
  let sMean = steadyAcc / T(max(steadyN, 1))
  let fNeed = Rc / T(2)                               # resist is for the whole vehicle
  let fAtS = jhClosed(c, W, b*L, phi, K, sMean, L)
  result.steadyErr = (fAtS - fNeed) / fNeed

proc probe1[T](label: string) =
  for h in [T(1.0/60), T(1.0/120), T(1.0/240), T(1.0/480)]:
    for (mode, z) in [(0, 0.0), (0, 0.3), (0, 1.0), (1, 0.0), (2, 0.3), (2, 1.0)]:
      let rr = launch[T](label, mode, T(z), h)
      let name = (if mode == 0: &"explicit KV zeta={z:.1f}" elif mode == 2: &"highpass   zeta={z:.1f}" else: "implicit BE         ")
      echo &"{label} h=1/{int(round(1/h)):3} {name} coast flips={rr.flips:4} max|u|coast={rr.amp:.3e} steadyErr={rr.steadyErr:+.3e} V(22s)={rr.vEnd:.4f} nan={rr.nan}"

# ---------------- OQ-S84-3: uniform vs road-wheel-peaked pressure ----------------
proc probe3[T](label: string) =
  let c = T(1720); let phi = T(29.0*PI/180); let K = T(0.025)
  let L = T(2.67); let b = T(0.38); let W = T(54000)
  let n = 80; let nWheels = 5
  for sharp in [T(0), T(1), T(3)]:
    # peaked profile: p(x) ~ 1 + sharp*sum of squared-cosine bumps centred under road wheels, normalised to W
    var tr = initTrack[T](L, b, n)
    var line = &"{label} peak={sharp:.0f}:"
    for s in [T(0.02), T(0.1), T(0.4)]:
      let vb = T(5); let V = vb*(T(1)-s); let h = T(1.0/240)
      for k in 0 ..< n: (tr.jx[k] = 0)
      tr.phase = 0
      var acc = T(0); var cnt = 0
      for step in 0 ..< 240*6:
        for k in 0 ..< n: tr.jx[k] += (vb - V) * h
        tr.advance(vb, h, vb - V, T(0))
        if step >= 240*3:
          var wsum = T(0); var f = T(0)
          var w = newSeq[T](n)
          for k in 0 ..< n:
            let x = tr.xFront(k) + tr.pitch/2
            var bump = T(0)
            for wi in 0 ..< nWheels:
              let xc = L * (T(wi) + T(0.5)) / T(nWheels)
              let d = (x - xc) / (L / T(nWheels)) * T(PI)
              bump += (if abs(d) < T(PI/2): cos(d)^2 else: T(0))
            w[k] = T(1) + sharp*bump; wsum += w[k]
          for k in 0 ..< n:
            let p = W * w[k] / wsum / (b * tr.pitch)
            f += b * tr.pitch * (c + p*tan(phi)) * (T(1) - exp(-abs(tr.jx[k])/K))
          acc += f; inc cnt
      let fcl = jhClosed(c, W, b*L, phi, K, s, L)
      line &= &"  s={s:.2f} F/F_JH={acc/T(cnt)/fcl:.5f}"
    echo line
  # Bekker sinkage sensitivity for peaked pressure (sandy loam kc=5270, kphi=1515000, n=0.7)
  let kc = T(5270); let kphi = T(1515000); let nb = T(0.7); let pAvg = W/(b*L)
  for ratio in [T(1), T(2), T(3)]:
    let z = pow(pAvg*ratio / (kc/b + kphi), T(1)/nb)
    echo &"{label} Bekker sinkage at p = {ratio:.0f}x mean: z = {z*1000:.2f} mm"

# ---------------- OQ-S84-4: pivot turn moment vs mu W L / 4 ----------------
proc probe4[T](label: string) =
  ## Two tracks at +/-B/2, hull yawing at Omega about its centre, belts counter-rotating at
  ## v_b = Omega*B/2 (no longitudinal slip) or braked (v_b = 0, both slip components).
  ## Firm ground: tau = mu*p*(1-exp(-|j|/K)); stress opposite the 2D shear vector.
  let L = T(2.67); let B = T(2.2); let b = T(0.38); let W = T(108000); let mu = T(0.5)
  let n = 80; let Om = T(0.5); let h = T(1.0/240)
  let ref0 = mu * W * L / T(4)
  # exact saturated Coulomb moment for the braked case: integral of mu*p*|r| over both patches
  var refBraked = T(0)
  block:
    let m = 400
    for i in 0 ..< m:
      let x = -L/T(2) + (T(i)+T(0.5))*L/T(m)
      refBraked += T(2) * mu * (W/T(2)) / L * (L/T(m)) * sqrt(x*x + B*B/T(4))
  for K in [T(0.002), T(0.025), T(0.1)]:
    for braked in [false, true]:
      var trs = [initTrack[T](L, b, n), initTrack[T](L, b, n)]
      let vb = (if braked: T(0) else: Om*B/T(2))
      var mAcc = T(0); var cnt = 0
      for step in 0 ..< 240*4:
        var mz = T(0)
        for side in 0 .. 1:
          let ySide = (if side == 0: B/T(2) else: -B/T(2))
          let vbS = (if side == 0: vb else: -vb)          # left belt forward, right backward relative
          template tr: untyped = trs[side]
          for k in 0 ..< n:
            let xF = tr.xFront(k) + tr.pitch/T(2)
            let x = L/T(2) - (if vbS >= 0: xF else: L - xF)   # body-frame x of the shoe
            # hull velocity at shoe (yaw Omega about z): v = Omega x (-y, x)
            let vhx = -Om*ySide; let vhy = Om*x
            # belt surface velocity relative to hull at ground is -vbS along x (moving rearward when driving)
            let usx = T(0) - vbS - vhx        # track-surface velocity minus ground (ground at rest): belt minus hull-point
            let usy = T(0) - vhy
            tr.jx[k] += usx*h; tr.jy[k] += usy*h
            let jm = sqrt(tr.jx[k]^2 + tr.jy[k]^2)
            if jm > 0:
              let p = (W/T(2)) / L      # line load
              let tau = mu * p * tr.pitch * (T(1) - exp(-jm/K))
              let fx = -tau * tr.jx[k]/jm; let fy = -tau * tr.jy[k]/jm
              mz += x*fy - ySide*fx
          if vb != 0: tr.advance(abs(vbS), h, T(0), T(0))
        if step >= 240*2: (mAcc += mz; inc cnt)
      let mMean = abs(mAcc/T(cnt))
      let refUse = (if braked: refBraked else: ref0)
      echo &"{label} K={K:.3f} {(if braked: \"braked  \" else: \"pivot   \")} M={mMean:10.1f} ref={refUse:10.1f} ratio={mMean/refUse:.5f}"
  echo &"{label} (mu W L/4 = {ref0:.1f}; braked saturated Coulomb integral = {refBraked:.1f})"

probe1[float64]("f64"); probe1[float32]("f32")
