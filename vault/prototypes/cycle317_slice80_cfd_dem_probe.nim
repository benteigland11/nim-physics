## Slice 80 probes (Cycle 317): unresolved CFD-DEM drag integration, exchange exactness, projection form.
## P1 single-grain settling with frozen-coefficient semi-implicit drag (dt sweep) vs Stokes / Schiller-Naumann.
## P2 two-way exchange: trilinear sample/deposit momentum residual (f32/f64) + planted control;
##    grain-only implicit vs pairwise-exact (Citardauq widget) over density ratios.
## P3 1D column: constant-coefficient vs face-eps projection; bed pressure drop vs Ergun, U_mf vs Wen-Yu.
import std/[math, random, strformat]
import cg/universal_fluid_coupling3d_nim/src/fluid_coupling3d_lib as fc

const g = 9.81

proc cdSN(re: float): float =
  if re < 1e-12: 0.0 elif re < 1000: 24.0/re*(1+0.15*pow(re,0.687)) else: 0.44

proc betaSN(rhoF, mu, d, slip: float): float =
  ## linear drag coefficient: F = beta * slip   (Schiller-Naumann)
  let re = rhoF*slip*d/mu
  3*PI*mu*d*(1+0.15*pow(re,0.687))

proc vtSN(rhoP, rhoF, mu, d: float): float =
  let m = rhoP*PI*d*d*d/6; let fb = (rhoP-rhoF)/rhoP*m*g
  var lo = 0.0; var hi = 100.0
  for _ in 0..200:
    let mid = 0.5*(lo+hi)
    if betaSN(rhoF,mu,d,mid)*mid > fb: hi = mid else: lo = mid
  0.5*(lo+hi)

proc p1() =
  echo "## P1 settling (glass rhoP=2500 in water rhoF=1000 mu=1e-3)"
  let rhoP = 2500.0; let rhoF = 1000.0; let mu = 1e-3
  for d in [5e-5, 2e-4, 1e-3]:
    let m = rhoP*PI*d*d*d/6; let gb = (rhoP-rhoF)/rhoP*g
    let vSt = (rhoP-rhoF)*g*d*d/(18*mu); let vt = vtSN(rhoP,rhoF,mu,d)
    let tau = rhoP*d*d/(18*mu)
    for dt in [1.0/60, 1.0/240, 1.0/1000, 1.0/5000]:
      var v = 0.0; var vmax = 0.0; var expl = 0.0; var explBad = false
      let nsteps = int(max(20*tau, 0.5)/dt) + 10
      for _ in 0..<nsteps:
        let b = betaSN(rhoF,mu,d,abs(v))
        v = (v + dt*gb)/(1 + dt*b/m); vmax = max(vmax, v)
        let be = betaSN(rhoF,mu,d,abs(expl))
        expl = expl + dt*(gb - be/m*expl)
        if not (expl.classify.ord in {fcNormal.ord, fcZero.ord}) or abs(expl) > 10*vt: explBad = true
      echo &"  d={d*1e3:.2f}mm tau={tau*1e3:.3f}ms Re_t={rhoF*vt*d/mu:.3g} vStokes={vSt:.4g} vSN={vt:.4g} dt={dt:.5f}: semi-impl v={v:.6g} err={(v-vt)/vt*100:.2e}% overshoot={(vmax-vt)/vt*100:.2e}% explicit={(if explBad: \"DIVERGED\" else: \"ok\")}"

proc trilin(x: float; n: int; i0: var int; w: var array[2, float]) =
  ## 1D linear weights on cell centres of unit cells
  let s = clamp(x - 0.5, 0.0, float(n-1) - 1e-9)
  i0 = int(floor(s)); let f = s - float(i0)
  w = [1-f, f]

proc p2exact[T: SomeFloat](planted: bool): float =
  var rng = initRand(80)
  const n = 6
  let rhoF = T(1000); let h = T(1)
  var u = newSeq[array[3,T]](n*n*n); var mf = newSeq[T](n*n*n)
  for c in 0..<u.len:
    u[c] = [T(rng.rand(1.0)-0.5), T(rng.rand(1.0)-0.5), T(rng.rand(1.0)-0.5)]
    mf[c] = rhoF*h*h*h*T(0.5+0.5*rng.rand(1.0))
  var p0: array[3, float]
  for c in 0..<u.len:
    for k in 0..2: p0[k] += float(mf[c])*float(u[c][k])
  let np = 200
  var pos = newSeq[array[3,float]](np); var vp = newSeq[array[3,T]](np); var mp = newSeq[T](np)
  for i in 0..<np:
    pos[i] = [rng.rand(float(n)), rng.rand(float(n)), rng.rand(float(n))]
    vp[i] = [T(0), T(0), T(0)]; mp[i] = T(0.002 + 0.01*rng.rand(1.0))
  for i in 0..<np:
    for k in 0..2: p0[k] += float(mp[i])*float(vp[i][k])
  let dt = T(0.01); let beta = T(0.05)
  for i in 0..<np:
    var ix, iy, iz: int; var wx, wy, wz: array[2, float]
    trilin(pos[i][0], n, ix, wx); trilin(pos[i][1], n, iy, wy); trilin(pos[i][2], n, iz, wz)
    var uf: array[3,T]
    for a in 0..1:
      for b in 0..1:
        for cc in 0..1:
          let c = (ix+a) + n*((iy+b) + n*(iz+cc)); let ww = T(wx[a]*wy[b]*wz[cc])
          for k in 0..2: uf[k] += ww*u[c][k]
    var dv: array[3,T]
    for k in 0..2:
      let vn = (vp[i][k] + dt*beta/mp[i]*uf[k])/(T(1) + dt*beta/mp[i])
      dv[k] = vn - vp[i][k]; vp[i][k] = vn
    for a in 0..1:
      for b in 0..1:
        for cc in 0..1:
          let c = (ix+a) + n*((iy+b) + n*(iz+cc))
          var ww = T(wx[a]*wy[b]*wz[cc])
          if planted and i == 0 and a == 0 and b == 0 and cc == 0: ww = ww*T(1.001)
          for k in 0..2: u[c][k] -= ww*mp[i]*dv[k]/mf[c]
  var p1v: array[3, float]; var pmag = 0.0
  for c in 0..<u.len:
    for k in 0..2: p1v[k] += float(mf[c])*float(u[c][k]); pmag += abs(float(mf[c])*float(u[c][0]))
  for i in 0..<np:
    for k in 0..2: p1v[k] += float(mp[i])*float(vp[i][k])
  var r = 0.0
  for k in 0..2: r = max(r, abs(p1v[k]-p0[k]))
  r / pmag

proc p2pair() =
  echo "## P2b one grain vs its cell fluid parcel (linear drag), 1 step: grain-only implicit vs pairwise exact (widget)"
  for (name, ratio) in [("sand/water eps.4", 3.75), ("sand/water eps.9", 0.29), ("sand/air eps.4", 3300.0), ("sand/air eps.9", 260.0)]:
    let mf = 1.0; let mp = ratio*mf
    for dtb in [0.1, 1.0, 10.0, 100.0]:   # dt*beta/mp
      let beta = dtb*mp  # dt = 1
      let uf0 = 1.0; let vp0 = 0.0
      # grain-only implicit, fluid takes opposite impulse
      let vp1 = (vp0 + beta/mp*uf0)/(1 + beta/mp)
      let uf1 = uf0 - mp*(vp1-vp0)/mf
      let relA = (uf1 - vp1)/(uf0 - vp0)
      let keA = 0.5*mf*uf1*uf1 + 0.5*mp*vp1*vp1 - 0.5*mf*uf0*uf0
      let imp = fc.evalPorousRigidDarcyImpulse(fc.fcVec3(uf0,0.0,0.0), fc.fcVec3(vp0,0.0,0.0), fc.zeroFcVec3[float](),
                 mf, 1.0/mp, 0.0, 1.0, beta/mf, 0.0)
      let uf2 = uf0 + imp.impFluid.x/mf; let vp2 = vp0 + imp.impSolid.x/mp
      let relB = (uf2 - vp2)/(uf0 - vp0)
      let keB = 0.5*mf*uf2*uf2 + 0.5*mp*vp2*vp2 - 0.5*mf*uf0*uf0
      echo &"  {name:18} dt*beta/mp={dtb:6.1f}: grain-only rel={relA:+.4g} dKE={keA:+.3g} | pairwise rel={relB:+.4g} dKE={keB:+.3g} momErr={abs(mf*uf2+mp*vp2-mf*uf0):.1e}"

proc ergunDp(U, eps, d, rhoF, mu: float): float =
  150*mu*(1-eps)^2*U/(eps^3*d*d) + 1.75*rhoF*(1-eps)*U*U/(eps^3*d)

proc diFeliceF(slipInter, eps, d, rhoF, mu: float): float =
  ## force on one grain from interstitial slip (Di Felice 1994)
  let re = max(rhoF*eps*abs(slipInter)*d/mu, 1e-12)
  let cd = (0.63 + 4.8/sqrt(re))^2
  let chi = 3.7 - 0.65*exp(-((1.5 - log10(re))^2)/2)
  0.5*cd*rhoF*PI*d*d/4*eps*eps*abs(slipInter)*slipInter*pow(eps, -chi)

proc gidaspowF(slipInter, eps, d, rhoF, mu: float): float =
  ## Gidaspow (1994): Ergun for eps < 0.8, Wen-Yu above; force on one grain from interstitial slip.
  let vp = PI*d*d*d/6
  let beta = if eps < 0.8:
      150*(1-eps)^2*mu/(eps*d*d) + 1.75*(1-eps)*rhoF*abs(slipInter)/d
    else:
      let re = max(eps*rhoF*abs(slipInter)*d/mu, 1e-12)
      let cd = (if re < 1000: 24/re*(1+0.15*pow(re,0.687)) else: 0.44)
      0.75*cd*eps*(1-eps)*rhoF*abs(slipInter)/d*pow(eps,-2.65)
  ## beta is per unit mixture volume multiplying interstitial slip; one grain gets beta*vp/(1-eps)
  beta*vp/(1-eps)*slipInter

var useGidaspow = false
proc column(U, epsBed, d, rhoF, mu: float; faceEps: bool; maxDiv: var float): float =
  ## 1D column, nz cells, bed in cells [4, 4+nb). Solve the projection for face velocities with a
  ## tridiagonal (Thomas) solve of d/dz(e_f dp/dz) = d/dz(e_f u*) and return bed dP from drag.
  const nz = 40; const nb = 16; let h = 0.01
  var eps = newSeq[float](nz)
  for i in 0..<nz: eps[i] = (if i >= 4 and i < 4+nb: epsBed else: 1.0)
  var ef = newSeq[float](nz+1)          # face eps (faces 0..nz)
  for f in 0..nz:
    ef[f] = (if f == 0: eps[0] elif f == nz: eps[nz-1] else: 0.5*(eps[f-1]+eps[f]))
    if not faceEps: ef[f] = 1.0
  var us = newSeq[float](nz+1)          # predicted face velocity: all U (a crude guess)
  for f in 0..nz: us[f] = U
  # inflow face 0 fixed: e_f u = U (faceEps) or u = U; outflow top: p = 0 at ghost (open).
  let inflow = (if faceEps: U/ef[0] else: U)
  us[0] = inflow
  var a, b, c, r: seq[float]
  a.setLen(nz); b.setLen(nz); c.setLen(nz); r.setLen(nz)
  for i in 0..<nz:
    let wl = (if i == 0: 0.0 else: ef[i]); let wr = ef[i+1]
    a[i] = -wl; c[i] = -wr; b[i] = wl + wr
    if i == nz-1: b[i] = wl + 2*wr; c[i] = 0   # Dirichlet p=0 at top boundary (half cell)
    r[i] = -(ef[i+1]*us[i+1] - ef[i]*us[i])*h  # scaled: -(div) so p acts as phi
  for i in 1..<nz:
    let m = a[i]/b[i-1]; b[i] -= m*c[i-1]; r[i] -= m*r[i-1]
  var phi = newSeq[float](nz)
  phi[nz-1] = r[nz-1]/b[nz-1]
  for i in countdown(nz-2, 0): phi[i] = (r[i] - c[i]*phi[i+1])/b[i]
  var uf = newSeq[float](nz+1)
  uf[0] = inflow
  for f in 1..nz-1: uf[f] = us[f] - (phi[f]-phi[f-1])/h
  uf[nz] = us[nz] - (0.0 - phi[nz-1])/(0.5*h)
  maxDiv = 0
  for i in 0..<nz: maxDiv = max(maxDiv, abs(ef[i+1]*uf[i+1] - ef[i]*uf[i])/U)
  # drag force per area summed over bed cells; grain number per cell volume = (1-eps)/Vp
  let vp = PI*d*d*d/6
  var dp = 0.0
  for i in 4..<4+nb:
    let uc = 0.5*(uf[i]+uf[i+1])
    dp += (1-eps[i])/vp*(if useGidaspow: gidaspowF(uc, eps[i], d, rhoF, mu) else: diFeliceF(uc, eps[i], d, rhoF, mu))*h/eps[i]  # model A: -eps dp/dz = f
  dp

proc p3() =
  echo "## P3 1D column: glass beads d=0.5mm rhoP=2500 in water, bed eps=0.45, L=0.16m"
  let d = 5e-4; let rhoF = 1000.0; let mu = 1e-3; let rhoP = 2500.0; let eps = 0.45; let L = 0.16
  let w = (rhoP-rhoF)*(1-eps)*g*L
  let ar = rhoF*(rhoP-rhoF)*g*d*d*d/(mu*mu)
  let umfWY = (sqrt(33.7*33.7 + 0.0408*ar) - 33.7)*mu/(rhoF*d)
  var lo = 1e-6; var hi = 1.0
  for _ in 0..100:
    let mid = 0.5*(lo+hi)
    if ergunDp(mid, eps, d, rhoF, mu)*L > w: hi = mid else: lo = mid
  let umfErgun = 0.5*(lo+hi)
  echo &"  W/A={w:.1f} Pa  U_mf Wen-Yu={umfWY*1e3:.3f} mm/s  U_mf Ergun(eps=.45)={umfErgun*1e3:.3f} mm/s"
  for faceEps in [false, true]:
    var md = 0.0
    for fr in [0.25, 0.5, 1.0]:
      let U = fr*umfWY
      let dp = column(U, eps, d, rhoF, mu, faceEps, md)
      let de = ergunDp(U, eps, d, rhoF, mu)*L
      echo &"  {(if faceEps: \"face-eps\" else: \"const  \")} U={fr:.2f}Umf: dP={dp:.2f} Ergun={de:.2f} ratio={dp/de:.3f} max|div(eps u)|/U={md:.2e}"
    lo = 1e-6; hi = 1.0
    for _ in 0..100:
      let mid = 0.5*(lo+hi)
      if column(mid, eps, d, rhoF, mu, faceEps, md) > w: hi = mid else: lo = mid
    let umf = 0.5*(lo+hi)
    echo &"  {(if faceEps: \"face-eps\" else: \"const  \")} U_mf(model)={umf*1e3:.3f} mm/s  vs Wen-Yu {(umf/umfWY-1)*100:+.1f}%  vs Ergun {(umf/umfErgun-1)*100:+.1f}%"

when isMainModule:
  p1()
  echo "## P2a exchange momentum residual (relative): f64=", p2exact[float64](false), " f32=", p2exact[float32](false),
       " planted(f64, one weight x1.001)=", p2exact[float64](true)
  p2pair()
  p3()
  useGidaspow = true
  echo "## P3b same column, Gidaspow (Ergun below eps 0.8) closure"
  p3()
