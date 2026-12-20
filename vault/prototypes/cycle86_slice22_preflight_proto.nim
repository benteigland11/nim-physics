## Cycle 86 (Slot 2) — Build Slice 22 Combined Pre-Flight Verification Prototype
## Tests combined interactions of Note 085 (multi-phase thermal + liquid-liquid interfacial
## Hu-Adams CSS / Marangoni) and Note 086 (mushy-zone Darcy-Brinkman + multi-physics CFL)
## against the LIVE Slice 21 codebase (src/nim_physics/fluid/*), exposing integration traps.
##
##   T1  Live Slice 21 free-surface CSS on an immersed liquid-liquid droplet (interfacial absence)
##       + mass-weighted vs Hu-Adams volume-weighted CSS at rho ratio 1 and 10
##   T2  Coexistence of free-surface CSS (delta = 2|grad1|/Xi1) and liquid-liquid interfacial CSS
##       (delta = |g|/Xi1) on a droplet floating at a free surface & triple junction
##   T3  Live applyThermalImplicitPcg on a multi-phase composite slab (10:1 k, 5:1 rho, 8:1 cp)
##       + mixed latent heat isolated enthalpy conservation + disabled-phase insulation trap
##       + per-phase liquidFrac meaning (L = 0) for Carman-Kozeny
##   T4  Darcy-Brinkman: monolithic +m*dt*alpha_D viscosity PCG diagonal vs operator split;
##       standalone Citardauq arrest without rheology; per-phase rest density in alpha_D
##   T5  Two-way porous fluid-rigid drag: GS vs count-scaled Jacobi, momentum/angular/energy,
##       per-body neighbor count N_B (not total dbCount), mushy drag against STATIC frame
##   T6  Multi-physics CFL: capillary / Marangoni / buoyancy, f64/f32 nSub parity, maxSub clamp
##   T7  Combined multi-phase mushy-zone + interfacial tension/Marangoni + buoyancy + CFL
##       end-to-end explicit droplet sim: stability, ser == T1 == T4 == T8 bitwise, 0 allocs

import std/[math, strformat, strutils]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/fluid/kernels
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/fluid/pbf_solver
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool

type
  Sym3[T] = SymMat3[T]

func mulS[T](m: Sym3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  vec3(m.xx * v.x + m.xy * v.y + m.xz * v.z,
       m.xy * v.x + m.yy * v.y + m.yz * v.z,
       m.xz * v.x + m.yz * v.y + m.zz * v.z)

func projTensor[T](n: Vec3[T]; s: T): Sym3[T] {.inline.} =
  Sym3[T](xx: s * (T(1) - n.x * n.x), xy: -s * n.x * n.y, xz: -s * n.x * n.z,
          yy: s * (T(1) - n.y * n.y), yz: -s * n.y * n.z, zz: s * (T(1) - n.z * n.z))

func addS[T](a, b: Sym3[T]): Sym3[T] {.inline.} =
  Sym3[T](xx: a.xx + b.xx, xy: a.xy + b.xy, xz: a.xz + b.xz,
          yy: a.yy + b.yy, yz: a.yz + b.yz, zz: a.zz + b.zz)

func vlen[T](v: Vec3[T]): T {.inline.} = sqrt(dot(v, v))
func e3[T](v: Vec3[T]): string = &"({float(v.x):.3e},{float(v.y):.3e},{float(v.z):.3e})"

proc bruteNbrs[T](pos: openArray[Vec3[T]]; h: T): seq[seq[int32]] =
  result = newSeq[seq[int32]](pos.len)
  for i in 0 ..< pos.len:
    for j in 0 ..< pos.len:
      if j != i and lengthSq(pos[i] - pos[j]) < h * h:
        result[i].add(int32(j))

# ---------------------------------------------------------------------------------------------
# T1: immersed droplet: live free-surface CSS vs interfacial CSS
# ---------------------------------------------------------------------------------------------
proc runT1[T: SomeFloat](label: string; rhoRatio: T): tuple[liveFx, liveSum, volRad, massRad, volSum, intSum, intRad: float] =
  let sp = T(0.05)
  let h = T(2.1) * sp
  let kern = initFluidKernel[T](h, fkWendlandC2)
  let L = T(0.70)
  let n = 14
  let dx = L / T(n)
  let R = T(0.18)
  let c = vec3(L / T(2), L / T(2), L / T(2))
  var cfg = defaultPbfConfig[T](sp)
  cfg.restDensity = T(1000)
  var f = initPbfFluid[T](cfg, 4096)
  var ph0 = FluidPhaseDef[T](restDensity: T(1000))
  var ph1 = FluidPhaseDef[T](restDensity: T(1000) * rhoRatio)
  ph0.marangoni = defaultMarangoni[T]()
  ph1.marangoni = defaultMarangoni[T]()
  ph0.marangoni.kind = mkConservativeCss
  ph1.marangoni.kind = mkConservativeCss
  ph0.marangoni.sigmaT = T(-0.001)
  ph1.marangoni.sigmaT = T(-0.001)
  ph0.marangoni.tRef = T(300)
  ph1.marangoni.tRef = T(300)
  discard f.addFluidPhase(ph0)
  discard f.addFluidPhase(ph1)
  for ix in 0 ..< n:
    for iy in 0 ..< n:
      for iz in 0 ..< n:
        let p = vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
        let inside = length(p - c) < R
        f.addFluidParticle(p, zeroVec3[T](), if inside: 1'u16 else: 0'u16)
  let nf = f.pos.len
  f.initThermalState(T(300))
  for i in 0 ..< nf:
    f.setParticleTemperature(i, T(300) + T(100) * (f.pos[i].x - c.x))
  f.reserveFluidScratch(nf, 0, 0)
  f.prepareFluidNeighbors()
  # geometric SPH volume V_j = V0 / phi_j (phi_j = rho_j / rho0_phase)
  var vol = newSeq[T](nf)
  template pdel0(a, b: Vec3[T]): Vec3[T] =
    var r = a - b
    if r.x > T(0.5) * L: r.x -= L
    elif r.x < T(-0.5) * L: r.x += L
    if r.y > T(0.5) * L: r.y -= L
    elif r.y < T(-0.5) * L: r.y += L
    if r.z > T(0.5) * L: r.z -= L
    elif r.z < T(-0.5) * L: r.z += L
    r
  for i in 0 ..< nf:
    var sW = evalW(kern, T(0))
    for j in 0 ..< nf:
      if j != i:
        let rr = length(pdel0(f.pos[i], f.pos[j]))
        if rr < h: sW += evalW(kern, rr)
    vol[i] = T(1) / sW
  # ---- live Slice 21 free-surface CSS Marangoni
  computeSurfaceUnityGrad(f, true, nil)
  var maxG = T(0)
  applyMarangoniCss(f, T(1), true, nil)
  var liveF = zeroVec3[T]()
  var liveSum = T(0)
  var dropLive = zeroVec3[T]()
  var dropLiveAbs = T(0)
  var ifaceLiveAbs = T(0)
  for i in 0 ..< nf:
    let fi = f.vel[i] * f.pMass[i]
    liveF = liveF + fi
    liveSum += vlen(fi)
    let dd = length(f.pos[i] - c)
    if f.phaseId[i] == 1: dropLive = dropLive + fi; dropLiveAbs += vlen(fi)
    if abs(dd - R) < h: ifaceLiveAbs += vlen(fi)
  for i in 0 ..< nf:
    f.vel[i] = zeroVec3[T]()
    let g = vec3(f.scratch.surfGrad1X[i], f.scratch.surfGrad1Y[i], f.scratch.surfGrad1Z[i])
    if f.phaseId[i] == 1 and length(g) > maxG: maxG = length(g)

  # ---- brute-force periodic neighbor list (periodic cube, minimum image)
  template pdel(a, b: Vec3[T]): Vec3[T] =
    var r = a - b
    if r.x > T(0.5) * L: r.x -= L
    elif r.x < T(-0.5) * L: r.x += L
    if r.y > T(0.5) * L: r.y -= L
    elif r.y < T(-0.5) * L: r.y += L
    if r.z > T(0.5) * L: r.z -= L
    elif r.z < T(-0.5) * L: r.z += L
    r
  var nbr = newSeq[seq[int32]](nf)
  for i in 0 ..< nf:
    for j in 0 ..< nf:
      if j != i and lengthSq(pdel(f.pos[i], f.pos[j])) < h * h: nbr[i].add(int32(j))

  # ---- interfacial color gradient g_i^{ab} = sum_{j in other phase} V_j gradW_ij
  let sigma0 = T(0.05)
  var gi = newSeq[Vec3[T]](nf)
  var piInt = newSeq[Sym3[T]](nf)
  for i in 0 ..< nf:
    var g = zeroVec3[T]()
    for jj in nbr[i]:
      let j = int(jj)
      if f.phaseId[j] != f.phaseId[i]:
        let rv = pdel(f.pos[i], f.pos[j])
        g = g + evalGradW(kern, rv, length(rv)) * vol[j]
    gi[i] = g
    let gl = length(g)
    if gl * h >= T(0.05):
      let nn = g / gl
      let sig = max(T(0), sigma0 + T(-0.001) * (f.temp[i] - T(300)))
      piInt[i] = projTensor(nn, sig * gl)   # two-sided delta = |g| / Xi1 (Xi1 = 1), NO factor 2
  # interfacial force, Hu-Adams volume weighted, sum over ALL neighbors j
  var fInt = newSeq[Vec3[T]](nf)
  for i in 0 ..< nf:
    var acc = zeroVec3[T]()
    let vi2 = vol[i] * vol[i]
    for jj in nbr[i]:
      let j = int(jj)
      let rv = pdel(f.pos[i], f.pos[j])
      let gw = evalGradW(kern, rv, length(rv))
      acc = acc + mulS(piInt[i], gw) * vi2 + mulS(piInt[j], gw) * (vol[j] * vol[j])
    fInt[i] = acc
  var intSum = zeroVec3[T]()
  var intRad = T(0)
  var massIntRad = T(0)
  var massIntSum = zeroVec3[T]()
  for i in 0 ..< nf:
    intSum = intSum + fInt[i]
    let d = f.pos[i] - c
    let dl = length(d)
    # mass-weighted live-style formula applied to the interfacial tensor
    var fm = zeroVec3[T]()
    let rhoi = f.pMass[i] / vol[i]
    for jj in nbr[i]:
      let j = int(jj)
      let rv = pdel(f.pos[i], f.pos[j])
      let gw = evalGradW(kern, rv, length(rv))
      let rhoj = f.pMass[j] / vol[j]
      fm = fm + (mulS(piInt[i], gw) * (T(1) / (rhoi * rhoi)) + mulS(piInt[j], gw) * (T(1) / (rhoj * rhoj))) * (f.pMass[i] * f.pMass[j])
    massIntSum = massIntSum + fm
    if dl > T(1e-12):
      intRad += dot(fInt[i], d / dl)
      massIntRad += dot(fm, d / dl)

  # ---- free-surface-style tensor on a FREE droplet (no outer phase) for weighting comparison
  # Build the same droplet alone in vacuum: grad1 = sum_j V_j gradW over droplet particles
  var dIdx: seq[int] = @[]
  for i in 0 ..< nf:
    if f.phaseId[i] == 1: dIdx.add(i)
  # two-phase free droplet: lower hemisphere (y < c.y) reassigned to light phase 0
  if rhoRatio != T(1):
    for a in dIdx:
      if f.pos[a].y < c.y:
        f.phaseId[a] = 0
        f.pMass[a] = f.phases[0].restDensity * sp * sp * sp
  let nd = dIdx.len
  var dpos = newSeq[Vec3[T]](nd)
  for a in 0 ..< nd: dpos[a] = f.pos[dIdx[a]]
  var grad1 = newSeq[Vec3[T]](nd)
  var piFree = newSeq[Sym3[T]](nd)
  for a in 0 ..< nd:
    var g = zeroVec3[T]()
    for b in 0 ..< nd:
      if a == b: continue
      let rv = dpos[a] - dpos[b]
      let r = length(rv)
      if r < h: g = g + evalGradW(kern, rv, r) * vol[dIdx[b]]
    grad1[a] = g
    let gl = length(g)
    if gl * h >= T(0.05):
      let nn = g / gl * T(-1)
      # uniform T offset => constant Delta-sigma = -0.05 N/m acting as surface tension (Laplace)
      let dsig = T(-0.001) * T(50)
      piFree[a] = projTensor(nn, dsig * T(2) * gl)
  var massRad = T(0)
  var volRad = T(0)
  var volSum = zeroVec3[T]()
  var massSum = zeroVec3[T]()
  for a in 0 ..< nd:
    var fm = zeroVec3[T]()
    var fv = zeroVec3[T]()
    let i = dIdx[a]
    let rhoi = f.pMass[i] / vol[i]
    for b in 0 ..< nd:
      if a == b: continue
      let j = dIdx[b]
      let rv = dpos[a] - dpos[b]
      let r = length(rv)
      if r < h:
        let gw = evalGradW(kern, rv, r)
        let rhoj = f.pMass[j] / vol[j]
        # live mass-weighted: F_i = m_i * sum_j m_j (Pi_i/rho_i^2 + Pi_j/rho_j^2) gradW
        fm = fm + (mulS(piFree[a], gw) * (T(1) / (rhoi * rhoi)) + mulS(piFree[b], gw) * (T(1) / (rhoj * rhoj))) * (f.pMass[i] * f.pMass[j])
        # Hu-Adams: F_i = sum_j (V_i^2 Pi_i + V_j^2 Pi_j) gradW
        fv = fv + mulS(piFree[a], gw) * (vol[i] * vol[i]) + mulS(piFree[b], gw) * (vol[j] * vol[j])
    massSum = massSum + fm
    volSum = volSum + fv
    let d = dpos[a] - c
    let dl = length(d)
    if dl > T(1e-12):
      massRad += dot(fm, d / dl)
      volRad += dot(fv, d / dl)
  echo &"[{label}] T1 rho1/rho0={float(rhoRatio):.1f}: live free-surface CSS on IMMERSED droplet: sum|F_live|={float(liveSum):.4e} N, max|grad1| in droplet={float(maxG):.4e}, droplet sum|F_live|={float(dropLiveAbs):.4e}, |sum F_live droplet|={float(vlen(dropLive)):.3e}, interface-band sum|F_live|={float(ifaceLiveAbs):.4e}"
  echo &"[{label}] T1   interfacial Hu-Adams CSS: radial sum(all particles)={float(intRad):.5e} N (exact Laplace -8*pi*R*sigma0={float(-8 * PI * 0.18 * 0.05):.5e}, err {float(abs(intRad + 8*PI*T(0.18)*T(0.05))/(8*PI*T(0.18)*T(0.05))*100):.2f}%), |sum F|={float(vlen(intSum)):.3e}; mass-weighted formula on same tensor: radial={float(massIntRad):.5e} (err {float(abs(massIntRad + 8*PI*T(0.18)*T(0.05))/(8*PI*T(0.18)*T(0.05))*100):.2f}%), |sum F|={float(vlen(massIntSum)):.3e}"
  echo &"[{label}] T1   free droplet (vacuum, uniform |dSigma|=0.05; ratio!=1 => lower hemisphere = light phase 0) free-surface CSS radial: mass-weighted(live formula)={float(massRad):.5e}, volume-weighted={float(volRad):.5e}; |sumF| mass={float(vlen(massSum)):.3e} vol={float(vlen(volSum)):.3e}"
  discard liveF
  (float(liveSum), float(liveSum), float(volRad), float(massRad), float(vlen(volSum)), float(vlen(intSum)), float(intRad))

# ---------------------------------------------------------------------------------------------
# T2: coexistence — droplet floating at a free surface (phase 1 droplet half-submerged in phase 0 pool with free surface)
# ---------------------------------------------------------------------------------------------
type CoexResult = tuple[naiveArea, properArea, exactArea, naiveWrongFactor, sumNaive, sumProper: float]

proc runT2[T: SomeFloat](label: string): CoexResult =
  let dx = T(0.025)
  let h = T(2.1) * dx
  let kern = initFluidKernel[T](h, fkWendlandC2)
  let vol0 = dx * dx * dx
  # pool: phase 0 in y < 0.4, x,z in [0, 0.8); droplet: phase 1 sphere R=0.1 centered at (0.4, 0.4, 0.4)
  let nxz = 32
  let nyPool = 16
  let R = T(0.1)
  let c = vec3(T(0.4), T(0.4), T(0.4))
  var pos: seq[Vec3[T]] = @[]
  var ph: seq[int] = @[]
  var wall: seq[Vec3[T]] = @[]
  for ix in 0 ..< nxz:
    for iz in 0 ..< nxz:
      for iy in -3 ..< 0:
        wall.add(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
  for ix in 0 ..< nxz:
    for iz in 0 ..< nxz:
      for iy in 0 ..< nyPool + 8:
        let p = vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
        let inDrop = length(p - c) < R
        if iy < nyPool:
          pos.add(p); ph.add(if inDrop: 1 else: 0)
        elif inDrop:
          pos.add(p); ph.add(1)
  let n = pos.len
  # periodic in x,z
  let Lx = T(nxz) * dx
  template pdel(a, b: Vec3[T]): Vec3[T] =
    var r = a - b
    if r.x > T(0.5) * Lx: r.x -= Lx
    elif r.x < T(-0.5) * Lx: r.x += Lx
    if r.z > T(0.5) * Lx: r.z -= Lx
    elif r.z < T(-0.5) * Lx: r.z += Lx
    r
  var nbr = newSeq[seq[int32]](n)
  for i in 0 ..< n:
    for j in 0 ..< n:
      if j != i and lengthSq(pdel(pos[i], pos[j])) < h * h: nbr[i].add(int32(j))
  # free-surface unity gradient over ALL fluid (live Slice 21 semantics)
  var g1 = newSeq[Vec3[T]](n)
  # color gradient of the OTHER phase (union of foreign phases)
  var gc = newSeq[Vec3[T]](n)
  # same-phase unity gradient
  var gs = newSeq[Vec3[T]](n)
  for i in 0 ..< n:
    var a = zeroVec3[T](); var b = zeroVec3[T](); var s = zeroVec3[T]()
    for jj in nbr[i]:
      let j = int(jj)
      let rv = pdel(pos[i], pos[j])
      let gw = evalGradW(kern, rv, length(rv)) * vol0
      a = a + gw
      if ph[j] != ph[i]: b = b + gw else: s = s + gw
    for wb in wall:
      let rv = pdel(pos[i], wb)
      let rr = length(rv)
      if rr < h and rr > T(1e-12): a = a + evalGradW(kern, rv, rr) * vol0
    g1[i] = a; gc[i] = b; gs[i] = s
  # Area integrals: free surface (pool top + droplet cap), liquid-liquid interface (hemisphere-ish)
  # (a) NAIVE coexistence: free-surface delta from total grad1 with factor 2, interfacial from color grad
  # (b) PROPER: free-surface indicator = grad of OWN phase unity that is NOT explained by foreign phase:
  #     use grad1_same - 0 ?  -> evaluate: gFree_i = sum_{j same phase} V_j gradW + sum_{j foreign} V_j gradW
  #     At a liquid-liquid interface sum_all V gradW ~ 0 but sum_same ~ -sum_foreign.
  #     Free-surface indicator: gFree = grad1_all (total). It vanishes at liquid-liquid interfaces automatically.
  #     => free-surface delta = 2|grad1_all|/Xi ; interfacial delta = |g_foreign|/Xi  -- but near free surface
  #     of droplet at triple region both exist.
  var naiveFree = T(0); var properFree = T(0)
  var naiveInt = T(0); var properInt = T(0)
  var wrongIntFactor2 = T(0)
  for i in 0 ..< n:
    let l1 = length(g1[i]); let lc = length(gc[i])
    let dFree = if l1 * h >= T(0.05): T(2) * l1 else: T(0)
    let dInt = if lc * h >= T(0.05): lc else: T(0)
    naiveFree += vol0 * dFree
    properFree += vol0 * dFree
    naiveInt += vol0 * dInt
    properInt += vol0 * dInt
    wrongIntFactor2 += vol0 * T(2) * dInt
  # exact areas: free surface = top of pool (Lx^2 minus droplet cross-section at y=0.4) + droplet cap above y=0.4
  # droplet centered at y=0.4 -> exactly half submerged: cap area = 2*pi*R^2, interface = lower hemisphere = 2*pi*R^2
  let poolTop = Lx * Lx - PI * R * R
  let cap = T(2) * PI * R * R
  let exactFree = poolTop + cap
  let exactInt = T(2) * PI * R * R
  echo &"[{label}] T2 coexistence (droplet half-submerged at free surface): free-surface area sum(V*2|grad1|)={float(properFree):.5f} vs exact {float(exactFree):.5f} (err {float(abs(properFree-exactFree)/exactFree*100):.2f}%)"
  echo &"[{label}] T2   liquid-liquid area sum(V*|g_foreign|)={float(properInt):.5f} vs exact {float(exactInt):.5f} (err {float(abs(properInt-exactInt)/exactInt*100):.2f}%); with WRONG factor 2: {float(wrongIntFactor2):.5f}"
  # Force-level coexistence: sigma_free (pool/droplet-air) and sigma_int (liquid-liquid)
  let sigFree = T(0.0728)
  let sigInt = T(0.04)
  var piN = newSeq[Sym3[T]](n)  # naive: interfacial uses total grad1? (trap) -> use free-surface grad at interface ~ 0
  var piP = newSeq[Sym3[T]](n)
  for i in 0 ..< n:
    var t = Sym3[T]()
    let l1 = length(g1[i])
    if l1 * h >= T(0.05):
      t = addS(t, projTensor(g1[i] / l1 * T(-1), sigFree * T(2) * l1))
    let lc = length(gc[i])
    var ti = Sym3[T]()
    if lc * h >= T(0.05):
      ti = projTensor(gc[i] / lc, sigInt * lc)
    piP[i] = addS(t, ti)
    piN[i] = t   # naive: only free-surface CSS (what live Slice 21 does)
  proc forces(pi: seq[Sym3[T]]): tuple[fs: seq[Vec3[T]], sum: T] =
    var fs = newSeq[Vec3[T]](n)
    var s = zeroVec3[T]()
    for i in 0 ..< n:
      var acc = zeroVec3[T]()
      for jj in nbr[i]:
        let j = int(jj)
        let rv = pdel(pos[i], pos[j])
        let gw = evalGradW(kern, rv, length(rv))
        acc = acc + mulS(pi[i], gw) * (vol0 * vol0) + mulS(pi[j], gw) * (vol0 * vol0)
      fs[i] = acc
      s = s + acc
    (fs, length(s))
  let fN = forces(piN)
  let fP = forces(piP)
  # droplet net vertical force from interfacial+free contributions (should pull droplet to equilibrium)
  var fyDropN = T(0); var fyDropP = T(0)
  for i in 0 ..< n:
    if ph[i] == 1:
      fyDropN += fN.fs[i].y
      fyDropP += fP.fs[i].y
  echo &"[{label}] T2   live-style free-surface-only CSS: droplet Fy={float(fyDropN):.4e} N, |sum F|={float(fN.sum):.3e}; combined free+interfacial CSS: droplet Fy={float(fyDropP):.4e} N, |sum F|={float(fP.sum):.3e}"
  (float(naiveFree), float(properInt), float(exactInt), float(wrongIntFactor2), float(fN.sum), float(fP.sum))

# ---------------------------------------------------------------------------------------------
# T3: live multi-phase thermal
# ---------------------------------------------------------------------------------------------
proc runT3[T: SomeFloat](label: string) =
  let nx = 24
  let ny = 5
  let nz = 5
  let dx = T(1) / T(nx)
  var cfg = defaultPbfConfig[T](dx)
  cfg.restDensity = T(1000)
  cfg.supportScale = T(2.1)
  var f = initPbfFluid[T](cfg, 2048)
  var p0 = FluidPhaseDef[T](restDensity: T(1000))
  var p1 = FluidPhaseDef[T](restDensity: T(5000))
  p0.thermal = defaultThermalPhase[T]()
  p1.thermal = defaultThermalPhase[T]()
  p0.thermal.enabled = true; p0.thermal.conductivity = T(1); p0.thermal.specificHeat = T(4000)
  p1.thermal.enabled = true; p1.thermal.conductivity = T(10); p1.thermal.specificHeat = T(500)
  discard f.addFluidPhase(p0)
  discard f.addFluidPhase(p1)
  # fluid slab periodic? The live solver has no periodicity; use walls of 3 layers at both ends as static boundaries
  for ix in 0 ..< nx:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        let x = (T(ix) + T(0.5)) * dx
        f.addFluidParticle(vec3(x, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx), zeroVec3[T](), if x < T(0.5): 0'u16 else: 1'u16)
  var walls: seq[Vec3[T]] = @[]
  for ix in -3 ..< 0:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        walls.add(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
  for ix in nx ..< nx + 3:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        walls.add(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx))
  f.setStaticBoundaries(walls)
  f.staticBoundaryPsi.setLen(walls.len)
  for b in 0 ..< walls.len: f.staticBoundaryPsi[b] = T(1000) * dx * dx * dx  # psi_b = rho0ref*V0
  f.staticBoundaryTemp.setLen(walls.len)
  for b in 0 ..< walls.len: f.staticBoundaryTemp[b] = if walls[b].x < T(0): T(300) else: T(400)
  f.staticBoundaryConductivity = T(1)  # placeholder, overwritten below
  let nf = f.pos.len
  f.reserveFluidScratch(nf, walls.len, 0)
  f.initThermalState(T(350))
  f.prepareFluidNeighbors()
  # run many implicit steps with large dt to approach steady state; wall conductance uses harmonic mean with sbCond.
  # Use sbCond = k_phase for each side is impossible (single scalar) -> trap probe: use large sbCond to approximate Dirichlet
  f.staticBoundaryConductivity = T(1e6)
  var iters = 0
  for s in 0 ..< 60:
    iters += applyThermalImplicitPcg(f, T(1.0e6), true, nil)
  # exact profile with Dirichlet at wall PARTICLE positions is approximate; compute L2 against analytic using
  # boundary located at x=-0 (outer fluid face) — use interface T_int = (k0*TL + k1*TR)/(k0+k1)
  let tInt = (T(1) * T(300) + T(10) * T(400)) / T(11)
  var e2 = T(0); var r2 = T(0); var mx = T(0)
  for i in 0 ..< nf:
    let x = f.pos[i].x
    let te = if x < T(0.5): T(300) + (tInt - T(300)) * (x / T(0.5)) else: tInt + (T(400) - tInt) * ((x - T(0.5)) / T(0.5))
    e2 += (f.temp[i] - te) * (f.temp[i] - te)
    r2 += (te - T(300)) * (te - T(300))
    mx = max(mx, abs(f.temp[i] - te))
  var prof = ""
  for ix in 0 ..< nx:
    for i in 0 ..< nf:
      if abs(f.pos[i].x - (T(ix) + T(0.5)) * dx) < T(1e-6) and abs(f.pos[i].y - T(2.5) * dx) < T(1e-6) and abs(f.pos[i].z - T(2.5) * dx) < T(1e-6):
        prof.add(&"{float(f.temp[i]):.1f} ")
  echo &"[{label}] T3a profile: {prof}"
  echo &"[{label}] T3a live multi-phase slab (sbCond=1e6 approx Dirichlet, 60 x dt=1e6 s): PCG iters total={iters}, L2 rel err={float(sqrt(e2/r2)):.4e}, max|dT|={float(mx):.3f} K, T_int_exact={float(tInt):.4f}"

  # T3b: isolated mixed latent heat enthalpy conservation (no walls)
  block:
    var c2 = defaultPbfConfig[T](dx)
    var g = initPbfFluid[T](c2, 2048)
    var q0 = FluidPhaseDef[T](restDensity: T(1000))
    var q1 = FluidPhaseDef[T](restDensity: T(5000))
    q0.thermal = defaultThermalPhase[T]()
    q1.thermal = defaultThermalPhase[T]()
    q0.thermal.enabled = true; q0.thermal.conductivity = T(1); q0.thermal.specificHeat = T(4000)
    q0.thermal.latentHeat = T(50000); q0.thermal.tSolidus = T(272); q0.thermal.tLiquidus = T(274)
    q1.thermal.enabled = true; q1.thermal.conductivity = T(10); q1.thermal.specificHeat = T(500)
    discard g.addFluidPhase(q0)
    discard g.addFluidPhase(q1)
    for ix in 0 ..< 12:
      for iy in 0 ..< 6:
        for iz in 0 ..< 6:
          let x = (T(ix) + T(0.5)) * dx
          g.addFluidParticle(vec3(x, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx), zeroVec3[T](), if ix < 6: 0'u16 else: 1'u16)
    let ng = g.pos.len
    g.reserveFluidScratch(ng, 0, 0)
    g.initThermalState(T(273))
    for i in 0 ..< ng:
      g.setParticleTemperature(i, if g.phaseId[i] == 0: T(273) else: T(340))
    g.prepareFluidNeighbors()
    var h0 = 0.0
    for i in 0 ..< ng: h0 += float(g.pMass[i]) * float(g.enthalpy[i])
    var pic = 0
    for s in 0 ..< 50:
      discard applyThermalImplicitPcg(g, T(5.0), true, nil)
      pic = max(pic, g.lastThermalPicardIters)
    var h1 = 0.0
    var flMin = T(1); var flMax = T(0)
    for i in 0 ..< ng:
      h1 += float(g.pMass[i]) * float(g.enthalpy[i])
      if g.phaseId[i] == 0: flMin = min(flMin, g.liquidFrac[i]); flMax = max(flMax, g.liquidFrac[i])
    var fl1 = T(0)
    for i in 0 ..< ng:
      if g.phaseId[i] == 1: fl1 = g.liquidFrac[i]
    echo &"[{label}] T3b isolated mixed-latent (phase0 L=5e4 mushy, phase1 L=0 @340K): |dH|/H={abs(h1-h0)/abs(h0):.3e}, maxPicard={pic}, phase0 fl range=[{float(flMin):.3f},{float(flMax):.3f}], phase1 (no latent) liquidFrac={float(fl1):.3f}"

  # T3c: disabled-phase insulation trap: phase1 thermal.enabled = false
  block:
    var c3 = defaultPbfConfig[T](dx)
    var g = initPbfFluid[T](c3, 2048)
    var q0 = FluidPhaseDef[T](restDensity: T(1000))
    var q1 = FluidPhaseDef[T](restDensity: T(1000))
    q0.thermal = defaultThermalPhase[T]()
    q1.thermal = defaultThermalPhase[T]()
    q0.thermal.enabled = true; q0.thermal.conductivity = T(1); q0.thermal.specificHeat = T(4000)
    q1.thermal.enabled = false; q1.thermal.conductivity = T(1); q1.thermal.specificHeat = T(4000)
    discard g.addFluidPhase(q0)
    discard g.addFluidPhase(q1)
    for ix in 0 ..< 12:
      for iy in 0 ..< 5:
        for iz in 0 ..< 5:
          g.addFluidParticle(vec3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx), zeroVec3[T](), if ix < 6: 0'u16 else: 1'u16)
    let ng = g.pos.len
    g.reserveFluidScratch(ng, 0, 0)
    g.initThermalState(T(300))
    for i in 0 ..< ng:
      g.setParticleTemperature(i, if g.phaseId[i] == 0: T(300) else: T(400))
    g.prepareFluidNeighbors()
    for s in 0 ..< 20: discard applyThermalImplicitPcg(g, T(5.0), true, nil)
    var t1 = T(0); var cnt = 0
    var t0 = T(0); var cnt0 = 0
    for i in 0 ..< ng:
      if g.phaseId[i] == 1: t1 += g.temp[i]; inc cnt
      else: t0 += g.temp[i]; inc cnt0
    echo &"[{label}] T3c phase1 thermal.enabled=false (k=1 stored): mean T phase0={float(t0/T(cnt0)):.3f}, phase1={float(t1/T(cnt)):.3f} (phase1 unchanged => disabled phase is a perfect insulator)"

# ---------------------------------------------------------------------------------------------
# T4: Darcy-Brinkman monolithic vs split (3x3 block? scalar 1D FD channel) + standalone
# ---------------------------------------------------------------------------------------------
proc thomasSolve[T](a, b, cc, d: seq[T]): seq[T] =
  let n = b.len
  var cp = newSeq[T](n); var dp = newSeq[T](n)
  cp[0] = cc[0] / b[0]; dp[0] = d[0] / b[0]
  for i in 1 ..< n:
    let m = b[i] - a[i] * cp[i - 1]
    cp[i] = cc[i] / m
    dp[i] = (d[i] - a[i] * dp[i - 1]) / m
  result = newSeq[T](n)
  result[n - 1] = dp[n - 1]
  for i in countdown(n - 2, 0): result[i] = dp[i] - cp[i] * result[i + 1]

proc runT4[T: SomeFloat](label: string) =
  # 1D Brinkman channel: -nu u'' + alpha u = g, u(0)=u(H)=0 (walls), FD
  let H = T(1)
  let nn = 40
  let dy = H / T(nn + 1)
  let nu = T(1)
  let gF = T(1)
  for da in [T(0.01), T(0.001)]:
    let alpha = nu / (da * H * H)
    let dt = T(0.05)
    # exact
    var exact = newSeq[T](nn)
    let kk = sqrt(alpha / nu)
    for i in 0 ..< nn:
      let y = T(i + 1) * dy
      exact[i] = gF / alpha * (T(1) - cosh(kk * (y - H / T(2))) / cosh(kk * H / T(2)))
    # implicit viscosity matrix: (1/dt) I - nu L ; monolithic adds alpha to diagonal; split applies /(1+dt alpha) after
    proc stepImplicit(u: seq[T]; addAlpha: T): seq[T] =
      var a = newSeq[T](nn); var b = newSeq[T](nn); var c = newSeq[T](nn); var d = newSeq[T](nn)
      for i in 0 ..< nn:
        a[i] = -nu / (dy * dy)
        c[i] = -nu / (dy * dy)
        b[i] = T(1) / dt + T(2) * nu / (dy * dy) + addAlpha
        d[i] = u[i] / dt + gF
      thomasSolve(a, b, c, d)
    var uM = newSeq[T](nn)
    var uS = newSeq[T](nn)
    for s in 0 ..< 20000:
      uM = stepImplicit(uM, alpha)
      uS = stepImplicit(uS, T(0))
      for i in 0 ..< nn: uS[i] = uS[i] / (T(1) + dt * alpha)
    var eM = T(0); var eS = T(0); var eR = T(0)
    for i in 0 ..< nn:
      eM += (uM[i] - exact[i]) * (uM[i] - exact[i])
      eS += (uS[i] - exact[i]) * (uS[i] - exact[i])
      eR += exact[i] * exact[i]
    echo &"[{label}] T4a Brinkman Da={float(da):.3f} dt*alpha={float(dt*alpha):.1f}: split L2 err={float(sqrt(eS/eR)*100):.3f}%, monolithic L2 err={float(sqrt(eM/eR)*100):.3f}%"

  # T4b: standalone arrest without rheology: Citardauq with gravity; and per-phase density trap
  let aMush = T(1.6e6)
  let epsM = T(1e-3)
  for fl in [T(1.0), T(0.5), T(0.0)]:
    let rhoPhys = T(6093)
    let alphaD = aMush / rhoPhys * (T(1) - fl) * (T(1) - fl) / (fl * fl * fl + epsM)
    let dt = T(0.01)
    var v = T(1.0) + T(9.81) * dt  # predicted
    let s0 = abs(v)
    let s1 = T(2) * s0 / ((T(1) + dt * alphaD) + sqrt((T(1) + dt * alphaD) * (T(1) + dt * alphaD)))
    v = v * (s1 / s0)
    # wrong density: volume-fraction density rho = phi*rho0 with phi=0.5 -> alpha doubles
    let alphaWrong = aMush / (T(0.5) * rhoPhys) * (T(1) - fl) * (T(1) - fl) / (fl * fl * fl + epsM)
    echo &"[{label}] T4b gallium fl={float(fl):.2f}: alpha_D={float(alphaD):.4e} 1/s, |v1|={float(abs(v)):.4e} m/s; alpha with rho=phi*rho0 (phi=0.5) would be {float(alphaWrong):.4e}"
  block:
    let rhoPhys = T(1000)
    let alphaD = T(1e8) / rhoPhys / T(1e-4)
    let dt = T(0.01)
    let s0 = T(1.0)
    let a = T(1) + dt * alphaD
    let s1 = T(2) * s0 / (a + sqrt(a * a))
    let isFiniteS1 = classify(s1) notin {fcNan, fcInf, fcNegInf}
    echo &"[{label}] T4b extreme A_mush=1e8 fl=0: alpha_D={float(alphaD):.3e}, |v1|={float(s1):.3e}, finite={isFiniteS1}"

# ---------------------------------------------------------------------------------------------
# T5: two-way porous fluid-rigid drag
# ---------------------------------------------------------------------------------------------
type Body[T] = object
  pos, vel, omg: Vec3[T]
  m, invM: T
  invI: T  # isotropic inertia

proc runT5[T: SomeFloat](label: string; massRatio: T; jacobi: bool; perBodyCount: bool): tuple[dP, dL, dEmax, eRatio: float] =
  # two porous bodies, N0 particles in body 0, N1 in body 1 (different counts)
  let n0 = 48
  let n1 = 16
  let mf = T(0.02)
  let totalFluid = mf * T(n0 + n1)
  let mB = totalFluid / massRatio / T(2)
  var bodies = [Body[T](pos: vec3(T(0), T(0), T(0)), vel: vec3(T(0.3), T(-0.1), T(0.2)), omg: vec3(T(0), T(1.0), T(0)), m: mB, invM: T(1) / mB, invI: T(1) / (T(0.4) * mB * T(0.1) * T(0.1))),
                Body[T](pos: vec3(T(1), T(0), T(0)), vel: vec3(T(-0.2), T(0.1), T(0)), omg: vec3(T(0.5), T(0), T(0.3)), m: mB, invM: T(1) / mB, invI: T(1) / (T(0.4) * mB * T(0.1) * T(0.1)))]
  var fp = newSeq[Vec3[T]](n0 + n1)
  var fv = newSeq[Vec3[T]](n0 + n1)
  var owner = newSeq[int](n0 + n1)
  for i in 0 ..< n0 + n1:
    let b = if i < n0: 0 else: 1
    owner[i] = b
    let k = if b == 0: i else: i - n0
    fp[i] = bodies[b].pos + vec3(T(0.05) * T(k mod 4) - T(0.075), T(0.05) * T((k div 4) mod 4) - T(0.075), T(0.04) * T(k div 16) - T(0.04))
    fv[i] = vec3(T(1.0) + T(0.01) * T(i), T(-0.5), T(0.3))
  let dt = T(0.01)
  let alphaD = T(100) / dt * T(1)  # dt*alpha = 100
  let betaF = T(5)
  proc momentum(): tuple[p, l: Vec3[T]] =
    var p = zeroVec3[T](); var l = zeroVec3[T]()
    for i in 0 ..< fp.len:
      p = p + fv[i] * mf
      l = l + cross(fp[i], fv[i] * mf)
    for b in 0 ..< 2:
      p = p + bodies[b].vel * bodies[b].m
      l = l + cross(bodies[b].pos, bodies[b].vel * bodies[b].m) + bodies[b].omg * (T(1) / bodies[b].invI)
    (p, l)
  proc energy(): T =
    var e = T(0)
    for i in 0 ..< fp.len: e += T(0.5) * mf * lengthSq(fv[i])
    for b in 0 ..< 2: e += T(0.5) * bodies[b].m * lengthSq(bodies[b].vel) + T(0.5) / bodies[b].invI * lengthSq(bodies[b].omg)
    e
  let p0 = momentum()
  let e0 = energy()
  var dEmax = T(0)
  let nTot = fp.len
  for s in 0 ..< 20:
    let eBefore = energy()
    if not jacobi:
      for i in 0 ..< nTot:
        let b = owner[i]
        let r = fp[i] - bodies[b].pos
        let vb = bodies[b].vel + cross(bodies[b].omg, r)
        let u0 = fv[i] - vb
        let s0 = length(u0)
        if s0 <= T(1e-20): continue
        let uh = u0 / s0
        let rxu = cross(r, uh)
        let wB = bodies[b].invM + bodies[b].invI * lengthSq(rxu)
        let weff = T(1) / mf + wB
        let sw = mf * weff
        let a = T(1) + dt * alphaD * sw
        let bb = dt * betaF * sw
        let s1 = T(2) * s0 / (a + sqrt(a * a + T(4) * bb * s0))
        let J = uh * ((s1 - s0) / weff)
        fv[i] = fv[i] + J / mf
        bodies[b].vel = bodies[b].vel - J * bodies[b].invM
        bodies[b].omg = bodies[b].omg - cross(r, J) * bodies[b].invI
    else:
      # Jacobi: snapshot body velocities, accumulate impulses
      var bvel = [bodies[0].vel, bodies[1].vel]
      var bomg = [bodies[0].omg, bodies[1].omg]
      var imp = [zeroVec3[T](), zeroVec3[T]()]
      var ang = [zeroVec3[T](), zeroVec3[T]()]
      var newFv = fv
      for i in 0 ..< nTot:
        let b = owner[i]
        let r = fp[i] - bodies[b].pos
        let vb = bvel[b] + cross(bomg[b], r)
        let u0 = fv[i] - vb
        let s0 = length(u0)
        if s0 <= T(1e-20): continue
        let uh = u0 / s0
        let rxu = cross(r, uh)
        let wB = bodies[b].invM + bodies[b].invI * lengthSq(rxu)
        let nb = if perBodyCount: (if b == 0: n0 else: n1) else: nTot
        let weff = T(1) / mf + T(nb) * wB
        let sw = mf * weff
        let a = T(1) + dt * alphaD * sw
        let bb = dt * betaF * sw
        let s1 = T(2) * s0 / (a + sqrt(a * a + T(4) * bb * s0))
        let J = uh * ((s1 - s0) / weff)
        newFv[i] = fv[i] + J / mf
        imp[b] = imp[b] - J
        ang[b] = ang[b] - cross(r, J)
      fv = newFv
      for b in 0 ..< 2:
        bodies[b].vel = bodies[b].vel + imp[b] * bodies[b].invM
        bodies[b].omg = bodies[b].omg + ang[b] * bodies[b].invI
    dEmax = max(dEmax, energy() - eBefore)
  let p1 = momentum()
  (float(length(p1.p - p0.p)), float(length(p1.l - p0.l)), float(dEmax), float(energy() / e0))

# ---------------------------------------------------------------------------------------------
# T6: multi-physics CFL
# ---------------------------------------------------------------------------------------------
proc nSubMulti[T: SomeFloat](dt, dx, vFluid, gMag, betaMax, dTmax, rhoMin, h, sigMax, sigTMax, cCap: T; minSub, maxSub: int; cfl: T): tuple[n: int, nAdv: int] =
  let gEff = gMag * (T(1) + betaMax * dTmax)
  let vMax = max(vFluid + gEff * dt, sqrt(dx * gEff))
  var dtMin = cfl * dx / max(vMax, T(1e-12))
  if sigMax > T(0):
    dtMin = min(dtMin, cCap * sqrt(rhoMin * h * h * h / (T(2) * T(PI) * sigMax)))
  if sigTMax > T(0) and dTmax > T(0):
    dtMin = min(dtMin, cCap * sqrt(rhoMin * h * h * h / (sigTMax * dTmax)))
  let n = clamp(int(ceil(dt / dtMin)), minSub, maxSub)
  let nAdv = clamp(int(ceil(dt * vMax / (cfl * dx))), minSub, maxSub)
  (n, nAdv)

proc runT6[T: SomeFloat](label: string): seq[int] =
  result = @[]
  let dt = T(1) / T(60)
  # (name, dx, v, beta, dT, rho, sigma, sigmaT)
  let cases = [
    ("water droplet sigma=0.0728 rho=1000 dx=0.01", T(0.01), T(0.5), T(0), T(0), T(1000), T(0.0728), T(0)),
    ("light interface rho=100 dx=0.01 sigma=0.05", T(0.01), T(0.1), T(0), T(0), T(100), T(0.05), T(0)),
    ("stiff rho=100 dx=0.01 sigma=0.5", T(0.01), T(0.0), T(0), T(0), T(100), T(0.5), T(0)),
    ("marangoni |sigT|=0.01 dT=50 rho=100", T(0.01), T(0.1), T(0), T(50), T(100), T(0), T(0.01)),
    ("buoyancy beta=0.002 dT=60", T(0.05), T(0.0), T(0.002), T(60), T(1000), T(0), T(0)),
  ]
  for cse in cases:
    let h = T(2.1) * cse[1]
    let r16 = nSubMulti[T](dt, cse[1], cse[2], T(9.81), cse[3], cse[4], cse[5], h, cse[6], cse[7], T(0.25), 1, 16, T(0.45))
    let r64 = nSubMulti[T](dt, cse[1], cse[2], T(9.81), cse[3], cse[4], cse[5], h, cse[6], cse[7], T(0.25), 1, 64, T(0.45))
    echo &"[{label}] T6 {cse[0]}: nSub adv-only={r16.nAdv}, multi-physics(maxSub=16)={r16.n}, unclamped-cap64={r64.n}"
    result.add(r64.n)

# ---------------------------------------------------------------------------------------------
# T7: combined end-to-end on the LIVE PbfFluidSystem (live neighbor search, live hash grid,
#     live ForkJoinPool workers, live fluidStateHash) + Slice 22 prototype operators.
# Scenario: phase-0 solidifying mushy bath (Carman-Kozeny Darcy) + phase-1 hot droplet
#           with liquid-liquid interfacial tension sigma_01(T) (Hu-Adams CSS) + Marangoni
#           + Boussinesq buoyancy + multi-phase harmonic conduction + multi-physics CFL.
# ---------------------------------------------------------------------------------------------
type
  CombCtx[T] = object
    n: int
    h, h2, invH, cGradW, L: T
    dt, sigma0, sigmaT, tRef, beta, aMush, epsMush: T
    px, py, pz, vx, vy, vz: ptr UncheckedArray[T]
    mass, temp, fl, vol: ptr UncheckedArray[T]
    phase: ptr UncheckedArray[int]
    pi: ptr UncheckedArray[Sym3[T]]
    fx, fy, fz: ptr UncheckedArray[T]
    hOut, tOut, flOut: ptr UncheckedArray[T]
    enth: ptr UncheckedArray[T]
    cnt, slab: ptr UncheckedArray[int32]
    maxSlab: int32
    hasOv: bool
    ovOff, ovIdx: ptr UncheckedArray[int32]
    kern: FluidKernel[T]
    gx, gy, gz: ptr UncheckedArray[T]   # color gradient scratch
    vxo, vyo, vzo: ptr UncheckedArray[T]

func pdelC[T](c: ptr CombCtx[T]; ax, ay, az, bx, by, bz: T): Vec3[T] {.inline.} =
  var rx = ax - bx; var ry = ay - by; var rz = az - bz
  let L = c.L
  if rx > T(0.5) * L: rx -= L
  elif rx < T(-0.5) * L: rx += L
  if ry > T(0.5) * L: ry -= L
  elif ry < T(-0.5) * L: ry += L
  if rz > T(0.5) * L: rz -= L
  elif rz < T(-0.5) * L: rz += L
  vec3(rx, ry, rz)

template forNbrs(c, i, j, body: untyped) =
  let cntI = int(c.cnt[i])
  let baseI = i * int(c.maxSlab)
  let limI = min(cntI, int(c.maxSlab))
  for kk in 0 ..< limI:
    let j = int(c.slab[baseI + kk])
    body
  if c.hasOv and cntI > int(c.maxSlab):
    for ee in int(c.ovOff[i]) ..< int(c.ovOff[i + 1]):
      let j = int(c.ovIdx[ee])
      body

proc combVolWorker[T: SomeFloat](s0, s1: int; raw: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CombCtx[T]](raw)
  for i in s0 ..< s1:
    var sW = evalW(c.kern, T(0))
    forNbrs(c, i, j, (
      if j != i:
        let rv = pdelC(c, c.px[i], c.py[i], c.pz[i], c.px[j], c.py[j], c.pz[j])
        let r = length(rv)
        if r < c.h: sW += evalW(c.kern, r)))
    c.vol[i] = T(1) / sW

proc combTensorWorker[T: SomeFloat](s0, s1: int; raw: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CombCtx[T]](raw)
  for i in s0 ..< s1:
    var g = zeroVec3[T]()
    forNbrs(c, i, j, (
      if j != i and c.phase[j] != c.phase[i]:
        let rv = pdelC(c, c.px[i], c.py[i], c.pz[i], c.px[j], c.py[j], c.pz[j])
        let r = length(rv)
        if r < c.h and r > T(1e-12): g = g + evalGradW(c.kern, rv, r) * c.vol[j]))
    let gl = length(g)
    c.pi[i] = Sym3[T]()
    if gl * c.h >= T(0.05):
      let sig = max(T(0), c.sigma0 + c.sigmaT * (c.temp[i] - c.tRef))
      c.pi[i] = projTensor(g / gl, sig * gl)   # two-sided interfacial delta = |g|/Xi1

proc combForceWorker[T: SomeFloat](s0, s1: int; raw: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CombCtx[T]](raw)
  for i in s0 ..< s1:
    var acc = zeroVec3[T]()
    let vi2 = c.vol[i] * c.vol[i]
    forNbrs(c, i, j, (
      if j != i:
        let rv = pdelC(c, c.px[i], c.py[i], c.pz[i], c.px[j], c.py[j], c.pz[j])
        let r = length(rv)
        if r < c.h and r > T(1e-12):
          let gw = evalGradW(c.kern, rv, r)
          acc = acc + mulS(c.pi[i], gw) * vi2 + mulS(c.pi[j], gw) * (c.vol[j] * c.vol[j])))
    c.fx[i] = acc.x; c.fy[i] = acc.y; c.fz[i] = acc.z

proc combThermWorker[T: SomeFloat](s0, s1: int; raw: pointer) {.nimcall, gcsafe.} =
  ## Explicit conservative multi-phase harmonic conduction on enthalpy (stable under CFL subDt)
  let c = cast[ptr CombCtx[T]](raw)
  for i in s0 ..< s1:
    let ki = if c.phase[i] == 0: T(0.6) else: T(0.2)
    var qOut = T(0)
    forNbrs(c, i, j, (
      if j != i:
        let kj = if c.phase[j] == 0: T(0.6) else: T(0.2)
        let rv = pdelC(c, c.px[i], c.py[i], c.pz[i], c.px[j], c.py[j], c.pz[j])
        let r = length(rv)
        if r < c.h and r > T(1e-12):
          let q = r * c.invH; let dd = T(1) - q
          let wpr = c.cGradW * dd * dd * dd
          let eps2 = T(0.01) * c.h2
          let gij = c.vol[i] * c.vol[j] * clearyConductance(ki, kj) * (-wpr) * (r * r) / (r * r + eps2)
          qOut += c.dt * gij * (c.temp[i] - c.temp[j])))
    c.hOut[i] = c.enth[i] - qOut / c.mass[i]

proc combIntegrateWorker[T: SomeFloat](s0, s1: int; raw: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CombCtx[T]](raw)
  for i in s0 ..< s1:
    # commit thermal state from enthalpy
    let hh = c.hOut[i]
    var t, fl: T
    if c.phase[i] != 0:
      t = hh / T(2500); fl = T(1)
    else:
      let cp0 = T(2000); let lat0 = T(30000); let ts0 = T(268); let tl0 = T(273)
      let hS = cp0 * ts0; let hL = cp0 * tl0 + lat0
      if hh <= hS: t = hh / cp0; fl = T(0)
      elif hh >= hL: t = (hh - lat0) / cp0; fl = T(1)
      else:
        fl = (hh - hS) / (hL - hS); t = ts0 + fl * (tl0 - ts0)
    c.tOut[i] = t; c.flOut[i] = fl
    # Boussinesq buoyancy
    let ab = T(9.81) * c.beta * (t - c.tRef)
    var vx = c.vx[i]; var vy = c.vy[i] + (-T(9.81) + ab) * c.dt; var vz = c.vz[i]
    # interfacial CSS
    vx += c.fx[i] * c.dt / c.mass[i]
    vy += c.fy[i] * c.dt / c.mass[i]
    vz += c.fz[i] * c.dt / c.mass[i]
    # explicit viscosity (Morris) + XSPH
    var lap = zeroVec3[T]()
    var xs = zeroVec3[T]()
    forNbrs(c, i, j, (
      if j != i:
        let rv = pdelC(c, c.px[i], c.py[i], c.pz[i], c.px[j], c.py[j], c.pz[j])
        let r = length(rv)
        if r < c.h and r > T(1e-12):
          let q = r * c.invH; let dd = T(1) - q
          let wpr = c.cGradW * dd * dd * dd
          let eps2 = T(0.01) * c.h2
          let dv = vec3(c.vx[j] - vx, c.vy[j] - vy, c.vz[j] - vz)
          lap = lap + dv * (c.vol[j] * (-wpr) * (r * r) / (r * r + eps2))
          xs = xs + dv * (c.vol[j] * evalW(c.kern, r))))
    let rho0i = if c.phase[i] == 0: T(1000) else: T(800)
    vx += lap.x * (c.dt * T(2.0) / rho0i) + xs.x * T(0.05)
    vy += lap.y * (c.dt * T(2.0) / rho0i) + xs.y * T(0.05)
    vz += lap.z * (c.dt * T(2.0) / rho0i) + xs.z * T(0.05)
    # mushy Carman-Kozeny Darcy arrest against static frame (phase 0 only), implicit Citardauq
    if c.phase[i] == 0:
      let f = clamp(fl, T(0), T(1))
      let alphaD = c.aMush / rho0i * (T(1) - f) * (T(1) - f) / (f * f * f + c.epsMush)
      let fac = T(1) / (T(1) + c.dt * alphaD)
      vx *= fac; vy *= fac; vz *= fac
    # short-range pairwise repulsion (surrogate for PBF pressure) keeps spacing
    var rep = zeroVec3[T]()
    let dsp = c.h / T(2.1)
    forNbrs(c, i, j, (
      if j != i:
        let rv = pdelC(c, c.px[i], c.py[i], c.pz[i], c.px[j], c.py[j], c.pz[j])
        let r = length(rv)
        if r < dsp and r > T(1e-9):
          rep = rep + rv * ((dsp - r) / r * T(4000))))
    vx += rep.x * c.dt; vy += rep.y * c.dt; vz += rep.z * c.dt
    c.vxo[i] = vx; c.vyo[i] = vy; c.vzo[i] = vz

proc runT7[T: SomeFloat](label: string; nThreads: int; capillaryCfl: bool; sigma0: T; checkAlloc: bool): tuple[hash: uint64, maxV, nSubMax, substeps: float, finite: bool, allocs: string, tMin, tMax, dropY, mushV, hDrift, dropT, minD: float] =
  let sp = T(0.04)
  let h = T(2.1) * sp
  let n = 12
  let L = T(n) * sp
  var cfg = defaultPbfConfig[T](sp)
  cfg.gravity = zeroVec3[T]()
  var f = initPbfFluid[T](cfg, 4096)
  var p0 = FluidPhaseDef[T](restDensity: T(1000))
  var p1 = FluidPhaseDef[T](restDensity: T(800))
  # NOTE: FluidPhaseDef default-initialized fields are ZERO (cp = 0 -> enthalpy ~ 0); set thermal explicitly
  p0.thermal = defaultThermalPhase[T](); p1.thermal = defaultThermalPhase[T]()
  p0.thermal.enabled = true; p1.thermal.enabled = true
  p0.thermal.specificHeat = T(2000); p1.thermal.specificHeat = T(2500)
  p0.thermal.conductivity = T(0.6); p1.thermal.conductivity = T(0.2)
  p0.thermal.latentHeat = T(30000); p0.thermal.tSolidus = T(268); p0.thermal.tLiquidus = T(273)
  discard f.addFluidPhase(p0)
  discard f.addFluidPhase(p1)
  let c0 = vec3(L / T(2), L * T(0.35), L / T(2))
  let R = T(0.1)
  for ix in 0 ..< n:
    for iy in 0 ..< n:
      for iz in 0 ..< n:
        let p = vec3((T(ix) + T(0.5)) * sp, (T(iy) + T(0.5)) * sp, (T(iz) + T(0.5)) * sp)
        f.addFluidParticle(p, zeroVec3[T](), if length(p - c0) < R: 1'u16 else: 0'u16)
  let nf = f.pos.len
  f.reserveFluidScratch(nf, 0, 0)
  f.initThermalState(T(270))
  for i in 0 ..< nf:
    f.setParticleTemperature(i, if f.phaseId[i] == 1: T(320) else: T(270))
  var pool: ForkJoinPool
  let par = nThreads > 0
  if par: pool = initForkJoinPool(nThreads)
  let pp: ptr ForkJoinPool = if par: addr pool else: nil

  # periodic ghost copies: simulate periodicity by neighbor search on replicated images is not
  # available in live grid; use non-periodic domain (walls absent -> free surfaces). Periodicity is
  # approximated by using the live neighbor lists directly (non-periodic).
  var phase = newSeq[int](nf)
  for i in 0 ..< nf: phase[i] = int(f.phaseId[i])
  var vol = newSeq[T](nf)
  var pi = newSeq[Sym3[T]](nf)
  var fx = newSeq[T](nf); var fy = newSeq[T](nf); var fz = newSeq[T](nf)
  var hOut = newSeq[T](nf); var tOut = newSeq[T](nf); var flOut = newSeq[T](nf)
  var gx = newSeq[T](nf); var gy = newSeq[T](nf); var gz = newSeq[T](nf)
  var vx = newSeq[T](nf); var vy = newSeq[T](nf); var vz = newSeq[T](nf)
  var vxo = newSeq[T](nf); var vyo = newSeq[T](nf); var vzo = newSeq[T](nf)
  let kern = f.kernel
  var h0tot = 0.0
  for i in 0 ..< nf: h0tot += float(f.pMass[i]) * float(f.enthalpy[i])

  let frameDt = T(1) / T(60)
  let frames = 30
  var nSubMax = 0
  var substeps = 0
  var allocStr = "(n/a)"
  when defined(nimAllocStats):
    var allocBefore: AllocStats
    var allocStarted = false
  template dispatch(worker: untyped, cx: untyped) =
    if pp != nil: pp[].parallelFor(nf, 32, worker[T], cx)
    else: worker[T](0, nf, cx)

  for fr in 0 ..< frames:
    when defined(nimAllocStats):
      if fr == 5 and checkAlloc:
        allocBefore = getAllocStats()
        allocStarted = true
    var vmax = T(0)
    for i in 0 ..< nf: vmax = max(vmax, length(f.vel[i]))
    var tmin = f.temp[0]; var tmax = f.temp[0]
    for i in 0 ..< nf: tmin = min(tmin, f.temp[i]); tmax = max(tmax, f.temp[i])
    let dTmax = tmax - tmin
    let beta = T(0.002)
    let gEff = T(9.81) * (T(1) + beta * dTmax)
    let vMaxC = max(vmax + gEff * frameDt, sqrt(sp * gEff))
    var dtMin = T(0.45) * sp / vMaxC
    if capillaryCfl:
      let sigMax = max(sigma0, T(0))
      if sigMax > T(0):
        dtMin = min(dtMin, T(0.25) * sqrt(T(800) * h * h * h / (T(2) * T(PI) * sigMax)))
      dtMin = min(dtMin, T(0.25) * sqrt(T(800) * h * h * h / (T(0.002) * max(dTmax, T(1e-6)))))
    let nSub = clamp(int(ceil(frameDt / dtMin)), 1, 64)
    nSubMax = max(nSubMax, nSub)
    let subDt = frameDt / T(nSub)
    for sub in 0 ..< nSub:
      inc substeps
      # live neighbor search at current positions (slab)
      for i in 0 ..< nf:
        f.scratch.predX[i] = f.pos[i].x
        f.scratch.predY[i] = f.pos[i].y
        f.scratch.predZ[i] = f.pos[i].z
      f.fluidGrid.rebuildFluidGridSoa(f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1))
      if pp != nil: queryFluidNeighborsSlabParallel(f.fluidGrid, f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1), h, true, f.scratch.ffSlab, pp[])
      else: queryFluidNeighborsSlab(f.fluidGrid, f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1), h, true, f.scratch.ffSlab)
      for i in 0 ..< nf:
        vx[i] = f.vel[i].x; vy[i] = f.vel[i].y; vz[i] = f.vel[i].z
      var ctx = CombCtx[T](
        n: nf, h: h, h2: h * h, invH: kern.invH, cGradW: kern.cGradW, L: L,
        dt: subDt, sigma0: sigma0, sigmaT: T(-0.002), tRef: T(293.15), beta: beta, aMush: T(1.6e6), epsMush: T(1e-3),
        px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
        py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
        pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
        vx: cast[ptr UncheckedArray[T]](addr vx[0]), vy: cast[ptr UncheckedArray[T]](addr vy[0]), vz: cast[ptr UncheckedArray[T]](addr vz[0]),
        vxo: cast[ptr UncheckedArray[T]](addr vxo[0]), vyo: cast[ptr UncheckedArray[T]](addr vyo[0]), vzo: cast[ptr UncheckedArray[T]](addr vzo[0]),
        mass: cast[ptr UncheckedArray[T]](addr f.pMass[0]),
        temp: cast[ptr UncheckedArray[T]](addr f.temp[0]),
        fl: cast[ptr UncheckedArray[T]](addr f.liquidFrac[0]),
        vol: cast[ptr UncheckedArray[T]](addr vol[0]),
        phase: cast[ptr UncheckedArray[int]](addr phase[0]),
        pi: cast[ptr UncheckedArray[Sym3[T]]](addr pi[0]),
        fx: cast[ptr UncheckedArray[T]](addr fx[0]), fy: cast[ptr UncheckedArray[T]](addr fy[0]), fz: cast[ptr UncheckedArray[T]](addr fz[0]),
        hOut: cast[ptr UncheckedArray[T]](addr hOut[0]), tOut: cast[ptr UncheckedArray[T]](addr tOut[0]), flOut: cast[ptr UncheckedArray[T]](addr flOut[0]),
        enth: cast[ptr UncheckedArray[T]](addr f.enthalpy[0]),
        cnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
        slab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
        maxSlab: f.scratch.ffSlab.maxSlab,
        hasOv: f.scratch.ffSlab.hasOverflow,
        ovOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
        ovIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
        kern: kern,
        gx: cast[ptr UncheckedArray[T]](addr gx[0]), gy: cast[ptr UncheckedArray[T]](addr gy[0]), gz: cast[ptr UncheckedArray[T]](addr gz[0]))
      dispatch(combVolWorker, addr ctx)
      dispatch(combTensorWorker, addr ctx)
      dispatch(combForceWorker, addr ctx)
      dispatch(combThermWorker, addr ctx)
      dispatch(combIntegrateWorker, addr ctx)
      for i in 0 ..< nf:
        f.enthalpy[i] = hOut[i]
        f.temp[i] = tOut[i]
        f.liquidFrac[i] = flOut[i]
        f.vel[i] = vec3(vxo[i], vyo[i], vzo[i])
        f.pos[i] = f.pos[i] + f.vel[i] * subDt
        template clampAx(pc, vc: untyped) =
          if pc < T(0):
            pc = T(0)
            if vc < T(0): vc = T(0)
          elif pc > L:
            pc = L
            if vc > T(0): vc = T(0)
        clampAx(f.pos[i].x, f.vel[i].x)
        clampAx(f.pos[i].y, f.vel[i].y)
        clampAx(f.pos[i].z, f.vel[i].z)
  when defined(nimAllocStats):
    if checkAlloc:
      if allocStarted:
        let d = getAllocStats() - allocBefore
        allocStr = $d
  if par: pool.shutdown()
  var finite = true
  var mv = T(0)
  var tmin = f.temp[0]; var tmax = f.temp[0]
  var dy = T(0); var dc = 0
  var mushV = T(0)
  var h1 = 0.0
  for i in 0 ..< nf:
    if classify(f.vel[i].x) in {fcNan, fcInf, fcNegInf} or classify(f.pos[i].y) in {fcNan, fcInf, fcNegInf}: finite = false
    mv = max(mv, length(f.vel[i]))
    tmin = min(tmin, f.temp[i]); tmax = max(tmax, f.temp[i])
    if f.phaseId[i] == 1: dy += f.pos[i].y; inc dc
    elif f.liquidFrac[i] < T(0.5): mushV = max(mushV, length(f.vel[i]))
    h1 += float(f.pMass[i]) * float(f.enthalpy[i])
  var dtSum = T(0)
  var minD = T(1e9)
  for i in 0 ..< nf:
    if f.phaseId[i] == 1: dtSum += f.temp[i]
  for i in 0 ..< nf:
    for j in i + 1 ..< nf:
      minD = min(minD, length(f.pos[i] - f.pos[j]))
  (fluidStateHash(f), float(mv), float(nSubMax), float(substeps), finite, allocStr, float(tmin), float(tmax), float(dy / T(dc)), float(mushV), abs(h1 - h0tot) / abs(h0tot), float(dtSum / T(dc)), float(minD))

proc main() =
  echo "=== Cycle 86 Slice 22 combined pre-flight prototype ==="
  for rr in [1.0, 10.0]:
    discard runT1[float64]("f64", rr)
    discard runT1[float32]("f32", rr)
  discard runT2[float64]("f64")
  discard runT2[float32]("f32")
  runT3[float64]("f64")
  runT3[float32]("f32")
  runT4[float64]("f64")
  runT4[float32]("f32")
  for mr in [0.5, 5.0]:
    for jac in [false, true]:
      for pbc in [true, false]:
        if not jac and not pbc: continue
        let a = runT5[float64]("f64", mr, jac, pbc)
        let b = runT5[float32]("f32", mr, jac, pbc)
        let mode = if not jac: "GS" elif pbc: "Jacobi per-body N_B" else: "Jacobi total-count N"
        echo &"T5 mf/MB={mr:.1f} {mode}: |dP| f64={a.dP:.3e} f32={b.dP:.3e}; |dL| f64={a.dL:.3e} f32={b.dL:.3e}; max dE step f64={a.dEmax:.3e}; E1/E0 f64={a.eRatio:.4f}"
  let n64 = runT6[float64]("f64")
  let n32 = runT6[float32]("f32")
  echo &"T6 nSub parity (cap 64): f64={n64} f32={n32} identical={n64 == n32}"
  for cap in [false, true]:
    for sg in [0.05, 5.0, 2000.0]:
      if not cap and sg == 5.0: continue
      for is32 in [false, true]:
        var hs: seq[uint64] = @[]
        var info: seq[string] = @[]
        for nt in [0, 1, 4, 8]:
          if not is32:
            let r = runT7[float64]("f64", nt, cap, float64(sg), true)
            hs.add(r.hash)
            info.add(&"T{nt}: hash=0x{r.hash:016x} maxV={r.maxV:.4e} nSubMax={r.nSubMax:.0f} substeps={r.substeps:.0f} finite={r.finite} T=[{r.tMin:.2f},{r.tMax:.2f}] dropY={r.dropY:.5f} mushMaxV={r.mushV:.3e} hDrift={r.hDrift:.3e} dropT={r.dropT:.3f} minPairDist={r.minD:.4f} {r.allocs}")
          else:
            let r = runT7[float32]("f32", nt, cap, float32(sg), true)
            hs.add(r.hash)
            info.add(&"T{nt}: hash=0x{r.hash:016x} maxV={r.maxV:.4e} nSubMax={r.nSubMax:.0f} substeps={r.substeps:.0f} finite={r.finite} T=[{r.tMin:.2f},{r.tMax:.2f}] dropY={r.dropY:.5f} mushMaxV={r.mushV:.3e} hDrift={r.hDrift:.3e} dropT={r.dropT:.3f} minPairDist={r.minD:.4f} {r.allocs}")
        echo "--- T7 " & (if is32: "f32" else: "f64") & " capillaryCfl=" & $cap & " sigma0=" & $sg & " ---"
        for x in info: echo "  " & x
        echo &"  identical ser==T1==T4==T8: {hs[0] == hs[1] and hs[0] == hs[2] and hs[0] == hs[3]}"

main()
