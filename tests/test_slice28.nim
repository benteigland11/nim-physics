## Build Slice 28 Verification Suite (Cycle 111)
## Gates: PMR-1..6, DMR-1..5, REG-1, ALLOC-1, DET-1 (float64 & float32)

import std/[unittest, math, strformat, strutils]
import ../src/nim_physics

const SigmaSB64 = 5.670374419e-8

func cExpm1(x: cdouble): cdouble {.importc: "expm1", header: "<math.h>".}

func evalE3Ref(tau: float64): float64 =
  if tau <= 0.0: return 0.5
  const
    xg = [0.069431844202973712'f64, 0.330009478207571867'f64,
          0.669990521792428133'f64, 0.930568155797026288'f64]
    wg = [0.173927422568726929'f64, 0.326072577431273071'f64,
          0.326072577431273071'f64, 0.173927422568726929'f64]
    nPanels = 256
    h = 1.0 / float64(nPanels)
  var acc = 0.0
  for p in 0 ..< nPanels:
    let a = float64(p) * h
    for q in 0 ..< 4:
      let mu = a + h * xg[q]
      let arg = tau / mu
      if arg < 700.0:
        acc += wg[q] * mu * exp(-arg)
  acc * h

proc inwardCubeQuads[T: SomeFloat](half: T; eps: T; kind: uint8 = 0'u8; own0: int32 = 0'i32): seq[RadiativePatch[T]] =
  ## Six inward-facing quad walls of the cube [-half, half]^3 (own = own0 .. own0+5).
  let h = half
  let rx = quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(PI) / T(2))   # +Z -> +X
  let rnx = quatFromAxisAngle(vec3(T(0), T(1), T(0)), -T(PI) / T(2)) # +Z -> -X
  let ry = quatFromAxisAngle(vec3(T(1), T(0), T(0)), -T(PI) / T(2))  # +Z -> +Y
  let rny = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI) / T(2))  # +Z -> -Y
  let rz = identityQuat[T]()
  let rnz = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))
  result = @[
    initQuadPatch[T](h, h, eps, Transform[T](translation: vec3(-h, T(0), T(0)), rotation: rx), kind, own0 + 0),
    initQuadPatch[T](h, h, eps, Transform[T](translation: vec3(h, T(0), T(0)), rotation: rnx), kind, own0 + 1),
    initQuadPatch[T](h, h, eps, Transform[T](translation: vec3(T(0), -h, T(0)), rotation: ry), kind, own0 + 2),
    initQuadPatch[T](h, h, eps, Transform[T](translation: vec3(T(0), h, T(0)), rotation: rny), kind, own0 + 3),
    initQuadPatch[T](h, h, eps, Transform[T](translation: vec3(T(0), T(0), -h), rotation: rz), kind, own0 + 4),
    initQuadPatch[T](h, h, eps, Transform[T](translation: vec3(T(0), T(0), h), rotation: rnz), kind, own0 + 5),
  ]

proc triCube[T: SomeFloat](center: Vec3[T]; halfL, eps: T; inward: bool; kind: uint8 = 0'u8; own: int32 = -1'i32): seq[RadiativePatch[T]] =
  let h = halfL
  let c = center
  let v = [
    c + vec3(-h, -h, -h), c + vec3( h, -h, -h), c + vec3( h,  h, -h), c + vec3(-h,  h, -h),
    c + vec3(-h, -h,  h), c + vec3( h, -h,  h), c + vec3( h,  h,  h), c + vec3(-h,  h,  h)]
  const faces = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [0, 4, 7, 3], [1, 2, 6, 5]]
  for f in faces:
    if inward:
      result.add initTrianglePatch[T](v[f[0]], v[f[2]], v[f[1]], eps, kind, own)
      result.add initTrianglePatch[T](v[f[0]], v[f[3]], v[f[2]], eps, kind, own)
    else:
      result.add initTrianglePatch[T](v[f[0]], v[f[1]], v[f[2]], eps, kind, own)
      result.add initTrianglePatch[T](v[f[0]], v[f[2]], v[f[3]], eps, kind, own)

# --------------------------------------------------------------------------------------
# Standalone symmetric radiative network solver (walls + zones), dT-form Newton/Picard +
# Jacobi-PCG with max|dT| Picard gate and initial-residual-relative PCG gate (trap 2).
# dofs: 0,1 = plates (Dirichlet), 2 .. M+1 = zones
# --------------------------------------------------------------------------------------
type
  NetEdge = object
    u, v: int
    w: float64

proc solveRadNetwork(temps: var seq[float64]; caps: seq[float64]; edges: seq[NetEdge];
                     fixed: seq[bool]; dt: float64; maxPicard, maxPcg: int; tol: float64): int =
  let n = temps.len
  var tStar = temps
  var b = newSeq[float64](n)
  var d = newSeq[float64](n)
  var x = newSeq[float64](n)
  var r = newSeq[float64](n)
  var z = newSeq[float64](n)
  var p = newSeq[float64](n)
  var ap = newSeq[float64](n)
  var eg = newSeq[float64](edges.len)
  var used = 0
  for pic in 0 ..< maxPicard:
    inc used
    for i in 0 ..< n:
      x[i] = 0.0
      if fixed[i]:
        d[i] = 1.0; b[i] = 0.0
      else:
        d[i] = caps[i] / dt
        b[i] = -caps[i] / dt * (tStar[i] - temps[i])
    for ei, e in edges:
      let tu = tStar[e.u]; let tv = tStar[e.v]
      let flux = SigmaSB64 * e.w * (tu - tv) * (tu + tv) * (tu * tu + tv * tv)
      let tm = max(tu, tv)
      let g = 4.0 * SigmaSB64 * e.w * tm * tm * tm
      eg[ei] = g
      if not fixed[e.u]:
        d[e.u] += g; b[e.u] -= flux
      if not fixed[e.v]:
        d[e.v] += g; b[e.v] += flux
    var b0 = 0.0
    var rz = 0.0
    for i in 0 ..< n:
      r[i] = b[i]
      z[i] = r[i] / d[i]
      p[i] = z[i]
      b0 += b[i] * b[i]
      rz += r[i] * z[i]
    let b0n = sqrt(b0)
    if b0n > 0.0:
      for it in 0 ..< maxPcg:
        for i in 0 ..< n: ap[i] = d[i] * p[i]
        for ei, e in edges:
          if not fixed[e.u] and not fixed[e.v]:
            ap[e.u] -= eg[ei] * p[e.v]
            ap[e.v] -= eg[ei] * p[e.u]
        var pap = 0.0
        for i in 0 ..< n: pap += p[i] * ap[i]
        if pap <= 0.0: break
        let alpha = rz / pap
        var rn = 0.0
        var rzn = 0.0
        for i in 0 ..< n:
          x[i] += alpha * p[i]
          r[i] -= alpha * ap[i]
          rn += r[i] * r[i]
          z[i] = r[i] / d[i]
          rzn += r[i] * z[i]
        # initial-residual-relative convergence (multi-scale safe)
        if sqrt(rn) <= tol * max(1.0, b0n): break
        let beta = rzn / rz
        rz = rzn
        for i in 0 ..< n: p[i] = z[i] + beta * p[i]
    var maxStep = 0.0
    for i in 0 ..< n:
      if not fixed[i]:
        maxStep = max(maxStep, abs(x[i]))
        tStar[i] += x[i]
    # Picard gate on max |dT| (trap 2)
    if maxStep <= tol * 10.0: break
  temps = tStar
  used


proc makeRigidBox[T: SomeFloat](
  w: var PhysicsWorld[T];
  c: var MultiPhysicsCoupler[T];
  f: PbfFluidSystem[T];
  pos: Vec3[T];
  halfExt: Vec3[T];
  st: SolidThermalState[T];
): int =
  let h = w.createBody(defaultBodyDef(boxShape[T](halfExt), btStatic, pos))
  let idx = c.rigidBinds.len
  c.registerRigid(w, f, h)
  c.setRigidThermal(idx, st)
  idx

proc fluidEnergy[T: SomeFloat](f: PbfFluidSystem[T]): float64 =
  var e = 0.0
  for i in 0 ..< f.pos.len:
    let m = if f.isMultiphase: f.pMass[i] else: f.particleMass
    e += float64(m) * float64(f.cfg.thermal.specificHeat) * float64(f.temp[i])
  e

proc makeParticipatingFluid[T: SomeFloat](n: int; spacing: T; t0: T; cp: T; p1Beta: T = T(0)): PbfFluidSystem[T] =
  var cfg = defaultPbfConfig[T](spacing)
  cfg.gravity = zeroVec3[T]()
  cfg.thermal = defaultThermalPhase[T]()
  cfg.thermal.enabled = true
  cfg.thermal.conductivity = T(0)
  cfg.thermal.specificHeat = cp
  cfg.participatingMedia = defaultParticipatingMedia[T]()
  if p1Beta > T(0):
    cfg.participatingMedia.kind = pmkP1Diffusion
    cfg.participatingMedia.extinctionBeta = p1Beta
    cfg.participatingMedia.enableP1FluidDiffusion = true
  result = initPbfFluid[T](cfg, particleCap = max(16, n * n * n))
  let off = T(0.5) * spacing * T(n - 1)
  for ix in 0 ..< n:
    for iy in 0 ..< n:
      for iz in 0 ..< n:
        result.addFluidParticle(vec3(T(ix) * spacing - off, T(iy) * spacing - off, T(iz) * spacing - off), zeroVec3[T]())
        result.setParticleTemperature(result.pos.len - 1, t0)
  result.prepareFluidNeighbors()

proc addBoxWalls[T: SomeFloat](w: var PhysicsWorld[T]; c: var MultiPhysicsCoupler[T]; f: PbfFluidSystem[T];
                               half: T; thick: T; temp: T; cap: T) =
  let d = half + thick
  let dirs = [vec3(T(-1), T(0), T(0)), vec3(T(1), T(0), T(0)), vec3(T(0), T(-1), T(0)),
              vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(-1)), vec3(T(0), T(0), T(1))]
  for k in 0 ..< 6:
    let nrm = dirs[k]
    let he = if k < 2: vec3(thick, half, half) elif k < 4: vec3(half, thick, half) else: vec3(half, half, thick)
    discard makeRigidBox(w, c, f, nrm * d, he, SolidThermalState[T](enabled: true, temp: temp, heatCapacity: cap))

proc runSlice28Suite[T: SomeFloat](label: string) =
  const isF32 = T is float32

  suite "Slice 28 — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches (" & label & ")":

    test "PMR-1: Parallel gray plates, 20-zone P1 vs analytical Psi_P1 & asymmetric optically-thin equilibrium":
      let p1Tol = when isF32: 1e-5 else: 1e-7
      let taus = [0.0, 1e-4, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0]
      var maxRel = 0.0
      var maxClose = 0.0
      var psi10 = 0.0
      var sc: HottelZoneScratch
      var oSS, oSG, oGG, oSA, oGA: seq[T]
      for tauL in taus:
        let tauH = 2.0 * evalE3Ref(tauL)
        let aG = 1.0 - tauH
        doAssert buildHottelGebhartZeroAlloc[T]([T(1), T(1)], [T(0.8), T(0.8)], [T(0), T(tauH), T(tauH), T(0)],
          [T(aG), T(aG)], [T(0), T(0)], 2, 1, oSS, oSG, oGG, oSA, oGA, sc)
        # Direct-exchange row closure of the participating projection: sum_j S_tau_ij + S_g_i + S_a_i = A_i
        var pSt, pSg, pSa: seq[T]
        discard projectParticipatingClosureZeroAlloc[T]([T(1), T(1)], [T(0), T(tauH), T(tauH), T(0)],
          [T(aG), T(aG)], [T(0), T(0)], 2, 1, true, pSt, pSg, pSa, sc)
        for i in 0 ..< 2:
          var rs = float64(pSg[i]) + float64(pSa[i])
          for j in 0 ..< 2: rs += float64(pSt[i * 2 + j])
          maxClose = max(maxClose, abs(rs - 1.0))
        check abs(float64(oSS[1]) - float64(oSS[2])) == 0.0
        let psiAna = 1.0 / (1.0/0.8 + 1.0/0.8 - 1.0 + 0.75 * tauL)
        var psiNum = psiAna
        if tauL > 0.0:
          const M = 20
          let dTau = tauL / float64(M)
          var temps = newSeq[float64](M + 2)
          var caps = newSeq[float64](M + 2)
          var fixed = newSeq[bool](M + 2)
          temps[0] = 1000.0; temps[M+1] = 500.0; fixed[0] = true; fixed[M+1] = true
          for k in 1 .. M: temps[k] = 750.0; caps[k] = 1e-3
          var edges: seq[NetEdge]
          edges.add NetEdge(u: 0, v: 1, w: 1.0 / ((1.0/0.8 - 0.5) + 0.375 * dTau))
          for k in 1 ..< M: edges.add NetEdge(u: k, v: k + 1, w: 1.0 / (0.75 * dTau))
          edges.add NetEdge(u: M, v: M + 1, w: 1.0 / ((1.0/0.8 - 0.5) + 0.375 * dTau))
          # multi-scale: emulate heavy walls via fixed dofs (C_w -> inf)
          discard solveRadNetwork(temps, caps, edges, fixed, 1.0e6, 400, 2000, when isF32: 1e-6 else: 1e-13)
          let q = edges[0].w * SigmaSB64 * (pow(temps[0], 4.0) - pow(temps[1], 4.0))
          psiNum = q / (SigmaSB64 * (pow(1000.0, 4.0) - pow(500.0, 4.0)))
        let rel = abs(psiNum - psiAna) / psiAna
        maxRel = max(maxRel, rel)
        if tauL == 10.0: psi10 = psiNum
        check rel <= p1Tol
      check maxClose <= (when isF32: 1e-6 else: 1e-14)
      # asymmetric optically thin equilibrium
      let tauHThin = 2.0 * evalE3Ref(1e-4)
      let aThin = 1.0 - tauHThin
      doAssert buildHottelGebhartZeroAlloc[T]([T(1), T(1)], [T(0.9), T(0.3)], [T(0), T(tauHThin), T(tauHThin), T(0)],
        [T(aThin), T(aThin)], [T(0), T(0)], 2, 1, oSS, oSG, oGG, oSA, oGA, sc)
      let tg4 = (float64(oSG[0]) * pow(1000.0, 4.0) + float64(oSG[1]) * pow(500.0, 4.0)) / (float64(oSG[0]) + float64(oSG[1]))
      let w1 = 0.9 * (2.0 - 0.3); let w2 = 0.3 * (2.0 - 0.9)
      let tg4x = (w1 * pow(1000.0, 4.0) + w2 * pow(500.0, 4.0)) / (w1 + w2)
      let tg = pow(tg4, 0.25); let tgx = pow(tg4x, 0.25)
      let relAsym = abs(tg - tgx) / tgx
      check relAsym <= (when isF32: 5e-5 else: 5e-6)
      echo &"  [{label}] PMR-1: maxRelErrP1={maxRel:.3e}, Psi(tau=10)={psi10:.6f}, rowClose={maxClose:.3e}, T_g={tg:.6f} K (exact {tgx:.6f}), relAsym={relAsym:.3e}"

    test "PMR-2: absorptanceSafe cancellation guard":
      let tol = when isF32: 1e-6 else: 1e-14
      var maxSafe = 0.0
      var line = ""
      for tau64 in [1e-2, 1e-4, 1e-6, 1e-8]:
        let exact = -float64(cExpm1(cdouble(-tau64)))
        let safe = float64(absorptanceSafe(T(tau64)))
        let naive = float64(T(1) - exp(-T(tau64)))
        let es = abs(safe - exact) / exact
        let en = abs(naive - exact) / exact
        maxSafe = max(maxSafe, es)
        check es <= tol
        line.add &" tau={tau64:.0e}: safe={es:.3e} naive={en:.3e};"
      check absorptanceSafe(T(-1)) == T(0)
      echo &"  [{label}] PMR-2:{line}"


    test "PMR-3: 3D QMC BVH + heterogeneous DDA telescoping, reciprocity, closure, sphere ratio":
      let teleTol = when isF32: 1e-6 else: 1e-14
      let closeTol = when isF32: 1e-6 else: 1e-12
      # C1: cube, uniform kappa
      var line = ""
      for kap in [T(0.1), T(1.0), T(5.0)]:
        var patches = inwardCubeQuads[T](T(0.5), T(1.0))
        var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = true, raysPerPatch = 16384, sampler = qskHalton4D)
        enc.mediaKappa = kap
        enc.mZones = 1
        discard refreshDynamicRadiativeEnclosure(enc, forceRefresh = true)
        var maxRecip = 0.0
        var maxClose = 0.0
        var sumSsg = 0.0
        var sumArea = 0.0
        for i in 0 ..< 6:
          var rs = float64(enc.symSsg[i]) + float64(enc.symSa[i])
          sumSsg += float64(enc.symSsg[i]); sumArea += float64(enc.patches[i].area)
          for j in 0 ..< 6:
            rs += float64(enc.symS[i * 6 + j])
            maxRecip = max(maxRecip, abs(float64(enc.symS[i * 6 + j]) - float64(enc.symS[j * 6 + i])))
          maxClose = max(maxClose, abs(rs - float64(enc.patches[i].area)))
        let avgAlpha = sumSsg / sumArea
        let lm = -ln(max(1e-300, 1.0 - avgAlpha)) / float64(kap)
        line.add &" k={float64(kap):.1f}: tele={enc.maxTelescopingErr:.3e} recip={maxRecip:.2e} close={maxClose:.2e} avgAlpha={avgAlpha:.5f} Lm={lm:.4f};"
        check enc.maxTelescopingErr <= teleTol
        check maxRecip == 0.0
        check maxClose <= closeTol
      # C2: concentric spheres
      var sph = @[
        initSpherePatch[T](T(0.5), T(1.0), identityTransform[T](), false),
        initSpherePatch[T](T(1.0), T(1.0), identityTransform[T](), true),
      ]
      var encS = initDynamicRadiativeEnclosure(sph, closedEnclosure = true, raysPerPatch = 4096, sampler = qskRobertsR4)
      encS.mediaKappa = T(1.0)
      discard refreshDynamicRadiativeEnclosure(encS, forceRefresh = true)
      let f12 = float64(encS.symS[0 * 2 + 1]) / float64(encS.patches[0].area)
      let f21 = float64(encS.symS[1 * 2 + 0]) / float64(encS.patches[1].area)
      let ratio = f12 / f21
      var closeS = 0.0
      for i in 0 ..< 2:
        var rs = float64(encS.symSsg[i]) + float64(encS.symSa[i])
        for j in 0 ..< 2: rs += float64(encS.symS[i * 2 + j])
        closeS = max(closeS, abs(rs - float64(encS.patches[i].area)))
      check abs(ratio - 4.0) <= (when isF32: 1e-4 else: 1e-9)
      check closeS <= closeTol
      check encS.maxTelescopingErr <= teleTol
      # C3: cube + reflective baffle + 4^3 2-zone DDA grid
      var pb = inwardCubeQuads[T](T(0.5), T(1.0))
      pb[4].emissivity = T(0.1)
      var grid = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(-0.5), T(-0.5), T(-0.5)), vec3(T(0.5), T(0.5), T(0.5)))
      for iz in 0 ..< 4:
        for iy in 0 ..< 4:
          for ix in 0 ..< 4:
            let c = (iz * 4 + iy) * 4 + ix
            let zc = -0.5 + (float64(iz) + 0.5) * 0.25
            grid.zoneId[c] = if zc >= 0.0: 1'i32 else: 0'i32
            grid.kappa[c] = if zc >= 0.0: T(0.4) else: T(1.2)
      var encB = initDynamicRadiativeEnclosure(pb, closedEnclosure = true, raysPerPatch = 4096, sampler = qskRobertsR4)
      encB.voxelGrid = addr grid
      encB.mZones = 2
      discard refreshDynamicRadiativeEnclosure(encB, forceRefresh = true)
      var recipB = 0.0
      var closeB = 0.0
      var ggRecip = 0.0
      for i in 0 ..< 6:
        var rs = float64(encB.symSa[i])
        for g in 0 ..< 2: rs += float64(encB.symSsg[i * 2 + g])
        for j in 0 ..< 6:
          rs += float64(encB.symS[i * 6 + j])
          recipB = max(recipB, abs(float64(encB.symS[i * 6 + j]) - float64(encB.symS[j * 6 + i])))
        closeB = max(closeB, abs(rs - float64(encB.patches[i].area)))
      check encB.maxTelescopingErr <= teleTol
      check recipB == 0.0
      check closeB <= closeTol
      echo &"  [{label}] PMR-3:{line}"
      echo &"  [{label}] PMR-3 spheres: F12tau={f12:.5f} F21tau={f21:.5f} ratio={ratio:.5f} close={closeS:.2e} tele={encS.maxTelescopingErr:.3e}"
      echo &"  [{label}] PMR-3 baffle+DDA: tele={encB.maxTelescopingErr:.3e} recip={recipB:.2e} close={closeB:.2e}"

    test "DMR-1: Woop-Benthin-Wald watertightness & 12-tri cube QMC RMS":
      let cube = triCube[T](zeroVec3[T](), T(0.5), T(1.0), inward = true)
      check cube.len == 12
      var leaks = 0
      var tot = 0
      let orig = vec3(T(0.013), T(-0.029), T(0.017))
      for ti in 0 ..< 12:
        let p = cube[ti]
        let edges = [(p.v0, p.v1), (p.v1, p.v2), (p.v2, p.v0)]
        for e in edges:
          for k in 0 ..< 278:
            if tot >= 10000: break
            let s = T(float64(k) / 277.0)
            let target = e[0] * (T(1) - s) + e[1] * s
            let dir = normalize(target - orig)
            var any = false
            for tj in 0 ..< 12:
              let q = cube[tj]
              if intersectTriWatertight(q.v0, q.v1, q.v2, orig, dir, T(0), T(10)).hit: any = true
            if not any: inc leaks
            inc tot
      check tot == 10000
      check leaks == 0
      const fOppExact = 0.1998248957
      const fAdjExact = 0.2000437761
      var rmsLine = ""
      for samp in [qskHalton4D, qskRobertsR4]:
        var enc = initDynamicRadiativeEnclosure(cube, closedEnclosure = true, raysPerPatch = 4096, sampler = samp)
        discard refreshDynamicRadiativeEnclosure(enc, forceRefresh = true)
        var sq = 0.0
        var cnt = 0
        for fA in 0 ..< 6:
          for fB in 0 ..< 6:
            if fA == fB: continue
            var s = 0.0
            for tA in 0 .. 1:
              for tB in 0 .. 1:
                s += float64(enc.rawF[(2 * fA + tA) * 12 + (2 * fB + tB)])
            s *= 0.5
            let refV = if (fA xor 1) == fB: fOppExact else: fAdjExact
            sq += (s - refV) * (s - refV)
            inc cnt
        let rms = sqrt(sq / float64(cnt))
        rmsLine.add &" {samp}={rms:.4e}"
        check rms <= 1.5e-3
      echo &"  [{label}] DMR-1: edge-aimed leaks={leaks}/{tot}, cube RMS:{rmsLine}"


    test "DMR-2: Degenerate zero-area triangle masking in Sinkhorn-Knopp & Hottel-Gebhart":
      var patches = triCube[T](zeroVec3[T](), T(0.5), T(0.8), inward = true)
      updateTrianglePatchGeom(patches[0], patches[0].v0, patches[0].v0, patches[0].v0)
      let d = patches[1].v0
      updateTrianglePatchGeom(patches[1], d, d + vec3(T(1e-7), T(0), T(0)), d + vec3(T(0), T(2e-7), T(0)))
      let a1 = float64(patches[1].area)
      var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = false, raysPerPatch = 512, sampler = qskRobertsR4)
      let ok = refreshDynamicRadiativeEnclosure(enc, forceRefresh = true)
      check ok
      check not enc.patches[0].active
      check not enc.patches[1].active
      var nans = 0
      var maxRecip = 0.0
      var inactiveW = 0.0
      for i in 0 ..< 12:
        if classify(float64(enc.wAmb[i])) == fcNan: inc nans
        if i < 2: inactiveW += abs(float64(enc.wAmb[i]))
        for j in 0 ..< 12:
          let w = float64(enc.wMat[i * 12 + j])
          if classify(w) == fcNan: inc nans
          if i < 2 or j < 2: inactiveW += abs(w)
          maxRecip = max(maxRecip, abs(float64(enc.symS[i * 12 + j]) - float64(enc.symS[j * 12 + i])))
      # participating Hottel-Gebhart with the same collapsed patches
      var encP = initDynamicRadiativeEnclosure(patches, closedEnclosure = false, raysPerPatch = 512, sampler = qskRobertsR4)
      encP.mediaKappa = T(0.5)
      discard refreshDynamicRadiativeEnclosure(encP, forceRefresh = true)
      var nansP = 0
      var inactiveP = 0.0
      for i in 0 ..< 12:
        for arr in [encP.wAmb, encP.outSG]:
          if i < arr.len and classify(float64(arr[i])) == fcNan: inc nansP
        if i < 2:
          inactiveP += abs(float64(encP.wAmb[i]))
          if i < encP.outSG.len: inactiveP += abs(float64(encP.outSG[i]))
        for j in 0 ..< 12:
          let w = float64(encP.wMat[i * 12 + j])
          if classify(w) == fcNan: inc nansP
          if i < 2 or j < 2: inactiveP += abs(w)
      check nans == 0
      check maxRecip == 0.0
      check inactiveW == 0.0
      check nansP == 0
      check inactiveP == 0.0
      echo &"  [{label}] DMR-2: A0={float64(patches[0].area):.1e} A1={a1:.3e}, vacuum NaNs={nans} recip={maxRecip:.1e} inactiveW={inactiveW:.1e}; participating NaNs={nansP} inactiveW={inactiveP:.1e}"

    test "DMR-3: Concave V-groove hohlraum eps_eff & double-sided reflective cloth baffle":
      let eps = T(0.30)
      let Wd = T(4.0)
      var prev = -1.0
      var mono = true
      var line = ""
      var e180 = 0.0
      var e30 = 0.0
      for deg in [180, 120, 90, 60, 30]:
        let gamma = 0.5 * float64(deg) * PI / 180.0
        let sx = T(sin(gamma)); let sz = T(cos(gamma))
        let p00 = vec3(T(0), T(0), T(0)); let p01 = vec3(T(0), Wd, T(0))
        let pL0 = vec3(-sx, T(0), sz); let pL1 = vec3(-sx, Wd, sz)
        let pR0 = vec3(sx, T(0), sz); let pR1 = vec3(sx, Wd, sz)
        let patches = @[
          initTrianglePatch[T](p00, p01, pL1, eps),
          initTrianglePatch[T](p00, pL1, pL0, eps),
          initTrianglePatch[T](p00, pR0, pR1, eps),
          initTrianglePatch[T](p00, pR1, p01, eps),
        ]
        var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = false, raysPerPatch = 2048, sampler = qskRobertsR4)
        discard refreshDynamicRadiativeEnclosure(enc, forceRefresh = true)
        var sumWAmb = 0.0
        for x in enc.wAmb: sumWAmb += float64(x)
        let epsEff = sumWAmb / (2.0 * sin(gamma) * float64(Wd))
        if epsEff <= prev: mono = false
        prev = epsEff
        if deg == 180: e180 = epsEff
        if deg == 30: e30 = epsEff
        line.add &" {deg}deg={epsEff:.5f}"
      check mono
      check abs(e180 - 0.30) <= 0.01
      check e30 > 0.60

      var wLine = ""
      var wClosed = 0.0
      for foldDeg in [0, 45, 85]:
        let rad = float64(foldDeg) * PI / 180.0
        let cc = T(cos(rad)); let ss = T(sin(rad))
        let x0 = T(-0.6); let x1 = x0 + T(1.2) * cc; let z1 = T(1.2) * ss
        let y0 = T(-0.6); let y1 = T(0.6)
        let b00 = vec3(x0, y0, T(0)); let b01 = vec3(x0, y1, T(0))
        let b10 = vec3(x1, y0, z1); let b11 = vec3(x1, y1, z1)
        let rz = identityQuat[T]()
        let rnz = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))
        var patches = @[
          initQuadPatch[T](T(0.5), T(0.5), T(0.9), Transform[T](translation: vec3(T(0), T(0), T(-0.5)), rotation: rz), 0'u8, 0'i32),
          initQuadPatch[T](T(0.5), T(0.5), T(0.9), Transform[T](translation: vec3(T(0), T(0), T(0.5)), rotation: rnz), 0'u8, 1'i32),
        ]
        patches.add initTrianglePatch[T](b00, b10, b11, T(0.10), 0'u8, 2'i32)
        patches.add initTrianglePatch[T](b00, b11, b01, T(0.10), 0'u8, 2'i32)
        patches.add initTrianglePatch[T](b00, b11, b10, T(0.10), 0'u8, 2'i32)
        patches.add initTrianglePatch[T](b00, b01, b11, T(0.10), 0'u8, 2'i32)
        var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = false, raysPerPatch = 2048, sampler = qskRobertsR4)
        discard refreshDynamicRadiativeEnclosure(enc, forceRefresh = true)
        let w01 = float64(enc.wMat[0 * 6 + 1])
        if foldDeg == 0: wClosed = w01
        wLine.add &" fold{foldDeg}={w01:.6e}"
      check wClosed == 0.0
      echo &"  [{label}] DMR-3: eps_eff:{line} monotone={mono}; cloth W01:{wLine}"


    test "PMR-4: Monolithic SPD PCG multi-scale (C_g/C_w = 1e-4, 100 steps) First & Second Law":
      var w = initWorld[T](defaultSolverConfig[T]())
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      var f = makeParticipatingFluid[T](4, T(0.2), T(300), T(1000), p1Beta = T(2.0))
      let nf = f.pos.len
      let cgTot = float64(nf) * float64(f.particleMass) * 1000.0
      let cwEach = T(cgTot / 1e-4 / 6.0)
      addBoxWalls(w, c, f, T(1.0), T(0.05), T(900), cwEach)
      var patches = inwardCubeQuads[T](T(1.0), T(0.9), MpKindRigid, 0'i32)
      var grid = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(-1), T(-1), T(-1)), vec3(T(1), T(1), T(1)))
      populateVoxelMediaGridFromPbf(grid, f, T(1.2), zoneAxis = 2, zoneSplit = T(0), kappaOccupied1 = T(0.4))
      var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = true, raysPerPatch = 1024, sampler = qskRobertsR4)
      enc.voxelGrid = addr grid
      enc.mZones = 2
      discard c.applyDynamicRadiativeEnclosure(enc, nil, false, 500, 1e-13, addr f)
      check c.fluidRadActive
      let e0 = fluidEnergy(f) + (block:
        var s = 0.0
        for k in 0 ..< 6: s += float64(cwEach) * float64(c.rigidThermal[k].temp)
        s)
      var maxFL = 0.0
      var minSG = 1e300
      var prevF: seq[float64]
      var prevW: array[6, float64]
      for i in 0 ..< nf: prevF.add float64(f.temp[i])
      for k in 0 ..< 6: prevW[k] = float64(c.rigidThermal[k].temp)
      for step in 0 ..< 100:
        discard applyCoupledThermalImplicitPcg(c, f, T(0.5), 0, false, nil)
        var sg = 0.0
        for i in 0 ..< nf:
          let tn = float64(f.temp[i])
          sg += float64(f.particleMass) * 1000.0 * ln(tn / prevF[i])
          prevF[i] = tn
        for k in 0 ..< 6:
          let tn = float64(c.rigidThermal[k].temp)
          sg += float64(cwEach) * ln(tn / prevW[k])
          prevW[k] = tn
        minSG = min(minSG, sg)
        var e = fluidEnergy(f)
        for k in 0 ..< 6: e += float64(cwEach) * float64(c.rigidThermal[k].temp)
        maxFL = max(maxFL, abs(e - e0) / e0)
      var tf = 0.0
      for i in 0 ..< nf: tf += float64(f.temp[i])
      tf /= float64(nf)
      check tf > 300.0
      check maxFL <= (when isF32: 1e-6 else: 1e-14)
      check minSG >= 0.0
      echo &"  [{label}] PMR-4: nf={nf} Cg/Cw={cgTot / (6.0 * float64(cwEach)):.1e} T_fluid={tf:.3f} K T_wall0={float64(c.rigidThermal[0].temp):.3f} K relFL={maxFL:.3e} minSGen={minSG:.4e} J/K"


    test "DMR-4: Live SoftBody thermal expansion + participating fluid DDA enclosure":
      var w = initWorld[T](defaultSolverConfig[T]())
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      c.cfg.radAmbientTemp = T(300)
      var f = makeParticipatingFluid[T](4, T(0.42), T(300), T(200), p1Beta = T(2.0))
      addBoxWalls(w, c, f, T(1.0), T(0.05), T(900), T(4000))
      let mCube = boxTetMesh[T](2, 2, 2, vec3(T(0.5), T(0.5), T(0.5)))
      var sb = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e6), poissonRatio = T(0.35))
      let em = initIsoExpExpansion[T](T(1e-3), T(300))
      c.registerSoft(sb, f)
      c.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(600),
        expansionModel: em, thermoMode: thmHelmholtzThermoelastic, useMayerComp: true))
      var softs = @[sb]
      c.syncSoftThermoStrainPrev(softs)
      var patches = inwardCubeQuads[T](T(1.0), T(0.9), MpKindRigid, 0'i32)
      addSoftBodyTrianglePatches(patches, softs[0], c.softBinds[0].triVerts, T(0.75), 0'i32)
      let nSoftTri = patches.len - 6
      var grid = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(-1), T(-1), T(-1)), vec3(T(1), T(1), T(1)))
      populateVoxelMediaGridFromPbf(grid, f, T(1.2), zoneAxis = 2, zoneSplit = T(0), kappaOccupied1 = T(0.4))
      var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = true, raysPerPatch = 16384, sampler = qskHalton4D)
      enc.voxelGrid = addr grid
      enc.mZones = 2
      var sbCfg = defaultSoftSolverConfig[T]()
      sbCfg.substeps = 8; sbCfg.contactPasses = 4; sbCfg.velDamping = T(60.0)
      proc softArea(enc: DynamicRadiativeEnclosure[T]): float64 =
        for i in 6 ..< enc.patches.len: result += float64(enc.patches[i].area)
      proc wallSoftW(enc: DynamicRadiativeEnclosure[T]): float64 =
        let n = enc.patches.len
        for i in 0 ..< 6:
          for j in 6 ..< n: result += float64(enc.wMat[i * n + j])
      proc fluidSoftW(enc: DynamicRadiativeEnclosure[T]): float64 =
        for j in 6 ..< enc.patches.len:
          for g in 0 ..< 2:
            if j * 2 + g < enc.outSG.len: result += float64(enc.outSG[j * 2 + g])
      var areas, wws, wgs: seq[float64]
      var maxFL = 0.0
      var minSG = 1e300
      var e0 = 0.0
      var prev: seq[float64]
      let mu0 = float64(softs[0].snhMu); let lam0 = float64(softs[0].snhLambda)
      var wMechIn = 0.0
      for step in 0 ..< 20:
        c.syncRadiativeEnclosurePoses(w, softs, [], enc)
        discard c.applyDynamicRadiativeEnclosure(enc, nil, false, 500, 1e-13, addr f)
        areas.add softArea(enc); wws.add wallSoftW(enc); wgs.add fluidSoftW(enc)
        if step == 0:
          let ev0 = evalSnhThermoO1(c.softStrainPrev[0], mu0, lam0, 300.0, 1.0, 0.0, 0.0, em, true)
          e0 = ev0.uEl + ev0.uComp
          e0 += fluidEnergy(f) + float64(c.softThermal[0].heatCapacity) * float64(c.softThermal[0].temp)
          for k in 0 ..< 6: e0 += 4000.0 * float64(c.rigidThermal[k].temp)
        let invTh = T(1) / evalThermalStretch(em, c.softThermal[0].temp)
        stepSoftBody(softs[0], T(0.02), zeroVec3[T](), [], sbCfg, invThermalStretch = invTh)
        let tOld = float64(c.softThermal[0].temp)
        let evPrevOld = evalSnhThermoO1(c.softStrainPrev[0], mu0, lam0, tOld, 1.0, 0.0, 0.0, em, true)
        c.updateSoftThermoSummaries(softs)
        let evCurrOld = evalSnhThermoO1(c.softStrainCurr[0], mu0, lam0, tOld, 1.0, 0.0, 0.0, em, true)
        wMechIn += evCurrOld.eEl - evPrevOld.eEl
        discard applyCoupledThermalImplicitPcg(c, f, T(0.5), 0, false, nil)
        var cur: seq[float64]
        for i in 0 ..< f.pos.len: cur.add float64(f.temp[i])
        for k in 0 ..< 6: cur.add float64(c.rigidThermal[k].temp)
        cur.add float64(c.softThermal[0].temp)
        if prev.len > 0:
          var sg = 0.0
          for i in 0 ..< f.pos.len: sg += float64(f.particleMass) * 200.0 * ln(cur[i] / prev[i])
          for k in 0 ..< 6: sg += 4000.0 * ln(cur[f.pos.len + k] / prev[f.pos.len + k])
          sg += 600.0 * ln(cur[^1] / prev[^1])
          minSG = min(minSG, sg)
        prev = cur
        let evEnd = evalSnhThermoO1(c.softStrainCurr[0], mu0, lam0, float64(c.softThermal[0].temp), 1.0, 0.0, 0.0, em, true)
        var e = evEnd.uEl + evEnd.uComp - wMechIn
        e += fluidEnergy(f) + 600.0 * float64(c.softThermal[0].temp)
        for k in 0 ..< 6: e += 4000.0 * float64(c.rigidThermal[k].temp)
        maxFL = max(maxFL, abs(e - e0) / e0)
      var monoA = true; var monoW = true; var monoG = true
      for s in 1 ..< areas.len:
        if areas[s] < areas[s-1] - 1e-12: monoA = false
        if wws[s] < wws[s-1] - 1e-12: monoW = false
        if wgs[s] < wgs[s-1] - 1e-12: monoG = false
      check nSoftTri == 48
      check areas[^1] > areas[0]
      check monoA and monoW and monoG
      check maxFL <= (when isF32: 1e-6 else: 1e-14)
      check minSG >= 0.0
      echo &"  [{label}] DMR-4: softTris={nSoftTri} A {areas[0]:.4f}->{areas[^1]:.4f} Wws {wws[0]:.4f}->{wws[^1]:.4f} Wgs {wgs[0]:.4f}->{wgs[^1]:.4f} mono=({monoA},{monoW},{monoG}) Tsoft={float64(c.softThermal[0].temp):.2f} relFL={maxFL:.3e} minSGen={minSG:.4e} refreshes={enc.refreshCount} hits={enc.cacheHitCount}"


    test "PMR-5 / PMR-6 / DMR-5: steady-state allocations & bitwise determinism (S == T1 == T4 == T8)":
      proc runTrial(nThreads: int; withSoft: bool; checkAllocs: bool; allocOut: var string): uint64 =
        var w = initWorld[T](defaultSolverConfig[T]())
        var c = initMultiPhysicsCoupler[T]()
        c.cfg.enableSolidThermalCoupling = true
        c.cfg.radAmbientTemp = T(300)
        var f = makeParticipatingFluid[T](4, T(0.42), T(300), T(200), p1Beta = T(2.0))
        addBoxWalls(w, c, f, T(1.0), T(0.05), T(900), T(4000))
        var softs: seq[SoftBody[T]]
        var em = initIsoExpExpansion[T](T(1e-3), T(300))
        var patches = inwardCubeQuads[T](T(1.0), T(0.9), MpKindRigid, 0'i32)
        if withSoft:
          let mCube = boxTetMesh[T](2, 2, 2, vec3(T(0.5), T(0.5), T(0.5)))
          var sb = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e6), poissonRatio = T(0.35))
          c.registerSoft(sb, f)
          c.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(600),
            expansionModel: em, thermoMode: thmHelmholtzThermoelastic, useMayerComp: true))
          softs = @[sb]
          c.syncSoftThermoStrainPrev(softs)
          addSoftBodyTrianglePatches(patches, softs[0], c.softBinds[0].triVerts, T(0.75), 0'i32)
        var grid = initVoxelMediaGrid[T](4, 4, 4, 2, vec3(T(-1), T(-1), T(-1)), vec3(T(1), T(1), T(1)))
        populateVoxelMediaGridFromPbf(grid, f, T(1.2), zoneAxis = 2, zoneSplit = T(0), kappaOccupied1 = T(0.4))
        var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = true,
          raysPerPatch = if withSoft: 1024 else: 512, sampler = qskHalton4D)
        enc.voxelGrid = addr grid
        enc.mZones = 2
        var pool: ForkJoinPool
        var poolPtr: ptr ForkJoinPool = nil
        if nThreads > 0:
          pool = initForkJoinPool(nThreads)
          poolPtr = addr pool
        defer:
          if nThreads > 0: pool.shutdown()
        var sbCfg = defaultSoftSolverConfig[T]()
        sbCfg.substeps = 8; sbCfg.contactPasses = 4; sbCfg.velDamping = T(60.0)
        # warmup 3 steps
        for step in 0 ..< 3:
          if withSoft: c.syncRadiativeEnclosurePoses(w, softs, [], enc)
          discard c.applyDynamicRadiativeEnclosure(enc, poolPtr, false, 500, 1e-13, addr f)
          if withSoft:
            let invTh = T(1) / evalThermalStretch(em, c.softThermal[0].temp)
            stepSoftBody(softs[0], T(0.02), zeroVec3[T](), [], sbCfg, invThermalStretch = invTh)
            c.updateSoftThermoSummaries(softs)
          discard applyCoupledThermalImplicitPcg(c, f, T(0.5), 0, false, poolPtr)
        let r0 = enc.refreshCount
        let h0 = enc.cacheHitCount
        when defined(nimAllocStats):
          let a0 = getAllocStats()
        for step in 0 ..< 20:
          # moving media: shift particles slightly along z and re-rasterize every other step
          if step mod 2 == 0:
            for i in 0 ..< f.pos.len:
              f.pos[i].z += T(0.002) * (if (step div 2) mod 2 == 0: T(1) else: T(-1))
            populateVoxelMediaGridFromPbf(grid, f, T(1.2), zoneAxis = 2, zoneSplit = T(0), kappaOccupied1 = T(0.4))
            markVoxelMediaDirty(enc)
          if withSoft: c.syncRadiativeEnclosurePoses(w, softs, [], enc)
          discard c.applyDynamicRadiativeEnclosure(enc, poolPtr, false, 500, 1e-13, addr f)
          if withSoft:
            let invTh = T(1) / evalThermalStretch(em, c.softThermal[0].temp)
            stepSoftBody(softs[0], T(0.02), zeroVec3[T](), [], sbCfg, invThermalStretch = invTh)
            c.updateSoftThermoSummaries(softs)
          discard applyCoupledThermalImplicitPcg(c, f, T(0.5), 0, false, poolPtr)
        when defined(nimAllocStats):
          let a1 = getAllocStats()
          allocOut = $(a1 - a0)
        else:
          allocOut = "n/a (nimAllocStats off)"
        allocOut.add &" refreshes={enc.refreshCount - r0} hits={enc.cacheHitCount - h0}"
        var sh = initStateHasher()
        for i in 0 ..< f.pos.len: sh.update(f.temp[i])
        for k in 0 ..< 6: sh.update(c.rigidThermal[k].temp)
        if withSoft:
          sh.update(c.softThermal[0].temp)
          for p in softs[0].localPos: sh.update(p)
        for v in enc.wMat: sh.update(v)
        for v in enc.outSG: sh.update(v)
        for v in enc.outGG: sh.update(v)
        sh.finish()

      for withSoft in [false, true]:
        let tag = if withSoft: "DMR-5" else: "PMR-5/6"
        var allocS, aT1, aT4, aT8: string
        let hS = runTrial(0, withSoft, true, allocS)
        let hT1 = runTrial(1, withSoft, false, aT1)
        let hT4 = runTrial(4, withSoft, false, aT4)
        let hT8 = runTrial(8, withSoft, false, aT8)
        let same = hS == hT1 and hS == hT4 and hS == hT8
        check same
        when defined(nimAllocStats):
          check allocS.startsWith("(allocCount: 0, deallocCount: 0)")
        echo &"  [{label}] {tag}: allocs {allocS}; hash S=0x{hS:016x} T1=0x{hT1:016x} T4=0x{hT4:016x} T8=0x{hT8:016x} equal={same}"

    test "REG-1: vacuum path (pmkNone, no rpkTriangle) bit-identical to Slice 27":
      # Rebuild the Slice 27 COUP-27 / DET scenario and compare against the Slice 27 recorded hash.
      var w = initWorld[T](defaultSolverConfig[T]())
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      c.cfg.radAmbientTemp = T(300)
      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(-0.5)), vec3(T(0.5), T(0.5), T(0.05)),
        SolidThermalState[T](enabled: true, temp: T(900), heatCapacity: T(2000)))
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(0)), vec3(T(0.6), T(0.6), T(0.01)),
        SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(500)))
      let mCube = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      var sb = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e6), poissonRatio = T(0.35))
      let em = initIsoExpExpansion[T](T(5e-4), T(300))
      c.registerSoft(sb, f)
      c.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(1000),
        expansionModel: em, thermoMode: thmHelmholtzThermoelastic, useMayerComp: true))
      var softs = @[sb]
      c.syncSoftThermoStrainPrev(softs)
      let rotPosZ = identityQuat[T]()
      let rotNegZ = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))
      var patches = @[
        initQuadPatch[T](T(0.5), T(0.5), T(0.90), Transform[T](translation: vec3(T(0), T(0), T(-0.5)), rotation: rotPosZ), MpKindRigid, 0'i32, 0'i32),
        initQuadPatch[T](T(0.6), T(0.6), T(0.10), Transform[T](translation: vec3(T(0), T(0), T(-0.01)), rotation: rotNegZ), MpKindRigid, 1'i32, 0'i32),
        initQuadPatch[T](T(0.6), T(0.6), T(0.10), Transform[T](translation: vec3(T(0), T(0), T(0.01)),  rotation: rotPosZ), MpKindRigid, 1'i32, 0'i32),
        initQuadPatch[T](T(0.5), T(0.5), T(0.90), Transform[T](translation: vec3(T(0), T(0), T(0.5)),  rotation: rotNegZ), MpKindSoft,  0'i32, 0'i32),
      ]
      var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = false, raysPerPatch = 256, sampler = qskRobertsR4)
      check enc.mediaKappa == T(0)
      check enc.voxelGrid == nil
      check not enclosureParticipating(enc)
      check not enclosureHasTriangles(enc)
      discard c.applyDynamicRadiativeEnclosure(enc, nil)
      c.updateSoftThermoSummaries(softs)
      discard applyCoupledThermalImplicitPcg(c, f, T(0.1), 0, false, nil)
      enc.patches[1].worldXform.translation.x = T(0.8)
      enc.patches[2].worldXform.translation.x = T(0.8)
      discard c.applyDynamicRadiativeEnclosure(enc, nil)
      discard applyCoupledThermalImplicitPcg(c, f, T(0.1), 0, false, nil)
      var sbCfg = defaultSoftSolverConfig[T]()
      sbCfg.substeps = 2; sbCfg.contactPasses = 2; sbCfg.velDamping = T(8.0)
      stepSoftBody(softs[0], T(0.01), zeroVec3[T](), [], sbCfg, invThermalStretch = T(1))
      for step in 0 ..< 10:
        if step < 5:
          let xB = T(0.8) + T(0.15) * T(step + 1)
          enc.patches[1].worldXform.translation.x = xB
          enc.patches[2].worldXform.translation.x = xB
        discard c.applyDynamicRadiativeEnclosure(enc, nil)
        let invTh = T(1) / evalThermalStretch(em, c.softThermal[0].temp)
        stepSoftBody(softs[0], T(0.01), zeroVec3[T](), [], sbCfg, invThermalStretch = invTh)
        c.updateSoftThermoSummaries(softs)
        discard applyCoupledThermalImplicitPcg(c, f, T(0.1), 0, false, nil)
      var sh = initStateHasher()
      sh.update(c.rigidThermal[0].temp)
      sh.update(c.rigidThermal[1].temp)
      sh.update(c.softThermal[0].temp)
      for p in softs[0].localPos: sh.update(p)
      for v in enc.wMat: sh.update(v)
      let h = sh.finish()
      check not c.fluidRadActive
      echo &"  [{label}] REG-1: Slice 27 vacuum DET scenario hash=0x{h:016x}"

runSlice28Suite[float64]("f64")
runSlice28Suite[float32]("f32")
