## Cycle 84 (Slot 0) Research Prototype:
## Multi-Phase Thermal Conduction, Multi-Species Latent-Heat Phase Change,
## and Liquid-Liquid Interfacial Conservative CSS Tension & Marangoni (Hu & Adams 2006 / Adami 2010).
import std/[math, strformat]

type
  V3[T: SomeFloat] = object
    x*, y*, z*: T
  Sym3[T: SomeFloat] = object
    xx*, xy*, xz*, yy*, yz*, zz*: T

func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func `+`[T](a, b: V3[T]): V3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`[T](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T](a, b: V3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func lenSq[T](a: V3[T]): T {.inline.} = dot(a, a)
func length[T](a: V3[T]): T {.inline.} = sqrt(lenSq(a))
func mulSym3[T](m: Sym3[T]; v: V3[T]): V3[T] {.inline.} =
  v3(m.xx * v.x + m.xy * v.y + m.xz * v.z, m.xy * v.x + m.yy * v.y + m.yz * v.z, m.xz * v.x + m.yz * v.y + m.zz * v.z)

func wendlandW[T: SomeFloat](r, h: T): T {.inline.} =
  if r >= h: return T(0)
  let q = r / h; let d = T(1) - q; let d2 = d * d
  let cW = T(21.0) / (T(2.0) * T(PI) * h * h * h)
  cW * (d2 * d2) * (T(1) + T(4) * q)

func wendlandGradW[T: SomeFloat](rv: V3[T]; r, h: T): V3[T] {.inline.} =
  if r >= h or r <= T(1e-24): return v3(T(0), T(0), T(0))
  let q = r / h; let d = T(1) - q
  let cGrad = T(-210.0) / (T(PI) * h * h * h * h * h)
  rv * (cGrad * (d * d * d))

func wendlandWPrimeOverR[T: SomeFloat](r, h: T): T {.inline.} =
  if r >= h: return T(0)
  let q = r / h; let d = T(1) - q
  let cGrad = T(-210.0) / (T(PI) * h * h * h * h * h)
  cGrad * (d * d * d)

func clearyK[T: SomeFloat](ka, kb: T): T {.inline.} =
  let s = ka + kb
  if s <= T(0): T(0) else: (T(4) * ka * kb) / s

proc runCompositeSlab[T: SomeFloat](label: string) =
  let nx = 24; let ny = 5; let nz = 5
  let dx = T(1.0) / T(nx); let h = T(2.1) * dx; let vol0 = dx * dx * dx; let eps2 = T(0.01) * h * h
  let k0 = T(1.0);  let rho0 = T(1000.0); let cp0 = T(4000.0)
  let k1 = T(10.0); let rho1 = T(5000.0); let cp1 = T(500.0)
  let tLeft = T(300.0); let tRight = T(400.0)
  var pos: seq[V3[T]]; var phase: seq[int]; var isWall: seq[bool]; var temp: seq[T]
  for ix in -3 ..< nx + 3:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        let x = (T(ix) + T(0.5)) * dx; let y = (T(iy) + T(0.5)) * dx; let z = (T(iz) + T(0.5)) * dx
        pos.add(v3(x, y, z))
        if ix < 0: phase.add(0); isWall.add(true); temp.add(tLeft)
        elif ix >= nx: phase.add(1); isWall.add(true); temp.add(tRight)
        elif x < T(0.5): phase.add(0); isWall.add(false); temp.add(T(350.0))
        else: phase.add(1); isWall.add(false); temp.add(T(350.0))
  let n = pos.len; let ly = T(ny) * dx; let lz = T(nz) * dx
  template pDelta(a, b: V3[T]): V3[T] =
    var rx = a.x - b.x; var ry = a.y - b.y; var rz = a.z - b.z
    if ry > T(0.5) * ly: ry -= ly
    elif ry < T(-0.5) * ly: ry += ly
    if rz > T(0.5) * lz: rz -= lz
    elif rz < T(-0.5) * lz: rz += lz
    v3(rx, ry, rz)
  var nbrs = newSeq[seq[int]](n)
  for i in 0 ..< n:
    if isWall[i]: continue
    for j in 0 ..< n:
      if j == i: continue
      if lenSq(pDelta(pos[i], pos[j])) < h * h: nbrs[i].add(j)
  var b = newSeq[T](n); var diag = newSeq[T](n); var p = newSeq[T](n)
  var r = newSeq[T](n); var z = newSeq[T](n); var ap = newSeq[T](n)
  for i in 0 ..< n:
    if isWall[i]: continue
    let ki = if phase[i] == 0: k0 else: k1
    var dAcc = T(0); var bAcc = T(0)
    for j in nbrs[i]:
      let kj = if phase[j] == 0: k0 else: k1
      let r2 = lenSq(pDelta(pos[i], pos[j]))
      let gij = vol0 * vol0 * clearyK(ki, kj) * (-wendlandWPrimeOverR(sqrt(r2), h)) * r2 / (r2 + eps2)
      dAcc += gij; bAcc += gij * (temp[j] - temp[i])
    diag[i] = max(dAcc, T(1e-30)); b[i] = bAcc
  proc applyA(xVec: seq[T]; yVec: var seq[T]) =
    for i in 0 ..< n:
      if isWall[i]: yVec[i] = T(0); continue
      let ki = if phase[i] == 0: k0 else: k1
      var acc = T(0)
      for j in nbrs[i]:
        let kj = if phase[j] == 0: k0 else: k1
        let r2 = lenSq(pDelta(pos[i], pos[j]))
        let gij = vol0 * vol0 * clearyK(ki, kj) * (-wendlandWPrimeOverR(sqrt(r2), h)) * r2 / (r2 + eps2)
        if isWall[j]: acc += gij * xVec[i]
        else: acc += gij * (xVec[i] - xVec[j])
      yVec[i] = acc
  var xSol = newSeq[T](n)
  for i in 0 ..< n: r[i] = b[i]
  var rzOld = T(0)
  for i in 0 ..< n:
    if not isWall[i]: z[i] = r[i] / diag[i]; p[i] = z[i]; rzOld += r[i] * z[i]
  var iters = 0
  for it in 0 ..< 400:
    inc iters; applyA(p, ap)
    var pAp = T(0)
    for i in 0 ..< n:
      if not isWall[i]: pAp += p[i] * ap[i]
    if pAp <= T(1e-30): break
    let alpha = rzOld / pAp; var rNorm2 = T(0)
    for i in 0 ..< n:
      if not isWall[i]: xSol[i] += alpha * p[i]; r[i] -= alpha * ap[i]; rNorm2 += r[i] * r[i]
    let tol = when T is float32: T(1e-6) else: T(1e-12)
    if sqrt(rNorm2) <= tol * max(sqrt(rzOld), T(1e-12)): break
    var rzNew = T(0)
    for i in 0 ..< n:
      if not isWall[i]: z[i] = r[i] / diag[i]; rzNew += r[i] * z[i]
    let beta = rzNew / max(rzOld, T(1e-30))
    for i in 0 ..< n:
      if not isWall[i]: p[i] = z[i] + beta * p[i]
    rzOld = rzNew
  for i in 0 ..< n:
    if not isWall[i]: temp[i] += xSol[i]
  let tIntExact = (k0 * tLeft + k1 * tRight) / (k0 + k1)
  var err2 = T(0); var ref2 = T(0); var maxErr = T(0)
  for i in 0 ..< n:
    if isWall[i]: continue
    let x = pos[i].x
    let tEx = if x < T(0.5): tLeft + (tIntExact - tLeft) * (x / T(0.5)) else: tIntExact + (tRight - tIntExact) * ((x - T(0.5)) / T(0.5))
    let e = abs(temp[i] - tEx)
    err2 += e * e; ref2 += (tEx - tLeft) * (tEx - tLeft)
    if e > maxErr: maxErr = e
  let relL2 = sqrt(err2 / ref2)
  let dt = T(10.0)
  var h0 = newSeq[T](n); var hCur = newSeq[T](n); var tIso = newSeq[T](n); var mArr = newSeq[T](n)
  var totH0 = T(0)
  for i in 0 ..< n:
    if isWall[i]: continue
    mArr[i] = (if phase[i] == 0: rho0 else: rho1) * vol0
    if phase[i] == 0: tIso[i] = T(280.0); h0[i] = cp0 * tIso[i] + T(0.5) * T(50000.0)
    else: tIso[i] = T(340.0); h0[i] = cp1 * tIso[i]
    hCur[i] = h0[i]; totH0 += mArr[i] * h0[i]
  var totH1 = T(0)
  for i in 0 ..< n:
    if isWall[i]: continue
    let ki = if phase[i] == 0: k0 else: k1
    var qOut = T(0)
    for j in nbrs[i]:
      if isWall[j]: continue
      let kj = if phase[j] == 0: k0 else: k1
      let r2 = lenSq(pDelta(pos[i], pos[j]))
      let gij = vol0 * vol0 * clearyK(ki, kj) * (-wendlandWPrimeOverR(sqrt(r2), h)) * r2 / (r2 + eps2)
      qOut += dt * gij * (tIso[i] - tIso[j])
    hCur[i] = h0[i] - qOut / mArr[i]; totH1 += mArr[i] * hCur[i]
  let relHErr = abs(totH1 - totH0) / abs(totH0)
  echo &"[{label}] Test 1 (Composite Slab 10:1 k, 5:1 rho, 8:1 cp): iters={iters}, relL2={relL2:.5e}, maxErr={maxErr:.4f} K, T_int_exact={tIntExact:.4f} K, isoLatentRelHErr={relHErr:.3e}"

proc runPlanarInterfaceTest[T: SomeFloat](label: string; rhoRatio: T) =
  let nx = 16; let ny = 6; let nz = 6; let dx = T(0.05); let h = T(2.1) * dx; let vol0 = dx * dx * dx
  let lx = T(nx) * dx; let ly = T(ny) * dx; let lz = T(nz) * dx
  let rho0 = T(1000.0); let rho1 = T(1000.0) * rhoRatio
  var pos: seq[V3[T]]; var phase: seq[int]; var temp: seq[T]; var mass: seq[T]
  for ix in 0 ..< nx:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        let x = (T(ix) + T(0.5)) * dx; let y = (T(iy) + T(0.5)) * dx; let z = (T(iz) + T(0.5)) * dx
        pos.add(v3(x, y, z))
        let ph = if x < T(0.5) * lx: 0 else: 1
        phase.add(ph); mass.add((if ph == 0: rho0 else: rho1) * vol0)
        temp.add(T(300.0) + T(50.0) * sin(T(2.0) * T(PI) * y / ly))
  let n = pos.len
  template pDelta(a, b: V3[T]): V3[T] =
    var rx = a.x - b.x; var ry = a.y - b.y; var rz = a.z - b.z
    if rx > T(0.5) * lx: rx -= lx
    elif rx < T(-0.5) * lx: rx += lx
    if ry > T(0.5) * ly: ry -= ly
    elif ry < T(-0.5) * ly: ry += ly
    if rz > T(0.5) * lz: rz -= lz
    elif rz < T(-0.5) * lz: rz += lz
    v3(rx, ry, rz)
  var vol = newSeq[T](n)
  for i in 0 ..< n:
    var sW = wendlandW(T(0), h)
    for j in 0 ..< n:
      if j == i: continue
      let r = length(pDelta(pos[i], pos[j]))
      if r < h: sW += wendlandW(r, h)
    vol[i] = T(1) / sW
  var gVec = newSeq[V3[T]](n); var sumDelta0 = T(0); var sumDelta1 = T(0)
  for i in 0 ..< n:
    var g = v3(T(0), T(0), T(0))
    for j in 0 ..< n:
      if phase[j] == phase[i]: continue
      let rv = pDelta(pos[i], pos[j]); let r = length(rv)
      if r < h: g = g + wendlandGradW(rv, r, h) * vol[j]
    gVec[i] = g; let gLen = length(g)
    if phase[i] == 0: sumDelta0 += vol[i] * gLen
    else: sumDelta1 += vol[i] * gLen
  let exactArea = T(2.0) * ly * lz; let measArea = sumDelta0 + sumDelta1
  let areaErr = abs(measArea - exactArea) / exactArea
  let sigma0 = T(0.05); let sigmaT = T(-0.0005)
  var piT = newSeq[Sym3[T]](n)
  for i in 0 ..< n:
    let g = gVec[i]; let gLen = length(g)
    if gLen * h < T(0.05): continue
    let invG = T(1) / gLen; let nx = g.x * invG; let ny = g.y * invG; let nz = g.z * invG
    let s = (sigma0 + sigmaT * (temp[i] - T(300.0))) * gLen
    piT[i] = Sym3[T](xx: s*(T(1)-nx*nx), xy: -s*nx*ny, xz: -s*nx*nz, yy: s*(T(1)-ny*ny), yz: -s*ny*nz, zz: s*(T(1)-nz*nz))
  var sumF = v3(T(0), T(0), T(0)); var maxFy = T(0)
  for i in 0 ..< n:
    var fi = v3(T(0), T(0), T(0)); let vi2 = vol[i] * vol[i]
    for j in 0 ..< n:
      if j == i: continue
      let rv = pDelta(pos[i], pos[j]); let r = length(rv)
      if r < h:
        let gw = wendlandGradW(rv, r, h); let vj2 = vol[j] * vol[j]
        fi = fi + mulSym3(piT[i], gw) * vi2 + mulSym3(piT[j], gw) * vj2
    sumF = sumF + fi
    if abs(fi.y) > maxFy: maxFy = abs(fi.y)
  echo &"[{label}] Test 2 (Planar 2-Phase rhoRatio={rhoRatio:.1f}): areaErr={areaErr*100:.4f}% (side0={sumDelta0/exactArea:.4f}, side1={sumDelta1/exactArea:.4f}), |sumF|={length(sumF):.3e} N, max|Fy|={maxFy:.4e} N"

proc runDropletTest[T: SomeFloat](label: string) =
  let nGrid = 14; let dx = T(0.05); let h = T(2.1) * dx; let L = T(nGrid) * dx; let R = T(0.18)
  let center = v3(T(0.5) * L, T(0.5) * L, T(0.5) * L)
  var pos: seq[V3[T]]; var phase: seq[int]
  for ix in 0 ..< nGrid:
    for iy in 0 ..< nGrid:
      for iz in 0 ..< nGrid:
        let p = v3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
        pos.add(p); phase.add(if length(p - center) <= R: 1 else: 0)
  let n = pos.len
  template pDelta(a, b: V3[T]): V3[T] =
    var rx = a.x - b.x; var ry = a.y - b.y; var rz = a.z - b.z
    if rx > T(0.5) * L: rx -= L
    elif rx < T(-0.5) * L: rx += L
    if ry > T(0.5) * L: ry -= L
    elif ry < T(-0.5) * L: ry += L
    if rz > T(0.5) * L: rz -= L
    elif rz < T(-0.5) * L: rz += L
    v3(rx, ry, rz)
  var nbrs = newSeq[seq[int]](n); var vol = newSeq[T](n)
  for i in 0 ..< n:
    var sW = wendlandW(T(0), h)
    for j in 0 ..< n:
      if j == i: continue
      let r = length(pDelta(pos[i], pos[j]))
      if r < h: nbrs[i].add(j); sW += wendlandW(r, h)
    vol[i] = T(1) / sW
  var gVec = newSeq[V3[T]](n); var measArea = T(0)
  for i in 0 ..< n:
    var g = v3(T(0), T(0), T(0))
    for j in nbrs[i]:
      if phase[j] != phase[i]:
        let rv = pDelta(pos[i], pos[j]); g = g + wendlandGradW(rv, length(rv), h) * vol[j]
    gVec[i] = g; measArea += vol[i] * length(g)
  let exactArea = T(4.0) * T(PI) * R * R
  let sigma0 = T(0.05); var piIso = newSeq[Sym3[T]](n)
  for i in 0 ..< n:
    let g = gVec[i]; let gLen = length(g)
    if gLen * h < T(0.05): continue
    let invG = T(1) / gLen; let nx = g.x * invG; let ny = g.y * invG; let nz = g.z * invG; let s = sigma0 * gLen
    piIso[i] = Sym3[T](xx: s*(T(1)-nx*nx), xy: -s*nx*ny, xz: -s*nx*nz, yy: s*(T(1)-ny*ny), yz: -s*ny*nz, zz: s*(T(1)-nz*nz))
  var sumRadial = T(0); var sumFIso = v3(T(0), T(0), T(0))
  for i in 0 ..< n:
    var fi = v3(T(0), T(0), T(0)); let vi2 = vol[i] * vol[i]
    for j in nbrs[i]:
      let rv = pDelta(pos[i], pos[j]); let gw = wendlandGradW(rv, length(rv), h); let vj2 = vol[j] * vol[j]
      fi = fi + mulSym3(piIso[i], gw) * vi2 + mulSym3(piIso[j], gw) * vj2
    sumFIso = sumFIso + fi
    let rc = pos[i] - center; let rcLen = length(rc)
    if rcLen > T(1e-6): sumRadial += dot(fi, rc * (T(1) / rcLen))
  let exactRadial = T(-8.0) * T(PI) * R * sigma0
  let laplaceErr = abs(sumRadial - exactRadial) / abs(exactRadial)
  let G = T(100.0); let sigmaT = T(-0.001); var piMar = newSeq[Sym3[T]](n)
  for i in 0 ..< n:
    let g = gVec[i]; let gLen = length(g)
    if gLen * h < T(0.05): continue
    let invG = T(1) / gLen; let nx = g.x * invG; let ny = g.y * invG; let nz = g.z * invG
    let s = sigmaT * (G * (pos[i].x - center.x)) * gLen
    piMar[i] = Sym3[T](xx: s*(T(1)-nx*nx), xy: -s*nx*ny, xz: -s*nx*nz, yy: s*(T(1)-ny*ny), yz: -s*ny*nz, zz: s*(T(1)-nz*nz))
  var sumFMar = v3(T(0), T(0), T(0)); var fxDrop = T(0); var fxAmb = T(0); var tangDot = T(0)
  for i in 0 ..< n:
    var fi = v3(T(0), T(0), T(0)); let vi2 = vol[i] * vol[i]
    for j in nbrs[i]:
      let rv = pDelta(pos[i], pos[j]); let gw = wendlandGradW(rv, length(rv), h); let vj2 = vol[j] * vol[j]
      fi = fi + mulSym3(piMar[i], gw) * vi2 + mulSym3(piMar[j], gw) * vj2
    sumFMar = sumFMar + fi
    if phase[i] == 1: fxDrop += fi.x
    else: fxAmb += fi.x
    let rc = pos[i] - center; let rcLen = length(rc)
    if rcLen > T(1e-6):
      let rh = rc * (T(1) / rcLen)
      let tx = v3(T(1) - rh.x * rh.x, -rh.x * rh.y, -rh.x * rh.z)
      tangDot += dot(fi, tx)
  let exactTangIntegral = (T(8.0) / T(3.0)) * T(PI) * R * R * sigmaT * G
  let tangErr = abs(tangDot - exactTangIntegral) / abs(exactTangIntegral)
  echo &"[{label}] Test 3 (3D Droplet R={R:.2f}m): areaErr={abs(measArea-exactArea)/exactArea*100:.2f}%, Laplace(sumFr={sumRadial:.5f} vs exact={exactRadial:.5f}, err={laplaceErr*100:.2f}%), |sumFIso|={length(sumFIso):.3e}"
  echo &"        Marangoni: tangIntegral={tangDot:.6e} vs exact={exactTangIntegral:.6e} (err={tangErr*100:.2f}%), |sumFMar|={length(sumFMar):.3e}, fxDrop={fxDrop:.5e}, fxAmb={fxAmb:.5e}"

proc runTripleJunctionTest[T: SomeFloat](label: string) =
  let nx = 12; let ny = 12; let nz = 4; let dx = T(0.05); let h = T(2.1) * dx
  let cx = T(0.5) * T(nx) * dx; let cy = T(0.5) * T(ny) * dx
  var pos: seq[V3[T]]; var phase: seq[int]
  for ix in 0 ..< nx:
    for iy in 0 ..< ny:
      for iz in 0 ..< nz:
        let x = (T(ix) + T(0.5)) * dx; let y = (T(iy) + T(0.5)) * dx; let z = (T(iz) + T(0.5)) * dx
        pos.add(v3(x, y, z))
        let ang = arctan2(y - cy, x - cx)
        phase.add(if ang < T(-PI)/T(3.0): 0 elif ang < T(PI)/T(3.0): 1 else: 2)
  let n = pos.len
  let sigMat = [[T(0.0), T(0.04), T(0.06)], [T(0.04), T(0.0), T(0.05)], [T(0.06), T(0.05), T(0.0)]]
  var vol = newSeq[T](n)
  for i in 0 ..< n:
    var sW = wendlandW(T(0), h)
    for j in 0 ..< n:
      if j == i: continue
      let r = length(pos[i] - pos[j])
      if r < h: sW += wendlandW(r, h)
    vol[i] = T(1) / sW
  var piT = newSeq[Sym3[T]](n)
  for i in 0 ..< n:
    let a = phase[i]; var gPhase: array[3, V3[T]]
    for j in 0 ..< n:
      let b = phase[j]
      if b == a: continue
      let rv = pos[i] - pos[j]; let r = length(rv)
      if r < h: gPhase[b] = gPhase[b] + wendlandGradW(rv, r, h) * vol[j]
    var pt: Sym3[T]
    for b in 0 ..< 3:
      if b == a or sigMat[a][b] <= T(0): continue
      let g = gPhase[b]; let gLen = length(g)
      if gLen * h < T(0.05): continue
      let invG = T(1) / gLen; let nx = g.x * invG; let ny = g.y * invG; let nz = g.z * invG; let s = sigMat[a][b] * gLen
      pt.xx += s*(T(1)-nx*nx); pt.xy -= s*nx*ny; pt.xz -= s*nx*nz; pt.yy += s*(T(1)-ny*ny); pt.yz -= s*ny*nz; pt.zz += s*(T(1)-nz*nz)
    piT[i] = pt
  var sumF = v3(T(0), T(0), T(0)); var maxF = T(0)
  for i in 0 ..< n:
    var fi = v3(T(0), T(0), T(0)); let vi2 = vol[i] * vol[i]
    for j in 0 ..< n:
      if j == i: continue
      let rv = pos[i] - pos[j]; let r = length(rv)
      if r < h:
        let gw = wendlandGradW(rv, r, h); let vj2 = vol[j] * vol[j]
        fi = fi + mulSym3(piT[i], gw) * vi2 + mulSym3(piT[j], gw) * vj2
    sumF = sumF + fi; let fLen = length(fi)
    if fLen > maxF: maxF = fLen
  echo &"[{label}] Test 4 (3-Phase Triple Junction asymmetric sigma 0.04/0.05/0.06): |sumF|={length(sumF):.3e} N, max|Fi|={maxF:.4e} N"

when isMainModule:
  runCompositeSlab[float64]("f64")
  runCompositeSlab[float32]("f32")
  runPlanarInterfaceTest[float64]("f64", 1.0)
  runPlanarInterfaceTest[float64]("f64", 10.0)
  runPlanarInterfaceTest[float32]("f32", 10.0)
  runDropletTest[float64]("f64")
  runDropletTest[float32]("f32")
  runTripleJunctionTest[float64]("f64")
  runTripleJunctionTest[float32]("f32")
