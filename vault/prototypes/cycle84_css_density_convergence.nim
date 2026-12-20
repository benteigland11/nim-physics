## Cycle 84 (Slot 0) Follow-up Verification:
## 1) Mass-weighted vs Volume-weighted vs Adami-density-weighted Conservative CSS at 10:1 density ratio
## 2) R/dx convergence of 3D Droplet Laplace & Marangoni integrals (R/dx = 3.6, 5.4, 7.2)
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
func length[T](a: V3[T]): T {.inline.} = sqrt(dot(a, a))
func mulSym3[T](m: Sym3[T]; v: V3[T]): V3[T] {.inline.} =
  v3(m.xx * v.x + m.xy * v.y + m.xz * v.z, m.xy * v.x + m.yy * v.y + m.yz * v.z, m.xz * v.x + m.yz * v.y + m.zz * v.z)

func wendlandW[T: SomeFloat](r, h: T): T {.inline.} =
  if r >= h: return T(0)
  let q = r / h; let d = T(1) - q; let d2 = d * d
  (T(21.0) / (T(2.0) * T(PI) * h * h * h)) * (d2 * d2) * (T(1) + T(4) * q)

func wendlandGradW[T: SomeFloat](rv: V3[T]; r, h: T): V3[T] {.inline.} =
  if r >= h or r <= T(1e-24): return v3(T(0), T(0), T(0))
  let q = r / h; let d = T(1) - q
  rv * ((T(-210.0) / (T(PI) * h * h * h * h * h)) * (d * d * d))

proc testDropletFormulations[T: SomeFloat](nGrid: int; rhoRatio: T; label: string) =
  let L = T(0.70); let dx = L / T(nGrid); let h = T(2.1) * dx; let R = T(0.18)
  let center = v3(T(0.5) * L, T(0.5) * L, T(0.5) * L)
  let rho0 = T(1000.0); let rho1 = rho0 * rhoRatio; let vol0 = dx * dx * dx
  var pos: seq[V3[T]]; var phase: seq[int]; var mass: seq[T]; var rho0Arr: seq[T]
  for ix in 0 ..< nGrid:
    for iy in 0 ..< nGrid:
      for iz in 0 ..< nGrid:
        let p = v3((T(ix) + T(0.5)) * dx, (T(iy) + T(0.5)) * dx, (T(iz) + T(0.5)) * dx)
        let ph = if length(p - center) <= R: 1 else: 0
        let r0 = if ph == 1: rho1 else: rho0
        pos.add(p); phase.add(ph); rho0Arr.add(r0); mass.add(r0 * vol0)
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
  # Spatial hash or grid lookup for fast O(N) neighbor search
  let nCell = max(1, int(floor(L / h)))
  let cellSz = L / T(nCell)
  var buckets = newSeq[seq[int]](nCell * nCell * nCell)
  for i in 0 ..< n:
    let cx = min(nCell - 1, max(0, int(floor(pos[i].x / cellSz))))
    let cy = min(nCell - 1, max(0, int(floor(pos[i].y / cellSz))))
    let cz = min(nCell - 1, max(0, int(floor(pos[i].z / cellSz))))
    buckets[(cx * nCell + cy) * nCell + cz].add(i)
  var nbrs = newSeq[seq[int]](n); var vol = newSeq[T](n); var rho = newSeq[T](n)
  for i in 0 ..< n:
    let cx = min(nCell - 1, max(0, int(floor(pos[i].x / cellSz))))
    let cy = min(nCell - 1, max(0, int(floor(pos[i].y / cellSz))))
    let cz = min(nCell - 1, max(0, int(floor(pos[i].z / cellSz))))
    var sW = wendlandW(T(0), h)
    for dxC in -1 .. 1:
      let nxC = (cx + dxC + nCell) mod nCell
      for dyC in -1 .. 1:
        let nyC = (cy + dyC + nCell) mod nCell
        for dzC in -1 .. 1:
          let nzC = (cz + dzC + nCell) mod nCell
          for j in buckets[(nxC * nCell + nyC) * nCell + nzC]:
            if j == i: continue
            let r = length(pDelta(pos[i], pos[j]))
            if r < h: nbrs[i].add(j); sW += wendlandW(r, h)
    vol[i] = T(1) / sW
    rho[i] = mass[i] * sW
  var gVec = newSeq[V3[T]](n)
  for i in 0 ..< n:
    var g = v3(T(0), T(0), T(0))
    for j in nbrs[i]:
      if phase[j] != phase[i]:
        let rv = pDelta(pos[i], pos[j]); g = g + wendlandGradW(rv, length(rv), h) * vol[j]
    gVec[i] = g
  let sigma0 = T(0.05)
  let exactRadial = T(-8.0) * T(PI) * R * sigma0
  var piVol = newSeq[Sym3[T]](n)
  var piDen = newSeq[Sym3[T]](n)
  for i in 0 ..< n:
    let g = gVec[i]; let gLen = length(g)
    if gLen * h < T(0.05): continue
    let invG = T(1) / gLen; let nx = g.x * invG; let ny = g.y * invG; let nz = g.z * invG
    let s = sigma0 * gLen
    piVol[i] = Sym3[T](xx: s*(T(1)-nx*nx), xy: -s*nx*ny, xz: -s*nx*nz, yy: s*(T(1)-ny*ny), yz: -s*ny*nz, zz: s*(T(1)-nz*nz))
    let rOther = if phase[i] == 1: rho0 else: rho1
    let wDen = (T(2.0) * rho0Arr[i]) / (rho0Arr[i] + rOther)
    let sd = s * wDen
    piDen[i] = Sym3[T](xx: sd*(T(1)-nx*nx), xy: -sd*nx*ny, xz: -sd*nx*nz, yy: sd*(T(1)-ny*ny), yz: -sd*ny*nz, zz: sd*(T(1)-nz*nz))
  var frMass = T(0); var frVol = T(0); var frDen = T(0)
  var maxALightMass = T(0); var maxALightVol = T(0); var maxALightDen = T(0)
  var sumFDen = v3(T(0), T(0), T(0))
  for i in 0 ..< n:
    var fM = v3(T(0), T(0), T(0)); var fV = v3(T(0), T(0), T(0)); var fD = v3(T(0), T(0), T(0))
    let vi2 = vol[i] * vol[i]; let invR2i = T(1) / (rho[i] * rho[i])
    for j in nbrs[i]:
      let rv = pDelta(pos[i], pos[j]); let gw = wendlandGradW(rv, length(rv), h)
      let vj2 = vol[j] * vol[j]; let invR2j = T(1) / (rho[j] * rho[j])
      fM = fM + (mulSym3(piVol[i], gw) * invR2i + mulSym3(piVol[j], gw) * invR2j) * (mass[i] * mass[j])
      fV = fV + mulSym3(piVol[i], gw) * vi2 + mulSym3(piVol[j], gw) * vj2
      fD = fD + mulSym3(piDen[i], gw) * vi2 + mulSym3(piDen[j], gw) * vj2
    sumFDen = sumFDen + fD
    let rc = pos[i] - center; let rcLen = length(rc)
    if rcLen > T(1e-6):
      let rh = rc * (T(1) / rcLen)
      frMass += dot(fM, rh); frVol += dot(fV, rh); frDen += dot(fD, rh)
    if phase[i] == 0:
      maxALightMass = max(maxALightMass, length(fM) / mass[i])
      maxALightVol = max(maxALightVol, length(fV) / mass[i])
      maxALightDen = max(maxALightDen, length(fD) / mass[i])
  let errM = abs(frMass - exactRadial) / abs(exactRadial) * 100.0
  let errV = abs(frVol - exactRadial) / abs(exactRadial) * 100.0
  let errD = abs(frDen - exactRadial) / abs(exactRadial) * 100.0
  echo &"[{label} N={nGrid}^3 R/dx={R/dx:.2f} rhoRatio={rhoRatio:.1f}] LaplaceErr: MassW={errM:.2f}%, VolW={errV:.2f}%, DenW={errD:.2f}% | LightMaxAccel: MassW={maxALightMass:.3f}, VolW={maxALightVol:.3f}, DenW={maxALightDen:.3f} m/s^2 | |sumFDen|={length(sumFDen):.3e}"

when isMainModule:
  testDropletFormulations[float64](14, 1.0, "f64")
  testDropletFormulations[float64](21, 1.0, "f64")
  testDropletFormulations[float64](28, 1.0, "f64")
  testDropletFormulations[float64](14, 10.0, "f64")
  testDropletFormulations[float64](21, 10.0, "f64")
  testDropletFormulations[float32](14, 10.0, "f32")
