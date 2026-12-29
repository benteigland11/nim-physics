## Slice 68 probe (Cycle 269): matrix-free coupled pressure solve, rigid sphere in closed tank.
## One projection from rest with gravity gives the discrete initial acceleration a0;
## compare with a0 = g (rs - rf) / (rs + Ca rf), Ca = 1/2 (sphere, unbounded potential flow).
import std/[math, strformat, times, os, strutils]

type Face = object
  c: int          # fluid cell index
  d: array[3, float64]  # unit normal from fluid into body
  r: array[3, float64]  # face centre minus body COM

proc cross(a, b: array[3, float64]): array[3, float64] =
  [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]

proc run[T: SomeFloat](N: int; R: float64; rhoS: float64; tol: float64; split = false): tuple[a0z, ax, wmax, ca: float64; iters: int; nvox: int; resid: float64; secs: float64; jsum: float64] =
  let t0 = epochTime()
  let h = 1.0; let dt = 1.0; let g = 1.0; let rhoF = 1.0
  let n = N*N*N
  template idx(i, j, k: int): int = i + N*(j + N*k)
  let cx = N.float64 / 2.0
  var kind = newSeq[uint8](n)
  var nvox = 0
  var Ixx = 0.0
  for k in 0..<N:
    for j in 0..<N:
      for i in 0..<N:
        let x = i.float64 + 0.5 - cx; let y = j.float64 + 0.5 - cx; let z = k.float64 + 0.5 - cx
        if x*x + y*y + z*z <= R*R:
          kind[idx(i,j,k)] = 1; inc nvox
          Ixx += (y*y + z*z) + 1.0/6.0
  let m = rhoS * nvox.float64 * h*h*h
  let I = rhoS * Ixx
  # body faces
  var faces: seq[Face]
  let dirs = [[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]]
  for k in 0..<N:
    for j in 0..<N:
      for i in 0..<N:
        if kind[idx(i,j,k)] != 0: continue
        for d in dirs:
          let a = i+d[0]; let b = j+d[1]; let c = k+d[2]
          if a < 0 or b < 0 or c < 0 or a >= N or b >= N or c >= N: continue
          if kind[idx(a,b,c)] == 1:
            let dd = [d[0].float64, d[1].float64, d[2].float64]
            let fc = [i.float64+0.5+0.5*dd[0]-cx, j.float64+0.5+0.5*dd[1]-cx, k.float64+0.5+0.5*dd[2]-cx]
            faces.add Face(c: idx(i,j,k), d: dd, r: fc)
  let hh = h*h
  proc gatherJ(p: seq[T]): array[6, float64] =
    for f in faces:
      let pc = p[f.c].float64 * hh
      let rd = cross(f.r, f.d)
      for q in 0..2: result[q] += pc*f.d[q]; result[3+q] += pc*rd[q]
  proc applyA(p: seq[T]; y: var seq[T]) =
    let cL = dt*h/rhoF
    for k in 0..<N:
      for j in 0..<N:
        for i in 0..<N:
          let c = idx(i,j,k)
          if kind[c] != 0: y[c] = T(0); continue
          var s = 0.0
          let pc = p[c].float64
          if i > 0 and kind[c-1] == 0: s += pc - p[c-1].float64
          if i < N-1 and kind[c+1] == 0: s += pc - p[c+1].float64
          if j > 0 and kind[c-N] == 0: s += pc - p[c-N].float64
          if j < N-1 and kind[c+N] == 0: s += pc - p[c+N].float64
          if k > 0 and kind[c-N*N] == 0: s += pc - p[c-N*N].float64
          if k < N-1 and kind[c+N*N] == 0: s += pc - p[c+N*N].float64
          y[c] = T(cL*s)
    let Jp = gatherJ(p)
    let U = [Jp[0]/m, Jp[1]/m, Jp[2]/m, Jp[3]/I, Jp[4]/I, Jp[5]/I]
    for f in faces:
      let rd = cross(f.r, f.d)
      let v = f.d[0]*U[0]+f.d[1]*U[1]+f.d[2]*U[2] + rd[0]*U[3]+rd[1]*U[4]+rd[2]*U[5]
      y[f.c] += T(dt*hh*v)
  # provisional velocities: uniform g dt (-z) on fluid faces and body
  # split: hydrostatic pressure removed analytically; fluid u* = 0, body gets reduced gravity (exact voxel buoyancy)
  let us = if split: [0.0, 0.0, 0.0] else: [0.0, 0.0, -g*dt]
  let ubz = if split: -g*dt*(1.0 - rhoF/rhoS) else: -g*dt
  var rhs = newSeq[T](n)
  for k in 0..<N:
    for j in 0..<N:
      for i in 0..<N:
        let c = idx(i,j,k)
        if kind[c] != 0: continue
        var dv = 0.0
        for d in dirs:
          let a = i+d[0]; let b = j+d[1]; let cc = k+d[2]
          if a < 0 or b < 0 or cc < 0 or a >= N or b >= N or cc >= N: continue  # wall: zero flux
          dv += hh*(us[0]*d[0].float64 + us[1]*d[1].float64 + us[2]*d[2].float64)
        rhs[c] = T(-dv)
  if split:
    for f in faces: rhs[f.c] = T(rhs[f.c].float64 - hh*f.d[2]*ubz)
  proc removeMean(x: var seq[T]) =
    var s = 0.0; var cnt = 0
    for c in 0..<n:
      if kind[c] == 0: s += x[c].float64; inc cnt
    let mu = s / cnt.float64
    for c in 0..<n:
      if kind[c] == 0: x[c] = T(x[c].float64 - mu)
  removeMean(rhs)
  var p = newSeq[T](n); var r = rhs; var z = newSeq[T](n); var dvec = r; var Ad = newSeq[T](n)
  proc dot(a, b: seq[T]): float64 =
    for c in 0..<n: result += a[c].float64*b[c].float64
  var rr = dot(r, r); let r0 = sqrt(rr)
  var it = 0
  while it < 20000 and sqrt(rr) > tol*r0:
    applyA(dvec, Ad)
    let alpha = rr / dot(dvec, Ad)
    for c in 0..<n:
      p[c] = T(p[c].float64 + alpha*dvec[c].float64); r[c] = T(r[c].float64 - alpha*Ad[c].float64)
    removeMean(r)
    let rn = dot(r, r)
    let beta = rn / rr
    for c in 0..<n: dvec[c] = T(r[c].float64 + beta*dvec[c].float64)
    rr = rn; inc it
  # true residual
  applyA(p, Ad); var tr = 0.0
  for c in 0..<n: tr += (rhs[c].float64 - Ad[c].float64)^2
  let Jp = gatherJ(p)
  let Uz = ubz + dt*Jp[2]/m
  let a0z = Uz/dt
  let ax = (dt*Jp[0]/m)/dt
  let wmax = max(abs(dt*Jp[3]/I), max(abs(dt*Jp[4]/I), abs(dt*Jp[5]/I)))
  # Ca from a0 = -g (rs-rf)/(rs+Ca rf) (gravity -z)
  let ca = if abs(rhoS - rhoF) > 1e-12: ((-g*(rhoS-rhoF))/a0z - rhoS)/rhoF else: NaN
  # closed-surface check: J * const = 0
  var ones = newSeq[T](n)
  for c in 0..<n: (if kind[c] == 0: ones[c] = T(1))
  let J1 = gatherJ(ones)
  (a0z, ax, wmax, ca, it, nvox, sqrt(tr)/r0, epochTime()-t0, abs(J1[0])+abs(J1[1])+abs(J1[2])+abs(J1[3])+abs(J1[4])+abs(J1[5]))

when isMainModule:
  echo "prec\tN\tR\tN/D\trhoS\tnvox\tvoxVol/sphVol\ta0z\tCa_eff\t|ax|\t|w|\titers\trelres\tJ1\tsecs"
  proc row[T](N: int; R, rs: float64; tol: float64; split = false) =
    let o = run[T](N, R, rs, tol, split)
    stdout.write(if split: "S-" else: "")
    let vr = o.nvox.float64 / (4.0/3.0*PI*R*R*R)
    echo &"{$T}\t{N}\t{R}\t{N.float64/(2*R):.2f}\t{rs}\t{o.nvox}\t{vr:.4f}\t{o.a0z:.6f}\t{o.ca:.4f}\t{o.ax:.2e}\t{o.wmax:.2e}\t{o.iters}\t{o.resid:.1e}\t{o.jsum:.1e}\t{o.secs:.1f}"
  let mode = if paramCount() > 0: paramStr(1) else: "all"
  if mode in ["all", "res"]:
    for (N, R) in [(24, 3.0), (32, 4.0), (48, 6.0), (64, 8.0), (32, 3.0), (48, 3.0), (64, 3.0), (48, 4.0), (64, 4.0), (64, 6.0)]:
      row[float64](N, R, 2.0, 1e-10)
  if mode in ["all", "rho"]:
    for rs in [0.01, 0.1, 0.5, 0.9, 1.0, 1.1, 2.0, 8.0, 100.0]:
      row[float64](32, 4.0, rs, 1e-10)
  if mode in ["all", "split"]:
    for (N, R) in [(24, 3.0), (32, 4.0), (48, 6.0), (64, 8.0), (48, 3.0), (64, 3.0), (64, 4.0), (64, 6.0)]:
      row[float64](N, R, 2.0, 1e-10, true)
    for rs in [0.01, 0.1, 0.5, 0.9, 1.0, 1.1, 8.0, 100.0]:
      row[float64](32, 4.0, rs, 1e-10, true)
    for rs in [0.1, 1.0, 2.0]:
      row[float32](32, 4.0, rs, 1e-5, true)
  if mode in ["all", "f32"]:
    for rs in [0.1, 1.0, 2.0, 8.0]:
      row[float32](32, 4.0, rs, 1e-5)
