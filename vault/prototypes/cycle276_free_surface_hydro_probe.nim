## Cycle 276 probe (Note 277): one hydrostatic free-surface projection on the existing MAC Poisson widget.
import std/[math, strformat]
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib

proc run[T: SomeFloat](depth: float64, amp: float64, balanced: bool) =
  let nx = 16
  let nz = 12
  let h = T(1.0 / 16.0)
  let dt = T(0.01)
  let g = T(9.81)
  var d = GridDims(nx: nx, ny: 1, nz: nz)
  d.periodic = [false, true, false]
  let n = nx * nz
  var mask = newSeq[uint8](n)
  var eta = newSeq[T](nx)
  for i in 0 ..< nx:
    eta[i] = T(depth + amp * cos(PI * (float64(i) + 0.5) / float64(nx)))
    for k in 0 ..< nz:
      let c = d.cellIndex(i, 0, k)
      mask[c] = (if (T(k) + T(0.5)) * h < eta[i] + T(0.5) * h and T(k) * h < eta[i]: cellFluid else: cellOpen)
  var u = newSeq[T](d.uCount)
  var v = newSeq[T](d.vCount)
  var w = newSeq[T](d.wCount)
  for i in 0 ..< nx:
    for k in 1 ..< nz:
      let a = mask[d.cellIndex(i,0,k-1)]
      let b = mask[d.cellIndex(i,0,k)]
      if a == cellFluid or b == cellFluid:
        w[d.wIndex(i,0,k)] = -g * dt
  var rhs = newSeq[T](n)
  divergenceMac(d, h, u, v, w, rhs)
  for c in 0 ..< n:
    rhs[c] = (if mask[c] == cellFluid: -h*h/dt*rhs[c] else: T(0))

  # Ghost pressure in the neighbouring air cell, extrapolated from the liquid cell's column surface.
  proc ghost(i: int, axis: int, kAir: int): T =
    if balanced: g * (eta[i] - (T(kAir) + T(0.5)) * h) else: T(0)

  for i in 0 ..< nx:
    for k in 0 ..< nz:
      let c = d.cellIndex(i,0,k)
      if mask[c] != cellFluid: continue
      for (di, dk) in [(-1,0),(1,0),(0,-1),(0,1)]:
        let ii = i+di
        let kk = k+dk
        if ii >= 0 and ii < nx and kk >= 0 and kk < nz:
          if mask[d.cellIndex(ii,0,kk)] == cellOpen:
            rhs[c] += ghost(i, 0, kk)
  var p = newSeq[T](n)
  var sc = initCgScratch[T](d)
  let res = cgSolve(d, mask, rhs, p, (when T is float32: T(1e-6) else: T(1e-12)), 2000, sc)
  subtractGradientMac(d, mask, h, dt, p, u, v, w)
  for i in 0 ..< nx:
    for k in 0 ..< nz:
      let c = d.cellIndex(i,0,k)
      if mask[c] != cellFluid: continue
      for (di, dk) in [(-1,0),(1,0),(0,-1),(0,1)]:
        let ii = i+di
        let kk = k+dk
        if ii >= 0 and ii < nx and kk >= 0 and kk < nz:
          if mask[d.cellIndex(ii,0,kk)] == cellOpen:
            let gp = ghost(i,0,kk)
            if di != 0:
              u[d.uIndex(max(i,ii),0,k)] -= T(di) * dt / h * gp
            else:
              w[d.wIndex(i,0,max(k,kk))] -= T(dk) * dt / h * gp
  var umax = T(0)
  for x in u: umax = max(umax, abs(x))
  for x in w: umax = max(umax, abs(x))
  var bottom = T(0)
  bottom = p[d.cellIndex(0,0,0)]
  echo &"T={$T} depth={depth:.5f} amp={amp:.5f} balanced={balanced} max|u|={float64(umax):.6e} m/s bottom_p={float64(bottom):.6f} analytic={9.81*(float64(eta[0])-0.5*float64(h)):.6f} div={float64(maxAbsDivergence(d,mask,h,u,v,w)):.3e} iters={res.iterations}"

proc main() =
  for depth in [0.25, 0.265625, 0.28]:
    for balanced in [false, true]:
      run[float64](depth, 0.0, balanced)
      run[float32](depth, 0.0, balanced)
  for balanced in [false, true]:
    run[float64](0.28, 0.04, balanced)
main()
