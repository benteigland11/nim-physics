## Drag closures for unresolved coupling between spherical particles and a fluid,
## plus trilinear transfer and a weighted-Laplacian correction on regular lattices.
##
## Correlation coefficients are published empirical constants (Schiller-Naumann 1933,
## Ergun 1952, Wen-Yu 1966, Richardson-Zaki 1954, Gidaspow 1994, Di Felice 1994).
## Per-particle drag coefficients are linear: force = beta * (u_fluid - u_particle).
## Volumetric coefficients are per unit mixture volume. Slip is interstitial.

import std/math


func particleReynolds*[T: SomeFloat](rho, mu, d, slip: T; eps: T = T(1)): T =
  ## Re = rho * eps * |slip| * d / mu.
  rho * eps * abs(slip) * d / mu

func schillerNaumannCd*[T: SomeFloat](re: T): T =
  ## Schiller-Naumann drag coefficient; 0.44 from Re = 1000. Infinite at Re = 0.
  if re >= T(1000): T(0.44)
  elif re <= T(0): T(Inf)
  else: T(24) / re * (T(1) + T(0.15) * pow(re, T(0.687)))

func schillerNaumannBeta*[T: SomeFloat](rho, mu, d, slip: T): T =
  ## Linear drag coefficient of one isolated sphere.
  let s = abs(slip)
  let re = rho * s * d / mu
  if re >= T(1000):
    T(0.5) * T(0.44) * rho * T(PI) * d * d / T(4) * s
  else:
    T(3) * T(PI) * mu * d * (T(1) + T(0.15) * pow(re, T(0.687)))

func diFeliceCd*[T: SomeFloat](re: T): T =
  ## Dallavalle drag coefficient used by the Di Felice correlation.
  if re <= T(0): T(Inf)
  else:
    let a = T(0.63) + T(4.8) / sqrt(re)
    a * a

func diFeliceChi*[T: SomeFloat](re: T): T =
  ## Di Felice voidage exponent; tends to 3.7 as Re -> 0.
  if re <= T(0): return T(3.7)
  let a = T(1.5) - log10(re)
  T(3.7) - T(0.65) * exp(-a * a / T(2))

func diFeliceBeta*[T: SomeFloat](rho, mu, d, slip, eps: T): T =
  ## Linear drag coefficient of one sphere in a suspension (Di Felice 1994).
  let s = abs(slip)
  let k = rho * eps * d / mu
  let re = k * s
  # cd * |slip| = (0.63 + 4.8 / sqrt(Re))^2 * |slip|, expanded to stay finite at rest.
  let cdSlip = T(0.63) * T(0.63) * s + T(2) * T(0.63) * T(4.8) * sqrt(s / k) + T(4.8) * T(4.8) / k
  T(0.5) * rho * T(PI) * d * d / T(4) * eps * eps * cdSlip * pow(eps, -diFeliceChi(re))

func diFeliceForce*[T: SomeFloat](rho, mu, d: T; slip: T; eps: T): T =
  ## Signed one-dimensional Di Felice drag force on one sphere.
  diFeliceBeta(rho, mu, d, slip, eps) * slip

func ergunPressureGradient*[T: SomeFloat](superficial, eps, d, rho, mu: T): T =
  ## Signed Ergun pressure gradient (Pa/m) for a superficial velocity.
  let a = T(1) - eps
  T(150) * mu * a * a * superficial / (eps * eps * eps * d * d) +
    T(1.75) * rho * a * superficial * abs(superficial) / (eps * eps * eps * d)

func ergunPressureDrop*[T: SomeFloat](superficial, eps, d, rho, mu, bedLength: T): T =
  ## Ergun pressure drop across a bed of the given length.
  ergunPressureGradient(superficial, eps, d, rho, mu) * bedLength

func wenYuCdSlip[T: SomeFloat](rho, mu, d, s, eps: T): T =
  ## cd * |slip| * eps * rho / d, finite at rest.
  let re = rho * eps * s * d / mu
  if s == T(0):
    T(24) * mu / (d * d)
  elif re < T(1000):
    T(24) * mu / (d * d) * (T(1) + T(0.15) * pow(re, T(0.687)))
  else:
    T(0.44) * eps * rho * s / d

func gidaspowVolumetricBeta*[T: SomeFloat](rho, mu, d, slip, eps: T): T =
  ## Interphase momentum coefficient per mixture volume: Ergun below eps = 0.8, Wen-Yu otherwise.
  if eps < T(0.8):
    let a = T(1) - eps
    T(150) * a * a * mu / (eps * d * d) + T(1.75) * a * rho * abs(slip) / d
  else:
    T(0.75) * wenYuCdSlip(rho, mu, d, abs(slip), eps) * (T(1) - eps) * pow(eps, T(-2.65))

func gidaspowBeta*[T: SomeFloat](rho, mu, d, slip, eps: T): T =
  ## Linear drag coefficient of one sphere under the Gidaspow combination.
  let vp = T(PI) * d * d * d / T(6)
  if eps < T(0.8):
    vp * (T(150) * (T(1) - eps) * mu / (eps * d * d) + T(1.75) * rho * abs(slip) / d)
  else:
    vp * T(0.75) * wenYuCdSlip(rho, mu, d, abs(slip), eps) * pow(eps, T(-2.65))

func archimedesNumber*[T: SomeFloat](rhoP, rho, mu, d, gravity: T): T =
  rho * (rhoP - rho) * gravity * d * d * d / (mu * mu)

func wenYuUmf*[T: SomeFloat](rhoP, rho, mu, d, gravity: T): T =
  ## Wen-Yu minimum fluidization velocity. Zero when the particles are not denser than the fluid.
  let ar = archimedesNumber(rhoP, rho, mu, d, gravity)
  if ar <= T(0): return T(0)
  let root = sqrt(T(33.7) * T(33.7) + T(0.0408) * ar)
  # Rationalized form of sqrt(...) - 33.7.
  T(0.0408) * ar / (root + T(33.7)) * mu / (rho * d)

func ergunUmf*[T: SomeFloat](rhoP, rho, mu, d, gravity, eps: T): T =
  ## Minimum fluidization velocity from balancing the Ergun gradient against buoyant weight.
  let w = (rhoP - rho) * gravity * (T(1) - eps)
  if w <= T(0): return T(0)
  let a = T(1.75) * rho * (T(1) - eps) / (eps * eps * eps * d)
  let b = T(150) * mu * (T(1) - eps) * (T(1) - eps) / (eps * eps * eps * d * d)
  T(2) * w / (b + sqrt(b * b + T(4) * a * w))

func richardsonZakiN*[T: SomeFloat](re: T): T =
  ## Piecewise Richardson-Zaki hindered-settling exponent for an unbounded suspension.
  if re < T(0.2): T(4.65)
  elif re < T(1): T(4.4) * pow(re, T(-0.03))
  elif re <= T(500): T(4.4) * pow(re, T(-0.1))
  else: T(2.4)

func schillerNaumannTerminal*[T: SomeFloat](rhoP, rho, mu, d, gravity: T): T =
  ## Terminal speed magnitude of an isolated sphere balancing buoyant weight and Schiller-Naumann drag.
  let net = abs(rhoP - rho) * abs(gravity) * T(PI) * d * d * d / T(6)
  if net == T(0): return T(0)
  var lo = T(0)
  var hi = net / (T(3) * T(PI) * mu * d)   # Stokes speed is an upper bound for the viscous branches
  # Ensure the upper bound brackets the root even if the Newton branch differs.
  while schillerNaumannBeta(rho, mu, d, hi) * hi < net:
    hi *= T(2)
  for _ in 0 ..< (when T is float32: 60 else: 100):
    let mid = T(0.5) * (lo + hi)
    if schillerNaumannBeta(rho, mu, d, mid) * mid < net: lo = mid else: hi = mid
    if mid == lo and mid == hi: break
  T(0.5) * (lo + hi)

# ---------------------------------------------------------------- trilinear transfer

type
  RegularLattice* = object
    ## Node counts of a 3D lattice; x varies fastest.
    dims*: array[3, int]
    periodic*: array[3, bool]

  LatticeStencil*[T: SomeFloat] = object
    index*: array[8, int32]
    weight*: array[8, T]

func initRegularLattice*(dims: array[3, int]; periodic: array[3, bool] = [false, false, false]): RegularLattice =
  RegularLattice(dims: dims, periodic: periodic)

func latticeIndex*(l: RegularLattice; i, j, k: int): int {.inline.} =
  (k * l.dims[1] + j) * l.dims[0] + i

func trilinearWeights*[T: SomeFloat](l: RegularLattice; coord: array[3, T]): LatticeStencil[T] =
  ## Trilinear weights at a point given in lattice units, where node 0 lies at coordinate 0.
  ## Periodic axes wrap; other axes clamp to the outermost nodes.
  var i0, i1: array[3, int]
  var f: array[3, T]
  for a in 0 .. 2:
    let n = l.dims[a]
    var s = coord[a]
    if l.periodic[a]:
      s = s - floor(s / T(n)) * T(n)
      if s < T(0): s += T(n)
      if s >= T(n): s = T(0)
      let b = floor(s)
      i0[a] = int(b)
      if i0[a] >= n: i0[a] = 0
      f[a] = (if int(b) >= n: T(0) else: s - b)
      i1[a] = (if i0[a] + 1 == n: 0 else: i0[a] + 1)
    else:
      if s <= T(0):
        i0[a] = 0; i1[a] = 0; f[a] = T(0)
      elif s >= T(n - 1):
        i0[a] = n - 1; i1[a] = n - 1; f[a] = T(0)
      else:
        let b = floor(s)
        i0[a] = int(b)
        i1[a] = i0[a] + 1
        f[a] = s - b
  for k in 0 .. 1:
    for j in 0 .. 1:
      for i in 0 .. 1:
        let q = (k * 2 + j) * 2 + i
        let x = (if i == 0: i0[0] else: i1[0])
        let y = (if j == 0: i0[1] else: i1[1])
        let z = (if k == 0: i0[2] else: i1[2])
        result.index[q] = int32(latticeIndex(l, x, y, z))
        result.weight[q] = (if i == 0: T(1) - f[0] else: f[0]) *
                           (if j == 0: T(1) - f[1] else: f[1]) *
                           (if k == 0: T(1) - f[2] else: f[2])

func sampleLattice*[T: SomeFloat](s: LatticeStencil[T]; field: openArray[T]): T {.inline.} =
  for q in 0 .. 7:
    result += s.weight[q] * field[int(s.index[q])]

func spreadLattice*[T: SomeFloat](s: LatticeStencil[T]; value: T; field: var openArray[T]) {.inline.} =
  ## Adjoint of sampleLattice: field[c] += weight[c] * value.
  for q in 0 .. 7:
    if s.weight[q] != T(0):
      field[int(s.index[q])] += s.weight[q] * value

func spreadLatticeScaled*[T: SomeFloat](s: LatticeStencil[T]; value: T; divisor: openArray[T];
                                        field: var openArray[T]) {.inline.} =
  ## Transpose spread divided by a per-node mass: field[c] += weight[c] * value / divisor[c].
  for q in 0 .. 7:
    if s.weight[q] != T(0):
      let c = int(s.index[q])
      field[c] += s.weight[q] * value / divisor[c]

# ---------------------------------------------------------------- weighted Laplacian

type
  LatticeEdge*[T: SomeFloat] = object
    connected*: bool
    neighbor*: int32     ## neighbour index, or -1 for a Dirichlet value
    weight*: T
    dirichlet*: T

func addWeightedLaplacianExtra*[T: SomeFloat; Acc](acc: Acc; cells: int; x: openArray[T];
                                                   y: var openArray[T]) =
  ## Adds sum over connected faces of weight * (x[c] - x[neighbour]) to every active cell.
  ## The accessor supplies:
  ##   func latticeActive(acc: Acc; c: int): bool
  ##   func latticeEdge(acc: Acc; c: int; side: int): LatticeEdge[T]   # side 0..5
  mixin latticeActive, latticeEdge
  for c in 0 ..< cells:
    if latticeActive(acc, c):
      var sum = T(0)
      for side in 0 .. 5:
        let e = latticeEdge(acc, c, side)
        if e.connected:
          let xn = (if e.neighbor >= 0: x[int(e.neighbor)] else: e.dirichlet)
          sum += e.weight * (x[c] - xn)
      y[c] += sum
