## Cycle 16 (Slot 0) prototype — Layer 5 mesh topology, rest-state precomputation,
## Stable Neo-Hookean XPBD (Macklin & Müller 2021) inversion & volume accuracy,
## and cloth bending (dihedral vs isometric) under Small Steps.
##
## Build & run (from repo root):
##   nim c -r -d:release --mm:arc --path:src vault/prototypes/cycle16_soft_mesh_proto.nim
##
## Sections:
##   A. Box -> tetrahedral mesh builder (5-tet Kuhn / 6-tet diagonal), topology invariants
##   B. Stable Neo-Hookean rest-state force balance (gamma = 1 vs 1 + mu/lambda), f32 vs f64
##   C. Single-tet inversion recovery: SNH vs signed/unsigned volume constraint, f32 vs f64
##   D. Volumetric cube under gravity on a plane: S vs dt convergence, mesh dependence, nu sweep
##   E. Cloth bending: dihedral vs isometric (Bergou 2006) under Small Steps; coloring; symmetry

import std/[math, algorithm, tables, strformat, times, strutils]
import nim_physics/math/[scalar, vec3, mat3, quat]
## Layer 3 graph_color (universal-graph-coloring-nim) colors *edges* of a body graph; soft constraints
## need vertex-disjoint coloring of 4-vertex hyperedges, prototyped separately in section E3.

# ----------------------------------------------------------------------------------------------
# Mesh data
# ----------------------------------------------------------------------------------------------

type
  TetMesh[T: SomeFloat] = object
    verts: seq[Vec3[T]]
    tets: seq[array[4, int32]]

  ClothMesh[T: SomeFloat] = object
    verts: seq[Vec3[T]]
    tris: seq[array[3, int32]]

proc vid(i, j, k, nx, ny: int): int32 =
  int32(i + (nx + 1) * (j + (ny + 1) * k))

func signedSixVol[T](a, b, c, d: Vec3[T]): T =
  dot(b - a, cross(c - a, d - a))

proc fixOrientation[T](m: var TetMesh[T]) =
  for t in mitems(m.tets):
    if signedSixVol(m.verts[t[0]], m.verts[t[1]], m.verts[t[2]], m.verts[t[3]]) < T(0):
      swap(t[2], t[3])

## 6-tet decomposition around the main diagonal v000-v111 of each hex cell.
proc buildBox6[T](nx, ny, nz: int; size: Vec3[T]): TetMesh[T] =
  for k in 0 .. nz:
    for j in 0 .. ny:
      for i in 0 .. nx:
        result.verts.add vec3(size.x * T(i) / T(nx), size.y * T(j) / T(ny), size.z * T(k) / T(nz))
  for k in 0 ..< nz:
    for j in 0 ..< ny:
      for i in 0 ..< nx:
        let
          a = vid(i, j, k, nx, ny)
          b = vid(i+1, j, k, nx, ny)
          c = vid(i+1, j+1, k, nx, ny)
          d = vid(i, j+1, k, nx, ny)
          e = vid(i, j, k+1, nx, ny)
          f = vid(i+1, j, k+1, nx, ny)
          g = vid(i+1, j+1, k+1, nx, ny)
          h = vid(i, j+1, k+1, nx, ny)
        for t in [[a, b, c, g], [a, c, d, g], [a, d, h, g], [a, h, e, g], [a, e, f, g], [a, f, b, g]]:
          result.tets.add t
  fixOrientation(result)

## 5-tet (Freudenthal/Kuhn) decomposition with alternating cell parity so faces match.
proc buildBox5[T](nx, ny, nz: int; size: Vec3[T]): TetMesh[T] =
  for k in 0 .. nz:
    for j in 0 .. ny:
      for i in 0 .. nx:
        result.verts.add vec3(size.x * T(i) / T(nx), size.y * T(j) / T(ny), size.z * T(k) / T(nz))
  for k in 0 ..< nz:
    for j in 0 ..< ny:
      for i in 0 ..< nx:
        let
          c000 = vid(i, j, k, nx, ny)
          c100 = vid(i+1, j, k, nx, ny)
          c010 = vid(i, j+1, k, nx, ny)
          c110 = vid(i+1, j+1, k, nx, ny)
          c001 = vid(i, j, k+1, nx, ny)
          c101 = vid(i+1, j, k+1, nx, ny)
          c011 = vid(i, j+1, k+1, nx, ny)
          c111 = vid(i+1, j+1, k+1, nx, ny)
        if ((i + j + k) and 1) == 0:
          result.tets.add [c000, c100, c010, c001]
          result.tets.add [c110, c100, c111, c010]
          result.tets.add [c101, c100, c001, c111]
          result.tets.add [c011, c010, c111, c001]
          result.tets.add [c100, c010, c111, c001]
        else:
          result.tets.add [c100, c110, c000, c101]
          result.tets.add [c010, c000, c110, c011]
          result.tets.add [c001, c000, c101, c011]
          result.tets.add [c111, c110, c011, c101]
          result.tets.add [c000, c110, c011, c101]
  fixOrientation(result)

proc faceKey(a, b, c: int32): (int32, int32, int32) =
  var s = [a, b, c]
  sort(s)
  (s[0], s[1], s[2])

proc edgeKey(a, b: int32): (int32, int32) =
  if a < b: (a, b) else: (b, a)

type TopoStats = object
  verts, tets, edges, faces, boundaryFaces: int
  nonManifoldFaces, nonManifoldEdges, inverted, degenerate: int
  volSum, minVol, maxVol: float64
  chi: int

proc analyze[T](m: TetMesh[T]): TopoStats =
  result.verts = m.verts.len
  result.tets = m.tets.len
  result.minVol = Inf
  var faces = initTable[(int32, int32, int32), int]()
  var edges = initCountTable[(int32, int32)]()
  for t in m.tets:
    let v6 = float64(signedSixVol(m.verts[t[0]], m.verts[t[1]], m.verts[t[2]], m.verts[t[3]]))
    if v6 < 0: inc result.inverted
    if abs(v6) < 1e-12: inc result.degenerate
    result.volSum += v6 / 6.0
    result.minVol = min(result.minVol, v6 / 6.0)
    result.maxVol = max(result.maxVol, v6 / 6.0)
    for f in [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]:
      faces.mgetOrPut(faceKey(t[f[0]], t[f[1]], t[f[2]]), 0).inc
    for e in [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]:
      edges.inc edgeKey(t[e[0]], t[e[1]])
  result.faces = faces.len
  result.edges = edges.len
  for _, c in faces:
    if c == 1: inc result.boundaryFaces
    elif c > 2: inc result.nonManifoldFaces
  result.chi = result.verts - result.edges + result.faces - result.tets

# ----------------------------------------------------------------------------------------------
# Soft body (particles + constraints) — Small Steps XPBD
# ----------------------------------------------------------------------------------------------

type
  TetRest[T: SomeFloat] = object
    v: array[4, int32]
    q: Mat3[T]      # Dm^-1
    restVol: T
    alphaH, alphaD: T

  DistC[T: SomeFloat] = object
    a, b: int32
    rest: T
    alpha: T

  DihedralC[T: SomeFloat] = object
    v: array[4, int32]   # edge a,b ; wings c (left), d (right)
    rest: T
    alpha: T

  IsoBendC[T: SomeFloat] = object
    v: array[4, int32]
    k: array[4, T]       # cotangent weights K
    scale: T           # sqrt(3 / (2 (A0 + A1)))
    alpha: T

  Soft[T: SomeFloat] = object
    x, xPrev, vel: seq[Vec3[T]]
    w: seq[T]            # inverse mass
    tets: seq[TetRest[T]]
    dists: seq[DistC[T]]
    dihedrals: seq[DihedralC[T]]
    isoBends: seq[IsoBendC[T]]
    gamma: T

func lame(E, nu: float64): (float64, float64) =
  (E / (2.0 * (1.0 + nu)), E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)))

proc addTetMesh[T](s: var Soft[T]; m: TetMesh[T]; density, E, nu: T; stable: bool) =
  let base = int32(s.x.len)
  for p in m.verts:
    s.x.add p
    s.xPrev.add p
    s.vel.add zeroVec3[T]()
    s.w.add T(0)
  let (mu, lam) = lame(float64(E), float64(nu))
  s.gamma = if stable: T(1.0 + mu / lam) else: T(1)
  for t in m.tets:
    let
      x0 = m.verts[t[0]]
      dm = mat3FromColumns(m.verts[t[1]] - x0, m.verts[t[2]] - x0, m.verts[t[3]] - x0)
      vol = determinant(dm) / T(6)
    doAssert vol > T(0)
    var r: TetRest[T]
    for k in 0 .. 3:
      r.v[k] = t[k] + base
      s.w[r.v[k]] += vol * density / T(4)
    r.q = inverse(dm)
    r.restVol = vol
    r.alphaH = T(1.0) / (T(lam) * vol)
    r.alphaD = T(1.0) / (T(mu) * vol)
    s.tets.add r
  for i in 0 ..< s.w.len:
    if s.w[i] > T(0): s.w[i] = T(1) / s.w[i]

## Deformation gradient F = Ds * Dm^-1 for tet t.
func deformGrad[T](s: Soft[T]; t: TetRest[T]): Mat3[T] =
  let x0 = s.x[t.v[0]]
  mat3FromColumns(s.x[t.v[1]] - x0, s.x[t.v[2]] - x0, s.x[t.v[3]] - x0) * t.q

## Solve one scalar constraint given gradients for the 4 vertices (g[0] opposite etc.)
proc projectTet[T](s: var Soft[T]; t: TetRest[T]; c: T; g1, g2, g3: Vec3[T]; alphaTilde: T): bool =
  let g0 = -(g1 + g2 + g3)
  let wsum = s.w[t.v[0]] * lengthSq(g0) + s.w[t.v[1]] * lengthSq(g1) +
             s.w[t.v[2]] * lengthSq(g2) + s.w[t.v[3]] * lengthSq(g3)
  let denom = wsum + alphaTilde
  if denom <= T(0) or not isFinite(denom): return false
  let dl = -c / denom
  s.x[t.v[0]] = s.x[t.v[0]] + g0 * (s.w[t.v[0]] * dl)
  s.x[t.v[1]] = s.x[t.v[1]] + g1 * (s.w[t.v[1]] * dl)
  s.x[t.v[2]] = s.x[t.v[2]] + g2 * (s.w[t.v[2]] * dl)
  s.x[t.v[3]] = s.x[t.v[3]] + g3 * (s.w[t.v[3]] * dl)
  true

proc solveNeoHookean[T](s: var Soft[T]; t: TetRest[T]; h: T; hydrostatic = true; deviatoric = true) =
  let h2 = h * h
  if deviatoric:
    let f = s.deformGrad(t)
    let rs = sqrt(lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2)))
    if rs > T(1e-12):
      # [g1 g2 g3] = (1/rS) F Q^T  -> gradients are rows of Q * F^T / rS
      let fq = f * transpose(t.q)
      let m = mat3FromColumns(fq.col(0) * (T(1) / rs), fq.col(1) * (T(1) / rs), fq.col(2) * (T(1) / rs))
      # m = F Q^T ; gradient wrt x_{k+1} is column k of F Q^T
      discard s.projectTet(t, rs, m.col(0), m.col(1), m.col(2), t.alphaD / h2)
  if hydrostatic:
    let f = s.deformGrad(t)
    let cH = determinant(f) - s.gamma
    # [g1 g2 g3] = [f2xf3, f3xf1, f1xf2] Q^T ; rows of Q * cof(F)^T = columns... compute directly
    let cof = mat3FromColumns(cross(f.col(1), f.col(2)), cross(f.col(2), f.col(0)), cross(f.col(0), f.col(1)))
    let m = cof * transpose(t.q)
    discard s.projectTet(t, cH, m.col(0), m.col(1), m.col(2), t.alphaH / h2)

type VolMode = enum vmSigned, vmUnsignedJolt

## Pure volume constraint C = 6V - 6V0 (signed) or |6V| - 6V0 (Jolt unsigned), alpha = 0.
proc solveVolume[T](s: var Soft[T]; t: TetRest[T]; mode: VolMode) =
  let
    x0 = s.x[t.v[0]]
    e1 = s.x[t.v[1]] - x0
    e2 = s.x[t.v[2]] - x0
    e3 = s.x[t.v[3]] - x0
    sixV = dot(e1, cross(e2, e3))
    sixV0 = T(6) * t.restVol
  var
    g1 = cross(e2, e3)
    g2 = cross(e3, e1)
    g3 = cross(e1, e2)
    c: T
  if mode == vmSigned:
    c = sixV - sixV0
  else:
    c = abs(sixV) - sixV0
  discard s.projectTet(t, c, g1, g2, g3, T(0))

proc solveDistance[T](s: var Soft[T]; d: DistC[T]; h: T) =
  let delta = s.x[d.b] - s.x[d.a]
  let len = length(delta)
  if len < T(1e-12): return
  let n = delta * (T(1) / len)
  let c = len - d.rest
  let denom = s.w[d.a] + s.w[d.b] + d.alpha / (h * h)
  if denom <= T(0): return
  let dl = -c / denom
  s.x[d.a] = s.x[d.a] - n * (s.w[d.a] * dl)
  s.x[d.b] = s.x[d.b] + n * (s.w[d.b] * dl)

# ----------------------------------------------------------------------------------------------
# Bending
# ----------------------------------------------------------------------------------------------

## Signed dihedral angle between triangles (a,b,c) and (b,a,d), 0 when flat.
func dihedralAngle[T](p0, p1, p2, p3: Vec3[T]): T =
  let
    e = p1 - p0
    n1 = cross(p2 - p0, p2 - p1)
    n2 = cross(p3 - p1, p3 - p0)
    el = length(e)
  if el < T(1e-12): return T(0)
  arctan2(dot(cross(n2, n1), e) / el, dot(n1, n2))

## Dihedral bending: Mueller et al. (2007) "Position Based Dynamics" bend constraint.
## v = [p1, p2, p3, p4]; p1, p2 = shared edge, p3, p4 = wing vertices.
## n1 = normalize((p2-p1) x (p3-p1)), n2 = normalize((p2-p1) x (p4-p1)), d = clamp(n1.n2, -1, 1)
## C = acos(d) - theta0   (unsigned angle in [0, pi]; flat = pi)
var dihedralSign* = 1.0  # set by finite-difference gradient check

proc solveDihedral[T](s: var Soft[T]; d: DihedralC[T]; h: T) =
  let
    p1 = s.x[d.v[0]]
    p2 = s.x[d.v[1]]
    p3 = s.x[d.v[2]]
    p4 = s.x[d.v[3]]
  var n1 = cross(p2 - p1, p3 - p1)
  var n2 = cross(p2 - p1, p4 - p1)
  let l1 = length(n1); let l2 = length(n2)
  if l1 < T(1e-20) or l2 < T(1e-20): return
  n1 = n1 * (T(1) / l1)
  n2 = n2 * (T(1) / l2)
  var dd = dot(n1, n2)
  dd = clamp(dd, T(-1), T(1))
  let q3 = (cross(p2 - p1, n2) + cross(n1, p2 - p1) * dd) * (T(1) / l1)
  let q4 = (cross(p2 - p1, n1) + cross(n2, p2 - p1) * dd) * (T(1) / l2)
  let q2 = -(cross(p3 - p1, n2) + cross(n1, p3 - p1) * dd) * (T(1) / l1) -
            (cross(p4 - p1, n1) + cross(n2, p4 - p1) * dd) * (T(1) / l2)
  let q1 = -(cross(p2 - p3, n2) + cross(n1, p2 - p3) * dd) * (T(1) / l1) -
            (cross(p2 - p4, n1) + cross(n2, p2 - p4) * dd) * (T(1) / l2)
  let sq = sqrt(max(T(0), T(1) - dd * dd))
  if sq < T(1e-9): return
  # q's are proportional to d(d)/dx; d(acos d)/dx = -dd'/sqrt(1-d^2). Sign fixed by FD check.
  let sg = T(dihedralSign) / sq
  let g1 = q1 * sg; let g2 = q2 * sg; let g3 = q3 * sg; let g4 = q4 * sg
  let c = arccos(dd) - d.rest
  let denom = s.w[d.v[0]] * lengthSq(g1) + s.w[d.v[1]] * lengthSq(g2) +
              s.w[d.v[2]] * lengthSq(g3) + s.w[d.v[3]] * lengthSq(g4) + d.alpha / (h * h)
  if denom <= T(0): return
  let dl = -c / denom
  s.x[d.v[0]] = s.x[d.v[0]] + g1 * (s.w[d.v[0]] * dl)
  s.x[d.v[1]] = s.x[d.v[1]] + g2 * (s.w[d.v[1]] * dl)
  s.x[d.v[2]] = s.x[d.v[2]] + g3 * (s.w[d.v[2]] * dl)
  s.x[d.v[3]] = s.x[d.v[3]] + g4 * (s.w[d.v[3]] * dl)

## Isometric bending (Bergou et al. 2006), rank-1 form used by XPBD.
## Stencil order x = [a, b, c, d] = [shared-edge endpoints, wing, wing], following the
## InteractiveComputerGraphics/PositionBasedDynamics init_IsometricBendingConstraint labeling
## ("Bending is simulated for the angle on (p2, p3) between the triangles (p0, p2, p3) and (p1, p3, p2)",
## x = [p2, p3, p0, p1]):
##   e0 = b - a, e1 = c - a, e2 = d - a, e3 = c - b, e4 = d - b
##   K = (c03 + c04, c01 + c02, -c01 - c03, -c02 - c04)
## Energy E = 1/2 sum_ij Q_ij <x_i, x_j>, Q = coef K K^T, coef = 3 / (2 (A0 + A1)).
## Flat-rest rank-1 constraint: C = scale * ||sum K_j x_j||, scale = sqrt(3 / (2 (A0 + A1))),
## grad_j C = scale * K_j * u, u = unit(sum K x).
proc solveIsoBend[T](s: var Soft[T]; b: IsoBendC[T]; h: T) =
  const order = [0, 1, 2, 3]
  var kv = zeroVec3[T]()
  for j in 0 .. 3:
    kv = kv + s.x[b.v[order[j]]] * b.k[j]
  let nrm = length(kv)
  if nrm < T(1e-20): return
  let u = kv * (T(1) / nrm)
  let c = b.scale * nrm
  var wsum = T(0)
  for j in 0 .. 3:
    wsum += s.w[b.v[order[j]]] * b.scale * b.scale * b.k[j] * b.k[j]
  let denom = wsum + b.alpha / (h * h)
  if denom <= T(0): return
  let dl = -c / denom
  for j in 0 .. 3:
    let vi = b.v[order[j]]
    s.x[vi] = s.x[vi] + u * (s.w[vi] * b.scale * b.k[j] * dl)

# ----------------------------------------------------------------------------------------------
# Cloth building
# ----------------------------------------------------------------------------------------------

proc buildClothGrid[T](n: int; size: T): ClothMesh[T] =
  for j in 0 .. n:
    for i in 0 .. n:
      result.verts.add vec3(size * T(i) / T(n), T(0), size * T(j) / T(n))
  for j in 0 ..< n:
    for i in 0 ..< n:
      let
        a = int32(i + (n + 1) * j)
        b = int32(i + 1 + (n + 1) * j)
        c = int32(i + 1 + (n + 1) * (j + 1))
        d = int32(i + (n + 1) * (j + 1))
      # alternating diagonals reduce directional bias
      if ((i + j) and 1) == 0:
        result.tris.add [a, b, c]
        result.tris.add [a, c, d]
      else:
        result.tris.add [a, b, d]
        result.tris.add [b, c, d]

proc cotAt[T](p, a, b: Vec3[T]): T =
  let u = a - p; let v = b - p
  dot(u, v) / length(cross(u, v))

type Hinge = object
  a, b, c, d: int32  # edge a-b, opposite c (tri1), d (tri2)

proc interiorHinges[T](m: ClothMesh[T]): seq[Hinge] =
  var map = initTable[(int32, int32), seq[(int32, int32)]]()  # edge -> [(opp, tri)]
  for ti, t in m.tris:
    for k in 0 .. 2:
      let a = t[k]; let b = t[(k + 1) mod 3]; let o = t[(k + 2) mod 3]
      map.mgetOrPut(edgeKey(a, b), @[]).add (o, int32(ti))
  var keys: seq[(int32, int32)] = @[]
  for k in map.keys: keys.add k
  keys.sort()
  for k in keys:
    let lst = map[k]
    if lst.len == 2:
      result.add Hinge(a: k[0], b: k[1], c: lst[0][0], d: lst[1][0])

func cotTheta[T](a, b: Vec3[T]): T =
  dot(a, b) / length(cross(a, b))

func flatCos[T](p1, p2, p3, p4: Vec3[T]): T =
  let n1 = normalize(cross(p2 - p1, p3 - p1))
  let n2 = normalize(cross(p2 - p1, p4 - p1))
  dot(n1, n2)

proc addCloth[T](s: var Soft[T]; m: ClothMesh[T]; totalMass, stretchCompliance, bendCompliance: T): seq[Hinge] =
  let base = int32(s.x.len)
  let pm = totalMass / T(m.verts.len)
  for p in m.verts:
    s.x.add p; s.xPrev.add p; s.vel.add zeroVec3[T](); s.w.add T(1) / pm
  var eset = initCountTable[(int32, int32)]()
  for t in m.tris:
    for k in 0 .. 2: eset.inc edgeKey(t[k], t[(k + 1) mod 3])
  var ek: seq[(int32, int32)] = @[]
  for k in eset.keys: ek.add k
  ek.sort()
  for k in ek:
    let a = k[0] + base; let b = k[1] + base
    s.dists.add DistC[T](a: a, b: b, rest: length(s.x[b] - s.x[a]), alpha: stretchCompliance)
  let hinges = interiorHinges(m)
  for hg in hinges:
    let v = [hg.a + base, hg.b + base, hg.c + base, hg.d + base]
    let ang = arccos(clamp(flatCos[T](s.x[v[0]], s.x[v[1]], s.x[v[2]], s.x[v[3]]), T(-1), T(1)))
    s.dihedrals.add DihedralC[T](v: v, rest: ang, alpha: bendCompliance)
    let
      c = s.x[v[2]]
      dd = s.x[v[3]]
      a = s.x[v[0]]
      b = s.x[v[1]]
      e0 = b - a
      e1 = c - a
      e2 = dd - a
      e3 = c - b
      e4 = dd - b
      c01 = cotTheta(e0, e1)
      c02 = cotTheta(e0, e2)
      c03 = cotTheta(-e0, e3)
      c04 = cotTheta(-e0, e4)
      A0 = T(0.5) * length(cross(e0, e1))
      A1 = T(0.5) * length(cross(e0, e2))
    var ib: IsoBendC[T]
    ib.v = v
    ib.k = [c03 + c04, c01 + c02, -c01 - c03, -c02 - c04]
    ib.scale = sqrt(T(3) / (T(2) * (A0 + A1)))
    ib.alpha = bendCompliance
    s.isoBends.add ib
  hinges

# ----------------------------------------------------------------------------------------------
# Stepping
# ----------------------------------------------------------------------------------------------

type StepOpts[T: SomeFloat] = object
  gravity: Vec3[T]
  floorY: T
  useFloor: bool
  floorFriction: T
  damping: T          # velocity damping per second (simple)
  snh: bool
  volMode: int        # 0 none, 1 signed volume, 2 unsigned volume
  bend: int           # 0 none, 1 dihedral, 2 isometric

proc substep[T](s: var Soft[T]; h: T; o: StepOpts[T]; iter: int) =
  for i in 0 ..< s.x.len:
    s.xPrev[i] = s.x[i]
    if s.w[i] > T(0):
      s.vel[i] = s.vel[i] + o.gravity * h
      s.x[i] = s.x[i] + s.vel[i] * h
  for _ in 0 ..< iter:
    for d in s.dists: s.solveDistance(d, h)
    if o.snh:
      for t in s.tets: s.solveNeoHookean(t, h)
    if o.volMode == 1:
      for t in s.tets: s.solveVolume(t, vmSigned)
    elif o.volMode == 2:
      for t in s.tets: s.solveVolume(t, vmUnsignedJolt)
    if o.bend == 1:
      for d in s.dihedrals: s.solveDihedral(d, h)
    elif o.bend == 2:
      for b in s.isoBends: s.solveIsoBend(b, h)
    if o.useFloor:
      for i in 0 ..< s.x.len:
        if s.w[i] > T(0) and s.x[i].y < o.floorY:
          let depth = o.floorY - s.x[i].y
          s.x[i].y = o.floorY
          if o.floorFriction > T(0):
            # positional friction: limit tangential motion since previous position (static friction approx)
            let tx = s.x[i].x - s.xPrev[i].x
            let tz = s.x[i].z - s.xPrev[i].z
            let tl = sqrt(tx * tx + tz * tz)
            let maxT = o.floorFriction * depth
            if tl > T(0):
              if tl <= maxT:
                s.x[i].x = s.xPrev[i].x
                s.x[i].z = s.xPrev[i].z
              else:
                s.x[i].x -= tx * maxT / tl
                s.x[i].z -= tz * maxT / tl
  for i in 0 ..< s.x.len:
    if s.w[i] > T(0):
      s.vel[i] = (s.x[i] - s.xPrev[i]) * (T(1) / h)
      if o.damping > T(0):
        s.vel[i] = s.vel[i] * (T(1) / (T(1) + o.damping * h))

proc totalVolume[T](s: Soft[T]): T =
  for t in s.tets:
    let x0 = s.x[t.v[0]]
    result += dot(s.x[t.v[1]] - x0, cross(s.x[t.v[2]] - x0, s.x[t.v[3]] - x0)) / T(6)

proc restVolume[T](s: Soft[T]): T =
  for t in s.tets: result += t.restVol

proc countInverted[T](s: Soft[T]): int =
  for t in s.tets:
    let x0 = s.x[t.v[0]]
    if dot(s.x[t.v[1]] - x0, cross(s.x[t.v[2]] - x0, s.x[t.v[3]] - x0)) <= T(0): inc result

proc maxSpeed[T](s: Soft[T]): T =
  for v in s.vel: result = max(result, length(v))

proc efmt(x: float64): string = formatFloat(x, ffScientific, 3)
proc ffmt(x: float64; p = 4): string = formatFloat(x, ffDecimal, p)

# ----------------------------------------------------------------------------------------------
# A. Topology
# ----------------------------------------------------------------------------------------------

proc sectionA() =
  echo "== A. Box tetrahedralization topology (float64) =="
  echo "kind  n   verts  tets  edges  faces  bdryF  nonManF  inverted  volSum     minV/maxV  chi"
  for n in [1, 2, 3, 4, 6]:
    for kind in ["6tet", "5tet"]:
      let m = if kind == "6tet": buildBox6[float64](n, n, n, vec3(1.0, 1.0, 1.0))
              else: buildBox5[float64](n, n, n, vec3(1.0, 1.0, 1.0))
      let st = analyze(m)
      echo fmt"{kind}  {n}   {st.verts:5}  {st.tets:4}  {st.edges:5}  {st.faces:5}  {st.boundaryFaces:5}  {st.nonManifoldFaces:7}  {st.inverted:8}  {st.volSum:.6f}   {st.minVol / st.maxVol:.4f}    {st.chi}"

# ----------------------------------------------------------------------------------------------
# B. Rest-state force balance
# ----------------------------------------------------------------------------------------------

proc restDrift[T](stable: bool; nu: T; steps: int; n = 3): tuple[maxDisp, volRatio, maxAbsCH, maxCD: float64] =
  var s: Soft[T]
  let m = buildBox5[T](n, n, n, vec3(T(1), T(1), T(1)))
  s.addTetMesh(m, T(1000), T(1e5), nu, stable)
  let x0 = s.x
  let o = StepOpts[T](gravity: zeroVec3[T](), snh: true)
  let dt = T(1) / T(60)
  for _ in 0 ..< steps:
    for _ in 0 ..< 10:
      s.substep(dt / T(10), o, 1)
  var md = T(0)
  for i in 0 ..< s.x.len: md = max(md, length(s.x[i] - x0[i]))
  var mch = T(0); var mcd = T(0)
  for t in s.tets:
    let f = s.deformGrad(t)
    mch = max(mch, abs(determinant(f) - s.gamma))
    mcd = max(mcd, sqrt(lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2))))
  (float64(md), float64(s.totalVolume() / s.restVolume()), float64(mch), float64(mcd))

proc sectionB() =
  echo "\n== B. Stable Neo-Hookean rest-state stability (no gravity, 5-tet mesh 4^3 verts, E=1e5, 1 s, 10 substeps/frame) =="
  echo "prec  nu     gamma           maxDisp(m)   vol/vol0    max|det F - gamma|"
  for nu in [0.3, 0.45, 0.49]:
    for stable in [false, true]:
      let (mu, lam) = lame(1e5, nu)
      let g = if stable: 1.0 + mu / lam else: 1.0
      let r64 = restDrift[float64](stable, nu, 60)
      let r32 = restDrift[float32](stable, float32(nu), 60)
      let tag = if stable: "stable  " else: "unstable"
      echo fmt"f64   {nu:<5} {tag} {g:.6f}   {efmt(r64.maxDisp):>10}   {r64.volRatio:.6f}   {efmt(r64.maxAbsCH)}"
      echo fmt"f32   {nu:<5} {tag} {g:.6f}   {efmt(r32.maxDisp):>10}   {r32.volRatio:.6f}   {efmt(r32.maxAbsCH)}"

# ----------------------------------------------------------------------------------------------
# C. Inversion recovery on a single tet
# ----------------------------------------------------------------------------------------------

proc invertTest[T](mode: int; z3: T; stable = true; dynamic = true): tuple[ratio, steps: float64; finite: bool] =
  ## mode: 0 SNH, 1 signed volume, 2 unsigned volume
  var s: Soft[T]
  var m: TetMesh[T]
  m.verts = @[vec3(T(0), T(0), T(0)), vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1))]
  m.tets = @[[0'i32, 1, 2, 3]]
  s.addTetMesh(m, T(1000), T(1e5), T(0.45), stable)
  # invert vertex 3: z3 is multiple of rest height (1)
  s.x[3].z = z3
  let o = StepOpts[T](gravity: zeroVec3[T](), snh: mode == 0, volMode: (if mode == 0: 0 else: mode))
  let h = T(1) / T(600)
  var k = 0
  var ratio = 0.0
  while k < 2000:
    if dynamic:
      s.substep(h, o, 1)
    else:
      # pure projection (no inertia): iterate constraints on positions only
      if o.snh:
        for t in s.tets: s.solveNeoHookean(t, h)
      if o.volMode == 1:
        for t in s.tets: s.solveVolume(t, vmSigned)
      elif o.volMode == 2:
        for t in s.tets: s.solveVolume(t, vmUnsignedJolt)
    inc k
    let x0 = s.x[0]
    ratio = float64(dot(s.x[1] - x0, cross(s.x[2] - x0, s.x[3] - x0))) / 1.0
    if not (classify(ratio) in {fcNormal, fcZero, fcNegZero}): return (ratio, float64(k), false)
    if ratio > 0.99: break
  (ratio, float64(k), true)

proc sectionC() =
  echo "\n== C. Single-tet inversion recovery (unit right tet, 6V0=1; dynamic XPBD, h=1/600, stop at 6V/6V0>0.99 or 2000 substeps) =="
  echo "prec  init 6V    SNH (ratio, substeps)        signed vol (ratio, substeps)   unsigned/Jolt (ratio, substeps)"
  for z in [0.0, -0.5, -0.8, -1.0, -1.2, -2.0]:
    let a = invertTest[float64](0, z)
    let b = invertTest[float64](1, z)
    let c = invertTest[float64](2, z)
    echo fmt"f64  {z:>5}    {a.ratio:>10.4f} {a.steps:>6.0f} {a.finite}      {b.ratio:>10.4f} {b.steps:>6.0f} {b.finite}      {c.ratio:>10.4f} {c.steps:>6.0f} {c.finite}"
    let a2 = invertTest[float32](0, float32(z))
    let b2 = invertTest[float32](1, float32(z))
    let c2 = invertTest[float32](2, float32(z))
    echo fmt"f32  {z:>5}    {a2.ratio:>10.4f} {a2.steps:>6.0f} {a2.finite}      {b2.ratio:>10.4f} {b2.steps:>6.0f} {b2.finite}      {c2.ratio:>10.4f} {c2.steps:>6.0f} {c2.finite}"

# ----------------------------------------------------------------------------------------------
# D. Volumetric cube drop
# ----------------------------------------------------------------------------------------------

proc cubeDrop[T](kind: string; n: int; S: int; nu, E: T; secs: T; stable = true; damping = T(0)):
    tuple[volRatio, height, minJ, maxSpeed, inverted, ke: float64; ms: float64] =
  var s: Soft[T]
  let m = if kind == "6tet": buildBox6[T](n, n, n, vec3(T(1), T(1), T(1)))
          else: buildBox5[T](n, n, n, vec3(T(1), T(1), T(1)))
  s.addTetMesh(m, T(1000), E, nu, stable)
  for i in 0 ..< s.x.len: 
    s.x[i].y += T(0.5)
    s.xPrev[i].y += T(0.5)
  let o = StepOpts[T](gravity: vec3(T(0), T(-9.81), T(0)), floorY: T(0), useFloor: true, snh: true, damping: damping)
  let dt = T(1) / T(60)
  let frames = int(round(float64(secs) * 60.0))
  let t0 = cpuTime()
  for _ in 0 ..< frames:
    for _ in 0 ..< S:
      s.substep(dt / T(S), o, 1)
  let ms = (cpuTime() - t0) * 1000.0
  var minY = T(Inf); var maxY = T(-Inf)
  for p in s.x:
    minY = min(minY, p.y); maxY = max(maxY, p.y)
  var minJ = Inf
  for t in s.tets:
    minJ = min(minJ, float64(determinant(s.deformGrad(t))))
  var ke = 0.0
  for i in 0 ..< s.x.len:
    if s.w[i] > T(0): ke += 0.5 / float64(s.w[i]) * float64(lengthSq(s.vel[i]))
  (float64(s.totalVolume() / s.restVolume()), float64(maxY - minY), minJ, float64(s.maxSpeed()), float64(s.countInverted()), ke, ms)

proc sectionD() =
  echo "\n== D. 1 m soft cube (5-tet, n=4 -> 125 verts / 320 tets, E=1e5 Pa, rho=1000) dropped from 0.5 m onto plane y=0, measured at t=3 s =="
  echo "prec  nu    S   vol/vol0    height(m)   min detF   inverted  maxSpeed   KE(J)      ms"
  for nu in [0.3, 0.45]:
    for S in [5, 10, 20, 40]:
      let r = cubeDrop[float64]("5tet", 4, S, nu, 1e5, 3.0, damping = 1.0)
      let q = cubeDrop[float32]("5tet", 4, S, float32(nu), 1e5, 3.0, damping = 1.0)
      echo fmt"f64  {nu:<4} {S:3}  {r.volRatio:.6f}   {r.height:.5f}    {r.minJ:.4f}   {r.inverted:>4.0f}    {efmt(r.maxSpeed)}  {efmt(r.ke)}  {r.ms:.1f}"
      echo fmt"f32  {nu:<4} {S:3}  {q.volRatio:.6f}   {q.height:.5f}    {q.minJ:.4f}   {q.inverted:>4.0f}    {efmt(q.maxSpeed)}  {efmt(q.ke)}  {q.ms:.1f}"
  echo "\n-- D2. Mesh dependence & resolution (nu=0.45, S=20, t=3 s, f64) --"
  echo "kind  n   vol/vol0    height(m)   min detF  inverted  maxSpeed"
  for kind in ["5tet", "6tet"]:
    for n in [2, 3, 4, 6]:
      let r = cubeDrop[float64](kind, n, 20, 0.45, 1e5, 3.0, damping = 1.0)
      echo fmt"{kind}  {n}   {r.volRatio:.6f}   {r.height:.5f}    {r.minJ:.4f}   {r.inverted:>4.0f}    {efmt(r.maxSpeed)}  KE={efmt(r.ke)}"
  echo "\n-- D3. Poisson sweep (5-tet n=4, S=20, t=3 s, f64) --"
  for nu in [0.0, 0.2, 0.3, 0.4, 0.45, 0.49, 0.495]:
    let r = cubeDrop[float64]("5tet", 4, 20, nu, 1e5, 3.0, damping = 1.0)
    echo fmt"nu={nu:<5} vol/vol0={r.volRatio:.6f}  height={r.height:.5f}  minDetF={r.minJ:.4f}  inverted={r.inverted:.0f}  KE={efmt(r.ke)}  maxSpeed={efmt(r.maxSpeed)}"


# ----------------------------------------------------------------------------------------------
# E. Cloth bending
# ----------------------------------------------------------------------------------------------

proc fdEps[T](): T = T(10) * sqrt(eps[T]())
proc perturb[T](p: var Vec3[T]; c: int; d: T) =
  case c
  of 0: p.x += d
  of 1: p.y += d
  else: p.z += d

proc fdGradDihedral[T](s: Soft[T]; d: DihedralC[T]): array[4, Vec3[T]] =
  let e = fdEps[T]()
  for i in 0 .. 3:
    for c in 0 .. 2:
      var sp = s; var sm = s
      perturb(sp.x[d.v[i]], c, e); perturb(sm.x[d.v[i]], c, -e)
      let g = (arccos(clamp(flatCos(sp.x[d.v[0]], sp.x[d.v[1]], sp.x[d.v[2]], sp.x[d.v[3]]), T(-1), T(1))) -
               arccos(clamp(flatCos(sm.x[d.v[0]], sm.x[d.v[1]], sm.x[d.v[2]], sm.x[d.v[3]]), T(-1), T(1)))) / (T(2) * e)
      perturb(result[i], c, g)

proc isoC[T](s: Soft[T]; b: IsoBendC[T]): T =
  const order = [0, 1, 2, 3]
  var kv = zeroVec3[T]()
  for j in 0 .. 3: kv = kv + s.x[b.v[order[j]]] * b.k[j]
  b.scale * length(kv)

proc fdGradIso[T](s: Soft[T]; b: IsoBendC[T]): array[4, Vec3[T]] =
  let e = fdEps[T]()
  for i in 0 .. 3:
    for c in 0 .. 2:
      var sp = s; var sm = s
      perturb(sp.x[b.v[i]], c, e); perturb(sm.x[b.v[i]], c, -e)
      let g = (isoC(sp, b) - isoC(sm, b)) / (T(2) * e)
      perturb(result[i], c, g)

proc analyticGradDihedral[T](s: Soft[T]; d: DihedralC[T]): array[4, Vec3[T]] =
  let
    p1 = s.x[d.v[0]]
    p2 = s.x[d.v[1]]
    p3 = s.x[d.v[2]]
    p4 = s.x[d.v[3]]
  var n1 = normalize(cross(p2 - p1, p3 - p1))
  var n2 = normalize(cross(p2 - p1, p4 - p1))
  let l1 = length(cross(p2 - p1, p3 - p1)); let l2 = length(cross(p2 - p1, p4 - p1))
  var dd = clamp(dot(n1, n2), T(-1), T(1))
  let q3 = (cross(p2 - p1, n2) + cross(n1, p2 - p1) * dd) * (T(1) / l1)
  let q4 = (cross(p2 - p1, n1) + cross(n2, p2 - p1) * dd) * (T(1) / l2)
  let q2 = -(cross(p3 - p1, n2) + cross(n1, p3 - p1) * dd) * (T(1) / l1) -
            (cross(p4 - p1, n1) + cross(n2, p4 - p1) * dd) * (T(1) / l2)
  let q1 = -(cross(p2 - p3, n2) + cross(n1, p2 - p3) * dd) * (T(1) / l1) -
            (cross(p2 - p4, n1) + cross(n2, p2 - p4) * dd) * (T(1) / l2)
  let sq = sqrt(max(T(0), T(1) - dd * dd))
  let sg = T(dihedralSign) / sq
  [q1 * sg, q2 * sg, q3 * sg, q4 * sg]

proc analyticGradIso[T](s: Soft[T]; b: IsoBendC[T]): array[4, Vec3[T]] =
  const order = [0, 1, 2, 3]
  var kv = zeroVec3[T]()
  for j in 0 .. 3: kv = kv + s.x[b.v[order[j]]] * b.k[j]
  let u = kv * (T(1) / length(kv))
  for j in 0 .. 3:
    result[order[j]] = u * (b.scale * b.k[j])

proc bendCheckAndCloth[T](label: string) =
  var s: Soft[T]
  let m = buildClothGrid[T](6, T(1))
  discard s.addCloth(m, T(1), T(0), T(0))
  # perturb to a non-flat configuration
  var s2 = s
  for i in 0 ..< s2.x.len:
    s2.x[i].y = T(0.15) * sin(T(7) * s2.x[i].x) * cos(T(5) * s2.x[i].z) + T(0.05) * s2.x[i].x
  # rest-state checks
  var maxIsoRest = T(0); var maxKSum = T(0)
  for b in s.isoBends:
    maxIsoRest = max(maxIsoRest, isoC(s, b))
    var ks = T(0)
    for j in 0 .. 3: ks += b.k[j]
    maxKSum = max(maxKSum, abs(ks))
  # gradient check on perturbed state, both signs for dihedral
  var best = (sign: 1.0, err: Inf)
  for sgn in [1.0, -1.0]:
    dihedralSign = sgn
    var err = 0.0
    for d in s2.dihedrals:
      let ga = analyticGradDihedral(s2, d)
      let gf = fdGradDihedral(s2, d)
      for i in 0 .. 3: err = max(err, float64(length(ga[i] - gf[i])) / max(1e-12, float64(length(gf[i]))))
    if err < best.err: best = (sgn, err)
  dihedralSign = best.sign
  when defined(dbgFd):
    echo "fdEps=", fdEps[T]()
    for d in s2.dihedrals:
      let ga = analyticGradDihedral(s2, d)
      let gf = fdGradDihedral(s2, d)
      var e1 = 0.0
      for i in 0 .. 3: e1 = max(e1, float64(length(ga[i] - gf[i])) / max(1e-12, float64(length(gf[i]))))
      if e1 > 0.01: echo "  hinge ", d.v, " err=", e1, " ga=", ga, " gf=", gf, " angle=", arccos(clamp(flatCos(s2.x[d.v[0]], s2.x[d.v[1]], s2.x[d.v[2]], s2.x[d.v[3]]), T(-1), T(1)))
  var isoErr = 0.0
  for b in s2.isoBends:
    let ga = analyticGradIso(s2, b)
    let gf = fdGradIso(s2, b)
    for i in 0 .. 3: isoErr = max(isoErr, float64(length(ga[i] - gf[i])) / max(1e-12, float64(length(gf[i]))))
  echo fmt"{label}: verts={s.x.len} dist={s.dists.len} hinges={s.dihedrals.len}  rest max C_iso={efmt(float64(maxIsoRest))}  max|sum K|={efmt(float64(maxKSum))}  dihedral grad FD relErr={efmt(best.err)} (sign {best.sign:+.0f})  iso grad FD relErr={efmt(isoErr)}"

proc clothDrape[T](n, S: int; bend: int; bendAlpha: T; secs: T; damping = T(0.5)):
    tuple[sag, minEdgeRatio, maxEdgeRatio, meanBend, ke, ms, symErr: float64] =
  var s: Soft[T]
  let m = buildClothGrid[T](n, T(1))
  discard s.addCloth(m, T(0.2), T(0), bendAlpha)
  # pin the four corners
  let N = n + 1
  for c in [0, n, n * N, N * N - 1]: s.w[c] = T(0)
  let o = StepOpts[T](gravity: vec3(T(0), T(-9.81), T(0)), snh: false, bend: bend, damping: damping)
  let dt = T(1) / T(60)
  let frames = int(round(float64(secs) * 60.0))
  let t0 = cpuTime()
  for _ in 0 ..< frames:
    for _ in 0 ..< S:
      s.substep(dt / T(S), o, 1)
  let ms = (cpuTime() - t0) * 1000.0
  var sag = 0.0
  for p in s.x: sag = min(sag, float64(p.y))
  var mn = Inf; var mx = 0.0
  for d in s.dists:
    let r = float64(length(s.x[d.b] - s.x[d.a]) / d.rest)
    mn = min(mn, r); mx = max(mx, r)
  var mb = 0.0
  for d in s.dihedrals:
    let a = arccos(clamp(flatCos(s.x[d.v[0]], s.x[d.v[1]], s.x[d.v[2]], s.x[d.v[3]]), T(-1), T(1)))
    mb += abs(float64(a - d.rest))
  mb /= float64(max(1, s.dihedrals.len))
  var ke = 0.0
  for i in 0 ..< s.x.len:
    if s.w[i] > T(0): ke += 0.5 / float64(s.w[i]) * float64(lengthSq(s.vel[i]))
  # symmetry: mirror across x = 0.5 (grid symmetric, alternating diagonals for even n)
  var sym = 0.0
  for j in 0 ..< N:
    for i in 0 ..< N:
      let a = s.x[i + N * j]
      let b = s.x[(N - 1 - i) + N * j]
      sym = max(sym, float64(length(vec3(T(1) - a.x, a.y, a.z) - b)))
  (sag, mn, mx, mb, ke, ms, sym)

proc hingeColorStats[T](n: int): string =
  ## Vertex-disjoint coloring of bending hinges (4 vertices each) using the Layer 3 edge colorer
  ## generalized: build conflict graph via shared vertices, color greedily.
  var s: Soft[T]
  let m = buildClothGrid[T](n, T(1))
  discard s.addCloth(m, T(1), T(0), T(0))
  let H = s.dihedrals.len
  var vertHinges = newSeq[seq[int]](s.x.len)
  for hi, d in s.dihedrals:
    for k in 0 .. 3: vertHinges[d.v[k]].add hi
  var colors = newSeq[int](H)
  for c in colors.mitems: c = -1
  var maxColor = -1
  for hi in 0 ..< H:
    var used: set[uint8]
    for k in 0 .. 3:
      for hj in vertHinges[s.dihedrals[hi].v[k]]:
        if colors[hj] >= 0 and colors[hj] < 256: used.incl uint8(colors[hj])
    var c = 0
    while c < 256 and uint8(c) in used: inc c
    colors[hi] = c
    maxColor = max(maxColor, c)
  # tet coloring for SNH: vertex-disjoint tets
  var st: Soft[T]
  st.addTetMesh(buildBox5[T](4, 4, 4, vec3(T(1), T(1), T(1))), T(1000), T(1e5), T(0.45), true)
  var vt = newSeq[seq[int]](st.x.len)
  for ti, t in st.tets:
    for k in 0 .. 3: vt[t.v[k]].add ti
  var tc = newSeq[int](st.tets.len)
  for c in tc.mitems: c = -1
  var maxTc = -1
  for ti in 0 ..< st.tets.len:
    var used: set[uint8]
    for k in 0 .. 3:
      for tj in vt[st.tets[ti].v[k]]:
        if tc[tj] >= 0: used.incl uint8(tc[tj])
    var c = 0
    while uint8(c) in used: inc c
    tc[ti] = c
    maxTc = max(maxTc, c)
  var sizes = newSeq[int](maxTc + 1)
  for c in tc: sizes[c].inc
  sort(sizes)
  fmt"cloth {n}x{n}: hinges={H}, vertex-disjoint colors={maxColor + 1}; tet mesh 5-tet n=4: tets={st.tets.len}, colors={maxTc + 1}, largest color={sizes[^1]}, smallest={sizes[0]}"

proc sectionE() =
  echo "\n== E. Cloth bending: gradient checks (7x7 grid, perturbed) =="
  bendCheckAndCloth[float64]("f64")
  bendCheckAndCloth[float32]("f32")
  echo "\n-- E2. Corner-pinned cloth drape (13x13 verts, 1 m, 0.2 kg, zero stretch compliance, 3 s, damping 0.5/s) --"
  echo "prec  S   bend        alpha     sag(m)    edge ratio min/max     mean|dtheta|(rad)  KE(J)      symErr(m)  ms"
  for S in [4, 10, 20]:
    for (bname, b, alpha) in [("none    ", 0, 0.0), ("dihedral", 1, 0.0), ("dihedral", 1, 1e-3), ("isometr.", 2, 0.0), ("isometr.", 2, 1e-3)]:
      let r = clothDrape[float64](12, S, b, alpha, 3.0)
      let q = clothDrape[float32](12, S, b, float32(alpha), 3.0)
      echo fmt"f64  {S:3}  {bname}  {alpha:.0e}  {r.sag:8.5f}   {r.minEdgeRatio:.4f}/{r.maxEdgeRatio:.4f}     {r.meanBend:.5f}        {efmt(r.ke)}  {efmt(r.symErr)}  {r.ms:.1f}"
      echo fmt"f32  {S:3}  {bname}  {alpha:.0e}  {q.sag:8.5f}   {q.minEdgeRatio:.4f}/{q.maxEdgeRatio:.4f}     {q.meanBend:.5f}        {efmt(q.ke)}  {efmt(q.symErr)}  {q.ms:.1f}"
  echo "\n-- E3. Vertex-disjoint graph coloring of soft constraints --"
  echo hingeColorStats[float64](12)
  echo hingeColorStats[float64](32)

proc sectionC2() =
  echo "\n-- C2. Static (projection-only) inversion recovery, 2000 max iterations --"
  echo "prec  init 6V    SNH (ratio, iters)        signed vol (ratio, iters)   unsigned/Jolt (ratio, iters)"
  for z in [0.0, -0.5, -0.8, -1.0, -1.2, -2.0]:
    let a = invertTest[float64](0, z, dynamic = false)
    let b = invertTest[float64](1, z, dynamic = false)
    let c = invertTest[float64](2, z, dynamic = false)
    echo fmt"f64  {z:>5}    {a.ratio:>10.4f} {a.steps:>6.0f} {a.finite}      {b.ratio:>10.4f} {b.steps:>6.0f} {b.finite}      {c.ratio:>10.4g} {c.steps:>6.0f} {c.finite}"
    let a2 = invertTest[float32](0, float32(z), dynamic = false)
    let b2 = invertTest[float32](1, float32(z), dynamic = false)
    let c2 = invertTest[float32](2, float32(z), dynamic = false)
    echo fmt"f32  {z:>5}    {a2.ratio:>10.4f} {a2.steps:>6.0f} {a2.finite}      {b2.ratio:>10.4f} {b2.steps:>6.0f} {b2.finite}      {c2.ratio:>10.4g} {c2.steps:>6.0f} {c2.finite}"

proc sectionD4() =
  echo "\n-- D4. nu = 0 / 0.2 collapse diagnosis: cube drop at 0.5 s and 3 s (5-tet n=4, S=20, f64) --"
  for nu in [0.0, 0.1, 0.2, 0.25]:
    for secs in [0.5, 3.0]:
      let r = cubeDrop[float64]("5tet", 4, 20, nu, 1e5, secs, damping = 1.0)
      let (mu, lam) = lame(1e5, nu)
      echo fmt"nu={nu:<5} t={secs}s  lambda={lam:.1f} gamma={1.0 + mu/lam:.4f}  vol/vol0={r.volRatio:.6f}  height={r.height:.5f}  minDetF={r.minJ:.4f}  inverted={r.inverted:.0f}  KE={efmt(r.ke)}"
  echo "\n-- D5. Rest cube under gravity sitting on plane (start resting, no drop) nu=0.45, S=20, 3 s --"
  block:
    var s: Soft[float64]
    s.addTetMesh(buildBox5[float64](4, 4, 4, vec3(1.0, 1.0, 1.0)), 1000.0, 1e5, 0.45, true)
    let o = StepOpts[float64](gravity: vec3(0.0, -9.81, 0.0), floorY: 0.0, useFloor: true, snh: true, damping: 1.0)
    for _ in 0 ..< 180:
      for _ in 0 ..< 20: s.substep(1.0 / 1200.0, o, 1)
    var maxY = -Inf
    for p in s.x: maxY = max(maxY, p.y)
    echo fmt"vol/vol0={s.totalVolume()/s.restVolume():.6f} height={maxY:.5f} maxSpeed={efmt(s.maxSpeed())}"



proc sectionF() =
  echo "\n== F. Low Poisson-ratio collapse diagnosis (resting 1 m cube on plane, gravity, 5-tet n=4, f64) =="
  echo "-- F1. Poisson sweep, resting cube, 10 s, S=20, damping 1/s, frictionless floor --"
  for nu in [0.2, 0.24, 0.26, 0.27, 0.28, 0.3]:
    var s: Soft[float64]
    s.addTetMesh(buildBox5[float64](4, 4, 4, vec3(1.0, 1.0, 1.0)), 1000.0, 1e5, nu, true)
    let o = StepOpts[float64](gravity: vec3(0.0, -9.81, 0.0), floorY: 0.0, useFloor: true, snh: true, damping: 1.0)
    var line = fmt"nu={nu:<5}"
    for f in 0 ..< 600:
      for _ in 0 ..< 20: s.substep(1.0 / 1200.0, o, 1)
      if f mod 120 == 119: line.add fmt"  t={(f+1) div 60}s:{s.totalVolume()/s.restVolume():.4f}"
    var maxY = -Inf; var maxR = 0.0
    for p in s.x: maxY = max(maxY, p.y); maxR = max(maxR, max(abs(p.x - 0.5), abs(p.z - 0.5)))
    echo line, fmt"  height={maxY:.4f} halfwidth={maxR:.4f} inverted={s.countInverted()}"
  echo "-- F2. nu=0.2 resting cube: substeps S, stiffness E, floor friction --"
  for (S, E, fr) in [(20, 1e5, 0.0), (80, 1e5, 0.0), (20, 1e6, 0.0), (20, 1e5, 0.5), (20, 1e5, 1.0), (80, 1e5, 0.5)]:
    var s: Soft[float64]
    s.addTetMesh(buildBox5[float64](4, 4, 4, vec3(1.0, 1.0, 1.0)), 1000.0, E, 0.2, true)
    let o = StepOpts[float64](gravity: vec3(0.0, -9.81, 0.0), floorY: 0.0, useFloor: true, snh: true, damping: 1.0, floorFriction: fr)
    var line = fmt"S={S:<3} E={E:.0e} friction={fr}"
    for f in 0 ..< 600:
      for _ in 0 ..< S: s.substep(1.0 / (60.0 * float64(S)), o, 1)
      if f mod 120 == 119: line.add fmt"  t={(f+1) div 60}s:{s.totalVolume()/s.restVolume():.4f}"
    var maxY = -Inf; var maxR = 0.0
    for p in s.x: maxY = max(maxY, p.y); maxR = max(maxR, max(abs(p.x - 0.5), abs(p.z - 0.5)))
    echo line, fmt"  height={maxY:.4f} halfwidth={maxR:.4f}"
  echo "-- F3. nu=0.2 free cube (no gravity, no floor) after uniform compression 0.9, 2 s, S=20 --"
  block:
    var s: Soft[float64]
    s.addTetMesh(buildBox5[float64](4, 4, 4, vec3(1.0, 1.0, 1.0)), 1000.0, 1e5, 0.2, true)
    for i in 0 ..< s.x.len: s.x[i].y *= 0.9
    let o = StepOpts[float64](gravity: zeroVec3[float64](), snh: true)
    var line = "vol:"
    for f in 0 ..< 120:
      for _ in 0 ..< 20: s.substep(1.0 / 1200.0, o, 1)
      if f mod 20 == 19: line.add fmt" {s.totalVolume()/s.restVolume():.4f}"
    echo line
  echo "-- F4. Dropped cube KE over time (nu=0.45, S=20, damping 1/s) --"
  block:
    var s: Soft[float64]
    s.addTetMesh(buildBox5[float64](4, 4, 4, vec3(1.0, 1.0, 1.0)), 1000.0, 1e5, 0.45, true)
    for i in 0 ..< s.x.len: s.x[i].y += 0.5; s.xPrev[i].y += 0.5
    let o = StepOpts[float64](gravity: vec3(0.0, -9.81, 0.0), floorY: 0.0, useFloor: true, snh: true, damping: 1.0)
    var line = "KE(J) at t=0.5..6s:"
    for f in 0 ..< 360:
      for _ in 0 ..< 20: s.substep(1.0 / 1200.0, o, 1)
      if f mod 30 == 29:
        var ke = 0.0
        for i in 0 ..< s.x.len: ke += 0.5 / s.w[i] * lengthSq(s.vel[i])
        line.add " " & efmt(ke)
    echo line

when isMainModule:
  sectionA()
  sectionB()
  sectionC()
  sectionC2()
  sectionD()
  sectionD4()
  sectionE()
  sectionF()
