## Slice 66 — Eulerian MAC-grid incompressible fluid and smoke.
##
## Staggered (MAC) face velocities, cell-centred pressure / density / temperature.
## Step: RK2 semi-Lagrangian or MacCormack advection (Stam 1999; Selle et al. 2008, with
## the extrema clamp over the full 8-node stencil) -> Boussinesq buoyancy, optional body
## gravity and vorticity confinement (Fedkiw, Stam & Jensen 2001) -> explicit or implicit
## (backward-Euler CG) viscosity -> prescribed wall / solid face velocities -> pressure
## projection with the extracted `universal-mac-grid-poisson3d-nim` widget (CG, warm start).
## Everything is single-threaded with fixed iteration order, so results are bitwise
## deterministic. Scratch is allocated once in `initEulerianFluid`; `stepEulerian` allocates nothing.

import std/math
import ../math/vec3
import ../determinism
import ../numerical_validation
import ./eulerian_free_surface_types
import ./cfd_dem
import cg/universal_vof_transport3d_nim/src/vof_transport3d_lib
import cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib as mg
import cg/universal_rigid_face_coupling_nim/src/rigid_face_coupling_lib as rfc
export mg, rfc, eulerian_free_surface_types, cfd_dem

type
  EulerianBoundary* = enum
    ebPeriodic, ebSolidWall, ebOpen
  EulerianAdvection* = enum
    eaSemiLagrangian, eaMacCormack
  EulerianViscosity* = enum
    evNone, evExplicit, evImplicit
  EulerianCellKind* = enum
    eckFluid = 0, eckSolid = 1, eckOpen = 2

  EulerianConfig*[T: SomeFloat] = object
    nx*, ny*, nz*: int
    h*: T                                   ## cell size
    origin*: Vec3[T]                        ## world position of the grid's min corner
    boundary*: array[6, EulerianBoundary]   ## -x, +x, -y, +y, -z, +z
    wallVelocity*: array[6, Vec3[T]]        ## velocity of each solid wall (no-slip)
    nu*: T                                  ## kinematic viscosity
    advection*: EulerianAdvection
    viscosity*: EulerianViscosity
    cgTol*: T                               ## relative residual for pressure / viscosity CG
    cgMaxIter*: int
    buoyAlpha*, buoyBeta*, ambientTemp*: T  ## f = (-alpha*rho + beta*(T - Tamb)) * up
    vorticityEps*: T
    cflMax*: T
    maxSubsteps*: int
    applyGravity*: bool                     ## add gravity as a body force (else Boussinesq only)
    couplesRigidBodies*: bool               ## world hook: rigid bodies are kinematic solids
    fluidDensity*: T                        ## Slice 68: rho_f (kg/m^3) used only by two-way rigid coupling

  EulerianStats*[T: SomeFloat] = object
    substeps*, cgIters*, viscIters*: int
    cgMaxHits*: int                         ## Slice 68: coupled solves that hit cgMaxIter this step
    maxDivergenceH*, maxSpeed*: T

  EulerianTwoWayBody*[T: SomeFloat] = object
    ## Slice 68: one rigid body registered for two-way coupling (state lives on the fluid, D5).
    key*: uint64                    ## opaque body id (world: handle index | gen shl 32)
    vel*: array[6, T]               ## body [v; omega] seen by the last coupled solve (updated by it)
    com*: Vec3[T]                   ## centre of mass used for the lever arms
    cells*: int                     ## solid cells owned this substep
    vVox*: T                        ## cells * h^3 (-1 until first rasterised)
    closed*: bool                   ## every owned cell face borders fluid or the same body
    force*, torque*: Vec3[T]        ## last substep: pressure wrench (+ buoyancy, added by the world)
    preDv*: Vec3[T]                 ## velocity change applied in the pre-solve buoyancy phase this substep
    preOn*: bool                    ## preDv was applied this substep (body awake and dynamic)

  EulerianFluid*[T: SomeFloat] = object
    cfg*: EulerianConfig[T]
    dims*: GridDims
    u*, v*, w*: seq[T]
    p*: seq[T]
    density*, temperature*: seq[T]
    cellKind*: seq[uint8]           ## effective kinds this step (user + rigid bodies)
    solidVel*: seq[Vec3[T]]
    userCellKind*: seq[uint8]       ## kinds set by the user (setSolidBox)
    userSolidVel*: seq[Vec3[T]]
    stats*: EulerianStats[T]
    time*: T
    fmask: array[3, seq[uint8]]     # 0 unknown, 1 fixed, 2 periodic alias
    old: array[3, seq[T]]
    hat: array[3, seq[T]]
    lo, hi: seq[T]
    s0, sh: seq[T]
    cv: array[3, seq[T]]
    om: array[3, seq[T]]
    omMag: seq[T]
    rhs: seq[T]
    cg: CgScratch[T]
    vr, vd, vq, vb: seq[T]
    twoWay*: seq[EulerianTwoWayBody[T]]   ## Slice 68 registrations (empty: one-way behaviour, bit-identical)
    couplings*: seq[BodyCoupling[T]]      ## per registered body face lists (scratch, rebuilt every substep)
    solidOwner*: seq[int32]               ## registered-body index per solid cell, -1 otherwise
    twoWayAcc: seq[array[6, T]]           # per-body sum of rho_f * J p over the CFL substeps
    denseToTwoWay*: seq[int32]            ## world scratch: arena dense index -> twoWay index
    velScratch: seq[array[6, T]]
    preVel*: seq[array[6, T]]             ## world scratch: body velocities before the fluid step
    faceVel*: seq[array[6, T]]            ## body velocity prescribed on coupled faces outside the projection
    prevKind: seq[uint8]                  # cellKind / solidOwner of the previous two-way step
    prevOwner: seq[int32]
    prevValid*: bool
    freeSurface*: EulerianFreeSurface[T]  ## Slice 70: opt-in free-surface liquid (disabled by default)
    freeSurfaceBodies*: seq[EulerianTwoWayBody[T]] # transaction backup of two-way records
    porous*: seq[CfdDemState[T]]          ## Slice 80: unresolved CFD-DEM coupling (empty: unchanged)

  EulerianHandle* = distinct int32

func vc[T](v: Vec3[T]; c: int): T {.inline.} =
  (if c == 0: v.x elif c == 1: v.y else: v.z)

const
  fmUnknown = 0'u8
  fmFixed = 1'u8
  fmAlias = 2'u8

func defaultEulerianConfig*[T: SomeFloat](nx, ny, nz: int; h: T): EulerianConfig[T] =
  ## Closed box (solid walls), inviscid, MacCormack advection, implicit viscosity.
  result.nx = nx; result.ny = ny; result.nz = nz; result.h = h
  result.origin = vec3(T(0), T(0), T(0))
  for s in 0 .. 5:
    result.boundary[s] = ebSolidWall
    result.wallVelocity[s] = vec3(T(0), T(0), T(0))
  result.nu = T(0)
  result.advection = eaMacCormack
  result.viscosity = evImplicit
  result.cgTol = (when T is float32: T(1e-5) else: T(1e-10))
  result.cgMaxIter = 2000
  result.buoyAlpha = T(0); result.buoyBeta = T(0); result.ambientTemp = T(0)
  result.vorticityEps = T(0)
  result.cflMax = T(1)
  result.maxSubsteps = 16
  result.applyGravity = false
  result.couplesRigidBodies = true
  result.fluidDensity = T(1000)

func n3[T](f: EulerianFluid[T]): array[3, int] {.inline.} = [f.dims.nx, f.dims.ny, f.dims.nz]

func compDims[T](f: EulerianFluid[T]; c: int): array[3, int] {.inline.} =
  result = f.n3
  result[c] += 1

func compIdx[T](f: EulerianFluid[T]; c, i, j, k: int): int {.inline.} =
  case c
  of 0: f.dims.uIndex(i, j, k)
  of 1: f.dims.vIndex(i, j, k)
  else: f.dims.wIndex(i, j, k)

proc compArr[T](f: var EulerianFluid[T]; c: int): var seq[T] {.inline.} =
  case c
  of 0: return f.u
  of 1: return f.v
  else: return f.w

func compArr[T](f: EulerianFluid[T]; c: int): lent seq[T] {.inline.} =
  case c
  of 0: return f.u
  of 1: return f.v
  else: return f.w

proc initEulerianFluid*[T: SomeFloat](cfg: EulerianConfig[T]): EulerianFluid[T] =
  ## Validates the configuration and allocates all fields and scratch once.
  if cfg.nx < 1 or cfg.ny < 1 or cfg.nz < 1:
    raise newException(ValueError, "EulerianConfig: nx, ny, nz must be >= 1")
  if not (cfg.h > T(0)) or cfg.h.isNaN or cfg.h == T(Inf):
    raise newException(ValueError, "EulerianConfig: h must be finite and > 0")
  if cfg.nu < T(0) or cfg.nu.isNaN:
    raise newException(ValueError, "EulerianConfig: nu must be >= 0")
  if not (cfg.cflMax > T(0)) or cfg.maxSubsteps < 1 or cfg.cgMaxIter < 1:
    raise newException(ValueError, "EulerianConfig: cflMax, maxSubsteps and cgMaxIter must be positive")
  for a in 0 .. 2:
    if (cfg.boundary[2*a] == ebPeriodic) != (cfg.boundary[2*a+1] == ebPeriodic):
      raise newException(ValueError, "EulerianConfig: periodic boundaries must come in pairs")
  result.cfg = cfg
  var d = GridDims(nx: cfg.nx, ny: cfg.ny, nz: cfg.nz)
  for a in 0 .. 2: d.periodic[a] = cfg.boundary[2*a] == ebPeriodic
  for s in 0 .. 5: d.openSide[s] = cfg.boundary[s] == ebOpen
  result.dims = d
  let nc = d.cellCount
  result.u = newSeq[T](d.uCount); result.v = newSeq[T](d.vCount); result.w = newSeq[T](d.wCount)
  result.p = newSeq[T](nc)
  result.density = newSeq[T](nc); result.temperature = newSeq[T](nc)
  for x in result.temperature.mitems: x = cfg.ambientTemp
  result.cellKind = newSeq[uint8](nc); result.userCellKind = newSeq[uint8](nc)
  result.solidVel = newSeq[Vec3[T]](nc); result.userSolidVel = newSeq[Vec3[T]](nc)
  let counts = [d.uCount, d.vCount, d.wCount]
  let mf = max(counts[0], max(counts[1], counts[2]))
  for c in 0 .. 2:
    result.fmask[c] = newSeq[uint8](counts[c])
    result.old[c] = newSeq[T](counts[c])
    result.hat[c] = newSeq[T](counts[c])
    result.cv[c] = newSeq[T](nc)
    result.om[c] = newSeq[T](nc)
  result.lo = newSeq[T](mf); result.hi = newSeq[T](mf)
  result.s0 = newSeq[T](nc); result.sh = newSeq[T](nc)
  result.omMag = newSeq[T](nc); result.rhs = newSeq[T](nc)
  result.cg = initCgScratch[T](d)
  result.vr = newSeq[T](mf); result.vd = newSeq[T](mf); result.vq = newSeq[T](mf); result.vb = newSeq[T](mf)

# ---------------------------------------------------------------- sampling

proc compAt[T](f: EulerianFluid[T]; arr: openArray[T]; c, i0, j0, k0: int; homog: bool): T {.inline.} =
  ## Value of velocity component c at integer index (may be outside the domain). Ghost
  ## values: periodic wrap; solid wall -> no-slip mirror 2*Vwall - v; open -> zero gradient.
  ## homog = true drops the wall velocity and reads fixed faces as 0 (viscosity operator).
  let n = f.n3
  var idx = [i0, j0, k0]
  var ghost = [-1, -1, -1]
  for a in 0 .. 2:
    if a == c:
      if f.dims.periodic[a]: idx[a] = floorMod(idx[a], n[a])
      else: idx[a] = clamp(idx[a], 0, n[a])
    elif f.dims.periodic[a]:
      idx[a] = floorMod(idx[a], n[a])
    elif idx[a] < 0:
      idx[a] = 0
      if f.cfg.boundary[2*a] == ebSolidWall: ghost[a] = 2*a
    elif idx[a] >= n[a]:
      idx[a] = n[a] - 1
      if f.cfg.boundary[2*a+1] == ebSolidWall: ghost[a] = 2*a + 1
  let fi = f.compIdx(c, idx[0], idx[1], idx[2])
  result = (if homog and f.fmask[c][fi] == fmFixed: T(0) else: arr[fi])
  for a in 0 .. 2:
    if ghost[a] >= 0:
      result = (if homog: T(0) else: T(2) * vc(f.cfg.wallVelocity[ghost[a]], c)) - result

proc sampleCompCore[T; withExtrema: static bool](f: EulerianFluid[T]; arr: openArray[T]; c: int; pos: array[3, T];
                   mn, mx: var T): T {.inline.} =
  ## Trilinear sample of component c at grid-unit position pos; mn/mx get the stencil extrema.
  var i0: array[3, int]
  var t: array[3, T]
  let n = f.n3
  for a in 0 .. 2:
    var g = pos[a]
    if not f.dims.periodic[a]: g = clamp(g, T(0), T(n[a]))
    if a != c: g -= T(0.5)
    let fl = floor(g)
    i0[a] = int(fl)
    t[a] = g - fl
  let cd = f.compDims(c)
  if i0[0] >= 0 and i0[1] >= 0 and i0[2] >= 0 and i0[0] + 1 < cd[0] and i0[1] + 1 < cd[1] and i0[2] + 1 < cd[2]:
    # interior fast path: direct strided reads
    let sy = cd[0]
    let sz = cd[0] * cd[1]
    let b = (i0[2] * cd[1] + i0[1]) * cd[0] + i0[0]
    let v000 = arr[b]; let v100 = arr[b + 1]
    let v010 = arr[b + sy]; let v110 = arr[b + sy + 1]
    let v001 = arr[b + sz]; let v101 = arr[b + sz + 1]
    let v011 = arr[b + sy + sz]; let v111 = arr[b + sy + sz + 1]
    when withExtrema or defined(cgReferenceKernels):
      mn = min(min(min(v000, v100), min(v010, v110)), min(min(v001, v101), min(v011, v111)))
      mx = max(max(max(v000, v100), max(v010, v110)), max(max(v001, v101), max(v011, v111)))
    let x0 = v000 + t[0] * (v100 - v000)
    let x1 = v010 + t[0] * (v110 - v010)
    let x2 = v001 + t[0] * (v101 - v001)
    let x3 = v011 + t[0] * (v111 - v011)
    let y0 = x0 + t[1] * (x1 - x0)
    let y1 = x2 + t[1] * (x3 - x2)
    return y0 + t[2] * (y1 - y0)
  when defined(cgReferenceKernels):
    when withExtrema or defined(cgReferenceKernels):
      mn = T(Inf); mx = T(-Inf)
    result = T(0)
    for dk in 0 .. 1:
      let wk = (if dk == 0: T(1) - t[2] else: t[2])
      for dj in 0 .. 1:
        let wj = (if dj == 0: T(1) - t[1] else: t[1])
        for di in 0 .. 1:
          let wi = (if di == 0: T(1) - t[0] else: t[0])
          let val = f.compAt(arr, c, i0[0] + di, i0[1] + dj, i0[2] + dk, false)
          when withExtrema or defined(cgReferenceKernels):
            mn = min(mn, val); mx = max(mx, val)
          result += wi * wj * wk * val

  else:
    # Resolve both neighbours of each axis once instead of once per corner.
    var resolved: array[3, array[2, int]]
    var ghosts: array[3, array[2, int]]
    let nn = f.n3
    for a in 0 .. 2:
      for d in 0 .. 1:
        var index = i0[a] + d
        var ghost = -1
        if a == c:
          if f.dims.periodic[a]: index = floorMod(index, nn[a])
          else: index = clamp(index, 0, nn[a])
        elif f.dims.periodic[a]:
          index = floorMod(index, nn[a])
        elif index < 0:
          index = 0
          if f.cfg.boundary[2*a] == ebSolidWall: ghost = 2*a
        elif index >= nn[a]:
          index = nn[a] - 1
          if f.cfg.boundary[2*a+1] == ebSolidWall: ghost = 2*a + 1
        resolved[a][d] = index
        ghosts[a][d] = ghost
    when withExtrema or defined(cgReferenceKernels):
      mn = T(Inf); mx = T(-Inf)
    result = T(0)
    for dk in 0 .. 1:
      let wk = (if dk == 0: T(1) - t[2] else: t[2])
      for dj in 0 .. 1:
        let wj = (if dj == 0: T(1) - t[1] else: t[1])
        for di in 0 .. 1:
          let wi = (if di == 0: T(1) - t[0] else: t[0])
          var val = arr[f.compIdx(c, resolved[0][di], resolved[1][dj], resolved[2][dk])]
          if ghosts[0][di] >= 0:
            val = T(2) * vc(f.cfg.wallVelocity[ghosts[0][di]], c) - val
          if ghosts[1][dj] >= 0:
            val = T(2) * vc(f.cfg.wallVelocity[ghosts[1][dj]], c) - val
          if ghosts[2][dk] >= 0:
            val = T(2) * vc(f.cfg.wallVelocity[ghosts[2][dk]], c) - val
          when withExtrema or defined(cgReferenceKernels):
            mn = min(mn, val); mx = max(mx, val)
          result += wi * wj * wk * val

proc sampleComp[T](f: EulerianFluid[T]; arr: openArray[T]; c: int; pos: array[3, T];
                   mn, mx: var T): T {.inline.} =
  sampleCompCore[T, true](f, arr, c, pos, mn, mx)

proc sampleEulerianComponent*[T: SomeFloat](f: EulerianFluid[T]; c: int;
    pos: array[3, T]; withExtrema = true): tuple[value, lo, hi: T] =
  ## Read-only component sample for differential tests.
  if c < 0 or c > 2:
    raise newException(ValueError, "sampleEulerianComponent: invalid component index")
  var lo, hi: T
  if withExtrema:
    let v = case c
      of 0: sampleCompCore[T, true](f, f.u, c, pos, lo, hi)
      of 1: sampleCompCore[T, true](f, f.v, c, pos, lo, hi)
      else: sampleCompCore[T, true](f, f.w, c, pos, lo, hi)
    (value: v, lo: lo, hi: hi)
  else:
    let v = case c
      of 0: sampleCompCore[T, false](f, f.u, c, pos, lo, hi)
      of 1: sampleCompCore[T, false](f, f.v, c, pos, lo, hi)
      else: sampleCompCore[T, false](f, f.w, c, pos, lo, hi)
    (value: v, lo: T(0), hi: T(0))

proc sampleVelGrid[T](f: EulerianFluid[T]; uu, vv, ww: openArray[T]; pos: array[3, T]): array[3, T] {.inline.} =
  var a, b: T
  [sampleCompCore[T, false](f, uu, 0, pos, a, b), sampleCompCore[T, false](f, vv, 1, pos, a, b), sampleCompCore[T, false](f, ww, 2, pos, a, b)]

proc scalarAt[T](f: EulerianFluid[T]; arr: openArray[T]; i0, j0, k0: int): T {.inline.} =
  let n = f.n3
  var idx = [i0, j0, k0]
  for a in 0 .. 2:
    if f.dims.periodic[a]: idx[a] = floorMod(idx[a], n[a])
    else: idx[a] = clamp(idx[a], 0, n[a] - 1)
  arr[f.dims.cellIndex(idx[0], idx[1], idx[2])]

proc sampleScalar[T](f: EulerianFluid[T]; arr: openArray[T]; pos: array[3, T]; mn, mx: var T): T {.inline.} =
  var i0: array[3, int]
  var t: array[3, T]
  let n = f.n3
  for a in 0 .. 2:
    var g = pos[a]
    if not f.dims.periodic[a]: g = clamp(g, T(0), T(n[a]))
    g -= T(0.5)
    let fl = floor(g)
    i0[a] = int(fl)
    t[a] = g - fl
  if i0[0] >= 0 and i0[1] >= 0 and i0[2] >= 0 and i0[0] + 1 < n[0] and i0[1] + 1 < n[1] and i0[2] + 1 < n[2]:
    let sy = n[0]
    let sz = n[0] * n[1]
    let b = (i0[2] * n[1] + i0[1]) * n[0] + i0[0]
    let v000 = arr[b]; let v100 = arr[b + 1]
    let v010 = arr[b + sy]; let v110 = arr[b + sy + 1]
    let v001 = arr[b + sz]; let v101 = arr[b + sz + 1]
    let v011 = arr[b + sy + sz]; let v111 = arr[b + sy + sz + 1]
    mn = min(min(min(v000, v100), min(v010, v110)), min(min(v001, v101), min(v011, v111)))
    mx = max(max(max(v000, v100), max(v010, v110)), max(max(v001, v101), max(v011, v111)))
    let x0 = v000 + t[0] * (v100 - v000)
    let x1 = v010 + t[0] * (v110 - v010)
    let x2 = v001 + t[0] * (v101 - v001)
    let x3 = v011 + t[0] * (v111 - v011)
    let y0 = x0 + t[1] * (x1 - x0)
    let y1 = x2 + t[1] * (x3 - x2)
    return y0 + t[2] * (y1 - y0)
  mn = T(Inf); mx = T(-Inf)
  result = T(0)
  for dk in 0 .. 1:
    let wk = (if dk == 0: T(1) - t[2] else: t[2])
    for dj in 0 .. 1:
      let wj = (if dj == 0: T(1) - t[1] else: t[1])
      for di in 0 .. 1:
        let wi = (if di == 0: T(1) - t[0] else: t[0])
        let val = f.scalarAt(arr, i0[0] + di, i0[1] + dj, i0[2] + dk)
        mn = min(mn, val); mx = max(mx, val)
        result += wi * wj * wk * val

proc sampleVelocity*[T: SomeFloat](f: EulerianFluid[T]; xWorld: Vec3[T]): Vec3[T] =
  ## Trilinear velocity at a world position (clamped to the domain on non-periodic axes).
  let ih = T(1) / f.cfg.h
  let pos = [(xWorld.x - f.cfg.origin.x) * ih, (xWorld.y - f.cfg.origin.y) * ih, (xWorld.z - f.cfg.origin.z) * ih]
  let r = f.sampleVelGrid(f.u, f.v, f.w, pos)
  vec3(r[0], r[1], r[2])

func cellCenter*[T: SomeFloat](f: EulerianFluid[T]; i, j, k: int): Vec3[T] =
  let h = f.cfg.h
  f.cfg.origin + vec3((T(i) + T(0.5)) * h, (T(j) + T(0.5)) * h, (T(k) + T(0.5)) * h)

func faceCenter*[T: SomeFloat](f: EulerianFluid[T]; c, i, j, k: int): Vec3[T] =
  let h = f.cfg.h
  var q = [T(i) + T(0.5), T(j) + T(0.5), T(k) + T(0.5)]
  q[c] -= T(0.5)
  f.cfg.origin + vec3(q[0] * h, q[1] * h, q[2] * h)

# ---------------------------------------------------------------- setup helpers

proc syncAliases[T](f: var EulerianFluid[T]) =
  ## Copies face 0 onto the aliased face n on periodic axes.
  let d = f.dims
  if d.periodic[0]:
    for k in 0 ..< d.nz:
      for j in 0 ..< d.ny: f.u[d.uIndex(d.nx, j, k)] = f.u[d.uIndex(0, j, k)]
  if d.periodic[1]:
    for k in 0 ..< d.nz:
      for i in 0 ..< d.nx: f.v[d.vIndex(i, d.ny, k)] = f.v[d.vIndex(i, 0, k)]
  if d.periodic[2]:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx: f.w[d.wIndex(i, j, d.nz)] = f.w[d.wIndex(i, j, 0)]

proc projectVelocity*[T: SomeFloat](f: var EulerianFluid[T])
proc fsClassify*[T: SomeFloat](f: var EulerianFluid[T])
proc fsProjectPublic[T](f: var EulerianFluid[T])
proc fsDispatch*[T: SomeFloat](f: var EulerianFluid[T]; total: T; gravity: Vec3[T]; kind: int)
proc fsHash[T](h: var StateHasher; f: EulerianFluid[T])

proc setVelocity*[T: SomeFloat](f: var EulerianFluid[T]; field: proc (x: Vec3[T]): Vec3[T]; project = true) =
  ## Samples a world-space velocity field at every face centre (normal component only), then
  ## (default) projects once onto the divergence-free space of the current cells (projectVelocity).
  ## project = false keeps the raw sampled field (used by the S66-1 projection gate).
  if f.freeSurface.enabled: f.fsClassify()
  for c in 0 .. 2:
    let cd = f.compDims(c)
    for k in 0 ..< cd[2]:
      for j in 0 ..< cd[1]:
        for i in 0 ..< cd[0]:
          let vel = field(f.faceCenter(c, i, j, k))
          compArr(f, c)[f.compIdx(c, i, j, k)] = vc(vel, c)
  f.syncAliases()
  if project: f.projectVelocity()

proc addSmokeSphere*[T: SomeFloat](f: var EulerianFluid[T]; center: Vec3[T]; radius, density, temperature: T) =
  ## Adds smoke density and sets temperature in every cell whose centre lies in the sphere.
  if f.freeSurface.enabled:
    raise newException(ValueError, "addSmokeSphere: smoke is not supported in free-surface mode")
  let d = f.dims
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        if length(f.cellCenter(i, j, k) - center) <= radius:
          let c = d.cellIndex(i, j, k)
          f.density[c] += density
          f.temperature[c] = max(f.temperature[c], temperature)

proc setSolidBox*[T: SomeFloat](f: var EulerianFluid[T]; lo, hi, vel: Vec3[T]; kind: EulerianCellKind) =
  ## Marks every cell whose centre lies in [lo, hi] with kind (user cells persist across steps).
  let d = f.dims
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        let x = f.cellCenter(i, j, k)
        if x.x >= lo.x and x.x <= hi.x and x.y >= lo.y and x.y <= hi.y and x.z >= lo.z and x.z <= hi.z:
          let c = d.cellIndex(i, j, k)
          f.userCellKind[c] = uint8(ord(kind))
          f.userSolidVel[c] = vel

proc setSolidBox*[T: SomeFloat](f: var EulerianFluid[T]; lo, hi: Vec3[T]) =
  ## Static solid box (zero velocity).
  f.setSolidBox(lo, hi, vec3(T(0), T(0), T(0)), eckSolid)

proc resetCellsFromUser*[T: SomeFloat](f: var EulerianFluid[T]) =
  for c in 0 ..< f.cellKind.len:
    f.cellKind[c] = f.userCellKind[c]
    f.solidVel[c] = f.userSolidVel[c]
  for c in 0 ..< f.cellKind.len:
    if f.cellKind[c] == mg.cellSolid:
      f.density[c] = T(0)

# ---------------------------------------------------------------- fixed faces

proc cellKindAcross[T](f: EulerianFluid[T]; c, i, j, k, side: int; cell: var int): int {.inline.} =
  ## Kind of the cell on the lower (side = 0) or upper (side = 1) side of face (c,i,j,k).
  ## Returns -1 for outside the domain on a non-periodic axis.
  let n = f.n3
  var idx = [i, j, k]
  if side == 0: idx[c] -= 1
  if idx[c] < 0 or idx[c] >= n[c]:
    if f.dims.periodic[c]: idx[c] = floorMod(idx[c], n[c])
    else:
      cell = -1
      return -1
  cell = f.dims.cellIndex(idx[0], idx[1], idx[2])
  int(f.cellKind[cell])

proc buildFaceMasks[T](f: var EulerianFluid[T]) =
  for c in 0 .. 2:
    let cd = f.compDims(c)
    let n = f.n3
    for k in 0 ..< cd[2]:
      for j in 0 ..< cd[1]:
        for i in 0 ..< cd[0]:
          let fi = f.compIdx(c, i, j, k)
          let ic = [i, j, k][c]
          if f.dims.periodic[c] and ic == n[c]:
            f.fmask[c][fi] = fmAlias
            continue
          var ca, cb: int
          var ka, kb: int
          when defined(cgReferenceKernels):
            ka = f.cellKindAcross(c, i, j, k, 0, ca)
            kb = f.cellKindAcross(c, i, j, k, 1, cb)
          else:
            if ic > 0 and ic < n[c]:
              cb = f.dims.cellIndex(i, j, k)
              let stride = (if c == 0: 1 elif c == 1: f.dims.nx else: f.dims.nx * f.dims.ny)
              ca = cb - stride
              ka = int(f.cellKind[ca])
              kb = int(f.cellKind[cb])
            else:
              ka = f.cellKindAcross(c, i, j, k, 0, ca)
              kb = f.cellKindAcross(c, i, j, k, 1, cb)
          var fixed = ka == int(mg.cellSolid) or kb == int(mg.cellSolid)
          if ka < 0 and f.cfg.boundary[2*c] == ebSolidWall: fixed = true
          if kb < 0 and f.cfg.boundary[2*c+1] == ebSolidWall: fixed = true
          f.fmask[c][fi] = (if fixed: fmFixed else: fmUnknown)

proc applyFixedFaces[T](f: var EulerianFluid[T]) =
  ## Prescribes wall faces (wall velocity) and faces touching a solid (mean solid velocity).
  for c in 0 .. 2:
    let cd = f.compDims(c)
    for k in 0 ..< cd[2]:
      for j in 0 ..< cd[1]:
        for i in 0 ..< cd[0]:
          let fi = f.compIdx(c, i, j, k)
          if f.fmask[c][fi] != fmFixed: continue
          var ca, cb: int
          let ka = f.cellKindAcross(c, i, j, k, 0, ca)
          let kb = f.cellKindAcross(c, i, j, k, 1, cb)
          var s = T(0)
          var cnt = 0
          if ka == int(mg.cellSolid): s += vc(f.solidVel[ca], c); inc cnt
          if kb == int(mg.cellSolid): s += vc(f.solidVel[cb], c); inc cnt
          if cnt > 0:
            compArr(f, c)[fi] = s / T(cnt)
          elif ka < 0:
            compArr(f, c)[fi] = vc(f.cfg.wallVelocity[2*c], c)
          else:
            compArr(f, c)[fi] = vc(f.cfg.wallVelocity[2*c+1], c)
  f.syncAliases()

proc projectVelocity*[T: SomeFloat](f: var EulerianFluid[T]) =
  ## Applies the wall / solid face conditions for the current cells and removes the divergent part
  ## of the face velocity (one CG projection). The pressure warm start is reset afterwards, since a
  ## unit-dt pressure is not a useful guess for the next physical step.
  if f.freeSurface.enabled:
    f.fsProjectPublic()
    return
  f.buildFaceMasks()
  f.applyFixedFaces()
  if f.hasPorous:
    discard f.projectFluidPorous(T(1))
    f.syncAliases()
    return
  discard projectMac(f.dims, f.cellKind, f.cfg.h, T(1), f.u, f.v, f.w, f.p, f.rhs, f.cfg.cgTol, f.cfg.cgMaxIter, f.cg)
  f.syncAliases()
  for q in 0 ..< f.p.len: f.p[q] = T(0)

# ---------------------------------------------------------------- advection

proc facePos[T](c, i, j, k: int): array[3, T] {.inline.} =
  result = [T(i) + T(0.5), T(j) + T(0.5), T(k) + T(0.5)]
  result[c] -= T(0.5)

proc traceBack[T](f: EulerianFluid[T]; x: array[3, T]; s: T): array[3, T] {.inline.} =
  ## RK2 (midpoint) trace through the velocity field in f.old over a signed time s (grid units).
  let v0 = f.sampleVelGrid(f.old[0], f.old[1], f.old[2], x)
  let xm = [x[0] - T(0.5) * s * v0[0], x[1] - T(0.5) * s * v0[1], x[2] - T(0.5) * s * v0[2]]
  let vm = f.sampleVelGrid(f.old[0], f.old[1], f.old[2], xm)
  [x[0] - s * vm[0], x[1] - s * vm[1], x[2] - s * vm[2]]

proc advectVelocity[T](f: var EulerianFluid[T]; dt: T) =
  let s = dt / f.cfg.h
  for c in 0 .. 2:
    for q in 0 ..< f.old[c].len: f.old[c][q] = compArr(f, c)[q]
  for c in 0 .. 2:
    let cd = f.compDims(c)
    for k in 0 ..< cd[2]:
      for j in 0 ..< cd[1]:
        for i in 0 ..< cd[0]:
          let fi = f.compIdx(c, i, j, k)
          let xb = f.traceBack(facePos[T](c, i, j, k), s)
          var mn, mx: T
          f.hat[c][fi] = f.sampleComp(f.old[c], c, xb, mn, mx)
          f.lo[fi] = mn; f.hi[fi] = mx
    if f.cfg.advection == eaMacCormack:
      for k in 0 ..< cd[2]:
        for j in 0 ..< cd[1]:
          for i in 0 ..< cd[0]:
            let fi = f.compIdx(c, i, j, k)
            let xf = f.traceBack(facePos[T](c, i, j, k), -s)
            var mn, mx: T
            let back = sampleCompCore[T, false](f, f.hat[c], c, xf, mn, mx)
            let val = f.hat[c][fi] + T(0.5) * (f.old[c][fi] - back)
            compArr(f, c)[fi] = clamp(val, f.lo[fi], f.hi[fi])
    else:
      for fi in 0 ..< f.hat[c].len: compArr(f, c)[fi] = f.hat[c][fi]

proc advectScalar[T](f: var EulerianFluid[T]; arr: var seq[T]; dt: T; floorZero: bool) =
  let s = dt / f.cfg.h
  let d = f.dims
  for q in 0 ..< arr.len: f.s0[q] = arr[q]
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        let c = d.cellIndex(i, j, k)
        let xb = f.traceBack([T(i) + T(0.5), T(j) + T(0.5), T(k) + T(0.5)], s)
        var mn, mx: T
        f.sh[c] = f.sampleScalar(f.s0, xb, mn, mx)
        f.lo[c] = mn; f.hi[c] = mx
  if f.cfg.advection == eaMacCormack:
    for k in 0 ..< d.nz:
      for j in 0 ..< d.ny:
        for i in 0 ..< d.nx:
          let c = d.cellIndex(i, j, k)
          let xf = f.traceBack([T(i) + T(0.5), T(j) + T(0.5), T(k) + T(0.5)], -s)
          var mn, mx: T
          let back = f.sampleScalar(f.sh, xf, mn, mx)
          arr[c] = clamp(f.sh[c] + T(0.5) * (f.s0[c] - back), f.lo[c], f.hi[c])
  else:
    for c in 0 ..< arr.len: arr[c] = f.sh[c]
  if floorZero:
    for c in 0 ..< arr.len:
      if arr[c] < T(0): arr[c] = T(0)
  for c in 0 ..< arr.len:
    if f.cellKind[c] == mg.cellSolid and floorZero: arr[c] = T(0)

# ---------------------------------------------------------------- forces

proc cellVel[T](f: EulerianFluid[T]; i, j, k: int): array[3, T] {.inline.} =
  let n = f.n3
  var idx = [i, j, k]
  for a in 0 .. 2:
    if f.dims.periodic[a]: idx[a] = floorMod(idx[a], n[a])
    else: idx[a] = clamp(idx[a], 0, n[a] - 1)
  let d = f.dims
  [T(0.5) * (f.u[d.uIndex(idx[0], idx[1], idx[2])] + f.u[d.uIndex(idx[0] + 1, idx[1], idx[2])]),
   T(0.5) * (f.v[d.vIndex(idx[0], idx[1], idx[2])] + f.v[d.vIndex(idx[0], idx[1] + 1, idx[2])]),
   T(0.5) * (f.w[d.wIndex(idx[0], idx[1], idx[2])] + f.w[d.wIndex(idx[0], idx[1], idx[2] + 1)])]

proc vorticityAt[T](f: EulerianFluid[T]; i, j, k: int): array[3, T] {.inline.} =
  ## Central-difference curl of the cell-centred velocity.
  let ih2 = T(0.5) / f.cfg.h
  let xp = f.cellVel(i + 1, j, k); let xm = f.cellVel(i - 1, j, k)
  let yp = f.cellVel(i, j + 1, k); let ym = f.cellVel(i, j - 1, k)
  let zp = f.cellVel(i, j, k + 1); let zm = f.cellVel(i, j, k - 1)
  [(yp[2] - ym[2] - (zp[1] - zm[1])) * ih2,
   (zp[0] - zm[0] - (xp[2] - xm[2])) * ih2,
   (xp[1] - xm[1] - (yp[0] - ym[0])) * ih2]

proc applyForces[T](f: var EulerianFluid[T]; dt: T; gravity: Vec3[T]; skipGravity = false) =
  ## skipGravity (Slice 68, D2): hydrostatic splitting with two-way bodies drops the fluid body force.
  let cfg = f.cfg
  let useGravity = cfg.applyGravity and not skipGravity
  let d = f.dims
  let gl = length(gravity)
  let up = (if gl > T(0): [-gravity.x / gl, -gravity.y / gl, -gravity.z / gl] else: [T(0), T(1), T(0)])
  let buoy = cfg.buoyAlpha != T(0) or cfg.buoyBeta != T(0)
  let conf = cfg.vorticityEps > T(0)
  if conf:
    for k in 0 ..< d.nz:
      for j in 0 ..< d.ny:
        for i in 0 ..< d.nx:
          let c = d.cellIndex(i, j, k)
          let o = f.vorticityAt(i, j, k)
          f.om[0][c] = o[0]; f.om[1][c] = o[1]; f.om[2][c] = o[2]
          f.omMag[c] = sqrt(o[0]*o[0] + o[1]*o[1] + o[2]*o[2])
    let ih2 = T(0.5) / cfg.h
    for k in 0 ..< d.nz:
      for j in 0 ..< d.ny:
        for i in 0 ..< d.nx:
          let c = d.cellIndex(i, j, k)
          var gx = (f.scalarAt(f.omMag, i + 1, j, k) - f.scalarAt(f.omMag, i - 1, j, k)) * ih2
          var gy = (f.scalarAt(f.omMag, i, j + 1, k) - f.scalarAt(f.omMag, i, j - 1, k)) * ih2
          var gz = (f.scalarAt(f.omMag, i, j, k + 1) - f.scalarAt(f.omMag, i, j, k - 1)) * ih2
          let gn = sqrt(gx*gx + gy*gy + gz*gz)
          if gn > T(1e-20) and f.cellKind[c] == mg.cellFluid:
            gx /= gn; gy /= gn; gz /= gn
            let s = cfg.vorticityEps * cfg.h
            f.cv[0][c] = s * (gy * f.om[2][c] - gz * f.om[1][c])
            f.cv[1][c] = s * (gz * f.om[0][c] - gx * f.om[2][c])
            f.cv[2][c] = s * (gx * f.om[1][c] - gy * f.om[0][c])
          else:
            f.cv[0][c] = T(0); f.cv[1][c] = T(0); f.cv[2][c] = T(0)
  if not buoy and not conf and not useGravity: return
  for c in 0 .. 2:
    let cd = f.compDims(c)
    for k in 0 ..< cd[2]:
      for j in 0 ..< cd[1]:
        for i in 0 ..< cd[0]:
          let fi = f.compIdx(c, i, j, k)
          if f.fmask[c][fi] != fmUnknown: continue
          var acc = T(0)
          if useGravity: acc += vc(gravity, c)
          var ca, cb: int
          let ka = f.cellKindAcross(c, i, j, k, 0, ca)
          let kb = f.cellKindAcross(c, i, j, k, 1, cb)
          if buoy and up[c] != T(0):
            var rho = T(0); var tem = T(0); var cnt = 0
            if ka >= 0: rho += f.density[ca]; tem += f.temperature[ca]; inc cnt
            if kb >= 0: rho += f.density[cb]; tem += f.temperature[cb]; inc cnt
            if cnt > 0:
              rho /= T(cnt); tem /= T(cnt)
              acc += (-cfg.buoyAlpha * rho + cfg.buoyBeta * (tem - cfg.ambientTemp)) * up[c]
          if conf:
            var fc = T(0); var cnt = 0
            if ka >= 0: fc += f.cv[c][ca]; inc cnt
            if kb >= 0: fc += f.cv[c][cb]; inc cnt
            if cnt > 0: acc += fc / T(cnt)
          compArr(f, c)[fi] += dt * acc
  f.syncAliases()

# ---------------------------------------------------------------- viscosity

proc lapFace[T](f: EulerianFluid[T]; arr: openArray[T]; c, i, j, k: int; homog: bool): T {.inline.} =
  let ih2 = T(1) / (f.cfg.h * f.cfg.h)
  let c0 = f.compAt(arr, c, i, j, k, homog)
  let n = f.n3
  var s = T(0)
  for a in 0 .. 2:
    if f.dims.periodic[a] and n[a] == 1: continue
    var lo = [i, j, k]; var hi = [i, j, k]
    lo[a] -= 1; hi[a] += 1
    s += f.compAt(arr, c, hi[0], hi[1], hi[2], homog) + f.compAt(arr, c, lo[0], lo[1], lo[2], homog) - T(2) * c0
  s * ih2

proc viscosityExplicit[T](f: var EulerianFluid[T]; dt: T) =
  let a = dt * f.cfg.nu
  for c in 0 .. 2:
    for q in 0 ..< f.old[c].len: f.old[c][q] = compArr(f, c)[q]
  for c in 0 .. 2:
    let cd = f.compDims(c)
    for k in 0 ..< cd[2]:
      for j in 0 ..< cd[1]:
        for i in 0 ..< cd[0]:
          let fi = f.compIdx(c, i, j, k)
          if f.fmask[c][fi] != fmUnknown: continue
          compArr(f, c)[fi] = f.old[c][fi] + a * f.lapFace(f.old[c], c, i, j, k, false)
  f.syncAliases()

proc viscosityImplicit[T](f: var EulerianFluid[T]; dt: T): int =
  ## Backward Euler (I - dt nu Lap) u* = u per component, matrix-free CG on unknown faces.
  ## The affine part (wall velocity and fixed faces) moves to the right-hand side.
  let a = dt * f.cfg.nu
  for c in 0 .. 2:
    let cd = f.compDims(c)
    let cnt = f.fmask[c].len
    # b = u_old + a * Lap_full(x0) where x0 holds 0 on unknowns and fixed values elsewhere
    for q in 0 ..< cnt:
      f.old[c][q] = compArr(f, c)[q]
      f.hat[c][q] = (if f.fmask[c][q] == fmUnknown: T(0) else: f.old[c][q])
    for k in 0 ..< cd[2]:
      for j in 0 ..< cd[1]:
        for i in 0 ..< cd[0]:
          let fi = f.compIdx(c, i, j, k)
          f.vb[fi] = (if f.fmask[c][fi] == fmUnknown: f.old[c][fi] + a * f.lapFace(f.hat[c], c, i, j, k, false) else: T(0))
    # x = u_old (warm start); r = b - A x
    template applyA(src: untyped; dst: untyped) =
      for k in 0 ..< cd[2]:
        for j in 0 ..< cd[1]:
          for i in 0 ..< cd[0]:
            let fi = f.compIdx(c, i, j, k)
            dst[fi] = (if f.fmask[c][fi] == fmUnknown: src[fi] - a * f.lapFace(src, c, i, j, k, true) else: T(0))
    # hat now holds x (unknown entries are what matter; fixed read as 0 in homog mode)
    for q in 0 ..< cnt: f.hat[c][q] = f.old[c][q]
    applyA(f.hat[c], f.vq)
    var bn = T(0); var rr = T(0)
    for q in 0 ..< cnt:
      if f.fmask[c][q] == fmUnknown:
        f.vr[q] = f.vb[q] - f.vq[q]
        bn += f.vb[q] * f.vb[q]
        rr += f.vr[q] * f.vr[q]
      else: f.vr[q] = T(0)
    bn = sqrt(bn)
    var it = 0
    if bn > T(0) and sqrt(rr) > f.cfg.cgTol * bn:
      for q in 0 ..< cnt: f.vd[q] = f.vr[q]
      while it < f.cfg.cgMaxIter:
        applyA(f.vd, f.vq)
        var dq = T(0)
        for q in 0 ..< cnt:
          if f.fmask[c][q] == fmUnknown: dq += f.vd[q] * f.vq[q]
        if dq <= T(0): break
        let al = rr / dq
        var rr2 = T(0)
        for q in 0 ..< cnt:
          if f.fmask[c][q] == fmUnknown:
            f.hat[c][q] += al * f.vd[q]
            f.vr[q] -= al * f.vq[q]
            rr2 += f.vr[q] * f.vr[q]
        inc it
        if sqrt(rr2) <= f.cfg.cgTol * bn:
          rr = rr2
          break
        let beta = rr2 / rr
        for q in 0 ..< cnt:
          f.vd[q] = (if f.fmask[c][q] == fmUnknown: f.vr[q] + beta * f.vd[q] else: T(0))
        rr = rr2
    for q in 0 ..< cnt:
      if f.fmask[c][q] == fmUnknown: compArr(f, c)[q] = f.hat[c][q]
    result += it
  f.syncAliases()

# ---------------------------------------------------------------- diagnostics

func maxFaceSpeed[T](f: EulerianFluid[T]): T =
  for x in f.u: result = max(result, abs(x))
  for x in f.v: result = max(result, abs(x))
  for x in f.w: result = max(result, abs(x))

proc maxDivergenceH*[T: SomeFloat](f: EulerianFluid[T]): T =
  ## max |div u| * h over fluid cells.
  maxAbsDivergence(f.dims, f.cellKind, f.cfg.h, f.u, f.v, f.w) * f.cfg.h

proc kineticEnergy*[T: SomeFloat](f: EulerianFluid[T]): T =
  ## 0.5 * h^3 * sum of squared face velocities (periodic alias faces counted once; unit density).
  var s = T(0)
  for c in 0 .. 2:
    for q in 0 ..< compArr(f, c).len:
      if f.fmask[c][q] != fmAlias: s += compArr(f, c)[q] * compArr(f, c)[q]
  T(0.5) * s * f.cfg.h * f.cfg.h * f.cfg.h

proc smokeMass*[T: SomeFloat](f: EulerianFluid[T]): T =
  var s = T(0)
  for x in f.density: s += x
  s * f.cfg.h * f.cfg.h * f.cfg.h

proc smokeCentroid*[T: SomeFloat](f: EulerianFluid[T]): Vec3[T] =
  var s = T(0)
  var acc = vec3(T(0), T(0), T(0))
  let d = f.dims
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        let m = f.density[d.cellIndex(i, j, k)]
        s += m
        acc = acc + f.cellCenter(i, j, k) * m
  if s > T(0): acc * (T(1) / s) else: acc

proc enstrophy*[T: SomeFloat](f: EulerianFluid[T]): T =
  ## 0.5 * h^3 * sum |omega|^2 over fluid cells.
  let d = f.dims
  var s = T(0)
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        if f.cellKind[d.cellIndex(i, j, k)] != mg.cellFluid: continue
        let o = f.vorticityAt(i, j, k)
        s += o[0]*o[0] + o[1]*o[1] + o[2]*o[2]
  T(0.5) * s * f.cfg.h * f.cfg.h * f.cfg.h

proc hashEulerianFluid*[T: SomeFloat](h: var StateHasher; f: EulerianFluid[T]) =
  h.updateUint64(uint64(f.dims.nx)); h.updateUint64(uint64(f.dims.ny)); h.updateUint64(uint64(f.dims.nz))
  for x in f.u: h.update(x)
  for x in f.v: h.update(x)
  for x in f.w: h.update(x)
  for x in f.p: h.update(x)
  for x in f.density: h.update(x)
  for x in f.temperature: h.update(x)
  for x in f.userCellKind: h.updateUint64(uint64(x))
  h.update(f.time)
  if f.twoWay.len > 0:
    # Slice 68 (D5): registrations and telemetry; absent when nothing is registered (bit-identical).
    h.updateUint64(uint64(f.twoWay.len))
    for b in f.twoWay:
      h.updateUint64(b.key)
      for x in b.vel: h.update(x)
      h.updateUint64(uint64(b.cells))
      h.update(b.vVox)
      h.update(b.force.x); h.update(b.force.y); h.update(b.force.z)
      h.update(b.torque.x); h.update(b.torque.y); h.update(b.torque.z)
      h.update(b.preDv.x); h.update(b.preDv.y); h.update(b.preDv.z)
      h.updateUint64(uint64(ord(b.preOn)))
    h.updateUint64(uint64(ord(f.prevValid)))
    for x in f.solidOwner: h.updateUint64(uint64(cast[uint32](x)))

  if f.freeSurface.enabled: fsHash(h, f)

# ---------------------------------------------------------------- step

func hasPorous*[T: SomeFloat](f: EulerianFluid[T]): bool {.inline.} =
  f.porous.len > 0 and f.porous[0].cfg.enabled

proc projectFluidPorous*[T: SomeFloat](f: var EulerianFluid[T]; dt: T): CgResult[T] =
  ## Runs the coupled face-eps projection using this fluid's stored void fractions.
  var s = move f.porous[0]
  result = projectPorous(s, f, dt, f.rhs, f.cg)
  f.porous[0] = move s

proc substepEulerian[T](f: var EulerianFluid[T]; dt: T; gravity: Vec3[T]) =
  f.applyFixedFaces()
  let ledger = f.hasPorous and f.porous[0].ledgerActive
  var ledgerBefore: Vec3[T]
  if ledger: ledgerBefore = cfdDemFluidMomentum(f.porous[0], f)
  f.advectVelocity(dt)
  if ledger:
    f.porous[0].transportCorrection = f.porous[0].transportCorrection + (ledgerBefore - cfdDemFluidMomentum(f.porous[0], f))
  f.advectScalar(f.density, dt, true)
  f.advectScalar(f.temperature, dt, false)
  f.applyFixedFaces()
  let predictedPeriodic = f.hasPorous and f.porous[0].predicted and fullyPeriodic[T, EulerianFluid[T]](f)
  let deferGravity = f.hasPorous and f.cfg.applyGravity and f.cfg.nu > T(0) and f.cfg.viscosity != evNone
  f.applyForces(dt, gravity, skipGravity = deferGravity or predictedPeriodic)
  if ledger: ledgerBefore = cfdDemFluidMomentum(f.porous[0], f)
  if f.cfg.nu > T(0):
    case f.cfg.viscosity
    of evExplicit: f.viscosityExplicit(dt)
    of evImplicit: f.stats.viscIters += f.viscosityImplicit(dt)
    of evNone: discard
  if ledger:
    f.porous[0].transportCorrection = f.porous[0].transportCorrection + (ledgerBefore - cfdDemFluidMomentum(f.porous[0], f))
  if deferGravity and not predictedPeriodic:
    # Add uniform gravity after diffusion so that its hydrostatic part is a pure gradient.
    f.addPorousGravity(dt, gravity)
  if ledger: ledgerBefore = cfdDemFluidMomentum(f.porous[0], f)
  if f.hasPorous and f.cfg.applyGravity and not predictedPeriodic:
    if ledger:
      let h = f.cfg.h
      var epsMean = T(0)
      for e in f.porous[0].eps: epsMean += e
      epsMean /= T(f.porous[0].eps.len)
      let grad = gravity * (f.cfg.fluidDensity * epsMean + f.porous[0].solidDensity * (T(1) - epsMean))
      f.porous[0].mixturePressureImpulse = f.porous[0].mixturePressureImpulse - (grad * (dt * h * h * h * T(f.dims.cellCount)))
    f.addPeriodicMeanPressure(dt, gravity)
  if ledger:
    f.porous[0].fluidPressureImpulse = f.porous[0].fluidPressureImpulse + (cfdDemFluidMomentum(f.porous[0], f) - ledgerBefore)
    ledgerBefore = cfdDemFluidMomentum(f.porous[0], f)
  f.applyFixedFaces()
  let splitHydro = f.hasPorous and f.cfg.applyGravity and not fullyPeriodic[T, EulerianFluid[T]](f) and
                   length(gravity) > T(0)
  if splitHydro:
    var s = move f.porous[0]
    s.removePorousHydrostatic(f, dt, gravity)
    f.porous[0] = move s
  let res =
    if f.hasPorous: f.projectFluidPorous(dt)
    else: projectMac(f.dims, f.cellKind, f.cfg.h, dt, f.u, f.v, f.w, f.p, f.rhs, f.cfg.cgTol, f.cfg.cgMaxIter, f.cg)
  if splitHydro:
    var s = move f.porous[0]
    s.restorePorousHydrostatic(f)
    f.porous[0] = move s
  if ledger:
    f.porous[0].fluidPressureImpulse = f.porous[0].fluidPressureImpulse + (cfdDemFluidMomentum(f.porous[0], f) - ledgerBefore)
  f.stats.cgIters += res.iterations
  f.syncAliases()
  f.time += dt

proc stepEulerianSolidsSet*[T: SomeFloat](f: var EulerianFluid[T]; dt: T; gravity: Vec3[T]) =
  ## Advances by dt assuming cellKind / solidVel already hold this step's solids.
  if f.freeSurface.enabled:
    f.fsDispatch(dt, gravity, 1)
    return
  f.stats.substeps = 0; f.stats.cgIters = 0; f.stats.viscIters = 0
  var dt = dt
  if f.hasPorous and f.porous[0].cycleDt > T(0):
    dt = f.porous[0].cycleDt
    f.porous[0].cycleDt = T(0)
  f.buildFaceMasks()
  f.applyFixedFaces()
  let vmax = max(f.maxFaceSpeed(), T(1e-12))
  var dtLim = f.cfg.cflMax * f.cfg.h / vmax
  if f.cfg.viscosity == evExplicit and f.cfg.nu > T(0):
    dtLim = min(dtLim, T(0.9) * f.cfg.h * f.cfg.h / (T(6) * f.cfg.nu))
  let ratio = ceil(dt / dtLim)
  let nSub =
    if ratio <= T(1): 1
    elif ratio >= T(f.cfg.maxSubsteps) or ratio != ratio: f.cfg.maxSubsteps
    else: clamp(int(ratio), 1, f.cfg.maxSubsteps)
  let hs = dt / T(nSub)
  for _ in 0 ..< nSub:
    f.substepEulerian(hs, gravity)
  if f.hasPorous:
    f.porous[0].predicted = false
  f.stats.substeps = nSub
  f.stats.maxSpeed = f.maxFaceSpeed()
  f.stats.maxDivergenceH = f.maxDivergenceH()

proc stepEulerian*[T: SomeFloat](f: var EulerianFluid[T]; dt: T; gravity: Vec3[T]) =
  ## Standalone step: solids are the user-set cells only.
  if f.freeSurface.enabled:
    f.fsDispatch(dt, gravity, 0)
    return
  f.resetCellsFromUser()
  f.stepEulerianSolidsSet(dt, gravity)

# ---------------------------------------------------------------- Slice 68: two-way rigid coupling

type
  CoupledOp*[T: SomeFloat] = object
    ## cgSolveOp operator: sum over bodies of scale * J^T M^-1 J (exported for generic mixin lookup).
    bodies: ptr UncheckedArray[BodyCoupling[T]]
    n: int
    scale: T
    allClosed: bool

proc applyExtra*[T: SomeFloat](op: var CoupledOp[T]; x: openArray[T]; y: var openArray[T]) {.inline.} =
  for b in 0 ..< op.n: applyLowRank(op.bodies[b], x, op.scale, y)

proc constantNullSpace*[T: SomeFloat](op: CoupledOp[T]): bool {.inline.} = op.allClosed

proc faceIndexOf[T](f: EulerianFluid[T]; cf: CouplingFace[T]): int {.inline.} =
  ## Index (into u, v or w by axis) of the face between cf.cell and its neighbour along sign*axis.
  let d = f.dims
  let c = int(cf.cell)
  let i = c mod d.nx
  let j = (c div d.nx) mod d.ny
  let k = c div (d.nx * d.ny)
  var q = [i, j, k]
  let a = int(cf.axis)
  if cf.sign > 0:
    q[a] += 1
    if f.dims.periodic[a] and q[a] == f.n3[a]: q[a] = 0
  f.compIdx(a, q[0], q[1], q[2])

proc setCoupledFaces[T](f: var EulerianFluid[T]; bodies: openArray[BodyCoupling[T]];
                        vel: openArray[array[6, T]]) =
  ## Prescribes the rigid normal velocity (v + omega x r) . e_axis on every coupled face.
  for b in 0 ..< bodies.len:
    for cf in bodies[b].faces:
      let fi = f.faceIndexOf(cf)
      compArr(f, int(cf.axis))[fi] = faceVelocity(cf, vel[b])
  f.syncAliases()

func faceSetLooksClosed*[T: SomeFloat](bc: BodyCoupling[T]): bool =
  ## Heuristic closedness for the low-level API: signed face counts cancel on every axis and the
  ## torque part of J 1 vanishes to rounding. (The world uses an exact topological test instead.)
  var cnt = [0, 0, 0]
  var tor: array[3, T]
  var scale = T(0)
  for cf in bc.faces:
    cnt[int(cf.axis)] += int(cf.sign)
    let row = faceRow(cf)
    for q in 0 .. 2: tor[q] += row[3 + q]
    scale += abs(cf.r[0]) + abs(cf.r[1]) + abs(cf.r[2])
  if cnt != [0, 0, 0]: return false
  let eps = (when T is float32: T(1.1920929e-7) else: T(2.220446049250313e-16))
  let tol = T(64) * eps * max(scale, T(1))
  abs(tor[0]) <= tol and abs(tor[1]) <= tol and abs(tor[2]) <= tol

proc projectCoupledCore[T](f: var EulerianFluid[T]; dt: T; bodies: var openArray[BodyCoupling[T]];
                           vel: var openArray[array[6, T]]; allClosed: bool; accumulate: bool) =
  ## One coupled pressure projection (Note 271 §3.4): L p + (rho_f/h) sum_b J_b^T M_b^-1 J_b p = -h^2 div(u*)/dt.
  let h = f.cfg.h
  let rho = f.cfg.fluidDensity
  f.setCoupledFaces(bodies, vel)
  divergenceMac(f.dims, h, f.u, f.v, f.w, f.rhs)
  let s = -h * h / dt
  var nonZero = false
  for c in 0 ..< f.dims.cellCount:
    if f.cellKind[c] == mg.cellFluid:
      f.rhs[c] = s * f.rhs[c]
      if f.rhs[c] != T(0): nonZero = true
    else:
      f.rhs[c] = T(0)
  if not nonZero:
    # zero right-hand side: the solution is p = 0 exactly (no stale warm start, S68-1)
    for c in 0 ..< f.p.len: f.p[c] = T(0)
  else:
    var op = CoupledOp[T](bodies: (if bodies.len > 0: cast[ptr UncheckedArray[BodyCoupling[T]]](addr bodies[0]) else: nil),
                          n: bodies.len, scale: rho / h, allClosed: allClosed)
    let res = cgSolveOp(f.dims, f.cellKind, f.rhs, f.p, f.cfg.cgTol, f.cfg.cgMaxIter, f.cg, op)
    f.stats.cgIters += res.iterations
    if res.iterations >= f.cfg.cgMaxIter: inc f.stats.cgMaxHits
  subtractGradientMac(f.dims, f.cellKind, h, dt, f.p, f.u, f.v, f.w)
  for b in 0 ..< bodies.len:
    if bodies[b].faces.len == 0: continue
    let jp = bodies[b].gatherWrench(f.p)
    let du = bodies[b].applyInvMass(jp)
    for q in 0 .. 5: vel[b][q] += dt * rho * du[q]
    if accumulate:
      for q in 0 .. 5: f.twoWayAcc[b][q] += rho * jp[q]
  f.setCoupledFaces(bodies, vel)

proc projectVelocityCoupled*[T: SomeFloat](f: var EulerianFluid[T]; dt: T; bodies: var openArray[BodyCoupling[T]];
                                           vel: var openArray[array[6, T]]) =
  ## Low-level, test-facing coupled projection on the current cellKind (Note 271 §2): prescribes the
  ## rigid velocities vel[b] = [v; omega] on the faces of bodies[b], solves the coupled pressure
  ## with cgSolveOp and updates both the fluid faces and vel. p is kinematic (P = rho_f p).
  if vel.len != bodies.len:
    raise newException(ValueError, "projectVelocityCoupled: vel and bodies must have the same length")
  f.buildFaceMasks()
  f.applyFixedFaces()
  var allClosed = true
  for b in 0 ..< bodies.len:
    if not faceSetLooksClosed(bodies[b]): allClosed = false
  f.projectCoupledCore(dt, bodies, vel, allClosed, false)
  f.syncAliases()

proc hasOpenCells*[T: SomeFloat](f: EulerianFluid[T]): bool =
  ## True when any side is ebOpen or any user cell is eckOpen (two-way coupling needs closed / periodic grids, D3).
  for s in 0 .. 5:
    if f.cfg.boundary[s] == ebOpen: return true
  for x in f.userCellKind:
    if x == mg.cellOpen: return true
  false

proc ensureTwoWayStorage*[T: SomeFloat](f: var EulerianFluid[T]) =
  ## Sizes the per-body and per-cell Slice 68 storage (allocates only when the registration count changes).
  let nc = f.dims.cellCount
  if f.solidOwner.len != nc:
    f.solidOwner.setLen(nc)
    for x in f.solidOwner.mitems: x = -1'i32
  let nb = f.twoWay.len
  if f.couplings.len != nb: f.couplings.setLen(nb)
  if f.twoWayAcc.len != nb: f.twoWayAcc.setLen(nb)
  if f.velScratch.len != nb: f.velScratch.setLen(nb)
  if f.preVel.len != nb: f.preVel.setLen(nb)
  if f.faceVel.len != nb: f.faceVel.setLen(nb)
  if f.prevKind.len != nc:
    f.prevKind.setLen(nc)
    f.prevOwner.setLen(nc)
    f.prevValid = false

proc storeRasterState*[T: SomeFloat](f: var EulerianFluid[T]) =
  ## Remembers this step's cells and owners for the next exchangeRasterMomentum.
  for c in 0 ..< f.cellKind.len:
    f.prevKind[c] = f.cellKind[c]
    f.prevOwner[c] = f.solidOwner[c]
  f.prevValid = true

proc buildTwoWayCouplings*[T: SomeFloat](f: var EulerianFluid[T]) =
  ## From cellKind / solidOwner and twoWay[b].com, rebuilds every registered body's face list, owned
  ## cell count, V_vox and exact closedness. Faces are listed in cell order, then axis, then -/+.
  ## invMass / invInertiaWorld are left to the caller. No allocation once the lists have grown.
  f.ensureTwoWayStorage()
  let d = f.dims
  let h = f.cfg.h
  let nbod = f.twoWay.len
  for b in 0 ..< nbod:
    f.couplings[b].clearFaces()
    f.couplings[b].area = h * h
    f.twoWay[b].cells = 0
    f.twoWay[b].closed = true
  let n = f.n3
  let ext = [T(n[0]) * h, T(n[1]) * h, T(n[2]) * h]
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        let c = d.cellIndex(i, j, k)
        let kind = f.cellKind[c]
        let own = f.solidOwner[c]
        if kind == mg.cellSolid and own >= 0:
          inc f.twoWay[own].cells
          for axis in 0 .. 2:
            for dir in [-1, 1]:
              var q = [i, j, k]
              q[axis] += dir
              if q[axis] < 0 or q[axis] >= n[axis]:
                if d.periodic[axis]: q[axis] = floorMod(q[axis], n[axis])
                else:
                  f.twoWay[own].closed = false
                  continue
              let nc = d.cellIndex(q[0], q[1], q[2])
              if f.cellKind[nc] != mg.cellFluid and f.solidOwner[nc] != own:
                f.twoWay[own].closed = false
        elif kind == mg.cellFluid:
          for axis in 0 .. 2:
            for dir in [-1, 1]:
              var q = [i, j, k]
              q[axis] += dir
              if q[axis] < 0 or q[axis] >= n[axis]:
                if d.periodic[axis]: q[axis] = floorMod(q[axis], n[axis])
                else: continue
              let nc = d.cellIndex(q[0], q[1], q[2])
              let o = f.solidOwner[nc]
              if o < 0 or f.cellKind[nc] != mg.cellSolid: continue
              let cc = f.cellCenter(i, j, k)
              var fc = [cc.x, cc.y, cc.z]
              fc[axis] += T(0.5) * T(dir) * h
              let com = f.twoWay[o].com
              var r = [fc[0] - com.x, fc[1] - com.y, fc[2] - com.z]
              for a in 0 .. 2:
                if d.periodic[a]: r[a] -= ext[a] * round(r[a] / ext[a])
              f.couplings[o].addFace(c, axis, dir, r)
  for b in 0 ..< nbod:
    f.twoWay[b].vVox = T(f.twoWay[b].cells) * h * h * h

proc applyFixedFacesTW[T](f: var EulerianFluid[T]) {.inline.} =
  ## Fixed faces plus the coupled faces at faceVel (the body velocity without the not yet
  ## pressure-corrected buoyancy impulse, so advection never sees the provisional U*).
  f.applyFixedFaces()
  for b in 0 ..< f.twoWay.len:
    for cf in f.couplings[b].faces:
      compArr(f, int(cf.axis))[f.faceIndexOf(cf)] = faceVelocity(cf, f.faceVel[b])
  f.syncAliases()

proc substepEulerianTwoWay[T](f: var EulerianFluid[T]; dt: T; gravity: Vec3[T]) =
  f.applyFixedFacesTW()
  f.advectVelocity(dt)
  f.advectScalar(f.density, dt, true)
  f.advectScalar(f.temperature, dt, false)
  f.applyFixedFacesTW()
  f.applyForces(dt, gravity, skipGravity = true)
  if f.cfg.nu > T(0):
    case f.cfg.viscosity
    of evExplicit: f.viscosityExplicit(dt)
    of evImplicit: f.stats.viscIters += f.viscosityImplicit(dt)
    of evNone: discard
  f.applyFixedFacesTW()
  var allClosed = true
  for b in 0 ..< f.twoWay.len:
    if not f.twoWay[b].closed: allClosed = false
  let nb = f.twoWay.len
  if f.velScratch.len != nb: f.velScratch.setLen(nb)
  for b in 0 ..< nb: f.velScratch[b] = f.twoWay[b].vel
  f.projectCoupledCore(dt, f.couplings.toOpenArray(0, nb - 1), f.velScratch.toOpenArray(0, nb - 1), allClosed, true)
  for b in 0 ..< nb:
    f.twoWay[b].vel = f.velScratch[b]
    f.faceVel[b] = f.velScratch[b]
  f.syncAliases()
  f.time += dt

proc stepEulerianTwoWaySolidsSet*[T: SomeFloat](f: var EulerianFluid[T]; dt: T; gravity: Vec3[T]) =
  ## Slice 68 step: cellKind / solidVel / solidOwner hold this step's solids and buildTwoWayCouplings
  ## (plus the caller's mass properties) ran. Advances the fluid by dt in CFL substeps, each ending with
  ## a coupled projection; twoWay[b].vel is updated in place and twoWay[b].force / torque receive the
  ## mean pressure wrench sum_s rho_f J p / nSub. Fluid gravity is skipped (hydrostatic splitting, D2).
  ## faceVel[b] (set by the caller; defaults to vel when unsized) is the velocity prescribed on the
  ## coupled faces during the first substep's advection, forces and viscosity.
  if f.freeSurface.enabled:
    f.fsDispatch(dt, gravity, 2)
    return
  f.ensureTwoWayStorage()
  f.stats.substeps = 0; f.stats.cgIters = 0; f.stats.viscIters = 0; f.stats.cgMaxHits = 0
  let nb = f.twoWay.len
  if f.twoWayAcc.len != nb: f.twoWayAcc.setLen(nb)
  for b in 0 ..< nb:
    for q in 0 .. 5: f.twoWayAcc[b][q] = T(0)
  f.buildFaceMasks()
  # CFL from the rasterised solid velocities (applyFixedFaces), before the provisional coupled-face
  # velocities, which carry the not yet pressure-corrected buoyancy impulse of very light bodies.
  f.applyFixedFaces()
  let vmax = max(f.maxFaceSpeed(), T(1e-12))
  f.applyFixedFacesTW()
  var dtLim = f.cfg.cflMax * f.cfg.h / vmax
  if f.cfg.viscosity == evExplicit and f.cfg.nu > T(0):
    dtLim = min(dtLim, T(0.9) * f.cfg.h * f.cfg.h / (T(6) * f.cfg.nu))
  let ratio = ceil(dt / dtLim)
  let nSub =
    if ratio <= T(1): 1
    elif ratio >= T(f.cfg.maxSubsteps) or ratio != ratio: f.cfg.maxSubsteps
    else: clamp(int(ratio), 1, f.cfg.maxSubsteps)
  let hs = dt / T(nSub)
  for _ in 0 ..< nSub:
    f.substepEulerianTwoWay(hs, gravity)
  let inv = T(1) / T(nSub)
  for b in 0 ..< nb:
    let a = f.twoWayAcc[b]
    f.twoWay[b].force = vec3(a[0] * inv, a[1] * inv, a[2] * inv)
    f.twoWay[b].torque = vec3(a[3] * inv, a[4] * inv, a[5] * inv)
  f.stats.substeps = nSub
  f.stats.maxSpeed = f.maxFaceSpeed()
  f.stats.maxDivergenceH = f.maxDivergenceH()

include ./eulerian_free_surface
