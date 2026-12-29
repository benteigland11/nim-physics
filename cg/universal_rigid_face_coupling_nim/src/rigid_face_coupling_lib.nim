## Rigid Face Coupling: the low-rank Jacobian between one rigid body and a list of grid faces.
##
## A rigid body touching a staggered (MAC) grid through axis-aligned faces exchanges momentum with
## the cell-centred unknowns next to those faces (for example a pressure field). Each face stores
##   cell  - index of the unknown on the far side of the face (the cell outside the body),
##   axis  - 0, 1 or 2, the face normal axis,
##   sign  - +1 or -1, so that d = sign * e_axis points from that cell into the body,
##   r     - face centre minus the body's centre of mass.
## With face area A the Jacobian column of face f is J_f = A * [d; r x d] (force and torque per unit
## value). The procs here apply J, J^T and the symmetric positive semi-definite low-rank term
## J^T M^-1 J matrix-free, where M^-1 = diag(invMass * I3, invInertiaWorld).
##   gatherWrench(bc, p)          = J p                (net force and torque)
##   scatterJT(bc, u, s, y)      y += s * J^T u          (u = [v; omega])
##   applyLowRank(bc, p, s, y)   y += s * J^T M^-1 J p
##   closedSurfaceResidual(bc)   = sum |J 1|           (0 for a closed face set)
## Generic over T: SomeFloat. Sums run in face-list order, so results are deterministic. Nothing
## here allocates except growing the face list (reuse it with clearFaces).

type
  CouplingFace*[T: SomeFloat] = object
    cell*: int32          ## unknown on the outer side of the face
    axis*: int8           ## face normal axis (0 = x, 1 = y, 2 = z)
    sign*: int8           ## +1 / -1: d = sign * e_axis points from the cell into the body
    r*: array[3, T]       ## face centre minus centre of mass

  BodyCoupling*[T: SomeFloat] = object
    faces*: seq[CouplingFace[T]]
    invMass*: T
    invInertiaWorld*: array[9, T]   ## row-major 3x3 world inverse inertia
    area*: T                        ## area of every face

func faceRow*[T: SomeFloat](f: CouplingFace[T]): array[6, T] {.inline.} =
  ## Unit-area Jacobian row [d; r x d] of one face.
  let s = T(f.sign)
  case f.axis
  of 0: [s, T(0), T(0), T(0), s * f.r[2], -s * f.r[1]]
  of 1: [T(0), s, T(0), -s * f.r[2], T(0), s * f.r[0]]
  else: [T(0), T(0), s, s * f.r[1], -s * f.r[0], T(0)]

func faceVelocity*[T: SomeFloat](f: CouplingFace[T]; vel: array[6, T]): T {.inline.} =
  ## Component along +axis of the rigid velocity v + omega x r at the face centre (vel = [v; omega]).
  case f.axis
  of 0: vel[0] + (vel[4] * f.r[2] - vel[5] * f.r[1])
  of 1: vel[1] + (vel[5] * f.r[0] - vel[3] * f.r[2])
  else: vel[2] + (vel[3] * f.r[1] - vel[4] * f.r[0])

proc clearFaces*[T: SomeFloat](bc: var BodyCoupling[T]) {.inline.} =
  ## Empties the face list, keeping its capacity.
  bc.faces.setLen(0)

proc addFace*[T: SomeFloat](bc: var BodyCoupling[T]; cell: int; axis, sign: int; r: array[3, T]) {.inline.} =
  bc.faces.add CouplingFace[T](cell: int32(cell), axis: int8(axis), sign: int8(sign), r: r)

func gatherWrench*[T: SomeFloat](bc: BodyCoupling[T]; p: openArray[T]): array[6, T] =
  ## J p: net force (0..2) and torque about the centre of mass (3..5) of the values p[cell].
  for f in bc.faces:
    let row = faceRow(f)
    let pc = p[f.cell] * bc.area
    for q in 0 .. 5: result[q] += pc * row[q]

func applyInvMass*[T: SomeFloat](bc: BodyCoupling[T]; wrench: array[6, T]): array[6, T] {.inline.} =
  ## M^-1 [F; tau] = [invMass * F; invInertiaWorld * tau].
  let m = bc.invInertiaWorld
  [bc.invMass * wrench[0], bc.invMass * wrench[1], bc.invMass * wrench[2],
   m[0] * wrench[3] + m[1] * wrench[4] + m[2] * wrench[5],
   m[3] * wrench[3] + m[4] * wrench[4] + m[5] * wrench[5],
   m[6] * wrench[3] + m[7] * wrench[4] + m[8] * wrench[5]]

proc scatterJT*[T: SomeFloat](bc: BodyCoupling[T]; u: array[6, T]; scale: T; y: var openArray[T]) =
  ## y[cell] += scale * area * ([d; r x d] . u) for every face.
  let s = scale * bc.area
  for f in bc.faces:
    let row = faceRow(f)
    var acc = T(0)
    for q in 0 .. 5: acc += row[q] * u[q]
    y[f.cell] += s * acc

proc applyLowRank*[T: SomeFloat](bc: BodyCoupling[T]; p: openArray[T]; scale: T; y: var openArray[T]) =
  ## y += scale * J^T M^-1 J p (symmetric positive semi-definite, rank <= 6).
  if bc.faces.len == 0: return
  let u = bc.applyInvMass(bc.gatherWrench(p))
  bc.scatterJT(u, scale, y)

func closedSurfaceResidual*[T: SomeFloat](bc: BodyCoupling[T]): T =
  ## sum_k |(J 1)_k|: zero (up to rounding in the torque part) when the faces enclose the body,
  ## so a uniform value exerts no net force or torque.
  var acc: array[6, T]
  for f in bc.faces:
    let row = faceRow(f)
    for q in 0 .. 5: acc[q] += row[q]
  for q in 0 .. 5: result += abs(acc[q] * bc.area)
