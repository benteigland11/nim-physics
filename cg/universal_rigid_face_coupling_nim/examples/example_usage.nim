## Example: a voxelised ball in a 16^3 grid. Uniform values exert no net force (closed surface);
## a linear field z gives the staircase buoyancy -(V + h * A_proj); the low-rank term acts on a field.
import std/strformat
import ../src/rigid_face_coupling_lib

let n = 16
let h = 1.0
let radius = 4.0
var kind = newSeq[uint8](n * n * n)
proc idx(i, j, k: int): int = i + n * (j + n * k)
let c0 = n.float / 2.0
var nvox = 0
for k in 0 ..< n:
  for j in 0 ..< n:
    for i in 0 ..< n:
      let x = i.float + 0.5 - c0
      let y = j.float + 0.5 - c0
      let z = k.float + 0.5 - c0
      if x*x + y*y + z*z <= radius*radius:
        kind[idx(i, j, k)] = 1
        inc nvox
var bc = BodyCoupling[float](area: h * h, invMass: 1.0 / nvox.float,
                             invInertiaWorld: [0.01, 0, 0, 0, 0.01, 0, 0, 0, 0.01])
for k in 0 ..< n:
  for j in 0 ..< n:
    for i in 0 ..< n:
      if kind[idx(i, j, k)] != 0: continue
      for axis in 0 .. 2:
        for dir in [-1, 1]:
          var q = [i, j, k]
          q[axis] += dir
          if q[0] < 0 or q[1] < 0 or q[2] < 0 or q[0] >= n or q[1] >= n or q[2] >= n: continue
          if kind[idx(q[0], q[1], q[2])] == 0: continue
          var fc = [i.float + 0.5 - c0, j.float + 0.5 - c0, k.float + 0.5 - c0]
          fc[axis] += 0.5 * dir.float
          bc.addFace(idx(i, j, k), axis, dir, fc)
var p = newSeq[float](n * n * n)
for k in 0 ..< n:
  for j in 0 ..< n:
    for i in 0 ..< n: p[idx(i, j, k)] = k.float + 0.5 - c0
let wr = bc.gatherWrench(p)
var y = newSeq[float](n * n * n)
bc.applyLowRank(p, 1.0, y)
var ysum = 0.0
for v in y: ysum += abs(v)
echo &"voxels={nvox} faces={bc.faces.len} |J1|={bc.closedSurfaceResidual():.2e}"
echo &"linear field: Fz={wr[2]:.3f} (voxel volume {nvox}), torque=({wr[3]:.1e}, {wr[4]:.1e}, {wr[5]:.1e})"
echo &"low-rank term: sum |y| = {ysum:.4f}"
