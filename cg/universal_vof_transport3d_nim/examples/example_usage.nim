## Offline example: move a liquid slab around a periodic one-dimensional strip in 3-D storage.
import vof_transport3d_lib

let g = VofGrid3D(nx: 8, ny: 1, nz: 1, periodic: [true, false, false])
var c = @[0.0, 0.5, 1.0, 1.0, 0.5, 0.0, 0.0, 0.0]
var u = newSeq[float64](9)
for x in u.mitems: x = 1.0
var v = newSeq[float64](16)
var w = newSeq[float64](16)
let solid = newSeq[uint8](8)
var ledger = 0.0
var scratch = initVofScratch3D[float64](g)
var none: seq[VofSweptFace[float64]] = @[]
for step in 1 .. 4:
  let report = transportVof3D(g, 0.125, 0.0625, u, v, w, solid, c, ledger, none, vsCompressive, scratch)
  doAssert report.status == vsOk
  echo step, ": ", c, " ledger=", ledger
