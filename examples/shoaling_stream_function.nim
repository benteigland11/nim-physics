## Example: Shoaling of a Fourier stream-function wave (Fenton 1988).
## A wave of period T = 8 s and height H = 1 m travels from deep water (d = 50 m)
## into shallow water (d = 10, 4, 2 m). Prints L/d, phase speed, crest/trough
## asymmetry and solver status at each depth.
import std/[math, strutils]
import nim_physics

let T = 8.0
let H = 1.0
echo "Stream-function shoaling: T = ", T, " s, H = ", H, " m"
echo "  depth(m)   L(m)     L/d      c(m/s)   crest(m)  trough(m)  crest/H   N   status"
var ok = true
for d in [50.0, 10.0, 4.0, 2.0]:
  let (w, st) = solveStreamFunction[float64](H, d, T, sfiPeriod)
  let crest = sfEta(w, 0.0, 0.0) - d
  let trough = sfEta(w, 0.5 * w.wavelength, 0.0) - d
  echo "  ", formatFloat(d, ffDecimal, 1).align(8),
       formatFloat(w.wavelength, ffDecimal, 3).align(9),
       formatFloat(w.wavelength / d, ffDecimal, 3).align(9),
       formatFloat(w.c, ffDecimal, 4).align(10),
       formatFloat(crest, ffDecimal, 4).align(10),
       formatFloat(trough, ffDecimal, 4).align(11),
       formatFloat(crest / H, ffDecimal, 4).align(9),
       ($w.n).align(4), "   ", st
  if st != sfOk or not (w.c.classify notin {fcNan, fcInf, fcNegInf}):
    ok = false
  if not (crest > 0.5 * H and trough < 0.0 and crest - trough > 0.99 * H):
    ok = false
if not ok:
  echo "shoaling_stream_function: unexpected result"
  quit(1)
echo "shoaling_stream_function: OK"
