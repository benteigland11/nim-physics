## Cycle 246 probe: L/d = 50 resolution + auto-M sweep, reusing the Cycle 245 solver (lib part only).
include cycle245_lib
import std/[math, monotimes, times, strformat]

proc autoM(hd, ld: float): int = clamp(int(ceil(hd*ld/4.0)), 1, 16)

proc solveAuto(p: Prob; m0: int): (Sol, int) =
  var m = m0
  while m <= 64:
    let s = solve(p, m)
    if s.ok: return (s, m)
    m *= 2
  (solve(p, 64), 64)

let g = 9.81
# --- L/d = 50, H/d = 0.3: N and M convergence
for (n, m) in [(32, 4), (32, 8), (48, 8), (64, 8)]:
  let p = Prob(n: n, deep: false, hOverD: 0.3, specVal: 0.3/50.0, spec: spLength, cur: cuEuler, curVal: 0.0)
  let t0 = getMonoTime()
  let s = solve(p, m)
  let dt = (getMonoTime()-t0).inMilliseconds
  let z = s.z; let k = z[0]; let sc = sqrt(g/k)
  let (u2, v2) = earthVel(p, z, 0.25*2*PI, k*(-0.25))
  echo &"LD50 N={n} M={m} ok={s.ok} iters={s.iters} ms={dt} resid={s.resid:.2e} c={z[3]*sc:.12f} u_q={u2*sc:.12f} w_q={v2*sc:.12f} BN={z[n+9+n]:.2e}"
# --- auto-M sweep: kd from 0.1..6, H/Hmax (Miche 0.142 tanh kd * L) 0.1..0.9, N = 24 (deep-ish kd use N=16)
var fails = 0
var total = 0
var maxIt = 0
var worst = ""
for ld in [1.5, 3.0, 6.0, 10.0, 20.0, 31.0, 50.0, 63.0]:
  let kd = 2.0*PI/ld
  for frac in [0.1, 0.3, 0.5, 0.7, 0.8, 0.9]:
    # Miche limit H/L = 0.142 tanh(kd) -> H/d = 0.142 tanh(kd) * L/d ; also cap physical H/d <= 0.78 (solitary-wave limit ~0.83)
    let hdMax = min(0.142*tanh(kd)*ld, 0.78)
    let hd = frac*hdMax
    let n = (if ld <= 3.0: 16 elif ld <= 20.0: 24 else: 32)
    let p = Prob(n: n, deep: false, hOverD: hd, specVal: hd/ld, spec: spLength, cur: cuEuler, curVal: 0.0)
    let m0 = autoM(hd, ld)
    let t0 = getMonoTime()
    let (s, mUsed) = solveAuto(p, m0)
    let dt = (getMonoTime()-t0).inMilliseconds
    inc total
    let bnRel = abs(s.z[n+9+n])/max(abs(s.z[n+10]), 1e-300)
    let ok = s.ok and s.resid < 1e-10
    if not ok: inc fails
    if s.iters > maxIt: maxIt = s.iters; worst = &"L/d={ld} H/d={hd:.3f}"
    echo &"SWEEP L/d={ld:5.1f} kd={kd:.3f} frac={frac:.1f} H/d={hd:.4f} N={n} M0={m0} Mused={mUsed} ok={ok} iters={s.iters} ms={dt} resid={s.resid:.1e} |BN/B1|={bnRel:.1e}"
echo &"SWEEP_SUMMARY total={total} fails={fails} maxIters={maxIt} at {worst}"
