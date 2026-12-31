# Slice 79 probe (Note 314): max ULP error of dumped float64 results vs mpmath at 200 bits.
import sys, struct, math, collections, mpmath
mpmath.mp.prec = 200
def h2d(h): return struct.unpack('>d', bytes.fromhex(h.rjust(16,'0')))[0]
F = {'sin': mpmath.sin, 'cos': mpmath.cos, 'tan': mpmath.tan, 'exp': mpmath.exp, 'log': mpmath.log,
     'pow': lambda x: mpmath.power(x, mpmath.mpf(1.7)), 'atan': mpmath.atan, 'atan2': lambda x: mpmath.atan2(x, mpmath.mpf(1.3)),
     'tanh': mpmath.tanh, 'sinh': mpmath.sinh, 'cosh': mpmath.cosh, 'acos': mpmath.acos, 'erf': mpmath.erf,
     'cbrt': lambda x: mpmath.sign(x) * mpmath.cbrt(abs(x)), 'hypot': lambda x: mpmath.hypot(x, mpmath.mpf(3.7)), 'log10': mpmath.log10}
worst = collections.defaultdict(float); cr = collections.Counter(); n = collections.Counter()
for line in open(sys.argv[1]):
    name, hx, hy = line.split()
    x, y = h2d(hx), h2d(hy)
    ref = F[name](mpmath.mpf(x))
    if ref == 0: continue
    ulp = math.ulp(float(ref))
    err = abs(mpmath.mpf(y) - ref) / ulp
    worst[name] = max(worst[name], float(err)); n[name] += 1
    if y == float(ref): cr[name] += 1
for k in F:
    if n[k]: print(f"{k:6} maxULP={worst[k]:.3f} correctlyRounded={cr[k]}/{n[k]}")
