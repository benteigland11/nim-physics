# Cycle 244 probe: raschii 2.0.0 (Apache-2.0) FentonWave vs Fenton (1988) Table 3 (Cokelet 1977 Table A0 entry 6)
import math, raschii
from raschii import FentonWave
g = 9.81
L = 1.0; k = 2*math.pi/L
H = 0.09762055*L
for N in (10, 20):
    w = FentonWave(height=H, depth=50.0*L, length=L, N=N, g=g)
    c_nd = w.c*math.sqrt(k/g)
    T_nd = (L/w.c)*math.sqrt(g*k)
    eta = w.surface_elevation([0.0, L/2])
    print(f"deep N={N}: kH={k*H:.6f} c*sqrt(k/g)={c_nd:.6f} (Fenton88 1.048133) tau*sqrt(gk)={T_nd:.6f} (5.994646) k*eta_crest={k*(eta[0]-50.0*L):.4f} (.3611) k*eta_trough={k*(eta[1]-50.0*L):.4f} (-.2523)")
# Shallow, long: Le Mehaute et al. (1968) fig 9 style H/d=0.548, lambda/d ~ 31 (length-specified surrogate)
d = 1.0
for Ld in (10.0, 20.0, 31.0):
    for N in (20, 30):
        try:
            w = FentonWave(height=0.548*d, depth=d, length=Ld*d, N=N, g=g)
            eta = w.surface_elevation([0.0, Ld*d/2])
            print(f"shallow L/d={Ld} N={N}: c/sqrt(gd)={w.c/math.sqrt(g*d):.6f} T*sqrt(g/d)={Ld/(w.c/math.sqrt(g*d)):.4f} crest-d={eta[0]-d:.5f} trough-d={eta[1]-d:.5f}")
        except Exception as e:
            print(f"shallow L/d={Ld} N={N}: FAILED {type(e).__name__}: {e}")
