# Cycle 246: raschii FentonWave at L/d = 50, H/d = 0.3, N = 32/48/64 (cE = 0, d = 1, g = 9.81)
from raschii import FentonWave
for N in (32, 48, 64):
    try:
        w = FentonWave(height=0.3, depth=1.0, length=50.0, N=N, g=9.81)
        v = w.velocity([50.0/4],[0.75])[0]
        print(f"RASCHII_LD50 N={N} c={w.c:.12f} u_q={v[0]:.12f} w_q={v[1]:.12f}")
    except Exception as ex:
        print(f"RASCHII_LD50 N={N} FAILED {ex}")
