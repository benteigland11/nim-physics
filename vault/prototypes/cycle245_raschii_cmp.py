# Cycle 245: raschii 2.0.0 (Apache-2.0) FentonWave reference values for the Nim prototype (cE = 0 convention, d = 1, g = 9.81)
import math
from raschii import FentonWave
g = 9.81
for hd, ld, N in [(0.2,2.0,12),(0.3,6.0,24),(0.4,10.0,24),(0.548,10.0,24),(0.548,20.0,24),(0.548,31.0,24),(0.548,31.0,32),(0.3,50.0,32)]:
    try:
        w = FentonWave(height=hd, depth=1.0, length=ld, N=N, g=g)
        e = w.surface_elevation([0.0, ld/2])
        v1 = w.velocity([0.0],[0.5])[0]
        v2 = w.velocity([ld/4],[0.75])[0]
        print(f"RASCHII hd={hd} ld={ld} N={N} c={w.c:.12f} crest={e[0]-1:.12f} trough={e[1]-1:.12f} u_mid={v1[0]:.12f} u_q={v2[0]:.12f} w_q={v2[1]:.12f}")
    except Exception as ex:
        print(f"RASCHII hd={hd} ld={ld} N={N} FAILED {ex}")
