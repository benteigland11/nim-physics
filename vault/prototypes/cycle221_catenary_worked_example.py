import math
from math import sqrt, asinh, acosh, sinh, cosh
def bis(f, lo, hi):
    flo = f(lo)
    for _ in range(300):
        m = 0.5*(lo+hi); fm = f(m)
        if (fm > 0) == (flo > 0): lo, flo = m, fm
        else: hi = m
    return 0.5*(lo+hi)

# Worked example: studless chain, depth h = 100 m, unstretched length L = 400 m,
# submerged weight w = 1500 N/m, EA = 1.0e9 N, anchor on seabed, fairlead at the water surface? use fairlead height h above seabed.
h = 100.0; L = 400.0; w = 1500.0; EA = 1.0e9
print("== Worked example: h=%g m, L=%g m, w=%g N/m, EA=%g N ==" % (h, L, w, EA))
def ls_of(TH, EA):
    return bis(lambda s: TH/w*(sqrt(1+(w*s/TH)**2)-1) + w*s*s/(2*EA) - h, 0.0, 1e5)
def X_of(TH, EA):
    ls = ls_of(TH, EA)
    LB = L - ls
    return LB*(1+TH/EA) + TH/w*asinh(w*ls/TH) + TH*ls/EA, ls, LB

print(" X(m)   | elastic: TH(N)  ls(m)  LB(m)  Tz(N)  T_fairlead(N)  x_sus(m) | inelastic: TH  ls  X check")
for X in [310.0, 330.0, 350.0, 370.0, 385.0, 395.0]:
    TH = bis(lambda t: X_of(t, EA)[0] - X, 1.0, 1e12)
    _, ls, LB = X_of(TH, EA)
    Tz = w*ls
    Tf = sqrt(TH*TH + Tz*Tz)
    xsus = TH/w*asinh(w*ls/TH) + TH*ls/EA
    THi = bis(lambda t: X_of(t, 1e30)[0] - X, 1.0, 1e12)
    lsi = ls_of(THi, 1e30)
    print(" %6.1f | %14.2f %7.3f %7.3f %10.1f %12.1f %8.3f | %12.2f %7.3f" % (X, TH, ls, LB, Tz, Tf, xsus, THi, lsi))

# profile for X = 350 elastic
X = 350.0
TH = bis(lambda t: X_of(t, EA)[0] - X, 1.0, 1e12)
_, ls, LB = X_of(TH, EA)
print("\nProfile at X=350 m: TH=%.3f N, ls=%.4f m, LB=%.4f m" % (TH, ls, LB))
print(" s(m)    x(m)     z_above_seabed(m)   T(s)(N)")
for frac in [0, 0.25, 0.5, 0.75, 1.0]:
    s = frac*L
    if s <= LB:
        x = s*(1+TH/EA); z = 0.0
        T = TH  # frictionless laid
    else:
        ss = s - LB
        x = LB*(1+TH/EA) + TH/w*asinh(w*ss/TH) + TH*ss/EA
        z = TH/w*(sqrt(1+(w*ss/TH)**2)-1) + w*ss*ss/(2*EA)
        T = sqrt(TH*TH + (w*ss)**2)
    print(" %6.1f %8.3f %10.4f %14.2f" % (s, x, z, T))
# touchdown point and slope at fairlead
print(" touchdown x = %.4f m; fairlead angle from horizontal = %.3f deg" % (LB*(1+TH/EA), math.degrees(math.atan(w*ls/TH))))
# restoring stiffness elastic by FD
d = TH*1e-5
Xp = X_of(TH+d, EA)[0]; Xm = X_of(TH-d, EA)[0]
print(" elastic restoring dTH/dX at X=350: %.3f N/m" % (2*d/(Xp-Xm)))
Ci = w/(acosh(1+w*h/TH) - 2/sqrt(1+2*TH/(w*h)))
print(" inelastic MIT-derived C11 at same TH: %.3f N/m" % Ci)

# suspended free-hanging worked example used by the Nim prototype
print("\n== Suspended worked example (prototype): span 120 m, rise 15 m, L 150 m, w 500 N/m, EA 1e8 N ==")
