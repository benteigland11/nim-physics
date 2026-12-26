import math
from math import sinh, cosh, asinh, acosh, sqrt, log

def bisect(f, lo, hi, it=200):
    flo = f(lo)
    for _ in range(it):
        mid = 0.5*(lo+hi)
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return 0.5*(lo+hi)

# ---------- 1. MIT OCW worked examples (inelastic) ----------
w, h = 828.0, 25.0
Tmax = 1510e3
lmin = h*sqrt(2*Tmax/(w*h) - 1)
TH = Tmax - w*h
Tz = w*lmin
x = TH/w*asinh(w*lmin/TH)
print("MIT ex1: lmin=%.4f TH=%.1f Tz=%.1f x=%.4f" % (lmin, TH, Tz, x))
# check lmin identity vs h*sqrt(1+2TH/(wh))
print("  lmin alt = %.6f" % (h*sqrt(1+2*TH/(w*h))))
# second example: x=270 -> TH
xx = 270.0
f = lambda TH: TH/w*(cosh(w*xx/TH) - 1) - h
TH2 = bisect(f, 1e3, 1e8)
T2 = TH2 + w*h
lmin2 = h*sqrt(2*T2/(w*h) - 1)
print("MIT ex2: TH=%.1f T=%.1f lmin=%.4f Tz=%.1f" % (TH2, T2, lmin2, w*lmin2))

# ---------- 2. MAP++ / OrcaFlex elastic suspended closed forms vs RK4 integration of the exact ODE ----------
def rk4_elastic(H, Va, w, EA, L, n=200000):
    # state (x,z) vs unstretched s; dx/ds = H/T + H/EA ; dz/ds = V/T + V/EA ; V = Va + w s ; T = sqrt(H^2+V^2)
    def d(s):
        V = Va + w*s
        T = sqrt(H*H + V*V)
        return (H/T + H/EA, V/T + V/EA)
    x = z = 0.0
    ds = L/n
    s = 0.0
    for i in range(n):
        k1 = d(s); k2 = d(s+ds/2); k3 = k2; k4 = d(s+ds)
        x += ds/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0])
        z += ds/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
        s += ds
    return x, z

def closed_free(H, Va, w, EA, s):
    a = lambda u: asinh(u)
    x = H/w*(a((Va+w*s)/H) - a(Va/H)) + H*s/EA
    z = H/w*(sqrt(1+((Va+w*s)/H)**2) - sqrt(1+(Va/H)**2)) + (Va*s + w*s*s/2)/EA
    return x, z

cases = [
  # H, Va, w, EA, L
  (1.4893e6, 0.0, 828.0, 1.0e9, 300.929),
  (2.0e5, -3.0e4, 828.0, 5.0e7, 400.0),
  (5.0e4, 2.0e4, 500.0, 1.0e7, 150.0),
  (1.0e3, 0.0, 100.0, 1.0e30, 50.0),
]
print("\nElastic suspended closed form vs RK4 ODE integration:")
for (H, Va, w_, EA, L) in cases:
    xc, zc = closed_free(H, Va, w_, EA, L)
    xn, zn = rk4_elastic(H, Va, w_, EA, L)
    print("  H=%.3g Va=%.3g w=%.0f EA=%.3g L=%.1f: closed (%.6f, %.6f) rk4 (%.6f, %.6f) diff (%.2e, %.2e)" % (H, Va, w_, EA, L, xc, zc, xn, zn, xc-xn, zc-zn))

# OrcaFlex tangent form equivalence
def orca(H, tb, w, EA, l):
    tt = tb + w*l/H
    xt = l*((1/(tt-tb))*log((tt+sqrt(1+tt*tt))/(tb+sqrt(1+tb*tb))) + H/EA)
    zt = l*((sqrt(1+tt*tt)-sqrt(1+tb*tb))/(tt-tb) + H/EA*(tb+tt)/2)
    return xt, zt
print("\nOrcaFlex tangent form vs MAP++ form:")
for (H, Va, w_, EA, L) in cases:
    a1 = closed_free(H, Va, w_, EA, L); a2 = orca(H, Va/H, w_, EA, L)
    print("  diff (%.2e, %.2e)" % (a1[0]-a2[0], a1[1]-a2[1]))

# ---------- 3. MIT elastic relations ----------
print("\nMIT elastic TH & lmin checks (touchdown, Va=0):")
for (T, w_, h_, EA) in [(1510e3, 828.0, 25.0, 1e9), (1510e3, 828.0, 25.0, 1e8), (1510e3, 828.0, 25.0, 1e12), (3e5, 500.0, 60.0, 2e7)]:
    TH_mit = EA*sqrt((T/EA+1)**2 - 2*w_*h_/EA) - EA
    lmin_mit = sqrt(T*T - TH_mit*TH_mit)/w_
    # independent: given TH, suspended length from vertical equilibrium Tz = w*lmin, T = sqrt(TH^2+Tz^2)
    # height from closed form with Va=0: h = TH/w*(sqrt(1+(w l/TH)^2)-1) + w l^2/(2 EA)
    def h_of(lm, TH):
        return TH/w_*(sqrt(1+(w_*lm/TH)**2)-1) + w_*lm*lm/(2*EA)
    # solve TH such that with lmin = sqrt(T^2-TH^2)/w the height equals h_
    def g(TH):
        lm = sqrt(T*T-TH*TH)/w_
        return h_of(lm, TH) - h_
    TH_num = bisect(g, 1.0, T*(1-1e-15))
    lm_num = sqrt(T*T-TH_num*TH_num)/w_
    xs, zs = closed_free(TH_mit, 0.0, w_, EA, lmin_mit)
    x_mit = TH_mit/w_*asinh(w_*lmin_mit/TH_mit) + TH_mit*lmin_mit/EA
    print("  T=%.4g EA=%.3g h=%.0f: TH_mit=%.3f TH_num=%.3f | lmin_mit=%.5f lmin_num=%.5f | z(lmin)=%.6f | x_closed=%.5f x_mit=%.5f" % (T, EA, h_, TH_mit, TH_num, lmin_mit, lm_num, zs, xs, x_mit))

# ---------- 4. Seabed touchdown, frictionless laid part (MAP++) ----------
def map_bottom(H, w, EA, L, LB, CB=0.0, x0=0.0):
    V = w*(L-LB)
    lam = (LB - H/(CB*w)) if x0 > 0 else 0.0
    fr = CB*w/(2*EA)*(x0*lam - LB*LB) if CB > 0 else 0.0
    l = LB + H/w*log(V/H + sqrt(1+(V/H)**2)) + H*L/EA + fr
    hh = H/w*(sqrt(1+(V/H)**2)-1) + V*V/(2*EA*w)
    return l, hh, V
print("\nSeabed touchdown (frictionless): MAP++ vs MIT load-excursion")
w_, h_, EA, Ltot = 828.0, 25.0, 1.0e9, 600.0
for TH in [5e4, 2e5, 1.4893e6]:
    # suspended length from height equation: solve h(l_s) = h
    ls = bisect(lambda s: TH/w_*(sqrt(1+(w_*s/TH)**2)-1) + w_*s*s/(2*EA) - h_, 0.0, Ltot)
    LB = Ltot - ls
    lmap, hmap, V = map_bottom(TH, w_, EA, Ltot, LB)
    # MIT inelastic excursion
    X_inel = Ltot - h_*sqrt(1+2*TH/(w_*h_)) + TH/w_*acosh(1+w_*h_/TH)
    # elastic excursion derived: laid part stretched by (1+TH/EA)
    xs = TH/w_*asinh(w_*ls/TH) + TH*ls/EA
    X_el = LB*(1+TH/EA) + xs
    print("  TH=%.4g: ls=%.4f LB=%.4f | MAP++ l=%.5f h=%.6f | X_elastic=%.5f X_MIT_inelastic=%.5f | Tz=%.1f V_map=%.1f" % (TH, ls, LB, lmap, hmap, X_el, X_inel, w_*ls, V))

# inelastic limit of MAP++ bottom vs MIT
EA_big = 1e30
for TH in [5e4, 2e5, 1.4893e6]:
    ls = h_*sqrt(1+2*TH/(w_*h_))
    LB = Ltot - ls
    lmap, hmap, V = map_bottom(TH, w_, EA_big, Ltot, LB)
    X_inel = Ltot - h_*sqrt(1+2*TH/(w_*h_)) + TH/w_*acosh(1+w_*h_/TH)
    print("  inelastic TH=%.4g: MAP l=%.6f MIT X=%.6f  h=%.6f" % (TH, lmap, X_inel, hmap))

# restoring coefficient check (inelastic): dTH/dX
print("\nRestoring coefficient MIT vs finite difference:")
for TH in [5e4, 2e5, 1.4893e6]:
    Xf = lambda TH: Ltot - h_*sqrt(1+2*TH/(w_*h_)) + TH/w_*acosh(1+w_*h_/TH)
    d = 1.0
    fd = (2*d)/(Xf(TH+d)-Xf(TH-d))
    mit = w_/( 1/sqrt(1+2*TH/(w_*h_)) * (-2/(1+2*TH/(w_*h_))) + acosh(1+w_*h_/TH) )  # placeholder, recompute below
    # derivative of X wrt TH: d/dTH [ -h sqrt(1+2TH/wh) ] = -h * (1/wh) / sqrt(...) = -1/(w sqrt(1+2TH/wh))
    # d/dTH [TH/w acosh(1+wh/TH)] : numeric
    C = w_*( -2/(1+2*TH/(w_*h_)) / sqrt(1+2*TH/(w_*h_)) + acosh(1+w_*h_/TH) )**-1
    print("  TH=%.4g: FD dTH/dX=%.4f N/m, MIT formula=%.4f N/m" % (TH, fd, C))
