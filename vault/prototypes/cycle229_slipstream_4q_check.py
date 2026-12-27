#!/usr/bin/env python3
"""Cycle 229 (Slice 58 Slot 1): singularity-free four-quadrant rudder slipstream inflow.
Unified actuator-disk formulation checked against MMG Q1 (Yoshimura 2005 Table 2) and the
bollard limits of Delefortrie, Van Hoydonck & Eloot (2021), with B4-70 four-quadrant thrust
from Smogeli (2006) Table A.3."""
import math
import numpy as np

# Smogeli (2006) Table A.3, Wageningen B4-70: k, AT, BT, AQ, BQ
TAB = """0 2.5350E-02 0.0000E-00 2.4645E-03 0.0000E-00
1 1.7820E-01 -7.4777E-01 2.6718E-02 -1.1081E-01
2 1.4674E-02 -1.3822E-02 1.6056E-03 1.5909E-04
3 2.8054E-02 1.0077E-01 6.5822E-03 1.6455E-02
4 -1.6328E-02 -1.1318E-02 -2.2497E-03 -2.0601E-03
5 -5.3041E-02 4.7186E-02 -7.8062E-03 8.5343E-03
6 6.0605E-04 1.0666E-02 2.4126E-04 8.7856E-04
7 3.6823E-02 -9.0239E-03 6.1475E-03 -3.1327E-03
8 -2.5429E-03 -7.8452E-03 -1.6065E-03 -9.6650E-04
9 -1.7680E-02 2.3941E-02 -3.3291E-03 4.3190E-03
10 2.7331E-03 8.0787E-03 1.2311E-03 1.2453E-03
11 2.1436E-02 -1.4942E-04 3.1123E-03 9.5986E-05
12 -2.4782E-03 -3.1925E-03 -1.2559E-03 -7.9986E-04
13 1.2317E-03 9.2620E-03 1.3948E-03 1.5073E-03
14 5.0980E-03 1.5527E-03 8.8397E-04 2.4595E-04
15 7.8076E-03 -6.5683E-03 5.0358E-05 -1.6918E-03
16 -3.7816E-03 -6.1655E-04 -7.9990E-04 5.1603E-04
17 3.5353E-03 5.1033E-03 1.3345E-03 1.1504E-03
18 5.3014E-03 -6.0263E-04 1.1928E-03 -4.7976E-04
19 2.1940E-03 -8.2244E-03 -1.3556E-04 -1.4566E-03
20 -2.8306E-03 -6.3789E-04 -7.0825E-04 2.3280E-04"""
CO = [tuple(float(x) for x in ln.split()[1:]) for ln in TAB.splitlines()]

def ct_cq(beta):
    ct = sum(c[0]*math.cos(k*beta) + c[1]*math.sin(k*beta) for k, c in enumerate(CO))
    cq = sum(c[2]*math.cos(k*beta) + c[3]*math.sin(k*beta) for k, c in enumerate(CO))
    return ct, cq

def b470(Va, n, D, rho):
    """Four-quadrant thrust & torque. beta = atan2(Va, 0.7 pi n D)."""
    Om = 0.7*math.pi*n*D
    beta = math.atan2(Va, Om)
    ct, cq = ct_cq(beta)
    q = 0.5*rho*(Va*Va + Om*Om)
    T = ct * q * math.pi/4*D*D
    Q = cq * q * math.pi/4*D**3
    return T, Q, beta, ct

def KT_KQ(Va, n, D, rho):
    T, Q, beta, ct = b470(Va, n, D, rho)
    if n == 0: return float('nan'), float('nan')
    return T/(rho*n*abs(n)*D**4), Q/(rho*n*abs(n)*D**5)

rho = 1025.0
D = 4.0   # Smogeli Table A.1 example propeller
print("== 0. B4-70 check: KT, KQ at J=0 and reverse bollard, bollard pull at n=2.05 rps")
for (Va, n, lab) in [(0.0, 1.0, "ahead bollard"), (0.0, -1.0, "reverse bollard")]:
    kt, kq = KT_KQ(Va, n, D, rho)
    print(f"   {lab}: KT={kt:.4f} KQ={kq:.5f}")
T, Q, _, _ = b470(0.0, 2.05, D, rho)
print(f"   bollard pull n=2.05: T={T/1e3:.1f} kN, Q={Q/1e3:.1f} kNm")
for J in [0.2, 0.4, 0.6, 0.8, 1.0]:
    kt, kq = KT_KQ(J*1.0*D, 1.0, D, rho)
    print(f"   J={J}: KT={kt:.4f} KQ={kq:.5f}")
print(f"   locked shaft n=0, Va=1: CT(beta=pi/2)={ct_cq(math.pi/2)[0]:.5f}, Va=-1: CT(-pi/2)={ct_cq(-math.pi/2)[0]:.5f}")

# Yoshimura 2005 Table 2 slipstream coefficients (MMG example)
eps, kappa, eta = 1.137, 0.551, 0.914
w = 0.39  # 1-w = 0.61

def sms(uRP, uR0, eta):
    P = eta*uRP*abs(uRP) + (1-eta)*uR0*abs(uR0)
    return math.copysign(math.sqrt(abs(P)), P) if P != 0 else 0.0

def uR_unified(Va, n, T, D, rho, km, eta, uR0, eps=1.0):
    """Branch on shaft direction: n >= 0 -> ahead-jet branch (rudder downstream),
    n < 0 -> astern-jet branch (rudder upstream)."""
    q = 8.0*T/(rho*math.pi*D*D)
    if n >= 0.0:
        rad = Va*Va + q
        s = (math.sqrt(rad) - abs(Va)) if rad >= 0.0 else -abs(Va)
        uRP = uR0 + km*s
    else:
        s = math.sqrt(Va*Va + abs(q)) - abs(Va)
        uRP = uR0 - (1.0-km)*s
    return eps*sms(uRP, uR0, eta), uRP

def mmg_orig(u, n, D, rho, KT):
    Va = (1-w)*u
    J = Va/(n*D)
    arg = 1 + 8*KT/(math.pi*J*J)
    if arg < 0: return float('nan')
    return eps*Va*math.sqrt(eta*(1+kappa*(math.sqrt(arg)-1))**2 + (1-eta))

print("== A. Q1: unified vs MMG formula, B4-70 D=4 m, n=2.05 rps, 1-w=0.61 (wake from Yoshimura Table 2)")
n = 2.05
mx = 0
for u in [0.1, 0.5, 1, 2, 3, 4, 5, 6, 7, 8]:
    Va = (1-w)*u
    T, Q, beta, ct = b470(Va, n, D, rho)
    J = Va/(n*D); KT = T/(rho*n*n*D**4)
    m = mmg_orig(u, n, D, rho, KT)
    uu, _ = uR_unified(Va, n, T, D, rho, kappa, eta, Va, eps)
    rel = abs(uu-m)/abs(m); mx = max(mx, rel)
    print(f"   u={u:4.1f} J={J:6.3f} KT={KT:7.4f} MMG={m:8.5f} unified={uu:8.5f} rel={rel:.2e}")
print(f"   max rel diff = {mx:.3e}")

print("== B. Bollard limits")
T, Q, _, ct = b470(0.0, n, D, rho)
ub = uR_unified(0.0, n, T, D, rho, kappa, eta, 0.0, eps)[0]
Om = 0.7*math.pi*n*D
print(f"   ahead bollard: T={T/1e3:.2f} kN CT={ct:.5f} unified u_R={ub:.5f}  Delefortrie (4.15) eps*0.7pi n D kappa sqrt(eta CT)={eps*Om*kappa*math.sqrt(eta*ct):.5f}")
T, Q, _, ct = b470(0.0, -n, D, rho)
ub = uR_unified(0.0, -n, T, D, rho, kappa, eta, 0.0, eps)[0]
Om = 0.7*math.pi*(-n)*D
print(f"   reverse bollard: T={T/1e3:.2f} kN CT={ct:.5f} unified u_R={ub:.5f}  Delefortrie (4.16) eps*0.7pi n D (1-kappa) sqrt(eta|CT|)={eps*Om*(1-kappa)*math.sqrt(eta*abs(ct)):.5f}")
print("   approach to bollard, original MMG 8KT/(pi J^2):")
for u in [1e-1, 1e-3, 1e-6, 0.0]:
    Va = (1-w)*u
    T, _, _, _ = b470(Va, n, D, rho)
    uu, _ = uR_unified(Va, n, T, D, rho, kappa, eta, Va, eps)
    if u > 0:
        J = Va/(n*D); KT = T/(rho*n*n*D**4)
        print(f"     u={u:7.0e} J={J:.2e} 8KT/(piJ^2)={8*KT/(math.pi*J*J):.3e} MMG={mmg_orig(u,n,D,rho,KT):.5f} unified={uu:.5f}")
    else:
        print(f"     u=0 (J=0) MMG=undefined unified={uu:.5f}")

def sweep(vals, fixed, along):
    out = []
    for x in vals:
        u, nn = (x, fixed) if along == "u" else (fixed, x)
        Va = (1-w)*u
        T, Q, beta, ct = b470(Va, nn, D, rho)
        uu, urp = uR_unified(Va, nn, T, D, rho, kappa, eta, Va, eps)
        try:
            J = Va/(nn*D); KT = T/(rho*nn*nn*D**4)
            arg = 1 + 8*KT/(math.pi*J*J)
            orig = eps*Va*math.sqrt(eta*(1+kappa*(math.sqrt(arg)-1))**2 + (1-eta)) if arg >= 0 else float('nan')
        except Exception:
            orig = float('nan')
        out.append((x, u, nn, T, uu, orig, beta))
    return out

def summarize(label, res, step):
    uu = np.array([r[4] for r in res]); orig = np.array([r[5] for r in res])
    d = np.abs(np.diff(uu))
    print(f"   {label}: unified finite {np.all(np.isfinite(uu))}; max |step| {d.max():.5f} at {res[int(np.argmax(d))][0]:.4f}; original MMG non-finite {int(np.sum(~np.isfinite(orig)))}/{len(orig)}")
    return uu

print("== C. Four-quadrant sweeps, B4-70 thrust")
vals = np.linspace(-8, 8, 16001)
for nn in [2.05, -2.05]:
    res = sweep(vals, nn, "u")
    summarize(f"u in [-8,8], n={nn}", res, None)
    for x in [-8, -4, -2, -0.5, 0, 0.5, 2, 4, 8]:
        i = int(np.argmin(np.abs(vals-x))); r = res[i]
        print(f"      u={r[1]:5.2f} beta={math.degrees(r[6]):7.2f} T={r[3]/1e3:9.2f} kN unified u_R={r[4]:8.4f} orig MMG={r[5]:8.4f}")
vals = np.linspace(-3, 3, 60001)
for uf in [4.0, -4.0, 0.0]:
    res = sweep(vals, uf, "n")
    uu = summarize(f"n in [-3,3], u={uf}", res, None)
    i0 = int(np.argmin(np.abs(vals)))
    nl = res[i0-1]; nr = res[i0]
    print(f"      across n=0: n={nl[2]:.5f} u_R={nl[4]:.5f} | n={nr[2]:.5f} u_R={nr[4]:.5f} | jump={nr[4]-nl[4]:.5f}; (1-w)u={ (1-w)*uf:.4f}")
    for x in [-3, -2, -1, -0.2, 0, 0.2, 1, 2, 3]:
        i = int(np.argmin(np.abs(vals-x))); r = res[i]
        print(f"      n={r[2]:5.2f} beta={math.degrees(r[6]):7.2f} T={r[3]/1e3:9.2f} kN unified u_R={r[4]:8.4f} orig MMG={r[5]:8.4f}")

print("== D. Continuity across T=0 within n>0 (windmilling), u=4")
ns = np.linspace(0.01, 3, 300000)
prev = None
for nn in ns:
    T = b470((1-w)*4.0, nn, D, rho)[0]
    if prev is not None and np.sign(prev[1]) != np.sign(T):
        a = uR_unified((1-w)*4, prev[0], prev[1], D, rho, kappa, eta, (1-w)*4, eps)[0]
        b = uR_unified((1-w)*4, nn, T, D, rho, kappa, eta, (1-w)*4, eps)[0]
        print(f"   T sign change near n={nn:.4f}: u_R {a:.6f} -> {b:.6f}")
    prev = (nn, T)

print("== E. f32 evaluation near bollard")
def uR32(Va, n, T):
    f = np.float32
    Va=f(Va); T=f(T); Df=f(D)
    q = f(8.0)*T/(f(rho)*f(math.pi)*Df*Df)
    if n >= 0:
        rad = Va*Va + q
        s = (np.sqrt(rad) - abs(Va)) if rad >= 0 else -abs(Va)
        uRP = Va + f(kappa)*s
    else:
        s = np.sqrt(Va*Va + abs(q)) - abs(Va)
        uRP = Va - (f(1)-f(kappa))*s
    P = f(eta)*uRP*abs(uRP) + (f(1)-f(eta))*Va*abs(Va)
    return float(f(eps)*np.copysign(np.sqrt(abs(P)), P)) if P != 0 else 0.0
for u in [0.0, 1e-6, 1e-3, 1.0]:
    Va=(1-w)*u; T = b470(Va, n, D, rho)[0]
    print(f"   u={u:7.0e} f32={uR32(Va,n,T):.5f} f64={uR_unified(Va,n,T,D,rho,kappa,eta,Va,eps)[0]:.5f}")

print("== F. Momentum-theory radicand Va^2 + q < 0 check (ahead branch) over grid")
bad = 0; tot = 0; minrad = 1e9
for u in np.linspace(-8, 8, 161):
    for nn in np.linspace(0, 3, 61):
        Va = (1-w)*u
        T = b470(Va, nn, D, rho)[0]
        q = 8*T/(rho*math.pi*D*D)
        rad = Va*Va + q
        tot += 1
        if rad < 0: bad += 1
        minrad = min(minrad, rad)
print(f"   grid points {tot}, radicand<0 count {bad}, min radicand {minrad:.4f}")
