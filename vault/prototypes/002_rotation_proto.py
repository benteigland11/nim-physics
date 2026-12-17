"""Prototype for vault note 002 (cycle 1). Pure Python reference, not engine code.
Reproduces the numbers quoted in 002 §5. Run: python3 vault/prototypes/002_rotation_proto.py (needs numpy)."""
import math
import numpy as np

def cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]

def sk(a):
    return [[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]]

# 1. Symplectic Euler on x'' = -w^2 x conserves Q = v^2 + w^2 x^2 - h w^2 x v exactly (up to rounding)
w, h, x, v = 1.3, 0.05, 1.0, 0.0
Q = lambda x, v: v*v + w*w*x*x - h*w*w*x*v
Q0, mx = Q(x, v), 0.0
for _ in range(100000):
    v -= h*w*w*x; x += h*v
    mx = max(mx, abs(Q(x, v)-Q0))
print("symplectic Euler modified invariant: max |dQ| =", mx, "Q0 =", Q0)

# 2. Yoshida 4th-order coefficients
c = 2**(1/3); w1 = 1/(2-c); w0 = -c/(2-c)
print("Yoshida w1 =", w1, "w0 =", w0, "c1 =", w1/2, "c2 =", (w0+w1)/2)

# 3. Torque-free body, intermediate-axis spin, I=(1,2,3), omega0=(0.01,3,0.01), h=1/60, 6000 steps
I = [1.0, 2.0, 3.0]; h = 1/60
Lmag = lambda o: math.sqrt(sum((I[i]*o[i])**2 for i in range(3)))
om = [0.01, 3.0, 0.01]; L0 = Lmag(om); inc = 0; flips = 0; prev = om[1]
for _ in range(6000):  # Catto 2015 / Bullet: one Newton step of implicit Euler on gyroscopic term (body frame)
    Iw = [I[i]*om[i] for i in range(3)]
    f = [h*q for q in cross(om, Iw)]
    S0, S1 = sk(om), sk(Iw)
    J = [[(I[i] if i == j else 0)+h*(S0[i][j]*I[j]-S1[i][j]) for j in range(3)] for i in range(3)]
    d = np.linalg.solve(np.array(J), np.array(f)); new = [om[i]-d[i] for i in range(3)]
    if Lmag(new) > Lmag(om)*(1+1e-12): inc += 1
    if new[1]*prev < 0: flips += 1
    prev = new[1]; om = new
print("implicit gyroscopic (1 Newton): |L| increases =", inc, "|L|_end/|L|_0 =", Lmag(om)/L0, "omega2 sign flips =", flips)

L = [0.01*1, 3.0*2, 0.01*3]
E = lambda L: sum(L[i]**2/(2*I[i]) for i in range(3))
M = lambda L: math.sqrt(sum(q*q for q in L))
def rot(L, i, t):  # exact flow of H_i = L_i^2/(2 I_i): dL/dt = L x (L_i/I_i e_i)
    a = t*L[i]/I[i]; j, k = (i+1) % 3, (i+2) % 3; cs, sn = math.cos(a), math.sin(a)
    L = L[:]; Lj, Lk = L[j], L[k]; L[j] = cs*Lj+sn*Lk; L[k] = -sn*Lj+cs*Lk; return L
E0, M0 = E(L), M(L); mE = mM = 0.0; flips = 0; prev = L[1]
for _ in range(6000):  # McLachlan 1993 symmetric Lie-Poisson splitting 1(h/2) 2(h/2) 3(h) 2(h/2) 1(h/2)
    L = rot(L, 0, h/2); L = rot(L, 1, h/2); L = rot(L, 2, h); L = rot(L, 1, h/2); L = rot(L, 0, h/2)
    mE = max(mE, abs(E(L)-E0)/E0); mM = max(mM, abs(M(L)-M0)/M0)
    if L[1]*prev < 0: flips += 1
    prev = L[1]
print("Lie-Poisson splitting: max rel dE =", mE, "max rel d|L| =", mM, "L2 sign flips =", flips)
