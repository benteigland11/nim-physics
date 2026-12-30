import math
def F_sphere_closed(E,r,d): return math.pi*E*d*d*(1-2*d/(3*r))
def F_sphere_num(E,r,d,n=20000):
    c=r-d; a=math.sqrt(2*r*d-d*d); h=a/n; s=0
    for i in range(n):
        x=(i+.5)*h; p=E*(1-math.sqrt(x*x+c*c)/r); s+=2*math.pi*x*p*h
    return s
print("sphere-halfspace closed vs numeric")
for E,r,d in [(1e6,.05,.001),(1e6,.05,.01),(1e5,.1,.05),(1e7,.02,.0199)]:
    a=F_sphere_closed(E,r,d); b=F_sphere_num(E,r,d); print(E,r,d,a,b,abs(a-b)/b)
def F_box_closed(E,hx,hy,hz,d):
    hm=min(hx,hy,hz); a,b=hx,hy
    return 4*E/hm*(d*(a-d)*(b-d)+(a+b-2*d)*d*d/2+d**3/3)
def F_box_num(E,hx,hy,hz,d,n=1500):
    hm=min(hx,hy,hz); s=0; dx=2*hx/n; dy=2*hy/n
    for i in range(n):
        x=-hx+(i+.5)*dx; u=hx-abs(x)
        for j in range(n):
            y=-hy+(j+.5)*dy; w=hy-abs(y)
            s+=E*min(d,u,w,2*hz-d)/hm*dx*dy
    return s
print("box face-down closed vs numeric")
for E,hx,hy,hz,d in [(1e6,.1,.1,.1,.01),(1e6,.2,.1,.05,.02),(1e5,.3,.05,.2,.04)]:
    a=F_box_closed(E,hx,hy,hz,d); b=F_box_num(E,hx,hy,hz,d); print(E,hx,hy,hz,d,a,b,abs(a-b)/b)
def F_pair(E1,r1,E2,r2,d,n=4000):
    D=r1+r2-d
    def g(s,z): return E1*(1-math.hypot(s,z)/r1)-E2*(1-math.hypot(s,D-z)/r2)
    # overlap lens radius
    x=(D*D-r2*r2+r1*r1)/(2*D); smax=math.sqrt(max(0,r1*r1-x*x)); h=smax/n; F=0
    for i in range(n):
        s=(i+.5)*h; lo=D-r2; hi=r1
        lo=max(lo, 0); 
        z0=D-math.sqrt(max(0,r2*r2-s*s)); z1=math.sqrt(max(0,r1*r1-s*s))
        if z0>=z1: continue
        a,b=z0,z1  # g(a)>=0 (inside1, p2=0), g(b)<=0
        for _ in range(60):
            m=(a+b)/2
            if g(s,m)>0: a=m
            else: b=m
        z=(a+b)/2; p=E1*(1-math.hypot(s,z)/r1)
        F+=2*math.pi*s*p*h
    return F
print("sphere pair equal check vs pi E (d/2)^2 (1-d/(3r))")
for E,r,d in [(1e6,.05,.002),(1e6,.05,.01)]:
    print(E,r,d,F_pair(E,r,E,r,d), math.pi*E*(d/2)**2*(1-d/(3*r)))
print("unequal pairs: numeric F, and series model k=E/r combined: F~pi d^2 * Es*rs ... report ratio to pi*Ec*d^2 with Ec=(E1/r1*E2/r2)/(E1/r1+E2/r2)*r_eff?")
for E1,r1,E2,r2,d in [(1e6,.05,1e5,.05,.002),(1e6,.05,1e7,.02,.002),(1e5,.1,1e6,.03,.004),(1e6,.05,1e6,.02,.002)]:
    F=F_pair(E1,r1,E2,r2,d)
    k1,k2=E1/r1,E2/r2; ks=k1*k2/(k1+k2); R=r1*r2/(r1+r2)
    print(E1,r1,E2,r2,d,F, "ratio to pi*ks*R*d^2 =", F/(math.pi*ks*R*d*d) if False else F/(math.pi*ks*2*R*d*d/2*1))
