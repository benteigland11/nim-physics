import math
def Fs(E,r,d): return math.pi*E*d*d*(1-2*d/(3*r))
def Fs_rings(E,r,d,N):
    c=r-d; a=math.sqrt(max(0,2*r*d-d*d)); h=a/N; s=0
    for i in range(N):
        x=(i+.5)*h; s+=2*math.pi*x*E*(1-math.sqrt(x*x+c*c)/r)*h
    return s
def Fs_rho(E,r,d,N):  # midpoint in rho = sqrt(s^2+c^2), exact area weights per annulus
    c=r-d; h=(r-c)/N; s=0
    for i in range(N):
        r0=c+i*h; r1=r0+h; area=math.pi*((r1*r1-c*c)-(r0*r0-c*c)); rm=(r0+r1)/2
        s+=area*E*(1-rm/r)
    return s
def Fb(E,a,b,hm,d): return 4*E/hm*(d*(a-d)*(b-d)+(a+b-2*d)*d*d/2+d**3/3)
def Fb_grid(E,a,b,hm,d,N):
    s=0; dx=2*a/N; dy=2*b/N
    for i in range(N):
        u=a-abs(-a+(i+.5)*dx)
        for j in range(N):
            w=b-abs(-b+(j+.5)*dy); s+=min(d,u,w)*dx*dy
    return E*s/hm
for N in [4,8,16,32,64]:
    e1=max(abs(Fs_rings(1e6,.05,d,N)/Fs(1e6,.05,d)-1) for d in [1e-4,1e-3,1e-2,2.5e-2])
    e2=max(abs(Fs_rho(1e6,.05,d,N)/Fs(1e6,.05,d)-1) for d in [1e-4,1e-3,1e-2,2.5e-2])
    e3=max(abs(Fb_grid(1e6,a,b,min(a,b,hz),d,N)/Fb(1e6,a,b,min(a,b,hz),d)-1) for (a,b,hz,d) in [(.1,.1,.1,.001),(.1,.1,.1,.01),(.2,.1,.05,.02),(.3,.05,.2,.04)])
    print(N,"sphere-rings %.3e  sphere-rho %.3e  box-grid %.3e"%(e1,e2,e3))
