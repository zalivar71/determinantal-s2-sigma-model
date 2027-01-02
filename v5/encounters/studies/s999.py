from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
pi=m.pi

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def quad(f,a,b,n):
    step=(b-a)/n
    return (f(a)+f(b)+m.fsum((4 if j%2 else 2)*f(a+j*step)
                              for j in range(1,n)))*step/3

def profile(s):
    if s<=0 or s>=1:
        return 0.,0.
    z=s*(1-s)
    h=2*m.exp(4-1/z)
    return h,h*(1-2*s)/z**2

def scale(h,hp):
    a=4*pi
    f=((a-h)/(a+h))**0.25
    return f,-f*hp*a/(2*(a*a-h*h))

def beta(r,M):
    u=3*(r/M-1)-0.25
    if u<=0:
        return 1.,0.
    if u>=1:
        return 0.,0.
    a,b=m.exp(-1/u),m.exp(-1/(1-u))
    v=b/(a+b)
    return v,-3/M*v*(1-v)*(u**-2+(1-u)**-2)

def ring(r,M,b,bt):
    g,gp=beta(r,M)
    a=(b/r)**2
    # psi=pi-theta. Use sin(theta) near the south pole.
    theta=2*g*m.atan(a)
    q=4*g*a/(r*(1+a*a))-2*gp*m.atan(a)
    v=-4*g*a*bt/(b*(1+a*a))
    j=2*m.sin(theta)/r
    x=q*q+j*j+(q*j)**2
    d=m.sqrt(1+x)
    return 2*pi*r*(x/(1+d)+(1+j*j)*v*v/d)

def cost(delta,C,M=8.):
    def slice_energy(f,fp):
        b=delta*f
        bt=delta*fp
        tail=32*pi*quad(lambda x:x/(1+x**4)**2,0,b/M,16)
        return (-8*pi*(b/M)**4/(1+(b/M)**4)+(C-tail)*bt**2+
                quad(lambda r:ring(r,M,b,bt),M,1.5*M,100))
    ref=slice_energy(1.,0.)
    return quad(lambda s:slice_energy(*scale(*profile(s)))-ref,0,1,160)/delta**2

def compute_data():
    D,T,P=3,4,60
    packets=[[(1,0),(1,P),(-1,P),(-1,2*P)],
             [(1,P),(1,2*P),(-1,0),(-1,2*D)]]
    def data(i,t,z):
        parts=[]
        for sign,a in packets[i]:
            h,hp=profile(t-sign*z-a)
            if h:
                parts.append((h,hp,sign))
        if len(parts)>1:
            raise ValueError("intersection")
        return parts[0] if parts else (0.,0.,0)
    err=area_err=0.
    for j in range(257):
        t=T*j/256
        for z in (0,D):
            for i in range(2):
                h,hp,sg=data(i,t,z)
                f,fp=scale(h,hp)
                f0,fp0=scale(*profile(t-z))
                err=max(err,abs(f-f0),abs(fp-fp0))
                for r in (0.5,1,2):
                    err=max(err,abs(2*m.atan((r/f)**2)-2*m.atan((r/f0)**2)))
    for s in (0.25,0.5,0.75):
        f,fp=scale(*profile(s))
        area=quad(lambda r:8*pi*m.sin(2*m.atan((r/f)**2))**2/r if r else 0.,
                  0,1,512)
        area_err=max(area_err,abs(area-4*pi-profile(s)[0]))
    def flux(i,t,z):
        h,hp,sign=data(i,t,z)
        f,fp=scale(h,hp)
        return sign*(2*m.sin(2*m.atan(f**-2))*fp/f)**2
    def var(i):
        def derivative(l):
            h,hp,sign=data(i,0.5+l,l)
            return abs((1-sign)*hp)
        return quad(derivative,0,D,1536)
    C=32*pi*quad(lambda x:(x**5+x)/(1+x**4)**2,0,1,1024)
    coeff=4*pi*pi*quad(lambda s:scale(*profile(s))[1]**2,0,1,320)
    return dict(counts=[sum(sign==v for sign,a in run)
                        for run in packets for v in (1,-1)],
                trace_error=err,area_error=area_err,
                middle=[data(i,0.5+D/2,D/2)[0] for i in range(2)],
                flux=[flux(i,z+0.25,z) for i in range(2) for z in (0,D)],
                variation=[var(i) for i in range(2)],
                C=C,coefficient=coeff,prices=[cost(d,C) for d in (.5,.25,.125)])

replay_data = compute_data
