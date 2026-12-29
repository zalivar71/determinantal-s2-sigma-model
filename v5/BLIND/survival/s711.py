import json
from pathlib import Path
import math
import cmath
import numpy as np
from scipy.integrate import quad
from scipy.fft import dst

pi=math.pi
a=.6
b=.8
m=a/b
d=1.5
radius=.9


def encode(obj):
    return json.dumps(obj,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n'


def sample(G,P,z,rot):
    K=np.array([math.sqrt(1-z*z),0.])
    s=-G.T @ P
    B=np.cross(*G)
    H=math.sqrt(1+(G*G).sum()+P @ P+B @ B+s @ s)
    V=(P-G @ s)/H
    h=math.sqrt(1-rot**2)
    w=H-rot*(K @ P)-h
    Y=P-rot*H*K
    rhs=Y @ Y+(G*G).sum()+B @ B+s @ s+(h*H-1)**2+(rot*H*z)**2
    P4=np.column_stack([V,G])
    g=np.diag([-1.,1.,1.,1.])+P4.T @ P4
    T=-math.sqrt(-np.linalg.det(g))*np.linalg.inv(g)
    currents=T @ P4.T
    f=T[0]-rot*(currents @ K)
    f[0]-=h
    norm=np.linalg.norm
    def area(u):
        return norm(u[0]*G[1]-u[1]*G[0])
    err=max(abs(rhs-2*H*w)/H**2,abs(f[0]-w)/H,norm(T[0,1:]-s)/H,norm(currents[0]-P)/H)
    ratios=[area(V-rot*K)/w,h*norm(B)/w,norm(f[1:])/w,norm(G)/(w/h+math.sqrt(2*w/h))]
    return float(err),float(max(ratios)),float(area(V)/w),f


def algebra():
    rng=np.random.default_rng(711)
    rows=[]
    for rot in (.2,.6,.9,.97):
        tmp=[]
        for _ in range(40):
            G=rng.normal(size=(2,3))*10**rng.uniform(-1,.8)
            P=rng.normal(size=2)*10**rng.uniform(-1,.8)
            tmp.append(sample(G,P,rng.uniform(-1,1),rot)[:2])
        rows.append([rot,*np.max(tmp,axis=0).tolist()])
    raw=[]
    for lam in (.1,.01,.001):
        G=np.zeros((2,3))
        G[1,0]=lam
        raw.append(sample(G,np.array([m,0.]),0.,a)[2])
    return rows,raw


def local(v,L):
    c=math.sqrt(1-(v/b)**2)
    C=b*m*m*L*L/(2*c*c)
    tmp=[]
    for j in range(128):
        phi=j*2*pi/128
        lat=L*math.cos(phi)
        ell=L*m/c*math.sin(phi)
        G=np.zeros((2,3))
        G[1,0]=-v*ell/b
        P=np.array([m/math.cos(lat),ell])
        obs=sample(G,P,math.sin(lat),a)[3][:2]/C
        expected=np.array([1-(1-c*c)*math.cos(2*phi),v*(1-math.cos(2*phi))])
        tmp.append(obs-expected)
    return [v,L,float(np.max(np.abs(tmp))),float(np.max(np.abs(np.mean(tmp,axis=0))))]


def integral(k):
    def f(r):
        return 4*pi*r*r*math.exp(-1/(1-(r/radius)**2))*(math.sin(k*r)/(k*r) if k else 1.)
    return quad(f,0,radius,epsabs=1e-13,epsrel=1e-12)[0]


def predicted(v):
    c=math.sqrt(1-(v/b)**2)
    k=m*v/(b*c)
    p=-4j*math.sin(k*d)*integral(k)/integral(0)
    return 1j*math.sqrt(m)*cmath.exp(-3j*pi/4)*p/(2*pi)**1.5


def pair(t,h,cut,smooth):
    length=2*t
    r=np.arange(1,math.ceil(radius*h))/h
    g=np.exp(-1/(1-(r/radius)**2))
    g/=4*pi*np.sum(r*r*g)/h
    dk=pi/length
    n=int(cut/dk)
    k=np.arange(1,n+1)*dk
    kg=2*pi*dst(r*g,type=1,n=length*h-1,workers=1)[:n]/h
    if smooth:
        z=np.maximum(0.,2*k/cut-1)
        kg*=1+z**4*(-35+z*(84+z*(-70+20*z)))
    freq=np.sqrt(a*a+b*b*k*k)
    si=np.sin(t*freq)
    co=np.cos(t*freq)
    mat=kg*np.array([b*si/freq,co,-freq*si])
    rows=[]
    for v in (.3,.48):
        c=math.sqrt(1-(v/b)**2)
        omega=a/c
        kv=m*v/(b*c)
        z=zx=zt=node=0j
        for sign in (-1,1):
            x=v*t-sign*d
            R=math.hypot(x,d)
            kernel=np.sin(k*R)/R
            deriv=(k*np.cos(k*R)-kernel)*x/(R*R)
            f,l,lt=mat @ kernel*(dk/(2*pi*pi))
            fx,lx=mat[:2]@deriv*(dk/(2*pi*pi))
            for side in (-1,1):
                node+=sign*side*complex(f,c*l/m)
                z+=sign*complex(f,c*l/m)
                zt+=sign*complex(b*l,c*lt/m)
                zx+=sign*complex(fx,c*lx/m)
        s=b*c*t
        obs=s**1.5*cmath.exp(1j*m*s)*z
        target=predicted(v)
        rows.append(dict(v=v,t=t,h=h,cut=cut,A=[obs.real,obs.imag],target=[target.real,target.imag],
                         error=abs(obs/target-1),node=abs(node)*s**1.5,
                         grad=(zx/z).imag,rate=-(zt/z).imag,path=-((zt+v*zx)/z).imag,
                         residual=max(abs(zx/z-1j*kv),abs(zt/z+1j*omega)),
                         false_clock=abs(-((zt+v*zx)/z).imag-a)))
    return rows


def compute(smooth=True):
    signs=[[i,i*j] for i in (-1,1) for j in (-1,1)]
    return dict(algebra=algebra(),signs=signs,local=[local(v,L) for v in (.3,.48) for L in (.04,.02,.01)],
                rays=[r for h,cut in ((128,96),(256,160)) for t in (256,512,1024) for r in pair(t,h,cut,smooth)])
