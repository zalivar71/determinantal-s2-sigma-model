from pathlib import Path
import math
import json
import numpy as np
from scipy.integrate import cumulative_trapezoid,simpson

root=Path(__file__).resolve().parents[1]
rho=.5
s=math.sqrt(1-rho*rho)
cases={'cancel':[(1,1),(1,-1),(-1,1),(-1,-1)],
       'order':[(1,1),(-1,1),(1,-1),(-1,-1)],
       'mirror':[(1,-1),(-1,-1),(1,1),(-1,1)]}


def encode(d):
    return json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+'\n'


def norm(x):
    return float(np.max(np.abs(x)))


def unit(x):
    return x/math.sqrt(float(x @ x))


def build(name,n,m,first):
    ds=2*math.pi/n
    df=.025/m
    F=np.linspace(0,.025,m+1)
    i0,i1=m//5,4*m//5
    U=np.ones(m+1,complex)
    k=0.
    W=[]
    for j,(tilt,direction) in enumerate(cases[name]):
        if name=="mirror" and not first: tilt=-tilt
        # Circle about rho*n+tilt*s*h, with its initial frame transported through previous loops
        def V(t):
            return (-1)**j*tilt*direction*s*np.exp(1j*rho*direction*t)
        def rhs(u,t):
            return 1j*u*cumulative_trapezoid((u.conj()*V(t)).imag,dx=df,initial=0.)
        t=np.linspace(0.,2*math.pi,n+1)
        k+=float(simpson(V(t).imag,x=t))
        for theta in t[:-1]:
            l1=rhs(U,theta)
            l2=rhs(U+ds*l1/2,theta+ds/2)
            l3=rhs(U+ds*l2/2,theta+ds/2)
            l4=rhs(U+ds*l3,theta+ds)
            U+=ds*(l1+2*l2+2*l3+l4)/6
        W.extend(zip(rho*rho+s*s*np.cos(t[:-1]),tilt*direction*s*np.sin(t[:-1]),
                     tilt*s*rho*(1-np.cos(t[:-1]))))
    W.append((1.,0.,0.))
    B=float((U[i0].conjugate()*U[i1]).real)
    # Integrated (3) at fixed u. dF/du=sqrt(p)=1/2.
    Fy=cumulative_trapezoid((U.conj()*U[i1]).real*.5,dx=df,initial=0.)
    Sy=-(Fy[i1]-Fy)/2
    measured=float(4*(Sy[i0+1]-Sy[i0-1])/(2*df))
    # Independent characteristic construction, including reversal
    ff=np.r_[F,F[-2::-1]]
    X=np.column_stack([np.cos(ff),np.sin(ff),np.zeros_like(ff)])
    initial=X.copy()
    W=np.array(W)
    chord=0.
    recovery=0.
    for j in range(1,len(W)):
        Y=np.empty_like(X)
        Y[0]=W[j]
        for i in range(1,len(Y)):
            a,b,c=X[i-1]
            d,e,f=X[i]+Y[i-1]
            l=2*(a*d+b*e+c*f)/(d*d+e*e+f*f)
            Y[i]=l*d-a,l*e-b,l*f-c
        recovery=max(recovery,norm(Y[-1]-W[j]))
        chord=max(chord,norm(np.linalg.norm(Y-X,axis=1)-np.linalg.norm(W[j]-W[j-1])))
        X=Y
    chord=max(chord,norm(np.linalg.norm(np.diff(X,axis=0),axis=1)-np.linalg.norm(np.diff(initial,axis=0),axis=1)))
    def tangent(i):
        d=X[i+1]-X[i-1]
        return unit(d-X[i]*(X[i]@d))
    z=tangent(i0)
    for i in range(i0,i1):
        a,b=X[i],X[i+1]
        z-=float(z @ b)/(1+float(a @ b))*(a+b)
    raw=float(z @ tangent(i1))
    return dict(name=name,n=n,m=m,B=B,raw=raw,measured=measured,curvature=k,drift=norm(abs(U)-1),
                chord=chord,back=norm(X-X[::-1]),recovery=recovery,
                endpoints=[X[i0].tolist(),X[i1].tolist()])


def compute(first=False):
    p=.25
    def cost(e):
        H=lambda t:math.sqrt((1+p)*(1+p*(1+t)**2))
        return (H(e)+H(-e)-2*(1+p))/(e*e)
    l=8*math.pi*s
    return dict(rho=rho,bound=1-math.cos((8*math.sqrt(3)-l*l*.020/2)*.015),
                cost=[cost(e) for e in (.01,.005)],rows=[build(name,n,m,first)
                for name in cases for n,m in [(128,50),(256,100)]])
