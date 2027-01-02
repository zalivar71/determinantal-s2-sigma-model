from pathlib import Path
import math
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
a=.3
H0=1/math.sqrt(1-a*a)

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def f(z):
    y=np.zeros_like(z)
    i=np.abs(z)<1
    y[i]=-.9*z[i]*np.exp(1-1/(1-z[i]*z[i]))
    return y

def pulse(c):
    return lambda x:f(np.abs(x)-c)

def layer():
    def integrals(u,x):
        H=1/np.sqrt(1-u*u)
        E=H-H0
        Q=u*H-a*H0
        return np.array([np.sum(t)*abs(x[1]-x[0]) for t in (E,Q,E-a*Q,x*E)])
    x=(np.arange(4096)+.5)/2048-1
    inner=integrals(a+f(x),x+2)
    outer=integrals(a+f(x),x+6)
    def both(c,sig):
        u=a+sig*f(x)
        return integrals(u,x+c)+integrals(u,-x-c)
    ref=both(2,1)+both(6,1)
    mismatch=0.
    for j in (2,14):
        for d,sig in ((6,1),(6,-1),(10,1)):
            mismatch=max(mismatch,max(abs(both(j,1)+both(d,sig)-ref)))
    c=32.
    side=both(2,1)+integrals(a+f(x),x+c+1.25)+integrals(a+f(x),x+c+3.75)
    lower=2*c*outer[0]-(H0-1)*25/2
    return [float(v) for v in (mismatch,max(abs((side-ref)[:3])),lower,side[3],inner[0])]

def arrival():
    x=np.arange(8*2048+1)/2048
    traces=[]
    err=0.
    r=5.5
    for inner,outer,sign in ((2,6,1),(2,6,-1),(2,10,1),(14,6,1),(14,6,-1)):
        u=a+pulse(inner)(x)+sign*pulse(outer)(x)
        H=1/np.sqrt(1-u*u)
        t=np.r_[0.,np.cumsum((H[1:]+H[:-1])/4096)]
        times=np.linspace(0,t[-1],16385)
        speed=np.interp(times,t,u)
        dx=np.sqrt(1-speed**2)
        recon=np.r_[0.,np.cumsum((dx[:-1]+dx[1:])*(times[1]/2))]
        err=max(err,np.max(abs(recon-np.interp(times,t,x))))
        traces.append((t,u))
    t0=np.interp(r,x,traces[0][0])
    fixed=[np.interp(t0,t,u)-a for t,u in traces]
    aligned=[np.interp(np.interp(r,x,t),t,u)-a for t,u in traces]
    def mixed(vals):
        return vals[0]-vals[1]-vals[3]+vals[4]
    delay=t0-np.interp(r,x,traces[3][0])
    return [float(v) for v in (*fixed[:3],mixed(fixed),mixed(aligned),delay,err)]

def cone():
    x=(np.arange(2048)+.5)/1024-1
    ell=1+.25*x
    z=.25
    pi=z/np.sqrt(ell**2-z*z)
    H=np.sqrt(1+pi**2)
    gap=np.max(abs(ell*H-z*pi-np.sqrt(ell**2-z*z)))
    violated=(sum(H)/1024+.25*(x @ H/1024-.01)
              -z*sum(pi)/1024-sum(np.sqrt(ell**2-z*z))/1024)
    centres=np.array([-.5,.5])
    target=np.array([.06,.006])
    def mass(c,t):
        i=abs(x-c)<.125
        y=x[i]
        g=f((y-c)/.125)
        q=H[i]
        lo,hi=0.,16.
        for _ in range(50):
            u=(lo+hi)/2
            diff=np.sqrt(q*q+(u*g)**2)-q
            if np.sum(diff)/1024<t:
                lo=u
            else:
                hi=u
        return np.array([sum(diff),y @ diff,sum(g)*u])/1024
    mat=np.vstack([np.ones(2),centres])
    t=np.linalg.solve(mat,target)
    for _ in range(10):
        actual=sum(mass(c,v) for c,v in zip(centres,t))
        t+=np.linalg.solve(mat,target-actual[:2])
    return [float(v) for v in (gap,violated,min(t),*actual,max(abs(actual[:2]-target)))]

def compute_data():
    return dict(sums=layer(),timing=arrival(),cone=cone())

replay_data = compute_data
