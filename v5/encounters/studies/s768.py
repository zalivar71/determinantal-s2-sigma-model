import json
from pathlib import Path
from collections import Counter
import math
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(t):
    return np.exp(1-1/np.maximum(1-t*t,1e-8))

def family(n):
    E=(1<<n)-1
    even=[i for i in range(E+1) if (E^i).bit_count()%2==0]
    odd=[i for i in range(E+1) if (E^i).bit_count()%2]
    def distance(k):
        a,b=[Counter(i&k for i in side) for side in (even,odd)]
        return sum(abs(a[i]-b[i]) for i in a.keys()|b.keys())
    return dict(n=n,sites=len(even),proper=max(map(distance,range(E))),all=distance(E))

def state(y,w,p):
    # Wave coordinates of the graph after rotation. Input X=y at t=0.
    m=math.sqrt(1+p*p)
    def primitive(f):
        I=CubicSpline(y,f).antiderivative()
        return I(y)-I(y[0])
    jac=1/np.sqrt(1-w*w)
    sig=y+primitive(jac-1)
    interp=CubicSpline(sig,np.stack([y,primitive(w*jac)],axis=1),extrapolate=False)
    def graph(s):
        (u,h),(v,k)=interp([s-1,s+1])
        X=(u+v)*.5
        Y=(k-h)*.5
        return (X-p*Y)/m,(p*X+Y)/m
    def at(x):
        return graph(brentq(lambda s:graph(s)[0]-x,-.4,.4,xtol=1.e-15))[1]
    root=graph(brentq(lambda s:graph(s)[1],-.4,.4,xtol=1.e-15))[0]
    return root,at

def coeff(n,p):
    # Identical former pulses; last is sampled at u=.2.
    d=1+p*p
    A=.5*.09*quad(bump,-1.,1.,epsabs=1e-13,epsrel=1e-13)[0]
    u=.2
    h=1-u*u
    v=-2*u/h**2
    jet=bump(u)*[1.,v,v*v-2/h**2-8*u*u/h**3][n-2]
    B=jet*(math.sqrt(d)/.13)**(n-2)*math.sqrt(d)/2
    reading=(-1/p)**n*A**(n-1)*B
    return reading/d**(n-1),reading

def block(n,p,eps,grid,sign=1,early=False):
    # Early control shifts the final support beyond the observed cone.
    y=np.linspace(-2.,2.,4*grid+1)
    speed=[bump((y-c)/.09) for c in (.16,.4,.64)[:n-1]]
    speed.append(sign*bump((y-(1-.2*.13+(.6 if early else 0)))/.13))
    E=(1<<n)-1
    def solve(key):
        v=sum(speed[i] for i in range(n) if (key>>i)&1)
        return state(y,eps*v/math.sqrt(1+p*p),p)
    roots=[0.]
    singles={}
    for key in range(1,E+1):
        z,f=solve(key)
        roots.append(z)
        if key.bit_count()==1:
            singles[key]=f
    def synthetic(key):
        selected=[f for k,f in singles.items() if k&key]
        return brentq(lambda x:sum(f(x) for f in selected)-(len(selected)-1)*p*x,
                      -.16,.16,xtol=1e-15)
    def mixed(vals):
        return math.fsum((-1)**((E^k).bit_count())*v for k,v in enumerate(vals))
    read=mixed([synthetic(i) for i in range(E+1)])
    total=mixed(roots)
    if early: return dict(n=n,p=p,eps=eps,grid=grid,roots=roots,mixed=total,read=read)
    target=coeff(n,p)
    return dict(n=n,p=p,eps=eps,grid=grid,sign=sign,roots=roots,mixed=total,read=read,
                ratios=[total/(eps**n*sign*target[0]),read/(eps**n*sign*target[1])],
                target=list(target))

def compute():
    return dict(counts=[family(n) for n in range(2,9)],
        main=[block(n,1.,eps,g,s) for g in (1024,2048) for n in (2,3,4)
              for eps in (.06,.03,.015) for s in (-1,1)],
        outside=block(3,1.,.04,1024,early=True),
        slope=[block(2,p,.1*p,1024) for p in (.2,.05,.01,.002)])
