from pathlib import Path
import math
import json
from decimal import Decimal as D, localcontext
import numpy as np
from scipy.special import roots_legendre,expit

root=Path(__file__).resolve().parents[1]
I=[3,5,7]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

def radial(m,j):
    # Polynomial product of the unscaled real harmonics, evaluated at 0 after Laplacians.
    def terms(n):
        return [(n-k,k,(-1)**(k//2)*math.comb(n,k)) for k in range(0,n+1,2)]
    out={}
    for x,y,a in terms(m):
        for u,v,b in terms(j):
            key=(x+u,y+v)
            out[key]=out.get(key,0)+a*b
    for _ in range((m+j)//2):
        new={}
        for (x,y),a in out.items():
            for i,jj,c in ((x-2,y,x*(x-1)),(x,y-2,y*(y-1))):
                if c: new[i,jj]=new.get((i,jj),0)+c*a
        out=new
    return out.get((0,0),0)

def sample(n,flat):
    z,w=roots_legendre(n)
    delta=1/(4*max(I))
    def grid(cuts):
        return [np.concatenate(v) for v in zip(*[((r+l)/2+(r-l)/2*z,(r-l)/2*w)
                                               for l,r in zip(cuts,cuts[1:])])]
    t,weight=grid([-1,-.75,-.5,-delta,-delta/2,0,delta/2,delta,.5,.75,1])
    y=t/delta
    v=1-y*y
    mask=v>0
    v=np.where(mask,v,1.)
    g=mask*np.exp(1-1/v)
    u=-2*y/(v**2*delta)
    gp=g*u
    gpp=g*(u*u-(2/v**2+8*y*y/v**3)/delta**2)
    s=np.clip(2*abs(t)-1,1e-14,1-1e-14)
    # Use expit of both signs to avoid cancellation at flat endpoints.
    d=1/s-1/(1-s)
    h=expit(d)
    f0=h*expit(-d)
    d1=-1/s**2-1/(1-s)**2
    d2=2/s**3-2/(1-s)**3
    hp=2*np.sign(t)*f0*d1
    hpp=4*f0*(d2+(1-2*h)*d1*d1)
    mult=0 if flat else 1
    a=1+mult*t**2
    f=a*h
    fp=a*hp+2*mult*t*h
    fpp=a*hpp+4*mult*t*hp+2*mult*h
    def coeff(m,time):
        def J(k,b): return weight @ ((time-t)**k*b)
        factor=20.**(-2*m)
        d0=-.5*J(m,gp**2)*J(m,fpp)+m*m*J(m-1,gp*g)*J(m-1,fp)
        c0=-J(m,gpp)*J(m,fp*gp)+m*m*J(m-1,gp)*J(m-1,fp*g)
        d=m*(m-1)/2*J(m-2,f)*(m*(m-1)*J(m-2,g**2)-J(m,gp**2))
        c=m*(m-1)*J(m-2,g)*J(m,fpp*g)
        return factor*np.array([-d0,c0,-d,c])
    return dict(n=n,flat=flat,values=[((coeff(m,4.25)-coeff(m,3.75))/2).tolist() for m in I])

def read(rows,a):
    with localcontext() as ctx:
        ctx.prec=55
        d=[D(str(v[2])) for v in rows]
        c=[D(str(v[3])) for v in rows]
        r=[D(str(x)) for x in a]
        norm=sum(x*x for x in r).sqrt()
        r=[x/norm for x in r]
        base=sum(x*x*y for x,y in zip(r,d))
        return dict(a=[str(x) for x in r],responses=[
            [str((-base+k*y*x)**2) for k in (1,-1)] for x,y in zip(r,c)])

def compute():
    samples=[sample(n,b) for b in (False,True) for n in (32,64,96)]
    return dict(samples=samples,laplacian=[[radial(i,j) for j in I] for i in I],
                reads=[read(samples[2]['values'],a) for a in ((0,0,1),(0,0,-1),(2,-3,4))])
