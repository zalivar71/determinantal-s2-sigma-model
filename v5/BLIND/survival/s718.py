from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre,jv

root=Path(__file__).resolve().parents[1]
a=.6
b=.8
q=.8
points=[(3.,0.),(4.,0.),(3.,.5)]
names=['pair','left','right','null']


def encode(d):
    return json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+'\n'


def bump(z):
    v=np.maximum(1.-4*z*z,1.e-100)
    return 1.5*np.exp(1-1/v)


def groups(name):
    lobes=[]
    for p,w,k in [(-7.,q,1),(-2.5,3*q,-1),(-.5,q,1)]:
        for i,j in enumerate((-3,-1,1,3)):
            sign=-1 if name=='null' and i in (1,2) else 1
            lobes.append((p+j*w/8,w/4,k*sign))
    mirrored=[(-p,w,-k) for p,w,k in reversed(lobes)]
    if name=='left':
        return lobes
    if name=='right':
        return mirrored
    return lobes+mirrored


def coeff(name):
    # Ordered double integral; same-lobe antisymmetric part vanishes by reflection.
    z,h=roots_legendre(144)
    S=C=B=area=0.
    for p,w,k in groups(name):
        angle=k*bump(z/2)
        s=float(h @ np.sin(angle))*w/2
        c=float(h@(1-np.cos(angle)))*w/2
        B+=float(h@((p+w*z/2)*np.sin(angle)))*w/2
        area+=(S*c-C*s)/2
        S+=s
        C+=c
    return [S,C,B,B+area]


def grid(delta,n):
    chunks=[]
    last=-8.
    for p,w,k in groups('left'):
        lo=p-w/2
        if lo-last>1e-10:
            chunks.append(np.linspace(last,lo,n//2,endpoint=False))
        chunks.append(np.linspace(lo,p+w/2,n,endpoint=False))
        last=p+w/2
    chunks.append(np.linspace(last,0.,n//2,endpoint=False))
    left=np.concatenate(chunks)*delta
    chunks=[]
    last=8*delta
    for v in (2.5,3.,3.5,4.):
        chunks.append(np.linspace(last,v,math.ceil((v-last)*n/.6)+1)[1:])
        last=v
    pos=np.r_[-left[::-1],np.concatenate(chunks)]
    x=np.r_[-pos[::-1],0.,pos]
    if not (np.min(np.diff(x))>0.): raise ValueError("solver condition")
    return x


def direct(delta,n):
    x=grid(delta,n)
    g=[]
    for name in names:
        z=x/delta
        g.append(sum(k*bump((z-p)/w) for p,w,k in groups(name)))
    g=np.array(g)
    h=np.diff(x)
    limits=[(int(np.searchsorted(x,X-T)),int(np.searchsorted(x,X+T))) for T,X in points]
    for (i,j),(T,X) in zip(limits,points):
        if not (x[i]==X-T and x[j]==X+T): raise ValueError("solver condition")
    prev=np.zeros_like(g)
    df=g[:,:-1]-g[:,1:]
    row=df-h*h*np.sin(df)/24
    results=[None]*len(points)
    for gap in range(2,len(x)):
        v=row[:,1:]+row[:,:-1]
        new=v-prev[:,1:-1]-(.25*h[gap-1:]*h[:1-gap])*np.sin(.5*v)
        prev,row=row,new
        for z,(i,j) in enumerate(limits):
            if j-i==gap:
                results[z]=np.sin(row[:,i]).tolist()
    return results


def series(j,w):
    val=t=1.
    for k in range(1,33):
        t*=-w/(4*k*(k+j))
        val+=t
    return val


def predict(T,X):
    r,l=T-X,T+X
    z=math.sqrt(r*l)
    direct=[float(jv(i,z))*math.factorial(i)*(2/z)**i for i in range(3)]
    y=[series(i,r*l) for i in range(3)]
    err=max(abs(v-u) for v,u in zip(direct,y))
    return [(r-l)*y[1]/4,y[0]/2+(r*r+l*l)*y[2]/32,(r*r-l*l)*y[2]/64,err]


def compute(first=False):
    coeffs=[coeff(name) for name in names]
    z,h=roots_legendre(108)
    s=float(h @ np.sin(bump(z/2)))/2
    c=float(h@(1-np.cos(bump(z/2))))/2
    rows=[]
    for delta in (.04,.02,.01,.005):
        for n in ((24,48) if first else (48,96)):
            ys=direct(delta,n)
            raw=[]
            for Y in ys[0]:
                half=math.asin(Y)/2
                N=np.array([1.,0.,0.])
                Pi=np.array([0.,a*math.cos(half)/b,0.])
                G=np.array([0.,0.,-a*math.sin(half)/b])
                raw.append(float(-2*b*b*(N @ np.cross(Pi,G))/a**2))
            rows.append(dict(delta=delta,n=n,Y=ys,raw=raw))
    return dict(a=a,q=q,coeffs=coeffs,theory=-5*q*q*s*c,points=points,
                basis=[predict(*r) for r in points],rows=rows)
