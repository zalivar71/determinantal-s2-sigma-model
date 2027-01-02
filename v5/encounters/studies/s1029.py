from pathlib import Path
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def shape(i,x,k):
    b=abs(x)
    f=np.zeros_like(x)
    d=np.zeros_like(x)
    if i:
        m=b<1
        a=1/(1-x[m]**2)
        f[m]=np.exp(1-a)
        d[m]=-2*x[m]*a*a*f[m]
    else:
        f[b<=1]=1.
        m=(b>1)&(b<2)
        z=b[m]-1
        # The decreasing flat step exp(-1/(1-z))/(exp(-1/z)+exp(-1/(1-z))).
        a=np.exp(-1/z)
        c=np.exp(-1/(1-z))
        f[m]=c/(a+c)
        d[m]=-np.sign(x[m])*a*c*(z**-2+(1-z)**-2)/(a+c)**2
        d=d*(2-k*x*x/2)-k*x*f
        f=f*(2-k*x*x/2)
    return f,d

def full(n,D,k):
    z,w=leggauss(n)
    layers=[(i,-4.-224*h-11*d*b,1-2*b,3 if i==0 and h else i+1)
            for i,d in ((-1,1),(0,2),(1,6)) for h in (0,1) for b in (0,1)]
    # Columns correspond to the left, central first, right, central second.
    cube=np.zeros((4,4,4))
    for i,c,sign,key in layers:
        for mid in ([0] if i else [-1.5,0,1.5]):
            rad=1. if mid==0 else .5
            x=mid+rad*z
            f,d=shape(i,x,k)
            edges=[np.full(n,-D),np.full(n,D)]
            for j,b,_,_ in layers:
                if i!=j:
                    for edge in ([-1,1] if j else [-2,-1,1,2]):
                        edges.append((b+edge-c-x)/(j-i))
            edges=np.sort(edges,axis=0)
            for left,right in zip(edges,edges[1:]):
                width=(right-left)/2
                h=left[:,None]+width[:,None]*(1+z)
                # Full derivative at h=D*mu, including intervals with a single wave.
                grad=np.zeros((4,n,n))
                grad[key]=sign*d[:,None]
                for j,b,s,l in layers:
                    if i==j:
                        continue
                    u=c-b+x[:,None]+(j-i)*h
                    if u.min()<2 and u.max()>-2:
                        grad[l]+=s*shape(j,u,k)[1]
                W=(sign*f*w*width*rad)[:,None]*w
                cube[key]+=(grad*W).reshape(4,-1) @ grad.reshape(4,-1).T
    def read(signs):
        return float(-8/D*np.einsum('ijk,i,j,k',cube,signs,signs,signs))
    positive=read([1,1,1,1])
    negative=read([1,-1,1,-1])
    muted=read([1,1,1,-1])
    sub=max(abs(read([a,b,c,b])) for a in (0,1) for b in (0,1) for c in (0,1) if 0<a+b+c<3)
    integral=w @ shape(1,z,k)[0]
    predicted=-12*k*integral**2/D
    return [n,D,k,positive,negative,muted,sub,float(predicted),float(abs(predicted-positive))]

def surfaces():
    dirs=np.vstack((np.eye(3),-np.eye(3)))
    incoming=np.array([.6,0.,.8])
    rows=[]
    for s in (0.,.1,.5,.95,1.-1.e-7,1.):
        b=dirs*(1-s)/(1+s)
        polynomial=(1-b @ incoming)**2
        raw=float((1-s)*(1+s)**2*np.mean(polynomial)/8)
        err=abs(raw-(1-s**3)/6)
        ratio=raw/(1-s) if s!=1 else float(np.mean(polynomial)/2)
        rows.append([s,raw,err,abs(ratio-(1+s+s*s)/6)])
    return rows

def lone(n):
    z,w=leggauss(n)
    f,d=shape(1,z,1)
    first=w @ (f*d*d)
    second=2*w @ ((-f/2)*(-d/4)**2)
    return [n,float(w @ f+2*w @ (-f/2)),float(first+second),float((first+second)/first)]

def compute_data():
    return dict(cube=[full(n,D,k) for n in (24,48,96) for D,k in ((640,1),(880,1),(640,0))],
                surface=surfaces(),lone=[lone(n) for n in (24,48,96)])

replay_data = compute_data
