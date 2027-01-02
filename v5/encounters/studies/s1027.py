import json
from pathlib import Path
import numpy as np
from math import pi
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def weighted(beta,tau):
    # C^2 after extension by zero. Degree at most 14 in each coordinate.
    z,q=leggauss(8)
    t,x,y,w=np.meshgrid(z,z,z,z,indexing='ij')
    a=np.stack([t,x,y,w])
    lengths=np.array([.6,.5,.75,.9])
    weights=np.prod(lengths)*np.einsum('i,j,k,l->ijkl',q,q,q,q)
    v=np.prod((1-a*a)**3,axis=0)
    L=lengths[:,None,None,None,None]
    dv=-6*a*v/((1-a*a)*L)
    ddv=(-6+30*a*a)*v/((1-a*a)**2*L**2)
    T,X,Y,Z=a*L
    T=T+.21
    X=X+2.7
    r2=X*X+Y*Y+Z*Z
    S=-ddv[0]+np.sum(ddv[1:],axis=0)+tau*tau*(r2-beta**2*T*T)*v
    B=-tau*(2*(beta*T*dv[0]+X*dv[1]+Y*dv[2]+Z*dv[3])+(3+beta)*v)
    rhs=4*tau*(np.sum(dv[1:]**2,axis=0)-beta*dv[0]**2+tau**2*(r2-beta**3*T*T)*v*v)
    def integral(f):
        return float(np.sum(weights*f))
    k=.5*(1+beta)
    strong=integral(rhs+4*tau*k*S*v)
    direct=integral(2*S*B)
    diff=integral((S+B)**2+4*(tau*k*v)**2)-strong
    return [beta,tau,abs(direct-integral(rhs))/max(1.,abs(direct)),
            abs(diff-integral((S-2*tau*k*v)**2+B**2))/max(1.,abs(diff)),strong,diff]

def shift():
    out=[]
    for T,a,b in ((1.3,1.1,.8),(1.,2.,1.4),(1.,1.4,2.),(2.,.9,1.1)):
        tc=(T*T+a*a-b*b)/(2*T)
        f=a*a-tc*tc
        lam=a/(a+b)
        val=(1-lam)*a*a+lam*b*b-lam*(1-lam)*T*T
        out.append([tc,abs(f-(b*b-(T-tc)**2)),abs(val-a*b*(1-(T/(a+b))**2))])
    return out

def pulse(n):
    w=.35
    T=3.
    r=1.
    def g(x):
        z=x/w
        den=np.maximum(.001,1-z*z)
        f=np.where(abs(z)<1,np.exp(1-1/den),0.)
        return x*f,(1-2*z*z/den**2)*f
    def state(t,x):
        return np.array(g(t-x))+np.array(g(t-x-T))
    x=np.arange(-n,n)/n
    t=np.arange(3*n)/n
    early=state(0.,x)
    late=state(T,x)
    mid=state(T/2,x)
    err=float(np.max(abs(late-early)))
    C=pi*np.sum((r*r-x*x)*early[1])/n
    check=-2*pi*np.sum(x*early[0])/n
    ref=np.sum(g(x)[1]**2)/n
    flow=[]; charges=[]
    for v in (-.87,-.25,0.,.25,.87):
        f=state(t,r*v)[1]
        flow.append(float(v*np.sum(f*f)/n))
        charges.append(float(v*np.sum(f)/n))
    return [n,err,float(np.max(abs(mid))),float(C),float(abs(C-check)),
            max(abs(v) for v in charges),float(abs(sum(flow))),float(ref),
            max(abs(f-v*ref) for f,v in zip(flow,(-.87,-.25,0.,.25,.87)))]

def compute_data():
    return dict(weight=[weighted(.32,.72),weighted(.85,3.8)],
                shift=shift(),pulse=[pulse(256),pulse(512)])

replay_data = compute_data
