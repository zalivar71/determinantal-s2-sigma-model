"""805. Determinant, area, rounded slopes and time budget checks."""
import json
from pathlib import Path
import math
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jets():
    out=[]
    for n in (-1.,-.7,0.,.4,1.):
        K=np.array([0.,math.sqrt(1-n*n)])
        for s in (-.8,0.,.6):
            c=math.sqrt(1-s*s)
            for scale in (.3,3.):
                G=scale*np.array([[.25,.4+n,.6],[-.2,.53,.9-n]])
                pi=np.array([.7+n,.1-2*s])
                C=np.eye(2)+G @ G.T
                h=math.sqrt(np.linalg.det(C)+pi @ C @ pi)
                v=C @ pi/h
                A=C-np.outer(v,v)
                d=math.sqrt(np.linalg.det(A))
                rec=d*np.linalg.solve(A,v)
                hh=d+v @ rec
                S=-G.T @ rec
                B=np.cross(G[0],G[1])
                Z=G[:,2]
                r=hh-c*(1+S[2])-s*(K @ (rec+Z))
                diff=np.r_[1+S[2]-h*c,pi+Z-h*s*K,G[:,:2].ravel(),B,S[:2]]
                err=max(np.linalg.norm(rec-pi),abs(hh-h),
                        abs(r-diff @ diff/(2*h)-.5*h*(s*n)**2))
                out.append([float(x) for x in (n,s,scale,err,r,2*h*r,
                            np.linalg.norm(v+c*Z-s*K)**2,np.sum(G[:,:2]**2))])
    return out

def area(m,sign):
    u,w=np.polynomial.legendre.leggauss(m)
    f=np.exp(1-1/(1-u*u))
    df=-2*u*f/(1-u*u)**2
    x,y,z=u[:,None,None],u[None,:,None],u[None,None,:]
    F=f[:,None,None]*f[None,:,None]*f[None,None,:]
    lengths=(.5,.5,1.1)
    grad=np.stack([df[:,None,None]*f[None,:,None]*f[None,None,:]/lengths[0],
                   f[:,None,None]*df[None,:,None]*f[None,None,:]/lengths[1],
                   f[:,None,None]*f[None,:,None]*df[None,None,:]/lengths[2]])
    n=.6*F
    dn=.6*grad
    phi=sign*z*F
    dp=sign*z*grad
    dp[2]+=sign*F/lengths[2]
    h=np.sqrt(1-n*n)
    N=np.stack([h*np.cos(phi),h*np.sin(phi),n])
    G=np.stack([-n/h*dn*np.cos(phi)-h*np.sin(phi)*dp,
                -n/h*dn*np.sin(phi)+h*np.cos(phi)*dp,dn],axis=-1)
    vol=w[:,None,None]*w[None,:,None]*w[None,None,:]*math.prod(lengths)
    X=np.sum((N[0]*G[2,...,1]-N[1]*G[2,...,0])*vol)
    Y=-np.sum(n*(lengths[0]*x*(dp[0]*dn[2]-dp[2]*dn[0])+
                 lengths[1]*y*(dp[1]*dn[2]-dp[2]*dn[1]))*vol)
    return [m,sign,float(X),float(Y)]

def slopes(Q):
    p0=.5
    C=.75+Q
    D=math.hypot(1+p0,C)
    c,s=(1+p0)/D,C/D
    d=c*math.sqrt(p0/(1+p0*s*s))
    t,w=np.polynomial.legendre.leggauss(48)
    data=[]
    for frac in [0.,1/4,1/16,1/64]:
        # Linear ramps use the uniform distribution between the two slopes.
        x=d*np.r_[-1.,1.,t]
        wt=np.r_[1-frac,1-frac,frac*w]/2
        q=(s-c*x)/(c+s*x)
        if frac:
            U=np.array([np.ones_like(x),x])
            mat=np.array([wt,-wt*x])
            q+=np.linalg.solve(mat @ U.T,np.array([C,p0])-mat @ q) @ U
        H=np.sqrt((1+x*x)*(1+q*q))
        data.append([float(v) for v in (frac,wt @ q-.75,-wt @ (q*x),wt @ H-1.25-.6*Q,
                                         wt @ H-D)])
    return dict(Q=Q,d=d,rows=data)

def gap(p0,Q):
    a,b=.6,.8
    L=.8
    D=math.hypot(1+p0,.75+Q)
    F=D-1/b-a*Q
    s=(.75+Q)/D
    k=abs(s-a)
    B=k/(2*L+1+k*L)
    mu=1-L
    g=mu*B**2/(math.sqrt(D**2+2*mu*B**2)+D)
    trials=[]
    if k>1e-14:
        for delta in [g/2,g,2*g]:
            limit=math.sqrt(2*(D+delta)*delta/mu)
            denom=k-(1+k*L)*limit
            trials.append([delta,2*L*limit/denom if denom>0 else None])
    return dict(p=p0,Q=Q,F=F,s=s,extra=g,trials=trials)

def compute():
    return dict(jets=jets(),area=[area(n,s) for n in (32,64) for s in (1,-1)],
                profiles=[slopes(q) for q in (-1.,0.,.375,1.)],
                budgets=[gap(p0,q) for p0 in (0.,.5) for q in (-1.,0.,.375,1.)])
