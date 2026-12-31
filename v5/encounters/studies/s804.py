"""804. Quadrature of the off-support kernel and constructive convex decomposition."""
import json
from pathlib import Path
from fractions import Fraction
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def quad(n):
    u,w=np.polynomial.legendre.leggauss(n)
    r=(1+u)/4
    vol=np.pi*r*r*w
    psi=np.exp(1-1/(1-4*r*r))
    psi/=psi @ vol
    prob=vol*psi
    G=8*(prob @ psi)
    # Condition on both radii and on the angle between their vectors.
    # Their difference has independent uniform direction given its length.
    R=np.sqrt(r[:,None,None]**2+r[None,:,None]**2-
              2*r[:,None,None]*r[None,:,None]*u)
    wt=prob[:,None,None]*prob[None,:,None]*w/2
    kernel=[]
    for gap in range(2,15,2):
        avg=np.zeros_like(R)
        for t,weight in zip(u,w):
            z=gap+t*R
            d2=z*z+(1-t*t)*R**2
            avg+=weight*(1-3*z*z/d2)/(8*np.pi*d2**1.5)
        kernel.append(float(np.sum(avg*wt)))
    rows=[]
    for label in ('--++++--','-+-++-+-'):
        sig=[1 if c=='+' else -1 for c in label]
        start=[]
        a,b=.6,.8
        for eps in (1/128,1/256):
            pi=eps*np.outer(sig,psi)
            v=pi/np.sqrt(1+pi**2)
            vel=(a+v)/(1+a*v)
            h=1/np.sqrt(1-vel**2)
            q=vel*h
            W=(h-a*q-b) @ vol
            Q=(q-a/b) @ vol
            ref=b*8*((eps**2*psi**2/(1+np.sqrt(1+eps**2*psi**2))) @ vol)
            centers=np.arange(-7,8,2)
            start.append([float(x) for x in (W.sum(),Q.sum(),ref,W @ centers,Q @ centers,
                                              np.ptp(W),np.linalg.norm(np.zeros_like(vel)*q))])
        cross=sum(2*sig[i]*sig[j]*kernel[j-i-1] for j in range(8) for i in range(j))/G
        direct=sum(Fraction(sig[i]*sig[j],(j-i)**3) for j in range(8) for i in range(j))
        def lags(s):
            return sum(Fraction(sum(x*y for x,y in zip(s,s[k:])),k**3) for k in range(1,8))
        rows.append(dict(label=label,pair=str(direct),
                         lags=[str(lags(s)) for s in [sig,sig[::-1],[-x for x in sig]]],
                         start=start,M=[1/3-cross/2,1/3-cross/2,1/3+cross],
                         isolated=[1/3]*3))
    return dict(n=n,G=float(G),kernel=kernel,rows=rows)

def split(H):
    vals,U=np.linalg.eigh(H)
    if min(vals)<-1e-10:
        return None
    good=vals>1e-10
    R=U[:,good]*np.sqrt(vals[good])
    if R.shape[1]==1:
        return [[1.,(R[1:,0]/R[0,0]).tolist()]]
    # Work in the span of two columns. Two trace constraints on three entries.
    X=R[:,:2]
    def traceform(Y):
        u,v=Y.T
        return [u @ u,2*(u @ v),v @ v]
    _,_,V=np.linalg.svd([traceform(X[:1]),traceform(X[1:])])
    a,b,c=V[-1]
    T=np.array([[a,b],[b,c]])
    lo,hi=np.linalg.eigvalsh(T)
    if not (lo < 0 < hi): raise ValueError("numerical condition in study 804")
    left,right=-1/hi,-1/lo
    out=[]
    for t,weight in [(left,right/(right-left)),(right,-left/(right-left))]:
        for w,u in split(H+t*(X @ T @ X.T)):
            out.append([float(w*weight),u])
    return out

def compute():
    u,w=np.polynomial.legendre.leggauss(96)
    r=(1+u)/4
    psi=np.exp(1-1/(1-4*r*r))
    vol=np.pi*r*r*w
    high=8*((psi**2) @ vol)/(psi @ vol)**2
    cases=[]
    R=np.array([[1.,-2,2],[2,2,1],[-2,1,2]])/3
    for v in ([0.,0.,0.],[.2,-.4,.4]):
        m=np.array(v)
        for diag in ([1/3]*3,[.6,.3,.1],[.75,.25,0],[1.,0,0],[.8,.3,-.1]):
            D=(1-m @ m)*R @ np.diag(diag) @ R.T
            H=np.outer(np.r_[1,m],np.r_[1,m])
            H[1:,1:]+=D
            cases.append(dict(m=v,d=diag,H=H.tolist(),atoms=split(H)))
    return dict(high=float(high),shell=[quad(24),quad(48)],cases=cases)
