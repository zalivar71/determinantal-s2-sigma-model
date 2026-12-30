import json
import math
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre,expit
from scipy.optimize import brentq

def encode(d):
    return json.dumps(d,sort_keys=True,ensure_ascii=False,allow_nan=False,indent=2)+'\n'

a=.75
b=math.sqrt(1-a*a)

def bath(V,H):
    s=H/V
    return V*(math.hypot(1.,a/b+s)-1/b-a*s)

def quadrature(n):
    u,w=roots_legendre(n)
    r=np.r_[(u+1)*.5,(u+3)*.5][:,None]
    weights=(np.tile(w,2)[:,None]*r**2)*(math.pi*w)
    def integ(f):
        return float(np.sum(f*weights))
    r0=r[:n]
    f=np.exp(-r0**2/(1-r0**2))
    df=np.r_[-2*r0*f/(1-r0**2)**2,np.zeros_like(r0)]
    z=r[n:]-1
    chi=expit(1/z-1/(1-z))
    dc=-chi*(1-chi)*(1/z**2+1/(1-z)**2)
    chi=np.r_[np.ones_like(r0),chi]
    dc=np.r_[np.zeros_like(r0),dc]
    perp=np.sqrt(1-u**2)
    x,y=df*u,df*perp
    X,Y=chi+r*dc*u*u,r*dc*u*perp
    def sums(x,y):
        S=np.sqrt(b*b+x*x+y*y)
        return np.array([integ(S-b),-a*integ(x/S),a*integ(1/S-1/b)])
    S=np.sqrt(b*b+x*x+y*y)
    A=integ(df**2/S)
    L=integ(1/b-1/S+x*x/S**3)
    M=integ(x*x*(1+df*df)/S**3)
    T=(a*L)**2/(2*M)
    rows=[]
    for mult in (.5,2.):
        c=(L/2-mult*T)/A
        for e in (.0625,.03125,.015625,.0078125):
            gx=e*X+c*e**2*x
            gy=e*Y+c*e**2*y
            j,l=x+gx,y+gy
            W,P,Q=map(float,sums(x,y)+sums(gx,gy))
            W0,P0,Q0=map(float,sums(j,l))
            D=1+j*j+l*l
            def state(v):
                U=a-v*j
                R=np.sqrt(D-U*U)
                p=U/R
                return v*P+integ(R-b)-W, -integ(j*p)-P
            v0=-e*a*L/M
            left=2*v0
            margin=float(np.min(1-(a-left*j)**2/D))
            if not (margin > 0): raise ValueError("numerical condition in study 772")
            v=brentq(lambda t:state(t)[1],left,0.,xtol=1.e-15)
            trial=state(v0)[0]
            lower,residual=state(v)
            U=a-v*j
            p=U/np.sqrt(D-U**2)
            h=np.sqrt(D*(1+p*p))
            actual=integ(h-a*p-b)-W
            H=Q-integ(p-a/b)
            vol=1+H**2*16/(T*e*e)
            rows.append(dict(mult=mult,c=c,eps=e,one=[W,P,Q],joint=[W0,P0,Q0],
                             v=v,v0=v0,margin=min(margin,b*b),residual=residual,
                             gap0=W0-W,defect=P-P0,trial=trial,lower=lower,actual=actual,
                             velocity=float(np.max(np.abs(D*p/h-U))),
                             H=H,volume=vol,with_bath=actual+bath(vol,H),
                             Q_error=integ(p-a/b)+vol*(H/vol)-Q))
    reverse=[]
    for rho in (.125,.0625):
        h,k=rho*x,rho*y
        w1,p1,q1=map(float,sums(h,k))
        gap=-w1
        H=q1
        def total(V):
            return gap+bath(V,H)
        root=brentq(total,1.e-6,1.e3,xtol=1.e-14)
        zeros=np.zeros_like(x)
        disj=sums(np.r_[h[:n],h[:n]*0],np.r_[k[:n],k[:n]*0])
        copy=sums(-.5*h,-.5*k)
        # Disjoint union of two identical integration domains with independent profiles.
        side=sums(h+zeros,k+zeros)+sums(zeros-.5*h,zeros-.5*k)
        joint=sums(.5*h,.5*k)
        singles=sums(h,k)+copy
        reverse.append(dict(rho=rho,gap=gap,H=H,P=p1,ratio=(abs(H)-a*H)/(-gap),
                            root=root,small=total(root/2),at=total(root),large=total(root*2),
                            same=float(sums(2*h,2*k)[0]-2*w1),
                            mismatch=float(np.max(np.abs(joint-singles-[gap,0.,-H]))),
                            separated=float(np.max(np.abs(side-disj-copy)))))
    def isolated(lam):
        p=a/S+lam*x
        root=np.sqrt(1+df*df)
        h=root*np.sqrt(1+p*p)
        v=root*p/np.sqrt(1+p*p)
        return [integ(h-a*p-b),-integ(x*p),integ(p-a/b),
                -integ(x*(v-a))/integ(x*x)]
    isolated_rows=[isolated(lam) for lam in (1.,-1.,.5,-.5)]
    return dict(n=n,A=A,L=L,M=M,T=T,rows=rows,reverse=reverse,isolated=isolated_rows)

def compute():
    return [quadrature(n) for n in (80,160)]
