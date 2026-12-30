from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

def sample(n):
    k,g=.1,.25
    nodes,weights=roots_legendre(n)
    def grid(a,b):
        return a+(nodes+1)*((b-a)/2),weights*((b-a)/2)
    def integ(f,a=-1.,b=1.):
        if b<=a: return 0.
        x,h=grid(a,b)
        return float(h @ f(x))
    def bump(x):
        return np.exp(2.-2./(1.-x*x))
    norm=integ(bump)
    def m(x): return bump(x)/norm
    def dm(x): return -4*x*m(x)/(1-x*x)**2
    m2=integ(lambda x:m(x)**2)
    mu=integ(lambda x:x*x*m(x)**2)/m2
    def poly(x): return k*x*(x*x-3*mu)
    root=np.sqrt(3*mu)
    cuts=[-1.,-root,0.,root,1.]
    parts=list(zip(cuts,cuts[1:]))
    chosen=[(a,b) for a,b in parts if poly((a+b)/2)<0]
    common=sum(integ(lambda x:-m(x)*poly(x),a,b) for a,b in chosen)
    def loss(h):
        outer=[]
        for a,b in chosen:
            lo,hi=max(-1.,a-h),min(1.,b+h)
            if outer and outer[-1][1]>=lo: outer[-1]=(outer[-1][0],hi)
            else: outer.append((lo,hi))
        def cost(x): return m(x)*(1+poly(x))
        return (sum(integ(cost,a,b) for a,b in outer)
                -sum(integ(cost,a,b) for a,b in chosen))
    bounds=[dict(width=r,direct=common-loss(1/r),bound=common-6*(1+4*k)*m(0.)/r)
            for r in (1,65536)]
    u,U=np.concatenate([np.array(grid(a,b)) for a,b in parts],axis=1)
    u=u[:,None]
    v,V=grid(-1.,1.)
    def total(y): return float(U @ y @ V)
    A=m(u)*m(v)
    Ax=dm(u)*m(v)
    Az=m(u)*dm(v)
    def arrival(t,h):
        d=(1+t*poly(u)+h*g*v)/2
        return (A*d,Ax*d+A*t*1.5*k*(u*u-mu),Az*d+A*h*g/2)
    B,Bx,Bz=arrival(1,1)
    def kick(dx,dz): return [total(A*dx),total(A*dz)]
    free_x=total(A*(Ax*(1+k*u+g*v)/2+A*k/2))
    rows=[]
    for sign in (-1,1):
        C,Cx,Cz=arrival(sign,-1)
        low=[np.zeros_like(A),B,B+C]
        high=[l+A for l in low]
        def overlap(*ids):
            lo=np.maximum.reduce([low[i] for i in ids])
            hi=np.minimum.reduce([high[i] for i in ids])
            return total(np.maximum(hi-lo,0.))
        rows.append(dict(sign=sign,work=[total(A),total(B),total(C)],
                         both=[overlap(0,1),overlap(1,2),overlap(0,1,2)],
                         first=kick(Bx,Bz),second=kick(Cx,Cz)))
    x=root/2
    start=1.+poly(x)/2
    ranks=[start,start-(1+poly(x))/2,start-1-poly(x)]
    def F(s): return integ(m,s,1.)
    s=[brentq(lambda y:F(y)-r,-1,1) for r in ranks]
    lower=(1+poly(x))/(2*m(0.))
    # Leading coefficient with the longitudinal factor f^2 removed.
    z=.05
    a=np.sqrt(m(x)*m(z))
    az=.5*m(x)*dm(z)/a
    phase=np.arange(32)*2*np.pi/32
    sn,cs=np.sin(phase),np.cos(phase)
    checks=[]
    for h in (1,-1,0):
        fac=(1+poly(x)+h*g*z)/2
        d=a*a*fac
        dz=2*a*az*fac+a*a*h*g/2 if h else 0.
        vt,vz=a*cs,az*sn
        wt,wz=d*a*sn,-(dz*a+d*az)*cs
        shift=d*a*az*np.cos(2*phase)
        raw=-vt*wz-wt*vz
        out=raw-shift
        checks.append(dict(h=h,error=np.max(np.abs(out-a*a*dz*cs**2)),
                           mean=out.mean(),expected=a*a*dz/2,
                           shift=np.max(np.abs(shift)),peak=np.max(np.abs(out))))
    return dict(n=n,mu=mu,I=common,bounds=bounds,rows=rows,kick=g*m2*m2/4,
                free=free_x,free_expected=k*m2*m2/4,coordinate=x,
                lower=lower,ranks=ranks,s=s,residual=max(abs(F(y)-r) for y,r in zip(s,ranks)),
                local=checks)

def compute():
    return dict(L=10,k=.1,g=.25,samples=[sample(n) for n in (48,80,120)])
