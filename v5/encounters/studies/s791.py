"""One simultaneous velocity layer. Check the two retarded contractions."""
from pathlib import Path
import numpy as np
import json

p=Path(__file__).resolve().parents[1]

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def velocity(q):
    y=q-2
    h=np.maximum(1-y*y,1e-10)
    v=np.exp(-1/h)
    w=2*y/h**2
    return v,-v*w,v*(w*w-2/h**2-8*y*y/h**3)

def sample(n):
    z,w=np.polynomial.legendre.leggauss(n)
    intervals=[(-3,-1),(-1,0),(0,1),(1,3)]
    s=np.concatenate([(a+b+(b-a)*z)/2 for a,b in intervals])
    weights=np.concatenate([w*(b-a)/2 for a,b in intervals])
    def profiles(u):
        a=np.maximum(abs(u),1)[:,None]
        q=(a+3+(3-a)*z)/2
        work=w*(3-a)/2*q*velocity(q)[0]
        return work.sum(axis=1)/2, (work*(q*q-u[:,None]**2)).sum(axis=1)/4
    F,R=profiles(s)
    v,v1,v2=velocity(abs(s))
    v1*=np.sign(s)
    d=-s*v/2
    dd=-(v+s*v1)/2
    ddd=-(2*v1+s*v2)/2
    Q=-s*F
    q1=-F-s*d
    q2=-2*d-s*dd
    q3=-3*dd-s*ddd
    C={k:np.zeros_like(s) for k in range(4,9)}
    for m,u,du,ddu in [(1,Q,q1,q2),(2,R,Q,q1)]:
        C[m+3]+=2*F*d*u
        C[m+4]+=F**2*u-m*(m+1)*d**2*u-2*m*F*d*du-F**2*ddu
        C[m+5]+=-2*m*(m+1)*F*d*u-2*m*F**2*du
        C[m+6]+=-m*(m+1)*F**2*u
    A=16*(weights @ (F*d*d))
    B=-8/9*(weights @ F**3)
    def tail(t,f=F,df=d):
        r=(t-s)/2
        return weights @ (f*df*df/r**4-2*f**3/(3*r**6))
    def probe(t):
        r=(t-s)/2
        wt=d/r
        wr=-d/r-F/r**2
        wtt=dd/r
        wtr=-dd/r-d/r**2
        wrr=dd/r+2*d/r**2+2*F/r**3
        # Directly contract the time and space derivatives before any integrations by parts.
        rawT=weights*r/2*(wt*wt*wtt-2*wt*wr*wtr+wr*wr*wrr)
        def source(h):
            f,f1=F+h*d,d+h*dd
            q,p1,p2=Q+h*q1,q1+h*q2,q2+h*q3
            a=R+h*Q
            u=f1/r
            b=-f1/r-f/r**2
            j=q/r+a/r**2
            jtt=p2/r+p1/r**2
            jtr=-p2/r-2*p1/r**2-2*q/r**3
            jrr=p2/r+3*p1/r**2+6*q/r**3+6*a/r**4
            return (b*b-u*u)*j-u*u*jtt+2*u*b*jtr-b*b*jrr
        J=source(1e-20j)
        rawL=weights/6*(J.real+r*J.imag/1e-20)
        T=tail(t)
        L=weights @ sum((3-k)/12*c/r**k for k,c in C.items())
        return dict(t=t,T=T,L=L,rawT=rawT.sum(),rawL=rawL.sum(),
                    frontT=rawT[s<0].sum()/T,frontL=rawL[s<0].sum()/L,
                    speed=weights @ (-2*F*d*d/r**5+2*F**3/r**7),
                    second=weights @ (5*F*d*d/r**6-7*F**3/r**8),
                    ratioT=t**4*T/A,ratioL=t**4*L/B)
    k=(tail(16)+tail(24))/2
    def locate(f,df):
        lo,hi=16.,24.
        for _ in range(52):
            mid=(lo+hi)/2
            if tail(mid,f,df)>k:
                lo=mid
            else:
                hi=mid
        return (lo+hi)/2
    # Leading coefficient of the field at time 5. All q>=0 here lie within the shell.
    u=5-s
    r0=np.maximum(abs(s),1.)
    # Integrate w(5,u) directly over the initial velocity sphere.
    q=(r0[:,None]+3+(3-r0[:,None])*z)/2
    w5=(velocity(q)[0]*q*w).sum(axis=1)*(3-r0)/(4*u)
    Fhat=u*w5
    # Reconstruct the derivative from the spatial samples alone, panel by panel.
    # The nodes are roots of the Legendre polynomial.
    bary=(-1.)**np.arange(n)*np.sqrt((1-z*z)*w)
    delta=z[:,None]-z
    np.fill_diagonal(delta,1)
    mat=(bary[None,:]/bary[:,None])/delta
    np.fill_diagonal(mat,0)
    np.fill_diagonal(mat,-mat.sum(axis=1))
    dhat=np.concatenate([(2/(b-a))*(mat @ panel) for panel,(a,b) in zip(np.split(Fhat,4),intervals)])
    R0=profiles(np.array([0.]))[1][0]
    den=weights @ (np.maximum(s,0)*Fhat)
    def angular(sig):
        m,a=np.polynomial.legendre.leggauss(8)
        return 3*25*(a @ (m*(sig*m*R0/25)))/2/den
    theta=(z+1)*np.pi/2
    h=2+z
    U=velocity(h)[0]
    W=np.stack([U,h*np.cos(theta)*U],axis=1)
    # Coefficient in epsilon, with sigma represented by a unit factor for this identity.
    err=np.max(abs((W*W).sum(axis=1)-(U*np.sqrt(1+(h*np.cos(theta))**2))**2))
    return dict(n=n,A=A,B=B,k=k,root=locate(F,d),prediction=locate(Fhat,dhat),
                angular=[angular(sig) for sig in (-1.,0.,1.)],mechanical=err,
                probes=[probe(t) for t in (16.,20.,24.,256.,512.)])

def compute():
    return dict(rows=[sample(n) for n in (48,96,144)])
