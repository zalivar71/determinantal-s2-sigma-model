"""801. Algebra, finite integrals and a Fourier check, no time evolution."""
import json
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parents[1]
pi=np.pi

def encode(d):
    return json.dumps(d,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jets(a):
    b=np.sqrt(1-a*a)
    err=[]
    stress=[]
    for v in (-.77,-.21,0.,.42,.84):
        for size in (0.,.03,.6,3.):
            for sign in (-1,1):
                X=size*np.array([.7,.3,sign])
                d0=np.sqrt(1+X @ X-v*v)
                h0=(1+X @ X)/d0
                tilt=-a*X/(1+a*v)
                u=(a+v)/(1+a*v)
                Y=b*X/(1+a*v)
                d=np.sqrt(1+Y @ Y-u*u)
                q=u/d
                h=d+u*q
                w=h-a*q-b
                j=-(u-a)*Y/d
                P=-(q-a/b)*Y
                T=(1-d0)*np.eye(3)+np.outer(X,X)/d0
                err.extend([abs(d-b*d0/(1+a*v)),abs(w/b-(h0-1+v*X @ tilt/d0)),
                            abs((q-a*h)/b-(v+X @ tilt)/d0),
                            np.linalg.norm(P+v*X/d0+T @ tilt),
                            np.linalg.norm(j+b*b*v*X/(d0*(1+a*v))),
                            max(0.,b*np.linalg.norm(P)-w)])
    for u in (-.5,a,.9,1.3):
        for g in (0.,.1,2.):
            if 1+g*g<=u*u:
                continue
            for l in (0.,.2,3.):
                G=np.array([[g,0.,0.],[0.,0.,l]])
                V=np.array([u,0.])
                M=np.eye(2)+G @ G.T-np.outer(V,V)
                d=np.sqrt(np.linalg.det(M))
                L=d*np.linalg.inv(M)
                z=G[:,2]
                raw=b-d+z @ L @ z
                fixed=raw-a*(u-a)/b
                stress.append(fixed)
                err.extend([abs(fixed-((1-a*u)/b-np.sqrt((1+g*g-u*u)/(1+l*l)))),
                            abs(z @ L @ (V-np.array([a,0.]))),abs(z @ L @ V)])
                if not g:
                    err.append(max(0.,-fixed))
    shifts=[]
    for lam in (-3/a,-a,0.,3/a):
        Q=(lam+a)/(b*b)
        shift=(b*Q-a/b)*a*b/2
        shifts.append(float(shift))
        err.append(abs(shift-a*lam/2))
    return dict(a=a,err=float(max(err)),signs=[float(min(stress)),float(max(stress))],shifts=shifts)

def profile(s):
    v=4*s-2
    h=np.zeros_like(s)
    k=np.abs(v)<1
    den=1-v[k]**2
    h[k]=np.exp(1-1/den)
    dh=np.zeros_like(h)
    dh[k]=-8*v[k]*h[k]/den**2
    phase=np.exp(2j*pi*s)
    return h*phase,(dh+2j*pi*h)*phase

def quad(n):
    x,w=np.polynomial.legendre.leggauss(n)
    r=(1+x)/2
    a=1-r*r
    A=np.exp(1-1/a)
    D=A*(4/a**2+8*r*r/a**3-4*r*r/a**4)
    avg=lambda h: float(pi*np.dot(w,r*h))
    C=avg(A*D)
    C2=avg((2*r*A/a**2)**2)
    a0,a4=avg(A**2),avg(D**2)
    s=.5+x/4
    u,du=profile(s)
    integ=lambda h: float(np.dot(w,h)/4)
    m=-integ(u.imag*du.real)
    dm=pi*integ(abs(u)**2)
    rev=-integ(u.conj().imag*du.conj().real)
    F,H=integ(du.real**2),integ(du.imag**2)
    M=m*C
    high=((pi*np.sqrt(a0*C)+2*a0)*F+pi*np.sqrt(C*a4)*H)/4
    low=C**1.5/np.sqrt(a4)*integ(u.real**2)/(3*pi)
    R=2*max(high/M,M/low)
    return dict(n=n,C=C,A0=a0,A4=a4,C2=C2,mean=avg(D),m=m,dm=dm,rev=rev,M=M,
                R=float(R),near=float(high/R),far=float(low*R),upper=[pi*F/2,pi*H/2])

def freq(length):
    n=128*length
    x=np.abs(np.arange(n)-n//2)/128
    k=2*pi*np.abs(np.fft.fftfreq(n,1/128))
    c=np.exp(2.)
    rows=[]
    for move in (0.,c):
        t=np.maximum(x-move,1.)
        u,_=profile(np.log(t)/2)
        vals=[]
        for y in (u.real,u.imag):
            d=float(np.dot(k,abs(np.fft.fft(y,norm='ortho'))**2)/128)
            gap=float(np.sum(y*y*(1/t-1/(2*c+t)))/(128*pi)) if move else 0.
            vals.append([d,gap])
        rows.append(vals)
    return dict(length=length,rows=rows)

def compute():
    return dict(jets=[jets(a) for a in (1/3,.6,.8)],quad=[quad(n) for n in (128,256)],
                freq=[freq(n) for n in (512,1024)])
