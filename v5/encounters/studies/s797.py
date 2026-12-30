"""Initial jets and limiting wave for 797. No nonlinear time stepping."""
from pathlib import Path
import numpy as np
import json

p=Path(__file__).resolve().parents[1]
a=.5
b=np.sqrt(1-a*a)
d0=.5
I=np.eye(3)
e=I[2]

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def shell(t):
    if t<=1. or t>=2.:
        return 0.
    return np.exp(4-1/((t-1)*(2-t)))

def phi(x):
    return np.exp(-.2/(x*x-.8)) if x*x>.8 else 0.

def angles(m):
    r,w=np.polynomial.legendre.leggauss(m)
    lo=np.sqrt(.8)
    x=lo+(1-lo)*(1+r)/2
    W=w*(1-lo)/2
    val=np.array([phi(u) for u in x])
    return x,W,val

X,W,Y=angles(192)
norm=sum(W*Y*(3*X**2-1)/2)
avg=sum(W*Y)/norm

def series(m,gamma):
    x,w,angular=angles(m)
    az=np.arange(16)*2*np.pi/16
    A=x[:,None]**2-(1-x[:,None]**2)*np.cos(az)**2
    weights=w[:,None]*angular[:,None]/(16*norm)
    def wave(t):
        return t*np.sum(weights*(t*t*A+gamma*d0))*shell(t)/t**3 if t else 0.
    def formula(t):
        return shell(t)*(1+gamma*d0*avg/t**2) if t else 0.
    grid=np.linspace(.5,2.5,129)
    gap=max(abs(wave(t)-formula(t)) for t in grid)
    roots=[]
    for lo,hi in [(1.,1.5),(1.5,2.)]:
        sig=np.sign(d0-wave(lo))
        for _ in range(54):
            mid=(lo+hi)/2
            if (d0-wave(mid))*sig>0:
                lo=mid
            else:
                hi=mid
        roots.append((lo+hi)/2)
    return dict(m=m,gamma=gamma,roots=roots,err=float(gap),
                values=[[float(d0+sign*wave(t)) for t in (.5,1.5,2.5)] for sign in (1,-1,0)])

def jet(ell,s,sigma,xi):
    gamma,mu=1/32,1/16
    R=np.linalg.norm(xi)
    beta=shell(R)*phi(xi[0]/R)/norm/R**3
    x,y,z=xi
    U=x*x-y*y+gamma*d0
    V=mu*z
    du=np.array([2*x,-2*y,0.])
    dv=np.array([0.,0.,mu])
    D=np.sqrt(1-ell**4*U*U-ell**2*V*V)
    N=np.array([ell**2*U,ell*V,s*D])
    B=ell**2*U*du+V*dv
    G=np.stack([ell*du,dv,-s*ell*B/D])
    C=I+G @ G.T
    Z=e-N*N[2]
    K=np.cross(e,N)
    speed=-s*sigma*gamma*beta/ell*C @ Z
    det=np.sqrt(np.linalg.det(C-np.outer(speed,speed)))
    L=det*np.linalg.inv(C-np.outer(speed,speed))
    Pi=L @ speed
    h=det+Pi @ speed
    q=K @ Pi
    w=h-a*q-b
    S=-G.T @ Pi
    j=-G.T @ L @ np.cross(I,N).T
    J=S-a*j[:,2]
    stress=G.T @ L @ G+(1-det)*I
    E=np.column_stack((speed,G))
    g=np.diag([-1.,1.,1.,1.])+E.T @ E
    tensor=np.diag([-1.,1.,1.,1.])-det*np.linalg.inv(g)
    predicted=sigma*gamma*beta*(D*np.array([U,V])+np.array([du @ B,dv @ B])/D)
    gap=max(abs(q),abs(N @ Pi),abs(N @ speed),abs(h-tensor[0,0]-1),
            max(abs(tensor[0,1:]-S)),np.max(abs(tensor[1:,1:]-stress)),
            max(abs(C @ Pi/h-speed)),max(abs(predicted-speed[:2]/[ell,1.])))
    return np.r_[h,q,w,det,L.ravel(),j.ravel(),stress.ravel()],S,J,float(gap),N[2]*G[2],speed

def data(ell):
    rows=[]
    for s in (1,-1):
        gap=0.
        differences=[]
        for t in [1.35,1.5,1.65]:
            xi=t*np.array([np.sqrt(.94),np.sqrt(.02),np.sqrt(.04)])
            A,S,J,g,grad,V=jet(ell,s,1,xi)
            B,T,K,h,_,v=jet(ell,s,-1,xi)
            gap=max(gap,g,h,max(abs(A-B)),max(abs(V+v)))
            differences.append([float(np.linalg.norm(S-T)),float(np.linalg.norm(J-K)),
                                float(2*grad @ (J-K)),float(V @ V)])
        at_line=np.array([0.,np.sqrt(d0/32),0.])
        off=jet(ell,s,0,xi)
        line=jet(ell,s,1,at_line)
        gap=max(gap,np.linalg.norm(off[-1]),np.linalg.norm(line[-1]))
        rows.append(dict(s=s,err=float(gap),diff=differences))
    return dict(ell=ell,cases=rows)

def history():
    saved=json.loads((Path(__file__).with_name('s796.json')).read_text())
    out=[]
    for n in (2,3):
        m=[r['checks'][0]['matrix'] for r in saved['rows'] if r['mode']=='D' and r['m']==256 and r['n']==n]
        out.append(dict(n=n,plus=[m[0]]*3,minus=[m[0],m[1],m[0]]))
    return out

def compute():
    return dict(norm=float(norm),mean=float(avg),wave=[series(m,g) for m in (64,128) for g in (1/16,1/32,1/64)],
                start=[data(l) for l in (1/32,1/64)],history=history())
