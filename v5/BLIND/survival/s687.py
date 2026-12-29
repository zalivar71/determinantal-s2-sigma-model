from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre

P=Path(__file__).resolve().parents[1]
pi=np.pi


def encode(obj):
    return json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2,sort_keys=True)+'\n'


def norm(v):
    return np.sqrt(np.sum(v*v,axis=-1))


def height(x,d):
    return x+d*(1-x*x)*(1-3*x*x)


def density(x,d):
    return 1+d*(-8*x+12*x**3)


def theta(x):
    return 2*pi*x-np.sin(2*pi*x)


def rotated(s):
    l=np.sqrt(1-s*s)
    n=np.array([s,l,0.])
    T=np.array([0.,0.,-1.])
    U=np.array([0.,1.,0.])
    return n,T,U


def transport(s,N):
    n,T,U=rotated(s)
    a=theta(np.arange(N+1)/N)
    l=n[1]
    F=np.column_stack((1-l*l*(1-np.cos(a)),s*l*(1-np.cos(a)),-l*np.sin(a)))
    # Integral of the tangent of each geodesic edge, transferred to its end.
    v=np.zeros(3)
    for x,y in zip(F,F[1:]):
        c=x @ y
        v-=(v @ y)/(1+c)*(x+y)
        beta=np.arctan2(norm(y-c*x),c)
        v+=(c*y-x)/np.sinc(beta/pi)
    pred=2*pi*l*(np.sinc(2*s)*T-pi*s*np.sinc(s)**2*U)
    return dict(n=N,s=s,integral=v.tolist(),pred=pred.tolist(),error=float(norm(v-pred)),
                flat=float(norm(np.diff(F,axis=0).sum(axis=0))))


def ode(s):
    # Y in (T,U) at rho=1. RK4 in theta on the nonuniform angular mesh.
    l=-.5*np.sqrt(np.maximum(0.,1-s*s))
    t=np.zeros_like(l)
    u=t.copy()
    for step in np.diff(theta(np.arange(513)/512)):
        x=step*s
        # Apply the integrated cubic polynomial to (l+s*u,-s*t).
        A=step*(1-x*x/6)
        B=step*x*(.5-x*x/24)
        p=l+s*u
        q=-s*t
        t,u=t+A*p+B*q,u+A*q-B*p
    return 2*(t*t+u*u)


def measure(n,kind,d,reflection,lam):
    y,w=roots_legendre(n)
    phi=np.arange(2*n)*pi/n
    z,h=np.broadcast_arrays(y[:,None],phi[None,:])
    a=np.sqrt(1-z*z)
    x=a*np.cos(h)
    b=a*np.sin(h)
    eye=np.stack([x,b,z],axis=-1)
    if kind=='A':
        s=z
        jac=reflection*np.ones_like(z)
        m=(1-z*z)*(1+lam*z)/(1-height(s,d)**2)
    else:
        def poly(x,b,z):
            return np.stack((reflection*x*b*z,x*x-.5*(b*b+z*z),np.sqrt(3)/2*(b*b-z*z)),axis=-1)
        V=poly(x,b,z)
        Dh=np.stack((reflection*(x*x-b*b)*z,-3*x*b,np.sqrt(3)*b*x),axis=-1)
        Dz=np.stack((reflection*x*b*(1-2*z*z/(a*a)),
                     z*((-2*x*x+b*b)/(a*a)-1),-np.sqrt(3)*z*(b*b/(a*a)+1)),axis=-1)
        jac=(V*np.cross(Dh,Dz)).sum(-1)/norm(V)**3
        s=V[:,:,0]/norm(V)
        m=1.
    wt=w[:,None]*(pi/n)
    c=np.clip(height(s,d),-1.,1.)
    H=np.sum(wt*jac*density(s,d))/(4*pi)
    area=wt*(1-c*c)
    i=2*pi*np.sum(area*c)
    A=6*pi*pi*area*m
    E=A.sum()
    vec=np.sum(A[:,:,None]*eye,axis=(0,1))/E
    tensor=(eye.reshape(-1,3).T*A.ravel())@eye.reshape(-1,3)/E
    wake=2*pi*pi*np.sum(area*np.sinc(c)**2)
    # ODE depends only on c^2. The B mesh repeats after half a turn in phi.
    if kind=='A':
        direct=2*n*np.sum(wt*ode(c[:,:1]))
    else:
        direct=2*np.sum(wt*ode(c[:,:n]))
    return dict(n=n,kind=kind,d=d,k=reflection,lam=lam,H=float(H),I1=float(i),E=float(E),
                v=vec.tolist(),stress=tensor.tolist(),M=float(np.sqrt(1-vec @ vec)),
                wake=float(wake),ode=float(direct))


def cap(n,d):
    z,w=roots_legendre(n)
    c=height(z,d)
    y=(np.arange(4*n)+.5)/(4*n)
    speed=2*pi*(1-np.cos(2*pi*y))
    mask=1-(1-c[:,None]**2)*(1-np.cos(theta(y)))<-.9
    A=(1-z*z)*w*(mask@(speed**2))
    E=A.sum()
    v=A @ z/E
    return dict(n=n,d=d,part=float(E/np.sum((1-z*z)*w)/np.sum(speed**2)),v=float(v),
                M=float(np.sqrt(1-v*v)),span=float(np.max(abs(z[mask.any(axis=1)]))))


def compute():
    rows=[]
    for n in (64,128):
        for d in (0.,.1,-.1):
            for kind in ('A','B'):
                r=measure(n,kind,d,1,0.)
                rows.append(r)
                for k in (1,-1):
                    for lam in ((0.,.4,-.4) if kind=='A' else (0.,)):
                        if k==1 and lam==0.:
                            continue
                        rows.append(measure(n,kind,d,k,lam))
    return dict(angles=rows,cap=[cap(n,d) for n in (64,128) for d in (0.,.1,-.1)],
                transport=[transport(s,n) for s in (0.,.3,-.3,.75,.97)
                           for n in (64,128,256,512,1024)])
