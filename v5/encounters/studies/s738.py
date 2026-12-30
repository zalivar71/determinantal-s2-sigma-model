from pathlib import Path
import math as m
import json
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

p=Path(__file__).resolve().parents[1]
pi=m.pi

def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

def ode(n,d):
    def f(t,y):
        a,b,_,w,v,_=y
        return b,m.sin(a)-b/t,m.sin(a/2),v,m.cos(a)*w-v/t,m.cos(a/2)*w/2
    t=1e-6
    init=[d+m.sin(d)*t*t/4,m.sin(d)*t/2,t*m.sin(d/2),
          1+m.cos(d)*t*t/4,m.cos(d)*t/2,t*m.cos(d/2)/2]
    r=solve_ivp(f,(t,4*pi),init,method='DOP853',rtol=1.e-12,atol=2.e-15,max_step=4*pi/n)
    if not r.success: raise ValueError(r.message)
    return r.y[:,-1],max(r.y[0])

def shoot(n,hi):
    def err(d): return ode(n,d)[0][2]-pi/2
    d=brentq(err,0,hi,xtol=1e-18)
    end,top=ode(n,d)
    h=d*1.e-4
    left,right=err(d-h),err(d+h)
    return dict(n=n,root=d,maximum=top,error=err(d),sensitivity=end[5],
                left=left,right=right,difference=(right-left)/(2*h))

def grid(n,d,angle=0.):
    # n, p, b coordinates. Traverse cells in antidiagonal order.
    th=np.linspace(0,2*pi,n+1)
    a=np.empty((n+1,n+1,3))
    for ray,v in ((a[:,0],pi/2-d/2+angle),(a[0,:],-pi/2+d/2+angle)):
        ray[:,0]=np.cos(th)
        ray[:,1]=np.sin(th)*m.cos(v)
        ray[:,2]=np.sin(th)*m.sin(v)
    def dot(u,v): return np.einsum('ij,ij->i',u,v)
    for k in range(2,2*n+1):
        i=np.arange(max(1,k-n),min(k,n+1))
        j=k-i
        u=a[i-1,j]+a[i,j-1]
        w=a[i-1,j-1]
        a[i,j]=u*(2*dot(u,w)/dot(u,u))[:,None]-w
    def check(u,v,t): return np.max(np.abs(np.einsum('ijk,ijk->ij',u,v)-t))
    c=m.cos(2*pi/n)
    target=[0.,m.cos(angle),m.sin(angle)] if d else [1.,0.,0.]
    return dict(n=n,out=a[n,n].tolist(),distance=np.linalg.norm(a[n,n]-target),
                norm=check(a,a,1.),edge=max(check(a[:-1],a[1:],c),check(a[:,:-1],a[:,1:],c)))

def loop(n,D,lo):
    y,z=np.array([(lo,-.25),(lo+1.5,-.25),(lo+1.5,.25),(lo,.25),(lo,-.25)]).T
    def sample(x): return np.interp(np.arange(4*n+1)/n,np.arange(5),x)
    y,z=sample(y),sample(z)
    f=D-y*y+3*z*z+1j*z
    def turns(t): return np.angle(t[1:]/t[:-1])
    u=turns(f)
    return dict(n=n,D=D,lo=lo,gap=min(abs(f)),step=max(abs(u)),
                count=sum(u)/(2*pi),reverse=sum(turns(f[::-1]))/(2*pi))

def compute():
    hi=1.e-6
    while hi<pi:
        y,top=ode(64,hi)
        if y[2]>=pi/2: break
        hi*=1.05
    if not hi<pi or top>=pi: raise ValueError('bracket')
    shots=[shoot(n,hi) for n in (64,128,256)]
    d=shots[-1]['root']
    def norm(k): return quad(lambda w:m.exp(k*(1-1/(1-w*w))),0,1,epsabs=1e-13,epsrel=1e-13)[0]
    speed=2*pi/64/norm(1)
    # From gradients of the two polynomial components in (13)
    h=np.array([-2,-2,6],dtype=int)
    return dict(shots=shots,bracket=[hi,top],speed=speed,work=64*speed**2*norm(2),
                flat=[grid(n,d) for n in (256,512,1024)],cancel=grid(256,0.),rotate=grid(512,d,.6),
                turns=[loop(n,D,y) for n in (64,128) for D in (-1,1) for y in (0,-1.5)],
                energy=(h*h).tolist(),flux=(-h).tolist(),wave=int(sum(h)))
