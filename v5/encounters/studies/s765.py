import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

a,b=.6,.8
m=a/b
pi=np.pi

def encode(d):
    return json.dumps(d,ensure_ascii=False,allow_nan=False,indent=2,sort_keys=True)+'\n'

def F(r):
    return np.exp(1-1/np.maximum(1-r*r,1e-8))

def H1(r):
    return F(2*r-5)

def H(r):
    return H1(r)-H1(r/2)/16

def nodes(n,c,d):
    t,h=roots_legendre(n)
    return (c+d)/2+(d-c)/2*t,h*(d-c)/2

def start(n):
    r,w=nodes(n,2,3)
    z,wz=nodes(24,-1,1)
    eps=.13
    def trial(beta,sign):
        h=sign*eps*np.outer(H1(r),z)
        res=err=cost=0.
        for k,g in [(1,h),(2,-beta*h)]:
            W=b**3*g*g/2
            p=a*W/b**2+g*np.sqrt(1+W/(2*b))
            res+=k**4*2*pi*((r**3*w) @ p @ (z*wz))
            err=max(err,np.max(abs(np.sqrt(1+(m+p)**2)-a*(m+p)-b-W)))
            cost+=k**3*2*pi*((r**2*w) @ W @ wz)
        return res,err,cost
    lo,hi=0.,.2
    for _ in range(60):
        beta=(lo+hi)/2
        if trial(beta,1)[0]>0: lo=beta
        else: hi=beta
    return dict(beta=beta,both=[trial(beta,j) for j in (1,-1)],frozen=trial(1/16,1)[0])

def integral(fun,n):
    t=np.linspace(0.,8.,8*n+1)
    h=CubicSpline(t,fun(t)).antiderivative()
    return lambda x:h(np.minimum(8,x))-h(0.)

def exterior(n):
    # Dipole and radial free wave amplitudes on the late shell
    h=integral(H,n)
    k=integral(lambda t:t*t*H(t),n)
    f=integral(lambda t:t*F(t)**2,n)
    def waves(s,r):
        x,y=abs(r-s),r+s
        return np.array([((r*r-s*s)*(h(y)-h(x))+k(y)-k(x))/(4*r*r),
                         b**3*(f(y)-f(x))/(4*a*r)])
    s=10.
    r=np.linspace(8,12,4*n+1)
    d=1/n
    def diff(i,j):
        return sum(c*waves(s+i*q*d,r+j*q*d) for q,c in [(-2,1),(-1,-8),(1,8),(2,-1)])/(12*d)
    vs,zs=diff(1,0)
    vr,zr=diff(0,1)
    y=4*pi*b*r**3*(vs*zs+vr*zr)/3
    return dict(total=np.trapezoid(y,r),absolute=np.trapezoid(abs(y),r),
                partial=np.trapezoid(y[:2*n+1],r[:2*n+1]))

def grid(level):
    n=96*level
    r0,w=nodes(n,0,1)
    mass=4*pi*np.sum(w*r0**2*F(r0)**2)
    slope=np.sum(w*H1(2+r0))*7/24
    pred=-a*mass*slope/(2*m*m)
    dr=.05/level
    ds=.00625/level
    r=np.arange(dr/2,11,dr)
    s=np.arange(ds/2,10,ds)
    h=integral(H,n*4)
    t=s[:,None]
    x,y=abs(r-t),r+t
    grad=(y*H(y)-x*H(x)+h(y)-h(x))/(6*r)
    del x,y
    potential=np.max(abs(ds*grad[:,r<1].sum(axis=0)-slope))
    dk=.125/level
    k=np.arange(dk,80+32*level,dk)
    transform=np.sin(np.outer(k,r0)) @ (r0*w*F(r0))
    mat=(2*dk/pi)*transform[:,None]*np.sin(np.outer(k,r))/r
    rows=[]
    for L in (50,150,300):
        om=np.hypot(m*L,k)
        f=np.sin(np.outer(s,om)) @ ((L/om)[:,None]*mat)
        def read(sign,Fon):
            return -4*pi*a*dr*ds*r*r*((f*Fon)**2*(sign*grad)).sum(axis=0)
        z=read(1,1)
        rows.append(dict(L=L,plus=z.sum(),minus=read(-1,1).sum(),off=[read(0,1).sum(),read(1,0).sum()],
                         cuts=[z[r<c].sum() for c in (1.5,2.5)],
                         outside=4*pi*a*dr*ds*(np.abs(grad[:,r>1.5])*f[:,r>1.5]**2*r[r>1.5]**2).sum()))
    return dict(level=level,start=start(n),exterior=exterior(4*n),pred=pred,potential=potential,
                slope=slope,mass=mass,rows=rows)

def compute():
    return [grid(i) for i in (1,2)]
