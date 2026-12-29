from copy import deepcopy
from math import pi, sqrt, sin
from pathlib import Path
import json
import numpy as np
from scipy.integrate import simpson

folder=Path(__file__).resolve().parents[1]
n,delta,lam,k,mu=5,.5,-4.,.1,.6
A=4*pi*n
C=4*pi*pi/(n*n*sin(pi/n))
sizes=[512,1024]
steps=[1.e-6,5.e-7,2.5e-7]


def require(ok,name):
    if not ok:
        raise ValueError(name)


def err(x,y):
    return float(np.max(abs(x-y)/(1+abs(y))))


def profile(x,l):
    h=1+delta*np.cos(x)
    a=-.5*n*k*delta*np.sin(x)/h
    b=k*(1+l*np.cos(x))
    return h,a,b,a*a+b*b


def geo(x,r):
    speed=np.hypot(np.sin(x),r*np.cos(x))
    scale=1/speed.mean()
    X,Y=scale*np.cos(x),scale*r*np.sin(x)
    area=pi*np.mean(X*X*r+Y*Y/r)
    curvature=r/(scale*speed**3)
    return area/pi,np.mean(curvature*scale*speed)


def core(N):
    x=2*pi*np.arange(N)/N
    h,a,b,u=profile(x,lam)
    l0=sqrt(A/(C*np.mean(h*u)))
    def sums(t):
        R,l,r=t
        H,_,B,U=profile(x,l)
        flow=C*R**2*np.mean(H*U)
        return np.array([flow,-C*R**2*np.mean(H*B),flow*geo(x,r)[0]])
    centre=np.array([l0,lam,mu])
    flow,Q,L=sums(centre)
    dh=1.e-5
    jac=np.column_stack([(sums(centre+e*dh)-sums(centre-e*dh))/(2*dh) for e in np.eye(3)])
    speed=np.hypot(np.sin(x),mu*np.cos(x))
    Ar=mu/speed.mean()**2
    Arp=(1-2*mu**2*np.mean(np.cos(x)**2/speed)/speed.mean())/speed.mean()**2
    det0=(2*A/l0)*(-C*l0*l0*k*delta/2)*A*Arp
    det=np.linalg.det(jac)
    # In log(rho/ell), integrate the radial moment for each cell phase by separation.
    y=np.linspace(-4.,4.,N+1)
    f=1/np.cosh(n*y)**2
    radial=4*pi*simpson(np.exp(4*y)*f,x=y)
    shape=radial*l0**4*np.mean(h*h*u)
    theory=16*pi*pi*l0**4*np.mean(h*h*u)/(n*n*sin(2*pi/n))
    aa=np.arange(128)*2*pi/128
    ang=max(abs(np.mean(np.exp(1j*m*aa))) for m in (1,2))
    travel=[]
    for v in (.7,1.,1.3):
        rho=v*l0*np.sqrt(h)
        dt=1+rho**2*u/n**2
        alpha=-b/n/dt
        travel.append(dict(v=v,period=dt.mean(),pred=1+v*v*A/C/n**2,
                           turns=np.mean(alpha*dt)/k))
    return dict(N=N,ell=l0,maxu=max(u),flow=flow,Q=Q,L=L,area=Ar,
                curvature=geo(x,mu)[1],det=det,det0=det0,shape=shape,theory=theory,
                ang=ang,travel=travel)


def delayed(N,m):
    x=2*pi*np.arange(N)/N
    h,a,b,u=profile(x,lam)
    z=h**(.5*n)*np.exp(1j*(x+lam*np.sin(x)))
    U=h**n*u
    avg=U.mean()
    # Analytic normalized derivative.
    hp=-delta*np.sin(x)
    ap=-n*k*delta*(np.cos(x)*h-np.sin(x)*hp)/(2*h*h)
    bp=-k*lam*np.sin(x)
    Up=(n*h**(n-1)*hp*u+2*h**n*(a*ap+b*bp))/avg
    U=U/avg
    full=4*pi*m
    pred=-full*Up
    def fun(r):
        H,_,_,V=profile(r,lam)
        return H**n*V/avg
    def shifted(e):
        # Integral on complete periods is exact, use Simpson on the short remaining arc.
        d=-full*e*np.ones_like(x)
        for _ in range(5):
            d=-e*(full+d*(U+4*fun(x+.5*d)+fun(x+d))/6)
        return fun(x+d)
    errors=[]
    for e in steps:
        fd=(shifted(e)-shifted(-e))/(2*e)
        errors.append(err(fd,pred))
    y=x+full
    z2=(1+delta*np.cos(y))**(.5*n)*np.exp(1j*(y+lam*np.sin(y)))
    return dict(N=N,m=m,peak=max(abs(pred)),errors=errors,
                lead=max(abs(z2-z)),other=max(abs((n-1)*z+z.mean())),
                constant=float(np.max(abs(np.gradient(np.ones_like(x))))))


def compute():
    return dict(core=[core(N) for N in sizes],tail=[delayed(N,m) for N in sizes for m in (-3,-1,1,3)])


def audit(data):
    a,b=data['core']
    require(all(abs(r['Q'])<1.e-10 and abs(r['flow']-A)<1.e-10 and r['maxu']<1 and
                abs(r['curvature']-1)<1.e-10 and err(r['L'],A*r['area'])<1.e-6 for r in [a,b]),'balance')
    require(all(abs(r['det'])>1 and err(r['det'],r['det0'])<1.e-6 for r in [a,b]),'rank')
    drift=max(err(a[key],b[key]) for key in ('ell','L','det','shape'))
    require(all(r['shape']>0 and err(r['shape'],r['theory'])<1.e-6 and r['ang']<1.e-10
                for r in [a,b]) and drift<1.e-6,'shape')
    rows=data['tail']
    require(all(r['peak']>1 and max(r['errors'])<1.e-4 and r['errors'][-1]<r['errors'][0] and
                r['other']>1 for r in rows) and all(err(v['period'],v['pred'])<1.e-6 and
                abs(v['turns']+1/n)<1.e-10 for r in [a,b] for v in r['travel']),'transport')
    require(all(max(r['constant'],r['lead'])<1.e-10 for r in rows),'zero')
    return dict(drift=drift,tail=max(max(r['errors']) for r in rows),
                rank=err(b['det'],b['det0']),shape=err(b['shape'],b['theory']))


def mutations(data):
    for i in range(5):
        d=deepcopy(data)
        if i==0:
            d['core'][0]['Q']=1.
        elif i==1:
            d['core'][0]['det']=0.
        elif i==2:
            d['core'][0]['shape']*=-1
        elif i==3:
            d['tail'][0]['errors'][0]=1.
        else:
            d['tail'][0]['constant']=1.
        yield d
