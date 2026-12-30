from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp

p=Path(__file__).resolve().parents[1]
a=.6
b=math.sqrt(1-a*a)
q0=a/b
h0=1/b

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(x):
    d=1-x*x
    val=np.exp(1-1/d)
    r=-2*x/d**2
    return val,val*r,val*(r*r-2/d**2-8*x*x/d**3)

def norm(x):
    return float(np.max(abs(x)))

def constant(n,lam,eps):
    t,weight=roots_legendre(n)
    x=t[:,None]
    r=(1+t[None,:])/2
    volume=math.pi*r*weight[:,None]*weight[None,:]
    integral=lambda z:float(np.sum(volume*z))
    A,Ax,Axx=bump(x)
    B,Br,Brr=bump(r)
    f=eps*x*A*B
    fx=eps*(A+x*Ax)*B
    fr=eps*x*A*Br
    lap=eps*((2*Ax+x*Axx)*B+x*A*(Brr+Br/r))
    u=f*f
    du2=4*u*(fx**2+fr**2)
    lapu=2*(fx**2+fr**2+f*lap)
    star=np.sqrt(1+(q0-u)**2)
    L=b*b/(star+h0-a*u)+lam*u
    w=u*u*L
    wp=a+(u-q0)/star+3*lam*u*u
    wpp=star**-3+6*lam*u
    Aminus=lam*(2*star+lam*u**3)
    current=error=0.
    Hs=[]
    second=[]
    transverse=[]
    for sign,coef in [(1,Aminus+4*a*L),(-1,Aminus)]:
        q=q0+sign*u
        ell=f**3*np.sqrt(coef)
        H=np.sqrt(1+q*q+ell*ell)
        Hs.append(H)
        transverse.append(integral(ell))
        error=max(error,norm(H-a*q-b-w),norm(H-(h0+w+sign*a*u)))
        Hp=wp+sign*a
        second.append((wp*lapu+wpp*du2)/H**2-2*Hp*wp*du2/H**3)
        if lam>0:
            cp=lam*(2*(u-q0)/star+3*lam*u*u)
            if sign==1:
                Lp=-b*b*((u-q0)/star-a)/(star+h0-a*u)**2+lam
                cp=cp+4*a*Lp
            ux=2*f*fx
            ellx=3*f*f*fx*np.sqrt(coef)+.5*f**3*cp*ux/np.sqrt(coef)
            qx=sign*ux
            hx=(q*qx+ell*ellx)/H
            vx=qx/H-q*hx/H**2
            vy=ellx/H-ell*hx/H**2
            jt=-((1+q*q)*vx+q*ell*vy)/H
            current=max(current,norm(-hx/H**2-a*jt+wp*ux/H**2))
    Hp,Hm=Hs
    first=integral(w*(second[0]-second[1]))
    other=integral(4*a*u*(h0+w)*wp**2*du2/(Hp*Hm)**2)
    return dict(n=n,lam=lam,eps=eps,I=integral(u),W=integral(w),transverse=transverse,
                work_error=error,flux_error=current,accel=first,positive=other,scaled=other/eps**10)

def meridian(f0):
    def F(f):
        c=np.cos(f)
        return np.sin(f)*np.sqrt(1+b*b*c*c)/(b*c*c)
    def angle(r):
        r=np.minimum(r,.9999)
        return math.pi/2*np.tanh(r/(1-r*r))
    def rhs(r,y):
        return -F(y)*np.sin(angle(r))
    sol=solve_ivp(rhs,[0,1],[f0],method='DOP853',rtol=1e-12,atol=1e-14,dense_output=True)
    t,w=roots_legendre(120)
    r=(1+t)/2
    f=sol.sol(r)[0]
    c=np.cos(f)
    u=F(f)*np.cos(angle(r))/np.sqrt(1/c**2-a*a)
    fp=rhs(r,f)
    err=cancel=0.
    work=[]
    transverse=[]
    for sign in [1,-1]:
        q=q0+sign*u
        H=np.sqrt(1+fp**2+(q/c)**2)
        err=max(err,norm(H-1/(b*c**2)-sign*a*u))
        work.append(H-a*q-b)
        T=2*math.pi*(w @ (r*r*(-q*np.tan(f))))
        transverse.append(float(T))
        cancel=max(cancel,abs(float(T+2*math.pi*(w @ (r*r*(-q*np.tan(-f)))))))
    return dict(f0=f0,error=err,work=norm(work[0]-work[1]),cancel=cancel,one=transverse,
                simultaneous=norm(u*fp),I=float(4*math.pi*(w @ (r*r*u))),qmin=float(q0-u.max()))

def plateau():
    r=np.linspace(-2.,2.,801)
    rho=.3*np.exp(1-1/np.maximum(1e-8,1-np.maximum(0,abs(r)-1)**2))
    w=rho**2
    u=.1*np.exp(1-1/np.maximum(1e-8,1-4*r*r))
    H=[]
    err=0.
    for sign in [1,-1]:
        ell=np.sqrt(2*w/b+w*w-b*b*u*u+sign*2*a*w*u)
        h=np.sqrt(1+(q0+sign*u)**2+ell**2)
        err=max(err,norm(h-a*(q0+sign*u)-b-w))
        H.append(h)
    grad=lambda x:np.gradient(x,r)
    return dict(work=err,hidden=norm(grad((H[0]**-2-H[1]**-2)*grad(w))),
                momentum=norm(grad(1/H[0]-1/H[1])))

def compute():
    cases=[constant(n,lam,1.) for n in [48,96,192] for lam in [0.,.4]]
    return dict(cases=cases,scale=[constant(96,.4,eps) for eps in [.5,.25,.125,.0625]],
                meridian=[meridian(x) for x in [.12,.24]],plateau=plateau())
