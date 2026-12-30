from pathlib import Path
import math as m
import json
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

def cap(x):
    d=np.maximum(1-x*x,1e-12)
    return np.exp(1-1/d),-2*x/d**2,-2/d**2-8*x*x/d**3

def k(x):
    f,j,_=cap(x)
    return f*(1+x/2), f*(.5+(1+x/2)*j)

def wave(t,r):
    a,da=k(t-r)
    b,db=k(t+r)
    return a-b,da-db,-da-db

def sample(n):
    nodes,weights=roots_legendre(n)
    def grid(a,b):
        return a+(b-a)*((nodes+1)/2),weights*((b-a)/2)
    def inner(t,limit=1.e6):
        a,b=max(0.,abs(t)-1),min(limit,abs(t)+1)
        if b<=a: return 0.,0.
        r,w=grid(a,b)
        z,h,l=wave(t,r)
        return 2*m.pi*(w @ (h*h+(l-z/r)**2)),-4*m.pi*(w @ (h*l*r))
    W,J=inner(-70.)
    T,K=inner(0.)
    h=.001
    rate=(inner(-2+h)[1]-inner(-2-h)[1])/(2*h)
    # Backward data are supported at |r| in [69,71].
    def recover(r,time,scale):
        lower=r-time
        upper=r+time
        l,lt,lx=wave(-70.,lower)
        u,ut,ux=wave(-70.,upper)
        total=0.
        for a,b in [(-71.,-69.),(69.,71.)]:
            if min(upper,b)>max(lower,a):
                v,w=grid(max(lower,a),min(upper,b))
                total+=w @ wave(-70.,v)[1]
        z=(l+u+scale*total)/2
        t=(-lx+ux+scale*(ut+lt))/2
        x=(lx+ux+scale*(ut-lt))/2
        return np.array([z/r,t/r,(x-z/r)/r])
    def err(scale):
        dif=[]
        for t in (-.25,0.,.25):
            for r in (.05,.15,.25,.5,.7):
                z,dt,dx=wave(t,r)
                target=[z/r,dt/r,(dx-z/r)/r]
                dif.append(max(abs(recover(r,70+t,scale)-target)))
        return max(dif)
    def pulse(t,sign=1):
        a=max(-t,-21.)
        if a>=-20.: return 0.
        q,w=grid(a,-20.)
        r=(t-q)/2
        x=2*q+41
        d=1-x*x
        f=sign*np.exp(4-4/d)
        j=-16*x/d**2
        b=-32/d**2-128*x*x/d**3
        df=f*j
        ddf=f*(b+j*j)
        H=-(4*f*df**2+f*f*ddf)/r**5-6*f*f*df/r**6-2*f**3/r**7
        return .5*(w @ (H*r))
    def record(t):
        q,w=grid(-21.,-20.)
        r=(t-q)/2
        d=1-(2*q+41)**2
        f=np.exp(4-4/d)
        fp=-16*(2*q+41)/d**2*f
        u=w @ (-f*fp**2/r**4+2*f**3/(3*r**6))
        v=2*(w @ (f*fp**2/r**5-f**3/r**7))
        return dict(t=t,raw=pulse(t),integrated=u,rate=v,reverse=pulse(t,-1),
                    difference=(pulse(t+h)-pulse(t-h))/(2*h),radius=[(t+20)/2,(t+21)/2],
                    time=[(t-21)/2,(t-20)/2])
    return dict(n=n,work=[W,T],moment=[J,K],rate=rate,empty=inner(-70,68.99)[0],
                before=inner(-1.5,1.)[0],error=err(1),corrupt=err(.95),early=pulse(19.),
                shell=[record(t) for t in (69.,70.,71.)])

def compute():
    a,b=65.,2.
    edges=[]
    for gap in (3.,1.,.125,0.):
        T=a+b+gap
        f=m.sqrt(2*a/(T+a-b))
        g=m.sqrt(2*b/(T+b-a))
        edges.append(dict(T=T,gap=gap,forward=f,backward=g,product=f*g))
    return dict(edges=edges,earliest=[(70-i-1)/2 for i in [17,21]],runs=[sample(n) for n in (96,160,256)])
