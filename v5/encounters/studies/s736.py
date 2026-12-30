from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
p=Path(__file__).resolve().parents[1]
beta=.85
s0=.34
T=.49
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'
def m(x):
    return np.exp(1-1/np.maximum((1-x)*(1+x),1.e-10))
def h(x):
    return m(x-1)

def sample(n,nx):
    nodes,weights=roots_legendre(n)
    v=(1+nodes)*.5
    def integral(s,power=2):
        s=np.asarray(s)
        return s*.5*((h(s[...,None]*v)**power) @ weights)
    def f(s): return integral(s,1)
    def invert(s,B):
        a=np.asarray(s)
        for _ in range(7):
            a=a-(a+B*B*integral(a)-s)/(1+(B*h(a))**2)
        return a
    def coordinates(x,t,B):
        a=t-x
        b=t+x
        for _ in range(6):
            l=a+B*B*integral(b)-(t-x)
            r=b+B*B*integral(a)-(t+x)
            p=(B*h(a))**2
            q=(B*h(b))**2
            a,b=a-(l-q*r)/(1-p*q),b-(r-p*l)/(1-p*q)
        return a,b
    def angle(x,y,t):
        B=beta*m(y)
        a,b=coordinates(x,t,B)
        return B*(f(a)+f(b))
    c=2*beta*f(s0)
    delay=beta**2*integral(s0)
    time=s0+delay
    m0=c*c/16
    maxe=2*beta**2/(1-beta**2)
    h0=m0/(4*maxe)
    ps=(beta*h(s0))**2
    hp=2*(1-s0)*h(s0)/(1-(1-s0)**2)**2
    formulas=[2*beta*h(s0)/(1+ps),2*beta*hp/(1-ps**2),
              -2*beta*(2*f(s0)-4*h(s0)*delay/(1+ps))]
    dh=.0001
    diffs=[(angle(0,0,time+dh)-angle(0,0,time-dh))/(2*dh),
           2*(angle(dh,0,time)-angle(0,0,time))/dh**2,
           2*(angle(0,dh,time)-angle(0,0,time))/dh**2]
    Y,W=roots_legendre(nx)
    Y=.2*Y
    W=.2*W
    L=(beta*m(Y[:,None])*m(Y[None,:])).reshape(-1,1)
    weight=(W[:,None]*W[None,:]).ravel()
    def volume(t,width):
        x=width*nodes
        a,b=coordinates(x,t,L)
        u,w=L*h(a),L*h(b)
        tx=(w-u)/(1+u*w)
        tt=(u+w)/(1+u*w)
        d=np.sqrt(1+tx**2-tt**2)
        e=(1+tx**2)/d-1
        j=-tt*tx/d
        p,q=u*u,w*w
        residual=max(np.max(abs(e-(p+q+2*p*q)/(1-p*q))),
                     np.max(abs(j-(p-q)/(1-p*q))),
                     np.max(abs(a+L**2*integral(b)-(t-x))),
                     np.max(abs(b+L**2*integral(a)-(t+x))))
        return weight @ (np.ravel(width)*(e @ weights)),residual
    rows=[]
    for t in (time,time+.001):
        edge=angle(0,.2,t)
        crossing=0. if t==time else (brentq(lambda y:angle(0,y,t)-c,0,.2) if edge<c else -1.)
        A=invert(2*t,L)
        H=A-t
        price=weight @ (L**2*integral(A)).ravel()
        vol,res=volume(t,H)
        inner,r2=volume(t,h0)
        a,b=coordinates(h0,t,L)
        extreme=np.max(abs(L**2*(integral(b)-integral(a))))
        rows.append(dict(t=t,edge=edge,y=crossing,solo=beta*f(t),sum=2*beta*f(t),
                         centre=angle(0,0,t),Hmin=H.min(),Hmax=H.max(),
                         edge_error=np.max(abs(H+L**2*integral(A)-t)),
                         each=price,volume=vol,inner=inner,rank=extreme,
                         residual=max(res,r2)))
    return dict(n=n,nx=nx,c=c,delay=delay,time=time,m0=m0,h0=h0,ps=ps,
                formula=formulas,finite=diffs,rows=rows)
def compute():
    return [sample(n,nx) for n,nx in [(32,8),(52,12),(80,16)]]
