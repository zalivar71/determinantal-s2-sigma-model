import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import ellipk


def encode(obj):
    return json.dumps(obj,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n'


def jets(first):
    rng=np.random.default_rng(708)
    eta=np.diag([-1.,1.,1.,1.])
    err=0.
    gap=1e9
    for _ in range(90):
        q=rng.normal()
        k=rng.normal(size=3)
        H=np.sqrt((1+q*q)*(1+k @ k))
        S=-q*k
        d=(1+k @ k)/H
        v=np.r_[d*q,k]
        g=eta+np.outer(v,v)
        A=np.sqrt(-np.linalg.det(g))*np.linalg.inv(g)
        B=np.block([[np.array([[-H]]),-S[None,:]],[-S[:,None],d*np.eye(3)-np.outer(k,k)/d]])
        r=k @ k
        err=max(err,abs(r*r-(H**2-1-S @ S)*r+S @ S),np.max(abs(B-A)),abs(v @ A @ v-d+1/d))
        p=rng.normal(size=2)
        G=rng.normal(size=(2,3))
        E=np.sqrt(np.linalg.det(np.eye(3)+G.T @ G)+p @ p+np.sum((G.T @ p)**2))
        y=rng.uniform(-1,1)
        V=(-2 if first else -5/2)/np.sqrt(10.)
        c=1-V**2
        w=3/(2*np.sqrt(10.))
        gap=min(gap,E+V*p @ G[:,0]-w*p[0]*np.sqrt(1-y*y)-np.sqrt(1-w*w/c)-w*w*y*y/(2*c))
    def diff(x):
        r=np.linalg.norm(x)
        n=x/r
        h=1+.1*r
        return -(h-1/h)*(np.eye(3)-np.outer(n,n))
    x=np.array([.8,-1.2,.3])
    h=1.e-5
    ds=-sum((diff(x+h*e)-diff(x-h*e))@e/(2*h) for e in np.eye(3))
    r=np.linalg.norm(x)
    radial=np.max(abs(ds+2*(1+.1*r-1/(1+.1*r))*x/r**2))
    return [err,radial,gap]


def field(k,q,H,y,l,phi):
    c=np.sqrt(1-y*y)
    er=np.array([np.cos(phi),np.sin(phi),0.])
    N=c*er+np.array([0.,0.,y])
    nt=np.cross([0,0,1.],N)
    ny=-y/c*er+np.array([0.,0.,1.])
    dx=k*nt
    dt=(q*(k*k+1/c**2)*nt+c*c*l*ny)/H
    Z=np.stack([dt,dx])
    g=np.diag([-1.,1.])+Z @ Z.T
    d=np.sqrt(-np.linalg.det(g))
    A=d*np.linalg.inv(g)
    pi=-A[0]@Z
    return max(abs(A[0,0]+H),abs(pi @ dx-k*q),abs(pi @ nt-q),abs(d-(1+dx @ dx)/H),
               np.max(abs(pi-(q/c**2*nt+c*c*l*ny))),abs(N @ N-1))


def cycle(k,q,e):
    H=math.sqrt((1+k*k)*(1+q*q)+e*e)
    delta=k*k-q*q-e*e
    Y=math.sqrt(2*e*e/(math.hypot(delta,2*k*e)-delta)) if delta<0 else math.sqrt(
        (math.hypot(delta,2*k*e)+delta)/(2*k*k))
    b=e/(k*Y)
    T=H/k*ellipk(Y**2/(Y**2+b**2))/math.hypot(Y,b)
    def rhs(t,state):
        y,l,ph=state
        c=1-y*y
        E=math.sqrt(1+k*k*c+q*q/c+q*q*k*k+c*l*l)
        return [c*l/E,y*(k*k-q*q/c**2+l*l)/E,q*(k*k+1/c)/E]
    rows=[]
    for n in (48,96):
        sol=solve_ivp(rhs,(0,T),[0,e,0],method='DOP853',rtol=1.e-11,atol=1.e-13,max_step=T/n)
        if not (sol.success): raise ValueError("solver condition")
        y,l,ph=sol.y[:,-1]
        rows.append([y,abs(l),max(field(k,q,H,*v) for v in sol.y.T)])
    return dict(k=k,q=q,eps=e,H=H,P=-k*q,Y=Y,T=T,sol=rows)


def passage(first):
    k=2.
    q=1.
    H=np.sqrt(10.)
    g=np.sqrt(3.)
    t=np.linspace(-20,20,401)
    y=g/k/np.cosh(t)
    l=-g*y*np.tanh(t)/(1-y*y)
    p=field
    err=max(p(k,q,H,a,b,.3) for a,b in zip(y,l))
    phase=np.sum(q/g*y*y/(1-y*y))*(t[1]-t[0])
    v=(-2 if first else -5/2)/H
    c=1-4/10 if first else 1-v*v
    w=3/(2*H)
    equality=H+v*2-w*2-np.sqrt(1-w*w/c)
    return [err,phase,2*np.arctan(g/q),equality]


def compute(first=False):
    return dict(jets=jets(first),pulse=passage(first),cycles=[cycle(k,q,e) for k,q in [(1,2),(2,1),(1,1)]
                                                   for e in [.04,.01,.0025]])
