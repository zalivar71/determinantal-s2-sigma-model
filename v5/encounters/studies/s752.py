from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp

p=Path(__file__).resolve().parents[1]
a=.6
roots=np.array([.30,.72])

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def rates(lam):
    return .5*(1/lam+lam),.5*(1/lam-lam)

def params(R,T,offset):
    k,s=rates(R)
    d=(R[1]-R[0])/sum(R)
    return k,s,d,np.exp(np.array(offset)-s*T)/d

def exact(R,T,offset=(0.,0.)):
    k,s,d,z=params(R,T,offset)
    def state(x):
        u,w=z*np.exp(k*x)
        prod=d*d*u*w
        tau=complex(1-prod,u+w)
        def diff(t):
            return 2*(complex(-sum(t)*prod,t[0]*u+t[1]*w)/tau).imag
        return tau/tau.conjugate(),diff(R),diff(-s)
    return state

def columns(state,B,L,points=None):
    k,_=rates(L)
    def one(sign):
        def step(x,w):
            E,t,_=state(x)
            return (.5j*t-sign*.5*k)*w+.25*(L+E**2/L)*w.conjugate()
        target=0. if points is None else sign*B
        grid=None if points is None else points[::sign]
        sol=solve_ivp(step,(-sign*B,target),np.full(len(L),1.+0j if sign==1 else 1.j),
                      method='DOP853',rtol=3e-12,atol=2e-14,t_eval=grid,max_step=.24)
        if not (sol.success): raise ValueError("numerical precondition")
        return sol.y[:,-1] if points is None else sol.y[:,::sign]
    return one(1),one(-1)

def det(f,g):
    return (f.conjugate()*g).imag

def measure(T,B,R=roots,offset=(0.,0.)):
    state=exact(R,T,offset)
    def value(L):
        return det(*columns(state,B,L))
    L=np.array([.31,.73]) if R is roots else R+np.array([.002,-.002])
    for _ in range(4):
        h=1e-5
        f=value(np.concatenate([L,L+h,L-h]))
        L=L-2*h*f[:2]/(f[2:4]-f[4:6])
    U,V=columns(state,B,L)
    k,s,d,z=params(R,T,offset)
    C=(U/V).real
    E=state(0.)[0]
    v2=U/U.conjugate()
    errors=[]
    for i in (0,1):
        j=1-i
        other=v2[i]/E
        y=(-1 if j==0 else 1)*d*z[j]
        errors.append(abs(other-(1+1j*y)/(1-1j*y)))
        w=(L[j]*U[j]-L[i]*v2[i]*U[j].conjugate())/(L[j]-L[i])
        errors.append(abs(w/w.conjugate()/other-1))
    probe=np.array([.14,.42,.83,1.1])
    check=np.prod((probe[:,None]-R)/(probe[:,None]+R),axis=1)
    return dict(T=T,B=B,roots=L.tolist(),C=C.tolist(),Y=(np.log(abs(C))/rates(L)[0]).tolist(),
                rooterr=max(abs(L-R)),ratioerr=max(abs(C*np.array([-1.,1.])*d*z-1)),
                det=max(abs(value(probe)-check)),remove=max(errors))

def sphere(B):
    state=exact(roots,0.)
    def step(x,row):
        E,_,t=state(x)
        n,e,f=row
        return [E.imag*f,t*f,-E.imag*n-t*e]
    count={9.:100,13.:200,17.:400}[B]
    mid=int(B*count)
    grid=np.linspace(-B,B,2*mid+1)
    sol=solve_ivp(step,(-B,B),[0.,0.,1.],method='DOP853',rtol=4e-13,atol=3e-14,
                  t_eval=grid,max_step=.09)
    if not (sol.success): raise ValueError("numerical precondition")
    rho=1-np.array([state(x)[0].real for x in grid])*sol.y[2]
    k,s=rates(roots)
    h=1/k
    # L3 for the removal of index 0, index 1 remains positive
    y=k[1]*grid
    L=np.array([-state(x)[0].imag*(s[1]/k[1])/np.cosh(t)-state(x)[0].real*np.tanh(t)
                for x,t in zip(grid,y)])
    remain=1/np.cosh(y)**2
    side=int(.45*count)
    seg=slice(mid-side,mid+side+1)
    piece=a*np.trapezoid((rho-remain)[seg],grid[seg])
    return dict(B=B,rho=rho[mid],W=a*np.trapezoid(rho,grid),piece=piece,
                edge=-a*h[0]*(L[mid+side]-L[mid-side]),maxnorm=max(abs((sol.y**2).sum(axis=0)-1)))

def base(x,sign):
    if abs(x)>=1.:
        return 1.+0j,0.,0.
    m=1/(1-x*x)
    b=.012*sign*np.exp(1-m)
    d=-2*x*m*m*b
    dd=b*(4*x*x*m**4-2*m*m-8*x*x*m**3)
    return complex(np.sqrt(1-d*d),d),dd/np.sqrt(1-d*d),0.

def radiation(n,sign):
    x=np.linspace(-3.,3.,n+1)
    L=np.array([*roots,.19,.52,.9])
    k,s=rates(L)
    data=[base(t,sign) for t in x]
    E=np.array([t[0] for t in data])
    plus=np.array([t[1] for t in data])
    orig=E.copy()
    u,v=columns(lambda t:base(t,sign),3.,L,x)
    u*=np.exp(.5*k[:,None]*x)
    v*=np.exp(-.5*k[:,None]*x)
    A=det(u,v)[:,n//2].copy()
    angles=[E]
    error=[]
    def test(E,plus,u):
        h=x[1]-x[0]
        d=(u[:,:-4]-8*u[:,1:-3]+8*u[:,3:-1]-u[:,4:])/(12*h)
        flow=.5j*plus*u+.25*(L[:,None]+E**2/L[:,None])*u.conjugate()
        return np.max(abs(flow[:,2:-2]-d)/(1+abs(u[:,2:-2])))
    for j in (0,1):
        mu=L[j]
        g=u[j]+(1 if j==0 else -1)*v[j]
        R=-g/g.conjugate()
        E=R/E
        angles.append(E)
        plus=plus+mu*R.imag
        def add(f):
            return (L[:,None]*f+mu*R*f.conjugate())/(L[:,None]+mu)
        u,v=add(u),add(v)
        error.append(test(E,plus,u))
    result=E
    ratio=(u[:2,n//2]/v[:2,n//2]).real
    err=0.
    for i in (0,1):
        j=1-i
        R=u[i]/u[i].conjugate()
        residual=R/result
        w=(L[j]*u[j]-L[i]*R*u[j].conjugate())/(L[j]-L[i])
        back=w/w.conjugate()/residual
        err=max(err,max(abs(back-orig)))
    return dict(n=n,sign=sign,A=A.tolist(),C=ratio.tolist(),ode=max(error),
                recovered=err,signal=back[n*7//12].imag,
                field=result[n*7//12].imag,det=det(u,v)[:,n//2].tolist())

def compute():
    return dict(pair=[measure(T,B) for T in (-3.,0.,3.) for B in (6.,13.)],
                shift=measure(0.,13.,offset=(.35,-.6)),
                close=measure(0.,13.,np.array([.48,.52])),
                sphere=[sphere(B) for B in (9.,13.,17.)],
                pulse=[radiation(n,sign) for n in (600,1200,2400) for sign in (-1,1)])
