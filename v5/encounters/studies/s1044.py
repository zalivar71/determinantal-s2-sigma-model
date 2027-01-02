from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
a=.6
b=m.sqrt(1-a*a)
mu=a/b
h0=1/b
M=4*m.pi
e=M/a

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def section(L,q,centre,goal):
    count=2048
    dx=L/(2*count)
    z=(np.arange(count)+.5)*2/count-1
    x=centre+L*z/4
    bump=np.zeros_like(z)
    i=abs(z)<.9
    bump[i]=np.exp(1-1/(1-(z[i]/.9)**2))
    base=mu+q/L*bump/bump.mean()
    probe=-bump*z
    lo,hi=0.,1.
    def energy(s):
        return L*np.mean(np.hypot(1,base+s*probe)-h0)
    if energy(0)>=goal:
        raise ValueError('baseline')
    for _ in range(32):
        if energy(hi)>goal:
            break
        hi*=2
    for _ in range(60):
        k=.5*(lo+hi)
        if energy(k)<goal:
            lo=k
        else:
            hi=k
    u=base+k*probe
    h=np.hypot(1,u)
    advance=np.cumsum(u*dx)
    slip=np.sum((u/h-a)*(h*dx))
    shift=np.sum((1/h-b)*(h*dx))
    xx=np.r_[-x[::-1],x]
    hh=np.r_[h[::-1],h]
    pp=np.r_[u[::-1],u]
    E=dx*sum(hh-h0)
    Q=dx*sum(pp-mu)
    W=dx*sum(hh-b-a*pp)
    B=dx*(xx @ (hh-h0))
    return [float(t) for t in (L,k,E,Q,W,B,slip,shift,min(u),min(advance),min(1/h))]

def local():
    # A(t) = a sin(t), S(t) = -a cos(t) on the test rectangle.
    def n(r,s):
        l=-a*m.cos(r)
        k=-a*m.cos(s)
        T,X=(l+k)/2,(l-k)/2
        v=.45
        h=m.sqrt(1-v*v)
        y=(X-v*T)/h
        z=m.cos(T)+1j*m.sin(T)
        amp=z*(v+1j*h*m.tanh(y))
        return np.array([amp.real,amp.imag,h/m.cosh(y)])
    d=1.e-4
    norm=0.
    proj=0.
    J=1.
    slopes=[]
    for r,s in ((-.9,.6),(0.,.7),(.4,-1.2),(.8,.3)):
        u=n(r,s)
        dr=(n(r+d,s)-n(r-d,s))/(2*d)
        ds=(n(r,s+d)-n(r,s-d))/(2*d)
        mix=(n(r+d,s+d)-n(r+d,s-d)-n(r-d,s+d)+n(r-d,s-d))/(4*d*d)
        c=m.sqrt(1-a*a*m.sin(r)**2)
        f=m.sqrt(1-a*a*m.sin(s)**2)
        J=min(J,(c+f)/2)
        norm=max(norm,abs(u @ u-1),abs(4*(dr @ dr)+c*c-1),abs(4*(ds @ ds)+f*f-1))
        proj=max(proj,np.linalg.norm(mix-u*(u @ mix)))
        slopes.append(float(np.linalg.norm(dr)))
    return [float(norm),float(proj),float(J),*slopes]

def compute_data():
    L=2.
    return dict(replacement=section(6.,0.,5.,e),control=section(L,M,12.,e),
                shifted=section(L,M,12.,1.25*e),
                budgets=[a,M,e,e-a*M,(1-a)*e/(1+mu-h0),M+(1+mu-h0)*L],
                fold=local())

replay_data = compute_data
