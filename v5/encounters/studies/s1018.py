from pathlib import Path
import json
from math import sin,cos,sqrt,exp,pi
from cmath import exp as cexp

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def patch(N,h=5):
    # Midpoint quadrature. The variable inner interval is [0,s].
    w=[(i+.5)*pi for i in range(h)]
    sq=[[0.]*h for _ in w]
    tr=[[0.]*h for _ in w]
    for j in range(N):
        s=(j+.5)/N
        for k,b in enumerate(w):
            full=sum(cos(b*(i+.5)/N) for i in range(N))/N
            part=s*sum(cos(b*s*(i+.5)/N) for i in range(N))/N
            for i,a in enumerate(w):
                scale=2*sin(a*s)/N
                sq[i][k]+=scale*full
                tr[i][k]+=scale*part
    minor=max(abs(sq[i][k]*sq[0][0]-sq[i][0]*sq[0][k]) for i in range(h) for k in range(h))
    err=max(abs(tr[i][k]-(1/w[i] if i==k else 0)) for i in range(h) for k in range(h))
    return [err,minor,sq[0][0],[tr[i][i] for i in range(h)]]

def int1(z):
    return cexp(.5j*z)*sin(z/2)/(z/2) if z else 1.
def diag(L,tangent=True):
    # s=t+z, r=t-z on measurement square. n_z=1/2.
    dz=sqrt(.75) if tangent else 0.
    mz=(.5+dz/L)/sqrt(1+1/L**2)
    a=(.75,.25)
    b=((1+mz)/2,(1-mz)/2)
    tau=(.7,.95,1.3,1.5)
    err=off=0.
    diag_min=1.
    for i in tau:
        for j in tau:
            z0,z1=[L*(j*y-i*x) for x,y in zip(a,b)]
            z=-1j*L*i*(a[0]*b[1]-a[1]*b[0])*int1(z0)*int1(z1)
            if i==j:
                target=1j*i*dz/2*int1(i*dz/2)*int1(-i*dz/2)
                err=max(err,abs(z-target))
                diag_min=min(diag_min,abs(z))
            else:
                off=max(off,abs(z))
    return [err,off,diag_min]

def profile(x):
    # smooth cutoff 1 to 0
    if x<=1:
        return 1.,0.
    if x>=2:
        return 0.,0.
    a,b=x-1,2-x
    z=1/b-1/a
    t=exp(-abs(z))
    return (t if z>0 else 1)/(1+t),-t/(1+t)**2*(1/a**2+1/b**2)

def cylinder():
    D,R=1.,160.
    L=sqrt(7*R*D)
    gap=2*R-4*L-4*D
    cover=L*L-(R+D)**2+(R-2*D)**2
    W2=0.
    amps=(.1,.05,.025)
    W=[0.]*len(amps)
    N=140
    for i in range(N):
        s=(i+.5)/N
        # smooth even bump with support [-1,1]
        f=exp(1-1/(1-s*s))
        df=-2*s*f/(1-s*s)**2
        for j in range(N):
            t=2*(j+.5)/N
            c,dc=profile(t)
            measure=8*pi*L*L*t/(N*N)
            u=(df*c)**2
            v=u+(f*dc/L)**2
            W2+=measure*(u+v)/2
            for k,a in enumerate(amps):
                z=u+v+a*a*u*v
                W[k]+=measure*z/(sqrt(1+a*a*z)+1)
    return [gap,cover,W2,[abs(1-x/W2) for x in W]]

def compute_data():
    return dict(patch=[patch(n) for n in (64,256)],
                diag=[diag(L) for L in (64,1024,16384)],
                miss=[diag(L,False) for L in (64,1024,16384)],cylinder=cylinder())

replay_data = compute_data
