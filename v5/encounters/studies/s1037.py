from pathlib import Path
import math
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
H=2*math.pi

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def f(x):
    return .14*(1-np.cos(x))

def fp(x):
    return .14*np.sin(x)

def size(a):
    return float(np.max(np.abs(a)))

def B(s,i):
    a=1.
    for j in range(14,0,-1):
        a=1.+s*a/(j*(j+i))
    return a

def shift(x,g,v):
    # Rows are independent initial data. No space-time grid is stored.
    F=f(x)
    h=fp(x)
    w=H/len(x)
    dg=np.empty_like(g)
    dv=np.empty_like(v)
    for j,c in enumerate(F):
        s=(F-c)**2
        dg[:,j]=w*(v @ B(s,0))
        dv[:,j]=-2*w*h[j]*((g*h) @ B(s,1))
    return dg,dv

def evolve(n):
    dx=H/n
    dt=dx/2
    x=np.arange(n)*dx
    z=x*0
    g=np.array([z,.18*np.sin(x),.09*np.cos(2*x),z,z])
    v=np.array([.22*np.cos(x),z,.12*np.sin(2*x),fp(x)*f(x),2*fp(x)])
    dg,dv=shift(x,g,v)
    ddg,ddv=shift(x,dg,dv)
    def step(y,t):
        lap=(np.roll(y,1,1)-2*y+np.roll(y,-1,1))/dx**2
        return lap-4*fp(x+t)*fp(x-t)*y
    y=g.copy()
    prev=g-dt*v+(.5*dt**2)*step(g,0.)
    errors=[]
    for i in range(4*n+1):
        new=2*y-prev+dt**2*step(y,i*dt)
        if i in (2*n,4*n):
            m=i//(2*n)
            errors.extend([size(y-g-m*dg),size((new-prev)/(2*dt)-v-m*dv)])
        prev,y=y,new
    return [n,*errors],[size(ddg),size(ddv),size(dg[-2:]),size(dv[-2:]),size(dg[0]),size(dv[1])]

def branch():
    n=1024
    x=(np.arange(n)+.5)*H/n
    h=fp(x)
    F=f(x)
    u=F/.14-1
    l=np.zeros_like(u)
    active=abs(u)<.8
    l[active]=u[active]*np.exp(-1/(1-(u[active]/.8)**2))
    E=.7*np.array([l,l*np.sign(h)])
    U=np.sqrt(1-4*h*h)
    pi2=2*h*np.cos(E)/U
    pi3=2*h*np.sin(E)/U
    W=H*np.mean(U*(np.sqrt(1+pi2**2+pi3**2)-1),axis=1)
    Q=H*np.array([(pi2*U).mean(axis=1),(pi3*U).mean(axis=1)])
    v=2*h*E/.7
    dg,dv=shift(x,0*v,v)
    pair=[size(W-H*(1-U.mean())),size(Q),size(dg[0]),size(dv),float(np.ptp(dg[1]))]
    # Integrate the full unfolded interval at a mesh edge. v vanishes near each seam.
    def raw(j,m,repeat):
        center=j*H/n
        y=center+((np.arange(2*m*n)+.5)*H/n-m*H)
        w=np.tile(np.roll(v[1],-j),2*m)
        if not repeat:
            w=w*((y>0)&(y<H))
        return float(.5*H*np.mean(np.i0(2*(f(center)-f(y)))*w)*(2*m))
    j=n//8
    one=raw(j,1,False)
    unfolded=[one,abs(raw(j,2,False)-one),abs(raw(j,1,True)-2*one),abs(raw(j,2,True)-4*one)]
    return pair,unfolded

def compute_data():
    small,_=evolve(128)
    large,ident=evolve(256)
    pair,interval=branch()
    return dict(step=[small,large],identity=ident,pair=pair,interval=interval)

replay_data = compute_data
