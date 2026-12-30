from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre
p=Path(__file__).resolve().parents[1]
def encode(x):return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'
tau=2*math.pi
lam=.25
duration=128.

def data(z,angle,k,rate):
    rot=np.exp(-1j*k*angle)
    loc=rot*z
    a=lam*np.exp(1j*angle)
    w=a*loc**2/(loc**4-1.)
    dx=-2*rot*a*loc*(loc**4+1)/(loc**4-1)**2
    m=1+abs(w)**2
    def lift(x,h):
        return np.stack([x.real,x.imag,h],axis=-1)
    def dn(s):
        h=-4*(w.conjugate()*s).real/m**2
        return lift(2*s/m+w*h,h)
    N=lift(2*w/m,(1-abs(w)**2)/m)
    return N,dn(dx),dn(1j*dx),dn(1j*rate*(w-k*z*dx)),dn(1j*w),dn(1j*z*dx)
def dot(a,b):
    return np.sum(a*b,axis=-1)

def integral(n,R,k=0.):
    a,b=roots_legendre(n//8)
    ang=np.exp(1j*np.arange(n)*tau/n)[None,:]
    split=[v for v in [0,.5,.9,1,1.1,1.5,2] if v<R]+[R]
    out={}
    for l,r in zip(split,split[1:]):
        x=(l+r+(r-l)*a[:,None])/2.
        W=b[:,None]*(r-l)/2*x*tau/n
        N,X,Y,V,A,D=data(x*ang,0,k,1)
        g=dot(X,X)
        # On this exact family the canonical momentum is V.
        q=np.cross(N,V)[...,2]
        sx,sy=-dot(X,V),-dot(Y,V)
        j=x*(ang.real*sy-ang.imag*sx)
        parts=dict(H=dot(A,A),I=dot(D,D),K=dot(A,D),P=dot(V,V),
                   Q=q,J=j,G=g,height=1-N[...,2])
        for key,val in parts.items():
            out[key]=out.get(key,0.)+float(np.sum(W*val))
    N,X,Y,V,A,D=data(R*ang,0,k,1)
    out['edge']=float(R**2*tau*(1-N[...,2]).mean()-2*out['height'])
    return out

def side(n,k,r):
    ang=np.exp(1j*np.arange(n)*tau/n)
    N,X,Y,V,A,D=data(r*ang,0,k,1)
    radial=X*ang.real[:,None]+Y*ang.imag[:,None]
    radial_flux=-dot(V,radial)
    torque=dot(D,radial)
    spin=-np.cross(N,radial)
    return dict(radius=r,flow=float(np.max(abs(radial_flux))),mean=float(np.mean(radial_flux)),
                torque=float(np.max(abs(torque))),spin=float(np.max(abs(np.mean(spin,axis=0)))),
                law=float(np.max(abs(radial_flux+D[...,2]/r))),
                internal=float(np.max(abs(spin+D/r))))

def quadrature(n):
    base=integral(n,4)
    k=base['K']/base['I']
    return dict(n=n,k=k,small=integral(n,1/3,k),big=integral(n,4,k),sides=[side(n,k,r) for r in (1/3,1.1,4.)])

def pulse(s):
    if s<=0:return 0.,0.
    if s>=1:return 2*tau,0.
    h=1/(1-s)-1/s
    f=math.exp(-abs(h))
    g=(1 if h>0 else f)/(1+f)
    return 2*tau*g,2*tau*f/(1+f)**2*(1/s**2+1/(1-s)**2)

def tracks(k,n,sign,scale):
    y=.023/lam
    r=math.sqrt(2*y/(1+math.sqrt(1-4*y*y)))
    start=np.array([r,1/r])*np.exp(1j*math.pi/4)
    state=np.stack((start.real,start.imag,np.zeros(2),np.zeros(2)))
    def rhs(s,x):
        angle,rate=pulse(s)
        N,X,Y,V,A,D=data(x[0]+1j*x[1],sign*angle,k,sign*rate*scale/duration)
        g=dot(X,X)
        pz=dot(V,V)
        e=g+pz
        vx,vy,vz=-dot(V,X)/e,-dot(V,Y)/e,pz/e
        return np.stack((vx,vy,vz,np.ones(2)))*duration/scale/(1-vz)
    h=1/n
    z=[start]
    for i in range(n):
        t=i*h
        u=rhs(t,state)
        v=rhs(t+h/2,state+u*h/2)
        w=rhs(t+h/2,state+v*h/2)
        r4=rhs(t+h,state+w*h)
        state+=h*(u+2*v+2*w+r4)/6
        z.append(state[0]+1j*state[1])
    z=np.array(z)
    angles=sign*np.array([pulse(i*h)[0] for i in range(n+1)])[:,None]
    N=data(z,angles,k,0)[0]
    phi=np.unwrap(np.angle(z),axis=0)-np.angle(start)
    return dict(n=n,sign=sign,scale=scale,turn=(phi[-1]/tau).tolist(),
                relative=((phi[-1]-k*angles[-1])/tau).tolist(),z=state[2].tolist(),
                time=state[3].tolist(),minr=abs(z).min(axis=0).tolist(),
                maxr=abs(z).max(axis=0).tolist(),step=float(abs(np.diff(phi,axis=0)).max()),
                same=float(np.max(abs(N[0,0]-N[0,1]))),colour=float(np.max(abs(N-N[0]))),
                end=float(np.max(abs(z[-1]*np.exp(-1j*k*angles[-1])-start))))
def compute():
    disks=[quadrature(n) for n in (256,512,1024)]
    k=disks[-1]['k']
    runs=[tracks(k,n,1,1.) for n in (256,512,1024)]
    runs+=[tracks(k,1024,-1,1.),tracks(k,1024,1,.6)]
    def series(seq):
        Z=0.
        angle=[0.]
        for s in seq:
            row=runs[2 if s>0 else 3]
            angle.append(angle[-1]+row['turn'][1])
            Z+=row['z'][1]
        return dict(z=Z,time=14*duration+Z,range=max(angle)-min(angle),end=angle[-1])
    return dict(near=[dict(r=x,stats=integral(256,x)) for x in (.4,.2,.1)],disks=disks,tracks=runs,group=series([1]*7+[-1]*7),
                alt=series([1,-1]*7),lam=lam,L=duration)
