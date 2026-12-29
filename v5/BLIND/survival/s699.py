from pathlib import Path
import math
import json
import numpy as np

om=.6
k=.8
w=math.sqrt(1-k*k)
series=(0.,.4,.59,.6,.61,.9)


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'


def dot(a,b):
    return (a*b).sum(axis=-1)


def scale(a,x):
    return np.asarray(a)[...,None]*x


def field(K,t,x):
    d0=math.sqrt(1+K*K-om*om)
    T=om*t+K*x
    X=(K*t+om*x)/d0
    z=1/np.cosh(k*X)
    l=np.sin(w*T)/w
    F=1+k*k*l*l*z*z
    u=np.exp(1j*T)*(1-2*l*(l+1j*np.cos(w*T))*z*z/F)
    return np.stack((u.real,u.imag,-2*l*z*np.tanh(k*X)/F),axis=-1)


def diff(fun,x,s):
    return (8*(fun(x+s)-fun(x-s))-(fun(x+2*s)-fun(x-2*s)))/(12*s)


def pair(K,t,x,s):
    N=field(K,t,x)
    v=diff(lambda t:field(K,t,x),t,s)
    g=diff(lambda x:field(K,t,x),x,s)
    M=1+dot(g,g)
    B=1-dot(v,v)
    R=dot(v,g)
    root=np.sqrt(M*B+R*R)
    pi=scale(M/root,v)-scale(R/root,g)
    Lx=-scale(B/root,g)-scale(R/root,v)
    return dict(N=N,Pi=pi,H=M/root,p=-dot(pi,g),q=np.cross(N,pi),
                j=np.cross(N,Lx),area=dot(N,np.cross(v,g)),root=root)


def rotate(N,z):
    u=(N[...,0]+1j*N[...,1])*np.exp(1j*z)
    return np.stack((u.real,u.imag,N[...,2]),axis=-1)


def check(K,s,dx):
    M=om*om-K*K
    d0=math.sqrt(1-M)
    H0=(1+K*K)/d0
    p0=-om*K/d0
    t=np.linspace(-4.,5.,79)
    x=2*np.sin(t)+.35
    y=pair(K,t,x,s)
    div=diff(lambda t:pair(K,t,x,s)['q'],t,s)+diff(lambda x:pair(K,t,x,s)['j'],x,s)
    X=(K*t+om*x)/d0
    T=om*t+K*x
    z=1/np.cosh(k*X)
    u=np.tanh(k*X)
    l=np.sin(w*T)/w
    F=1+k*k*l*l*z*z
    rho=2*z*z/F+4*k*k*l*l*z*z*u*u/F**2
    j=4*k*l*np.cos(w*T)*z*z*u/F**2
    th=2*np.arctan(k*l*z)
    tests=[div,y['H']-H0,y['p']-p0,
           y['area']-M/d0*np.sin(th)*np.cos(th),
           om/d0-y['q'][:,2]-om/d0*rho+K*j,
           -K/d0-y['j'][:,2]+K/d0*rho-om*j]
    X=np.linspace(-35,35,round(70/dx)+1)
    x=d0*X/om
    y0=pair(K,0.,x,s)
    def integ(f):
        return float((f[1:-1].sum()+(f[-1]+f[0])/2)*dx*d0/om)
    rel=y0['q'][:,2]-om/d0
    sums=[integ(y0['H']-H0),integ(y0['p']-p0),integ(rel),integ(y0['H']-H0-om*rel)]
    U=-K/om
    P=2*math.pi*om/(w*abs(M)) if M else None
    clock=P if P else 17.
    def compare(t):
        new=pair(K,t,x+U*t,s)
        return [float(np.max(abs(new[key]-rotate(y0[key],(om+K*U)*t)))) for key in ('N','Pi')]
    ts=np.linspace(0,clock,513)
    xp=d0/om+U*ts
    height=field(K,ts,xp)[:,2]
    return dict(K=K,s=s,dx=dx,M=M,U=U,limits=[(p0-1)/H0,(p0+1)/H0],period=P,
                length=d0/(om*k),sums=sums,errors=[float(np.max(abs(q))) for q in tests],
                rank=float(np.max(abs(y['area']))),min_root=float(np.min(y['root'])),
                repeat=compare(clock),quarter=compare(clock/4),height_range=float(np.ptp(height)))


def edge():
    K=.9
    d0=math.sqrt(1+K*K-om*om)
    slope=(om*om-K*K)/om
    t=(-31*math.pi/2/w-K*d0/om)/slope
    x=(d0-K*t)/om
    tails=[]
    for r in (20.,40.):
        xx=np.r_[np.linspace(-r-20.,-r,401),np.linspace(r,r+20.,401)]
        ref=np.stack([np.cos(K*xx),np.sin(K*xx),xx*0],axis=1)
        p0=om/d0*np.stack([-np.sin(K*xx),np.cos(K*xx),xx*0],axis=1)
        f=pair(K,0.,xx,.002)
        tails.append([float(np.max(abs(f['N']-ref))),float(np.max(abs(f['Pi']-p0)))])
    return dict(t=t,x=x,gap=abs(x)-t-40,height=float(field(K,t,x)[2]),samples=tails)


def compute():
    return dict(rows=[check(K,s,x) for s,x in ((.004,.04),(.002,.02)) for K in series],edge=edge())
