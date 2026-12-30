import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

a=.6
b=np.sqrt(1-a*a)
pi=np.pi

def encode(d):
    return json.dumps(d,ensure_ascii=False,allow_nan=False,indent=2,sort_keys=True)+'\n'

def rule(n,l,r):
    x,w=roots_legendre(n)
    return (l+r)/2+x*((r-l)/2),w*((r-l)/2)

def action(G,V):
    A=np.eye(3)+G @ G.swapaxes(-1,-2)-V[:,:,None]*V[:,None,:]
    d=np.sqrt(np.linalg.det(A))
    D=d[:,None,None]*np.linalg.inv(A)
    P=(D @ V[:,:,None])[:,:,0]
    return d,P,D

def sheet(n,axis,v):
    lam=.2
    z,w=rule(n,-1.,1.)
    data={}
    for lo,hi in [(0.,1.),(1.,1.4)]:
        r,q=rule(n,lo,hi)
        weight=(2*pi*axis*np.outer(q*r*r,w)).flatten()
        r,t=(x.flatten() for x in np.meshgrid(r,z,indexing='ij'))
        h=r**2-1
        h1=2*r*t/axis
        g=np.column_stack((h1,2*r*np.sqrt(1-t*t),r*0))
        X=np.column_stack((r*0+1,r*0,-lam*h/np.sqrt(1-lam**2*h**2)))
        G=lam*X[:,:,None]*g[:,None,:]
        V=lam*(v*h1[:,None]*X+[0,1,0])
        d,P,_=action(G,V)
        H=d+np.sum(P*V,axis=1)
        Q=lam*h*P[:,1]
        S=-np.sum(G[:,:,0]*P,axis=1)
        A0=1/(1-lam**2*h*h)
        c=1+lam**2*A0*np.sum(g*g,axis=1)
        formula=-lam**2*v*h1**2*A0/np.sqrt(c*(1-lam**2)-lam**2*v*v*h1*h1*A0)
        if lo==0.:
            data=dict(n=n,axis=axis,v=v,work=weight @ (H-a*Q-b),charge=weight @ Q,
                      correction=2*pi*a*(weight @ S),direct=2*pi*a*(weight @ formula),
                      margin=d.min(),error=np.max(abs(S-formula)),caps=[])
        for j,T in enumerate((.05,.01,.002)):
            jump=np.arctan2(T,h+v*h1*T)-np.arctan2(-T,h-v*h1*T)
            val=a*(weight @ (S*jump))
            if lo==0.: data['caps'].append(val)
            else: data['caps'][j]+=val
    return data

def meridian(n,k,origin):
    rho,rw=rule(n,1.5,2.7)
    t,w=rule(n,0.,2*pi)
    length=1.1
    e=np.column_stack((np.cos(t+origin),np.sin(t+origin)))
    wall=np.zeros(2)
    for R,sign in [(1.5,-1.),(2.7,1.)]:
        wall-=sign*a*length*R*np.hypot(1,k/R)*((k*t*w) @ e)
    normal=np.array([-np.sin(origin),np.cos(origin)])
    flux=-length*normal*np.sum(rw/np.hypot(1,k/rho))
    wrong=flux+b*length*(2.7-1.5)*normal
    add=2*pi*a*k*flux
    return dict(n=n,k=k,origin=origin,wall=wall.tolist(),cut=add.tolist(),
                residual=np.linalg.norm(wall+add),wrong=np.linalg.norm(wall+2*pi*a*k*wrong))

def wave(n,delta):
    # xi = delta tan(t), integrate across the slab [-.45,.45].
    h=np.arctan(.45/delta)
    t,w=rule(4*n,-h,h)
    x=delta*np.tan(t)
    q=x*x+delta*delta
    w=w*q/delta
    R=np.exp(-1/q)
    Rp=R*2*x/q**2
    theta=t/delta
    angle=1/q
    K=np.column_stack((-R*np.sin(theta),R*np.cos(theta),x*0))
    V=np.column_stack((Rp*np.cos(theta),Rp*np.sin(theta),-R*Rp/np.sqrt(1-R*R)))+angle[:,None]*K
    G=np.zeros((len(x),3,3))
    G[:,:,0]=-V
    d,P,D=action(G,V)
    S=np.sum(P*V,axis=1)
    j=np.sum(V*(D @ K[:,:,None])[:,:,0],axis=1)
    U=np.sum(V*(D @ V[:,:,None])[:,:,0],axis=1)-d
    work=d+S-a*np.sum(K*P,axis=1)-b
    whole=a*a*S-a*j
    correct=a*((angle-a)*S-angle*U)
    interior=a*(1-R**2)*angle
    return dict(n=n,delta=delta,work=w @ work,whole=w @ whole,interior=w @ interior,
                correct=w @ correct,err=max(np.max(abs(d-1)),np.max(abs(j-R*R*angle)),
                np.max(abs(whole+correct-interior))),leading=2*a*h/delta)

def compute():
    return dict(sheet=[sheet(n,q,v) for n in (64,128) for q in (1.,1.4) for v in (-.7,0.,.7)],
                meridian=[meridian(n,k,o) for n in (32,64) for k in (-2,1) for o in (0.,.53)],
                wave=[wave(n,d) for n in (64,128) for d in (.1,.05,.025)])
