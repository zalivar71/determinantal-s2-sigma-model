import json
import math
from pathlib import Path
import numpy as np
from scipy.special import expit, roots_legendre
from scipy.integrate import quad

a=.6
b=.8
theta=.5
m=4*math.pi*(1-math.cos(theta))
L=2.
R=1.

def encode(d):
    return json.dumps(d,sort_keys=True,ensure_ascii=False,allow_nan=False,indent=2)+'\n'

def smooth(t):
    x=1/(1-t)-1/t
    return expit(x),expit(x)*expit(-x)*(t**-2+(1-t)**-2)

def path(n,r):
    t=np.linspace(0,1,n+1)
    def loop(sign):
        def plane(beta,phi):
            return (sign*np.cos(beta)-1j*np.sin(beta)*np.sin(phi))/(1+np.sin(beta)*np.cos(phi))
        leg=plane(math.pi/2+(r-math.pi/2)*t,0.)
        ring=plane(r,sign*math.tau*t)
        return np.r_[leg,ring,leg[::-1]]
    X=loop(1)
    Y=loop(-1)
    def read(w):
        result=''
        for h,j in zip(w,w[1:]):
            if (h.imag<=0<j.imag) or (j.imag<=0<h.imag):
                z=(h.real*j.imag-j.real*h.imag)/(j.imag-h.imag)
                if z>1:
                    result+='A' if h.imag<j.imag else 'a'
                if z< -1:
                    result+='B' if h.imag>j.imag else 'b'
        x=y=I=0
        for c in result:
            x+=int(c=='A')-int(c=='a')
            dy=int(c=='B')-int(c=='b')
            I+=x*dy
            y+=dy
        def wind(k):
            return float(np.sum(np.angle((w[1:]-k)/(w[:-1]-k)))/math.tau)
        return [result,x,y,I,wind(1),wind(-1)]
    w=np.r_[X,Y,X[::-1],Y[::-1]]
    return [read(w),read(w[::-1]),read(np.r_[Y,Y[::-1]]),read(np.r_[X,X[::-1]])]

def panels(n,r):
    t,weight=roots_legendre(n)
    t=(t+1)/2
    s,ds=smooth(t)
    wt=weight[:,None]*weight[None,:]/4
    def integ(x):
        return float(np.sum(x*wt))
    beta=r*(1-s[:,None])
    db=-r*ds[:,None]
    phi=math.tau*s[None,:]
    dp=math.tau*ds[None,:]
    def vec(x,y,z):
        return np.stack(np.broadcast_arrays(x,y,z),axis=-1)
    def dot(X,Y):
        return np.sum(X*Y,axis=-1)
    sn,cs=np.sin(beta),np.cos(beta)
    cp,sp=np.cos(phi),np.sin(phi)
    N=vec(sn*cp,sn*sp,cs)
    x=vec(db*cs*cp,db*cs*sp,-db*sn)
    y=vec(-dp*sn*sp,dp*sn*cp,np.zeros_like(beta))
    cross=np.cross(x,y)
    jac=dot(N,cross)
    signed=integ(jac)
    area=integ(np.sqrt(dot(cross,cross)))
    e1=integ(np.abs(jac-db*dp*sn))
    K=vec(-sn*sp,sn*cp,np.zeros_like(beta))
    rows=[]
    for delta in (1/32,1/64,1/128):
        for c in (0.,1.):
            W=P=Q=Px=0.
            min_d=1e20
            for sign in (1,-1):
                X=x/delta
                Y=sign*y/delta
                p=c*sign*np.cross(N,X)
                sx=-dot(p,X)
                sy=-dot(p,Y)
                q=dot(p,K)
                det=1+dot(X,X)+dot(Y,Y)+(jac/delta**2)**2
                h=np.sqrt(det+dot(p,p)+sx*sx+sy*sy)
                min_d=min(min_d,float(np.min(det/h)))
                W+=delta**2*integ(h-a*q-b)
                P+=delta**2*integ(sy)
                Q+=delta**2*integ(q-a/b)
                Px+=delta**2*integ(sx)
            rows.append(dict(delta=delta,c=c,W=W,P=P,Px=Px,Q=Q,min_d=min_d))
    return dict(n=n,r=r,signed=signed,area=area,err=e1,rows=rows)

def separation(d):
    C=math.sqrt(2*m)
    H=((4*math.pi*R+C)*d**(-2*math.pi/b)-C)/(4*math.pi)
    integral=quad(lambda s: 2*b/(4*math.pi*s+C),R,H,epsabs=1e-13,epsrel=1e-13)[0]
    return dict(d=d,H=H,exponent=integral,beta=math.exp(-integral),lower=2*m*L*(2-d))

def rank_one():
    lam=.25
    r=.55
    N=np.array([math.sin(r),0.,math.cos(r)])
    X=np.array([0.,math.sin(r)*8,0.])
    V=lam*np.array([-math.cos(r),0.,math.sin(r)])
    C=np.eye(3)+np.outer(X,X)
    det=float(np.linalg.det(C-np.outer(V,V)))
    p=math.sqrt(det)*np.linalg.solve(C-np.outer(V,V),V)
    return dict(D=det,Xp=float(X @ p),q=float(np.cross([0,0,1],N) @ p),
                velocity=float(-V[2]/math.sin(r)),
                err=float(np.linalg.norm(p-math.sqrt((1+X @ X)/(1-lam**2))*V)))

def compute():
    return dict(m=m,norm=m/(4*math.pi),near=2*m*L,far=4*m*L,
                with_P=2*m*L*math.sqrt(2),testP=2*m*L,rank=rank_one(),
                distances=[separation(d) for d in (.9,.7,.5)],
                paths=[path(n,r) for n in (256,512) for r in (.55,.51)],
                panels=[panels(n,r) for n in (96,192) for r in (.55,.51)])
