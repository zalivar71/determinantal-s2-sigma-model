import json
from pathlib import Path
import numpy as np
from math import pi,cos,sin,sqrt,exp

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

ell=np.array([.56,.74,.91])
n=np.array([0.,0.,-1.])
eye=np.eye(3)
def norm(x):
    return float(np.linalg.norm(x))

def F(y):
    z=y/ell
    r2=z @ z
    u=z*exp(r2/(1-r2))
    t=u @ u
    a,b,c,d=np.r_[2*u,t-1]/(1+t)
    v=complex(a,b)*complex(c,-d)
    return np.array([2*v.real,2*v.imag,a*a+b*b-c*c-d*d])

def jac(func,y,h=1e-6):
    return np.array([(func(y+h*e)-func(y-h*e))/(2*h) for e in eye]).T

def example():
    B=[]; minimum=1e6
    for i in range(10):
        y=ell*np.array([.45*cos(i),.52*sin(i),.31*cos(3*i)])
        N=F(y)
        A=jac(F,y)
        sigma=np.linalg.svd(A,compute_uv=False)[1]
        minimum=min(minimum,sigma*max(ell)/norm(N-n))
        for p0 in eye:
            u=p0-N*(N @ p0)
            s=-A.T @ u
            B.append(np.r_[s,np.cross(y,s),np.cross(N,u)])
    B=np.array(B).T
    target=np.r_[np.zeros(6),n]
    v=np.linalg.lstsq(B,target,rcond=None)[0]
    # The first six rows use y coordinates. The physical momentum is scaled by 1/R.
    atoms=[]
    for R in (.2,.05,.01):
        w=sum(np.hypot(norm(t[:3])/R,norm(t[6:])) for t in (B*v).T)
        atoms.append([R,float(R*w)])
    left,right=0.,.75
    for _ in range(55):
        t=(left+right)/2
        if F(ell*np.array([t,0.,0.]))[2]<0:
            left=t
        else:
            right=t
    y0=ell*np.array([left,0.,0.])
    m=F(y0)
    def plateau(y):
        return F(y0) if norm(y-y0)<.01 else F(y)
    A=jac(plateau,y0)
    u=np.cross(n,m)
    result=np.r_[-A.T @ u,-np.cross(y0,A.T @ u),np.cross(m,u)]
    return [float(minimum),norm(B @ v-target),atoms,norm(result-target),norm(A),float(m @ n)]

def local():
    gap=0.; defect=0.; ratios=[]
    for i,d in enumerate((.5,1.3,1.95,2.4)):
        delta=.25
        theta=2*np.arcsin(d*delta/2)
        N=np.array([sin(theta),0.,-cos(theta)])
        T=np.stack(([cos(theta),0.,sin(theta)],eye[1]),axis=1)
        A=T @ np.array([[1.1+i,.1,-.4],[.23,-.81,i*.2]])
        v=T @ np.array([.81,-.52+i])
        C=eye+A @ A.T
        h=sqrt(np.linalg.det(C)+v @ C @ v)
        S=-A.T @ v
        V=C @ v/h
        gap=max(gap,norm(h*V+A @ S-v))
        s2=np.linalg.svd(A,compute_uv=False)[1]
        def psi(N0):
            t=norm(N0-n)/delta-1
            if t<=0:
                chi=1.
            elif t>=1:
                chi=0.
            else:
                x=exp(-1/t)
                chi=1-x/(x+exp(-1/(1-t)))
            return chi*np.cross(n,N0)
        q=np.cross(N,v)
        B=jac(psi,N)
        direct=h*(B @ V)+sum(S[j]*(B @ A[:,j]) for j in range(3))
        defect=max(defect,norm(direct-B @ v))
        ratios.append([float(norm(q)*sqrt(1+s2*s2)/h),
                       norm(q-direct)*delta/(6*norm(N-n)*norm(v))])
    return [gap,defect,ratios]

def turn():
    a=.53
    h=1/sqrt(1-a*a)
    t=.19
    def N(t):
        return np.array([cos(a*t),sin(a*t),0.])
    def volume(t):
        return 4*pi*(.31+.17*t)**3/3
    def charge(t):
        return volume(t)*h*np.cross(N(t),a*np.cross(eye[2],N(t)))
    dt=1e-5
    velocity=(N(t+dt)-N(t-dt))/(2*dt)
    flux=4*pi*(.31+.17*t)**2*.17*h*a*eye[2]
    return [norm(charge(t)),norm(charge(t)-volume(t)*h*np.cross(N(t),velocity)),
            norm((charge(t+dt)-charge(t-dt))/(2*dt)-flux)]

def compute_data():
    return dict(shape=example(),local=local(),turn=turn())

replay_data = compute_data
