import json
from pathlib import Path
import math
import numpy as np
from scipy.special import roots_legendre

pi=np.pi

def encode(d):
    return json.dumps(d,ensure_ascii=False,allow_nan=False,indent=2,sort_keys=True)+'\n'

def rot(t):
    x,y,z=np.array([1.,-2.,3.])/np.sqrt(14.)
    K=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
    return np.eye(3)+np.sin(t)*K+(1-np.cos(t))*K @ K

def modes(e,s,drop=False):
    k=-70*e**2/4
    u=abs(k)*np.sqrt(2/(30*34))
    return [(8,e,0),(9,e,s),(31,u,0),(33,0 if drop else u,2*s+pi),
            (59,e/100,0),(61,e/100,0)]

def support(theta,terms):
    h=np.ones_like(theta)
    g=theta*0
    q=theta*0
    for j,u,f in terms:
        h+=u*np.cos(j*theta+f)
        g-=j*u*np.sin(j*theta+f)
        q-=j*j*u*np.cos(j*theta+f)
    return h,g,h+q

def obj(n,e,s,R,O,shift,phase,warp,drop=False):
    terms=modes(e,s,drop)
    b=2*pi*np.arange(n)/n
    th=b+phase+warp*np.sin(b)
    dt=(1+warp*np.cos(b))*(2*pi/n)
    h,h1,q=support(th,terms)
    w=q*dt
    normal=np.column_stack((np.cos(th),np.sin(th),th*0)) @ R.T
    tan=np.cross(R[:,2],normal)
    X=O+shift+normal*h[:,None]+tan*h1[:,None]
    length=w.sum()
    C=w @ X/length
    A=.5*(w @ np.cross(X,tan))
    Q=((X-C).T*w) @ (X-C)/length
    # S from oblique 3D directions built in the common rotated frame.
    y,wy=roots_legendre(12)
    S=np.zeros(3)
    plane=np.column_stack((np.cos(b),np.sin(b),b*0)) @ R.T
    hb=support(b,terms)[0]
    for v,l in zip(y,wy):
        d=np.sqrt(1-v*v)
        dirs=plane*d+v*R[:,2]
        S+=1.5*l*((dirs @ (O+shift)+d*hb) @ dirs)/n
    # Width and support sampled from points with the prescribed normal.
    alpha=b+pi/2
    ns=np.column_stack((np.cos(alpha),np.sin(alpha),b*0)) @ R.T
    h,g,_=support(alpha,terms)
    Y=O+shift+ns*h[:,None]+np.cross(R[:,2],ns)*g[:,None]
    high=np.sum(Y*ns,axis=1)
    width=high+np.roll(high,n//2)
    return length,C,A,Q,S,high,width,q.min()

def norm(q):
    return np.max(abs(q))

def test(n,e,s):
    R=rot(1.13 if s>0 else -.76)
    O=np.array([.5,-.4,.7])
    k=-70*e*e/4
    step=R @ np.array([k*(np.cos(s)-1),-k*np.sin(s),0.])
    before=obj(n,e,0,R,O,0,.19,0)
    move=obj(n,e,0,R,O,step,.81,.21)
    change=obj(n,e,s,R,O,0,-.37,-.31)
    cut0=obj(n,e,0,R,O,0,.2,0,True)
    cut1=obj(n,e,s,R,O,0,.5,0,True)
    diff=R.T @ (cut1[3]-cut0[3]) @ R
    wrong=np.hypot(diff[0,0]-diff[1,1],2*diff[0,1])
    target=2*k*k*abs(np.sin(s))
    defect=sum((j*j-1)*u*u/2 for j,u,_ in modes(e,s))
    mismatch=max(norm(change[i]-move[i]) for i in [0,1,2,3,6])
    measure=max(norm(before[4]-O),norm(change[4]-O),norm(move[4]-O-step),
                norm(change[1]-before[1]-step),norm(before[1]-O-k*R[:,0]))
    area=norm(change[2]-pi*(1-defect)*R[:,2])
    return dict(n=n,eps=e,phase=s,summary=mismatch,measure=measure,area=area,
                margin=min(before[-1],change[-1],move[-1]),defect=defect,
                shift=np.linalg.norm(change[1]-before[1]),
                drift=np.linalg.norm(change[4]-before[4]),gap=norm(move[5]-change[5]),
                pure=norm((move[5]-before[5])-
                   (np.column_stack((-np.sin(2*pi*np.arange(n)/n),np.cos(2*pi*np.arange(n)/n),np.zeros(n))) @ R.T @ step)),
                wrong=wrong,wrong_prediction=target)

def flow(lam,speed):
    mu=.4
    a=.6
    G=np.diag([lam,mu,0.])
    V=np.array([-lam*speed,0.,0.])
    M=np.eye(3)+G @ G.T-np.outer(V,V)
    d=np.sqrt(np.linalg.det(M))
    P=d*np.linalg.solve(M,V)
    w=d+P @ V-np.sqrt(1-a*a)
    J=-(G.T @ P)[0]
    ratio=np.sqrt(1+mu**2)*lam**2/(np.sqrt(1+mu**2)*(1+lam**2)-.8*np.sqrt(1+lam**2*(1-speed**2)))
    return dict(lam=lam,speed=speed,measured=J/w,ratio=ratio,work=w)

def compute():
    return dict(pairs=[test(n,e,s) for n in (512,1024) for s in (-.6,.6)
                       for e in (.003,.0015,.00075)],
                flow=[flow(l,v) for l in (.2,.1,.05) for v in (-.3,.3)])
