import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

a=.6
b=.8
pi=np.pi
L=pi/4
R=2.
width=.055
centers=(R,R-.2,R+.14,R+.39)

def encode(data):
    return json.dumps(data,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False)+'\n'

def rule(n,lo,hi):
    x,w=roots_legendre(n)
    return (hi+lo)/2+(hi-lo)*x/2,(hi-lo)*w/2

def values(h):
    x,y=np.sin(h),np.cos(h)
    H=2*np.sin(L)*x*y
    Hp=2*np.sin(L)*(y*y-x*x)
    G=H-2*np.arctan2(y*np.sin(L),x)
    Gp=Hp+2*np.sin(L)/(x*x+(y*np.sin(L))**2)
    return H,Hp,G,Gp

def columns(n,h,v):
    z,w=rule(n,-L,L)
    x,y=np.sin(h),np.cos(h)
    zero=np.zeros_like(z)
    N=np.stack((x+zero,y*np.sin(z),y*np.cos(z)),axis=1)
    K=np.stack((-N[:,1],N[:,0],zero),axis=1)
    hdir=np.stack((y+zero,-x*np.sin(z),-x*np.cos(z)),axis=1)
    G=np.stack((hdir,N*0,np.stack((zero,y*np.cos(z),-y*np.sin(z)),axis=1)),axis=2)
    V=v*hdir
    GT=G.swapaxes(1,2)
    M=np.eye(3)+G @ GT-V[:,:,None]*V[:,None,:]
    d=np.sqrt(np.linalg.det(M))
    Lambda=d[:,None,None]*np.linalg.inv(M)
    S=-(GT @ Lambda @ V[:,:,None])[:,:,0]
    j=-(GT @ Lambda @ K[:,:,None])[:,2,0]
    U=GT @ Lambda @ G-d[:,None,None]*np.eye(3)
    J=S[:,2]-a*j
    H,_,G1,_=values(h)
    c=np.sqrt((2-v*v)/(1+y*y))
    m=np.max(abs(U[:,:,2]+np.array([0,0,c])))
    interior=a*w @ (N[:,2]**2/(1-N[:,2]**2)*j)
    disc=2*pi*a*c*(h<0)
    return dict(n=n,h=h,v=v,mechanical=w @ J,via_face=a*c*H,
                whole=interior,closed=interior-disc,pred=a*c*G1,
                lost=disc,wrong=2*pi*a*b*(h<0),
                action=max(m,np.max(abs(S[:,2])),np.max(abs(j+x*y*c*np.cos(z)))))

def profile(n,center):
    # Dimensionless coefficients in order B/(a pi T^2), F/(pi T^2), I/(a pi T^2)
    raw=np.zeros(3)
    reduced=np.zeros(3)
    for lo,hi in [(-1.,0.),(0.,1.)]:
        q,w=rule(n,lo,hi)
        r=center+width*q
        h=r-R
        C=np.sqrt(1+np.cos(h)**2)
        c=np.sqrt(2)/C
        Ch=-np.cos(h)*np.sin(h)/C
        A=1/r-Ch/C
        eta=np.exp(1-1/(1-q*q))
        ep=-2*q*eta/((1-q*q)**2*width)
        c1=c*((ep-A*eta)/2-Ch/C*eta)
        H,Hp,G,Gp=values(h)
        for k,(g,gp) in enumerate([(H,Hp),((r<R)*1.,np.zeros_like(r)),(G,Gp)]):
            raw[k]+=width*w @ (r*(c1*g+c*gp*eta))
            reduced[k]+=width*w @ (r*c/2*(gp-2*g/r)*eta)
    hit=float(center==R)
    motion=-R*hit
    stress=raw[1]
    raw[1]+=motion
    reduced[1]+=motion/2
    return dict(center=center,raw=raw.tolist(),reduced=reduced.tolist(),
                stress=stress,motion=motion,error=max(abs(raw-reduced)))

def rank(n):
    rows=[profile(n,c) for c in centers]
    M=np.array([r['raw'] for r in rows]).T
    mat=M[:,1:]
    tests=[]
    for move in (0.,1.,-1.):
        goal=np.array([0.,0.,.01*(1 if move>=0 else -1)])
        coeff=np.linalg.solve(mat,goal-move*M[:,0])
        full=np.r_[move,coeff]
        cross=np.array([r['reduced'] for r in rows]).T @ full
        tests.append(dict(move=move,coeff=coeff.tolist(),result=cross.tolist(),
                          gauge=-2*pi*a*2*pi*R*(-move)))
    return dict(n=n,profiles=rows,det=np.linalg.det(mat),tests=tests)

def compute():
    return dict(columns=[columns(n,h,v) for n in (128,256)
                         for h in (-.31,-.095,.095,.31) for v in (-.35,0.,.35)],
                rank=[rank(n) for n in (64,128)])
