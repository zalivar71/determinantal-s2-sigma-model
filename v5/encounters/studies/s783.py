from pathlib import Path
import math
import json
import numpy as np
from scipy.special import expit, roots_legendre

p=Path(__file__).resolve().parents[1]
a=.6
b=math.sqrt(1-a*a)
q0=a/b
alpha=math.pi/3
R=1+np.arange(5)/50

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def step(r,i,j):
    t=(r-R[i])/(R[j]-R[i])
    z=np.clip(t,1e-5,1-1e-5)
    arg=1/z-1/(1-z)
    D=-expit(arg)*expit(-arg)*(1/z**2+1/(1-z)**2)/(R[j]-R[i])
    return expit(arg),D

def bands(n):
    x,w=roots_legendre(n)
    r=np.concatenate([l+.5*(x+1)*(h-l) for l,h in zip([0.,*R[:-1]],R)])
    dr=np.concatenate([.5*w*(h-l) for l,h in zip([0.,*R[:-1]],R)])
    dv=3*r*r*dr
    p0=q0*(1+step(r,3,4)[0])
    h=np.sqrt(1+p0*p0)
    outer,do=step(r,2,3)
    inner,di=step(r,0,1)
    bridge,db=step(r,0,3)
    pair=[]
    columns=[]
    slopes=[]
    stress=[]
    for sign in [1,-1]:
        ang=alpha*(outer+sign*inner)
        c=p0*np.cos(ang)
        s=p0*np.sin(ang)
        H=np.sqrt(1+c*c+s*s)
        stress.append(H)
        columns.append(np.stack([c-q0,s,h-1/b,h-a*c-b]))
        slopes.append(alpha*(do+sign*di))
        pair.append(dict(axial=float(dv @ (c-q0)),side=float(dv @ s),work=float(dv @ (h-a*c-b)),
                         energy=float(dv @ (h-1/b)),core=float(c[0]-q0),
                         lifted=float(dr @ slopes[-1])))
    weak=[]
    for eps in [.01,.001,.0001]:
        sq=[(d+eps*db)**2 for d in slopes]
        diff=np.max(abs(sq[0]-sq[1]))
        exact=4*eps*alpha*di*db
        weak.append(dict(eps=eps,contrast=float(diff),residual=float(max(abs(sq[0]-sq[1]-exact))),
                         core=[float(2*q0*np.cos(phi+eps)-q0) for phi in [2*alpha,0.]]))
    A=np.hstack(columns) @ np.tile(dv,2)
    B=np.hstack(columns[::-1]) @ np.tile(dv,2)
    return dict(n=n,swap=float(max(abs(A-B))),profiles=pair,weak=weak,initial=float(max(abs(stress[0]-stress[1]))),
                jet=float(max(abs(slopes[0]**2-slopes[1]**2))))

def geometry():
    x=np.linspace(0,1.3,10001)
    outer=step(x,2,3)[0]
    inner=step(x,0,1)[0]
    first=alpha*(outer+inner)
    second=alpha*(outer-inner)
    gap=.49*(R[2]-R[1])
    near=x-gap<R[1]
    return dict(time=float(gap),margin=float(R[2]-R[1]-2*gap),
                reflection=float(max(abs(first[near]+second[near]-2*alpha))),
                same=float(max(abs(first[~near]-second[~near]))))

def frame():
    n,e,k=np.eye(3)
    pi=2*q0*(np.cos(2*alpha)*e+np.sin(2*alpha)*k)
    out=[]
    for angle,sg in [(0,1),(.34,1),(-1.7,-1)]:
        Q=np.array([[np.cos(angle),-np.sin(angle),0],[np.sin(angle),np.cos(angle),0],[0,0,sg]])
        phi=.75-angle
        far=Q @ (n*np.cos(phi)+e*np.sin(phi))
        vel=a*Q @ (e*np.cos(phi)-n*np.sin(phi))
        D=(np.outer(vel,far)-np.outer(far,vel))/a
        out.append([float((Q @ pi) @ D @ (Q @ n)-q0),float(k @ (Q @ pi))])
    return out

def jets():
    eta=np.diag([-1.,1.,1.,1.])
    v=.55
    dv=np.array([.3,-.4,.15])
    direction=np.array([1.2,-.8,.7])
    psi=.44
    n,e,k=np.eye(3)
    tang=e*np.cos(psi)+k*np.sin(psi)
    orth=k*np.cos(psi)-e*np.sin(psi)
    def gram(t):
        tangent=-np.sin(v*t)*n+np.cos(v*t)*tang
        deriv=np.vstack([v*tangent,t*dv[:,None]*tangent+np.sin(v*t)*direction[:,None]*orth])
        g=eta+deriv @ deriv.T
        T=eta-math.sqrt(-np.linalg.det(g))*np.linalg.inv(g)
        B=eta-T
        return (math.sqrt(-np.linalg.det(B))*np.linalg.inv(B)-eta)[1:,1:]
    rows=[]
    for eps in [.02,.01,.005]:
        C=((gram(eps)+gram(-eps)-2*gram(0))/(2*eps**2)-np.outer(dv,dv))/v**2
        rows.append(float(np.max(abs(C-np.outer(direction,direction)))))
    return rows

def radial():
    point=np.array([.53,-.31,.45])
    r=np.linalg.norm(point)
    def coeff(s):
        p0=q0+s*s
        h=math.sqrt(1+p0*p0)
        return p0/h,2*s/h**3,1+2*s,h
    def spatial(x):
        s=np.linalg.norm(x)
        v,dv,angle,h=coeff(s)
        return 2*(dv*dv+v*v*angle**2)/h*(np.eye(3)-np.outer(x,x)/s**2)
    v,dv,angle,h=coeff(r)
    vals=[]
    for step_size in [.01,.005,.0025]:
        div=sum(((spatial(point+step_size*e)-spatial(point-step_size*e)) @ e)/(2*step_size)
                 for e in np.eye(3))
        estimate=(-h*point @ div/4-dv*dv)/v**2
        vals.append(float(abs(estimate-angle**2)))
    return vals

def compute():
    return dict(bands=[bands(n) for n in (64,128,256)],geometry=geometry(),
                frame=frame(),jets=jets(),radial=radial())
