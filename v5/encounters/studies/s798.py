"""Moving cut. Finite tests, no time evolution."""
from pathlib import Path
import numpy as np
import json

p=Path(__file__).resolve().parents[1]
pi=np.pi
E=np.eye(3)

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

# Pairwise crossing test from 796.
def cross2(x,y):
    return x[...,0]*y[...,1]-x[...,1]*y[...,0]

def link(A,B,view):
    w=np.array(view,dtype=float)
    w/=np.linalg.norm(w)
    u=np.cross(w,E[0])
    u/=np.linalg.norm(u)
    axes=np.stack((u,np.cross(w,u),w))
    a=A @ axes.T
    b=B @ axes.T
    da=np.roll(a,-1,axis=0)-a
    db=np.roll(b,-1,axis=0)-b
    signs=[]
    gap=1.
    for j in range(0,len(a),48):
        h=a[j:j+48,None,:]
        d=da[j:j+48,None,:]
        # Check all overlapping projected edge boxes, endpoints included
        eps=1.e-12
        select=np.all((np.minimum(h,h+d)<=np.maximum(b,b+db)+eps)[...,:2]&
                      (np.minimum(b,b+db)<=np.maximum(h,h+d)+eps)[...,:2],axis=2)
        i,k=np.where(select)
        if not len(i):
            continue
        x=h[i,0]
        dx=d[i,0]
        r=b[k]-x
        dy=db[k]
        det=cross2(dx,dy)
        scale=np.linalg.norm(dx[:,:2],axis=1)*np.linalg.norm(dy[:,:2],axis=1)
        if np.any(abs(det)<=eps*scale):
            raise ValueError('parallel boxes')
        s=cross2(r,dy)/det
        t=cross2(r,dx)/det
        use=np.minimum.reduce([s,1-s,t,1-t])>=-eps
        if not np.any(use):
            continue
        dz=s*dx[:,2]-t*dy[:,2]-r[:,2]
        gap=min(gap,float(min(np.minimum.reduce([s,1-s,t,1-t,abs(dz),abs(det)/scale])[use])))
        if gap<=1.e-9:
            raise ValueError('projection')
        signs.extend(np.sign(det[use]*dz[use]).tolist())
    return sum(signs)/2,gap,len(signs)

def loops(m,e,inside,copy):
    phase=2*pi*(np.arange(m)+.271*copy)/m
    d=copy/32
    u,v,z=np.cos(phase),np.sin(phase),np.zeros(m)
    R=(.8 if inside else 1.2)+d
    A=np.stack((4*u,e*4*v,z+d),axis=1)
    B=np.stack((4+R*u,z,-R*v),axis=1)
    C=np.stack((-4-(1.5+d)*u,z,(1.5+d)*v),axis=1)
    return [A,B,C] if e else [B,C]

def sample(m,e,inside):
    X=loops(m,e,inside,0)
    Y=loops(m,e,inside,1)
    rows=[]
    for view in ([.371,-.826,1.],[1.,.497,.293]):
        links=[[link(x,y,view) for y in Y] for x in X]
        M=np.array([[a[0] for a in row] for row in links])
        if not (np.all(M == M.astype(int))): raise ValueError("numerical condition in study 798")
        M=M.astype(int)
        i=int(e!=0)+int(inside)
        blocks=[int(q.sum()) for q in (M[:i,:i],M[i:,i:],M[:i,i:],M,M[:i])]
        rows.append(dict(view=view,gap=min(a[1] for row in links for a in row),matrix=M.tolist(),blocks=blocks))
    return dict(m=m,e=e,inside=inside,rows=rows)

def wall(m):
    # Radial integration of sin(f) df; unit disk in coordinates (phi,t).
    x,w=np.polynomial.legendre.leggauss(m)
    r=(1+x)/2
    w=w/2
    kernel=lambda s:np.exp(-1/(1-s*s))
    n=pi/(w @ kernel(r))
    f=n*r*(kernel(r[:,None]*r) @ w)
    mass=float(2*pi*w @ (np.sin(f)*n*kernel(r))/(4*pi))
    k=[0.,-mass]
    c=[0.,mass]
    pair=lambda a,b:a[0]*b[1]-a[1]*b[0]
    vals=[[e,-2*pair([e,0],k),-2*pair([e,0],c)] for e in (-1,0,1)]
    shift=.375
    halves=[]
    for a in (0,pi):
        x=a+pi*r
        # area integrals over (x,y) and A wedge F in 3D
        area=float(2*pi*pi*w @ np.sin(x))
        A=np.stack((np.zeros(m),-np.cos(x)/(4*pi),np.full(m,shift/(2*pi))),axis=1)
        F=np.stack((np.zeros(m),np.zeros(m),np.sin(x)/(4*pi)),axis=1)
        cut=float(4*pi**3*w @ np.sum(A*F,axis=1))
        halves.append([area/(4*pi),cut])
    return dict(m=m,k=k,c=c,vals=vals,halves=halves)

def compute():
    X=loops(64,1,False,0)
    try:
        link(X[1],loops(64,1,False,1)[1],[0,0,1])
    except ValueError:
        reject=True
    else:
        reject=False
    return dict(reject=reject,geom=[sample(m,e,t) for m in (64,128) for e in (-1,0,1)
                                    for t in (False,True)],tests=[wall(m) for m in (64,128)])
