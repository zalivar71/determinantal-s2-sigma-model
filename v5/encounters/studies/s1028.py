from pathlib import Path
import json
from math import isqrt, pi
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def intervals(k):
    states={(0,0)}
    L=isqrt(k)
    for _ in range(k):
        states={(s+u,h+1+2*s*u+m) for s,h in states
                for u in (-1,1) for m in range(-L,L+1)}
    missing=set(range(k*k+1))-{h for s,h in states}
    predicted={(s,s*s+j) for s in range(-k,k+1,2) for j in range(-L*k,L*k+1)}
    return [k,L,len(states),len(missing),len(states^predicted)]

def curve(n,c,r,m):
    t=np.arange(n)*2*pi/n
    z=r*np.exp(1j*m*t)
    y=c+z
    yp=1j*m*z
    a=np.exp(1j*t)/np.sqrt(1+abs(y)**2)
    ap=a*(1j-(yp*y.conj()).real/(1+abs(y)**2))
    b=a*y
    bp=ap*y+a*yp
    u=np.stack([a.real,a.imag,b.real],1)/(1-b.imag[:,None])
    v=(np.stack([ap.real,ap.imag,bp.real],1)+u*bp.imag[:,None])/(1-b.imag[:,None])
    return u,v

def linking(n,c,r,m):
    x,v=curve(n,0,0,0)
    y,w=curve(n,c,r,m)
    total=0.
    for a,b in zip(x,v):
        q=a-y
        total+=(np.sum(q*np.cross(b,w),axis=1)/np.linalg.norm(q,axis=1)**3).sum()
    return float(total*pi/n**2)

def jet(l):
    G=l*np.array([[1.,.4,-.7],[.3,.8,.2]])
    C=np.eye(2)+G @ G.T
    h=2+3*l*l
    ev,U=np.linalg.eigh(C)
    root=(U/np.sqrt(ev)) @ U.T
    err=0.
    low=1e6
    for theta in np.arange(11)*2*pi/11:
        P=np.sqrt(h*h-np.linalg.det(C))*root @ np.array([np.cos(theta),np.sin(theta)])
        V=C @ P/h
        X=np.column_stack([V,G])
        eta=np.diag([-1.,1.,1.,1.])
        g=eta+X.T @ X
        d=np.sqrt(-np.linalg.det(g))
        T=eta-d*np.linalg.inv(g)
        err=max(err,abs(T[0,0]+1-h),np.linalg.norm(T[0,1:]+G.T @ P),
                np.linalg.norm(P+d*X @ np.linalg.inv(g)[0]))
        low=min(low,np.linalg.norm(T[0,1:]))
    return [l,float(err),float(low)]

def balance(n):
    r=(np.arange(n)+.5)/n
    weight=(1-r*r)**4*r*r/n
    weight/=weight.sum()
    # Constant map. The last row is a redundant measurement of Q.
    L=np.array([[0.,-1.],[1.,0.],[1.,-2.]])
    a=29*(r*r-.875**2)
    b=np.column_stack([-np.sin(a),np.cos(a)]) @ L.T
    chi=np.maximum(1-(r/.75)**2,0.)**2
    t=np.zeros(3)
    for j in range(7):
        u=a+chi*(b @ t)
        F=weight @ (np.column_stack([np.cos(u),np.sin(u)]) @ L.T)
        if j==0:
            initial=np.linalg.norm(F)
        J=(np.column_stack([-np.sin(u),np.cos(u)]) @ L.T).T @ ((weight*chi)[:,None]*b)
        t-=np.linalg.lstsq(J,F,rcond=None)[0]
    return [n,int(np.linalg.matrix_rank(J)),float(initial),float(np.linalg.norm(F)),float(np.linalg.norm(t))]

def chords(t):
    x=np.arange(19)*.3
    a=np.stack([np.cos(x),np.sin(x),0*x],1)
    v=np.stack([-np.sin(x),np.cos(x),0*x],1)
    b=a*np.cos(t)+v*np.sin(t)
    z=b-a
    l=np.linalg.norm(z,axis=1)
    if l.max()<1e-14:
        return [t,0,0.,0.]
    u=z/l[:,None]
    u[1::2]*=-1
    for j in range(1,len(x)):
        if u[j-1] @ u[j]<0:
            u[j]*=-1
    return [t,1,float(max(abs((a*u).sum(1)+l/2).max(),abs((b*u).sum(1)-l/2).max())),float(l.min())]

def compute_data():
    return dict(intervals=[intervals(k) for k in (3,4,5,10,17)],
                links=[[n,m,linking(n,0,.32,m),linking(n,.58,.09,m)] for n in (96,192) for m in (-3,-1,0,2)],
                jet=[jet(l) for l in (0.,.3,1.,2.)],
                balance=[balance(n) for n in (256,512)],
                chord=[chords(t) for t in (.15,-.7,pi,2*pi)])

replay_data = compute_data
