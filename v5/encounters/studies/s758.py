from pathlib import Path
import numpy as np
from itertools import combinations, product
import json

root=Path(__file__).resolve().parents[1]
def encode(z):
    return json.dumps(z,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'
u,v=np.eye(2)
f=np.array([0.,0.,1.])
axes=np.array([[1.,0.,0.],[.5,np.sqrt(.75),0.],[-.5,np.sqrt(.75),0.]])
N=np.vstack([axes,-axes,-f,f])
eta=np.diag([-1.,1.,1.,1.])
def coefficient(g,vectors):
    # Four distinct tags, z_j^2=0. Only minors up to size two enter.
    K=np.array([np.r_[1.,-N[j]]*sg for j,sg in zip(g,[1,-1,1,-1])])
    pairs=list(combinations(range(4),2))
    M={}
    for i,j in pairs:
        M[i,j]=eta @ (np.outer(K[i],K[j])+np.outer(K[j],K[i]))*(vectors[i] @ vectors[j])
    d4=sq=0.
    for ij,A in M.items():
        B=M[tuple(k for k in range(4) if k not in ij)]
        for i,j in pairs:
            d4+=A[i,i]*B[j,j]-A[i,j]*B[j,i]
        sq+=np.trace(A)*np.trace(B)
    return -.5*d4+.125*sq

def coeff(kind):
    b=np.array([np.cos(-np.pi/4+.02*(kind==2)), np.sin(-np.pi/4+.02*(kind==2))])
    plus=[u,v,u]
    minus=[v,u,v] if kind==1 else [u,v,v]
    return np.array([[coefficient((i,6,i+3,7),[a,b,c,h]) for h in (u,v)]
                     for i,(a,c) in enumerate(zip(plus,minus))])

def F(q):
    return np.exp(1-1/np.maximum(1.-q,1.e-6))
def winding(z):
    return float(np.angle(np.roll(z,-1)*z.conj()).sum()/(2*np.pi))

def D(X,rule,raw=False):
    x,y,z=X.T
    t,w=rule
    if raw:
        def direction(a):
            Y=X[:,None,:]+t[None,:,None]*a
            return F((Y*Y).sum(axis=-1))
        base=direction(2*f)*w
        return np.array([(base*direction(f-n)*direction(f+n)).sum(axis=1) for n in axes]).T
    r2=(x*x+y*y)[:,None]
    a=r2+(z[:,None]+t)**2+t*t
    base=F(r2+(z[:,None]+2*t)**2)*w
    vals=[]
    for n in axes:
        g=(2*(X @ n))[:,None]*t
        vals.append((base*F(a+g)*F(a-g)).sum(axis=1))
    return np.array(vals).T

def circle(n,r,z):
    t=2*np.pi*np.arange(n)/n
    return np.stack([r*np.cos(t),r*np.sin(t),np.full(n,z)],axis=1)
def line(P):
    x,y=P.T
    w=x+1j*y
    return [winding(w),winding(w*w),float(min(abs(w)))]

def read(M,rule,phi,n):
    # Synthetic leading profile translating rigidly at the selected instant.
    X=circle(n,.375,0.)
    h=.002
    step=h/40
    a=h**3
    I=np.eye(3)
    def field(Y):
        U=-a*(D(Y,rule) @ M)*np.sin(Y[:,2:3]/h+phi)
        return np.column_stack([np.sqrt(1-(U*U).sum(axis=1)),U])
    def data(Y):
        point=field(Y)
        grad=np.stack([(field(Y+k*step)-field(Y-k*step))/(2*step) for k in I],axis=1)
        grad-=point[:,None,:]*(grad*point[:,None,:]).sum(axis=2,keepdims=True)
        J=np.concatenate([-grad[:,2:3,:],grad],axis=1)
        g=eta+J @ J.transpose(0,2,1)
        mom=-np.sqrt(-np.linalg.det(g))[:,None]*(np.linalg.inv(g) @ J)[:,0,:]
        return point,mom
    A,pi=data(X)
    dp=np.stack([(data(X+j*step)[1]-data(X-j*step)[1])/(2*step) for j in I],axis=1)
    dp-=A[:,None,:]*(dp*A[:,None,:]).sum(axis=2,keepdims=True)
    T=np.concatenate([pi[:,None,:],h*dp],axis=1)
    e=I[1]-A[:,1:2]*A
    e/=np.linalg.norm(e,axis=1)[:,None]
    c=e+1j*np.cross(A,e)
    q=(((T*c[:,None,:]).sum(axis=2))**2).sum(axis=1)
    angles=2*np.pi*np.arange(n)/n
    return [winding(q),winding(q.conj()),winding(q*np.exp(-2j*angles)),min(abs(q))*(h/a)**2]

def volume(n,band):
    r,w=np.polynomial.legendre.leggauss(n)
    rule=np.polynomial.legendre.leggauss(3*n)
    lo,hi,b=(.25,.5,.25) if band else (0.,1.,np.sqrt(2.))
    R=(r+1)*(hi-lo)/2+lo
    angle=np.pi*np.arange(2*n)/(2*n)
    W=(hi-lo)/2*w*R
    A=B=diff=direct=0.
    m=coeff(0)
    for z,k in zip(b*(1+r)/2,b*w):
        X=np.array([np.outer(R,np.cos(angle)).ravel(),np.outer(R,np.sin(angle)).ravel(),np.full(2*n*n,z)]).T
        Y=D(X,rule)
        def integrate(vals):
            return 2*np.pi*k*(W @ vals.reshape(n,2*n).mean(axis=1))
        A+=integrate(Y[:,0]**2)
        B+=integrate(Y[:,0]*Y[:,1])
        diff+=integrate((Y[:,0]-Y[:,1])**2)/2
        direct+=integrate(((Y @ m)**2).sum(axis=1))
    return dict(A=A,B=B,diff=diff,work=direct/128,control=16*(3*A+6*B)/128)

def compute():
    triples=[]
    for i,j,k in product(range(7),repeat=3):
        if i<=k and np.linalg.norm(N[i]-N[j]+N[k]-f)<1e-12:
            triples.append([i,j,k])
    mats=[coeff(i) for i in range(3)]
    result=[]
    for n in (12,18,24):
        rule=np.polynomial.legendre.leggauss(4*n)
        ring=[]
        for r,z in [(.25,0.),(.375,.125),(.5,.25),(.5,0.)]:
            X=circle(8*n,r,z)
            Y=D(X,rule)
            err=np.max(abs(Y-D(X,rule,True)))
            series=[line(Y @ m) for m in mats]+[line(np.delete(Y,j,1) @ np.delete(mats[0],j,0)) for j in range(3)]
            ring.append(dict(err=err,series=series))
        result.append(dict(n=n,ring=ring,all=volume(n,False),band=volume(n,True)))
    t,w=np.polynomial.legendre.leggauss(128)
    rad=(t+1)/2
    price=7*np.pi*(w @ (rad**2*F(rad**2)**2))
    rule=np.polynomial.legendre.leggauss(80)
    readout=[[read(M,rule,phi,72) for phi in [0.,1.2,np.pi/2]] for M in mats[:2]]
    return dict(triples=triples,mats=[m.tolist() for m in mats],grid=result,price=price,readout=readout,
                equal=float(np.linalg.norm(mats[0].sum(axis=0))))
