from pathlib import Path
import json
from math import sqrt, exp
from types import SimpleNamespace
import numpy as np

p=Path(__file__).resolve().parents[1]
I=np.eye(3)
a=0.6
b=sqrt(1-a*a)
step=2.e-5

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def unit(v):
    return v/np.linalg.norm(v)

def jet(n,G,m):
    n=unit(np.array(n,dtype=float))
    proj=I-n[:,None]*n
    return n,proj@G,proj@m

def physical(q):
    n,G,m=q
    C=I+G@G.T
    h=sqrt(np.linalg.det(C)+m@C@m)
    V=C@m/h
    M=C-np.outer(V,V)
    d=sqrt(np.linalg.det(M))
    T=d*np.linalg.solve(M,G)
    S=-G.T@m
    j=-np.cross(n,T.T).T
    return SimpleNamespace(**locals())

def state(q):
    f=physical(q)
    Y=np.cross(f.n,f.G.T).T
    T=np.vstack([I,Y])
    X=np.einsum('i,j,k->ijk',*T.T)
    z=(X+X.transpose(1,2,0)+X.transpose(2,0,1))
    z=(z-z.swapaxes(1,2))/f.h
    r=np.r_[f.S,np.cross(f.n,f.m)]/f.h
    C=np.zeros((6,6))
    for i in range(3):
        C[3:,i]=2*np.cross(Y[:,(i+1)%3],Y[:,(i+2)%3])/f.h
    C-=C.T.copy()
    return SimpleNamespace(h=f.h,z=z,r=r,C=C,f=f)

def contract(z,R):
    return np.einsum('ijk,jk->i',z,R)/2

def inner(z,y):
    return np.sum(z*y)/6

def read(x,y):
    Z=x.z-y.z
    P=x.r-y.r
    E=x.h*(inner(Z,Z)+P@P)/2
    F=E*x.r[:3]-x.h*np.array([P@contract(Z,R) for R in x.z[:3]])
    return np.r_[E,F]

def pair_source(x,y,dy):
    Z=x.z-y.z
    P=x.r-y.r
    rot=np.zeros((6,6))
    rot[3:,3:]=np.cross(P[3:],I).T
    val=6*inner(Z,np.einsum('il,ljk->ijk',rot,y.z))+P@contract(y.z,x.C-y.C)
    for i,(z,r) in enumerate(dy):
        val+=r@contract(Z,Z[i])+P@contract(z,Z[i])-P[i]*(inner(Z,z)+P@r)
    kz=inner(y.z,y.z)-y.z[0,1,2]**2
    K=4*(sqrt(max(0,kz))+sum(sqrt(inner(z,z)+r@r) for z,r in dy))
    return np.array([x.h*val,K*read(x,y)[0]])

def spatial(q):
    n,G,m=q
    # First jet of a normalized affine map and a projected affine momentum.
    D=np.array([[.4,-.8,.7],[.3,.5,-.4],[-.2,.7,.1]])
    return [(v,-np.outer(n,v@G),D[:,i]-n*(n@D[:,i]+v@m))
            for i,v in enumerate(G.T)]

def shift(q,d,k):
    return tuple(x+k*y for x,y in zip(q,d))

def bundle(q):
    f=physical(q)
    pairs=[tuple(state(shift(q,d,k)) for k in (step,-step)) for d in spatial(q)]
    div=sum((s.f.T[:,i]-t.f.T[:,i])/(2*step) for i,(s,t) in enumerate(pairs))
    dm=div+(np.sum(f.G*f.T)-f.m@f.V)*f.n
    dG=np.column_stack([(s.f.V-t.f.V)/(2*step) for s,t in pairs])
    time=tuple(state(shift(q,(f.V,dG,dm),k)) for k in (step,-step))
    return [time]+pairs

def test(x,y):
    u,v=bundle(x),bundle(y)
    X,Y=state(x),state(y)
    dz=[((s.z-t.z)/(2*step),(s.r-t.r)/(2*step)) for s,t in v[1:]]
    direct=sum((read(s,l)[i]-read(t,m)[i])/(2*step)
               for i,((s,t),(l,m)) in enumerate(zip(u,v)))
    curl=sum((s.h*s.z[i]-t.h*t.z[i])/(2*step) for i,(s,t) in enumerate(u[1:]))/X.h
    flux=np.column_stack([X.h*(X.r[i]*X.r-contract(X.z,X.z[i])) for i in range(3)])
    raw=np.vstack([X.f.G.T@X.f.T-X.f.d*I,X.f.j])
    E,*F=read(X,Y)
    return [E/X.h,np.linalg.norm(F)/E,direct,*pair_source(X,Y,dz),
            np.max(abs(X.C-curl)),np.max(abs(raw-flux)),X.h,E]

def original(X):
    f=X.f
    return np.r_[X.h-a*X.h*X.r[5]-b,f.S-a*f.j[2]]

def compute_data():
    x=jet([1,-2,3],[[2,-.4,.3],[.2,1,-1.7],[.3,-.6,.9]],[-1,.3,1.8])
    y=jet([2,1,-1],[[-.6,.7,.9],[.8,-1,.4],[.7,1,.4]],[.4,1,-.8])
    X,Y=state(x),state(y)
    rotor=state(jet(I[0],0*I,a/b*I[1]))
    g=.75
    wave=state(jet(I[0],g*np.outer(I[1],I[2]),(a-b*g)/(b+a*g)*I[1]))
    Q=read(wave,rotor)
    start,lost,tau,rate,T=2.,.4,.5,.3,2.
    return {k:[float(i) for i in v] for k,v in dict(
        forward=test(x,y),reverse=test(y,x),zero=read(X,X),
        restored=[*read(X,rotor),*original(X)],
        edge=[*Q,Q[3]-b*Q[0]],
        weights=[start*exp(-rate*tau)*lost,(start-start*lost)*exp(-rate*T)]
    ).items()}

replay_data = compute_data
