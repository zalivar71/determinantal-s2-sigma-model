from pathlib import Path
import numpy as np
from itertools import combinations, product
import json

root=Path(__file__).resolve().parents[1]
def encode(z):
    return json.dumps(z,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

r=np.sqrt(7)
N=dict(zip('abcdepqf',np.array([[-1,2,-2],[1,2,-2],[1,1,r],[2,1,-2],[2,-1,-2],
                               [-1,1,r],[1,-1,r],[-1,-1,r]],float)/3))
cases=[('abcp','edpf'),('edcq','abqf')]
eta=np.diag([-1.,1.,1.,1.])
def paths(first,last):
    mid=N[first[3]]
    X={j:-N[j] if j in first[:3] else mid-2*N[j] for j in 'abcde'}
    projections=[[(v[1]-v[0])*L for v in X.values()] for L in (10000,20000)]
    gaps=[]
    for i,j in product(first[:3],last[:2]):
        v=N[i]-N[j]
        a=mid-N[j]
        gaps.append(np.linalg.norm(a-v*(v @ a)/(v @ v)))
    phases=[]
    for g in (first,last):
        v=np.array([N[j] for j in g[:3]])
        phases.append([np.linalg.norm(v.sum(axis=0)-2*w)**2-1 for w in v]+
                      [np.linalg.norm(v[0]-v[1]+v[2]-N[g[3]]),v.sum(axis=0) @ v.sum(axis=0)-9])
    leaves=[]
    for missing in '-abcde':
        live=set('abcde')-{missing}
        for g in (first,last):
            if set(g[:3])<=live:
                live.add(g[3])
        leaves.append(int('f' in live))
    return dict(order=projections,gap=min(gaps),phases=phases,tree=leaves)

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

def action(g):
    return np.array([coefficient(g,np.eye(2)[list(idx)]) for idx in product(range(2),repeat=4)]).reshape((2,)*4)
def apply(D,a,b,c):
    return np.einsum('ijkl,i,j,k->l',D,a,b,c)

def test(tensors,theta,phi,ang):
    def vec(x):
        return np.array([np.cos(x+ang),np.sin(x+ang)])
    U,V,C=vec(0),vec(theta),vec(phi)
    rows=[]
    for (f,l),R,W in zip(cases,[U,V],[V,U]):
        D,E=tensors[f],tensors[l]
        P=apply(D,R,R,C)
        B=apply(E,W,W,P)
        ref=apply(E,W,W,C)
        rows.append(dict(first=P @ P,out=B @ B,reset=(P @ P)*(ref @ ref)))
    return rows

def envelope(g,h,x,n):
    def F(y):
        return np.exp(1-1/np.maximum(1.-(y*y).sum(axis=-1),1.e-6))
    v,b=np.polynomial.legendre.leggauss(n)
    v,b=2*v,2*b
    y=x+v[:,None]*(N[h[3]]-N[h[2]])
    second=b.copy()
    for j in h[:2]:
        second*=F(x+v[:,None]*(N[h[3]]-N[j]))
    first=np.ones((n,n))
    for j in g[:3]:
        first*=F(y[:,None,:]+v[None,:,None]*(N[g[3]]-N[j]))
    return float(second @ (first @ b))

def compute():
    tensors={g:action(g) for row in cases for g in row}
    rows=[]
    for th in [0.,np.pi/6,np.pi/4,np.pi/2]:
        for ph in [0.,th,th/2,th/2+np.pi/2,.27]:
            rows.append(dict(th=th,ph=ph,main=test(tensors,th,ph,0.),turn=test(tensors,th,ph,.63)))
    grid=[]
    for n in (48,96,192):
        vals=[]
        for x in [np.zeros(3),np.array([.17,-.13,.08])]:
            vals.append([envelope(*cases[0],x,n),envelope(*cases[1],x[[1,0,2]],n)])
        grid.append(dict(n=n,values=vals))
    return dict(unit=max(abs(v @ v-1) for v in N.values()),paths=[paths(*c) for c in cases],
                tensors={k:v.tolist() for k,v in tensors.items()},rows=rows,grid=grid)
