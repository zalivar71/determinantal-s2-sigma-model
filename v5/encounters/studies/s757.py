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

import math

tau=1/16
s=2/9
u=(np.array([6.,10.])+2*r)/9
T=2*u*(s+u)
S=T+2*s*s
A=2*s*(s+u)
B=2*s*u
beta=np.sqrt(S[0]/(2*s*s))
hl=B[0]*beta/T[0]
h0=B[1]*beta*S[0]/(T[1]*T[0])
hx=S[1]*S[0]/(A[1]*beta*T[0])
lam=.25*min(h0,hl-h0,hx-h0)
rho=lam/(hx-h0)
sig=T[1]*lam/(A[1]*beta*(hx-h0))

def moments():
    J=np.tile(np.eye(3),(5,1))
    v=np.hstack([N['p']-N[j] for j in 'abc']+[np.zeros(6)])
    w=np.hstack([N['f']-N[j] for j in 'pppde'])
    L=np.stack([v,w],axis=1)
    Q=L.T @ L
    H=J.T @ (J-L @ np.linalg.solve(Q,L.T @ J))
    norm=(2*np.pi*tau**2)**2*(np.pi*tau**2)**1.5/(np.linalg.det(Q)*np.sqrt(np.linalg.det(H)))
    nu=tau**2/2*np.linalg.inv(H)[2,2]
    R=np.block([[J,L,L*0],[J,L*0,L]])
    P=R.T @ R
    a=.5/tau
    eps=10*(math.erfc(a/np.sqrt(2))+np.sqrt(2/np.pi)*a*np.exp(-a*a/2))
    return dict(norm=norm,nu=nu,mu=np.sqrt(2*nu/np.pi),eps=eps,
                full=(2*np.pi*tau**2)**3.5/np.sqrt(np.linalg.det(P)),var=np.linalg.inv(P)[2,2]*tau**2)

def maps(tensors,b):
    e=np.eye(2)
    U=e[0]
    V=np.array([1.,-1j*b])
    def op(g):
        return np.array([apply(tensors[g],U,V.conj() if g[1]=='b' else U,c) for c in e]).T
    return [op(g) @ op(f) for f,g in cases]

def sample(mat,nu,n,amp,turn,slope,erase):
    # Gaussian z weights and one cycle of the local leading oscillation.
    a,b=np.polynomial.legendre.leggauss(40)
    roots=[-10.,0.,10.]
    if slope:
        for i,k in mat:
            if k!=0:
                t=(-(i/(1j*k)).real-h0)/slope/np.sqrt(nu)
                if abs(t)<10 and abs(t)>1e-8:
                    roots.append(t)
    roots.sort()
    z=np.hstack([x+.5*(y-x)*(1+a) for x,y in zip(roots,roots[1:])])
    wt=np.hstack([.5*(y-x)*b for x,y in zip(roots,roots[1:])])*np.exp(-.5*z*z)/np.sqrt(2*np.pi)
    z*=np.sqrt(nu)
    c=np.array([np.ones_like(z),1j*(h0+slope*z)])
    O=mat @ c
    if erase:
        O[1]+=(.5j-O[1]/O[0])*O[0]
    ph=2*np.pi*np.arange(n)/n+turn
    Y=amp*np.real(O.T[:,None,:]*np.exp(1j*ph)[None,:,None])
    pt=np.concatenate([np.sqrt(1-(Y*Y).sum(axis=2,keepdims=True)),Y],axis=2)
    if turn:
        pt=pt[:,:,[0,2,1]]
    dt=2*np.pi/n
    plus,minus=np.roll(pt,-1,axis=1),np.roll(pt,1,axis=1)
    d=(plus-minus)/(2*dt)
    dd=(plus+minus-2*pt)/dt**2
    area=(pt*np.cross(d,dd)).sum(axis=-1)
    e=(d*d).sum(axis=-1)
    w=wt[:,None]/n
    work=(w*e).sum()
    pos=(w*e*(area>0)).sum()/work
    neg=(w*e*(area<0)).sum()/work
    omega=np.sqrt((w*(dd*dd).sum(axis=-1)).sum()/work)
    Z=d-1j*dd/omega
    V=(Z*np.sqrt(w[:,:,None])).reshape(-1,3)
    K=V.T @ V.conj()
    K/=np.trace(K)
    return dict(positive=pos,negative=neg,m=min(pos,neg),purity_loss=np.trace(K-K @ K).real,
                omega=omega,norm=2*work/amp**2)

def compute():
    tensors={g:action(g) for row in cases for g in row}
    info=moments()
    nu=info['nu']
    out=[]
    for scale in [1.,.999,1.001,-1.]:
        rows=[]
        for i,m in enumerate(maps(tensors,beta*scale)):
            P=np.diag([1.,-1j]) @ m @ np.diag([1.,1j])
            if not (np.max(np.abs(P.imag))<1e-14): raise ValueError("numerical precondition")
            vals=[(P.real @ np.array([1.,h0+lam*z])).tolist() for z in (-1.,-.3,0.,.3,1.)]
            data=[sample(m,nu,128,.00005,0.,lam,False)]
            if scale==1.:
                data.extend([sample(m,nu,n,amp,turn,lam,False) for n,amp,turn in
                             [(32,.0002,.7),(64,.0001,.7),(128,.00005,.7)]])
                data.append(sample(m,nu,128,.00005,0.,0.,False))
                data.append(sample(m,nu,128,.00005,0.,lam,True))
            cost=info['norm']/8192*((P.real @ np.array([1.,h0])) @  (P.real @ np.array([1.,h0]))+nu*lam**2*(P.real[:,1] @ P.real[:,1]))
            rows.append(dict(det=np.linalg.det(P.real),vals=vals,data=data,cost=cost))
        out.append(dict(scale=scale,rows=rows))
    return dict(beta=beta,hl=hl,h0=h0,hx=hx,lam=lam,rho=rho,sigma=sig,mom=info,
                incoming=(np.pi*tau**2)**1.5/2*(5+beta**2+h0**2+lam**2*tau**2/2),cases=out)
