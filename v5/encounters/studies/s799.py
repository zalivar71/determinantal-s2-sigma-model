"""Local and finite checks for 799, no nonlinear stepping."""
from pathlib import Path
import numpy as np
import json
from itertools import product

p=Path(__file__).resolve().parents[1]
a=.6
b=np.sqrt(1-a*a)
pi=np.pi

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def parity():
    total=[0]*10
    jumps=[0]*10
    first=None
    for bits in product(range(2),repeat=9):
        j=sum(bits)
        if j%2==0:
            continue
        total[j]+=1
        M=np.reshape(bits,(3,3))
        rows=np.flatnonzero(M.sum(axis=1)%2)
        cols=np.flatnonzero(M.sum(axis=0)%2)
        if len(rows)==len(cols)==1 and M[rows[0],cols[0]]==0:
            jumps[j]+=1
            if first is None or sum(map(sum,first))>j:
                first=M.tolist()
        signed=M*np.array([1,-1,1])+2*np.arange(-4,5).reshape(3,3)
        if not (np.all(signed.sum(axis=1) % 2 == M.sum(axis=1) % 2)): raise ValueError("numerical condition in study 799")
        if not (np.all(signed.sum(axis=0) % 2 == M.sum(axis=0) % 2)): raise ValueError("numerical condition in study 799")
    return dict(total=total,jumps=jumps,first=first)

def jet(rank,z):
    # Tangent axes: azimuth and height. At the pole choose a fixed basis.
    G=np.array([[float(rank>0),.0,.0],[.0,float(rank>1),.0]])
    V=np.array([.25,-.125])
    A=np.array([a*np.sqrt(1-z*z),0.])
    C=np.eye(2)+G @ G.T
    M=C-np.outer(V,V)
    T=np.column_stack((V,G))
    g=np.diag([-1.,1.,1.,1.])+T.T @ T
    d=np.sqrt(-np.linalg.det(g))
    L=d*np.linalg.inv(M)
    P=L @ V
    h=np.sqrt(np.linalg.det(C)+P @ C @ P)
    w=h-A @ P-b
    J=-G.T @ L @ (V-A)
    u=-G.T @ np.linalg.solve(C,V)
    err=max(abs(w-(d+(V-A) @ P-b)),abs(d*d-np.linalg.det(M)),
            abs(1-d*d/np.linalg.det(C)-u @ u-np.linalg.norm(V+G @ u)**2),
            max(abs(u+G.T @ (V+G @ u))),max(abs(V-C @ P/h)))
    return dict(rank=rank,z=z,w=float(w),speed=float(np.linalg.norm(J)/w),
                gap=float(np.linalg.norm(u-J/w)),price=float(np.sqrt(b*b+(a*z)**2)-b),err=float(err))

def sizes(r):
    l=.25
    m=4*pi*r**3/3*(np.sqrt(b*b+a*a*l*l)-b)
    W=5.5*m
    K=int(W/m)
    step=.125
    D=K*(3*r+step)
    return dict(r=r,m=float(m),W=float(W),K=K,D=D,speed=2*D/step,radius=3*D+step)

def radial(n):
    x,w=np.polynomial.legendre.leggauss(n)
    r=(x+1)/2
    def mass(h):
        y=h*r
        return float(4*pi*h/2*w @ (y*y*np.exp(-1/(1-y*y))))
    norm=mass(1.)
    vals=[]
    for j in (1,3,7,15,31,63):
        h=2/(1+j)
        q=mass(h)/norm
        bound=4*pi*h**3/(3*np.e*norm)
        vals.append([j,q,bound])
    # eta(t)=exp(4-1/(t(1-t))); |eta'|<=16 by u^2 exp(4-u), u>=4.
    t=np.linspace(.001,.999,999)
    d=1/(t*(1-t))
    speed=float(np.max(abs(np.exp(4-d)*d*d*(1-2*t)))/(6*17))
    # A model integrable area density under spatial scaling.
    area=[]
    for length in (.5,2.):
        B=np.exp(-1/(1-r*r))/length**2
        L=float(2*pi*w @ ((r*length)**2*length*B))
        Q=float(2*pi*w @ ((r*length)**2*length*B*B))
        area.append([length,L,Q,float(np.sqrt(L*Q)),float(np.sqrt((3*L)*(3*Q)))])
    return dict(n=n,vals=vals,norm=norm,area=area,speed=speed)

def compute():
    return dict(parity=parity(),jets=[jet(j,z) for j in (0,1,2) for z in (0.,.75,1.)],
                sizes=[sizes(r) for r in (.5,2.)],radial=[radial(n) for n in (64,128)],
                fractions=[dict(k=k,minimum=(k-1)/k,visits=[i%k for i in range(2*k)]) for k in (3,7)])
