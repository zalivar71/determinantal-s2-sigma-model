from pathlib import Path
import math
import json
from itertools import product
import numpy as np
from numpy.polynomial import chebyshev as cheb

p=Path(__file__).resolve().parents[1]
b=math.tau
f=lambda x:x*(1-x*x)
y0=lambda x:(1+x+1/16)/2
lo,hi=0.5,15/16
for _ in range(60):
    x=(lo+hi)/2
    if f(x)>2*f(y0(x)):
        hi=x
    else:
        lo=x
x=(lo+hi)/2
y=y0(x)
dstar=4*math.sqrt(7)/3
signs=list(product((1,-1),repeat=3))

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def inv(M):
    return [(r,w,-s) for r,w,s in M[::-1]]

def reflect(M):
    # reflected curve is written as an inverse rotation with reversed initial w
    return [(r,-w.conjugate(),-s) for r,w,s in M]

def rot(z,M):
    return [(r,z*w,s) for r,w,s in M]

def blocks(lam):
    r=math.cos(lam*math.acos(.75))
    A=[(r,-1j,1)]
    B=rot(-1,A)
    first=A+B+inv(A)+inv(B)
    a=math.cos(lam*math.acos(x))
    lo,hi=y,1.
    for _ in range(60):
        h=(lo+hi)/2
        if f(h)>f(a)/2:
            lo=h
        else:
            hi=h
    h=(lo+hi)/2
    U=[(a,w,1) for w in (1,-1)]
    V=[(h,w,-1) for w in (1,-1)]
    zU,zV=np.exp(2j*b*a),np.exp(-2j*b*h)
    B0=V+rot(-1/zV,V)
    other=U+B0+B0+rot(-1/(zU*zV**4),U)
    return first,other

def data(M):
    z=1+0j
    Z=0j
    Q=0j
    n=L=0.
    panels=[]
    for r,w,s in M:
        a=math.sqrt(max(0,1-r*r))
        z0=np.exp(1j*b*s*r)
        Z+=z*(a/(1j*r))*(z0-1)*w
        panels.append((z*s*a*w,s*r))
        Q+=b*s*a**3*1j*w
        n+=b*s*f(r)
        z*=z0
        L+=b*a
    return z,Z,[n,Q.real,Q.imag],L,panels

def controls():
    errs=[]
    for l in np.linspace(0,1,7):
        for j,M in enumerate(blocks(l)):
            z,Z,Q,L,_=data(M)
            r,U,T,_,_=data(inv(M))
            t,P,K,_,_=data(reflect(M))
            errs.extend([*map(abs,Q+T+K),abs(r*z-1),abs(U+Z/z),abs(t-z.conjugate()),abs(P-Z.conjugate())])
            if j:
                errs.append(abs(Z))
    A,B=blocks(1.)
    res=[]
    for m in (1,2,3):
        for s in product((1,-1),repeat=m):
            for fn in (inv,reflect):
                M=sum([M if t==1 else fn(M) for M,t in zip([A,B,B],s)],[])
                z,Z,Q,L,_=data(M)
                errs.append(abs(Z/z-dstar*1j**m*math.prod(s)))
        diff=0j
        for bits in product((0,1),repeat=m):
            M=sum([M for M,t in zip([A,B,B],bits) if t],[])
            z,Z,_,_,_=data(M)
            diff+=(-1)**(m-sum(bits))*Z/z
        errs.append(abs(diff-dstar*1j*(1j-1)**(m-1)))
        bound=L*b*b*(2*(1+2*b*L)+b+1)+2*b**3
        res.append([m,L,math.pi*dstar/(2*bound)])
    z,Z,_,_,_=data(A+B+inv(B)+inv(A))
    errs.extend([abs(z-1),abs(Z)])
    return dict(x=x,y=y,max_error=max(errs),bounds=res)

def grid(n):
    v=-np.cos(np.arange(n+1)*math.pi/n)
    v[0],v[-1]=-1,1
    V=cheb.chebvander(v,n)
    P=cheb.chebint(np.eye(n+1),lbnd=-1,axis=0)
    return (v+1)*math.pi,math.pi*(cheb.chebvander(v,n+1) @ P @ np.linalg.inv(V))

def evolve(U,B0,rates,G,steps):
    # U = parallel components, indexed by history, panel, interpolation node
    def rhs(X,Y):
        da=(Y.conjugate()[:,None,None]*X).imag @ G.T
        da[:,1:,:]+=np.cumsum(da[:,:-1,-1],axis=1)[:,:,None]
        return -1j*da*X
    h=b/steps
    for z,r in zip(B0.T,rates.T):
        y=z
        mult=np.exp(.5j*h*r)
        for _ in range(steps):
            mid=y*mult
            end=mid*mult
            k1=rhs(U,y)
            k2=rhs(U+h/2*k1,mid)
            k3=rhs(U+h/2*k2,mid)
            k4=rhs(U+h*k3,end)
            U=U+h/6*(k1+2*k2+2*k3+k4)
            y=end
    return U

def reconstruct(U,G,initial):
    # Each panel starts in its own local frame N,T,H. Last column accumulates Q.
    D=np.zeros(U.shape+(4,4))
    D[...,1,0]=U.real
    D[...,2,0]=U.imag
    D[...,0,1]=-U.real
    D[...,0,2]=-U.imag
    D[...,1,3]=-U.imag
    D[...,2,3]=U.real
    A=np.eye(4)
    for _ in range(49):
        prevA=A
        Y=A @ D
        A=np.eye(4)+(G @ Y.reshape(*U.shape,16)).reshape(D.shape)
    residual=np.max(abs(A-prevA))
    F=np.tile(np.eye(4),(len(U),1,1))
    F[:,1,1]=F[:,2,2]=initial.real
    F[:,2,1]=initial.imag
    F[:,1,2]=-initial.imag
    qs=[]
    for j in range(U.shape[1]):
        F=F @ A[:,j,-1]
        qs.append(F[:,:3,3].copy())
    return F[:,:3,0],np.array(qs),residual

def walsh(Y):
    s=np.array(signs)
    return np.array([np.prod(s[:,[j for j in range(3) if mask>>j&1]],axis=1) @ Y/8
                     for mask in range(8)])

def solve(e,n,steps):
    theta,G=grid(n)
    A,B=blocks(1.)
    seq=[sum([M if i==1 else inv(M) for i,M in zip(s,(A,B,B))],[]) for s in signs]
    dat=[data(M) for M in seq]
    Z=np.array([row[0] for row in dat])
    a,r=np.array([row[4] for row in dat]).transpose(2,0,1)
    rho=math.sqrt(1-e*e)
    a0=np.full((8,1),e+0j)
    r0=np.full((8,1),rho)
    U=a0[:,:,None]*np.exp(1j*r0[:,:,None]*theta)
    V=a[:,:,None]*np.exp(1j*r[:,:,None]*theta)
    Ut=evolve(U,a,r,G,steps)
    Vt=evolve(V,a0,r0,G,steps)
    P,Q,R=reconstruct(Ut,G,1/Z)
    P2,Q2,R2=reconstruct(Vt,G,np.full(8,np.exp(-1j*b*rho)))
    Rq=Q[-1]-b*e*e*np.array([rho,0,e])
    Lq=np.array([Q2[3],Q2[15]-Q2[3],Q2[-1]-Q2[15]])
    norm=math.pi*e*e*dstar
    wr=walsh(Rq)/norm
    wp=walsh(P-np.array([1.,0.,0.]))/norm
    wl=np.array([walsh(t)[-1] for t in Lq])/norm
    return dict(e=e,n=n,steps=steps,raw_R=Rq.tolist(),raw_L=Lq.tolist(),raw_P=P.tolist(),
                right=wr.tolist(),gap=wp.tolist(),left=wl.tolist(),
                fixed_error=max(R,R2),speed_error=float(max(np.max(abs(abs(Ut)-e)),np.max(abs(abs(Vt)-abs(V))))),
                gap_error=float(np.max(abs(P-P2))/norm),balance_error=float(np.max(abs(Rq+Lq.sum(axis=0)))/norm),
                signal_error=float(np.max(abs(wr[-1]-[0,0,1]))),
                low=float(np.max(abs(wr[:-1]))))

def compute():
    return dict(control=controls(),cases=[solve(e,n,k) for e in (.01,.005,.0025) for n,k in [(20,32),(28,64)]])
