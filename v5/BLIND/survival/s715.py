from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre

root=Path(__file__).resolve().parents[1]
a=.6
b=.8
R=3.
c=.4
ps=.7
ms=1.1


def encode(d):
    return json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+'\n'


def norm(x):
    return float(np.max(np.abs(x)))


def dot(u,v):
    return np.sum(u*v,axis=-1)


def radius(x,first):
    z=.2*x if first else .2+.1*x
    v=-np.log((z+c)/(2*c) if first else z/c)
    return R*np.sqrt(v/(1+v))


def field(r,first,sign,C,amp=.2):
    # All quadratures and derivative stencils are strictly inside the active ring.
    tilt=c if first else 0.
    E=np.array([math.sqrt(1-tilt**2),0.,tilt])
    Y=np.array([0.,1.,0.])
    K=np.cross(E,Y)
    z=(c+tilt)*np.exp(-r**2/(R**2-r**2))-tilt
    zr=-(z+tilt)*2*r*R**2/(R**2-r**2)**2
    rho=np.sqrt(1-z*z)
    scale=.2 if first else .1
    x=(z-(0 if first else .2))/scale
    if not (np.all(np.abs(x)<1.)): raise ValueError("solver condition")
    bump=amp*np.exp(-1/(1-x*x))
    P=x*(x*x-C) if first else np.ones_like(x)
    Px=3*x*x-C if first else np.zeros_like(x)
    phi=sign*bump*P
    phiz=sign*bump*(Px-2*x*P/(1-x*x)**2)/scale
    er=np.cos(phi)[...,None]*E+np.sin(phi)[...,None]*Y
    ep=np.cross(K,er)
    N=rho[...,None]*er+z[...,None]*K
    G=zr[...,None]*(K-(z/rho)[...,None]*er+(rho*phiz)[...,None]*ep)
    k=np.sqrt(dot(G,G))
    T=G/k[...,None]
    B=np.cross(N,T)
    # Only chi=1 contributes to any difference tested here.
    p=(ps if first else 0)*k/r**2
    m=ms*k/r**2
    Pi=p[...,None]*T+m[...,None]*B
    Q=np.cross(N,Pi)
    S=-dot(G,Pi)
    H=np.sqrt(1+k*k+dot(Pi,Pi)+S*S)
    V=(Pi-S[...,None]*G)/H[...,None]
    D=np.stack([V,G,G*0,G*0],axis=-2)
    eta=np.diag([-1.,1.,1.,1.])
    metric=eta+D @ D.swapaxes(-1,-2)
    A=np.sqrt(-np.linalg.det(metric))[...,None,None]*np.linalg.inv(metric)
    w=H-a*Q[...,2]-b
    return dict(N=N,G=G,V=V,A=A,H=H,S=S,k=k,p=p,m=m,w=w,Q=Q,
                residual=max(norm(dot(N,N)-1),norm(dot(N,Pi)),norm(A[...,0,0]+H),
                             norm(A[...,0,1]+S),norm(dot(B,V)-m/H)))


def volume(first,n):
    x,w=roots_legendre(n)
    v=w*np.exp(-1/(1-x*x))
    C=float((v @ x**4)/(v @ x**2))
    low,high=radius(1.,first),radius(-1.,first)
    r=low+(high-low)*(x+1)/2
    wt=4*math.pi*r*r*w*(high-low)/2
    u,v=[field(r,first,j,C) for j in (1,-1)]
    delta=lambda key:u[key]-v[key]
    return dict(first=first,n=n,C=C,integrals=(wt @ np.column_stack([delta('Q'),delta('H'),delta('w')])).tolist(),
                tensor=max(u['residual'],v['residual'],norm(delta('A')),norm(delta('S')),norm(delta('H'))),
                w=norm(delta('w')),S=norm(u['S']),rank=float(np.min(u['k']*u['m']/u['H'])))


def sample(first,C,h,amp):
    r=radius(np.array([-.42,.18,.54]),first)
    records=[]
    for sign in (1,-1):
        f=field(r[:,None]+h*np.arange(-2,3),first,sign,C,amp)
        at=lambda key:f[key][:,2]
        diff=lambda data:np.einsum('j,ij...->i...',np.array([1.,-8.,0.,8.,-1.])/(12*h),data)
        dN=diff(f['N'])
        ddN=np.einsum('j,ij...->i...',np.array([-1.,16.,-30.,16.,-1.])/(12*h*h),f['N'])
        curvature=dot(at('N'),np.cross(dN,ddN))/dot(dN,dN)**1.5
        arr=f['A'][...,1,1]
        perp=f['A'][...,2,2]
        St=diff(arr)+2*(arr[:,2]-perp[:,2])/r
        H=at('H')
        S=at('S')
        f0=(1-f['S']**2)/f['H']
        recovered=H*(f0[:,2]+.5*r*(diff(f0)-St))-1
        k=np.sqrt(recovered)
        p=-S/k
        m=np.sqrt(H**2-(1+k*k)*(1+p*p))
        dynamic=-4*dot(at('G'),diff(f['V']))/(r*H)
        pred=4*m*k*k*curvature/(r*H**2)
        records.append((pred,dynamic,curvature,St,max(norm(k-at('k')),norm(p-at('p')),norm(m-at('m'))),r*H**2/(8*m*k*k)))
    i,j=records
    actual=i[1]-j[1]
    return dict(expected=(i[0]-j[0]).tolist(),direct=actual.tolist(),curvature=i[2].tolist(),
                recovered=(actual*i[5]).tolist(),inverse=max(i[4],j[4],norm(i[3]-j[3])))


def compute():
    rows=[]
    for first in (True,False):
        for n,h in [(96,.001),(160,.0005)]:
            v=volume(first,n)
            v.update(h=h,test=sample(first,v['C'],h,.2),flat=sample(first,v['C'],h,0.))
            rows.append(v)
    return dict(a=a,R=R,c=c,ps=ps,ms=ms,rows=rows)
