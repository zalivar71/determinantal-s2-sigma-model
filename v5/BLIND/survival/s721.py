from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq

p=Path(__file__).resolve().parents[1]
times=[0.,3.5,4.,4.5,5.5,6.5,7.5,11.,12.]
bits=[(-1,-1),(-1,1),(1,-1),(1,1)]
k=[.4275,.3475]


def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'


def step(x):
    a=np.exp(-1/np.maximum(x,1e-100))
    b=np.exp(-1/np.maximum(1-x,1e-100))
    return a/(a+b)


def deriv(x):
    y=np.clip(x,1e-10,1-1e-10)
    a=np.exp(-1/y)
    b=np.exp(-1/(1-y))
    return a*b/(a+b)**2*(y**-2+(1-y)**-2)


def A(s):
    return np.sin(2*s)*(1+.55*np.cos(2*s)+.16*np.cos(s)+.05*np.sin(s))


def tensor(j,mode,sign):
    delta=.01
    u=3.4+j
    v=k[j]/np.sqrt(1+k[j]**2)
    s=brentq(lambda z:A(z)-delta*v*u,j*np.pi,j*np.pi+.1)
    Ap=A(s+1j*1e-20).imag/1e-20
    h=-A(s)
    u=-h/(v*delta)
    X=sign*4*delta**2*step(u-3-j) if mode=='R' else 0.
    Xs=sign*4*delta*deriv(u-3-j)*Ap/v if mode=='R' else 0.
    factor=1+(X*X+h*h)/4
    N=np.array([X,h,2.])/factor-[0.,0.,1.]
    Ns=np.array([Xs,-Ap,0.])/factor-np.array([X,h,2.])*(X*Xs-h*Ap)/(2*factor**2)
    G=np.outer(Ns/8,[-np.sin(s),np.cos(s),0.])
    pi=np.array([sign*4*delta/v*Ap/8*deriv(u-3-j) if mode=='V' else 0.,0.,0.])
    C=np.eye(3)+G @ G.T
    S=-G.T @ pi
    H=np.sqrt(np.linalg.det(C)+pi @ C @ pi)
    vel=C @ pi/H
    Y=np.column_stack([vel,G])
    eta=np.diag([-1.,1.,1.,1.])
    g=eta+Y.T @ Y
    inv=np.linalg.inv(g)
    d=np.sqrt(-np.linalg.det(g))
    T=eta-d*inv
    recovered=-d*Y @ inv[:,0]
    Q=np.cross(N,pi)
    error=max(abs(N @ N-1),abs(N @ vel),max(abs(1+T[0,0]-H),np.max(abs(T[0,1:]-S))),
              np.max(abs(recovered-pi)),np.max(abs(Q-np.cross(N,recovered))))
    return dict(N=N.tolist(),Q=Q.tolist(),T=T.tolist(),S=S.tolist(),error=float(error))


def radial():
    x,w=roots_legendre(96)
    def W(r):
        return (4*step(2-r)-step(2-.5*r))/3
    split=brentq(W,1,2)
    def integ(a,b):
        r=a+(x+1)*(b-a)/2
        return float(w@(r*W(r))*(b-a)/2)
    return [integ(0,1)+integ(1,split),integ(split,2)+integ(2,4)]


def center(mode,j,sign,t,nodes):
    # Azimuthal average of X^2-Y^2 and its radial derivative vanishes on the axis.
    x,w=nodes
    if not t:
        return -1.
    edges=np.unique(np.r_[-t,np.arange(0.,t),t])
    val=0.
    for a,b in zip(edges,edges[1:]):
        z=a+(x+1)*(b-a)/2
        f=step(z-1)*step(10-z)-1
        slope=deriv(z-1)*step(10-z)-step(z-1)*deriv(10-z)
        if mode=='V':
            arr=f+z*slope+t*4*sign*deriv(z-3-j)
        else:
            f=f+4*sign*step(z-3-j)*step(7+j-z)
            slope=slope+4*sign*(deriv(z-3-j)*step(7+j-z)-step(z-3-j)*deriv(7+j-z))
            arr=f+z*slope
        val+=w @ arr*(b-a)/(4*t)
    return float(val)


def geometry(n):
    s=2*np.pi*(np.arange(n+1)+.371)/n
    chi=np.array([step(2-12*abs(np.angle(np.exp(1j*(s-j*np.pi))))/np.pi) for j in range(2)])
    return A(s),chi


def count(grid,D):
    a,chi=grid
    B=.2**2*(1+(np.array(D)-1)@chi)+1j*a
    phase=np.angle(B[1:]*np.conj(B[:-1]))
    w=np.sqrt(B)
    w*=np.r_[1,np.cumprod(np.where(abs(w[1:]+w[:-1])<abs(w[1:]-w[:-1]),-1,1))]
    components=1 if abs(w[0]+w[-1])<abs(w[0]-w[-1]) else 2
    link=None
    if components==2:
        height=-w.imag
        radial_diff=np.sqrt(64+16*w.real-height**2)-np.sqrt(64-16*w.real-height**2)
        i=np.where(radial_diff[:-1]*radial_diff[1:]<0)[0]
        u=radial_diff[i]/(radial_diff[i]-radial_diff[i+1])
        top=height[i]*(1-u)+height[i+1]*u
        link=float(np.sign(top*(radial_diff[i+1]-radial_diff[i])).sum()/2)
    return dict(turns=float(phase.sum()/(2*np.pi)),jump=float(max(abs(phase))),count=components,link=link)


def compute():
    grids=[geometry(n) for n in (8192,16384)]
    nodes=[roots_legendre(n) for n in (48,96)]
    out=[]
    for mode in ('V','R'):
        for signs in bits:
            for t in times:
                values=[[center(mode,j,s,t,x) for j,s in enumerate(signs)] for x in nodes]
                a=1-.5*step(t-1)*step(10-t)
                D=[-v/a for v in values[-1]]
                out.append(dict(mode=mode,signs=list(signs),t=t,center=values,
                                geometry=[count(grid,D) for grid in grids]))
    return dict(theta=float(brentq(lambda x:step(x)-.25,0.,1.)),radial=radial(),
                tensors=[dict(mode=mode,j=j,pair=[tensor(j,mode,s) for s in (-1,1)])
                         for mode in ('V','R') for j in range(2)],rows=out)
