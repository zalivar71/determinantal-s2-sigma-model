from pathlib import Path
import numpy as np
import json
from itertools import product

root=Path(__file__).resolve().parents[1]
def encode(z):
    return json.dumps(z,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'
def rot(x):
    return np.array([[np.cos(x),-np.sin(x)],[np.sin(x),np.cos(x)]])
def area(q):
    return np.linalg.det(q[1:]-q[0])
def quartic(n,angle,flip=1.):
    # Two periodic free waves. The mixed integral is per transverse area.
    s,t=np.meshgrid(np.arange(n)*2*np.pi/n,np.arange(n)*2*np.pi/n)
    k=np.array([1.,-5/13,0,12/13])
    l=np.array([1.,0,0,1.])
    eta=np.diag([-1.,1.,1.,1.])
    J=abs(l @ eta @ k)
    X=np.stack([np.cos(t)+.17*np.sin(3*t),flip*(.6*np.sin(t)+.41*np.cos(2*t))],-1)
    Xt=np.stack([-np.sin(t)+.51*np.cos(3*t),flip*(.6*np.cos(t)-.82*np.sin(2*t))],-1)
    Q=2*np.pi*np.mean(X[...,0]*Xt[...,1]-X[...,1]*Xt[...,0])
    A=np.sin(s+.3)+.31*np.cos(3*s)
    Ap=np.cos(s+.3)-.93*np.sin(3*s)
    App=-np.sin(s+.3)-2.79*np.cos(3*s)
    energy=2*np.pi*np.mean(Ap**2)
    U,V=rot(angle).T
    def vertex(z,b,d):
        C=A[...,None]*U+z*b[...,None]*V
        Cp=Ap[...,None]*U+z*d[...,None]*V
        def split(Y,P):
            M=(P @ np.swapaxes(P,-1,-2)) @ eta
            R=np.einsum('...ij,...j->...i',P,Y)
            R2=(R @ eta*R).sum(axis=-1)
            tr=np.trace(M,axis1=-2,axis2=-1)
            return np.array([-.5*R2,.25*(M*np.swapaxes(M,-1,-2)).sum(axis=(-1,-2))-.125*tr**2])
        D=l[:,None]*Xt[...,None,:]
        H=k[:,None]*Cp[...,None,:]
        L=(split(X+C,D+H)+split(X-C,D-H))/2-split(X,D)-split(C,H)
        return L.mean(axis=(1,2))*(2*np.pi)**2/J
    def test(b,d):
        return (vertex(.5,b,d)-vertex(-.5,b,d))/energy
    slope=test(Ap,App)
    torque=test(A,Ap)
    return dict(n=n,angle=angle,Q=Q,response=slope[0],dbi=slope[1],
                torque=np.max(abs(torque)),jac=J,energy=energy)
def F(x):
    return np.exp(1-1/np.maximum(1-x*x,1e-6))
def price(d):
    x,w=np.polynomial.legendre.leggauss(128)
    r=(x+1)/2
    g=np.exp(-1/(1-r))
    cut=g/(g+np.exp(-1/r))
    C=np.pi*(85**2+w @ ((85+r)*cut**2)+w @ (r*(6*F(r)+5*F(r)**2)))
    CA=w @ F(x)**2/4
    c=d['cost'][-1]
    lam2=c['cf']/(4*CA*C)
    E=CA*lam2/2
    noise=c['c']*d['grid'][-1]['margin']/(2*np.sqrt(2))
    return dict(C=C,CA=CA,lam2=lam2,energy=E,total=C*E,ratio=C*E/c['reader'],
                normalized=noise,raw=noise*E/2)
def geometry():
    points=[]
    for i,x,s,z in product(range(6),[-2,2],[-.25,.25],[-1,1]):
        xi=4*i+z
        tau=13*s+5*x-12*xi
        r=xi-tau
        p=(12*x+5*r)/13
        points.append([abs(p-20*i),abs(tau),abs(tau-(5*x-12*r)/13-s)])
    # d(p,position along ray)/d(x,xi) at fixed s
    M=np.array([[-1.,5.],[5.,-12.]])
    return dict(errors=np.max(points,axis=0).tolist(),flux=abs(np.linalg.det(M))*(1-12/13),
                min_gap=(8.5-2)/5-.25,far_gap=(9.5+2)/5+.25)
def records(g):
    q=np.array(g['cases']['main']['b'])
    cases={k:np.array(z['b']) for k,z in g['cases'].items()}
    cases.update(exchange=q*[1,-1],cancel=q @ rot(-np.pi/4).T,noH=0*q)
    # Test the integrated lag and a variation parallel to the test.
    t=np.arange(128)*2*np.pi/128
    A=np.sin(t)+.3*np.sin(3*t)
    d=np.cos(t)+.9*np.cos(3*t)
    d2=-np.sin(t)-2.7*np.sin(3*t)
    out={}
    for name,b in cases.items():
        w=b.ravel()[:,None]
        # Synthetic transverse variation with same tested projection plus a term in the kernel.
        z=.5*w*A+(np.arange(6)[:,None]-3)*.07*d
        dz=.5*w*d+(np.arange(6)[:,None]-3)*.07*d2
        meas=(d*dz-d2*z).mean(axis=1)/np.mean(d**2)
        mat=meas.reshape(3,2)
        out[name]=dict(total=meas.sum(),area=area(mat),maxerr=np.max(abs(mat-b)),pairs=mat.tolist())
    # Longitudinal delay is a real shift. The other derivative vanishes.
    p=np.stack([np.cos(t-.23)+.9*np.cos(3*(t-.23)),np.zeros_like(t)],axis=1)
    def cov(angle):
        a,b=(p @ rot(angle)).T
        return 2*(a @ b)/(d @ d)
    return dict(n=g['n'],cases=out,clock=cov(0),misaligned=cov(.01))
def compute():
    d=json.loads((Path(__file__).with_name('s762.json')).read_text())
    return dict(vertex=[quartic(n,x,flip) for n,x,flip in [(24,0,1),(32,.43,1),(48,.8,-1),(64,.16,0)]],
                grid=[records(g) for g in d['grid']],geometry=geometry(),cost=price(d))
