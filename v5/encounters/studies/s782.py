from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre, roots_hermite

p=Path(__file__).resolve().parents[1]
eta=np.array([-1.,1.,1.,1.])
rate=1.7

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def parts(x,d):
    line=np.einsum('...i,...ij->...j',x,d)
    B=np.swapaxes(d,-1,-2) @ d
    return np.stack((-.5*np.sum(line**2*eta,axis=-1),
         .25*np.sum(B**2*eta*eta[:,None],axis=(-2,-1))-
         .125*np.sum(np.diagonal(B,axis1=-2,axis2=-1)*eta,axis=-1)**2),axis=-1)

def jets(modes,v,y,z):
    h=1-1j*v/(2*rate)
    r2=y*y+z*z
    X=np.zeros(y.shape+(2,),complex)
    du,dv,dy,dz=[X.copy() for _ in range(4)]
    for m,c,L in modes:
        w=y+1j*z
        tr=lambda a:np.stack([a.real,a.imag],axis=-1) @ L.T
        R=(c*np.exp(-r2/(2*h))/h**(m+1))[...,None]
        f=R*tr(w**m)
        X+=f
        du+=1j*rate*f
        dv+=(-1j/(2*rate)*(r2/(2*h*h)-(m+1)/h))[...,None]*f
        dy+=R*tr(m*w**(m-1))-(y/h)[...,None]*f
        dz+=R*tr(1j*m*w**(m-1))-(z/h)[...,None]*f
    D=np.stack([du+dv,dv-du,dy,dz],axis=-1)
    return X,D

def reader(v,y,z,b):
    b1,b2=b
    g=(1-v*v)**3*np.cos(2*v)
    gp=-6*v*(1-v*v)**2*np.cos(2*v)-2*(1-v*v)**3*np.sin(2*v)
    B=np.stack([b1*(y*y-z*z),b2*z],axis=-1)
    By=np.stack([2*b1*y,0*y],axis=-1)
    Bz=np.stack([-2*b1*z,0*y+b2],axis=-1)
    return B*g[:,None],np.stack([B*gp[:,None],B*gp[:,None],By*g[:,None],Bz*g[:,None]],axis=-1),g

def integral(modes,b,n):
    t,w=roots_legendre(n)
    r,a=roots_hermite(9)
    v,Y,Z=[x.ravel() for x in np.meshgrid(t,r,r,indexing='ij')]
    scale=np.abs(1-1j*v/(2*rate))
    y,z=scale*Y,scale*Z
    weight=(w[:,None,None]*a[None,:,None]*a[None,None,:]).ravel()*scale**2*np.exp(Y*Y+Z*Z)
    X,D=jets(modes,v,y,z)
    step=1e-18
    C,P,g=reader(v,y-1j*step,z,b)
    # Exact u average of the mixed even term, quadratic in X.
    ans=np.zeros(2)
    for x,d in [(X.real,D.real),(X.imag,D.imag)]:
        even=(parts(x+C,d+P)+parts(x-C,d-P))/2-parts(C,P)
        ans+=.25*weight @ even.imag/step
    W=.5*math.pi*sum(m*math.factorial(m)*abs(c)**2*np.linalg.det(L) for m,c,L in modes)
    L=w @ ((1-t*t)**3*np.cos(2*t))**2
    raw=.5*(X.conj()[:,0]*(y*D[:,1,3]-z*D[:,1,2])-X.conj()[:,1]*(y*D[:,0,3]-z*D[:,0,2])).real
    check=weight @ (raw*g*g)/L
    flip=np.array([1.,-1.])
    gram=lambda d:np.swapaxes(d,-1,-2) @ d
    err=np.max(abs(gram(D.real)-gram(D.real*flip[:,None])))
    return dict(order=n,b=list(b),W=float(W),flux=float(check),sphere=float(ans[0]),matrix=float(ans[1]),
                L=float(L),prediction=float(-.5*b[0]*b[1]*W*L),mechanics=float(err))

def correction():
    # Two distinct angular terms of the same parity, two radial powers at m=1.
    s,w=roots_hermite(16)
    y,z=np.meshgrid(s,s)
    r2=y*y+z*z
    A=np.zeros(y.shape+(2,),complex)
    HA=A.copy()
    delta=A.copy()
    for m,k,L in [(1,0,[[1,2j],[.4,1]]),(1,1,[[1j,-.7],[.3j,.4]]),(3,0,[[.2j,.3],[.5,1]])]:
        t=(y+1j*z)**m
        basis=np.stack([t.real,t.imag],axis=-1)
        V=basis @ np.array(L).T
        A+=r2[...,None]**k*V
        hv=m*np.stack([-t.imag,t.real],axis=-1) @ np.array(L).T
        HA+=r2[...,None]**k*np.stack([hv[...,1],-hv[...,0]],axis=-1)
        poly=r2**k*(r2-2*(m+1+2*k))+(4*k*(k+m) if k else 0)
        delta+=poly[...,None]*V
    val=(HA.conj()*delta).sum(-1)
    return [float((w @ val.real) @ w),float((w @ val.imag) @ w),float((w @ abs(val.imag)) @ w)]

def ordinary():
    t,w=roots_legendre(40)
    w=w*np.exp(2-2/(1-t*t))
    w/=sum(w)
    values=[]
    for y0 in (.5,0.,-.5):
        y,z=np.meshgrid(y0+.06*t,.2+.06*t)
        b,_p,_g=reader(np.zeros(y.size),y.ravel()-1j*1e-18,z.ravel(),(1,1))
        deriv=(b*b).sum(-1).imag.reshape(y.shape)/2e-18
        values.append(float(w @ deriv @ w))
    return values

def compute():
    angle=.71
    rot=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
    circ=lambda m:[(abs(m),1.,rot @ np.diag([1,np.sign(m)]))]
    mix=[(1,1+.2j,np.array([[.2,1.3],[-.7,.1]])),(3,.3j,np.array([[1.,.4],[.6,-.3]]))]
    cases=[(circ(1),(1,1)),(circ(-1),(1,1)),(circ(2),(1,1)),(circ(-2),(1,1)),
           (mix,(1,1)),(mix,(-1,1)),(mix,(0,1)),(mix,(1,0))]
    rows=[[integral(m,b,n) for m,b in cases] for n in (16,32)]
    return dict(rows=rows,correction=correction(),offset=ordinary())
