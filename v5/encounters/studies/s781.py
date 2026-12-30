from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
eta=np.array([-1.,1.,1.,1.])

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def parts(x,d):
    line=np.einsum('...i,...ij->...j',x,d)
    B=np.swapaxes(d,-1,-2) @ d
    return np.stack((-.5*np.sum(line**2*eta,axis=-1),
         .25*np.sum(B**2*eta*eta[:,None],axis=(-2,-1))-
         .125*np.sum(np.diagonal(B,axis1=-2,axis2=-1)*eta,axis=-1)**2),axis=-1)

def mixed(x,d,b,e):
    return .5*(parts(x+b,d+e)+parts(x-b,d-e))-parts(x,d)-parts(b,e)

def algebra():
    rng=np.random.default_rng(781)
    x,b=rng.normal(size=(2,64,2,4))
    D=lambda x,y:(x*eta) @ y.transpose(0,2,1)
    X,C,E=D(x,x),D(b,b),D(x,b)
    tr=lambda t:np.trace(t,axis1=1,axis2=2)
    q=.5*(E**2).sum((1,2))-np.linalg.det(E)+.5*tr(X @ C)-.25*tr(X)*tr(C)
    return float(np.max(np.abs(q-mixed(np.zeros((64,2)),x,np.zeros((64,2)),b)[:,1])))

def phases(delta,k):
    # Divide fields by delta^13, jets by delta^12, L4 by delta^48.
    t=np.arange(8)*math.pi/4
    a,b=np.meshgrid(t,t)
    a,b=a.ravel(),b.ravel()
    y,r,rp=.36,.83,-.47
    c=np.sqrt(1-(delta*k)**2)
    v=np.stack([np.cos(a),np.sin(a)],axis=1)
    dx=np.stack([r*np.stack([-np.sin(a),np.cos(a)],axis=1)]*2+
                [delta*rp*v,0*v],axis=2)
    dx[:,:,1]*=-1
    step=1e-18
    phi=b[:,None]+np.array([k,-k])*(y-1j*step)
    ell=np.array([[1,c,delta*k,0],[1,c,-delta*k,0]])
    db=-np.sin(phi)[:,:,None]*ell
    values=mixed(delta*r*v,dx,delta*np.cos(phi),db)
    read=values.imag.mean(axis=0)/(step*delta**2)
    exact=[2*k*r*r*np.cos(2*k*y),4*r*rp*k*k*np.sin(2*k*y)]
    return dict(delta=delta,k=k,direct=read.tolist(),limit=list(map(float,exact)),
                err=float(max(abs(read-exact))))

def weights(n):
    x,w=roots_legendre(n)
    a=.04
    m=np.exp(2-2/(1-x*x))
    dm=-4*x*m/(a*(1-x*x)**2)
    norm=w @ m
    rows=[]
    for k in (0.,.025,.05,.1,1/math.sqrt(2),1.,-1.):
        def patch(shift):
            y=shift+a*x
            sphere=k*w @ (m*np.cos(2*k*y))
            gradient=k*k*w @ (dm*np.sin(2*k*y))
            return np.array([sphere,gradient,w @ m,w @ (m*np.cos(2*k*y))])
        basis=np.stack([patch(0),patch(.9),patch(0)])/norm
        for group,coeff in enumerate([[1,0,0],[0,1,0],[1,-1,.25],[-1,1,.25]]):
            s,g,h,z=coeff @ basis
            rows.append(dict(k=k,group=group,H=float(h),mass=float(np.sum(np.abs(coeff))),
                             sphere=float(s),gradient=float(g),K=float(s+g),
                             prediction=float(k*(1-2*k*k)*z)))
    return dict(n=n,normal=float(norm),rows=rows)

def compute():
    return dict(algebra=algebra(),local=[phases(d,k) for k in (.4,1.,-1.)
                            for d in (1/256,1/512,1/1024)],
                grids=[weights(n) for n in (64,128,256)])
