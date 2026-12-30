from pathlib import Path
import math
import json
from itertools import product,combinations
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
v=np.array([[1,0],[-1,0],[0,1],[0,-1]])
b=1-v @ v.T
kappa=np.array([1,1,-1,-1])
signs=np.array(list(product((1,-1),repeat=4)))
chi=signs.prod(axis=1)
d=.125
phi=math.pi/4

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def f(x):
    u=1-4*x*x
    return np.where(u>0,np.exp(1-1/np.where(u>0,u,1)),0.)

def df(x):
    u=1-4*x*x
    return -8*x*f(x)/np.where(u>0,u*u,1.)

def grid(n):
    x,w=roots_legendre(n)
    return x/2,w/2

def waves(detune):
    K=np.column_stack((np.ones(4,dtype=int),-v))
    K[3]*=detune
    order={}
    for inds in product(range(4),repeat=4):
        for s in signs:
            if not (s @ K[list(inds)]).any():
                mask=sum(1<<j for j in range(4) if inds.count(j)%2)
                key=str(mask)
                order[key]=order.get(key,0)+1
    return order

def harmonic(Phi):
    # Direct L4 from four signed covectors at all grid phases.
    T=np.indices((11,11,11)).reshape(3,-1)*math.tau/11
    K=np.column_stack((np.ones(4),-v))
    h=K @ T
    h[0]+=Phi
    s=np.sin(h)
    cov=(signs[:,:,None]*s[None,:,:]).transpose(0,2,1) @ K
    D=np.sum(cov*cov*np.array([-1,1,1]),axis=2)
    quartic=(D*D).mean(axis=1)/8
    a=float(chi @ quartic/16)
    e=[]
    for j in range(4):
        var=np.cos(h[j])[None,:]*signs[:,j,None]
        dD=2*var*(cov @ (K[j]*[-1,1,1]))
        e.append(float(chi @ ((D*dD).mean(axis=1)/4)/16))
    pair=sum(b[i,j]**2/8 for i,j in combinations(range(4),2))
    return dict(phi=Phi,product=a,time=e,error=float(np.max(abs(quartic-pair-chi*a))))

def along(n):
    # Integral of the three other profiles in Y=X-v1*t, then against A1.
    X,w=grid(n)
    G=np.zeros((n,n))
    for t,wt in zip(X,w):
        gx=f(X+2*t)*f(X+t)**2
        gy=f(X)*f(X-t)*f(X+t)
        G+=wt*np.outer(gx,gy)
    return float((w*f(X)) @ G @ (w*f(X)))

def integrate(n):
    X,w=grid(n)
    profiles=[f(X[None,:]-j*X[:,None]) for j in (1,-1,0,0)]
    xy=(((profiles[0]*profiles[1]*profiles[2]*profiles[3]) @ w)**2) @ w
    txy=np.zeros((4,4))
    for i,j in combinations(range(4),2):
        terms=[]
        for axis in (0,1):
            a,c=(f(X[None,:]-v[q,axis]*X[:,None]) for q in (i,j))
            terms.append(((a*c)**2) @ w)
        txy[i,j]=txy[j,i]=w @ (terms[0]*terms[1])
    offs=np.array([d,0.,0.,0.])
    z=np.array([f(X-a) for a in offs])
    dz=np.array([-df(X-a) for a in offs])
    def four(t):
        return xy*(w @ (f(X-t)*f(X)**3))
    def two(t):
        return (w @ ((f(X-t)*f(X))**2))*txy
    I=four(d)
    dI=np.array([xy*(w @ (dz[i]*np.delete(z,i,axis=0).prod(axis=0))) for i in range(4)])
    dJ=(2*dz*z*w) @ (z*z).T*txy
    h=1e-5
    fd=(four(d+h)-four(d-h))/(2*h)
    Jfd=(two(d+h)-two(d-h))/(2*h)
    Jfd[:,0]=0
    xy2=along(n)
    alt=-xy2*(w @ (f(X-d)*df(X)*f(X)**2*3+df(X-d)*f(X)**3))
    # Direct two terms of the mixed transverse momentum.
    right=3/8*math.cos(phi)*xy2*(w @ (f(X-d)*3*df(X)*f(X)**2-df(X-d)*f(X)**3))
    B=-float((dJ*b*b)[0].sum()/8)
    C=-.75*math.cos(phi)*dI[0]
    a=C/(2*B)
    amps=np.array([a,1.,1.,1.])
    baseline=((dJ*b*b)*np.outer(amps,amps)**2).sum(axis=1)/8
    mixed=.75*math.cos(phi)*a*dI
    E=-.75*math.sin(phi)*a*I*kappa
    z4=baseline+chi[:,None]*mixed
    E4=chi[:,None]*E
    far=4*a
    return dict(n=n,xy=float(xy),other=xy2,I=float(I),dI=dI.tolist(),dJ=dJ.tolist(),
                derivative_error=float(max(abs(fd-dI[0]),np.max(abs(Jfd[0]-dJ[0])))),
                integration_error=float(max(abs(alt),abs(xy2-xy),abs(right+C))),
                B=B,C=float(C),a=float(a),above=[float(-far**2*B-s*far*C) for s in (1,-1)],
                Pz=z4.tolist(),E=E4.tolist(),baseline=baseline.tolist(),mixed=mixed.tolist(),
                unscaled_check=[float(right),float(-.75*math.sin(phi)*xy2*(w @ z.prod(axis=0)))],
                balance=float(max(np.max(abs(z4.sum(axis=1))),np.max(abs(E4.sum(axis=1))),np.max(abs(E4 @ v)))),
                work_fractions=(amps**2/(2*(amps @ amps))).tolist())

def compute():
    return dict(signs=signs.tolist(),matched=waves(1),detuned=waves(2),
                phases=[harmonic(t) for t in (0,phi,math.pi/2,math.pi)],
                data=[integrate(n) for n in (48,96,192)])
