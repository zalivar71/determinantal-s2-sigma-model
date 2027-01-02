from pathlib import Path
import json
import numpy as np
from math import sqrt,pi,factorial
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(a,f,scale):
    b=sqrt(1-a*a)
    N=np.array([np.cos(f),0.,np.sin(f)])
    frame=np.array([[0.,1.,0.],[-np.sin(f),0.,np.cos(f)]]).T
    G=scale*frame @ np.array([[.2,-.8,.4],[1.,.4,-.1]])
    P=frame @ np.array([a/b+.6*scale,-.8*scale])
    C=np.eye(3)+G @ G.T
    h=sqrt(np.linalg.det(C)+P @ C @ P)
    V=C @ P/h
    X=np.column_stack([V,G])
    eta=np.diag([-1.,1.,1.,1.])
    g=eta+X.T @ X
    d=sqrt(-np.linalg.det(g))
    Q=d*np.linalg.inv(g)
    H=1+(eta-Q)[0,0]
    S=(eta-Q)[0,1:]
    m=np.cross(N,P)
    L=np.cross(N,G.T).T
    q=m[2]
    w=H-a*q-b
    B=np.array([N @ np.cross(G[:,i-2],G[:,i-1]) for i in range(3)])
    z0=np.r_[b*q-a,b*L[2]-a*S,w,a*L[2]+b*S,B]
    za=np.r_[m[:2],L[:2].ravel()]
    j=-np.cross(N,(X @ Q[:,1:]).T).T
    F=S-a*j[2]
    lam=d*np.linalg.inv(C-np.outer(V,V))
    err=max(abs(H-h),np.linalg.norm(P+X @ Q[:,0]),np.linalg.norm(G.T @ P+S),
            np.linalg.norm(F+G.T @ lam @ (V-a*np.cross([0,0,1],N))),
            abs(w-(z0 @ z0+za @ za)/(2*h)))
    return [a,f,scale,float(err),float(w),float(np.linalg.norm(F)/w if w>1e-14 else 0.),
            float(min(z0 @ z0-b*b*(q-a/b)**2,za @ za-m[:2] @ m[:2]))]

def symbol(a):
    b=sqrt(1-a*a)
    k=np.array([1.,-.7,.45])
    D=np.zeros((8,8),complex)
    for i in range(3):
        for j in range(8):
            sign=(-1)**bin(j%2**i).count('1')
            D[j^2**i,j]+=1j*b*k[i]*sign
    J=np.array([[0.,-1.],[1.,0.]])
    gamma=np.diag([(-1)**bin(j).count('1') for j in range(8)])
    L=np.kron(D,np.eye(2))-a*np.kron(gamma,J)
    omega=sqrt(a*a+b*b*(k @ k))
    err=max(np.linalg.norm(D+D.conj().T),np.linalg.norm(L+L.conj().T),
            np.linalg.norm(L @ L+omega**2*np.eye(16)),np.linalg.norm(D @ D+b*b*(k @ k)*np.eye(8)))
    y=np.zeros((8,2),complex)
    y[0]=[-a/b,-1j*omega/b]
    y[[1,2,4],1]=-1j*k
    x=np.zeros(8,complex)
    x[0]=1j*np.linalg.norm(k)/b
    x[[1,2,4]]=1j*k/b
    return [a,float(err),float(np.linalg.norm(L @ y.ravel()-1j*omega*y.ravel())),
            float(np.linalg.norm(D @ x-1j*b*np.linalg.norm(k)*x))]

def kernel(z):
    x,w=leggauss(40)
    v=(x+1)*pi/2
    u=np.cos(v)
    y=w/2*np.sin(v)**2
    k=y @ np.cos(z*u)
    kp=-(u*y) @ np.sin(z*u)
    kpp=-(u*u*y) @ np.cos(z*u)
    series=sum((-z*z/4)**j/(2*factorial(j)*factorial(j+1)) for j in range(25))
    return [z,float(abs(k-series)),float(abs(kpp+k+(3*kp/z if z else 3*kpp)))]

def cost(alpha):
    x,w=leggauss(12)
    t=(x+1)/2
    q=w/2
    # y=1+alpha*t, observation weight 2*t, H=1-t^2.
    y=1+alpha*t
    lhs=q @ (2*t*y**2)
    right=.5*(1+(1+alpha)**2)+2*q @ ((.5-t*t)*y*alpha)
    upper=.5*(1+(1+alpha)**2)+abs(alpha)*(q @ y)
    # l=alpha/u^2 on the long side of the normalized kernel bound.
    area=alpha+q @ (t**3*(2*alpha/t**3))
    return [alpha,float(abs(lhs-right)),float(upper-lhs),float(abs(area-3*alpha))]

def compute_data():
    return dict(jet=[jet(.6,f,s) for f,s in ((0.,0.),(.3,.5),(pi/2,1.2),(-.7,3.),(0.,1.e-4))],
                symbol=[symbol(a) for a in (.1,.6,.95)],kernel=[kernel(z) for z in (0.,.4,2.,5.)],
                cost=[cost(a) for a in (.2,1.5)])

replay_data = compute_data
