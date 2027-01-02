"""Two contacts in spectral coordinates, no characteristic data or empirical fit."""
import math, json, cmath
import numpy as np
from math import sin, cos, pi
TESTS=((.32,.93,-.60,False),(.34,1.09,.87,True))
def rot(t):
    return np.array([[1.,0,0],[0,cos(t),-sin(t)],[0,sin(t),cos(t)]])
def tr(m):
    return m.swapaxes(-1,-2)
def expv(x,y,z):
    x,y,z=np.broadcast_arrays(x,y,z)
    a=np.zeros(x.shape+(3,3),complex)
    a[...,0,1],a[...,0,2],a[...,1,2]=-z,y,-x
    a-=tr(a).copy()
    l=np.sqrt(x*x+y*y+z*z)
    return (np.eye(3)+np.sinc(l/pi)[...,None,None]*a+
            (.5*np.sinc(l/(2*pi))**2)[...,None,None]*(a @ a))
def loop(w,r,turn=0,half=False):
    t=2*pi*cos(r)
    T=expv(t,0,2*pi*w*sin(r)) @ rot(-t)
    D=rot(pi/2)  # reversed T already starts with the transported terminal angle
    F=T @ D @ tr(T) @ D.T
    U=rot(turn)
    H=rot(pi)
    return U @ (F if half else F @ H @ F @ H.T) @ U.T
def factor(P,Q,w,m):
    # J=Q(1/w)^T P(w). Require (J D(1/w))_{-k}=0 for k>0.
    J=tr(Q.conj()) @ P
    L=np.fft.fft(J,axis=0)/len(w)
    k=np.arange(1,m+1)
    mat=L[k[None,:]-k[:,None]].transpose(0,2,1,3).reshape(3*m,3*m)
    coeff=np.linalg.solve(mat,-L[-k].reshape(3*m,3)).reshape(m,3,3)
    if np.max(abs(coeff.imag))>1.e-9: raise ArithmeticError('imaginary coefficients')
    coeff=coeff.real
    values=np.eye(3)+np.einsum('ij,jkl->ikl',w[:,None]**k,coeff)
    if max(np.max(abs(tr(values) @ values-np.eye(3))),np.max(abs(coeff[-1])))>1.e-8:
        raise ArithmeticError('increase truncation')
    u=values[0,:,0].real
    s=math.hypot(*u[1:])
    if u[0]<-.99999:raise ValueError('ambiguous arc')
    return values, np.r_[coeff[0,1:,0],u[1:]*(math.atan2(s,u[0])/s if s else 1)]
def fit(h):
    # Development of the first two circles, in the starting tangent frame.
    def onset(r):
        return (1-1j)*math.tan(r)*(cmath.exp(2j*pi*cos(r))-1)/1j
    target=complex(*h)
    if not 0<abs(target)<abs(onset(.4)):raise ValueError('outside small branch')
    a,b=0.,.4
    for _ in range(55):
        u=(a+b)/2
        if abs(onset(u))<abs(target): a=u
        else:b=u
    return u,cmath.phase(target/onset(u))
def predict(r,k,turn,reverse,m=32):
    if not (0<r<.5 and 0<r*k<.5 and math.isfinite(turn)):raise ValueError('outside tested solver domain')
    w=np.exp(2j*pi*np.arange(m*8)/(m*8))
    P=loop(w,r)
    Q=loop(w,r*k,turn)
    if reverse: Q=tr(Q)
    B,x=factor(P,P,w,m) # equal first and second inputs
    arc=expv(0,-w*x[3],w*x[2])
    u,beta=fit(x[:2]-x[2:])
    substitute=P @ loop(w,u,beta,True) @ arc
    data=dict(input=[r,k,turn,reverse],match=[u,beta],first=x.tolist())
    for name,p in [('full',B),('fresh',P),('arc',P @ arc),('matched',substitute)]:
        data[name]=factor(p,Q,w,m)[1].tolist()
    return data
if __name__=='__main__':
    print(json.dumps([predict(*p) for p in TESTS],allow_nan=False,indent=2))
