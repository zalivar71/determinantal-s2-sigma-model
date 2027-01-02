from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def sample(far):
    # Purely kinematic check at L=1. The selected weights also change with time.
    x=np.array([[0.,0.,0.],[.004,-.007,.002],[-.008,.001,-.003],
                [.003,.004,.006],[far,0.,0.]])
    m=np.array([.3,.25,.23,.218,.002])
    v=np.array([[.2,.1,.3],[.4,.01,-.2],[.3,.3,.2],[0.,-.1,-.4],[-.8,0.,0.]])
    rate=np.array([-.02,.02,-.04,.01,.001])
    q=.4
    def terms(y):
        r=(1+(y*y).sum(axis=1))**-.5
        return y*r[:,None],np.eye(3)[None]*r[:,None,None]-np.einsum('i,ij,ik->ijk',r**3,y,y)
    def locate(pos,w):
        w=w/w.sum()
        z=np.zeros(3)
        for _ in range(8):
            g,H=terms(pos-z)
            z+=np.linalg.solve(np.einsum('i,ijk->jk',w,H),w @ g)
        return z
    z=locate(x,m)
    Y,J=terms(x-z)
    H=np.einsum('i,ijk->jk',m,J)
    D=sum(m[i]*m[j]*min(1.,np.linalg.norm(x[i]-x[j])) for i in range(len(x)) for j in range(len(x)))
    hs=q+min(q,1-q)/2*(np.sign(Y)-m @ np.sign(Y))
    dev=max(np.linalg.norm(locate(x,m*h)-z) for h in hs.T)
    A=np.linalg.solve(H,np.einsum('i,ijk,ik->j',m,J,v))
    B=np.linalg.solve(H,rate @ Y)
    dt=1.e-5
    actual=(locate(x+dt*v,m+dt*rate)-locate(x-dt*v,m-dt*rate))/(2*dt)
    return [D,dev,np.linalg.norm(m @ x),np.linalg.norm(z),np.linalg.norm(actual-A-B),
            np.linalg.norm(A-m @ v),np.linalg.norm(B),max(abs(m @ hs-q))]

def meeting():
    x,w=leggauss(128)
    def U(t):
        top=np.abs(t)<1
        z=t[top]
        a=1-z*z
        dp=np.zeros_like(t)
        dp[top]=.2*np.exp(1-1/a)*(1-2*z*z/a**2)
        return np.sqrt(1-4*dp**2)
    m=.5*w @ (1-U(x))
    err=0.
    crossing=[]
    for t in [-2.,-.3,0.,.4,2.]:
        cuts=sorted(set([-4.,0.]+[u for u in (-t-1,-t+1,t-1,t+1) if -4<u<0]))
        totals=np.zeros(4)
        for l,h in zip(cuts,cuts[1:]):
            y=(l+h+(h-l)*x)/2
            a,b=U(y+t),U(y-t)
            J,V=(a+b)/2,(a-b)/2
            e,p0=1/J-1,V/J
            mr,ml=(1-b)/2,(1-a)/2
            totals+=(h-l)/2*np.array([w @ (e*J),w @ (p0*J),w @ mr,w @ ml])
            err=max(err,max(abs(mr*a-ml*b-p0*J)),max(abs(mr+ml-e*J)))
        end=min(1.,max(-1.,t))
        expected=m-(end+1)/2*(w @ (1-U((end-1+(end+1)*x)/2)))
        err=max(err,abs(totals[0]-m),abs(totals[1]-expected))
        if abs(t)>1:
            crossing.append(totals[2]/m)
    H=1/U(x)
    impulse=w @ (1-1/H)
    gap=w @ (1-1/H-(H-1)/H**2)
    return [m,impulse,err,abs(impulse-2*m),*crossing,gap]

def compute_data():
    return {key:list(map(float,items)) for key,items in dict(
        near=sample(2.),far=sample(500.),meeting=meeting()).items()}

replay_data = compute_data
