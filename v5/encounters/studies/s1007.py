import math as m
from pathlib import Path
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(i):
    B=[(m.sin(.7*i+j),m.cos(.5*i-2*j)) for j in range(3)]
    a=.49/(1+i%4)
    s=m.sqrt(1-a*a)
    z=(i%9-4)/4
    k=m.sqrt(1-z*z)
    V=(.46*m.cos(i*.51),.83*m.sin(i))
    x,y=V
    aa=1+sum(t*t for t,r in B)-x*x
    bb=1+sum(r*r for t,r in B)-y*y
    ab=sum(t*r for t,r in B)-x*y
    d=m.sqrt(aa*bb-ab*ab)
    lam,off,beta=bb/d,-ab/d,aa/d
    def sq(t,r):
        return lam*t*t+2*off*r*t+beta*r*r
    h=d+sq(x,y)
    q=k*(lam*x+off*y)
    tr=sum(sq(*v) for v in B)
    w=h-s-a*q
    g=lam+beta-(s+1/s)-a**3*(q-a/s)+a*a*w
    top=(lam+beta+m.hypot(lam-beta,2*off))/2
    P=m.hypot(lam*x+off*y,off*x+beta*y)
    pieces=[(1-s*top)**2/top,a*a*(top-(1+P*P)/h),
            a*a/h*((P-a*h)**2+(1-s*h)**2),2*a**3*(P-q)]
    ft=m.cos(1.7*i)
    delta=lam+beta-(s+1/s)-a**3*ft/s**3
    rhs=d-s+a*ft/s+w+a*(q-a/s-ft/s**3)-tr
    return max(abs(g-sum(pieces)),abs(delta-rhs),abs(lam*beta-off*off-1)),min(pieces),abs(delta+a**3*ft/s**3-rhs)

def derivative(fn,t):
    h=1e-4
    return (fn(t-2*h)-8*fn(t-h)+8*fn(t+h)-fn(t+2*h))/(12*h)

def scale(a):
    s=m.sqrt(1-a*a)
    X=lambda x:1/x-x**2
    W,H=3.,1.
    C=1/a**2+2*a
    Q=C-(W-H)/a
    trace=W+a*Q-X(a)-H
    g=trace-a**3*Q+a*a*W
    lhs=derivative(lambda t:t*X(t)/m.sqrt(1-t*t),a)
    rhs=(a*a*(2*W-H)-g)/s**3
    return abs(lhs-rhs),abs(derivative(lambda t:t*X(t),a)-rhs)

def slope(u,r,j):
    L=m.sqrt(1-u*u)
    pn=j*r/(1/u-u)
    return 1+pn*pn-(j*r+u*pn)**2

def wave(a,u):
    L=m.sqrt(1-u*u)
    j,r=1,.8
    q1,q2,p=.34,-.16,.27
    k=a*u/L+a*a*p
    grad=(1/u-u)*k-a*j*r
    v=a*j*r+u*k
    h=a*a+(1-a*a)*(k*k+a**4*(q1*q1+q2*q2))-v*v
    return grad/a**2,h/a**4

def compute_data():
    loc=[jet(i) for i in range(1,37)]
    dif=[scale(i/20) for i in range(2,10)]
    u=.6
    waves=[wave(a,u) for a in (.04,.02,.01,.005)]
    threshold=min(abs(slope(1/m.sqrt(2),1/l,j))
                  for l in range(1,10) for j in range(0,l+2))
    return dict(local=max(x[0] for x in loc),lower=min(x[1] for x in loc),
                wrong_phase=max(x[2] for x in loc),response=max(x[0] for x in dif),
                wrong_scale=min(x[1] for x in dif),
                hit=[slope(u,.4,j) for j in (-2,2)],
                miss=[threshold,slope(u,.4,1),slope(u,.4,3)],
                waves=waves)

replay_data = compute_data
