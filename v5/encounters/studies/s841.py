from pathlib import Path
from math import sqrt
import json

p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


a=.8
b=.6
L=sqrt(128)/(b*(1-b))


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def norm(x):
    return sqrt(dot(x,x))


def jet(n,u,v,m):
    k=sqrt(1-n*n)
    x,y,z=1+dot(u,u),1+dot(v,v),dot(u,v)
    cm=[x*m[0]+z*m[1],z*m[0]+y*m[1]]
    h=sqrt(x*y-z*z+dot(cm,m))
    vel=[f/h for f in cm]
    d=(x*y-z*z)/h
    S=[-m[0]*i-m[1]*j for i,j in zip(u,v)]
    q=m[0]*k
    l11=(y+m[0]**2)/h
    l12=(m[0]*m[1]-z)/h
    l22=(x+m[1]**2)/h
    j=[-k*(l11*i+l12*t) for i,t in zip(u,v)]
    F=[i-a*t for i,t in zip(S,j)]
    w=h-b-a*q
    r=w-norm(F)
    axis=[val/norm(F) for val in F] if norm(F) else [1,0,0]
    sv=dot(S,axis)
    diff=q-dot(j,axis)
    g=h-sv
    f1,f2=dot(u,axis),dot(v,axis)
    m2=(x-f1*f1)*(y-f2*f2)-(z-f1*f2)**2
    ell=(b*g-1)**2+(diff-a*g)**2+m2-1+(g*g-m2)*(f1*f1+f2*f2+sv*sv)/h**2
    P=b*d-1+a*k*vel[0]+a*a*n*n
    residual=h*P-(b*(x*y-z*z-1)-w-a*k*dot(u,S)+a*a*n*n*h)
    H=[2*a*n*((vel[0]-a*k)*t-vel[1]*i) for i,t in zip(u,v)]
    trace=l11*(x-1)+2*l12*z+l22*(y-1)
    if r<0 and abs(r)<1.e-14:
        r=0.
    gain=L*sqrt(max(w*r,0))
    tests=[L**2*r-min(w,g),7*gain-abs(w-trace),7*gain-abs(P),
           18*gain-norm(H),3*gain+L*sqrt(2*r)-abs(d-b),
           w+5*gain+sqrt(2/(1-a))*(gain+L*sqrt(r))-norm(S)]
    return [w,norm(F),2*g*r-ell,residual,min(tests)]


def bounds(R,z,t):
    lam=(1-2/t)/2
    C=[L*(28+18*R)/b,L*(16+3*sqrt(2)*z)]
    B=[sqrt(2)*a/b,L*(5+sqrt(2/(1-a))*(1+z))]
    k=min(c+sqrt(2/lam)*bb/t for c,bb in zip(C,B))
    def root(m,x):
        return (2*m/(x+sqrt(x*x+12*m)))**2
    return [k,root(1-lam-2/t,k),root(1,min(C))]


def primitive(x):
    l=abs(x)
    return 2 if l>=2 else 1+(l-1)*(3-l) if l>=1 else l*l


def compute_data():
    zero=(0.,0.,0.)
    return dict(background=jet(0.,zero,zero,(a/b,0.)),
                weak=jet(.1,(.2,-.1,.04),(.13,.01,.1),(1.3,-.05)),
                strong=jet(0.,(-25.,0.,0.),zero,(25.,0.)),
                pole=jet(1.,(.5,-.4,.1),(.1,.8,-.25),(-.83,1.5)),
                duration=bounds(.5,100,6)+bounds(10,.5,6),
                position=[primitive(d*(2*x-1)) for d in (-1,1) for x in (0,.25,.5,.75,1)]
                         +[primitive(1.5),primitive(3)])

replay_data = compute_data
