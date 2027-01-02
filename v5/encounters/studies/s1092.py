from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
a=.6
b=m.sqrt(1-a*a)

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def radial(r,c,w):
    t=(r-c)/w
    if abs(t)>=1:
        return 0.
    z=1/(1-t*t)
    return -2*t*z*z*m.exp(1-z)/w

def evaluate(n):
    def zone(l,c,w,e):
        W=A=J=tr=0.
        for i in range(n):
            r=c+w*((2*i+1)/n-1)
            g2=(radial(r,c,w)*e)**2
            for j in range(n//2):
                u2=((2*j+1)/(n//2)-1)**2
                x2=g2*u2/l**2
                t=x2+g2*(1-u2)
                d=m.sqrt(b*b+t)
                W+=r*r*t/(d+b)
                A+=r*r*x2/d
                J+=r*r*x2*(1+t)/d**3
                tr+=r*r*t/d
        return [v*2*m.pi*l*(2*w/n)*(4/n) for v in (W,A,J,tr)]
    inner=zone(.45,1,.35,.04)
    def outer(k):
        return zone(1.2,3,.45,k*.04)
    def diff(k):
        w,f,_,_=outer(k)
        return inner[1]-inner[0]+f-w
    lo,hi=0.,1.
    if not (diff(lo)>0>diff(hi)):
        raise ValueError('bracket')
    for _ in range(40):
        k=(lo+hi)/2
        if diff(k)>0:
            lo=k
        else:
            hi=k
    out=outer(k)
    W,A,J,tr=map(sum,zip(inner,out))
    return [k,inner[1]/inner[0],out[1]/out[0],A/W,tr/W,J,W]

def local():
    g=.32
    d=m.sqrt(b*b+g*g)
    def state(s):
        v=a-s*g
        z=m.sqrt(1+g*g-v*v)
        return (-g*v/z,-g*(v-a)/z,(1+g*g-a*v)/z-b)
    h=1e-4
    u,v=state(h),state(-h)
    S,F,_=[(x-y)/(2*h) for x,y in zip(u,v)]
    E=(u[2]-2*state(0.)[2]+v[2])/h**2
    J=(1+g*g)*g*g/d**3
    return [abs(S-J),abs(F-g*g/d),abs(E-J)]

def residual():
    l,c,w,e=.45,1.,.35,.04
    x=l*(c+w*.4)
    h=1e-6
    def grad(X,Y):
        r=m.hypot(X/l,Y)
        f=e*radial(r,c,w)/r
        return f*X/l**2,f*Y
    def stress(X,Y):
        u,v=grad(X,Y)
        d=m.sqrt(b*b+u*u+v*v)
        return (u*u/d-(d-b),u*v/d,u/d,v/d)
    def divergence(i):
        return ((stress(x+h,0)[i]-stress(x-h,0)[i])+
                2*(stress(x,h)[i+1]-stress(x,-h)[i+1]))/(2*h)
    z=divergence(0)
    return [abs(z),abs(z-grad(x,0)[0]*divergence(2))]

def compute_data():
    r,s=evaluate(96),evaluate(192)
    return dict(zones=s,errors=local(),residual=residual(),
                resolution=[max(abs(x-y) for x,y in zip(r,s))])

replay_data = compute_data
