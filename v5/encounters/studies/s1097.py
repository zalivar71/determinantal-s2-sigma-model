from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def chi(r):
    if r<=1: return 1.,0.
    if r>=2: return 0.,0.
    t=r-1
    z=1/(1-t)-1/t
    e=m.exp(-abs(z))
    return (1 if z<0 else e)/(1+e),-e*(t**-2+(1-t)**-2)/(1+e)**2

def diff(f,x,v,h=3e-6):
    return [(u-w)/(2*h) for u,w in zip(
        f([z+h*t for z,t in zip(x,v)]),f([z-h*t for z,t in zip(x,v)]))]

def kernel(x,v,n):
    r=m.hypot(*x)
    u,k=chi(r)
    d=sum(a*b for a,b in zip(x,v))
    return [u*b+k/n*(r*b-d*a/r) for a,b in zip(x,v)]

def D(x):
    return [x[0]+x[2],2*x[0]-.5*x[1],x[1]-.5*x[2]]

def curl():
    v=[.2,-.3,.51]
    e=[1,0,0]
    def rem(x):
        return [s-t for s,t in zip(kernel(x,D(v),2),
            diff(lambda y:kernel(y,D(y),3),x,v))]
    def moving(x):
        return diff(lambda y:kernel(y,e,2),x,v)
    def div(f):
        return abs(sum(diff(f,[1.34,.3,.42],[int(i==j) for i in range(3)],2e-4)[j]
                       for j in range(3)))
    x=[.2,.3,.1]
    return [div(moving),div(rem),m.hypot(*moving(x)),m.hypot(*rem(x)),
            -diff(lambda y:kernel(y,e,2),[1.5,0,0],e)[0]]

def ring(N):
    l=.04
    a=.16
    def k(x):
        return kernel(x,[1.,0.],2)
    def g(x):
        z,u=x
        t=((z-1.5)/l)**2+(u/a)**2
        if t>=1: return [0.,0.]
        s=-.016*m.exp(1-1/(1-t))/(1-t)**2
        return [s*(z-1.5)/l**2,s*u/a**2]
    def flux(x):
        h=g(x)
        return [t/m.hypot(.8,*h) for t in h]
    direct=stress=0.
    for i in range(N):
        z=1.5+l*((2*i+1)/N-1)
        for j in range(N//2):
            u=a*(2*j+1)/N
            x=[z,u]
            grad=g(x)
            if not any(grad): continue
            vol=2*m.pi*u*4*a*l/N**2
            div=diff(flux,x,[1,0])[0]+diff(flux,x,[0,1])[1]+flux(x)[1]/u
            direct-=vol*div*sum(s*t for s,t in zip(k(x),grad))
            stress+=vol*sum(s*t for s,t in zip(diff(k,x,grad),flux(x)))
    return [-stress,abs(direct/stress-1)]

def other():
    poly=[(0.,0.),(.3,-.4),(1.2,.36),(-.15,.84),(0.,0.)]
    x=y=0.
    for (a,b),(c,d) in zip(poly,poly[1:]):
        h=m.hypot(c-a,d-b)
        u,v=(c-a)/h,(d-b)/h
        q=u*(c-a)+v*(d-b)
        x+=q*u-(c-a)/3
        y+=q*v-(d-b)/3
    def slack(g,z,side):
        w=(g*g+side*side+z*z)/2
        return g*g-(g*g+side*side)/3-2*(m.sqrt(3)*g*z-w)/3
    return [m.hypot(x,y),abs(slack(1,m.sqrt(3),0)),slack(1,.7,.5)]

def count(r):
    union=both=total=0
    for j in range(200):
        x=j/20
        n=int(1<x<2)+int(r<x<2*r)
        union+=int(n>0)
        both+=int(n==2)
        total+=n
    return [union,both,total]

def compute_data():
    x,y=ring(80)
    z,w=ring(160)
    return dict(curl=curl(),ring=[z,y,w,abs(x/z-1)],
                geometry=other(),nested=count(3)+count(1.5))

replay_data = compute_data
