from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
a=.6
b=m.sqrt(1-a*a)
pi=m.pi
c=.25

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def integral(f,x,y,N=512):
    h=(y-x)/N
    return h/3*(f(x)+f(y)+m.fsum((2+2*(i%2))*f(x+i*h) for i in range(1,N)))

def determinant():
    v=.7
    w=(.2,.3,-.4)
    q=(.32,-.1,.44)
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))
    def test(t):
        k=1-(t*v)**2
        xx=1+k*(t*t*dot(q,q)-a*a)
        yy=1+t*t*dot(w,w)/k
        xy=t*t*dot(w,q)
        d=m.sqrt(xx*yy-xy*xy)
        return (d-b)/t**2
    expected=(dot(q,q)/b+b*dot(w,w)+a*a*v*v/b)/2
    g=.27
    d=m.hypot(b,g)
    cost=d-b-g*g/d
    return [abs(test(.0005)-expected),abs(cost-b*b/a*(a/d-a/b))]

def step(r):
    if r<=0: return 0.
    if r>=1: return 1.
    x=m.exp(-1/r)
    return x/(x+m.exp(-1/(1-r)))

def field(r,neutral):
    charge=c*(step(2*r-1)-(step(2*r-3) if neutral else 0))
    D=-charge/(4*pi*r*r)
    return b*D/m.sqrt(1-D*D)

def radial():
    def potential(r):
        def f(u):
            if not u: return b*c/(4*pi)
            return -field(1/u,False)/(u*u)
        return integral(f,0.,1/r)
    def error(r):
        return potential(r)-b*c/(4*pi*r)
    def charge(r):
        g=field(r,False)
        return -4*pi*r*r*g/m.hypot(b,g)
    return [abs(charge(1.3)-c),error(2.)/error(4.),
            abs(field(1.3,True)),abs(field(3.,True))]

def traction(sign):
    R=5.
    z=R/2
    def integrand(t):
        if t==1: return 0.
        r=z*t/(1-t)
        k=-b*c/(4*pi*m.hypot(r,z)**3)
        def stress(x,y):
            return (y*y-x*x)/(2*b)
        T=stress(k*r*(1+sign),k*z*(1-sign))-stress(k*r,k*z)-stress(sign*k*r,-sign*k*z)
        return 2*pi*r*T*z/(1-t)**2
    value=integral(integrand,0.,1.,2048)
    return value/(-sign*b*c*c/(4*pi*R**2))

def angular():
    R=2.7
    s=.74
    def avg(k):
        def f(t):
            r=m.sqrt(R*R+s*s-2*R*s*t)
            return m.exp(-k*r)/r
        return integral(f,-1,1)/2
    k=a/b
    return [abs(avg(0)*R-1),abs(avg(k)*R*m.exp(k*R)-m.sinh(k*s)/(k*s))]

def compute_data():
    return dict(expansion=determinant(),profile=radial(),stress=[traction(1),traction(-1)],
                averages=angular())

replay_data = compute_data
