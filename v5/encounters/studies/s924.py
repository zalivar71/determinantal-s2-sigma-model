from pathlib import Path
import json
from math import asinh, cosh, exp, sinh, sqrt

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def state(a,s):
    t=asinh(1/a)+3*s
    q=1/sinh(t)
    return q,cosh(t)*q,(a/q)**(1/3)

def z(a,s,r):
    q,h,_=state(a,s)
    return sqrt(1+a*a)*h-a*q*cosh(3*r)

def P(x):
    y=(x-1)/2
    v=1.
    ans=v
    for j in range(24):
        v*=(10/9-j*(j+1))*y/(j+1)**2
        ans+=v
    return ans

def D(x):
    y=(x-1)/2
    v=5/9
    ans=v
    for j in range(24):
        v*=-(j+1/3)*(j+8/3)*y/((j+2)*(j+1))
        ans+=v
    return ans

def integral(f,c):
    w=.08
    n=160
    total=0.
    for j in range(n):
        u=(2*j+1)/n-1
        r=c+w*u
        total+=f(r)*sinh(r)*exp(1-1/(1-u*u))
    return total*(2*w/n)

def center(a,s,c):
    q=state(a,s)[0]
    return 3*a*q*integral(lambda r:sinh(3*r)*D(z(a,s,r)),c)

def side(a,s,c,x):
    return integral(lambda r:P(z(a,s,x-r))-P(z(a,s,x+r)),c)/(2*sinh(x))

def second(f,x,d):
    return (f(x+d)-2*f(x)+f(x-d))/d**2

def compute_data():
    a=.9
    s=.83
    q,h,A=state(a,s)
    def scale(u):
        _,v,w=state(a,u)
        return w*v
    scales=[A**3*h**3/(A*h)/(A*h)**2,A**3*h/(A*h)/A**2,
            second(scale,s,.0001)/scale(s),second(lambda u:state(a,u)[2],s,.0001)/A]
    x=z(a,s,.4)
    ker=[P(z(a,s,s)),P(x),D(x),
         second(lambda u:P(z(a,u,.4)),s,.0002)-second(lambda u:P(z(a,s,u)),.4,.0002)]
    c1,c2=.26,.6
    y=center(a,s,c2)
    d=.004
    b1=side(a,s,c2,d)
    b2=side(a,s,c2,2*d)
    spatial=[y,(4*b1-b2)/3,2*(b2-b1)/(3*d*d*y),
             (second(lambda u:center(a,u,c2),s,.0002)/y-1-10*q*q)/3]
    def pair(t):
        return [center(a,t,c1),center(a,t,c2)]
    u,v=pair(s)
    w,l=pair(1.35)
    order=[u,v,w,l,v*w-u*l]
    weak=center(.001,s,c1)/(.001**2*exp(-3*s)*integral(lambda r:sinh(3*r),c1))
    L=3.
    late=(second(lambda t:center(a,t,c2),L,.0002)/center(a,L,c2)-1-10*state(a,L)[0]**2)/3
    def shell(t,c):
        f=(t-c)/.08
        return t*exp(1-1/(1-f*f)) if abs(f)<1 else 0.
    null=sum(abs(shell(t,c1)*second(lambda r:shell(r,c2),t,.001)) for t in (c1,.42,c2))
    off=shell(c1,c1)*second(lambda r:shell(r,c1),c1,.00001)/3
    same=side(a,s,c1,d)*w-u*side(a,1.35,c1,d)
    radial=(side(a,s,c1,d)-side(a,s,c1,-d))/(2*d)
    return dict(scales=scales,kernel=ker,spatial=spatial,order=order,limits=[weak,late],
                controls=[null,same,radial,off])

replay_data = compute_data
