from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]
a,b,R=.6,.8,2.
mu=a/b
V=4*math.pi*R**3/3


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def rank():
    n=(.8,0.,.6)
    pi=(.6,2.,-.8)
    g=((0.,3.,0.),(-1.2,0.,1.6),(-.6,1.,.8))
    m=cross(n,pi)
    B=[dot(n,cross(g[i-2],g[i-1])) for i in range(3)]
    S=[-dot(t,pi) for t in g]
    G2=sum(dot(t,t) for t in g)
    h=math.sqrt(1+G2+dot(pi,pi)+dot(B,B)+dot(S,S))
    w=h-a*m[2]-b
    return [h,w,w*(h+b+a*m[2]),m[0]+mu*n[2],
            dot((m[0],m[1],m[2]-mu),(1-n[0],-n[1],-n[2]))]


def integrate(f):
    def simpson(n):
        step=R/n
        return step/3*math.fsum((1 if j in (0,n) else 4 if j%2 else 2)*f(j*step)
                                  for j in range(n+1))
    return (16*simpson(256)-simpson(128))/15


def volume(opened):
    z=mu*R
    gamma=(1+z)*math.exp(-z) if opened else z/math.sinh(z)
    def f(r):
        return 1-gamma*(math.sinh(mu*r)/(mu*r) if r else 1)
    def df(r):
        x=mu*r
        return -mu*gamma*(x*math.cosh(x)-math.sinh(x))/x**2 if r else 0
    u=3/R**3*integrate(lambda r:r*r*f(r))
    inside=3/R**3*integrate(lambda r:r*r*(f(r)**2+(df(r)/mu)**2))
    tail=3/R*f(R)**2*(mu+1/R)/mu**2 if opened else 0.
    edge=df(R)+(mu+1/R)*f(R) if opened else f(R)
    return [edge,u,inside+tail,tail,1/u]


def repeat():
    ang=math.pi/3
    c=(0.,mu*math.sin(ang),mu*math.cos(ang))
    energy=math.sqrt(1+dot(c,c))-b-a*c[2]
    F=math.hypot(1,math.sqrt(dot(c,c)))-1/b-a*(c[2]-mu)
    def gap(t):
        return math.hypot(c[1]*math.sin(t),c[1]*(1-math.cos(t)))
    arc=math.pi/3
    return [energy,F,c[1]*math.sin(math.pi/2),gap(math.pi/2),gap(2*math.pi),
            max(abs(math.cos((math.pi+i*arc)/2)) for i in (-1,1))]


def compute_data():
    return dict(rank=rank(),collar=volume(False),open=volume(True),repeat=repeat())

replay_data = compute_data
