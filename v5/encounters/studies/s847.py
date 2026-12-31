from pathlib import Path
from decimal import Decimal as D, localcontext
import math,json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def cross(x,y):
    return x[0]*y[1]-x[1]*y[0]


def vec(x,a,y):
    return [x[i]+a*y[i] for i in range(2)]


def motion(d,v):
    # Charges, positions and total local currents in the plane.
    cells=[(2,[1,2],[0,2]),(-1,[-1,1],[3,0]),(3,[0,-1],[1,1])]
    q,g=0,0
    m,j=[0,0],[0,0]
    for r,x,y in cells:
        x=vec(x,-1,d)
        y=vec(y,-r,v)
        q+=r
        m=vec(m,r,x)
        j=vec(j,1,y)
        g+=cross(x,y)
    return [g,q*g-cross(m,j)]


def geometry():
    vertices=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
    dots=[-sum(a*b for a,b in zip(vertices[0],x))/3 for x in vertices]
    return [max(dots),max(-v for v in dots[1:])]


def cubic():
    with localcontext() as ctx:
        ctx.prec=68
        a,b=D('.6'),D('.8')
        def test(t,x,r):
            g=t*x
            q=a/b+t*r
            return float(g*(-((1+q*q)/(1+g*g)).sqrt()+a*q+b)/t**3)
        return [test(D('1e-16'),D(x),D(r)) for x,r in ((1,0),(1,2),(-2,1))]


def mean(f):
    return math.fsum(f(2*math.pi*i/29) for i in range(29))/29


def angular(beta):
    def h(t):return math.sin(2*t)+beta*math.sin(4*t)
    def g(t):return 2*math.cos(2*t)+4*beta*math.cos(4*t)
    return [mean(lambda t:h(t)**2*g(t)),mean(lambda t:g(t)**3)]


def arms():
    b=.8
    def coeff(sign):
        def f(t):
            g=math.cos(t)
            r=sign-g/b**2
            return g*(g*g-b**4*r*r)/(2*b)
        return mean(f)
    x,y=coeff(1),coeff(-1)
    return [x+y,x-y,2*y-2*x]


def compute_data():
    raw=motion([0,0],[0,0])+motion([3,-1],[-1,2])
    # Zero density and zero integrated current, shifted origin.
    z=sum(cross(vec([i,0],-1,[3,1]),[0,i]) for i in (-1,1))
    return dict(motion=raw+[z],geometry=geometry(),cubic=cubic(),
                angular=angular(.25)+angular(-.25)+angular(0),arms=arms())

replay_data = compute_data
