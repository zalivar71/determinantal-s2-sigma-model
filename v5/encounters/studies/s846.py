from pathlib import Path
from fractions import Fraction as R
from itertools import permutations
import math,json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def metric():
    # Physical metric after v=W+A+2ps, plus map differential.
    s,pp,q,r=.2,.4,-.3,.7
    ds=[.2,-.25,.1,.15]
    def entry(i,j):
        a,b=float(i==0),float(j==0)
        dv_i=(i==1)+(pp**2+q**2+2*r*s)*a+2*pp*ds[i]
        dv_j=(j==1)+(pp**2+q**2+2*r*s)*b+2*pp*ds[j]
        return ((i==j and i>=2)-.5*(a*dv_j+b*dv_i)+
                (ds[i]+pp*a)*(ds[j]+pp*b)+q*q*a*b*math.cos(s)**2)
    def term(order):
        inv=sum(x>y for i,x in enumerate(order) for y in order[i+1:])
        return (-1)**inv*math.prod(entry(i,j) for i,j in enumerate(order))
    return [-4*math.fsum(term(o) for o in permutations(range(4)))]


def diff(f):
    return [j*c for j,c in enumerate(f) if j]


def moment(f,n):
    return sum((R(2*c,j+n+1) for j,c in enumerate(f) if (j+n)%2==0),R(0))


def mixed(clock,keep=True):
    # Project the two-source term of (3) on (W+clock)^n, n<=3.
    d=R(2,3)
    k=d*d/2
    f=[1,0,-3,0,3,0,-1]
    g=[x+y for x,y in zip(f+[0],[0]+f)] if keep else [0]*8
    fx=[f,diff(f),diff(diff(f))]
    gy=[g,diff(g),diff(diff(g))]
    ans=[]
    for n in range(4):
        value=R(0)
        for i in range(n+1):
            for j in range(n-i+1):
                for h in range(n-i-j+1):
                    l=n-i-j-h
                    count=math.factorial(n)//math.prod(math.factorial(m) for m in (i,j,h,l))
                    coeff=count*clock**l*(-k)**h/2**(i+j+h)
                    pairs=sum(moment(fx[a],i)*moment(gy[2-a],j) for a in range(3))
                    value+=coeff*moment(diff(f),h)*pairs/d
        ans.append(float(value))
    return ans


def loops():
    # k=(0,0,1), k.c=1/2, angular integration by short trigonometric quadrature.
    d=math.sqrt(.75)
    def avg(fun):
        return math.fsum(fun(4*math.pi*j/11) for j in range(11))*4*math.pi/11
    x=avg(lambda t:d*math.cos(t/2))
    y=avg(lambda t:d*math.sin(t/2))
    m=avg(lambda t:d*d)
    b=avg(lambda t:-d*.5*math.cos(t))
    return [x,y,math.cos(4*math.pi*.5),b,m+m,m-m]


def arms():
    def read(sign):
        values=[(-2,-sign*2*math.pi),(2,sign*2*math.pi)]
        return [sum(c for r,c in values),sum(r*c for r,c in values)]
    return read(1)+read(-1)


def compute_data():
    return dict(metric=metric(),moments=mixed(R(0)),shift=mixed(R(-3,4)),
                remove=mixed(R(0),False),loops=loops(),arms=arms())

replay_data = compute_data
